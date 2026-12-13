//! The sites that set the target and some chosen rows apart from the rest.

use std::ops::Range;

use super::{ColCount, Comparison, GAP, RowCount, Target, UNKNOWN, is_base, to_states};
use crate::msa::View;
use crate::msa::shift::is_gap;
use crate::progress::Progress;
use crate::ranges::Ranges;

/// What makes columns a site.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SiteKind {
    /// Some row differs from the target; nothing to do with a group.
    Difference,
    /// The target and the group share a base the others lack.
    Snp,
    /// They share a gap where the others have bases.
    Deletion,
    /// They have bases where the others share a gap.
    Insertion,
}

/// One place to go to: a column, or the columns of one indel.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Site {
    pub cols: Range<usize>,
    pub kind: SiteKind,
}

/// Who has what in the first column of a site. Rows with nothing known
/// there are not counted.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SiteFacts {
    /// Rows of the group like the target.
    pub agree: usize,
    /// The bases that differ from the target's and how many rows have each,
    /// most first. Empty for an indel.
    pub bases: Vec<(u8, usize)>,
    /// Rows outside the group that are not like the target.
    pub against: usize,
    /// Rows outside the group that are like the target, ascending; left out
    /// when there is no group.
    pub sharers: Vec<usize>,
}

/// Whether rows split as the rule asks: the group with the target, and the
/// others against them but for one in ten, or one if they are fewer.
fn apart(group: (u32, u32), others: (u32, u32)) -> bool {
    let (with, against) = others;
    group.0 >= 1 && group.1 == 0 && against >= 1 && with <= ((with + against) / 10).max(1)
}

/// What one column is a site of, the target's state there being `own`.
fn kind_of(own: u8, group: ColCount, others: ColCount) -> Option<SiteKind> {
    let gaps = |c: ColCount| (c.gaps, c.present);
    let present = |c: ColCount| (c.present, c.gaps);
    let same = |c: ColCount| (c.same, c.present - c.same);
    match own {
        UNKNOWN => None,
        GAP => apart(gaps(group), gaps(others)).then_some(SiteKind::Deletion),
        _ if apart(present(group), present(others)) => Some(SiteKind::Insertion),
        _ => apart(same(group), same(others)).then_some(SiteKind::Snp),
    }
}

impl Comparison {
    /// The columns where any row differs from `target`, which is the one
    /// compared with, ascending.
    pub fn differences(&self, target: &Target) -> Vec<Site> {
        let cols = self.cols.iter().zip(&target.states).enumerate();
        cols.filter(|(_, (col, own))| is_base(**own) && col.present > col.same)
            .map(|(col, _)| Site {
                cols: col..col + 1,
                kind: SiteKind::Difference,
            })
            .collect()
    }

    /// The sites that set `target` and the rows of `group` apart from the
    /// others, ascending. `view` is the state compared, and `group` does
    /// not hold the target. Reads only the group's rows; `None` if
    /// cancelled through `progress`.
    pub fn grouping_sites(
        &self,
        view: &View,
        target: &Target,
        group: &Ranges,
        progress: &Progress,
    ) -> Option<Vec<Site>> {
        progress.set_total(group.count() as u64);
        let mut counts = vec![ColCount::default(); self.cols.len()];
        let mut states = Vec::with_capacity(self.cols.len());
        for row in group.as_slice().iter().cloned().flatten() {
            if progress.is_cancelled() {
                return None;
            }
            states.clear();
            view.residues(row, 0..self.cols.len(), &mut states);
            to_states(target.bases, &mut states);
            for ((count, &state), &own) in counts.iter_mut().zip(&states).zip(&target.states) {
                count.add(state, own);
            }
            progress.add(1);
        }
        let mut sites: Vec<Site> = Vec::new();
        for (col, ((&all, &group), &own)) in self
            .cols
            .iter()
            .zip(&counts)
            .zip(&target.states)
            .enumerate()
        {
            let Some(kind) = kind_of(own, group, all.without(group)) else {
                continue;
            };
            match sites.last_mut() {
                // One deletion or insertion, however long, is one event.
                Some(last)
                    if last.cols.end == col && last.kind == kind && kind != SiteKind::Snp =>
                {
                    last.cols.end = col + 1;
                }
                _ => sites.push(Site {
                    cols: col..col + 1,
                    kind,
                }),
            }
        }
        Some(sites)
    }

    /// Who has what at `site`. Reads one cell of every row.
    pub fn facts(
        &self,
        view: &View,
        target: &Target,
        group: Option<&Ranges>,
        site: &Site,
    ) -> SiteFacts {
        let col = site.cols.start;
        let own = target.states[col];
        let indel = matches!(site.kind, SiteKind::Deletion | SiteKind::Insertion);
        let mut facts = SiteFacts::default();
        let mut cell = Vec::with_capacity(1);
        for row in (0..self.rows.len()).filter(|&row| row != target.row) {
            cell.clear();
            view.residues(row, col..col + 1, &mut cell);
            let state = match cell.first() {
                Some(&residue) if is_gap(residue) => {
                    let RowCount { first, end, .. } = self.rows[row];
                    let inner = (first as usize..end as usize).contains(&col);
                    if inner { GAP } else { UNKNOWN }
                }
                Some(&residue) => target.bases[residue as usize],
                None => UNKNOWN,
            };
            // A gap has no say about a SNP.
            if state == UNKNOWN || (!indel && state == GAP) {
                continue;
            }
            let like = if indel {
                is_base(state) == is_base(own)
            } else {
                state == own
            };
            match (group.is_some_and(|group| group.contains(row)), like) {
                (true, true) => facts.agree += 1,
                (true, false) => {}
                (false, true) if group.is_some() => facts.sharers.push(row),
                (false, true) => {}
                (false, false) => {
                    facts.against += 1;
                    if !indel {
                        match facts.bases.iter_mut().find(|(base, _)| *base == state) {
                            Some((_, n)) => *n += 1,
                            None => facts.bases.push((state, 1)),
                        }
                    }
                }
            }
        }
        facts
            .bases
            .sort_by_key(|&(base, n)| (std::cmp::Reverse(n), base));
        facts
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::msa::Alignment;
    use crate::msa::compare::bases;
    use proptest::prelude::*;

    fn found(text: &str, target: usize, group: &str) -> (Alignment, Target, Comparison, Vec<Site>) {
        let aln = Alignment::from_text(text);
        let target = Target::of(&aln, aln.row_id(target)).unwrap();
        let all = aln.view().compare(&target, &Progress::new()).unwrap();
        let group: Ranges = group.parse().unwrap();
        let sites = all
            .grouping_sites(aln.view(), &target, &group, &Progress::new())
            .unwrap();
        (aln, target, all, sites)
    }

    /// Each site as `S3`, `D4-6` or `I7`, columns from 1.
    fn shown(sites: &[Site]) -> String {
        let one = |site: &Site| {
            let kind = match site.kind {
                SiteKind::Difference => 'd',
                SiteKind::Snp => 'S',
                SiteKind::Deletion => 'D',
                SiteKind::Insertion => 'I',
            };
            match site.cols.len() {
                1 => format!("{kind}{}", site.cols.end),
                _ => format!("{kind}{}-{}", site.cols.start + 1, site.cols.end),
            }
        };
        sites.iter().map(one).collect::<Vec<_>>().join(" ")
    }

    /// The sites for a target in the first row and these `group` rows.
    fn sites(text: &str, group: &str) -> String {
        shown(&found(text, 0, group).3)
    }

    /// The target, a relative and others with `column` between flanks.
    fn column(cells: &str) -> String {
        cells
            .bytes()
            .enumerate()
            .map(|(row, cell)| format!(">{row}\nAC{}GT\n", cell as char))
            .collect()
    }

    #[test]
    fn a_shared_base_the_others_lack_is_a_site() {
        let text = ">t\nACCTA\n>r\nACCTA\n>1\nACTTA\n>2\nACTTA\n>3\nACTTG\n";
        assert_eq!(sites(text, "2"), "S3");
    }

    #[test]
    fn one_distant_sharer_is_allowed() {
        assert_eq!(sites(&column("CCTTC"), "2"), "S3");
        assert_eq!(sites(&column("CCTCC"), "2"), "");
        assert_eq!(sites(&column("CCC"), "2"), "", "no other differs");
    }

    #[test]
    fn more_sharers_are_allowed_as_the_alignment_grows() {
        let with = |sharers: usize| {
            column(&format!(
                "CC{}{}",
                "C".repeat(sharers),
                "T".repeat(30 - sharers)
            ))
        };
        assert_eq!(sites(&with(3), "2"), "S3");
        assert_eq!(sites(&with(4), "2"), "");
    }

    #[test]
    fn a_group_row_that_differs_rules_a_site_out() {
        assert_eq!(sites(&column("CCCTTT"), "2-3"), "S3");
        assert_eq!(sites(&column("CCATTT"), "2-3"), "");
    }

    #[test]
    fn an_n_or_gap_in_the_group_does_not() {
        assert_eq!(sites(&column("CCNTTT"), "2-3"), "S3");
        assert_eq!(sites(&column("CC-TTT"), "2-3"), "S3");
        assert_eq!(sites(&column("CNTTT"), "2"), "", "nobody agrees");
    }

    #[test]
    fn a_snp_survives_gaps_in_other_rows() {
        assert_eq!(sites(&column("CCT-N-T"), "2"), "S3");
    }

    #[test]
    fn a_shared_stop_is_a_site() {
        let text = ">t\nMKW*EF\n>r\nMKW*EF\n>a\nMKWQEF\n>b\nMKWQEF\n>c\nMKWQEF\n";
        assert_eq!(sites(text, "2"), sites(&text.replace('*', "R"), "2"));
        assert_ne!(sites(text, "2"), "");
    }

    #[test]
    fn a_shared_deletion_is_one_site() {
        let text = ">t\nAC---GT\n>r\nAC---GT\n>1\nACGTAGT\n>2\nACGTAGT\n>3\nACGTAGT\n";
        assert_eq!(sites(text, "2"), "D3-5");
    }

    #[test]
    fn a_shared_insertion_is_one_site() {
        let text = ">t\nACGTAGT\n>r\nACGTAGT\n>1\nAC---GT\n>2\nAC---GT\n>3\nAC---GT\n";
        assert_eq!(sites(text, "2"), "I3-5");
    }

    #[test]
    fn end_gaps_make_no_site() {
        let text = ">t\nACGT--\n>r\nACGT--\n>1\nACGTAC\n>2\nACGTAC\n";
        assert_eq!(sites(text, "2"), "");
        let text = ">t\nACGTAC\n>r\nACGTAC\n>1\nACGT--\n>2\nACGT--\n";
        assert_eq!(sites(text, "2"), "");
    }

    #[test]
    fn an_indel_wins_over_a_snp_in_its_column() {
        // Four others: three have the gap, one a T.
        assert_eq!(sites(&column("CC---T"), "2"), "I3");
    }

    #[test]
    fn an_unknown_target_column_is_no_site() {
        assert_eq!(sites(&column("NCTTT"), "2"), "");
    }

    #[test]
    fn differences_lists_every_column_anyone_differs_in() {
        let (_, target, all, _) = found(">t\nACGTN\n>r\nATGTA\n>1\nA-CTC\n", 0, "2");
        assert_eq!(shown(&all.differences(&target)), "d2 d3");
    }

    #[test]
    fn a_group_can_be_given_up_on() {
        let (aln, target, all, _) = found(&column("CCT"), 0, "2");
        let stop = Progress::new();
        stop.cancel();
        let group = "2".parse().unwrap();
        assert!(
            all.grouping_sites(aln.view(), &target, &group, &stop)
                .is_none()
        );
    }

    #[test]
    fn facts_name_the_sharers_and_count_the_others() {
        // Rows: t, r, then T T T A, one that shares it, an N.
        let (aln, target, all, sites) = found(&column("CCTTTACN"), 0, "2");
        let group: Ranges = "2".parse().unwrap();
        let facts = all.facts(aln.view(), &target, Some(&group), &sites[0]);
        assert_eq!(
            facts,
            SiteFacts {
                agree: 1,
                bases: vec![(b'T', 3), (b'A', 1)],
                against: 4,
                sharers: vec![6],
            }
        );
        let differences = all.differences(&target);
        let facts = all.facts(aln.view(), &target, None, &differences[0]);
        assert_eq!(
            (facts.bases, facts.sharers),
            (vec![(b'T', 3), (b'A', 1)], vec![]),
            "those who share the target's base are no news without a group"
        );
    }

    #[test]
    fn facts_of_an_indel_count_gaps_against_bases() {
        let text = ">t\nAC---GT\n>r\nAC---GT\n>1\nACGTAGT\n>2\nACCTAGT\n>3\nAC---GT\n>4\nAC-----\n";
        let (aln, target, all, sites) = found(text, 0, "2");
        assert_eq!(shown(&sites), "D3-5");
        let group: Ranges = "2".parse().unwrap();
        let facts = all.facts(aln.view(), &target, Some(&group), &sites[0]);
        assert_eq!((facts.agree, facts.against, facts.sharers), (1, 2, vec![4]));
        // The other way round: the first of the others is the target.
        let (aln, target, all, sites) = found(
            ">t\nACGTA\n>r\nACGTA\n>1\nAC-TA\n>2\nAC-TA\n>3\nACGTA\n",
            0,
            "2",
        );
        assert_eq!(shown(&sites), "I3");
        let facts = all.facts(aln.view(), &target, Some(&group), &sites[0]);
        assert_eq!((facts.agree, facts.against, facts.sharers), (1, 2, vec![4]));
    }

    proptest! {
        /// The rule of the design, written out one column at a time.
        #[test]
        fn sites_match_the_rule_applied_column_by_column(
            (rows, cols, cells, group) in (3usize..=14, 1usize..=8).prop_flat_map(|(rows, cols)| {
                let cell = proptest::sample::select(b"AAAACCGT-N".to_vec());
                (
                    Just(rows),
                    Just(cols),
                    proptest::collection::vec(cell, rows * cols),
                    proptest::collection::btree_set(1..rows, 1..3),
                )
            })
        ) {
            let mut text = String::new();
            for row in 0..rows {
                text.push_str(&format!(">{row}\n"));
                text.push_str(std::str::from_utf8(&cells[row * cols..(row + 1) * cols]).unwrap());
                text.push('\n');
            }
            let aln = Alignment::from_text(&text);
            prop_assume!(aln.alphabet() == crate::Alphabet::Nucleotide);
            let chosen = Ranges::new(group.iter().map(|&row| row..row + 1)).unwrap();
            let target = Target::of(&aln, aln.row_id(0)).unwrap();
            let all = aln.view().compare(&target, &Progress::new()).unwrap();
            let sites = all.grouping_sites(aln.view(), &target, &chosen, &Progress::new()).unwrap();

            // 'b' a known base, '-' an inner gap, '?' neither.
            let table = bases(aln.alphabet());
            let state = |row: usize, col: usize| {
                let line = &cells[row * cols..(row + 1) * cols];
                match line[col] {
                    b'-' if line[..col].iter().any(|&c| c != b'-')
                        && line[col..].iter().any(|&c| c != b'-') => b'-',
                    b'-' => b'?',
                    other => match table[other as usize] { 0 => b'?', base => base },
                }
            };
            let mut expected: Vec<(usize, char)> = Vec::new();
            for col in 0..cols {
                let own = state(0, col);
                let rule = |same: &dyn Fn(u8) -> bool, against: &dyn Fn(u8) -> bool| {
                    let count = |inside: bool, test: &dyn Fn(u8) -> bool| {
                        (1..rows)
                            .filter(|row| group.contains(row) == inside)
                            .filter(|&row| test(state(row, col)))
                            .count()
                    };
                    let (with, without) = (count(false, same), count(false, against));
                    count(true, same) >= 1
                        && count(true, against) == 0
                        && without >= 1
                        && with <= ((with + without) / 10).max(1)
                };
                let is_base = |s: u8| s != b'-' && s != b'?';
                if own == b'?' {
                    continue;
                }
                if own == b'-' {
                    if rule(&|s| s == b'-', &is_base) {
                        expected.push((col, 'D'));
                    }
                } else if rule(&is_base, &|s| s == b'-') {
                    expected.push((col, 'I'));
                } else if rule(&|s| s == own, &|s| is_base(s) && s != own) {
                    expected.push((col, 'S'));
                }
            }
            let got: Vec<(usize, char)> = sites
                .iter()
                .flat_map(|site| {
                    let kind = shown(std::slice::from_ref(site)).chars().next().unwrap();
                    site.cols.clone().map(move |col| (col, kind))
                })
                .collect();
            prop_assert_eq!(got, expected, "group {:?} of\n{}", group, text);
            for pair in sites.windows(2) {
                let touching = pair[0].cols.end == pair[1].cols.start;
                prop_assert!(
                    !touching || pair[0].kind != pair[1].kind || pair[0].kind == SiteKind::Snp,
                    "two sites for one event"
                );
            }
        }
    }
}
