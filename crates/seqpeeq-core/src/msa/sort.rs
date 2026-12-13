//! Sorting rows by how closely each matches the consensus, or one sequence.

use std::cmp::Reverse;

use super::conservation::BLOCK;
use super::{
    Alignment, Alphabet, Applied, NameMatch, RowCount, Target, View, count, invalid, short_name,
};
use crate::bam::grouped;
use crate::command::msa::SortKey;
use crate::progress::Progress;
use crate::{Error, Result};

/// A checked `msa sort`, ready to run on any thread.
pub(crate) struct Sorting {
    view: View,
    alphabet: Alphabet,
    /// What to compare with; the consensus if nothing is named.
    target: Option<Target>,
}

/// What a sort found.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Sorted {
    /// Current rows, in their new order.
    pub order: Vec<u32>,
    /// Each current row's identity, from 0 to 1; `None` for a row that
    /// covers too little of the target to say.
    pub scores: Vec<Option<f64>>,
    /// The target's current row.
    pub first: Option<usize>,
    /// What the rows were sorted by and what that showed, for the messages.
    tail: String,
}

impl Alignment {
    /// Check an `msa sort` and get it ready to run. The target is the
    /// sequence named `to`, the one in row `to_row` (from 1), or neither.
    pub(crate) fn plan_sort(
        &self,
        by: SortKey,
        to: Option<&str>,
        to_row: Option<usize>,
    ) -> Result<Sorting> {
        let SortKey::Identity = by;
        if !self.is_aligned() {
            return invalid("sorting needs every sequence to be the same length");
        }
        let row = match (to, to_row) {
            (Some(name), _) => match NameMatch::new(self).rows(name) {
                [] => return invalid(format!("no sequence is named '{name}'")),
                &[row] => Some(row),
                rows => {
                    return invalid(format!(
                        "'{name}' is the name of {} sequences; use --to-row",
                        rows.len()
                    ));
                }
            },
            (None, Some(0)) => return invalid("positions start at 1"),
            (None, Some(row)) if row > self.rows() => {
                return invalid(format!("row {row} is past the last row ({})", self.rows()));
            }
            (None, row) => row.map(|row| row - 1),
        };
        let target = match row {
            Some(row) => {
                let target = Target::of(self, self.row_id(row)).expect("a row of an alignment");
                if target.known() == 0 {
                    return invalid(format!(
                        "{} has no {} to compare, so there is nothing to sort by",
                        short_name(self.name(row)),
                        self.alphabet.plural()
                    ));
                }
                Some(target)
            }
            None => None,
        };
        Ok(Sorting {
            view: self.view.clone(),
            alphabet: self.alphabet,
            target,
        })
    }

    /// Put the rows in the order a sort found, as one undo step; rows
    /// already in that order are left alone, with no step.
    pub(crate) fn commit_sort(&mut self, sorted: &Sorted) -> Applied {
        if !sorted.moves_rows() {
            return Applied::new(sorted.unchanged_message(self.rows()));
        }
        self.record_sort(sorted)
    }

    /// [`Alignment::commit_sort`], always as an undo step: the half of a
    /// sort of linked files that the tree's half is paired with.
    pub(crate) fn record_sort(&mut self, sorted: &Sorted) -> Applied {
        self.edit("sort", |layer, _| layer.reorder(&sorted.order));
        Applied::new(sorted.message(self.rows()))
    }
}

impl Sorted {
    /// Whether the order found differs from the rows' order now.
    pub(crate) fn moves_rows(&self) -> bool {
        self.order
            .iter()
            .enumerate()
            .any(|(at, &row)| at != row as usize)
    }

    /// What the status line says when the sort changed nothing.
    pub(crate) fn unchanged_message(&self, rows: usize) -> String {
        format!("{} already sorted {}", count(rows, "sequence"), self.tail)
    }

    /// What the status line says of a sort of `rows` sequences.
    pub(crate) fn message(&self, rows: usize) -> String {
        format!("sorted {} {}", count(rows, "sequence"), self.tail)
    }
}

impl Sorting {
    pub(crate) fn run(&self, progress: &Progress) -> Result<Sorted> {
        match &self.target {
            Some(target) => self.to_target(target, progress),
            None => self.to_consensus(progress),
        }
    }

    /// Compare every row with `target`, in one pass over the residues.
    fn to_target(&self, target: &Target, progress: &Progress) -> Result<Sorted> {
        let view = &self.view;
        let found = view.compare(target, progress).ok_or(Error::Cancelled)?;
        let counts: Vec<RowCount> = (0..view.rows()).map(|row| found.row(row)).collect();
        // A row compared over little of the target may match it by chance.
        let covers = |row: usize| 2 * counts[row].compared as usize >= target.known();
        // a's identity against b's, as fractions so that equal is equal.
        let identity = |a: usize, b: usize| {
            let (a, b) = (counts[a], counts[b]);
            let cross = |x: RowCount, y: RowCount| u64::from(x.same) * u64::from(y.compared);
            cross(a, b).cmp(&cross(b, a))
        };
        let mut order: Vec<u32> = (0..view.rows() as u32).collect();
        order.sort_by(|&a, &b| {
            let (a, b) = (a as usize, b as usize);
            let is_target = |row: usize| row == target.row();
            (is_target(b).cmp(&is_target(a)))
                .then_with(|| covers(b).cmp(&covers(a)))
                .then_with(|| identity(b, a))
                .then_with(|| counts[b].compared.cmp(&counts[a].compared))
        });
        let name = |row: usize| short_name(view.name(row));
        let mut others = order[1..].iter().map(|&row| row as usize);
        let tail = match others.next().filter(|&row| covers(row)) {
            Some(closest) => {
                let tied = others
                    .take_while(|&row| covers(row) && identity(row, closest).is_eq())
                    .count();
                let tied = match tied {
                    0 => String::new(),
                    n => format!(" (+{n} tied)"),
                };
                let of = counts[closest];
                let differences = match of.differences() {
                    1 => "1 difference".to_string(),
                    n => format!("{} differences", grouped(n.into())),
                };
                format!(
                    "; closest: {}{tied}, {differences} in {} {}",
                    name(closest),
                    grouped(of.compared.into()),
                    self.alphabet.plural()
                )
            }
            None => "; no other sequence covers half of it".to_string(),
        };
        Ok(Sorted {
            scores: (0..view.rows())
                .map(|row| {
                    covers(row)
                        .then(|| f64::from(counts[row].same) / f64::from(counts[row].compared))
                })
                .collect(),
            first: Some(target.row()),
            tail: format!("by identity to {}{tail}", name(target.row())),
            order,
        })
    }

    /// Count the consensus, then score every row against it: two passes
    /// over the residues, holding one row at a time.
    fn to_consensus(&self, progress: &Progress) -> Result<Sorted> {
        let view = &self.view;
        let units = view.count_units(BLOCK);
        let blocks = view.cols().div_ceil(BLOCK) as u64;
        progress.set_total(2 * units);
        let majority = view
            .count_majorities(progress, BLOCK)
            .ok_or(Error::Cancelled)?;
        let counted = majority.iter().filter(|&&m| m != 0).count();
        if counted == 0 {
            return invalid(
                "no column has a residue that at least half the sequences share, so there is \
                 nothing to sort by",
            );
        }
        let mut matches = Vec::with_capacity(view.rows());
        let mut residues = Vec::with_capacity(view.cols());
        for row in 0..view.rows() {
            if progress.is_cancelled() {
                return Err(Error::Cancelled);
            }
            residues.clear();
            view.residues(row, 0..view.cols(), &mut residues);
            let same = residues
                .iter()
                .zip(&majority)
                .filter(|&(&residue, &m)| m != 0 && residue.to_ascii_uppercase() == m)
                .count();
            matches.push(same);
            progress.add(blocks);
        }
        let mut order: Vec<u32> = (0..view.rows() as u32).collect();
        order.sort_by_key(|&row| Reverse(matches[row as usize]));
        let percent = |row: u32| matches[row as usize] as f64 * 100.0 / counted as f64;
        Ok(Sorted {
            scores: matches
                .iter()
                .map(|&same| Some(same as f64 / counted as f64))
                .collect(),
            first: None,
            tail: format!(
                "by identity to the consensus: {:.1}% to {:.1}%",
                percent(order[0]),
                percent(order[order.len() - 1])
            ),
            order,
        })
    }
}

#[cfg(test)]
mod tests {
    use crate::Error;
    use crate::command::msa::SortKey;
    use crate::msa::Alignment;
    use crate::msa::testing::{SORTABLE, run};
    use crate::progress::Progress;

    fn names(a: &Alignment) -> Vec<&str> {
        (0..a.rows()).map(|row| a.name(row)).collect()
    }

    fn error(result: crate::Result<impl std::fmt::Debug>) -> String {
        match result {
            Err(Error::Invalid(message)) => message,
            other => panic!("expected a refusal, got {other:?}"),
        }
    }

    #[test]
    fn rows_go_most_like_the_consensus_first() {
        let mut a = Alignment::from_text(SORTABLE);
        let applied = run(&mut a, "sort --by identity").unwrap();
        assert_eq!(
            applied.message,
            "sorted 3 sequences by identity to the consensus: 100.0% to 75.0%"
        );
        assert_eq!(names(&a), ["r3", "r1", "r2"]);
    }

    #[test]
    fn a_second_sort_changes_nothing() {
        let mut a = Alignment::from_text(SORTABLE);
        run(&mut a, "sort --by identity").unwrap();
        let (revision, stamp) = (a.revision(), a.order_stamp());
        let applied = run(&mut a, "sort --by identity").unwrap();
        assert_eq!(
            applied.message,
            "3 sequences already sorted by identity to the consensus: 100.0% to 75.0%"
        );
        assert_eq!((a.revision(), a.order_stamp()), (revision, stamp));
        a.undo().unwrap();
        assert_eq!(names(&a), ["r1", "r2", "r3"], "one undo step, not two");
    }

    #[test]
    fn equal_scores_keep_their_order() {
        let mut a = Alignment::from_text(">x\nAAAA\n>y\nACGT\n>z\nAAAT\n>w\nAAAA\n");
        run(&mut a, "sort --by identity").unwrap();
        assert_eq!(names(&a), ["x", "w", "z", "y"]);
    }

    #[test]
    fn undo_puts_the_old_order_back() {
        let mut a = Alignment::from_text(SORTABLE);
        run(&mut a, "sort --by identity").unwrap();
        assert_eq!(
            a.undo().unwrap().message,
            "undid sort; now 3 sequences x 5 columns"
        );
        assert_eq!(names(&a), ["r1", "r2", "r3"]);
    }

    #[test]
    fn edits_made_before_count() {
        let mut a = Alignment::from_text(SORTABLE);
        run(&mut a, "fill --rows 3 --cols 1-4 --with N").unwrap();
        run(&mut a, "sort --by identity").unwrap();
        assert_eq!(names(&a), ["r1", "r2", "r3"]);
    }

    #[test]
    fn an_unaligned_file_is_refused() {
        let mut a = Alignment::from_text(">a\nACGT\n>b\nAC\n");
        assert_eq!(
            error(run(&mut a, "sort --by identity")),
            "sorting needs every sequence to be the same length"
        );
    }

    #[test]
    fn no_consensus_is_refused() {
        let mut a = Alignment::from_text(">a\nAC\n>b\nGT\n>c\n--\n");
        let revision = a.revision();
        assert_eq!(
            error(run(&mut a, "sort --by identity")),
            "no column has a residue that at least half the sequences share, so there is \
             nothing to sort by"
        );
        assert_eq!(a.revision(), revision);
    }

    #[test]
    fn a_cancelled_sort_returns_cancelled() {
        let a = Alignment::from_text(SORTABLE);
        let progress = Progress::new();
        progress.cancel();
        let sorting = a.plan_sort(SortKey::Identity, None, None).unwrap();
        assert!(matches!(sorting.run(&progress), Err(Error::Cancelled)));
    }

    #[test]
    fn progress_ends_full() {
        let a = Alignment::from_text(SORTABLE);
        let progress = Progress::new();
        a.plan_sort(SortKey::Identity, None, None)
            .unwrap()
            .run(&progress)
            .unwrap();
        assert_eq!(progress.fraction(), Some(1.0));
    }

    #[test]
    fn scores_are_per_current_row() {
        let a = Alignment::from_text(SORTABLE);
        let sorted = a
            .plan_sort(SortKey::Identity, None, None)
            .unwrap()
            .run(&Progress::new())
            .unwrap();
        assert_eq!(sorted.scores, [Some(0.75), Some(0.75), Some(1.0)]);
        assert_eq!(sorted.order, [2, 0, 1]);
    }

    /// Against t: far differs at 2 of 10, near at 1, frag and part at none of
    /// the 4 and 6 they cover.
    const RELATIVES: &str = ">far\nAAATACGTAC\n>frag\n------GTAC\n>near\nACGTACGTAA\n\
                             >t some words\nACGTACGTAC\n>part\nACGTAC----\n";

    #[test]
    fn rows_go_most_like_the_target_first() {
        let mut a = Alignment::from_text(RELATIVES);
        let applied = run(&mut a, "sort --by identity --to-row 4").unwrap();
        assert_eq!(
            applied.message,
            "sorted 5 sequences by identity to t; closest: part, 0 differences in 6 bases"
        );
        // frag covers less than half of t, so it is last for all its matches.
        assert_eq!(names(&a), ["t some words", "part", "near", "far", "frag"]);
        assert_eq!(
            a.undo().unwrap().message,
            "undid sort; now 5 sequences x 10 columns"
        );
        assert_eq!(names(&a)[0], "far");
    }

    #[test]
    fn a_name_can_be_given_by_its_id() {
        for name in ["t", "'t some words'"] {
            let mut a = Alignment::from_text(RELATIVES);
            run(&mut a, &format!("sort --by identity --to {name}")).unwrap();
            assert_eq!(names(&a)[..2], ["t some words", "part"]);
        }
    }

    #[test]
    fn ties_go_to_the_row_compared_over_more() {
        let mut a = Alignment::from_text(
            ">t\nACGTACGT\n>short\nACGTAC--\n>x\nACGTACGA\n>whole\nacgtacgu\n",
        );
        let applied = run(&mut a, "sort --by identity --to t").unwrap();
        assert_eq!(names(&a), ["t", "whole", "short", "x"]);
        assert_eq!(
            applied.message,
            "sorted 4 sequences by identity to t; closest: whole (+1 tied), 0 differences in 8 \
             bases"
        );
    }

    #[test]
    fn ns_do_not_sink_a_row() {
        let mut a = Alignment::from_text(">t\nACGTACGT\n>x\nACGTACCA\n>n\nACGNNNGA\n");
        let applied = run(&mut a, "sort --by identity --to t").unwrap();
        assert_eq!(names(&a), ["t", "n", "x"], "1 of 5 against 2 of 8");
        assert!(
            applied
                .message
                .ends_with("closest: n, 1 difference in 5 bases"),
            "{}",
            applied.message
        );
    }

    #[test]
    fn nothing_close_is_said_so() {
        let mut a = Alignment::from_text(">x\nAC------\n>t\nACGTACGT\n");
        let applied = run(&mut a, "sort --by identity --to t").unwrap();
        assert_eq!(
            applied.message,
            "sorted 2 sequences by identity to t; no other sequence covers half of it"
        );
    }

    #[test]
    fn sorting_to_the_target_again_changes_nothing() {
        let mut a = Alignment::from_text(RELATIVES);
        run(&mut a, "sort --by identity --to t").unwrap();
        let revision = a.revision();
        let applied = run(&mut a, "sort --by identity --to t").unwrap();
        assert_eq!(
            applied.message,
            "5 sequences already sorted by identity to t; closest: part, 0 differences in 6 bases"
        );
        assert_eq!(a.revision(), revision);
    }

    #[test]
    fn a_doubtful_target_is_refused() {
        let mut a = Alignment::from_text(">x\nACGT\n>x\nACGA\n>n one\nNN--\n");
        for (to, why) in [
            ("--to y", "no sequence is named 'y'"),
            ("--to x", "'x' is the name of 2 sequences; use --to-row"),
            ("--to-row 0", "positions start at 1"),
            ("--to-row 9", "row 9 is past the last row (3)"),
            (
                "--to n",
                "n has no bases to compare, so there is nothing to sort by",
            ),
        ] {
            let refused = error(run(&mut a, &format!("sort --by identity {to}")));
            assert_eq!(refused, why);
        }
        assert_eq!(a.revision(), 0);
        let mut ragged = Alignment::from_text(">a\nAC\n>b\nACGT\n");
        assert_eq!(
            error(run(&mut ragged, "sort --by identity --to a")),
            "sorting needs every sequence to be the same length"
        );
    }

    #[test]
    fn a_protein_is_compared_by_residues() {
        let mut a = Alignment::from_text(">t\nMKLWEF\n>a\nMRLWEF\n>x\nXXXXXX\n");
        assert!(
            run(&mut a, "sort --by identity --to t")
                .unwrap()
                .message
                .ends_with("closest: a, 1 difference in 6 residues")
        );
        assert_eq!(
            error(run(&mut a, "sort --by identity --to x")),
            "x has no residues to compare, so there is nothing to sort by"
        );
    }

    #[test]
    fn a_cancelled_sort_to_a_target_returns_cancelled() {
        let a = Alignment::from_text(RELATIVES);
        let sorting = a.plan_sort(SortKey::Identity, Some("t"), None).unwrap();
        let progress = Progress::new();
        progress.cancel();
        assert!(matches!(sorting.run(&progress), Err(Error::Cancelled)));
    }

    #[test]
    fn follow_reorders_without_an_undo_step() {
        let mut a = Alignment::from_text(SORTABLE);
        assert!(a.follow(&[2, 0, 1]));
        assert_eq!(names(&a), ["r3", "r1", "r2"]);
        assert_eq!(error(a.undo()), "nothing to undo");
        let revision = a.revision();
        assert!(!a.follow(&[0, 1, 2]));
        assert_eq!(a.revision(), revision);
    }

    #[test]
    fn order_stamp_moves_only_with_the_order() {
        let mut a = Alignment::from_text(SORTABLE);
        let first = a.order_stamp();
        run(&mut a, "fill --rows 1 --cols 1 --with N").unwrap();
        assert_eq!(a.order_stamp(), first);
        run(&mut a, "sort --by identity").unwrap();
        let sorted = a.order_stamp();
        assert_ne!(sorted, first);
        a.undo().unwrap();
        assert_ne!(a.order_stamp(), sorted);
        run(&mut a, "delete-rows --rows 1").unwrap();
        assert_ne!(a.order_stamp(), first);
    }
}
