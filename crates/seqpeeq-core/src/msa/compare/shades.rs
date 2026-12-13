//! Steps to shade a zoomed-out comparison by, fitted to the alignment: what
//! is much of a difference among relatives is little among strangers.

use std::ops::Range;

use super::{Comparison, Differs, Target, is_base};
use crate::msa::View;

/// The most cells looked at to choose the steps.
const SAMPLE: usize = 10_000;
/// The fewest cells with several kinds of difference worth grading.
const FEWEST: usize = 20;
/// Nor are they worth it when they are fewer than one in so many of the
/// cells where anything is compared: the sequences are near-identical, and
/// one SNP more in a small cell is several points of its share.
const RARE: usize = 20;
/// The least that the first and last step must be apart, in percentage
/// points, for the shades to say anything.
const APART: u8 = 2;

/// Where each shade but the first begins: three percentages, ascending.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Shades([u8; 3]);

impl Shades {
    pub fn steps(&self) -> [u8; 3] {
        self.0
    }

    /// Which of the four shades a [share](super::Mark::share) is drawn in,
    /// from 0 for the least.
    pub fn step(&self, share: u8) -> usize {
        self.0.iter().filter(|&&step| share >= step).count()
    }
}

/// Up to [`SAMPLE`] of the numbers below `total`, ascending, the same ones
/// every time. They are spread evenly but not regularly: taking one in so
/// many could meet the same column of cells on every line.
fn sample(total: usize) -> impl Iterator<Item = usize> {
    let taken = total.min(SAMPLE);
    let start = move |stretch: usize| (stretch as u128 * total as u128 / taken as u128) as usize;
    (0..taken).map(move |stretch| {
        let first = start(stretch);
        let hash = (stretch as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 32;
        first + hash as usize % (start(stretch + 1) - first)
    })
}

impl Comparison {
    /// Where the rows of `rows` but the target's begin and end, together.
    fn extent_without(&self, rows: Range<usize>, target: usize) -> Range<usize> {
        let extents = rows
            .filter(|&row| row != target)
            .map(|row| self.row(row))
            .filter(|count| count.first < count.end);
        let (first, end) = extents.fold((u32::MAX, 0), |(first, end), count| {
            (first.min(count.first), end.max(count.end))
        });
        first as usize..end as usize
    }
}

impl View {
    /// The steps to shade cells of `per_line` rows and `per_cell` columns
    /// by: the quartiles of how much differs, over the cells of the whole
    /// alignment that hold several kinds of difference. `None` when those
    /// are few, rare or much alike. `all` compares this state with `target`.
    pub fn shades(
        &self,
        all: &Comparison,
        target: &Target,
        per_line: usize,
        per_cell: usize,
    ) -> Option<Shades> {
        let (per_line, per_cell) = (per_line.max(1), per_cell.max(1));
        let block = all.block().filter(|&block| per_cell.is_multiple_of(block));
        // The columns of cells where the target has a base, and, by the
        // first row of each line, those of them its other rows reach.
        // Elsewhere there is nothing to compare, and with most of the
        // alignment so, a sample of it all would meet too few cells.
        let covered: Vec<usize> = (0..)
            .zip(target.states.chunks(per_cell))
            .filter(|(_, states)| states.iter().any(|&state| is_base(state)))
            .map(|(cell, _)| cell)
            .collect();
        let lines: Vec<(usize, &[usize])> = (0..self.rows())
            .step_by(per_line)
            .map(|row| {
                let rows = row..(row + per_line).min(self.rows());
                let extent = all.extent_without(rows, target.row);
                let from = covered.partition_point(|&cell| (cell + 1) * per_cell <= extent.start);
                let to = covered.partition_point(|&cell| cell * per_cell < extent.end);
                (row, covered.get(from..to).unwrap_or_default())
            })
            .collect();
        let mut marks = Vec::new();
        let mut shares = Vec::new();
        let mut compared = 0;
        // Both ascend, so the line of each cell is at or after the last's.
        let (mut line, mut before) = (0, 0);
        for cell in sample(lines.iter().map(|(_, cells)| cells.len()).sum()) {
            while cell - before >= lines[line].1.len() {
                before += lines[line].1.len();
                line += 1;
            }
            let (row, cells) = &lines[line];
            let (row, col) = (*row, cells[cell - before] * per_cell);
            let mark = match block {
                Some(block) => {
                    let first = col / block;
                    all.mark(row..row + per_line, first..first + per_cell / block)
                }
                // Then a line is one row: rows share one only in cells of
                // whole blocks, and a line is drawn from its first alone.
                None => {
                    self.row_marks(row, col..col + per_cell, per_cell, target, &mut marks);
                    marks.first().copied().unwrap_or_default()
                }
            };
            compared += usize::from(mark.compared > 0);
            if mark.differs == Differs::Several {
                shares.push(mark.share());
            }
        }
        if shares.len() < FEWEST || shares.len() * RARE < compared {
            return None;
        }
        shares.sort_unstable();
        let steps = [1, 2, 3].map(|quarter| shares[shares.len() * quarter / 4]);
        (steps[2] - steps[0] >= APART).then_some(Shades(steps))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::msa::Alignment;
    use crate::progress::Progress;
    use std::collections::HashSet;

    /// A target of all A, and a row whose every cell of `per_cell` columns
    /// starts with that many of `differing`, C and G by turns.
    fn graded(per_cell: usize, differing: &[usize]) -> Alignment {
        let row: String = differing
            .iter()
            .flat_map(|&n| (0..per_cell).map(move |i| if i >= n { 'A' } else { ['C', 'G'][i % 2] }))
            .collect();
        Alignment::from_text(&format!(">t\n{}\n>r\n{row}\n", "A".repeat(row.len())))
    }

    fn compared(aln: &Alignment) -> (Target, Comparison) {
        let target = Target::of(aln, aln.row_id(0)).unwrap();
        let all = aln.view().compare(&target, &Progress::new()).unwrap();
        (target, all)
    }

    fn shades(aln: &Alignment, per_line: usize, per_cell: usize) -> Option<Shades> {
        let (target, all) = compared(aln);
        aln.view().shades(&all, &target, per_line, per_cell)
    }

    /// The first `n` of 2, 6, 10, 14, 2 and so on.
    fn cycle(n: usize) -> Vec<usize> {
        [2, 6, 10, 14].into_iter().cycle().take(n).collect()
    }

    #[test]
    fn the_steps_are_the_quartiles_of_cells_with_several_kinds() {
        // Ten each with 10, 30, 50 and 70% differing.
        let found = shades(&graded(20, &cycle(40)), 1, 20).unwrap();
        assert_eq!(found.steps(), [30, 50, 70]);
        assert_eq!(
            [0, 10, 29, 30, 50, 69, 70, 100].map(|share| found.step(share)),
            [0, 0, 0, 1, 2, 2, 3, 3]
        );
    }

    #[test]
    fn cells_with_one_kind_of_difference_are_not_counted() {
        let mut differing = cycle(40);
        differing.extend([1; 40]);
        let found = shades(&graded(20, &differing), 1, 20).unwrap();
        assert_eq!(found.steps(), [30, 50, 70]);
    }

    #[test]
    fn a_line_of_several_sequences_is_graded_as_one() {
        // The target shares each cell, so half as much of it differs.
        let found = shades(&graded(20, &cycle(40)), 2, 20).unwrap();
        assert_eq!(found.steps(), [15, 25, 35]);
    }

    #[test]
    fn there_is_nothing_to_grade_when_cells_are_alike_or_few() {
        let pairs = |a, b| graded(100, &[a, b].repeat(20));
        assert_eq!(shades(&pairs(2, 3), 1, 100), None, "1 point apart");
        assert!(shades(&pairs(2, 4), 1, 100).is_some(), "2 points apart");
        assert_eq!(shades(&graded(20, &cycle(19)), 1, 20), None);
        assert!(shades(&graded(20, &cycle(20)), 1, 20).is_some());
        assert_eq!(shades(&graded(20, &[0; 40]), 1, 20), None);
    }

    #[test]
    fn rare_cells_among_near_identical_sequences_are_not_graded() {
        // 2 or 3 SNPs in 64 columns are 3 or 5%: one SNP more is no shade.
        let among = |alike: usize| {
            let mut differing = [2, 3].repeat(20);
            differing.resize(40 + alike, 0);
            shades(&graded(64, &differing), 1, 64)
        };
        // 40 in 800 cells: 1 in 20. Then one cell more.
        assert!(among(760).is_some());
        assert_eq!(among(761), None);
    }

    /// `graded(16, ..)` of 40 cells with ever more columns after it, in
    /// which only the target, or only the other row, has bases.
    fn padded(columns: usize, pads: [&str; 2]) -> Alignment {
        let short = graded(16, &[2, 4, 8, 12].repeat(10));
        let mut text = String::new();
        for (row, pad) in pads.into_iter().enumerate() {
            let mut residues = Vec::new();
            short.residues(row, 0..640, &mut residues);
            let residues = String::from_utf8(residues).unwrap();
            text.push_str(&format!(">{row}\n{residues}{}\n", pad.repeat(columns / 4)));
        }
        Alignment::from_text(&text)
    }

    #[test]
    fn what_is_compared_is_graded_however_little_it_is() {
        // At the longest, 40 of 80,000 cells: one sampled in eight.
        for columns in [0, 32_000, 640_000] {
            for pads in [["----", "ACGT"], ["ACGT", "----"], ["NNNN", "ACGT"]] {
                let found = shades(&padded(columns, pads), 1, 16);
                let steps = found.map(|found| found.steps());
                assert_eq!(steps, Some([25, 50, 75]), "{columns} {pads:?}");
            }
        }
    }

    #[test]
    fn without_stored_marks_the_steps_are_the_same() {
        let aln = graded(20, &cycle(40));
        let (target, mut all) = compared(&aln);
        for per_cell in [4, 8, 20] {
            let stored = aln.view().shades(&all, &target, 1, per_cell);
            assert!(stored.is_some(), "{per_cell}");
            let marks = all.marks.take();
            assert_eq!(aln.view().shades(&all, &target, 1, per_cell), stored);
            all.marks = marks;
        }
    }

    #[test]
    fn a_sample_is_even_and_repeatable_and_takes_in_every_column() {
        assert!(sample(50).eq(0..50));
        assert!(sample(0).next().is_none());
        let total = 12_000_000;
        let found: Vec<usize> = sample(total).collect();
        assert_eq!(found.len(), SAMPLE);
        assert!(found.is_sorted_by(|a, b| a < b) && found[SAMPLE - 1] < total);
        assert!(sample(total).eq(found.iter().copied()));
        // Were it one in every 1,200, all would be in one of 120 columns.
        let columns: HashSet<usize> = found.iter().map(|cell| cell % 120).collect();
        assert_eq!(columns.len(), 120);
        assert!(sample(SAMPLE + 1).is_sorted_by(|a, b| a < b));
    }
}
