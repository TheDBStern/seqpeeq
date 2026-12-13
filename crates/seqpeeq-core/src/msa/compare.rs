//! Comparing every sequence of an alignment with one of them, the target.
//!
//! Only known bases are compared: a gap, an `N` or an ambiguity code says
//! nothing about whether two sequences differ. A gap with residues on both
//! sides of it is kept apart from the rest, as it may be a deletion; gaps
//! at the ends of a sequence say only that it is incomplete.

mod shades;
mod sites;

use std::ops::Range;

pub use shades::Shades;
pub use sites::{Site, SiteFacts, SiteKind};

use super::shift::is_gap;
use super::{Alignment, Alphabet, View, summary_block};
use crate::progress::Progress;

/// The state of a cell that says nothing.
const UNKNOWN: u8 = 0;
/// The state of a cell that is a gap with residues on both sides. Any later
/// state is a known base, in upper case, or the `*` of a protein's stop.
const GAP: u8 = 1;

/// The state of every byte, by alphabet: its base, [`GAP`] or [`UNKNOWN`].
/// RNA and DNA are compared as one, so a nucleotide U is a T.
static NUCLEOTIDES: [u8; 256] = known(b"ACGTU", b"ACGTT");
static RESIDUES: [u8; 256] = known(b"ACDEFGHIKLMNOPQRSTUVWY*", b"ACDEFGHIKLMNOPQRSTUVWY*");

/// A table giving each of `letters`, in either case, the state beside it
/// in `states`.
const fn known<const N: usize>(letters: &[u8; N], states: &[u8; N]) -> [u8; 256] {
    let mut table = [UNKNOWN; 256];
    table[b'-' as usize] = GAP;
    table[b'.' as usize] = GAP;
    let mut i = 0;
    while i < N {
        table[letters[i] as usize] = states[i];
        table[letters[i].to_ascii_lowercase() as usize] = states[i];
        i += 1;
    }
    table
}

fn bases(alphabet: Alphabet) -> &'static [u8; 256] {
    match alphabet {
        Alphabet::Nucleotide => &NUCLEOTIDES,
        Alphabet::Protein => &RESIDUES,
    }
}

/// Where a row's residues begin and end; empty for a row of gaps.
fn extent(residues: &[u8]) -> Range<usize> {
    match residues.iter().position(|&residue| !is_gap(residue)) {
        Some(first) => {
            let last = residues.iter().rposition(|&residue| !is_gap(residue));
            first..last.map_or(first, |last| last + 1)
        }
        None => 0..0,
    }
}

/// Turn a whole row into states, in place; returns its [`extent`].
fn to_states(bases: &[u8; 256], row: &mut [u8]) -> Range<usize> {
    let extent = extent(row);
    row[..extent.start].fill(UNKNOWN);
    row[extent.end..].fill(UNKNOWN);
    for cell in &mut row[extent.clone()] {
        *cell = bases[*cell as usize];
    }
    extent
}

/// Whether a state is a known base: those come after both other states.
/// One comparison, as it is asked of every residue of an alignment.
fn is_base(state: u8) -> bool {
    state > GAP
}

impl Alignment {
    /// A number for the sequence in `row`, its own through every edit.
    pub fn row_id(&self, row: usize) -> u32 {
        self.view.layer.id(row) as u32
    }

    /// The row now holding the sequence [`Alignment::row_id`] numbered
    /// `id`; `None` while it is deleted.
    pub fn row_of(&self, id: u32) -> Option<usize> {
        (0..self.rows()).find(|&row| self.row_id(row) == id)
    }
}

/// One sequence at one revision, for the others to be compared with.
#[derive(Debug, Clone)]
pub struct Target {
    id: u32,
    row: usize,
    revision: u64,
    bases: &'static [u8; 256],
    states: Vec<u8>,
    known: usize,
}

impl Target {
    /// The sequence numbered `id` as it is now; `None` if it is deleted or
    /// the sequences differ in length.
    pub fn of(alignment: &Alignment, id: u32) -> Option<Target> {
        if !alignment.is_aligned() {
            return None;
        }
        let row = alignment.row_of(id)?;
        let bases = bases(alignment.alphabet());
        let mut states = Vec::with_capacity(alignment.cols());
        alignment.residues(row, 0..alignment.cols(), &mut states);
        to_states(bases, &mut states);
        Some(Target {
            id,
            row,
            revision: alignment.revision(),
            bases,
            known: states.iter().filter(|&&state| is_base(state)).count(),
            states,
        })
    }

    pub fn id(&self) -> u32 {
        self.id
    }

    pub fn row(&self) -> usize {
        self.row
    }

    /// The [revision](Alignment::revision) it was read at.
    pub fn revision(&self) -> u64 {
        self.revision
    }

    /// How many columns hold a known base.
    pub fn known(&self) -> usize {
        self.known
    }

    /// The known base in a column, in upper case, a nucleotide U as T.
    pub fn base(&self, col: usize) -> Option<u8> {
        self.states
            .get(col)
            .copied()
            .filter(|&state| is_base(state))
    }

    /// The base `residue` stands for, if it and the target's in `col` are
    /// both known and are not the same.
    pub fn difference(&self, col: usize, residue: u8) -> Option<u8> {
        let own = self.base(col)?;
        let base = self.bases[residue as usize];
        (is_base(base) && base != own).then_some(base)
    }
}

/// Which bases differ from the target's in some stretch.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum Differs {
    #[default]
    No,
    /// All the differences are this base.
    One(u8),
    Several,
}

impl Differs {
    fn and(self, other: Differs) -> Differs {
        match (self, other) {
            (Differs::No, only) | (only, Differs::No) => only,
            (a, b) if a == b => a,
            _ => Differs::Several,
        }
    }

    /// [`Differs::Several`] as a byte, which no base is.
    const SEVERAL: u8 = 1;

    /// As one byte: 0, the base, or [`Differs::SEVERAL`].
    fn pack(self) -> u8 {
        match self {
            Differs::No => 0,
            Differs::One(base) => base,
            Differs::Several => Differs::SEVERAL,
        }
    }

    fn unpack(byte: u8) -> Differs {
        match byte {
            0 => Differs::No,
            Differs::SEVERAL => Differs::Several,
            base => Differs::One(base),
        }
    }
}

/// What a stretch of cells holds, beside the target.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Mark {
    /// Positions covered.
    pub cells: u64,
    /// Cells that are not gaps.
    pub residues: u64,
    /// Cells where both this and the target's base are known.
    pub compared: u64,
    /// Those of them where the two are not the same.
    pub differing: u64,
    pub differs: Differs,
}

impl Mark {
    pub fn add(&mut self, other: Mark) {
        self.cells += other.cells;
        self.residues += other.residues;
        self.compared += other.compared;
        self.differing += other.differing;
        self.differs = self.differs.and(other.differs);
    }

    /// More than half the cells are gaps.
    pub fn is_gappy(&self) -> bool {
        self.residues * 2 < self.cells
    }

    /// The percentage of the compared cells that differ, to the nearest
    /// whole one; 0 when none is compared.
    pub fn share(&self) -> u8 {
        let percent = (200 * self.differing + self.compared).checked_div(2 * self.compared);
        percent.unwrap_or(0) as u8
    }
}

/// How one row compares with the target.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct RowCount {
    /// Columns where both have the same known base.
    pub same: u32,
    /// Columns where both have a known base.
    pub compared: u32,
    /// Where the row's residues begin and end: gaps outside are not inner.
    first: u32,
    end: u32,
}

impl RowCount {
    pub fn differences(&self) -> u32 {
        self.compared - self.same
    }
}

/// How the other rows compare with the target in one column.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
struct ColCount {
    /// Rows with the target's base; 0 where it has none.
    same: u32,
    /// Rows with a known base.
    present: u32,
    /// Rows with an inner gap.
    gaps: u32,
}

impl ColCount {
    /// Count one row's `state`, the target's being `own`.
    fn add(&mut self, state: u8, own: u8) {
        self.same += u32::from(is_base(state) && state == own);
        self.present += u32::from(is_base(state));
        self.gaps += u32::from(state == GAP);
    }

    /// The rows counted here and not in `some`, which are among them.
    fn without(self, some: ColCount) -> ColCount {
        ColCount {
            same: self.same - some.same,
            present: self.present - some.present,
            gaps: self.gaps - some.gaps,
        }
    }
}

/// A [`Mark`] of one block of columns of one row, its differences
/// [packed](Differs::pack). A block is far narrower than a `u16` can count
/// in any alignment that fits in memory.
#[derive(Debug, Clone, Copy)]
struct Packed {
    residues: u16,
    compared: u16,
    differing: u16,
    differs: u8,
}

impl Packed {
    /// `states` beside the target's in the same columns, `residues` of them
    /// not gaps.
    fn of(states: &[u8], target: &[u8], residues: u16) -> Packed {
        let (mut compared, mut differing) = (0u32, 0u32);
        for (&state, &own) in states.iter().zip(target) {
            let both = is_base(state) & is_base(own);
            compared += u32::from(both);
            differing += u32::from(both & (state != own));
        }
        let narrow = |count: u32| u16::try_from(count).unwrap_or(u16::MAX);
        Packed {
            residues,
            compared: narrow(compared),
            differing: narrow(differing),
            // Most stretches hold none, which the count has shown.
            differs: match differing {
                0 => Differs::No.pack(),
                _ => differs(states, target).pack(),
            },
        }
    }
}

/// The marks of every row, in blocks of columns.
#[derive(Debug, Clone)]
struct Marks {
    block: usize,
    blocks: usize,
    cells: Vec<Packed>,
}

/// Every row of one state of an alignment, compared with the target.
#[derive(Debug, Clone)]
pub struct Comparison {
    revision: u64,
    target: u32,
    cols: Vec<ColCount>,
    rows: Vec<RowCount>,
    /// `None` when there are too many rows to keep marks for.
    marks: Option<Marks>,
}

impl Comparison {
    /// The [revision](Alignment::revision) of the alignment compared.
    pub fn revision(&self) -> u64 {
        self.revision
    }

    /// The [number](Alignment::row_id) of the target.
    pub fn target(&self) -> u32 {
        self.target
    }

    pub fn row(&self, row: usize) -> RowCount {
        self.rows[row]
    }

    /// Columns per stored block of marks; `None` when there are none.
    pub fn block(&self) -> Option<usize> {
        self.marks.as_ref().map(|marks| marks.block)
    }

    /// The sum over `rows` and stored `blocks`, each clipped to what there
    /// is.
    pub fn mark(&self, rows: Range<usize>, blocks: Range<usize>) -> Mark {
        let mut sum = Mark::default();
        let Some(marks) = &self.marks else {
            return sum;
        };
        let rows = rows.start..rows.end.min(self.rows.len());
        let blocks = blocks.start..blocks.end.min(marks.blocks);
        if rows.is_empty() || blocks.is_empty() {
            return sum;
        }
        let first = blocks.start * marks.block;
        let last = (blocks.end * marks.block).min(self.cols.len());
        sum.cells = ((last - first) * rows.len()) as u64;
        for row in rows {
            let at = row * marks.blocks;
            for cell in &marks.cells[at + blocks.start..at + blocks.end] {
                sum.residues += u64::from(cell.residues);
                sum.compared += u64::from(cell.compared);
                sum.differing += u64::from(cell.differing);
                sum.differs = sum.differs.and(Differs::unpack(cell.differs));
            }
        }
        sum
    }
}

/// The differences among `states`, beside the target's in the same columns.
fn differs(states: &[u8], target: &[u8]) -> Differs {
    let mut found = Differs::No;
    for (&state, &own) in states.iter().zip(target) {
        if state != own && is_base(state) && is_base(own) {
            found = found.and(Differs::One(state));
        }
    }
    found
}

impl View {
    /// Compare every row with `target`, which is of this state. `None` if
    /// cancelled through `progress`. Reads every residue once.
    pub fn compare(&self, target: &Target, progress: &Progress) -> Option<Comparison> {
        let (rows, width) = (self.rows(), self.cols());
        progress.set_total(rows as u64);
        let mut cols = vec![ColCount::default(); width];
        let mut counts = Vec::with_capacity(rows);
        let mut marks = summary_block(rows, width).map(|block| {
            let blocks = width.div_ceil(block);
            Marks {
                block,
                blocks,
                cells: Vec::with_capacity(rows * blocks),
            }
        });
        let mut residues = Vec::with_capacity(width);
        let mut filled = Vec::new();
        for row in 0..rows {
            if progress.is_cancelled() {
                return None;
            }
            residues.clear();
            self.residues(row, 0..width, &mut residues);
            if let Some(marks) = &marks {
                filled.clear();
                filled.extend(residues.chunks(marks.block).map(|chunk| {
                    let found = chunk.iter().filter(|&&residue| !is_gap(residue)).count();
                    u16::try_from(found).unwrap_or(u16::MAX)
                }));
            }
            let extent = to_states(target.bases, &mut residues);
            let mut count = RowCount {
                first: extent.start as u32,
                end: extent.end as u32,
                ..RowCount::default()
            };
            for (&state, &own) in residues.iter().zip(&target.states) {
                let both = is_base(state) && is_base(own);
                count.compared += u32::from(both);
                count.same += u32::from(both && state == own);
            }
            counts.push(count);
            if row != target.row {
                for ((col, &state), &own) in cols.iter_mut().zip(&residues).zip(&target.states) {
                    col.add(state, own);
                }
            }
            if let Some(marks) = &mut marks {
                let block = marks.block;
                let chunks = residues.chunks(block).zip(target.states.chunks(block));
                marks.cells.extend(
                    chunks
                        .zip(&filled)
                        .map(|((states, own), &residues)| Packed::of(states, own, residues)),
                );
            }
            progress.add(1);
        }
        Some(Comparison {
            revision: self.revision(),
            target: target.id,
            cols,
            rows: counts,
            marks,
        })
    }

    /// Mark `row` in cells of `per_cell` columns, over `cols` clipped to the
    /// alignment; the last cell may be narrower.
    pub fn row_marks(
        &self,
        row: usize,
        cols: Range<usize>,
        per_cell: usize,
        target: &Target,
        out: &mut Vec<Mark>,
    ) {
        out.clear();
        let cols = cols.start.min(self.cols())..cols.end.min(self.cols());
        let per_cell = per_cell.max(1);
        let mut residues = Vec::with_capacity(cols.len());
        self.residues(row, cols.clone(), &mut residues);
        for (index, chunk) in residues.chunks(per_cell).enumerate() {
            let first = cols.start + index * per_cell;
            let mut mark = Mark::default();
            for (offset, &residue) in chunk.iter().enumerate() {
                let own = target.base(first + offset);
                let both = own.is_some() && is_base(target.bases[residue as usize]);
                let base = target.difference(first + offset, residue);
                mark.add(Mark {
                    cells: 1,
                    residues: u64::from(!is_gap(residue)),
                    compared: u64::from(both),
                    differing: u64::from(base.is_some()),
                    differs: base.map_or(Differs::No, Differs::One),
                });
            }
            out.push(mark);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::msa::Alignment;
    use crate::msa::testing::{measure, run};
    use crate::progress::Progress;
    use proptest::prelude::*;

    /// Against t: a has a T for its G and an A for its last T; b has an N, an
    /// inner gap and gaps at the end; c is in lower case with U for T; d
    /// starts late and has a T for its A.
    const FIVE: &str = ">t\nACGTACGT\n>a\nACTTACGA\n>b\nNC-TAC--\n>c\nacguacgu\n>d\n--GTTCGT\n";

    fn target(aln: &Alignment, row: usize) -> Target {
        Target::of(aln, aln.row_id(row)).unwrap()
    }

    fn compared(aln: &Alignment, row: usize) -> Comparison {
        let target = target(aln, row);
        aln.view().compare(&target, &Progress::new()).unwrap()
    }

    fn counts(aln: &Alignment, with: &Comparison) -> Vec<(u32, u32)> {
        (0..aln.rows())
            .map(|row| (with.row(row).same, with.row(row).compared))
            .collect()
    }

    #[test]
    fn differences_are_between_known_bases_only() {
        let aln = Alignment::from_text(FIVE);
        let t = target(&aln, 0);
        assert_eq!(t.difference(2, b'T'), Some(b'T'));
        assert_eq!(t.difference(2, b't'), Some(b'T'));
        assert_eq!(t.difference(0, b'u'), Some(b'T'), "U is T");
        for (col, same) in [(2, b'N'), (2, b'-'), (2, b'g'), (3, b'U'), (2, b'R')] {
            assert_eq!(t.difference(col, same), None, "{}", same as char);
        }
        assert_eq!(t.difference(99, b'A'), None, "past the last column");
        assert_eq!((t.row(), t.known(), t.base(3)), (0, 8, Some(b'T')));
        assert_eq!(
            counts(&aln, &compared(&aln, 0)),
            [(8, 8), (6, 8), (4, 4), (8, 8), (5, 6)]
        );
        assert_eq!(compared(&aln, 0).row(1).differences(), 2);
    }

    #[test]
    fn an_unknown_column_of_the_target_compares_nothing() {
        let aln = Alignment::from_text(">t\nN-CA\n>a\nACCA\n");
        let t = target(&aln, 0);
        assert_eq!((t.known(), t.base(0), t.base(1)), (2, None, None));
        assert_eq!(t.difference(0, b'A'), None);
        assert_eq!(counts(&aln, &compared(&aln, 0))[1], (2, 2));
    }

    #[test]
    fn protein_letters_are_known_but_x_is_not() {
        let aln = Alignment::from_text(">t\nMKLXEF\n>a\nMRLWEF\n");
        assert_eq!(aln.alphabet(), Alphabet::Protein);
        assert_eq!(counts(&aln, &compared(&aln, 0))[1], (4, 5));
        // U is a residue of its own in a protein.
        assert_eq!(target(&aln, 0).difference(0, b'U'), Some(b'U'));
        for unknown in *b"BJXZ" {
            assert_eq!(target(&aln, 0).difference(0, unknown), None);
        }
    }

    #[test]
    fn a_stop_is_a_state_of_its_own_in_a_protein() {
        let aln = Alignment::from_text(">t\nMKLW*EF\n>a\nMKLWQEF\n>b\nMKL-*EF\n>c\nMRL*QEF\n");
        assert_eq!(aln.alphabet(), Alphabet::Protein);
        let t = target(&aln, 0);
        assert_eq!((t.known(), t.base(4)), (7, Some(b'*')));
        assert_eq!(t.difference(4, b'Q'), Some(b'Q'));
        assert_eq!(t.difference(3, b'*'), Some(b'*'));
        let all = compared(&aln, 0);
        assert_eq!(counts(&aln, &all), [(7, 7), (6, 7), (6, 6), (4, 7)]);
        assert_eq!(all.mark(1..2, 0..7).differs, Differs::One(b'Q'));
        assert_eq!(
            all.mark(3..4, 3..4).differs,
            Differs::One(b'*'),
            "one stop is not several residues"
        );
        assert_eq!(all.mark(3..4, 3..5).differs, Differs::Several);
        let dna = Alignment::from_text(">t\nACGTACGT\n>a\nAC*TACGT\n");
        assert_eq!(dna.alphabet(), Alphabet::Nucleotide);
        assert_eq!(counts(&dna, &compared(&dna, 0))[1], (7, 7));
    }

    #[test]
    fn gaps_at_the_ends_are_not_inner() {
        let aln = Alignment::from_text(FIVE);
        let found = compared(&aln, 0);
        let gaps: Vec<u32> = found.cols.iter().map(|col| col.gaps).collect();
        assert_eq!(gaps, [0, 0, 1, 0, 0, 0, 0, 0]);
        let present: Vec<u32> = found.cols.iter().map(|col| col.present).collect();
        assert_eq!(present, [2, 3, 3, 4, 4, 4, 3, 3], "the target left out");
    }

    #[test]
    fn marks_say_which_base_differs() {
        let aln = Alignment::from_text(FIVE);
        let t = target(&aln, 0);
        let mut marks = Vec::new();
        aln.view().row_marks(1, 0..8, 4, &t, &mut marks);
        let differs: Vec<Differs> = marks.iter().map(|m| m.differs).collect();
        assert_eq!(differs, [Differs::One(b'T'), Differs::One(b'A')]);
        aln.view().row_marks(1, 0..99, 8, &t, &mut marks);
        assert_eq!((marks.len(), marks[0].differs), (1, Differs::Several));
        aln.view().row_marks(2, 0..8, 4, &t, &mut marks);
        assert_eq!(
            marks,
            [
                Mark {
                    cells: 4,
                    residues: 3,
                    compared: 2,
                    differing: 0,
                    differs: Differs::No
                },
                Mark {
                    cells: 4,
                    residues: 2,
                    compared: 2,
                    differing: 0,
                    differs: Differs::No
                },
            ]
        );
        assert!(!marks[1].is_gappy(), "exactly half gaps is not gappy");
        // Rows together: a's T and A, d's T.
        let all = compared(&aln, 0);
        assert_eq!(all.block(), Some(1));
        assert_eq!(all.mark(0..5, 2..3).differs, Differs::One(b'T'));
        assert_eq!(all.mark(0..5, 0..8).differs, Differs::Several);
        assert_eq!(all.mark(2..4, 0..8).differs, Differs::No);
        assert_eq!(all.mark(9..12, 0..8), Mark::default());
    }

    #[test]
    fn a_share_is_of_the_positions_where_both_are_known() {
        // b has an N and gaps where the target has bases.
        let found = compared(&Alignment::from_text(FIVE), 0);
        let share = |rows| {
            let mark = found.mark(rows, 0..8);
            (mark.compared, mark.differing, mark.share())
        };
        assert_eq!(share(1..2), (8, 2, 25));
        assert_eq!(share(2..3), (4, 0, 0));
        assert_eq!(share(4..5), (6, 1, 17), "to the nearest percent");
        assert_eq!(
            share(1..5),
            (26, 3, 12),
            "summed over the line, not averaged"
        );
        assert_eq!(Mark::default().share(), 0);
    }

    #[test]
    fn a_target_keeps_its_sequence_through_edits() {
        let mut aln = Alignment::from_text(FIVE);
        let id = aln.row_id(2);
        assert_eq!(aln.row_of(id), Some(2));
        run(&mut aln, "delete-rows --rows 1").unwrap();
        assert_eq!(aln.row_of(id), Some(1));
        run(&mut aln, "rename --rows 2 --to other").unwrap();
        let t = Target::of(&aln, id).unwrap();
        assert_eq!((t.id(), t.row(), t.revision()), (id, 1, aln.revision()));
        run(&mut aln, "delete-rows --rows 2").unwrap();
        assert!(aln.row_of(id).is_none() && Target::of(&aln, id).is_none());
        aln.undo().unwrap();
        assert_eq!(aln.row_of(id), Some(1));
    }

    #[test]
    fn cancelled_or_unaligned_gives_nothing() {
        let ragged = Alignment::from_text(">a\nAC\n>b\nACGT\n");
        assert!(Target::of(&ragged, ragged.row_id(0)).is_none());
        let aln = Alignment::from_text(FIVE);
        let t = target(&aln, 0);
        let stop = Progress::new();
        stop.cancel();
        assert!(aln.view().compare(&t, &stop).is_none());
        let progress = Progress::new();
        let found = aln.view().compare(&t, &progress).unwrap();
        assert_eq!(progress.fraction(), Some(1.0));
        assert_eq!((found.revision(), found.target()), (0, t.id()));
    }

    #[test]
    fn a_long_comparison_takes_little_memory() {
        let row = "ACGT".repeat(250_000);
        let aln = Alignment::from_text(&format!(">a\n{row}\n>b\n{row}\n"));
        let t = target(&aln, 0);
        let (found, peak) =
            measure::peak_during(|| aln.view().compare(&t, &Progress::new()).unwrap());
        assert_eq!(found.row(1).same, 1_000_000);
        assert!(peak < 64 << 20, "held {} MB at once", peak >> 20);
    }

    proptest! {
        #[test]
        fn comparing_matches_a_plain_tally(
            (rows, cols, cells) in (1usize..=6, 1usize..=10).prop_flat_map(|(rows, cols)| {
                let cell = proptest::sample::select(b"ACGTacgtuN-.".to_vec());
                (Just(rows), Just(cols), proptest::collection::vec(cell, rows * cols))
            })
        ) {
            let mut text = String::new();
            for row in 0..rows {
                text.push_str(&format!(">{row}\n"));
                text.push_str(std::str::from_utf8(&cells[row * cols..(row + 1) * cols]).unwrap());
                text.push('\n');
            }
            let aln = Alignment::from_text(&text);
            prop_assume!(aln.alphabet() == Alphabet::Nucleotide);
            let base = |row: usize, col: usize| {
                match cells[row * cols + col].to_ascii_uppercase() {
                    b'U' => Some(b'T'),
                    letter @ (b'A' | b'C' | b'G' | b'T') => Some(letter),
                    _ => None,
                }
            };
            let gap = |row: usize, col: usize| b"-.".contains(&cells[row * cols + col]);
            let inner = |row: usize, col: usize| {
                gap(row, col)
                    && (0..col).any(|c| !gap(row, c))
                    && (col..cols).any(|c| !gap(row, c))
            };
            for t in 0..rows {
                let target = target(&aln, t);
                let found = compared(&aln, t);
                for (col, c) in found.cols.iter().enumerate() {
                    let others = || (0..rows).filter(|&row| row != t);
                    let present = others().filter(|&row| base(row, col).is_some()).count();
                    let gaps = others().filter(|&row| inner(row, col)).count();
                    let same = others()
                        .filter(|&row| base(t, col).is_some() && base(row, col) == base(t, col))
                        .count();
                    prop_assert_eq!(
                        (c.same as usize, c.present as usize, c.gaps as usize),
                        (same, present, gaps),
                        "target {} column {} of\n{}", t, col, text
                    );
                }
                for row in 0..rows {
                    let both = |col: &usize| base(t, *col).is_some() && base(row, *col).is_some();
                    let compared = (0..cols).filter(both).count();
                    let same = (0..cols).filter(both).filter(|&c| base(t, c) == base(row, c)).count();
                    let got = found.row(row);
                    prop_assert_eq!((got.same as usize, got.compared as usize), (same, compared));
                    for per_cell in 1..=cols {
                        let mut marks = Vec::new();
                        aln.view().row_marks(row, 0..cols, per_cell, &target, &mut marks);
                        for (index, mark) in marks.iter().enumerate() {
                            let block = index * per_cell..((index + 1) * per_cell).min(cols);
                            prop_assert_eq!(*mark, found.mark(row..row + 1, block));
                        }
                    }
                }
            }
        }
    }
}
