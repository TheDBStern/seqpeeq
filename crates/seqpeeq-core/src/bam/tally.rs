//! Where a window's reads differ from the reference: each read's edits,
//! and per-position counts of alleles, deletions and insertions.

use std::collections::HashMap;

use crate::bam::{Piece, Read};

/// The fewest reads a position's strongest signal needs to count.
pub const MIN_READS: u32 = 3;
/// The smallest share of a position's reads its strongest signal needs.
pub const MIN_FRACTION: f32 = 0.15;
/// The shortest clip counted, until the user picks another.
pub const MIN_CLIP: u32 = 10;

/// One way a read differs from the reference at a position.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Edit {
    /// An aligned base that is not the reference's: the read's base.
    Mismatch(u8),
    /// A deleted reference base.
    Deleted,
    /// Bases inserted just before this position.
    Inserted,
}

/// The reference's bases from `start`.
#[derive(Debug, Clone, Copy)]
pub struct RefSlice<'a> {
    pub start: u64,
    pub bases: &'a [u8],
}

impl RefSlice<'_> {
    fn at(&self, pos: u64) -> Option<u8> {
        let i = usize::try_from(pos.checked_sub(self.start)?).ok()?;
        self.bases.get(i).map(u8::to_ascii_uppercase)
    }
}

/// Walk `read`'s aligned bases, deletions and insertions, telling `each`
/// the position, the reference base there when known, the read's base
/// there (upper case, `=` resolved), and the edit (`None` for a base that
/// matches). False when neither `reference` nor the read's MD tag says
/// what the reference is: then `each` is told nothing if `need_reference`,
/// and otherwise every reference base is unknown, so no base mismatches.
/// A read without SEQ tells `each` nothing.
fn walk(
    read: &Read,
    reference: Option<RefSlice<'_>>,
    need_reference: bool,
    mut each: impl FnMut(u64, Option<u8>, Option<u8>, Option<Edit>),
) -> bool {
    if read.seq.is_empty() {
        return false;
    }
    let md: Option<HashMap<u64, u8>> = match reference {
        Some(_) => None,
        None => read.md_reference().map(|bases| bases.into_iter().collect()),
    };
    let known = reference.is_some() || md.is_some();
    if !known && need_reference {
        return false;
    }
    let ref_at = |pos: u64| match (&reference, &md) {
        (Some(r), _) => r.at(pos),
        (None, Some(m)) => m.get(&pos).copied(),
        (None, None) => None,
    };
    let pieces = read.pieces();
    for (k, piece) in pieces.iter().enumerate() {
        match *piece {
            Piece::Base { pos, base } => {
                let r = ref_at(pos);
                // `=` is SEQ's way of saying "as the reference".
                let base = match base.map(|b| b.to_ascii_uppercase()) {
                    Some(b'=') => r,
                    b => b,
                };
                // Only a definite base against a definite base is a
                // mismatch: an N or other ambiguity code on either side is
                // not.
                let edit = match (base, r) {
                    (Some(b), Some(r)) if b != r && slot(b).is_some() && slot(r).is_some() => {
                        Some(Edit::Mismatch(b))
                    }
                    _ => None,
                };
                each(pos, r, base, edit);
            }
            Piece::Deleted { pos } => each(pos, ref_at(pos), None, Some(Edit::Deleted)),
            // Inserted bases count only where the read goes on with a base
            // or a deletion: not before a skip, a clip or the read's end,
            // where the read does not cover the position.
            Piece::Inserted { before, .. }
                if matches!(
                    pieces.get(k + 1),
                    Some(Piece::Base { pos, .. } | Piece::Deleted { pos }) if *pos == before
                ) =>
            {
                each(before, None, None, Some(Edit::Inserted));
            }
            Piece::Inserted { .. } => {}
            Piece::Skipped { .. } | Piece::Clipped { .. } => {}
        }
    }
    known
}

/// Where one read differs from the reference, in the order its CIGAR gives:
/// one entry per deleted base, one per insertion. `None` when neither the
/// reference nor its MD tag says what the reference is.
pub type ReadEdits = Option<Vec<(u64, Edit)>>;

/// Where `read` differs from the reference.
#[cfg(test)]
pub fn edits(read: &Read, reference: Option<RefSlice<'_>>) -> ReadEdits {
    let mut out = Vec::new();
    walk(read, reference, true, |pos, _, _, edit| {
        if let Some(edit) = edit {
            out.push((pos, edit));
        }
    })
    .then_some(out)
}

/// What the reads say at one position.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Counts {
    /// The reference base, upper case, when known.
    pub reference: Option<u8>,
    /// Reads with an aligned base here.
    pub aligned: u32,
    /// Reads by their base here: A, C, G, T. Reads with another base
    /// (an N, say) count only in `aligned`.
    pub bases: [u32; 4],
    /// Reads with this base deleted.
    pub deleted: u32,
    /// Reads with bases inserted just before this position.
    pub inserted: u32,
}

/// The slot of `base` in [`Counts::bases`], when it is A, C, G or T.
fn slot(base: u8) -> Option<usize> {
    b"ACGT".iter().position(|&x| x == base)
}

impl Counts {
    /// Reads with a base that is not the reference's, by base: none
    /// where the reference base is unknown or not A, C, G or T.
    pub fn alt(&self) -> [u32; 4] {
        match self.reference.and_then(slot) {
            Some(k) => {
                let mut alt = self.bases;
                alt[k] = 0;
                alt
            }
            None => [0; 4],
        }
    }

    /// Reads with the reference base here.
    #[cfg(test)]
    pub fn matching(&self) -> u32 {
        self.reference.and_then(slot).map_or(0, |k| self.bases[k])
    }

    /// Reads with an aligned base other than A, C, G or T here.
    pub fn other(&self) -> u32 {
        self.aligned - self.bases.iter().sum::<u32>()
    }

    /// Reads with a base or a deletion here: what fractions are of.
    #[cfg(test)]
    pub fn depth(&self) -> u32 {
        self.aligned + self.deleted
    }
}

/// What every read is estimated to say at one position: from a sample,
/// the reads kept, each counted as the reads it stands for; otherwise the
/// counts themselves.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Estimate {
    pub reference: Option<u8>,
    pub aligned: f64,
    /// By base: A, C, G, T.
    pub bases: [f64; 4],
    /// With an aligned base other than A, C, G or T.
    pub other: f64,
    pub deleted: f64,
    pub inserted: f64,
}

impl Estimate {
    /// Reads with a base that is not the reference's, by base.
    pub fn alt(&self) -> [f64; 4] {
        match self.reference.and_then(slot) {
            Some(k) => {
                let mut alt = self.bases;
                alt[k] = 0.0;
                alt
            }
            None => [0.0; 4],
        }
    }

    /// Reads with a base or a deletion here.
    pub fn depth(&self) -> f64 {
        self.aligned + self.deleted
    }
}

/// A sample's counts with each read counted as the reads it stands for.
#[derive(Debug, Clone, PartialEq)]
struct Weighted {
    aligned: Vec<f32>,
    bases: Vec<[f32; 4]>,
    /// Kept apart rather than taken from `aligned`, which rounding would
    /// leave a little off.
    other: Vec<f32>,
    deleted: Vec<f32>,
    deletion_starts: Vec<f32>,
    inserted: Vec<f32>,
}

impl Weighted {
    fn new(n: usize) -> Self {
        Weighted {
            aligned: vec![0.0; n],
            bases: vec![[0.0; 4]; n],
            other: vec![0.0; n],
            deleted: vec![0.0; n],
            deletion_starts: vec![0.0; n],
            inserted: vec![0.0; n],
        }
    }
}

/// What a [`Signal`] is: reads with another base, with an insertion or
/// deletion, or clipped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SignalKind {
    Snp,
    Indel,
    Clip,
}

/// A position's strongest departure from the reference.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Signal {
    pub pos: u64,
    /// Its share of the reads with a base or a deletion there.
    pub fraction: f32,
    pub kind: SignalKind,
}

/// One clipped end of a counted read: where it counts (the read's first
/// aligned base for a clip at its start, its last for one at its end),
/// how many bases it clips, soft and hard together, and the reads it
/// stands for.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Clip {
    pos: u64,
    len: u32,
    weight: f32,
}

/// How far the reads differ from the reference over a stretch.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Summary {
    /// Mismatches per aligned base.
    pub mismatch_rate: f64,
    /// Deletions and insertions per 1,000 aligned bases.
    pub indels_per_kb: f64,
}

/// Per-position counts over `start..=end` of a window's counted reads.
#[derive(Debug, Clone, PartialEq)]
pub struct Tally {
    start: u64,
    /// The reference base, upper case, or 0 when unknown.
    reference: Vec<u8>,
    aligned: Vec<u32>,
    bases: Vec<[u32; 4]>,
    deleted: Vec<u32>,
    deletion_starts: Vec<u32>,
    inserted: Vec<u32>,
    /// Every clip of the counted reads in the stretch, whatever its
    /// length, by position: the shortest counted is picked when asked.
    clips: Vec<Clip>,
    /// From a sample: the counts with each read weighted.
    weighted: Option<Box<Weighted>>,
}

impl Tally {
    /// Count `reads` (those that count towards coverage) over `start..=end`.
    /// `None` without `reference` when no counted read's MD tag said what
    /// the reference is.
    #[cfg(test)]
    pub fn of(
        reads: &[Read],
        reference: Option<RefSlice<'_>>,
        start: u64,
        end: u64,
    ) -> Option<Tally> {
        Self::count(reads, None, reference, start, end, None)
    }

    /// Count `reads` (those that count towards coverage) over `start..=end`,
    /// and find each read's [`ReadEdits`], from one walk of each read. The
    /// tally is `None` without `reference` when no counted read's MD tag
    /// said what the reference is.
    /// With `weights` (a sample's), read `i` also counts as `weights[i]`
    /// reads towards the [`Tally::estimate`]s.
    pub fn with_edits(
        reads: &[Read],
        weights: Option<&[f32]>,
        reference: Option<RefSlice<'_>>,
        start: u64,
        end: u64,
    ) -> (Option<Tally>, Vec<ReadEdits>) {
        let mut all = Vec::with_capacity(reads.len());
        let tally = Self::count(reads, weights, reference, start, end, Some(&mut all));
        (tally, all)
    }

    /// Count `reads` as [`Tally::with_edits`] does, pushing each read's edits onto
    /// `edits` when given.
    fn count(
        reads: &[Read],
        weights: Option<&[f32]>,
        reference: Option<RefSlice<'_>>,
        start: u64,
        end: u64,
        mut edits: Option<&mut Vec<ReadEdits>>,
    ) -> Option<Tally> {
        let n = usize::try_from((end + 1).saturating_sub(start)).unwrap_or(0);
        let mut t = Tally {
            start,
            reference: vec![0; n],
            aligned: vec![0; n],
            bases: vec![[0; 4]; n],
            deleted: vec![0; n],
            deletion_starts: vec![0; n],
            inserted: vec![0; n],
            clips: Vec::new(),
            weighted: weights.map(|_| Box::new(Weighted::new(n))),
        };
        if let Some(r) = reference {
            for (i, b) in t.reference.iter_mut().enumerate() {
                *b = r.at(start + i as u64).unwrap_or(0);
            }
        }
        let mut any = false;
        for (k, read) in reads.iter().enumerate() {
            let weight = weights.and_then(|w| w.get(k)).copied().unwrap_or(1.0);
            let counts = read.counts();
            if !counts && edits.is_none() {
                continue;
            }
            if counts {
                t.note_clips(read, weight);
            }
            let mut mine = Vec::new();
            let mut last_deleted = None;
            // A read whose MD tag is missing still counts towards depth,
            // and its bases are compared with the reference base other
            // reads' MD tags give.
            let known = walk(read, reference, !counts, |pos, r, base, edit| {
                if edits.is_some()
                    && let Some(edit) = edit
                {
                    mine.push((pos, edit));
                }
                if !counts {
                    return;
                }
                // Noted even outside the stretch, so that a deletion begun
                // before it is not counted as a new one at its start.
                let continues =
                    edit == Some(Edit::Deleted) && last_deleted == Some(pos.wrapping_sub(1));
                if edit == Some(Edit::Deleted) {
                    last_deleted = Some(pos);
                }
                let Some(i) = t.index(pos) else {
                    return;
                };
                if let Some(r) = r
                    && t.reference[i] == 0
                {
                    t.reference[i] = r;
                }
                let w = t.weighted.as_deref_mut();
                match edit {
                    None | Some(Edit::Mismatch(_)) => {
                        t.aligned[i] += 1;
                        let k = base.and_then(slot);
                        if let Some(k) = k {
                            t.bases[i][k] += 1;
                        }
                        if let Some(w) = w {
                            w.aligned[i] += weight;
                            match k {
                                Some(k) => w.bases[i][k] += weight,
                                None => w.other[i] += weight,
                            }
                        }
                    }
                    Some(Edit::Deleted) => {
                        t.deleted[i] += 1;
                        if !continues {
                            t.deletion_starts[i] += 1;
                        }
                        if let Some(w) = w {
                            w.deleted[i] += weight;
                            if !continues {
                                w.deletion_starts[i] += weight;
                            }
                        }
                    }
                    Some(Edit::Inserted) => {
                        t.inserted[i] += 1;
                        if let Some(w) = w {
                            w.inserted[i] += weight;
                        }
                    }
                }
            });
            any |= counts && known;
            if let Some(edits) = edits.as_deref_mut() {
                edits.push(known.then_some(mine));
            }
        }
        t.clips.sort_by_key(|c| c.pos);
        (any || reference.is_some()).then_some(t)
    }

    /// Note `read`'s clips that fall in the stretch, each standing for
    /// `weight` reads. A read without an aligned base has no place for
    /// them, and one without SEQ adds nothing to depth, so neither adds a
    /// clip. A clip counts at the read's first (or last) aligned base,
    /// past any skip or deletion beside it. One clipped at both ends
    /// of a single base counts once there, with its longer clip.
    fn note_clips(&mut self, read: &Read, weight: f32) {
        let placed = read
            .cigar
            .iter()
            .any(|(op, _)| matches!(op, 'M' | '=' | 'X'));
        if !placed || read.seq.is_empty() {
            return;
        }
        let (lead, trail) = read.clip_lengths();
        let len = |n: u64| u32::try_from(n).unwrap_or(u32::MAX);
        // Skips and deletions between a clip and the read's first (or
        // last) base: the clip counts past them, at that base.
        let skipped = |ops: &mut dyn Iterator<Item = &(char, u32)>| -> u64 {
            ops.skip_while(|(op, _)| matches!(op, 'S' | 'H'))
                .take_while(|(op, _)| !matches!(op, 'M' | '=' | 'X'))
                .filter(|(op, _)| matches!(op, 'N' | 'D'))
                .map(|&(_, n)| u64::from(n))
                .sum()
        };
        let first = read.start + skipped(&mut read.cigar.iter());
        let last = read
            .end
            .saturating_sub(skipped(&mut read.cigar.iter().rev()));
        let mut ends = Vec::with_capacity(2);
        if first == last && lead > 0 && trail > 0 {
            ends.push((first, lead.max(trail)));
        } else {
            if lead > 0 {
                ends.push((first, lead));
            }
            if trail > 0 {
                ends.push((last, trail));
            }
        }
        for (pos, n) in ends {
            if self.index(pos).is_some() {
                self.clips.push(Clip {
                    pos,
                    len: len(n),
                    weight,
                });
            }
        }
    }

    fn index(&self, pos: u64) -> Option<usize> {
        let i = usize::try_from(pos.checked_sub(self.start)?).ok()?;
        (i < self.aligned.len()).then_some(i)
    }

    /// The counts at `pos`; `None` outside the tally's stretch.
    pub fn counts(&self, pos: u64) -> Option<Counts> {
        let i = self.index(pos)?;
        Some(Counts {
            reference: (self.reference[i] != 0).then_some(self.reference[i]),
            aligned: self.aligned[i],
            bases: self.bases[i],
            deleted: self.deleted[i],
            inserted: self.inserted[i],
        })
    }

    /// Reads clipped at `pos` by at least `min_clip` bases: how many of
    /// the counted reads, and the estimate for every read (the same
    /// without a sample). The weights are summed as the other estimates'
    /// are, in `f32` and read order, so that equal reads tie exactly.
    pub fn clipped(&self, pos: u64, min_clip: u32) -> (u32, f64) {
        let from = self.clips.partition_point(|c| c.pos < pos);
        let to = self.clips.partition_point(|c| c.pos <= pos);
        let (n, sum) = self.clips[from..to]
            .iter()
            .filter(|c| c.len >= min_clip)
            .fold((0, 0.0f32), |(n, sum), c| (n + 1, sum + c.weight));
        (n, f64::from(sum))
    }

    /// Whether the [`Tally::estimate`]s are weighted from a sample.
    pub fn is_estimate(&self) -> bool {
        self.weighted.is_some()
    }

    /// What every read is estimated to say at `pos`; `None` outside the
    /// tally's stretch.
    pub fn estimate(&self, pos: u64) -> Option<Estimate> {
        let c = self.counts(pos)?;
        let Some(w) = &self.weighted else {
            return Some(Estimate {
                reference: c.reference,
                aligned: f64::from(c.aligned),
                bases: c.bases.map(f64::from),
                other: f64::from(c.other()),
                deleted: f64::from(c.deleted),
                inserted: f64::from(c.inserted),
            });
        };
        let i = self.index(pos)?;
        Some(Estimate {
            reference: c.reference,
            aligned: f64::from(w.aligned[i]),
            bases: w.bases[i].map(f64::from),
            other: f64::from(w.other[i]),
            deleted: f64::from(w.deleted[i]),
            inserted: f64::from(w.inserted[i]),
        })
    }

    /// The signal at `pos`, counting clips of at least `min_clip` bases,
    /// when it clears [`MIN_READS`] and [`MIN_FRACTION`]: the departure
    /// with the most (estimated) reads among those with [`MIN_READS`]
    /// reads counted, as a share of the (estimated) depth. On a tie an
    /// indel wins, then a clip, then a SNP.
    /// `clipped` is [`Tally::clipped`] at `pos`, found by the caller.
    fn signal(&self, pos: u64, clipped: (u32, f64)) -> Option<Signal> {
        let c = self.counts(pos)?;
        // Most positions have no departure with enough reads: done.
        let snp = c.alt().into_iter().max().unwrap_or(0);
        if snp.max(c.deleted).max(c.inserted).max(clipped.0) < MIN_READS {
            return None;
        }
        let e = self.estimate(pos)?;
        let depth = e.depth();
        if depth <= 0.0 {
            return None;
        }
        let (alt, estimated) = (c.alt(), e.alt());
        let (clips, clips_estimated) = clipped;
        let candidates = [
            (c.deleted, e.deleted, SignalKind::Indel),
            (c.inserted, e.inserted, SignalKind::Indel),
            (clips, clips_estimated, SignalKind::Clip),
        ]
        .into_iter()
        .chain((0..4).map(|k| (alt[k], estimated[k], SignalKind::Snp)));
        let (top, kind) =
            candidates
                .filter(|&(n, _, _)| n >= MIN_READS)
                .fold(None, |best, (_, n, kind)| match best {
                    Some((most, _)) if most >= n => best,
                    _ => Some((n, kind)),
                })?;
        let fraction = (top / depth) as f32;
        (fraction >= MIN_FRACTION).then_some(Signal {
            pos,
            fraction,
            kind,
        })
    }

    /// The part of `a..=b` the tally covers; `None` when it covers none.
    fn within(&self, a: u64, b: u64) -> Option<std::ops::RangeInclusive<u64>> {
        let last = self.start + (self.aligned.len() as u64).checked_sub(1)?;
        let (a, b) = (a.max(self.start), b.min(last));
        (a <= b).then_some(a..=b)
    }

    /// The strongest qualifying signal in `a..=b`, counting clips of at
    /// least `min_clip` bases, the first on a tie.
    pub fn strongest(&self, a: u64, b: u64, min_clip: u32) -> Option<Signal> {
        self.signals(a, b, min_clip)
            .fold(None, |best: Option<Signal>, s| match best {
                Some(best) if best.fraction >= s.fraction => Some(best),
                _ => Some(s),
            })
    }

    /// How many positions in `a..=b` have a qualifying signal, counting
    /// clips of at least `min_clip` bases.
    pub fn qualifying(&self, a: u64, b: u64, min_clip: u32) -> usize {
        self.signals(a, b, min_clip).count()
    }

    /// The qualifying signals in `a..=b`, in order, counting clips of at
    /// least `min_clip` bases: the clips there are walked once, alongside.
    fn signals(&self, a: u64, b: u64, min_clip: u32) -> impl Iterator<Item = Signal> + '_ {
        let range = self.within(a, b);
        let clips = match &range {
            Some(range) => {
                let from = self.clips.partition_point(|c| c.pos < *range.start());
                let to = self.clips.partition_point(|c| c.pos <= *range.end());
                &self.clips[from..to]
            }
            None => &[][..],
        };
        let mut k = 0;
        range.into_iter().flatten().filter_map(move |pos| {
            // Summed as `clipped` sums them.
            let (mut n, mut sum) = (0, 0.0f32);
            while let Some(clip) = clips.get(k).filter(|c| c.pos <= pos) {
                if clip.pos == pos && clip.len >= min_clip {
                    (n, sum) = (n + 1, sum + clip.weight);
                }
                k += 1;
            }
            self.signal(pos, (n, f64::from(sum)))
        })
    }

    /// Mismatch and indel rates over `a..=b`: mismatches per aligned base
    /// where the reference base is A, C, G or T, indels per aligned base
    /// anywhere. `None` with no aligned base where the reference is known.
    pub fn summary(&self, a: u64, b: u64) -> Option<Summary> {
        let (mut aligned, mut compared, mut mismatches, mut indels) = (0.0, 0.0, 0.0, 0.0);
        for pos in self.within(a, b)? {
            let (Some(i), Some(e)) = (self.index(pos), self.estimate(pos)) else {
                continue;
            };
            aligned += e.aligned;
            if e.reference.and_then(slot).is_some() {
                compared += e.aligned;
            }
            mismatches += e.alt().iter().sum::<f64>();
            let starts = match &self.weighted {
                Some(w) => f64::from(w.deletion_starts[i]),
                None => f64::from(self.deletion_starts[i]),
            };
            indels += starts + e.inserted;
        }
        (compared > 0.0).then_some(Summary {
            mismatch_rate: mismatches / compared,
            indels_per_kb: indels * 1000.0 / aligned,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam::Read;

    const REF: RefSlice<'static> = RefSlice {
        start: 1,
        bases: &[b'A'; 400],
    };

    fn read(start: u64, cigar: &[(char, u32)], seq: &str, md: Option<&str>) -> Read {
        let span: u64 = cigar
            .iter()
            .filter(|(op, _)| matches!(op, 'M' | 'D' | 'N' | '=' | 'X'))
            .map(|&(_, n)| u64::from(n))
            .sum();
        Read {
            start,
            end: start + span - 1,
            cigar: cigar.to_vec(),
            seq: seq.as_bytes().to_vec(),
            md: md.map(str::to_string),
            ..Default::default()
        }
    }

    /// `len` aligned bases of `A` from `start`, with `base` at each of `at`.
    fn with(start: u64, len: u32, at: &[(u64, u8)]) -> Read {
        let mut seq = vec![b'A'; len as usize];
        for &(pos, base) in at {
            seq[(pos - start) as usize] = base;
        }
        read(
            start,
            &[('M', len)],
            std::str::from_utf8(&seq).unwrap(),
            None,
        )
    }

    /// `len` bases from `start` with position `gone` deleted.
    fn deleting(start: u64, len: u32, gone: u64) -> Read {
        let before = (gone - start) as u32;
        let after = len - before;
        read(
            start,
            &[('M', before), ('D', 1), ('M', after)],
            &"A".repeat(len as usize),
            None,
        )
    }

    fn reads(n: usize, f: impl Fn(usize) -> Read) -> Vec<Read> {
        (0..n).map(f).collect()
    }

    #[test]
    fn edits_from_a_reference_slice() {
        let r = read(11, &[('M', 5)], "AACAA", None);
        assert_eq!(edits(&r, Some(REF)), Some(vec![(13, Edit::Mismatch(b'C'))]));
    }

    #[test]
    fn edits_from_md_without_a_reference() {
        let r = read(11, &[('M', 5)], "AACAA", Some("2A2"));
        assert_eq!(edits(&r, None), Some(vec![(13, Edit::Mismatch(b'C'))]));
        let bare = read(11, &[('M', 5)], "AACAA", None);
        assert_eq!(edits(&bare, None), None);
    }

    #[test]
    fn edits_include_deletions_and_insertions() {
        let d = read(11, &[('M', 2), ('D', 2), ('M', 2)], "AAAA", Some("2^AA2"));
        assert_eq!(
            edits(&d, None),
            Some(vec![(13, Edit::Deleted), (14, Edit::Deleted)])
        );
        let i = read(11, &[('M', 2), ('I', 1), ('M', 2)], "AACAA", None);
        assert_eq!(edits(&i, Some(REF)), Some(vec![(13, Edit::Inserted)]));
    }

    #[test]
    fn n_bases_are_not_mismatches() {
        let r = read(11, &[('M', 5)], "AANAA", None);
        assert_eq!(edits(&r, Some(REF)), Some(vec![]));
    }

    #[test]
    fn iupac_read_bases_are_not_mismatches() {
        let r = read(11, &[('M', 5)], "AARYA", None);
        assert_eq!(edits(&r, Some(REF)), Some(vec![]));
    }

    #[test]
    fn an_unknown_reference_base_has_no_mismatches() {
        let mut bases = [b'A'; 10];
        bases[2] = b'N';
        let reference = Some(RefSlice {
            start: 1,
            bases: &bases,
        });
        let r = with(1, 5, &[(4, b'C')]);
        assert_eq!(edits(&r, reference), Some(vec![(4, Edit::Mismatch(b'C'))]));
        let rs = reads(10, |_| with(1, 5, &[]));
        let t = Tally::of(&rs, reference, 1, 5).unwrap();
        let c = t.counts(3).unwrap();
        assert_eq!((c.reference, c.aligned), (Some(b'N'), 10));
        assert_eq!(c.alt(), [0; 4]);
        assert_eq!(c.bases, [10, 0, 0, 0], "the reads' bases are still counted");
        assert_eq!(t.strongest(1, 5, MIN_CLIP), None);
        assert_eq!(t.summary(1, 5).unwrap().mismatch_rate, 0.0);
    }

    #[test]
    fn matching_counts_only_reads_with_the_reference_base() {
        let rs = reads(10, |i| match i {
            0..4 => with(1, 5, &[(3, b'N')]),
            4..6 => with(1, 5, &[(3, b'=')]),
            _ => with(1, 5, &[]),
        });
        let t = Tally::of(&rs, Some(REF), 1, 5).unwrap();
        let c = t.counts(3).unwrap();
        assert_eq!((c.aligned, c.matching()), (10, 6));
        assert_eq!(c.other(), 4, "the N reads");
    }

    #[test]
    fn an_insertion_past_the_reads_end_is_not_counted() {
        let trailing = read(1, &[('M', 5), ('I', 2), ('S', 3)], "AAAAACCGGG", None);
        let leading = read(1, &[('I', 2), ('M', 5)], "CCAAAAA", None);
        assert_eq!(edits(&trailing, Some(REF)), Some(vec![]));
        assert_eq!(edits(&leading, Some(REF)), Some(vec![(1, Edit::Inserted)]));
        let t = Tally::of(&[trailing, leading], Some(REF), 1, 10).unwrap();
        assert_eq!(t.counts(6).unwrap().inserted, 0);
        assert_eq!(t.counts(1).unwrap().inserted, 1);
    }

    #[test]
    fn an_insertion_before_a_skip_is_not_counted() {
        let spliced = read(
            1,
            &[('M', 5), ('I', 2), ('N', 100), ('M', 5)],
            "AAAAACCAAAAA",
            None,
        );
        assert_eq!(edits(&spliced, Some(REF)), Some(vec![]));
        let t = Tally::of(&[spliced], Some(REF), 1, 200).unwrap();
        assert_eq!(t.counts(6).unwrap().inserted, 0);
    }

    #[test]
    fn an_insertion_before_a_deletion_is_counted() {
        let r = read(
            1,
            &[('M', 5), ('I', 2), ('D', 1), ('M', 5)],
            "AAAAACCAAAAA",
            None,
        );
        assert_eq!(
            edits(&r, Some(REF)),
            Some(vec![(6, Edit::Inserted), (6, Edit::Deleted)])
        );
    }

    #[test]
    fn tally_counts_alleles_by_base() {
        let rs = reads(10, |i| match i {
            0..4 => with(1, 5, &[(3, b'C')]),
            4..6 => with(1, 5, &[(3, b'G')]),
            _ => with(1, 5, &[]),
        });
        let t = Tally::of(&rs, Some(REF), 1, 5).unwrap();
        assert_eq!(
            t.counts(3),
            Some(Counts {
                reference: Some(b'A'),
                aligned: 10,
                bases: [4, 4, 2, 0],
                deleted: 0,
                inserted: 0,
            })
        );
        assert_eq!(
            t.strongest(1, 5, MIN_CLIP),
            Some(Signal {
                pos: 3,
                fraction: 0.4,
                kind: SignalKind::Snp
            })
        );
    }

    #[test]
    fn floors_need_three_reads_and_fifteen_percent() {
        let c_at_3 = |n: usize, of: usize| {
            reads(of, move |i| {
                with(1, 5, if i < n { &[(3, b'C')] } else { &[] })
            })
        };
        let two = Tally::of(&c_at_3(2, 10), Some(REF), 1, 5).unwrap();
        assert_eq!(two.strongest(1, 5, MIN_CLIP), None, "20%, but only 2 reads");
        let thin = Tally::of(&c_at_3(4, 30), Some(REF), 1, 5).unwrap();
        assert_eq!(thin.strongest(1, 5, MIN_CLIP), None, "13%");
        let enough = Tally::of(&c_at_3(5, 30), Some(REF), 1, 5).unwrap();
        assert!(enough.strongest(1, 5, MIN_CLIP).is_some(), "17%");
    }

    #[test]
    fn indel_wins_a_tie() {
        let rs = reads(10, |i| match i {
            0..4 => with(1, 5, &[(3, b'C')]),
            4..8 => deleting(1, 5, 3),
            _ => with(1, 5, &[]),
        });
        let t = Tally::of(&rs, Some(REF), 1, 10).unwrap();
        let s = t.strongest(1, 10, MIN_CLIP).unwrap();
        assert_eq!((s.pos, s.kind), (3, SignalKind::Indel));
    }

    /// `len` aligned bases of `A` from `start` after a leading clip of
    /// `lead` soft-clipped bases, then a trailing one of `trail`.
    fn clipped(start: u64, lead: u32, len: u32, trail: u32) -> Read {
        let mut cigar = Vec::new();
        if lead > 0 {
            cigar.push(('S', lead));
        }
        cigar.push(('M', len));
        if trail > 0 {
            cigar.push(('S', trail));
        }
        read(
            start,
            &cigar,
            &"A".repeat((lead + len + trail) as usize),
            None,
        )
    }

    #[test]
    fn clips_count_at_the_reads_first_and_last_aligned_base() {
        // 6 reads 1-20 clipped after 20; 4 reads 21-40 clipped before 21;
        // 10 plain reads 1-40.
        let rs = reads(20, |i| match i {
            0..6 => clipped(1, 0, 20, 15),
            6..10 => clipped(21, 15, 20, 0),
            _ => clipped(1, 0, 40, 0),
        });
        let t = Tally::of(&rs, Some(REF), 1, 40).unwrap();
        assert_eq!(t.clipped(20, MIN_CLIP), (6, 6.0));
        assert_eq!(t.clipped(21, MIN_CLIP), (4, 4.0));
        assert_eq!(t.clipped(19, MIN_CLIP), (0, 0.0));
        assert_eq!(t.clipped(20, 16), (0, 0.0), "15-base clips are under 16");
        let s = t.strongest(1, 40, MIN_CLIP).unwrap();
        assert_eq!((s.pos, s.kind), (20, SignalKind::Clip));
        assert_eq!(s.fraction, 6.0 / 16.0);
        assert_eq!(t.strongest(1, 40, 16), None);
        assert_eq!(t.qualifying(1, 40, MIN_CLIP), 2);
    }

    #[test]
    fn hard_clips_count_and_a_read_counts_once_where_both_ends_meet() {
        let hard = read(5, &[('H', 30), ('M', 10)], &"A".repeat(10), None);
        let one = clipped(5, 12, 1, 12);
        let t = Tally::of(&[hard, one], Some(REF), 1, 40).unwrap();
        assert_eq!(t.clipped(5, MIN_CLIP), (2, 2.0));
        let t = Tally::of(&reads(3, |_| clipped(5, 12, 1, 12)), Some(REF), 1, 40).unwrap();
        let s = t.strongest(1, 40, MIN_CLIP).unwrap();
        assert_eq!((s.kind, s.fraction), (SignalKind::Clip, 1.0));
    }

    #[test]
    fn a_clip_beside_a_skip_counts_at_the_reads_first_or_last_base() {
        let a = |n: u32| "A".repeat(n as usize);
        // Clipped, then a skip of 5 before bases 6-25.
        let lead = read(1, &[('S', 15), ('N', 5), ('M', 20)], &a(35), None);
        // Bases 1-20, a skip of 50, then clipped.
        let trail = read(1, &[('M', 20), ('N', 50), ('S', 15)], &a(35), None);
        let rs = reads(5, |i| match i {
            0..3 => lead.clone(),
            _ => trail.clone(),
        });
        let t = Tally::of(&rs, Some(REF), 1, 100).unwrap();
        assert_eq!(t.clipped(1, MIN_CLIP), (0, 0.0), "the skip has no depth");
        assert_eq!(t.clipped(70, MIN_CLIP), (0, 0.0), "the skip has no depth");
        assert_eq!(t.clipped(6, MIN_CLIP), (3, 3.0));
        assert_eq!(t.clipped(20, MIN_CLIP), (2, 2.0));
        let s = t.strongest(1, 100, MIN_CLIP).unwrap();
        assert!(s.fraction <= 1.0, "{s:?}");
    }

    #[test]
    fn a_clip_beside_a_deletion_counts_at_the_reads_first_or_last_base() {
        let a = |n: u32| "A".repeat(n as usize);
        // Clipped, then 1-5 deleted before bases 6-25.
        let lead = read(1, &[('S', 15), ('D', 5), ('M', 20)], &a(35), None);
        // Bases 1-20, 21-25 deleted, then clipped.
        let trail = read(1, &[('M', 20), ('D', 5), ('S', 15)], &a(35), None);
        // A deletion alone between clips has no base to count at.
        let bare = read(1, &[('S', 15), ('D', 5), ('S', 15)], &a(30), None);
        let t = Tally::of(&[lead, trail, bare], Some(REF), 1, 100).unwrap();
        assert_eq!(t.clipped(1, MIN_CLIP), (0, 0.0));
        assert_eq!(t.clipped(25, MIN_CLIP), (0, 0.0));
        assert_eq!(t.clipped(5, MIN_CLIP), (0, 0.0));
        assert_eq!(t.clipped(6, MIN_CLIP), (1, 1.0));
        assert_eq!(t.clipped(20, MIN_CLIP), (1, 1.0));
    }

    #[test]
    fn uncounted_reads_and_clips_outside_the_stretch_add_nothing() {
        let mut dup = clipped(1, 0, 20, 15);
        dup.flags = 0x400;
        let outside = clipped(41, 15, 10, 0);
        let t = Tally::of(&[dup, outside], Some(REF), 1, 40).unwrap();
        assert_eq!((t.clipped(20, 1), t.clipped(41, 1)), ((0, 0.0), (0, 0.0)));
    }

    #[test]
    fn ties_go_to_indels_then_clips_then_snps() {
        // At 20: 4 reads with C, 4 clipped after 20, 4 deleting 20, 4 plain.
        let at_20 = |deletions: bool| {
            reads(16, move |i| match i {
                0..4 => with(1, 30, &[(20, b'C')]),
                4..8 => clipped(1, 0, 20, 15),
                8..12 if deletions => deleting(1, 30, 20),
                _ => with(1, 30, &[]),
            })
        };
        let t = Tally::of(&at_20(true), Some(REF), 1, 30).unwrap();
        assert_eq!(
            t.strongest(20, 20, MIN_CLIP).unwrap().kind,
            SignalKind::Indel
        );
        let t = Tally::of(&at_20(false), Some(REF), 1, 30).unwrap();
        assert_eq!(
            t.strongest(20, 20, MIN_CLIP).unwrap().kind,
            SignalKind::Clip
        );
    }

    #[test]
    fn sampled_ties_keep_their_order_with_fractional_weights() {
        // Three reads with C at 10 and three clipped after 10, each
        // standing for 10/3 reads, beside ten plain reads: a tie the clip
        // wins.
        let rs = reads(16, |i| match i {
            0..3 => with(1, 20, &[(10, b'C')]),
            3..6 => clipped(1, 0, 10, 15),
            _ => with(1, 20, &[]),
        });
        let w: Vec<f32> = (0..16)
            .map(|i| if i < 6 { 10.0 / 3.0 } else { 1.0 })
            .collect();
        let t = weighted(&rs, &w);
        assert_eq!(t.clipped(10, MIN_CLIP).1, t.estimate(10).unwrap().bases[1]);
        assert_eq!(
            t.strongest(10, 10, MIN_CLIP).unwrap().kind,
            SignalKind::Clip
        );
        // Ten reads deleting 10 and ten clipped after 10, each standing for
        // 1.2 reads: a tie the indel wins.
        let rs = reads(20, |i| match i {
            0..10 => deleting(1, 20, 10),
            _ => clipped(1, 0, 10, 15),
        });
        let t = weighted(&rs, &[1.2; 20]);
        assert_eq!(t.clipped(10, MIN_CLIP).1, t.estimate(10).unwrap().deleted);
        assert_eq!(
            t.strongest(10, 10, MIN_CLIP).unwrap().kind,
            SignalKind::Indel
        );
    }

    #[test]
    fn a_sampled_clip_pile_up_needs_three_sampled_reads() {
        // `n` reads clipped after 10 weighing 10 each, 8 plain reads
        // weighing 1, from 1 to 20.
        let sample = |n: usize| {
            let rs = reads(n + 8, |i| {
                if i < n {
                    clipped(1, 0, 10, 15)
                } else {
                    with(1, 20, &[])
                }
            });
            let w: Vec<f32> = (0..n + 8).map(|i| if i < n { 10.0 } else { 1.0 }).collect();
            weighted(&rs, &w)
        };
        let two = sample(2);
        assert_eq!(two.clipped(10, MIN_CLIP), (2, 20.0));
        assert_eq!(two.strongest(1, 20, MIN_CLIP), None);
        let three = sample(3);
        let s = three.strongest(1, 20, MIN_CLIP).unwrap();
        assert_eq!((s.pos, s.kind), (10, SignalKind::Clip));
        assert_eq!(s.fraction, 30.0 / 38.0);
    }

    #[test]
    fn qualifying_counts_positions() {
        let rs = reads(10, |_| with(1, 5, &[(1, b'C'), (2, b'G'), (4, b'T')]));
        let t = Tally::of(&rs, Some(REF), 1, 5).unwrap();
        assert_eq!(t.qualifying(1, 5, MIN_CLIP), 3);
        assert_eq!(t.qualifying(4, 5, MIN_CLIP), 1);
    }

    /// The tally of `rs` from 1 to 20, read `i` standing for `w[i]` reads.
    fn weighted(rs: &[Read], w: &[f32]) -> Tally {
        Tally::with_edits(rs, Some(w), Some(REF), 1, 20).0.unwrap()
    }

    #[test]
    fn weighted_reads_give_estimates_and_shares() {
        // Three C reads standing for three each, six A reads for one each.
        let rs = reads(9, |i| with(1, 10, if i < 3 { &[(5, b'C')] } else { &[] }));
        let w: Vec<f32> = (0..9).map(|i| if i < 3 { 3.0 } else { 1.0 }).collect();
        let t = weighted(&rs, &w);
        assert!(t.is_estimate());
        assert_eq!(t.counts(5).unwrap().bases, [6, 3, 0, 0], "read counts stay");
        let e = t.estimate(5).unwrap();
        assert_eq!(
            (e.bases, e.aligned, e.depth()),
            ([6.0, 9.0, 0.0, 0.0], 15.0, 15.0)
        );
        let s = t.strongest(1, 20, MIN_CLIP).unwrap();
        assert_eq!((s.pos, s.fraction), (5, 0.6));
        let rate = t.summary(1, 20).unwrap().mismatch_rate;
        assert!((rate - 9.0 / 150.0).abs() < 1e-9, "{rate}");
    }

    #[test]
    fn a_heavy_read_alone_is_not_a_signal() {
        let rs = reads(10, |i| with(1, 10, if i == 0 { &[(5, b'C')] } else { &[] }));
        let w: Vec<f32> = (0..10).map(|i| if i == 0 { 10.0 } else { 1.0 }).collect();
        assert_eq!(weighted(&rs, &w).strongest(1, 20, MIN_CLIP), None);
    }

    #[test]
    fn uneven_weights_leave_no_phantom_other_base() {
        // A, C, G and T reads standing for uneven numbers of reads: none
        // with an N, so none estimated.
        let rs = reads(400, |i| with(1, 10, &[(5, b"ACGT"[i % 4])]));
        let w: Vec<f32> = (0..400)
            .map(|i| [2.468, 3.1, 1.37, 7.77, 9.03][i % 5])
            .collect();
        let t = weighted(&rs, &w);
        for pos in 1..=10 {
            assert_eq!(t.estimate(pos).unwrap().other, 0.0, "at {pos}");
        }
    }

    #[test]
    fn the_signal_shown_is_one_with_enough_reads() {
        // Two deletions standing for 100 reads each beside six A reads
        // that do too; three C reads standing for 10 each beside five A.
        let rs = reads(16, |i| match i {
            0..2 => deleting(1, 10, 5),
            2..8 => with(1, 10, &[]),
            8..11 => with(1, 10, &[(5, b'C')]),
            _ => with(1, 10, &[]),
        });
        let w: Vec<f32> = (0..16).map(|i| if i < 8 { 100.0 } else { 10.0 }).collect();
        // The deletions are 23% of the estimate but only two reads; the
        // C reads are three but 3% of it: neither is a signal.
        assert_eq!(weighted(&rs, &w).strongest(1, 20, MIN_CLIP), None);
    }

    #[test]
    fn unweighted_estimates_are_the_counts() {
        let rs = reads(4, |i| with(1, 10, if i == 0 { &[(5, b'C')] } else { &[] }));
        let (t, _) = Tally::with_edits(&rs, None, Some(REF), 1, 20);
        let t = t.unwrap();
        assert!(!t.is_estimate());
        let e = t.estimate(5).unwrap();
        assert_eq!(
            (e.bases, e.depth(), e.deleted),
            ([3.0, 1.0, 0.0, 0.0], 4.0, 0.0)
        );
    }

    #[test]
    fn summary_rates() {
        let rs = reads(10, |i| match i {
            0 => with(1, 10, &[(2, b'C'), (5, b'G')]),
            1 => deleting(1, 10, 6),
            _ => with(1, 10, &[]),
        });
        let t = Tally::of(&rs, Some(REF), 1, 20).unwrap();
        let s = t.summary(1, 20).unwrap();
        let aligned = 100.0;
        assert!((s.mismatch_rate - 2.0 / aligned).abs() < 1e-9, "{s:?}");
        assert!((s.indels_per_kb - 1000.0 / aligned).abs() < 1e-9, "{s:?}");
    }

    #[test]
    fn uncounted_reads_are_left_out() {
        let mut dup = with(1, 5, &[(3, b'C')]);
        dup.flags = 0x400;
        let plain = with(1, 5, &[]);
        let t = Tally::of(&[dup, plain], Some(REF), 1, 5).unwrap();
        assert_eq!(t.counts(3).unwrap().aligned, 1);
        assert_eq!(t.counts(3).unwrap().alt(), [0; 4]);
    }

    #[test]
    fn tally_ignores_positions_outside_its_region() {
        let rs = reads(5, |_| deleting(1, 20, 9));
        let t = Tally::of(&rs, Some(REF), 5, 8).unwrap();
        assert_eq!(t.counts(4), None);
        assert_eq!(t.counts(9), None);
        assert_eq!(t.counts(5).unwrap().aligned, 5);
    }

    #[test]
    fn a_deletion_begun_before_the_tally_is_not_a_new_one() {
        let rs = reads(5, |_| {
            read(1, &[('M', 3), ('D', 3), ('M', 14)], &"A".repeat(17), None)
        });
        let inside = Tally::of(&rs, Some(REF), 5, 20).unwrap();
        assert_eq!(inside.counts(5).unwrap().deleted, 5);
        assert_eq!(inside.summary(5, 20).unwrap().indels_per_kb, 0.0);
        let whole = Tally::of(&rs, Some(REF), 1, 20).unwrap();
        let s = whole.summary(1, 20).unwrap();
        assert!((s.indels_per_kb - 5_000.0 / 85.0).abs() < 1e-9, "{s:?}");
    }

    #[test]
    fn reads_without_md_count_where_other_reads_give_the_reference() {
        let rs = reads(10, |i| {
            let md = if i < 5 { Some("2A2") } else { None };
            read(1, &[('M', 5)], "AACAA", md)
        });
        let mut plain = with(11, 5, &[]);
        plain.md = None;
        let mut rs = rs;
        rs.push(plain);
        let t = Tally::of(&rs, None, 1, 15).unwrap();
        let c = t.counts(3).unwrap();
        assert_eq!((c.reference, c.aligned), (Some(b'A'), 10));
        assert_eq!(c.alt(), [0, 10, 0, 0]);
        assert_eq!(
            t.counts(12).unwrap().aligned,
            1,
            "depth without a reference base"
        );
        let s = t.summary(1, 15).unwrap();
        assert!(
            (s.mismatch_rate - 10.0 / 50.0).abs() < 1e-9,
            "{s:?}: only where the reference is known"
        );
    }

    #[test]
    fn with_edits_gives_what_tally_and_edits_give_apart() {
        let mut dup = with(1, 20, &[(3, b'C')]);
        dup.flags = 0x400;
        let mut no_md = deleting(2, 20, 9);
        no_md.md = None;
        let rs = [
            with(1, 20, &[(3, b'C'), (7, b'G')]),
            deleting(1, 20, 9),
            read(1, &[('M', 5), ('I', 2), ('M', 5)], "AAAAACCAAAAA", None),
            dup,
            no_md,
            read(1, &[('M', 5)], "", None),
        ];
        for reference in [Some(REF), None] {
            let rs: Vec<Read> = rs
                .iter()
                .cloned()
                .map(|mut r| {
                    if reference.is_none() && r.md.is_none() && r.start == 1 && !r.seq.is_empty() {
                        r.md = Some(format!("{}", r.seq.len()));
                    }
                    r
                })
                .collect();
            let (tally, all) = Tally::with_edits(&rs, None, reference, 1, 30);
            assert_eq!(tally, Tally::of(&rs, reference, 1, 30), "{reference:?}");
            let apart: Vec<_> = rs.iter().map(|r| edits(r, reference)).collect();
            assert_eq!(all, apart, "{reference:?}");
        }
    }

    #[test]
    fn reads_without_seq_or_with_bad_md_add_nothing() {
        let no_seq = read(1, &[('M', 5)], "", Some("5"));
        let bad_md = read(1, &[('M', 2), ('D', 2), ('M', 2)], "AAAA", Some("5"));
        assert_eq!(edits(&no_seq, None), None);
        assert_eq!(edits(&bad_md, None), None);
        assert!(Tally::of(&[no_seq, bad_md], None, 1, 10).is_none());
    }

    #[test]
    fn reads_without_seq_add_nothing_with_a_reference_too() {
        let no_seq = read(1, &[('M', 5)], "", None);
        assert_eq!(edits(&no_seq, Some(REF)), None);
        let plain = with(1, 5, &[]);
        let t = Tally::of(&[no_seq, plain], Some(REF), 1, 5).unwrap();
        assert_eq!(t.counts(3).unwrap().aligned, 1);
    }

    #[test]
    fn equals_in_seq_matches_the_reference() {
        let r = read(11, &[('M', 5)], "AA=AC", None);
        assert_eq!(edits(&r, Some(REF)), Some(vec![(15, Edit::Mismatch(b'C'))]));
    }

    #[test]
    fn with_a_reference_a_window_without_reads_still_has_a_tally() {
        let t = Tally::of(&[], Some(REF), 1, 10).expect("a reference says what to compare with");
        assert_eq!(t.counts(5).unwrap().depth(), 0);
        assert_eq!(t.strongest(1, 10, MIN_CLIP), None);
        assert_eq!(t.summary(1, 10), None);
    }

    #[test]
    fn queries_far_outside_the_tally_are_quick() {
        let rs = reads(10, |_| with(1, 5, &[(3, b'C')]));
        let t = Tally::of(&rs, Some(REF), 1, 10).unwrap();
        let timer = std::time::Instant::now();
        let far = 400_000_000;
        assert_eq!(t.strongest(1, far, MIN_CLIP).map(|s| s.pos), Some(3));
        assert_eq!(t.qualifying(1, far, MIN_CLIP), 1);
        assert_eq!(t.summary(1, far), t.summary(1, 10));
        assert_eq!(t.strongest(far, far + 10, MIN_CLIP), None);
        assert!(timer.elapsed().as_millis() < 100, "{:?}", timer.elapsed());
    }

    #[test]
    #[ignore = "timing; run with --release"]
    fn colouring_a_clipped_window_is_quick() {
        // At the reads limit, every read clipped by 20 at both ends, swept
        // a column at a time as the coverage row is drawn.
        let len = 200_000u64;
        let rs: Vec<Read> = (0..100_000u64)
            .map(|i| clipped(1 + (i * 7919) % (len - 150), 20, 150, 20))
            .collect();
        let bases = vec![b'A'; len as usize];
        let reference = Some(RefSlice {
            start: 1,
            bases: &bases,
        });
        let t = Tally::of(&rs, reference, 1, len).unwrap();
        let per_col = 1000;
        let timer = std::time::Instant::now();
        let found = (0..len / per_col)
            .filter_map(|c| t.strongest(1 + c * per_col, (c + 1) * per_col, MIN_CLIP))
            .count();
        let took = timer.elapsed();
        eprintln!("sweep {took:?}, {found} columns coloured");
        assert!(took.as_millis() < 4, "sweep took {took:?}");
    }

    #[test]
    #[ignore = "timing; run with --release"]
    fn tally_at_the_reads_limit_is_quick() {
        let len = 200_000u64;
        let rs: Vec<Read> = (0..100_000u64)
            .map(|i| {
                let start = 1 + (i * 7919) % (len - 150);
                with(start, 150, &[(start + 75, b'C')])
            })
            .collect();
        let bases = vec![b'A'; len as usize];
        let reference = Some(RefSlice {
            start: 1,
            bases: &bases,
        });
        let timer = std::time::Instant::now();
        let t = Tally::of(&rs, reference, 1, len);
        let tally_took = timer.elapsed();
        assert!(t.is_some());
        let timer = std::time::Instant::now();
        let all: Vec<_> = rs.iter().map(|r| edits(r, reference)).collect();
        let edits_took = timer.elapsed();
        assert_eq!(all.len(), rs.len());
        let timer = std::time::Instant::now();
        let (both, all_edits) = Tally::with_edits(&rs, None, reference, 1, len);
        let both_took = timer.elapsed();
        assert_eq!((both, all_edits), (t, all));
        eprintln!("tally {tally_took:?}, edits {edits_took:?}, both in one walk {both_took:?}");
        assert!(
            both_took < tally_took + edits_took,
            "one walk took {both_took:?}"
        );
        assert!(tally_took.as_millis() < 500, "tally took {tally_took:?}");
        assert!(edits_took.as_millis() < 500, "edits took {edits_took:?}");
    }
}
