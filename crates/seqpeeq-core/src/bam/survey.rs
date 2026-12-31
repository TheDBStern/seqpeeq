//! Every contig's depth and breadth of coverage, quickly: a contig that is
//! cheap to read is read whole, and a larger one is estimated from its
//! index and short windows spread along it, so that the time taken does
//! not grow with the size of the BAM.

use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashSet};
use std::fs::File;
use std::io;
use std::sync::{Mutex, mpsc};
use std::thread;

use noodles::bam;
use noodles::bgzf;
use noodles::core::Position;
use noodles::csi::BinningIndex as _;

use crate::bam::coverage::{bin_span, bin_window, bins_of};
use crate::bam::read::{blocks, counted};
use crate::bam::sample::mix;
use crate::bam::{BamSource, Contig, Coverage, Region};
use crate::progress::Progress;
use crate::{Error, Result};

/// The bins of a contig's strip (fewer for a shorter contig).
pub const STRIP_BINS: usize = 64;
/// A contig with no more compressed data than this is read whole, which
/// takes a fraction of a second.
const WHOLE_BYTES: u64 = 32 << 20;
/// A contig with fewer index slots than this is read whole whatever its
/// depth: too few windows would fit along it.
const MIN_SLOTS: u64 = 64;
/// Slots that share a bin one level up, where the index keeps reads that
/// cross from slot to slot, and those of slots with little data.
const NEAR: u64 = 8;
/// The windows read along a larger contig, at most.
const WINDOWS: usize = 512;
/// The bases of each window. It opens an index slot (16 kb in a BAI),
/// where reading can start without passing over other reads.
const WINDOW: u64 = 2_048;
/// The compressed bytes read of a contig, about: long reads fill it with
/// fewer windows, as each window means reading all of the reads over it.
const BUDGET: u64 = 128 << 20;
/// The windows read even so.
const MIN_WINDOWS: usize = 32;
/// The places in the file whose reads say how many aligned bases a read
/// brings, and the compressed bytes read at each.
const PLACES: u64 = 128;
const PLACE_BYTES: u64 = 64 << 10;
/// Contigs read at the same time, at most.
const THREADS: usize = 4;

/// A contig's coverage in brief.
#[derive(Debug, Clone, PartialEq)]
pub struct Measure {
    /// Mean depth: aligned bases over the contig's length.
    pub depth: f64,
    /// The share of positions with an aligned base, from 0 to 1. A
    /// deletion is not covered, as `samtools coverage` has it.
    pub breadth: f64,
    /// Coverage along the contig, comparable within the contig only.
    pub strip: Vec<f32>,
    /// Whether depth and breadth are estimates.
    pub estimated: bool,
}

/// The positions of `lo..=hi` that blocks cover, fed read by read in order
/// of the reads' starts.
pub(crate) struct Breadth {
    hi: u64,
    /// The last position counted, or passed over.
    reach: u64,
    covered: u64,
    pending: BinaryHeap<Reverse<(u64, u64)>>,
}

impl Breadth {
    pub(crate) fn new(lo: u64, hi: u64) -> Breadth {
        Breadth {
            hi,
            reach: lo - 1,
            covered: 0,
            pending: BinaryHeap::new(),
        }
    }

    pub(crate) fn push(&mut self, start: u64, blocks: &[(u64, u64)]) {
        self.settle_before(start);
        self.pending.extend(blocks.iter().map(|&b| Reverse(b)));
    }

    /// Count every pending block starting before `pos`: no later read can
    /// reach back past it.
    fn settle_before(&mut self, pos: u64) {
        while let Some(&Reverse((a, b))) = self.pending.peek() {
            if a >= pos {
                break;
            }
            self.pending.pop();
            let (a, b) = (a.max(self.reach + 1), b.min(self.hi));
            if a <= b {
                self.covered += b - a + 1;
                self.reach = b;
            }
        }
    }

    /// The positions covered up to `pos`, just before the start of the last
    /// read fed.
    pub(crate) fn up_to(&self, pos: u64) -> u64 {
        self.covered - self.reach.saturating_sub(pos)
    }

    /// The positions covered, once every read has been fed.
    pub(crate) fn finish(mut self) -> u64 {
        self.settle_before(u64::MAX);
        self.covered
    }
}

/// The contigs a survey has yet to read. Shared with whoever shows them,
/// who can move those on screen to the front.
#[derive(Debug)]
pub struct SurveyQueue(Mutex<Waiting>);

#[derive(Debug)]
struct Waiting {
    first: Vec<usize>,
    /// The rest, the next one last.
    rest: Vec<usize>,
    taken: HashSet<usize>,
}

impl SurveyQueue {
    pub fn new(mut contigs: Vec<usize>) -> SurveyQueue {
        contigs.reverse();
        SurveyQueue(Mutex::new(Waiting {
            first: Vec::new(),
            rest: contigs,
            taken: HashSet::new(),
        }))
    }

    fn waiting(&self) -> std::sync::MutexGuard<'_, Waiting> {
        self.0.lock().unwrap_or_else(|p| p.into_inner())
    }

    /// Read these next, in this order, in place of any put first before.
    pub fn put_first(&self, contigs: Vec<usize>) {
        self.waiting().first = contigs;
    }

    fn next(&self) -> Option<usize> {
        let waiting = &mut *self.waiting();
        let taken = &mut waiting.taken;
        let found = waiting.first.iter().copied().find(|c| !taken.contains(c));
        let next = found.or_else(|| {
            while let Some(c) = waiting.rest.pop() {
                if !taken.contains(&c) {
                    return Some(c);
                }
            }
            None
        })?;
        taken.insert(next);
        Some(next)
    }
}

/// `k` of `slots`, one from each of `k` equal parts of them.
fn spread_out(slots: &[u64], k: usize, seed: u64) -> impl Iterator<Item = u64> + '_ {
    let (n, k) = (slots.len(), k.min(slots.len()));
    (0..k).map(move |j| {
        let (lo, hi) = (j * n / k, (j + 1) * n / k);
        let pick = mix(seed.wrapping_add(j as u64)) % (hi - lo) as u64;
        slots[lo + pick as usize]
    })
}

impl Coverage {
    /// A finished pass over a contig `length` long, in brief.
    pub fn measure(&self, length: u64) -> Measure {
        let n = self.bins.len();
        let width = |i: usize| {
            let (a, b) = bin_span(i, n, length);
            (b + 1 - a) as f64
        };
        let bases: f64 = (0..n).map(|i| f64::from(self.bins[i]) * width(i)).sum();
        let strips = STRIP_BINS.min(n);
        let strip = (0..strips)
            .map(|i| {
                let part = &self.bins[i * n / strips..(i + 1) * n / strips];
                part.iter().sum::<f32>() / part.len() as f32
            })
            .collect();
        Measure {
            depth: bases / length as f64,
            breadth: self.aligned as f64 / length as f64,
            strip,
            estimated: false,
        }
    }
}

impl BamSource {
    /// Measure every contig in `queue`, several at a time, handing each
    /// result to `each` as it comes. Stops early when `progress` is
    /// cancelled.
    pub fn survey(
        &self,
        queue: &SurveyQueue,
        progress: &Progress,
        mut each: impl FnMut(usize, Result<Measure>),
    ) {
        let threads = thread::available_parallelism().map_or(1, |n| n.get().min(THREADS));
        thread::scope(|scope| {
            let (sender, results) = mpsc::channel();
            for _ in 0..threads {
                let sender = sender.clone();
                scope.spawn(move || {
                    while !progress.is_cancelled()
                        && let Some(contig) = queue.next()
                    {
                        let result = self.measure(contig, progress);
                        if matches!(result, Err(Error::Cancelled))
                            || sender.send((contig, result)).is_err()
                        {
                            break;
                        }
                    }
                });
            }
            drop(sender);
            for (contig, result) in results {
                each(contig, result);
            }
        });
    }

    /// `contig`'s depth and breadth: exact when it is cheap to read whole,
    /// estimated otherwise.
    pub fn measure(&self, contig: usize, progress: &Progress) -> Result<Measure> {
        let length = self.contigs[contig].length;
        if self.contigs[contig].mapped == Some(0) {
            return Ok(Measure {
                depth: 0.0,
                breadth: 0.0,
                strip: Vec::new(),
                estimated: false,
            });
        }
        let slots = length.div_ceil(1 << self.index.min_shift());
        if slots < MIN_SLOTS || self.compressed(contig) <= WHOLE_BYTES {
            let bins = (STRIP_BINS as u64).min(length) as usize;
            return Ok(self
                .coverage(contig, bins, progress, |_| {})?
                .measure(length));
        }
        self.estimate(contig, WINDOWS, BUDGET, progress)
    }

    /// The compressed bytes the index points at for `contig`.
    fn compressed(&self, contig: usize) -> u64 {
        bins_of(&self.index, contig)
            .into_iter()
            .flatten()
            .flat_map(|(_, bin)| bin.chunks())
            .map(|c| c.end().compressed() - c.start().compressed())
            .sum()
    }

    /// Where in the file to start reading for the reads over `region`, or
    /// `None` when the index says there are none.
    fn offset(&self, region: &Region) -> io::Result<Option<bgzf::VirtualPosition>> {
        let position = |p: u64| Position::try_from(p as usize).expect("positions count from 1");
        let start = position(region.start);
        let chunks = self
            .index
            .query(region.contig, (start..=position(region.end)).into())?;
        let (shift, levels) = (self.index.min_shift(), self.index.depth());
        let least = match &*self.index {
            bam::Index::Bai(index) => {
                let least =
                    index.reference_sequences()[region.contig].min_offset(shift, levels, start);
                // Its list of offsets ends with the last read.
                if least == bgzf::VirtualPosition::default() {
                    return Ok(None);
                }
                least
            }
            bam::Index::Csi(index) => {
                index.reference_sequences()[region.contig].min_offset(shift, levels, start)
            }
        };
        // A chunk may start long before the first read that reaches here.
        Ok(chunks.first().map(|c| c.start().max(least)))
    }

    /// Estimate `contig`'s depth and breadth from up to `windows` windows,
    /// fewer once `budget` compressed bytes have been read.
    ///
    /// Breadth is the mean over the windows, taken apart for the slots the
    /// index has data of their own for and for the rest, which are mostly
    /// empty. Depth is the index's count of mapped reads times the aligned
    /// bases of a read on average, which varies far less from place to
    /// place than depth does.
    pub(crate) fn estimate(
        &self,
        contig: usize,
        windows: usize,
        budget: u64,
        progress: &Progress,
    ) -> Result<Measure> {
        let Contig { length, mapped, .. } = self.contigs[contig];
        let failed = |cause: io::Error| Error::Io {
            path: self.path.clone(),
            cause,
        };
        let slot = 1u64 << self.index.min_shift();
        let slots = length.div_ceil(slot);
        let parts = self.slots_by_data(contig, slot, slots);
        // The slots without data of their own get their share of the
        // windows, but no more than a quarter: there is little to see.
        let few = (windows * parts[1].len())
            .div_ceil(slots as usize)
            .min(windows / 4);
        let mut chosen: Vec<(usize, u64)> = Vec::new();
        for (part, k) in [(0, windows - few), (1, few)] {
            chosen.extend(spread_out(&parts[part], k, contig as u64).map(|s| (part, s)));
        }
        // In no order, so that those read before the budget runs out are
        // still from all along the contig.
        chosen.sort_by_key(|&(_, s)| mix(s));

        let mut reader = File::open(&self.path)
            .map(bam::io::Reader::new)
            .map_err(failed)?;
        let mut seen = [Seen::default(), Seen::default()];
        let mut spent = 0;
        for (i, &(part, s)) in chosen.iter().enumerate() {
            if progress.is_cancelled() {
                return Err(Error::Cancelled);
            }
            if i >= MIN_WINDOWS && spent >= budget {
                break;
            }
            let start = s * slot + 1;
            let end = (start + WINDOW.min(slot) - 1).min(length);
            let region = Region { contig, start, end };
            spent += self
                .window_seen(&mut reader, &region, &mut seen[part])
                .map_err(failed)?;
        }

        let (mut breadth, mut window_depth) = (0.0, 0.0);
        for (part, seen) in parts.iter().zip(&seen) {
            if seen.span > 0 {
                let share = part.len() as f64 / slots as f64 / seen.span as f64;
                breadth += share * seen.covered as f64;
                window_depth += share * seen.bases as f64;
            }
        }
        let each = match mapped {
            Some(_) => self
                .bases_per_read(&mut reader, contig, progress)
                .map_err(failed)?,
            None => None,
        };
        let depth = match (mapped, each) {
            (Some(mapped), Some(each)) => mapped as f64 * each / length as f64,
            _ => window_depth,
        };
        Ok(Measure {
            depth,
            breadth,
            strip: self.sketch(contig, STRIP_BINS),
            estimated: true,
        })
    }

    /// `contig`'s slots: those the index has data of their own for, or for
    /// them and their neighbors, then the rest.
    fn slots_by_data(&self, contig: usize, slot: u64, slots: u64) -> [Vec<u64>; 2] {
        let mut filled = vec![false; slots as usize];
        for (&id, _) in bins_of(&self.index, contig).into_iter().flatten() {
            if let Some((a, b)) = bin_window(id, self.index.min_shift(), self.index.depth())
                && b - a < NEAR * slot
            {
                let (from, to) = ((a - 1) / slot, b.div_ceil(slot).min(slots));
                filled[from.min(to) as usize..to as usize].fill(true);
            }
        }
        let (own, rest) = (0..slots).partition(|&s| filled[s as usize]);
        [own, rest]
    }

    /// The aligned bases a mapped read of `contig` brings on average, none
    /// for one that does not count towards depth; `None` with no reads.
    ///
    /// The reads are taken from places spread evenly through the contig's
    /// part of the file. Were they spread along the contig instead, those
    /// of a deep pile, often short, would count for too little or too much.
    fn bases_per_read(
        &self,
        reader: &mut bam::io::Reader<bgzf::io::Reader<File>>,
        contig: usize,
        progress: &Progress,
    ) -> io::Result<Option<f64>> {
        let bins = bins_of(&self.index, contig).unwrap_or_default();
        let chunks = || bins.iter().flat_map(|(_, bin)| bin.chunks());
        // Where a read is known to start.
        let mut starts: Vec<_> = chunks().map(|c| c.start()).collect();
        starts.sort_unstable();
        starts.dedup();
        let (Some(first), Some(last)) = (starts.first(), chunks().map(|c| c.end()).max()) else {
            return Ok(None);
        };
        let (first, bytes) = (
            first.compressed(),
            last.compressed() - first.compressed() + 1,
        );
        let (mut reads, mut bases) = (0u64, 0u64);
        // The place read last, and what it added.
        let mut before = (usize::MAX, 0, 0);
        for i in 0..PLACES {
            if progress.is_cancelled() {
                break;
            }
            let at = first + (2 * i + 1) * bytes / (2 * PLACES);
            let place = starts.partition_point(|s| s.compressed() <= at) - 1;
            if place != before.0 {
                let (n, sum) = place_reads(reader, contig, starts[place])?;
                before = (place, n, sum);
            }
            reads += before.1;
            bases += before.2;
        }
        Ok((reads > 0).then_some(bases as f64 / reads as f64))
    }

    /// Read what covers the window `region` into `seen`. Returns the
    /// compressed bytes read.
    fn window_seen(
        &self,
        reader: &mut bam::io::Reader<bgzf::io::Reader<File>>,
        region: &Region,
        seen: &mut Seen,
    ) -> io::Result<u64> {
        let Region { contig, start, end } = *region;
        seen.span += end - start + 1;
        let Some(offset) = self.offset(region)? else {
            return Ok(0);
        };
        reader.get_mut().seek(offset)?;
        let mut record = bam::Record::default();
        let mut breadth = Breadth::new(start, end);
        while reader.read_record(&mut record)? != 0 {
            if record.reference_sequence_id().transpose()? != Some(contig) {
                break;
            }
            let Some(at) = record.alignment_start().transpose()? else {
                break;
            };
            let at = at.get() as u64;
            if at > end {
                break;
            }
            if let Some((at, cigar)) = counted(&record)? {
                let blocks = blocks(at, &cigar);
                for &(a, b) in &blocks {
                    seen.bases += (b.min(end) + 1).saturating_sub(a.max(start));
                }
                breadth.push(at, &blocks);
            }
        }
        seen.covered += breadth.finish();
        let now = reader.get_ref().virtual_position().compressed();
        Ok(now.saturating_sub(offset.compressed()))
    }
}

/// What windows showed of a contig: positions looked at, those covered,
/// and the aligned bases there.
#[derive(Default)]
struct Seen {
    span: u64,
    covered: u64,
    bases: u64,
}

/// The mapped reads of `contig` in the [`PLACE_BYTES`] from `from` on, and
/// the aligned bases of those that count towards depth.
fn place_reads(
    reader: &mut bam::io::Reader<bgzf::io::Reader<File>>,
    contig: usize,
    from: bgzf::VirtualPosition,
) -> io::Result<(u64, u64)> {
    reader.get_mut().seek(from)?;
    let until = from.compressed() + PLACE_BYTES;
    let mut record = bam::Record::default();
    let (mut reads, mut bases) = (0, 0);
    while reader.get_ref().virtual_position().compressed() < until
        && reader.read_record(&mut record)? != 0
        && record.reference_sequence_id().transpose()? == Some(contig)
    {
        reads += u64::from(!record.flags().is_unmapped());
        if let Some((at, cigar)) = counted(&record)? {
            bases += blocks(at, &cigar)
                .iter()
                .map(|(a, b)| b - a + 1)
                .sum::<u64>();
        }
    }
    Ok((reads, bases))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam::BamDoc;
    use crate::bam::testing::{bam_from_sam, fixture};

    fn open(path: &std::path::Path, cache: &std::path::Path) -> BamSource {
        let doc = BamDoc::open(path, cache, &Progress::new()).unwrap();
        doc.source().clone()
    }

    fn dirs() -> (tempfile::TempDir, tempfile::TempDir) {
        (tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap())
    }

    /// A contig of 4 Mb with a 100 bp read every 50 bp of its first half
    /// (every fourth a duplicate), a pile of 2,000 reads of 20 bp at
    /// 100,001, and nothing after; then an empty contig `other` long.
    fn half_covered(dir: &std::path::Path, other: u64) -> std::path::PathBuf {
        let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:big\tLN:4000000\n");
        sam.push_str(&format!("@SQ\tSN:other\tLN:{other}\n"));
        for (i, pos) in (1..2_000_000u64).step_by(50).enumerate() {
            let flags = if i % 4 == 3 { 1024 } else { 0 };
            sam.push_str(&format!(
                "r{i}\t{flags}\tbig\t{pos}\t60\t100M\t*\t0\t0\t*\t*\n"
            ));
            if pos == 100_001 {
                for j in 0..2_000 {
                    sam.push_str(&format!("p{j}\t0\tbig\t{pos}\t60\t20M\t*\t0\t0\t*\t*\n"));
                }
            }
        }
        bam_from_sam(dir, "half.bam", &sam)
    }

    #[test]
    fn breadth_counts_each_covered_position_once() {
        let mut breadth = Breadth::new(11, 100);
        breadth.push(5, &[(5, 14), (30, 40)]);
        breadth.push(12, &[(12, 20)]);
        assert_eq!(breadth.up_to(11), 1, "position 11");
        breadth.push(35, &[(35, 50)]);
        breadth.push(95, &[(95, 120)]);
        assert_eq!(breadth.finish(), 10 + 21 + 6);
    }

    #[test]
    fn a_small_contig_is_measured_exactly_with_deletions_uncovered() {
        let (data, cache) = dirs();
        let source = open(&fixture(data.path()).bam, cache.path());
        let c1 = source.measure(0, &Progress::new()).unwrap();
        // r1 101-150 and 301-350, r2 121-150 and 156-165, r3 701-740 and
        // r6 901-950; r4 is secondary and r5 a duplicate.
        assert!((c1.depth - 0.230).abs() < 1e-6, "{c1:?}");
        assert!((c1.breadth - 0.200).abs() < 1e-9, "{c1:?}");
        assert!(!c1.estimated);
        assert_eq!(c1.strip.len(), STRIP_BINS);
        let c3 = source.measure(2, &Progress::new()).unwrap();
        assert_eq!((c3.depth, c3.breadth, c3.estimated), (0.0, 0.0, false));
    }

    #[test]
    fn an_estimate_is_close_to_the_whole_pass() {
        let (data, cache) = dirs();
        // Past 512 Mb a BAM needs a CSI index.
        for (other, ext) in [(1_000, "bai"), (600_000_000, "csi")] {
            let source = open(&half_covered(data.path(), other), cache.path());
            std::fs::remove_file(data.path().join(format!("half.bam.{ext}"))).unwrap();
            let exact = source
                .coverage(0, 64, &Progress::new(), |_| {})
                .unwrap()
                .measure(4_000_000);
            let rough = source
                .estimate(0, WINDOWS, BUDGET, &Progress::new())
                .unwrap();
            assert!(rough.estimated);
            assert!(
                (rough.depth / exact.depth - 1.0).abs() < 0.05,
                "{rough:?} {exact:?}"
            );
            assert!(
                (rough.breadth / exact.breadth - 1.0).abs() < 0.05,
                "{rough:?} {exact:?}"
            );
        }
    }

    #[test]
    fn an_estimate_out_of_budget_still_sees_all_along_the_contig() {
        let (data, cache) = dirs();
        let source = open(&half_covered(data.path(), 1_000), cache.path());
        let rough = source.estimate(0, WINDOWS, 0, &Progress::new()).unwrap();
        assert!((rough.breadth - 0.5).abs() < 0.2, "{rough:?}");
    }

    #[test]
    fn the_queue_takes_each_contig_once_and_those_put_first_first() {
        let queue = SurveyQueue::new(vec![0, 1, 2, 3, 4]);
        assert_eq!(queue.next(), Some(0));
        queue.put_first(vec![3, 0, 1]);
        assert_eq!(queue.next(), Some(3));
        queue.put_first(vec![4]);
        let rest: Vec<usize> = std::iter::from_fn(|| queue.next()).collect();
        assert_eq!(rest, [4, 1, 2]);
    }

    #[test]
    fn a_survey_measures_every_contig_unless_cancelled() {
        let (data, cache) = dirs();
        let source = open(&fixture(data.path()).bam, cache.path());
        let mut seen = Vec::new();
        source.survey(
            &SurveyQueue::new(vec![0, 1, 2]),
            &Progress::new(),
            |c, m| {
                seen.push((c, m.unwrap()));
            },
        );
        seen.sort_by_key(|&(c, _)| c);
        for (c, measured) in &seen {
            assert_eq!(measured, &source.measure(*c, &Progress::new()).unwrap());
        }
        assert_eq!(seen.len(), 3);

        let progress = Progress::new();
        progress.cancel();
        let queue = SurveyQueue::new(vec![0, 1, 2]);
        source.survey(&queue, &progress, |c, m| panic!("{c}: {m:?}"));
    }
}
