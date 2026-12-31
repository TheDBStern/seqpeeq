//! An even sample of a deep stretch's reads: every read while there are
//! few, then the reads with the smallest hashes in each bin.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap};

/// The bases each bin of a sample covers, counted from position 0 so that
/// stretches that overlap bin alike.
pub(crate) const SAMPLE_BIN: u64 = 50;

/// A hash of what names a read, the same from one run to the next: FNV-1a
/// over its name, flags and start, then the splitmix64 finalizer.
pub(crate) fn read_hash(name: &[u8], flags: u16, start: u64) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for &b in name
        .iter()
        .chain(&flags.to_le_bytes())
        .chain(&start.to_le_bytes())
    {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0100_0000_01b3);
    }
    mix(h)
}

/// The splitmix64 finalizer: near numbers in, unrelated numbers out.
pub(crate) fn mix(mut h: u64) -> u64 {
    h ^= h >> 30;
    h = h.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    h ^= h >> 27;
    h = h.wrapping_mul(0x94d0_49bb_1331_11eb);
    h ^ (h >> 31)
}

/// A kept item, ordered by its hash and then by when it was offered.
struct Kept<T> {
    hash: u64,
    seq: u64,
    item: T,
}

impl<T> Kept<T> {
    fn rank(&self) -> (u64, u64) {
        (self.hash, self.seq)
    }
}

impl<T> PartialEq for Kept<T> {
    fn eq(&self, other: &Self) -> bool {
        self.rank() == other.rank()
    }
}

impl<T> Eq for Kept<T> {}

impl<T> PartialOrd for Kept<T> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl<T> Ord for Kept<T> {
    fn cmp(&self, other: &Self) -> Ordering {
        self.rank().cmp(&other.rank())
    }
}

/// Keeps every item offered while there are at most `limit`; past that,
/// the `per_bin` items with the smallest hashes in each bin of
/// [`SAMPLE_BIN`] bases. Should items starting before the stretch (long
/// reads) fill so many bins that twice `limit` are kept, `per_bin` shrinks
/// to share `limit` among the bins with items.
pub(crate) struct Sampler<T> {
    limit: usize,
    per_bin: usize,
    offered: u64,
    /// Every item, while there are no more than `limit`.
    all: Option<Vec<(u64, Kept<T>)>>,
    /// Past `limit`: each bin's kept items, the largest on top.
    bins: BTreeMap<u64, BinaryHeap<Kept<T>>>,
    /// Past `limit`: how many items each bin was offered.
    offered_in: BTreeMap<u64, u64>,
    /// Past `limit`: the items in `bins`.
    kept: usize,
    /// Whether an item was left out.
    dropped: bool,
}

impl<T> Sampler<T> {
    /// A sampler for a stretch `width` bases wide that keeps about `limit`
    /// items, and at least one in each bin.
    pub(crate) fn new(width: u64, limit: usize) -> Self {
        let bins = width.div_ceil(SAMPLE_BIN).max(1);
        let per_bin = (limit as u64 / bins).max(1) as usize;
        Sampler {
            limit,
            per_bin,
            offered: 0,
            all: Some(Vec::new()),
            bins: BTreeMap::new(),
            offered_in: BTreeMap::new(),
            kept: 0,
            dropped: false,
        }
    }

    /// Offer an item starting at `start`; `make` builds it, and runs only
    /// when the item is kept.
    pub(crate) fn offer<E>(
        &mut self,
        start: u64,
        hash: u64,
        make: impl FnOnce() -> Result<T, E>,
    ) -> Result<(), E> {
        let seq = self.offered;
        self.offered += 1;
        if let Some(all) = &mut self.all {
            if all.len() < self.limit {
                all.push((
                    start,
                    Kept {
                        hash,
                        seq,
                        item: make()?,
                    },
                ));
                return Ok(());
            }
            for (start, kept) in self.all.take().unwrap_or_default() {
                self.place(start, kept);
            }
            self.bound();
        }
        let per_bin = self.per_bin;
        *self.offered_in.entry(start / SAMPLE_BIN).or_default() += 1;
        let heap = self.bins.entry(start / SAMPLE_BIN).or_default();
        let wanted =
            heap.len() < per_bin || heap.peek().is_some_and(|top| (hash, seq) < top.rank());
        if wanted {
            heap.push(Kept {
                hash,
                seq,
                item: make()?,
            });
            if heap.len() > per_bin {
                heap.pop();
                self.dropped = true;
            } else {
                self.kept += 1;
                self.bound();
            }
        } else {
            self.dropped = true;
        }
        Ok(())
    }

    /// With more than twice `limit` kept, share `limit` among the bins
    /// with items instead, dropping each bin's largest past that.
    fn bound(&mut self) {
        if self.kept <= self.limit.saturating_mul(2) {
            return;
        }
        let per_bin = (self.limit / self.bins.len().max(1)).max(1);
        if per_bin >= self.per_bin {
            return;
        }
        self.per_bin = per_bin;
        for heap in self.bins.values_mut() {
            while heap.len() > per_bin {
                heap.pop();
                self.kept -= 1;
                self.dropped = true;
            }
        }
    }

    /// Put an item already built in its bin, dropping the bin's largest
    /// when it is full.
    fn place(&mut self, start: u64, kept: Kept<T>) {
        *self.offered_in.entry(start / SAMPLE_BIN).or_default() += 1;
        let heap = self.bins.entry(start / SAMPLE_BIN).or_default();
        heap.push(kept);
        if heap.len() > self.per_bin {
            heap.pop();
            self.dropped = true;
        } else {
            self.kept += 1;
        }
    }

    /// The kept items in the order they were offered and, when any were
    /// left out, how many items each kept one stands for: those offered in
    /// its bin over those kept there.
    pub(crate) fn finish(self) -> (Vec<T>, Option<Vec<f32>>) {
        let Some(bins) = self.all.is_none().then_some(self.bins) else {
            let all = self.all.unwrap_or_default();
            return (all.into_iter().map(|(_, k)| k.item).collect(), None);
        };
        let mut kept: Vec<(Kept<T>, f32)> = Vec::new();
        for (bin, heap) in bins {
            let offered = self.offered_in.get(&bin).copied().unwrap_or(0);
            let weight = offered as f32 / heap.len().max(1) as f32;
            kept.extend(heap.into_iter().map(|k| (k, weight)));
        }
        kept.sort_by_key(|(k, _)| k.seq);
        let (items, weights) = kept.into_iter().map(|(k, w)| (k.item, w)).unzip();
        (items, self.dropped.then_some(weights))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Offer `(start, hash)` pairs to `sampler`, item `i` being the offer's
    /// index. The kept indices, whether any were dropped, and how many
    /// times `make` ran.
    fn run(mut sampler: Sampler<usize>, offers: &[(u64, u64)]) -> (Vec<usize>, bool, usize) {
        let mut made = 0;
        for (i, &(start, hash)) in offers.iter().enumerate() {
            sampler
                .offer(start, hash, || {
                    made += 1;
                    Ok::<_, ()>(i)
                })
                .unwrap();
        }
        let (kept, weights) = sampler.finish();
        (kept, weights.is_some(), made)
    }

    /// The kept indices and their weights, as [`run`] offers them.
    fn weighted(
        mut sampler: Sampler<usize>,
        offers: &[(u64, u64)],
    ) -> (Vec<usize>, Option<Vec<f32>>) {
        for (i, &(start, hash)) in offers.iter().enumerate() {
            sampler.offer(start, hash, || Ok::<_, ()>(i)).unwrap();
        }
        sampler.finish()
    }

    #[test]
    fn each_kept_item_stands_for_the_items_offered_in_its_bin() {
        // Thirty in bin 0, of which two are kept; one alone in bin 5.
        let mut offers: Vec<(u64, u64)> = (0..30).map(|i| (1 + i, i)).collect();
        offers.push((260, 1_000));
        let (kept, weights) = weighted(Sampler::new(500, 20), &offers);
        assert_eq!(kept, [0, 1, 30]);
        assert_eq!(weights, Some(vec![15.0, 15.0, 1.0]));
    }

    #[test]
    fn items_from_far_upstream_keep_the_total_bounded() {
        // A 240 bp stretch (5 bins, 200 a bin) overlapped by long items
        // starting in 300 bins before it, 10 in each: all 3,000 would fit.
        let offers: Vec<(u64, u64)> = (0..3000).map(|i| (i / 10 * 50, i * 7919 % 3001)).collect();
        let (kept, weights) = weighted(Sampler::new(240, 1000), &offers);
        assert!(kept.len() <= 2000, "{} kept", kept.len());
        let weights = weights.unwrap();
        assert_eq!(weights.iter().sum::<f32>().round(), 3000.0);
        assert!(kept.windows(2).all(|w| w[0] < w[1]));
    }

    #[test]
    fn nothing_left_out_means_no_weights() {
        let under: Vec<(u64, u64)> = (0..10).map(|i| (1 + i * 50, i)).collect();
        assert_eq!(weighted(Sampler::new(500, 10), &under).1, None);
        let fits = [(10, 1), (60, 2), (110, 3), (160, 4), (210, 5)];
        assert_eq!(weighted(Sampler::new(100, 4), &fits).1, None);
    }

    #[test]
    fn under_the_limit_every_item_is_kept_in_order() {
        let offers: Vec<(u64, u64)> = (0..10).map(|i| (1 + i * 50, 99 - i)).collect();
        let (kept, sampled, made) = run(Sampler::new(500, 10), &offers);
        assert_eq!((kept, sampled), ((0..10).collect(), false));
        assert_eq!(made, 10);
    }

    #[test]
    fn over_the_limit_each_bin_keeps_its_smallest_hashes() {
        let mut offers = Vec::new();
        for b in 0..10u64 {
            for j in 0..10u64 {
                offers.push((1 + 50 * b + j, (j * 7) % 10));
            }
        }
        let (kept, sampled, _) = run(Sampler::new(500, 20), &offers);
        assert!(sampled);
        assert_eq!(kept.len(), 20);
        assert!(kept.windows(2).all(|w| w[0] < w[1]), "{kept:?}");
        for b in 0..10u64 {
            let mut hashes: Vec<u64> = kept
                .iter()
                .map(|&i| offers[i])
                .filter(|&(start, _)| start / SAMPLE_BIN == b)
                .map(|(_, hash)| hash)
                .collect();
            hashes.sort();
            assert_eq!(hashes, [0, 1], "bin {b}");
        }
    }

    #[test]
    fn a_sparse_bin_keeps_all_it_has() {
        let mut offers: Vec<(u64, u64)> = (0..30).map(|i| (1 + i, i)).collect();
        offers.push((260, 1_000));
        let (kept, sampled, _) = run(Sampler::new(500, 20), &offers);
        assert!(sampled);
        assert!(kept.contains(&30), "{kept:?}");
    }

    #[test]
    fn make_is_not_called_for_items_that_will_not_be_kept() {
        let offers = [(1, 5), (2, 3), (3, 9), (4, 8), (5, 1)];
        let (kept, sampled, made) = run(Sampler::new(50, 1), &offers);
        assert_eq!((kept, sampled), (vec![4], true));
        assert_eq!(made, 3, "hashes 5, 3 and 1");
    }

    #[test]
    fn equal_hashes_keep_the_earliest_offered() {
        let offers = [(1, 7), (1, 7), (1, 7)];
        let (kept, _, _) = run(Sampler::new(50, 1), &offers);
        assert_eq!(kept, [0]);
    }

    #[test]
    fn a_one_bp_region_over_the_limit_keeps_one_per_bin() {
        let offers = [(10, 4), (10, 3), (10, 2), (10, 1), (10, 0)];
        let (kept, sampled, _) = run(Sampler::new(1, 0), &offers);
        assert_eq!((kept, sampled), (vec![4], true));
        assert_eq!(Sampler::<usize>::new(10_000_000, 100).per_bin, 1);
    }

    #[test]
    fn items_outside_the_stretch_are_binned_too() {
        let mut offers: Vec<(u64, u64)> = (1..=6).map(|s| (s, s)).collect();
        offers.extend((151..=156).map(|s| (s, s)));
        let (kept, sampled, _) = run(Sampler::new(100, 4), &offers);
        assert!(sampled);
        assert_eq!(kept, [0, 1, 6, 7]);
    }

    #[test]
    fn past_the_limit_with_no_bin_full_nothing_is_sampled() {
        // Five bins of one item each, two of them outside the 100 bp width
        // that `per_bin` (2) was set from: every item fits.
        let offers = [(10, 1), (60, 2), (110, 3), (160, 4), (210, 5)];
        let (kept, sampled, _) = run(Sampler::new(100, 4), &offers);
        assert_eq!((kept, sampled), (vec![0, 1, 2, 3, 4], false));
    }

    #[test]
    fn read_hash_depends_on_name_flags_and_start() {
        let h = read_hash(b"r1", 99, 100);
        assert_eq!(h, read_hash(b"r1", 99, 100));
        assert_ne!(h, read_hash(b"r2", 99, 100));
        assert_ne!(h, read_hash(b"r1", 147, 100));
        assert_ne!(h, read_hash(b"r1", 99, 101));
    }

    #[test]
    fn overlapping_stretches_keep_the_same_items_in_shared_bins() {
        let kept_starts = |from: u64, to: u64| -> Vec<u64> {
            let mut sampler = Sampler::new(1000, 40);
            for start in from..=to {
                for copy in 0..5u16 {
                    let hash = read_hash(b"x", copy, start);
                    sampler.offer(start, hash, || Ok::<_, ()>(start)).unwrap();
                }
            }
            let (kept, weights) = sampler.finish();
            assert!(weights.is_some());
            // Bins 11 to 19 are whole in both stretches.
            kept.into_iter()
                .filter(|s| (550..=999).contains(s))
                .collect()
        };
        let a = kept_starts(1, 1000);
        assert!(!a.is_empty());
        assert_eq!(a, kept_starts(501, 1500));
    }
}
