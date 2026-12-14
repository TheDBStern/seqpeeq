//! Distances between the tips of a tree along its branches.

use super::{NodeId, Tree, TreeFacts};

/// Every node's distance from one tip of one state of a tree.
#[derive(Clone, Debug)]
pub struct Distances {
    /// For each node number, the distance to the nearest tip in its clade
    /// other than the one measured from; NaN when not known.
    nearest: Vec<f64>,
    closest: Option<(NodeId, f64)>,
    as_close: usize,
}

impl Distances {
    /// The distances from `tip`. Tips within `within` of the closest, or
    /// whose distance is written the same, count as being as close.
    pub fn from_tip(tree: &Tree, tip: NodeId, within: f64) -> Distances {
        let order = tree.preorder();
        // A missing length is NaN, which spreads to every sum it is in.
        let length = |n: NodeId| tree.length(n).unwrap_or(f64::NAN);
        let mut distance = vec![f64::NAN; tree.node_slots()];
        let mut above = vec![false; tree.node_slots()];
        let (mut at, mut sum) = (tip, 0.0);
        loop {
            distance[at as usize] = sum;
            above[at as usize] = true;
            let Some(parent) = tree.parent(at) else {
                break;
            };
            sum += length(at);
            at = parent;
        }
        let mut nearest = vec![f64::NAN; tree.node_slots()];
        let mut closest: Option<(NodeId, f64)> = None;
        for &n in &order {
            let i = n as usize;
            if !above[i]
                && let Some(parent) = tree.parent(n)
            {
                distance[i] = distance[parent as usize] + length(n);
            }
            if n != tip && tree.is_tip(n) && !distance[i].is_nan() {
                nearest[i] = distance[i];
                if closest.is_none_or(|(_, least)| distance[i] < least) {
                    closest = Some((n, distance[i]));
                }
            }
        }
        let as_close = closest.map_or(0, |(closest, least)| {
            let text = length_text(least);
            // Text follows size, so lengths between two written the same
            // are too: few need writing, however many tips there are.
            let (mut same, mut differs) = (least, f64::INFINITY);
            let mut written_the_same = |length: f64| {
                if length > same && length < differs {
                    if length_text(length) == text {
                        same = length;
                    } else {
                        differs = length;
                    }
                }
                length <= same
            };
            order
                .iter()
                .filter(|&&n| n != closest && tree.is_tip(n))
                .map(|&n| nearest[n as usize])
                .filter(|&length| length - least <= within || written_the_same(length))
                .count()
        });
        // Children come after their parent in pre-order. `min` leaves out
        // what is not known.
        for &n in order.iter().rev() {
            if let Some(parent) = tree.parent(n) {
                let p = parent as usize;
                nearest[p] = nearest[p].min(nearest[n as usize]);
            }
        }
        Distances {
            nearest,
            closest,
            as_close,
        }
    }

    /// A tip's distance, or that of a clade's nearest tip, the tip measured
    /// from left out. `None` when a missing length hides it.
    pub fn nearest(&self, n: NodeId) -> Option<f64> {
        self.nearest
            .get(n as usize)
            .copied()
            .filter(|length| !length.is_nan())
    }

    /// The closest tip and its distance; the topmost of equals.
    pub fn closest(&self) -> Option<(NodeId, f64)> {
        self.closest
    }

    /// How many other tips are as close.
    pub fn as_close(&self) -> usize {
        self.as_close
    }
}

impl Tree {
    /// Whether any branch has a length.
    pub fn has_lengths(&self) -> bool {
        self.preorder()
            .into_iter()
            .any(|n| n != self.root() && self.length(n).is_some())
    }

    /// The distance between two nodes along the branches; `None` when a
    /// length on the way is missing.
    pub fn distance(&self, facts: &TreeFacts, a: NodeId, b: NodeId) -> Option<f64> {
        let (mut a, mut b) = (a, b);
        let mut sum = 0.0;
        while a != b {
            let lower = if facts.steps(a) >= facts.steps(b) {
                &mut a
            } else {
                &mut b
            };
            sum += self.length(*lower)?;
            *lower = self.parent(*lower)?;
        }
        Some(sum)
    }
}

/// A length in plain decimals to three significant digits, whole units
/// never rounded away: `0.000002`, `0.0214`, `135`, `12346`.
pub fn length_text(length: f64) -> String {
    // Nothing left but the rounding of sums.
    if length.abs() < 1e-12 {
        return "0".to_string();
    }
    let decimals = (2.0 - length.abs().log10().floor()).max(0.0) as usize;
    let text = format!("{length:.decimals$}");
    if text.contains('.') {
        text.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        text
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tree::newick::tests::tree;
    use crate::tree::short::tests::arb_lengths;
    use proptest::prelude::*;

    #[test]
    fn lengths_are_written_in_plain_decimals() {
        for (length, text) in [
            (0.0, "0"),
            (0.0000020000001, "0.000002"),
            (0.021449, "0.0214"),
            (0.1, "0.1"),
            (1.5, "1.5"),
            (1.2345, "1.23"),
            (0.9999, "1"),
            (99.96, "100"),
            (134.6, "135"),
            (100.0, "100"),
            (12345.6, "12346"),
            (5e-9, "0.000000005"),
            (-0.25, "-0.25"),
            (1e-17, "0"),
            (-1e-17, "0"),
        ] {
            assert_eq!(length_text(length), text, "{length}");
        }
    }

    /// The distances from the tip `from`, and the node of each name.
    fn measured(
        text: &str,
        from: &str,
        within: f64,
    ) -> (Tree, Distances, impl Fn(&Tree, &str) -> NodeId) {
        let t = tree(text);
        let find = |t: &Tree, name: &str| t.tip_named(name).unwrap();
        let d = Distances::from_tip(&t, find(&t, from), within);
        (t, d, find)
    }

    /// The closest tip's name, its distance as text, and how many others
    /// are as close.
    fn closest(text: &str, from: &str, within: f64) -> (String, String, usize) {
        let (t, d, _) = measured(text, from, within);
        let (tip, length) = d.closest().unwrap();
        let name = t.label(tip).unwrap().to_string();
        (name, length_text(length), d.as_close())
    }

    #[test]
    fn distances_from_a_tip() {
        let text = "((A:1,B:2):3,(C:4,D:5):6);";
        let (t, d, n) = measured(text, "A", 0.0);
        assert_eq!(d.nearest(n(&t, "B")), Some(3.0));
        assert_eq!(d.nearest(n(&t, "C")), Some(14.0));
        assert_eq!(d.nearest(n(&t, "D")), Some(15.0));
        assert_eq!(d.nearest(t.parent(n(&t, "C")).unwrap()), Some(14.0));
        assert_eq!(closest(text, "A", 0.0), ("B".into(), "3".into(), 0));
        let facts = TreeFacts::of(&t);
        assert_eq!(t.distance(&facts, n(&t, "A"), n(&t, "D")), Some(15.0));
        assert_eq!(t.distance(&facts, n(&t, "A"), n(&t, "A")), Some(0.0));
    }

    #[test]
    fn the_targets_own_clade_leaves_it_out() {
        let (t, d, n) = measured("((A:1,B:2):3,(C:4,D:5):6);", "A", 0.0);
        assert_eq!(d.nearest(t.parent(n(&t, "A")).unwrap()), Some(3.0));
        assert_eq!(d.nearest(n(&t, "A")), None);
    }

    #[test]
    fn a_missing_length_hides_the_distances_across_it() {
        let text = "((A:1,B:2):3,(C:4,D):6,E:1);";
        let (t, d, n) = measured(text, "A", 0.0);
        assert_eq!(d.nearest(n(&t, "D")), None);
        assert_eq!(d.nearest(n(&t, "C")), Some(14.0));
        assert_eq!(d.nearest(t.parent(n(&t, "C")).unwrap()), Some(14.0));
        assert_eq!(closest(text, "A", 0.0).0, "B");
        let facts = TreeFacts::of(&t);
        assert_eq!(t.distance(&facts, n(&t, "A"), n(&t, "D")), None);
        let (_, d, _) = measured("(A,B,C);", "A", 0.0);
        assert_eq!((d.closest(), d.as_close()), (None, 0));
    }

    #[test]
    fn near_ties_count_as_as_close() {
        let near = "(T:0,A:0.000003,B:0.000002,C:0.000006,D:0.1);";
        assert_eq!(
            closest(near, "T", 0.000005),
            ("B".into(), "0.000002".into(), 2)
        );
        assert_eq!(closest(near, "T", 0.0), ("B".into(), "0.000002".into(), 0));
        assert_eq!(
            closest("(T:0,A:0.1,B:0.1);", "T", 0.0),
            ("A".into(), "0.1".into(), 1)
        );
        assert_eq!(
            closest("(T:0,A:0.10001,B:0.1);", "T", 0.0),
            ("B".into(), "0.1".into(), 1),
            "written the same"
        );
    }

    #[test]
    fn a_tree_has_lengths_when_any_branch_has_one() {
        assert!(tree("((A:1,B),C);").has_lengths());
        assert!(tree("((A:0,B),C);").has_lengths());
        assert!(!tree("((A,B),C);").has_lengths());
        assert!(
            !tree("((A,B),C):5;").has_lengths(),
            "the root has no branch"
        );
    }

    /// The branches from `n` up to the root, as the nodes below them.
    fn up(t: &Tree, n: NodeId) -> Vec<NodeId> {
        std::iter::successors(Some(n), |&n| t.parent(n))
            .filter(|&n| n != t.root())
            .collect()
    }

    proptest! {
        #[test]
        fn distances_are_the_path_between_the_tips(t in arb_lengths()) {
            let facts = TreeFacts::of(&t);
            let tips = t.tips();
            for &a in &tips {
                let d = Distances::from_tip(&t, a, 0.0);
                for &b in &tips {
                    // The branches above one of the two, not both.
                    let (above_a, above_b) = (up(&t, a), up(&t, b));
                    let path = above_a
                        .iter()
                        .filter(|n| !above_b.contains(n))
                        .chain(above_b.iter().filter(|n| !above_a.contains(n)));
                    let want: Option<f64> = path.map(|&n| t.length(n)).sum();
                    let close = |got: Option<f64>| match (got, want) {
                        (Some(got), Some(want)) => (got - want).abs() < 1e-9,
                        (got, want) => got == want,
                    };
                    prop_assert!(close(t.distance(&facts, a, b)), "{a} {b}");
                    if a != b {
                        prop_assert!(close(d.nearest(b)), "{a} {b}");
                    }
                }
                let least = tips.iter().filter_map(|&b| d.nearest(b)).reduce(f64::min);
                prop_assert_eq!(d.closest().map(|(_, length)| length), least);
            }
        }
    }
}
