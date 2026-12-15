//! A tree without its short branches: the nodes on them left out, so their
//! children join the node above in a polytomy.

use super::{NONE, NodeId, Tree, TreeFacts};

/// A copy of a tree with the internal nodes on short branches left out.
/// The nodes kept have the same numbers as in the tree it was made from.
#[derive(Debug)]
pub struct Collapsed {
    pub tree: Tree,
    pub facts: TreeFacts,
    /// Internal nodes left out.
    pub hidden: usize,
}

impl Tree {
    /// Whether `n` is on a branch of at most `most`. A missing length is
    /// not short, and the root is on no branch.
    fn is_short(&self, n: NodeId, most: f64) -> bool {
        n != self.root() && self.length(n).is_some_and(|length| length <= most)
    }

    /// Whether every branch has a length of at most `most`.
    pub fn all_short(&self, most: f64) -> bool {
        self.preorder()
            .into_iter()
            .all(|n| n == self.root() || self.is_short(n, most))
    }

    /// The tree with each internal node on a branch of at most `most` left
    /// out, its length passed on to the branches below it. `None` when
    /// there is no such node.
    pub fn collapsed(&self, most: f64) -> Option<Collapsed> {
        let hides = |n| !self.is_tip(n) && self.is_short(n, most);
        let order = self.preorder();
        let hidden = order.iter().filter(|&&n| hides(n)).count();
        if hidden == 0 {
            return None;
        }
        let mut tree = self.clone();
        let mut children = Vec::new();
        // Nodes still to place under the kept node, the next one last, each
        // with the length of the hidden branches above it, if any.
        let mut stack: Vec<(NodeId, Option<f64>)> = Vec::new();
        for n in order {
            if hides(n) || !self.children(n).any(hides) {
                continue;
            }
            children.clear();
            self.stack_children(n, None, &mut stack);
            while let Some((child, above)) = stack.pop() {
                if hides(child) {
                    let length = self.length(child).unwrap_or(0.0);
                    self.stack_children(child, Some(above.unwrap_or(0.0) + length), &mut stack);
                    tree.unlink(child);
                    continue;
                }
                if let Some(above) = above {
                    tree.set_length(child, Some(above + self.length(child).unwrap_or(0.0)));
                    tree.parent.set(child as usize, n);
                }
                children.push(child);
            }
            // All at once: one splice per hidden node would go through the
            // whole of a big polytomy each time.
            tree.set_children(n, &children);
        }
        Some(Collapsed {
            facts: TreeFacts::of(&tree),
            tree,
            hidden,
        })
    }

    /// Put `n`'s children on `stack`, the first on top, each with `above`.
    fn stack_children(
        &self,
        n: NodeId,
        above: Option<f64>,
        stack: &mut Vec<(NodeId, Option<f64>)>,
    ) {
        let mut child = *self.last_child.get(n as usize);
        while child != NONE {
            stack.push((child, above));
            child = *self.prev_sibling.get(child as usize);
        }
    }

    /// Clear the links of a node whose neighbors are being linked anew.
    fn unlink(&mut self, n: NodeId) {
        for col in [
            &mut self.parent,
            &mut self.first_child,
            &mut self.last_child,
            &mut self.next_sibling,
            &mut self.prev_sibling,
        ] {
            col.set(n as usize, NONE);
        }
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::tree::newick::tests::{arb_tree, caterpillar, tree};
    use crate::tree::newick::to_newick;
    use proptest::prelude::*;

    /// The tree as collapsed, written out, and how many nodes are hidden.
    fn drawn(text: &str, most: f64) -> Option<(String, usize)> {
        let collapsed = tree(text).collapsed(most)?;
        let written = to_newick(&collapsed.tree, collapsed.tree.root());
        Some((written.trim().to_string(), collapsed.hidden))
    }

    #[test]
    fn short_branches_join_their_parent_in_place() {
        assert_eq!(
            drawn(
                "((A:1,B:1):0.000001,(C:1,(D:1,E:1):0):1,F:0.000002);",
                0.000005
            ),
            Some((
                "(A:1.000001,B:1.000001,(C:1,D:1,E:1):1,F:0.000002);".to_string(),
                2
            ))
        );
    }

    #[test]
    fn nested_short_branches_collapse_together() {
        assert_eq!(
            drawn("(X:1,(A:1,(B:1,(C:1,D:1):0):0):0,Y:1);", 0.0),
            Some(("(X:1,A:1,B:1,C:1,D:1,Y:1);".to_string(), 3))
        );
    }

    #[test]
    fn negative_lengths_are_short_and_missing_ones_are_not() {
        assert_eq!(
            drawn("((A:1,B:1):-0.5,(C,D),(E,F:1):0);", 0.0),
            Some(("(A:0.5,B:0.5,(C,D),E:0,F:1);".to_string(), 2))
        );
    }

    #[test]
    fn nothing_short_gives_nothing() {
        assert_eq!(drawn("((A:1,B:0):1,C:0);", 0.0), None);
        // The root's own length is not a branch of the tree.
        assert_eq!(drawn("((A:1,B:1):1,C:1):0;", 0.0), None);
    }

    #[test]
    fn all_short_needs_every_length() {
        assert!(tree("((A:0,B:0):0,C:0);").all_short(0.0));
        assert!(tree("((A:0,B:0):0,C:0):7;").all_short(0.0));
        assert!(!tree("((A:0,B:0):0,C:1);").all_short(0.0));
        assert!(!tree("((A:0,B:0):0,C);").all_short(0.0));
    }

    #[test]
    fn a_deep_run_of_short_branches_does_not_recurse() {
        let collapsed = tree(&caterpillar(200_000, ":0")).collapsed(0.0).unwrap();
        assert_eq!(collapsed.hidden, 199_999);
        assert_eq!(
            collapsed.tree.children(collapsed.tree.root()).count(),
            200_001
        );
    }

    /// Random trees whose lengths are missing, 0, 0.000001 or 0.5.
    pub(crate) fn arb_lengths() -> impl Strategy<Value = Tree> {
        let length = prop::sample::select(vec![None, Some(0.0), Some(0.000001), Some(0.5)]);
        (arb_tree(true), proptest::collection::vec(length, 60)).prop_map(|(mut t, lengths)| {
            for (n, length) in t.preorder().into_iter().zip(lengths.into_iter().cycle()) {
                t.set_length(n, length);
            }
            t
        })
    }

    proptest! {
        #[test]
        fn a_collapsed_tree_keeps_its_tips_and_depths(t in arb_lengths()) {
            let before = to_newick(&t, t.root());
            let facts = TreeFacts::of(&t);
            let short = |n| t.length(n).is_some_and(|length| length <= 0.000005);
            let inner: Vec<_> = t
                .preorder()
                .into_iter()
                .filter(|&n| !t.is_tip(n) && n != t.root())
                .collect();
            let shorts = inner.iter().filter(|&&n| short(n)).count();
            let collapsed = t.collapsed(0.000005);
            prop_assert_eq!(to_newick(&t, t.root()), before);
            prop_assert_eq!(collapsed.as_ref().map_or(0, |c| c.hidden), shorts);
            if let Some(c) = collapsed {
                prop_assert_eq!(c.tree.tips(), t.tips());
                prop_assert_eq!(c.tree.root(), t.root());
                for n in c.tree.preorder() {
                    prop_assert_eq!(c.facts.tips(n), facts.tips(n));
                    prop_assert_eq!(c.facts.first_tip(n), facts.first_tip(n));
                    prop_assert_eq!(c.facts.last_tip(n), facts.last_tip(n));
                    prop_assert!((c.facts.depth(n) - facts.depth(n)).abs() < 1e-4);
                }
                for n in inner {
                    prop_assert_eq!(c.facts.contains(n), !short(n));
                }
            }
        }
    }
}
