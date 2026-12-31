//! The clades colored with `C`: which there are, where edits have taken
//! them, and the color of each node.

use std::cmp::Reverse;
use std::sync::Arc;

use seqpeeq_core::{NodeId, Tree, TreeFacts};

use crate::palette::CLADES;
use crate::tree_view::common_ancestor;

/// A place in [`CLADES`].
pub type CladeColor = u8;

/// One colored clade.
#[derive(Clone, Debug)]
struct Mark {
    /// Its tips when it was colored. An edit may remove some, and an undo
    /// bring them back; a tip keeps its number through both.
    tips: Arc<[NodeId]>,
    color: CladeColor,
    /// The smallest clade holding those tips, or `None` while they are not
    /// one clade or are all gone.
    node: Option<NodeId>,
}

impl Mark {
    /// Find the clade again after an edit. Returns whether its tips are
    /// still there but no longer one clade.
    fn locate(&mut self, tree: &Tree, facts: &TreeFacts) -> bool {
        let left = || self.tips.iter().filter(|&&n| facts.contains(n));
        let order = |n: &&NodeId| facts.order(**n);
        let ends = left().min_by_key(order).zip(left().max_by_key(order));
        // Every tip left lies between the first and the last, so all are
        // below their common ancestor, and are its clade if it has no more.
        self.node = ends
            .map(|(&first, &last)| common_ancestor(tree, facts, first, last))
            .filter(|&n| facts.tips(n) as usize == left().count());
        self.node.is_none() && ends.is_some()
    }
}

/// What `C` did.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Toggled {
    Colored(CladeColor),
    /// The color was taken off the clades.
    Removed,
    /// Every color was taken off, as the whole tree was chosen.
    Cleared,
    /// The whole tree was chosen and nothing was colored.
    Nothing,
}

/// The colored clades of one tree.
#[derive(Clone, Debug, Default)]
pub struct Clades {
    /// Those holding the most tips first, so that a clade comes before the
    /// clades within it.
    marks: Vec<Mark>,
    /// The color of each node by its number: that of the smallest colored
    /// clade holding it. Empty while no clade is colored.
    of_node: Vec<Option<CladeColor>>,
    /// The color last given.
    last: Option<CladeColor>,
}

impl Clades {
    /// Whether any clade has a color, drawn or not.
    pub fn is_empty(&self) -> bool {
        self.marks.is_empty()
    }

    /// The color `n` is drawn in.
    pub fn color(&self, n: NodeId) -> Option<CladeColor> {
        self.of_node.get(n as usize).copied().flatten()
    }

    /// The colors within the clade at `n` that `n` itself is not drawn in,
    /// each once, top to bottom.
    pub fn inside(&self, facts: &TreeFacts, n: NodeId) -> Vec<CladeColor> {
        let (Some(at), Some(end)) = (facts.order(n), facts.order(facts.last_tip(n))) else {
            return Vec::new();
        };
        let own = self.color(n);
        let mut found: Vec<(u32, CladeColor)> = self
            .marks
            .iter()
            .filter(|mark| Some(mark.color) != own)
            .filter_map(|mark| Some((facts.order(mark.node?)?, mark.color)))
            .filter(|&(order, _)| order > at && order <= end)
            .collect();
        found.sort_unstable();
        let mut colors = Vec::new();
        for (_, color) in found {
            if !colors.contains(&color) {
                colors.push(color);
            }
        }
        colors
    }

    /// Give `targets` one new color, or take theirs off if each has one of
    /// its own. The whole tree among them takes every color off.
    pub fn toggle(&mut self, tree: &Tree, facts: &TreeFacts, targets: &[NodeId]) -> Toggled {
        let whole = |&n: &NodeId| facts.tips(n) as usize == facts.total_tips();
        if targets.iter().any(whole) {
            if self.marks.is_empty() {
                return Toggled::Nothing;
            }
            self.marks.clear();
            self.of_node = Vec::new();
            return Toggled::Cleared;
        }
        // A node with one child is the same clade as that child.
        let nodes: Vec<NodeId> = targets
            .iter()
            .map(|&n| common_ancestor(tree, facts, facts.first_tip(n), facts.last_tip(n)))
            .collect();
        let has_own = |n: &NodeId| self.marks.iter().any(|mark| mark.node == Some(*n));
        let all_have = nodes.iter().all(has_own);
        self.marks
            .retain(|mark| !mark.node.is_some_and(|n| nodes.contains(&n)));
        let done = if all_have {
            Toggled::Removed
        } else {
            let color = self.next_color();
            self.last = Some(color);
            for (i, &n) in nodes.iter().enumerate() {
                if nodes[..i].contains(&n) {
                    continue;
                }
                self.marks.push(Mark {
                    tips: tree
                        .preorder_from(n)
                        .into_iter()
                        .filter(|&n| tree.is_tip(n))
                        .collect(),
                    color,
                    node: Some(n),
                });
            }
            self.marks.sort_by_key(|mark| Reverse(mark.tips.len()));
            Toggled::Colored(color)
        };
        self.paint(tree);
        done
    }

    /// The color the fewest clades have; of several, the first after the
    /// one last given, so that taking a color off and coloring again gives
    /// another.
    fn next_color(&self) -> CladeColor {
        let n = CLADES.len();
        let from = self.last.map_or(0, |last| last as usize + 1);
        (0..n)
            .map(|i| ((from + i) % n) as CladeColor)
            .min_by_key(|&color| self.marks.iter().filter(|mark| mark.color == color).count())
            .expect("there are colors")
    }

    /// Follow an edit, undo or redo. Returns how many clades it hid: those
    /// whose tips are still there but no longer one clade.
    pub fn locate(&mut self, tree: &Tree, facts: &TreeFacts) -> usize {
        let mut hidden = 0;
        for mark in &mut self.marks {
            let shown = mark.node.is_some();
            hidden += usize::from(mark.locate(tree, facts) && shown);
        }
        self.paint(tree);
        hidden
    }

    /// Work out the color of every node, parents before children, so that
    /// drawing never walks up a deep tree.
    fn paint(&mut self, tree: &Tree) {
        self.of_node = Vec::new();
        if self.marks.iter().all(|mark| mark.node.is_none()) {
            return;
        }
        let preorder = tree.preorder();
        let slots = preorder.iter().max().map_or(0, |&n| n as usize + 1);
        self.of_node = vec![None; slots];
        // The smaller clade comes later and wins if pruning made two one.
        for mark in &self.marks {
            if let Some(n) = mark.node {
                self.of_node[n as usize] = Some(mark.color);
            }
        }
        for n in preorder {
            if self.of_node[n as usize].is_none()
                && let Some(parent) = tree.parent(n)
            {
                self.of_node[n as usize] = self.of_node[parent as usize];
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tree_view::tests::{Doc, T, apply, doc, random_tree_text, tip};
    use std::collections::BTreeSet;

    /// The smallest clade holding the tips `names`.
    fn clade(doc: &Doc, names: &[&str]) -> NodeId {
        names
            .iter()
            .map(|name| tip(doc.tree(), name))
            .reduce(|a, b| common_ancestor(doc.tree(), doc.facts(), a, b))
            .unwrap()
    }

    fn toggle(clades: &mut Clades, doc: &Doc, targets: &[&[&str]]) -> Toggled {
        let nodes: Vec<NodeId> = targets.iter().map(|names| clade(doc, names)).collect();
        clades.toggle(doc.tree(), doc.facts(), &nodes)
    }

    /// Each tip's color, top to bottom: `A0 B0 C-`.
    fn colors(clades: &Clades, doc: &Doc) -> String {
        let tree = doc.tree();
        let tips: Vec<String> = tree
            .tips()
            .into_iter()
            .map(|n| {
                let color = clades.color(n).map_or("-".to_string(), |c| c.to_string());
                format!("{}{color}", tree.label(n).unwrap())
            })
            .collect();
        tips.join(" ")
    }

    /// Run a command and follow it, as the view does.
    fn edit(clades: &mut Clades, doc: &mut Doc, line: &str) -> usize {
        apply(doc, line);
        clades.locate(doc.tree(), doc.facts())
    }

    #[test]
    fn a_clade_is_colored_uncolored_and_given_another_color() {
        let doc = doc(T);
        let mut clades = Clades::default();
        assert_eq!(
            toggle(&mut clades, &doc, &[&["D", "E"]]),
            Toggled::Colored(0)
        );
        assert_eq!(colors(&clades, &doc), "A- B- C- D0 E0 F-");
        assert_eq!(clades.color(clade(&doc, &["D", "E"])), Some(0), "its stem");
        assert_eq!(clades.color(clade(&doc, &["C", "D"])), None);
        assert_eq!(toggle(&mut clades, &doc, &[&["D", "E"]]), Toggled::Removed);
        assert_eq!(colors(&clades, &doc), "A- B- C- D- E- F-");
        assert!(clades.is_empty());
        assert_eq!(
            toggle(&mut clades, &doc, &[&["D", "E"]]),
            Toggled::Colored(1)
        );
    }

    #[test]
    fn the_least_used_color_is_next() {
        let doc = doc(&format!(
            "({});",
            (0..12)
                .map(|i| format!("t{i}"))
                .collect::<Vec<_>>()
                .join(",")
        ));
        let mut clades = Clades::default();
        let n = CLADES.len();
        for i in 0..n + 1 {
            assert_eq!(
                toggle(&mut clades, &doc, &[&[&format!("t{i}")]]),
                Toggled::Colored((i % n) as u8)
            );
        }
        // t3 had the only use of color 3.
        toggle(&mut clades, &doc, &[&["t3"]]);
        assert_eq!(toggle(&mut clades, &doc, &[&["t11"]]), Toggled::Colored(3));
    }

    #[test]
    fn several_clades_share_a_color_and_lose_it_together() {
        let doc = doc(T);
        let mut clades = Clades::default();
        let both: &[&[&str]] = &[&["A", "B"], &["F"]];
        toggle(&mut clades, &doc, &[&["F"]]);
        assert_eq!(toggle(&mut clades, &doc, both), Toggled::Colored(1));
        assert_eq!(colors(&clades, &doc), "A1 B1 C- D- E- F1");
        assert_eq!(toggle(&mut clades, &doc, both), Toggled::Removed);
        assert!(clades.is_empty());
    }

    #[test]
    fn the_inner_clade_keeps_its_color_whichever_came_first() {
        let doc = doc(T);
        let (inner, outer): (&[&str], &[&str]) = (&["D", "E"], &["C", "D"]);
        for (first, second, expected) in [
            (inner, outer, "A- B- C1 D0 E0 F-"),
            (outer, inner, "A- B- C0 D1 E1 F-"),
        ] {
            let mut clades = Clades::default();
            toggle(&mut clades, &doc, &[first]);
            toggle(&mut clades, &doc, &[second]);
            assert_eq!(colors(&clades, &doc), expected);
        }
    }

    #[test]
    fn the_root_clears_every_color() {
        let doc = doc(T);
        let mut clades = Clades::default();
        assert_eq!(toggle(&mut clades, &doc, &[&["A", "F"]]), Toggled::Nothing);
        toggle(&mut clades, &doc, &[&["A"]]);
        toggle(&mut clades, &doc, &[&["D", "E"]]);
        assert_eq!(
            toggle(&mut clades, &doc, &[&["A"], &["A", "F"]]),
            Toggled::Cleared
        );
        assert_eq!(colors(&clades, &doc), "A- B- C- D- E- F-");
    }

    #[test]
    fn colors_within_a_clade_are_listed_once_top_to_bottom() {
        let doc = doc("((A,B,C,(D,E)),F);");
        let mut clades = Clades::default();
        toggle(&mut clades, &doc, &[&["D", "E"]]);
        toggle(&mut clades, &doc, &[&["A"], &["B"]]);
        let outer = clade(&doc, &["A", "D"]);
        assert_eq!(clades.inside(doc.facts(), outer), [1, 0]);
        assert_eq!(clades.inside(doc.facts(), clade(&doc, &["D", "E"])), []);
        toggle(&mut clades, &doc, &[&["A", "D"]]);
        assert_eq!(clades.inside(doc.facts(), outer), [1, 0], "not its own");
    }

    #[test]
    fn a_color_follows_its_clade_through_edits() {
        let mut doc = doc(T);
        let mut clades = Clades::default();
        toggle(&mut clades, &doc, &[&["C", "D"]]);
        for (line, expected) in [
            // The clade's own node goes with C; its color passes to (D,E).
            ("tree prune --tip C", "A- B- D0 E0 F-"),
            ("tree prune --tip D", "A- B- E0 F-"),
            ("undo", "A- B- D0 E0 F-"),
            ("undo", "A- B- C0 D0 E0 F-"),
            ("tree ladderize", "F- A- B- C0 D0 E0"),
            ("tree rename --tip D --to Q", "F- A- B- C0 Q0 E0"),
            ("tree prune --mrca C --mrca E", "F- A- B-"),
            ("undo", "F- A- B- C0 Q0 E0"),
        ] {
            assert_eq!(edit(&mut clades, &mut doc, line), 0, "{line}");
            assert_eq!(colors(&clades, &doc), expected, "{line}");
        }
    }

    #[test]
    fn a_root_within_a_clade_hides_its_color_until_it_moves_out() {
        let mut doc = doc(T);
        let mut clades = Clades::default();
        toggle(&mut clades, &doc, &[&["C", "D"]]);
        toggle(&mut clades, &doc, &[&["D", "E"]]);
        // Outside, and on the clade's own branch, both stay.
        assert_eq!(edit(&mut clades, &mut doc, "tree reroot --tip A"), 0);
        assert_eq!(colors(&clades, &doc), "A- B- C0 D1 E1 F-");
        let on_stem = "tree reroot --mrca C --mrca E";
        assert_eq!(edit(&mut clades, &mut doc, on_stem), 0);
        assert!(colors(&clades, &doc).contains("C0 D1 E1"));
        // Between C and (D,E): C's side is no longer a clade with them.
        let within = "tree reroot --mrca D --mrca E";
        assert_eq!(edit(&mut clades, &mut doc, within), 1);
        let shown = colors(&clades, &doc);
        assert!(shown.contains("D1 E1") && shown.contains("C-"), "{shown}");
        // It is hidden once, and comes back.
        assert_eq!(edit(&mut clades, &mut doc, "tree ladderize"), 0);
        assert_eq!(edit(&mut clades, &mut doc, "tree reroot --tip F"), 0);
        assert!(colors(&clades, &doc).contains("C0"));
    }

    #[test]
    fn a_color_is_shown_exactly_when_its_tips_are_a_clade() {
        let mut doc = doc(&random_tree_text(24));
        let names = |doc: &Doc, n: NodeId| -> BTreeSet<String> {
            let tree = doc.tree();
            let tips = tree.preorder_from(n).into_iter();
            tips.filter(|&n| tree.is_tip(n))
                .map(|n| tree.label(n).unwrap().to_string())
                .collect()
        };
        // Every clade but the whole tree, each alone.
        let start: Vec<(BTreeSet<String>, Clades)> = doc
            .tree()
            .preorder()
            .into_iter()
            .skip(1)
            .map(|n| {
                let mut clades = Clades::default();
                clades.toggle(doc.tree(), doc.facts(), &[n]);
                (names(&doc, n), clades)
            })
            .collect();
        let mut marked = start;
        for step in 0..60 {
            let nodes = doc.tree().preorder().len();
            match step % 6 {
                1 | 3 => apply(
                    &mut doc,
                    &format!("tree reroot --node {}", 3 + step * 7 % (nodes - 3)),
                ),
                2 => apply(&mut doc, "tree ladderize --reverse"),
                4 if doc.tree().tip_count() > 8 => {
                    let tips = doc.tree().tips();
                    let name = doc
                        .tree()
                        .label(tips[step % tips.len()])
                        .unwrap()
                        .to_string();
                    apply(&mut doc, &format!("tree prune --tip {name}"));
                }
                5 if step % 4 == 1 => apply(&mut doc, "undo"),
                _ => {}
            }
            let all = names(&doc, doc.tree().root());
            let now: Vec<(NodeId, BTreeSet<String>)> = doc
                .tree()
                .preorder()
                .into_iter()
                .map(|n| (n, names(&doc, n)))
                .collect();
            for (tips, clades) in &mut marked {
                clades.locate(doc.tree(), doc.facts());
                let left: BTreeSet<String> = tips.intersection(&all).cloned().collect();
                let is_clade = now.iter().any(|(_, below)| *below == left);
                for (n, below) in &now {
                    let expected = is_clade && below.is_subset(&left);
                    assert_eq!(
                        clades.color(*n).is_some(),
                        expected,
                        "step {step}: {left:?}"
                    );
                }
            }
        }
    }
}
