//! The state of one open tree's view: which clade is shown, the cursor,
//! the selection, and the rows fitted to the screen.

use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap, HashSet};
use std::sync::Arc;

use crate::clades::Clades;
use seqpeeq_core::{Collapsed, Distances, LinkSummary, NodeId, Tree, TreeDoc, TreeFacts};

/// The longest branch drawn as none until `c` says otherwise: programs
/// write 0.000001 or so for a branch of no length.
pub const SHORT: f64 = 0.000005;

/// The short branches of one state of a tree.
#[derive(Debug)]
pub struct Short {
    /// The longest branch that is short.
    pub most: f64,
    /// The tree without the internal nodes on short branches; `None` when
    /// there is no such node.
    pub collapsed: Option<Collapsed>,
}

/// The tree and facts to lay out, draw, move and click on: without the
/// nodes on short branches, whose numbers are the same in both.
pub fn drawn<'a>(doc: &'a TreeDoc, short: Option<&'a Short>) -> (&'a Tree, &'a TreeFacts) {
    match short.and_then(|short| short.collapsed.as_ref()) {
        Some(collapsed) => (&collapsed.tree, &collapsed.facts),
        None => (doc.tree(), doc.facts()),
    }
}

/// One row of the drawn tree: a tip, a collapsed clade, or a spacer that
/// holds only the joint of `node` between its two middle children.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Row {
    pub node: NodeId,
    /// False for a tip and a spacer.
    pub collapsed: bool,
    pub spacer: bool,
}

/// A search of tip names, as found in one state of the tree.
#[derive(Clone, Debug, PartialEq)]
pub struct TreeSearch {
    pub pattern: String,
    /// The matching tips, top to bottom.
    pub matches: Vec<NodeId>,
    /// For each node number, how many matches its clade holds.
    pub inside: Vec<u32>,
    pub revision: u64,
}

impl TreeSearch {
    /// The tips whose name matches `pattern` (case ignored), each counted
    /// into every clade above it in one pass up the tree.
    pub fn find(doc: &TreeDoc, pattern: &str) -> seqpeeq_core::Result<TreeSearch> {
        let matches = doc.find_tips(pattern)?;
        let tree = doc.tree();
        let preorder = tree.preorder();
        let slots = preorder.iter().max().map_or(0, |&n| n as usize + 1);
        let mut inside = vec![0u32; slots];
        for &m in &matches {
            inside[m as usize] = 1;
        }
        for &n in preorder.iter().rev() {
            if let Some(parent) = tree.parent(n)
                && n != tree.root()
            {
                inside[parent as usize] += inside[n as usize];
            }
        }
        Ok(TreeSearch {
            pattern: pattern.to_string(),
            matches,
            inside,
            revision: doc.revision(),
        })
    }

    /// The match after `from` in drawing order (or before it, going back),
    /// wrapping around; `from` itself counts when `inclusive`. Gives its
    /// index among the matches.
    pub fn next(
        &self,
        facts: &TreeFacts,
        from: NodeId,
        forward: bool,
        inclusive: bool,
    ) -> Option<(usize, NodeId)> {
        if self.matches.is_empty() {
            return None;
        }
        let at = facts.order(from).unwrap_or(0);
        let order = |&m: &NodeId| facts.order(m).unwrap_or(0);
        // The first match at or after `from`.
        let after = self.matches.partition_point(|m| order(m) < at);
        let on = self.matches.get(after).is_some_and(|m| order(m) == at);
        let n = self.matches.len();
        let index = match (forward, inclusive && on) {
            (_, true) => after,
            (true, false) if on => (after + 1) % n,
            (true, false) => after % n,
            (false, false) => (after + n - 1) % n,
        };
        Some((index, self.matches[index]))
    }
}

#[derive(Clone, Debug)]
pub struct TreeView {
    /// The clade chosen with `+ - z`.
    pub zoom: NodeId,
    /// The clade drawn: `zoom`, or lower when the path to the cursor does
    /// not fit.
    pub shown: NodeId,
    pub cursor: NodeId,
    /// The tips and clades picked, in the order picked.
    pub picked: Vec<NodeId>,
    pub opened: HashSet<NodeId>,
    pub closed: HashSet<NodeId>,
    /// Branches drawn with equal lengths.
    pub equal: bool,
    /// The longest branch to draw as none; `None` draws every branch.
    pub threshold: Option<f64>,
    /// The tree's short branches, worked out by [`TreeView::collapse`];
    /// `None` when none is drawn as none.
    pub short: Option<Arc<Short>>,
    /// The tip the others' distances are measured from.
    pub target: Option<NodeId>,
    /// Those distances, worked out by [`TreeView::measure`]; `None` while
    /// the target is not in the tree.
    pub distances: Option<Arc<Distances>>,
    /// The clades colored with `C`.
    pub clades: Clades,
    /// When a clade was last colored or uncolored, against other trees.
    pub colored_at: u64,
    pub search: Option<TreeSearch>,
    pub found: Option<NodeId>,
    /// In drawing order, top to bottom.
    pub rows: Vec<Row>,
    /// The first row on screen.
    pub top: usize,
    /// The rows the screen has for the tree.
    pub height: usize,
    /// The tree's revision the view was last repaired for.
    pub revision: u64,
    pub link: Option<LinkSummary>,
    /// What `link` was worked out for: the tree's revision, the
    /// alignment's dataset id and its revision.
    pub link_key: Option<(u64, u64, u64)>,
    /// The row each open node's junction is drawn on.
    pub junction: HashMap<NodeId, usize>,
    /// The rows of each open node's first and last child.
    pub span: HashMap<NodeId, (usize, usize)>,
    /// The first and last row of each open node's clade.
    pub extent: HashMap<NodeId, (usize, usize)>,
    /// The largest distance and the most branches from the shown clade's
    /// node to a row's node.
    pub farthest: (f32, u32),
    /// Children `←` came up from, most recent last.
    came_from: Vec<NodeId>,
    /// The internal nodes drawn open.
    open: HashSet<NodeId>,
    /// The row the cursor is drawn on.
    at: Option<usize>,
    /// The root when last fitted, to follow a reroot.
    root: NodeId,
}

/// What opening a clade adds.
#[derive(Default)]
struct Expansion {
    opened: Vec<NodeId>,
    /// Collapsed clades that could be opened next.
    candidates: Vec<NodeId>,
    /// Rows added.
    added: usize,
}

/// An open node being laid out: its children still to visit, the rows of
/// its first and last child placed so far, the rows before it, and its
/// spacer, which goes after `spacer_after` children; or, with an odd
/// number of children, the middle one, whose row is the joint's.
struct Frame<I> {
    n: NodeId,
    kids: I,
    first: Option<usize>,
    last: usize,
    before: usize,
    placed: usize,
    spacer_after: Option<usize>,
    middle_child: Option<usize>,
    joint: Option<usize>,
}

/// How many children `n` has.
fn kids(tree: &Tree, n: NodeId) -> usize {
    tree.children(n).count()
}

/// The two middle children of a node with an even number of them.
fn middle(tree: &Tree, n: NodeId) -> Option<(NodeId, NodeId)> {
    let k = kids(tree, n);
    if k < 2 || k % 2 == 1 {
        return None;
    }
    let mut kids = tree.children(n).skip(k / 2 - 1);
    Some((kids.next()?, kids.next()?))
}

/// Whether `c` is drawn as one row: closed, or open with one child that is.
fn one_row(tree: &Tree, mut c: NodeId, open: &impl Fn(NodeId) -> bool) -> bool {
    while open(c) {
        let mut kids = tree.children(c);
        match (kids.next(), kids.next()) {
            (Some(only), None) => c = only,
            _ => return false,
        }
    }
    true
}

/// Whether open node `n` gets a spacer row for its joint: its two middle
/// children are each one row, so no row lies between them.
fn has_spacer(tree: &Tree, n: NodeId, open: impl Fn(NodeId) -> bool) -> bool {
    middle(tree, n).is_some_and(|(a, b)| one_row(tree, a, &open) && one_row(tree, b, &open))
}

/// Whether `n` has exactly one child.
fn unary(tree: &Tree, n: NodeId) -> bool {
    tree.children(n).nth(1).is_none()
}

/// The rows each node on `path` (from `path_up`) adds when open with only
/// the path below it open: its other children, and its spacer. The node
/// below on the path is one row when it is the cursor or a unary chain
/// down to it.
fn path_rows(tree: &Tree, path: &[NodeId], cursor: NodeId) -> Vec<usize> {
    let mut below_one_row = true;
    path.iter()
        .enumerate()
        .map(|(i, &n)| {
            let below = if i == 0 { cursor } else { path[i - 1] };
            if i > 0 {
                below_one_row = below_one_row && unary(tree, below);
            }
            let spacer =
                middle(tree, n).is_some_and(|(a, b)| below_one_row || (a != below && b != below));
            kids(tree, n) - 1 + usize::from(spacer)
        })
        .collect()
}

/// The ancestors of `to` up to and including `from`, lowest first; `None`
/// when `to` is not in `from`'s clade.
fn path_up(tree: &Tree, from: NodeId, to: NodeId) -> Option<Vec<NodeId>> {
    let mut path = Vec::new();
    if to == from {
        return Some(path);
    }
    let mut at = tree.parent(to);
    while let Some(n) = at {
        path.push(n);
        if n == from {
            return Some(path);
        }
        at = tree.parent(n);
    }
    None
}

/// The smallest clade holding both `a` and `b`.
pub fn common_ancestor(tree: &Tree, facts: &TreeFacts, mut a: NodeId, mut b: NodeId) -> NodeId {
    let up = |n: NodeId| tree.parent(n).unwrap_or(n);
    while facts.steps(a) > facts.steps(b) {
        a = up(a);
    }
    while facts.steps(b) > facts.steps(a) {
        b = up(b);
    }
    while a != b && tree.parent(a).is_some() {
        (a, b) = (up(a), up(b));
    }
    a
}

impl TreeView {
    pub fn new(tree: &Tree) -> TreeView {
        let root = tree.root();
        TreeView {
            zoom: root,
            shown: root,
            cursor: root,
            picked: Vec::new(),
            opened: HashSet::new(),
            closed: HashSet::new(),
            equal: false,
            threshold: Some(SHORT),
            short: None,
            target: None,
            distances: None,
            clades: Clades::default(),
            colored_at: 0,
            search: None,
            found: None,
            rows: Vec::new(),
            top: 0,
            height: 1,
            revision: 0,
            link: None,
            link_key: None,
            junction: HashMap::new(),
            span: HashMap::new(),
            extent: HashMap::new(),
            farthest: (0.0, 0),
            came_from: Vec::new(),
            open: HashSet::new(),
            at: None,
            root,
        }
    }

    /// Work the short branches out again, for `doc` as it now is and the
    /// threshold. A cursor or zoom on a node now hidden moves up to the
    /// nearest node drawn.
    pub fn collapse(&mut self, doc: &TreeDoc) {
        let tree = doc.tree();
        self.short = self
            .threshold
            .filter(|&most| !tree.all_short(most))
            .map(|most| {
                Arc::new(Short {
                    most,
                    collapsed: tree.collapsed(most),
                })
            });
        let short = self.short.clone();
        let (_, facts) = drawn(doc, short.as_deref());
        let up = |n: NodeId| {
            let mut at = n;
            while !facts.contains(at) {
                // A node an edit removed is for `repair` to replace.
                let Some(parent) = doc.facts().contains(at).then(|| tree.parent(at)).flatten()
                else {
                    return n;
                };
                at = parent;
            }
            at
        };
        (self.cursor, self.zoom) = (up(self.cursor), up(self.zoom));
    }

    /// Work the distances from the target out again, for `doc` as it now
    /// is. Tips within the threshold of the closest are as close.
    pub fn measure(&mut self, doc: &TreeDoc) {
        self.distances = self
            .target
            .filter(|&target| doc.facts().contains(target))
            .map(|target| {
                let within = self.threshold.unwrap_or(0.0);
                Arc::new(Distances::from_tip(doc.tree(), target, within))
            });
    }

    /// The tree and facts to lay out, draw, move and click on.
    pub fn drawn<'a>(&'a self, doc: &'a TreeDoc) -> (&'a Tree, &'a TreeFacts) {
        drawn(doc, self.short.as_deref())
    }

    /// Whether `n` is a tip drawn on its parent's line, with no branch.
    pub fn on_line(&self, doc: &TreeDoc, n: NodeId) -> bool {
        let Some(short) = self.short.as_ref().filter(|_| !self.equal) else {
            return false;
        };
        let tree = doc.tree();
        tree.is_tip(n) && tree.length(n).is_some_and(|length| length <= short.most)
    }

    /// Pick `n` alone.
    pub fn pick_only(&mut self, n: NodeId) {
        self.picked = vec![n];
    }

    /// Unpick `n` if it is picked, or else pick it too.
    pub fn toggle_pick(&mut self, n: NodeId) {
        match self.picked.iter().position(|&p| p == n) {
            Some(i) => {
                self.picked.remove(i);
            }
            None => self.picked.push(n),
        }
    }

    /// Widen the last pick, or the cursor's node, to the smallest clade
    /// that also holds `n`.
    pub fn extend_last(&mut self, tree: &Tree, facts: &TreeFacts, n: NodeId) {
        let from = self.picked.pop().unwrap_or(self.cursor);
        let widened = common_ancestor(tree, facts, from, n);
        // Widening may swallow another pick; it is then picked once.
        self.picked.retain(|&p| p != widened);
        self.picked.push(widened);
    }

    /// The tips of every pick, in pre-order of each, each tip once.
    pub fn picked_tips(&self, tree: &Tree) -> Vec<NodeId> {
        let mut seen = HashSet::new();
        self.picked
            .iter()
            .flat_map(|&p| tree.preorder_from(p))
            .filter(|&n| tree.is_tip(n) && seen.insert(n))
            .collect()
    }

    /// Whether `n` is drawn as an open junction.
    pub fn is_open(&self, n: NodeId) -> bool {
        self.open.contains(&n)
    }

    /// Choose what is shown and which clades are open so the rows fit
    /// `height`, then lay out the rows.
    pub fn refit(&mut self, tree: &Tree, facts: &TreeFacts, height: usize) {
        let height = height.max(1);
        self.height = height;
        self.root = tree.root();
        if !facts.contains(self.zoom) {
            self.zoom = tree.root();
        }
        if !facts.contains(self.cursor) {
            self.cursor = self.zoom;
        }
        let path = match path_up(tree, self.zoom, self.cursor) {
            Some(path) => path,
            None => {
                self.zoom = tree.root();
                path_up(tree, self.zoom, self.cursor).unwrap_or_default()
            }
        };
        // The highest node on the path whose own path to the cursor fits;
        // the cursor's parent when none does.
        let mut shown = path.first().copied().unwrap_or(self.zoom);
        let mut keep = path.len().min(1);
        let mut rows = 1;
        for (i, added) in path_rows(tree, &path, self.cursor).into_iter().enumerate() {
            rows += added;
            if rows > height {
                break;
            }
            shown = path[i];
            keep = i + 1;
        }
        self.shown = shown;
        let path: HashSet<NodeId> = path[..keep].iter().copied().collect();

        self.open.clear();
        let mut rows = 1;
        let mut heap = BinaryHeap::new();
        // Clades holding search matches open before any without, so that
        // as many matches as fit get rows of their own.
        let inside = self
            .search
            .as_ref()
            .filter(|search| search.revision == self.revision)
            .map(|search| search.inside.clone());
        let holds_match = |c: NodeId| {
            inside
                .as_ref()
                .is_some_and(|inside| inside.get(c as usize).is_some_and(|&k| k > 0))
        };
        let take = |view: &mut TreeView, ex: Expansion, heap: &mut BinaryHeap<_>| {
            view.open.extend(ex.opened);
            for c in ex.candidates {
                heap.push((holds_match(c), facts.tips(c), Reverse(facts.order(c)), c));
            }
            ex.added
        };
        if !tree.is_tip(shown) {
            let ex = self
                .expand(tree, shown, &path, usize::MAX)
                .expect("no limit");
            rows += take(self, ex, &mut heap);
        }
        while rows < height
            && let Some((_, _, _, c)) = heap.pop()
        {
            if let Some(ex) = self.expand(tree, c, &path, height - rows) {
                rows += take(self, ex, &mut heap);
            }
        }
        self.lay_out(tree, facts);
    }

    /// Open `start` and the clades below it that are always open, unless
    /// that adds more than `limit` rows.
    fn expand(
        &self,
        tree: &Tree,
        start: NodeId,
        path: &HashSet<NodeId>,
        limit: usize,
    ) -> Option<Expansion> {
        let mut ex = Expansion::default();
        let mut stack = vec![start];
        while let Some(n) = stack.pop() {
            ex.opened.push(n);
            let mut k = 0;
            for c in tree.children(n) {
                k += 1;
                if ex.added + k - 1 > limit {
                    return None;
                }
                if tree.is_tip(c) {
                    continue;
                }
                let closed = self.closed.contains(&c);
                let unary = tree.children(c).nth(1).is_none();
                if path.contains(&c) || (!closed && (self.opened.contains(&c) || unary)) {
                    stack.push(c);
                } else if !closed {
                    ex.candidates.push(c);
                }
            }
            ex.added += k - 1;
        }
        // Spacers: each node opened that gets one, and the change to the
        // spacer of `start`'s parent, whose child `start` was one row.
        let opened: HashSet<NodeId> = ex.opened.iter().copied().collect();
        let before = |c: NodeId| self.open.contains(&c);
        let after = |c: NodeId| self.open.contains(&c) || opened.contains(&c);
        let gained = ex
            .opened
            .iter()
            .filter(|&&m| has_spacer(tree, m, after))
            .count();
        // Up through open unary nodes, which pass one row on: the first
        // node above them with more children is the one that may lose it.
        let mut up = tree.parent(start).filter(|&p| before(p));
        while let Some(p) = up.filter(|&p| unary(tree, p)) {
            up = tree.parent(p).filter(|&q| before(q));
        }
        let lost = up.is_some_and(|p| has_spacer(tree, p, before) && !has_spacer(tree, p, after));
        ex.added = (ex.added + gained).saturating_sub(usize::from(lost));
        (ex.added <= limit).then_some(ex)
    }

    /// Rebuild the rows, the junctions and the cursor's row from the open
    /// set, and scroll so the cursor is on screen.
    fn lay_out(&mut self, tree: &Tree, facts: &TreeFacts) {
        self.rows.clear();
        self.junction.clear();
        self.span.clear();
        self.extent.clear();
        let (depth, steps) = (facts.depth(self.shown), facts.steps(self.shown));
        let mut farthest = (0.0f32, 0u32);
        let mut row = |rows: &mut Vec<Row>, node: NodeId| {
            rows.push(Row {
                node,
                collapsed: !tree.is_tip(node),
                spacer: false,
            });
            farthest.0 = farthest.0.max(facts.depth(node) - depth);
            farthest.1 = farthest.1.max(facts.steps(node).saturating_sub(steps));
            rows.len() - 1
        };
        if !self.open.contains(&self.shown) {
            row(&mut self.rows, self.shown);
        } else {
            let open = &self.open;
            let frame = |n: NodeId, before: usize| {
                let k = kids(tree, n);
                Frame {
                    n,
                    kids: tree.children(n),
                    first: None,
                    last: 0,
                    before,
                    placed: 0,
                    spacer_after: has_spacer(tree, n, |c| open.contains(&c)).then_some(k / 2),
                    middle_child: (k % 2 == 1 && k >= 3).then_some(k / 2 + 1),
                    joint: None,
                }
            };
            let mut stack = vec![frame(self.shown, 0)];
            while let Some(top) = stack.last_mut() {
                let y = match top.kids.next() {
                    Some(c) if open.contains(&c) => {
                        stack.push(frame(c, self.rows.len()));
                        continue;
                    }
                    Some(c) => row(&mut self.rows, c),
                    None => {
                        let f = stack.pop().expect("a frame");
                        let first = f.first.unwrap_or(f.last);
                        let y = f.joint.unwrap_or((first + f.last) / 2);
                        self.junction.insert(f.n, y);
                        self.span.insert(f.n, (first, f.last));
                        let end = self.rows.len().saturating_sub(1).max(f.before);
                        self.extent.insert(f.n, (f.before, end));
                        y
                    }
                };
                if let Some(top) = stack.last_mut() {
                    top.first.get_or_insert(y);
                    top.last = y;
                    top.placed += 1;
                    if top.middle_child == Some(top.placed) {
                        top.joint = Some(y);
                    }
                    if top.spacer_after == Some(top.placed) {
                        self.rows.push(Row {
                            node: top.n,
                            collapsed: false,
                            spacer: true,
                        });
                        top.joint = Some(self.rows.len() - 1);
                    }
                }
            }
        }
        self.farthest = farthest;
        self.at = match self.junction.get(&self.cursor) {
            Some(&y) => Some(y),
            None => self.rows.iter().position(|row| row.node == self.cursor),
        };
        self.scroll();
    }

    /// Scroll just enough to show the cursor's row.
    fn scroll(&mut self) {
        let (n, height) = (self.rows.len(), self.height);
        if n <= height {
            self.top = 0;
            return;
        }
        if let Some(at) = self.at {
            if at < self.top {
                self.top = at;
            } else if at >= self.top + height {
                self.top = at + 1 - height;
            }
        }
        self.top = self.top.min(n - height);
    }

    /// The row the cursor is drawn on.
    #[cfg_attr(not(test), allow(dead_code))] // tests check scrolling with it
    pub fn cursor_row(&self) -> Option<usize> {
        self.at
    }

    /// Move the cursor `by` rows, stopping at the first and last.
    pub fn step(&mut self, tree: &Tree, facts: &TreeFacts, by: isize) {
        if let Some(at) = self.at {
            let mut to = at.saturating_add_signed(by).min(self.rows.len() - 1);
            // A spacer is never first or last: step past it.
            if self.rows[to].spacer {
                to = if by > 0 { to + 1 } else { to - 1 };
            }
            let from = self.cursor;
            self.cursor = self.rows[to].node;
            self.came_from.clear();
            // Between two rows of one parent the path, and so the fit,
            // stays the same: only the cursor moves. On a node with a
            // million children this skips laying out a million rows.
            if !self.open.contains(&from)
                && self.rows[at].node == from
                && tree.parent(from) == tree.parent(self.cursor)
            {
                self.at = Some(to);
                return self.scroll();
            }
        }
        self.refit(tree, facts, self.height);
    }

    /// `←`: to the parent, not above the zoomed clade.
    pub fn go_parent(&mut self, tree: &Tree, facts: &TreeFacts) {
        if self.cursor != self.zoom
            && let Some(parent) = tree.parent(self.cursor)
        {
            self.came_from.push(self.cursor);
            self.cursor = parent;
        }
        self.refit(tree, facts, self.height);
    }

    /// `→`: back to the child `←` came from, or the first child.
    pub fn go_child(&mut self, tree: &Tree, facts: &TreeFacts) {
        let back = self
            .came_from
            .last()
            .copied()
            .filter(|&child| tree.parent(child) == Some(self.cursor));
        let to = match back {
            Some(child) => {
                self.came_from.pop();
                Some(child)
            }
            None => {
                self.came_from.clear();
                tree.children(self.cursor).next()
            }
        };
        if let Some(child) = to {
            self.closed.remove(&self.cursor);
            self.cursor = child;
        }
        self.refit(tree, facts, self.height);
    }

    /// Enter: open or close the cursor's clade.
    pub fn toggle(&mut self, tree: &Tree, facts: &TreeFacts) {
        let n = self.cursor;
        if !tree.is_tip(n) && n != self.shown {
            if self.open.contains(&n) {
                self.opened.remove(&n);
                self.closed.insert(n);
            } else {
                self.closed.remove(&n);
                self.opened.insert(n);
            }
        }
        self.refit(tree, facts, self.height);
    }

    /// `+`: show only the cursor's clade (a tip's parent's).
    pub fn zoom_in(&mut self, tree: &Tree, facts: &TreeFacts) {
        let to = if tree.is_tip(self.cursor) {
            tree.parent(self.cursor)
        } else {
            Some(self.cursor)
        };
        if let Some(to) = to {
            self.zoom = to;
            self.closed.remove(&to);
            self.came_from.clear();
        }
        self.refit(tree, facts, self.height);
    }

    /// `-`: show the parent of the zoomed clade.
    pub fn zoom_out(&mut self, tree: &Tree, facts: &TreeFacts) {
        if let Some(parent) = tree.parent(self.zoom) {
            self.zoom = parent;
            self.cursor_into_view(tree);
        }
        self.refit(tree, facts, self.height);
    }

    /// `z`: show the whole tree.
    pub fn zoom_whole(&mut self, tree: &Tree, facts: &TreeFacts) {
        self.zoom = tree.root();
        self.cursor_into_view(tree);
        self.refit(tree, facts, self.height);
    }

    /// Move the cursor up until its path from the zoomed clade fits, so
    /// that the zoomed clade is the one shown.
    fn cursor_into_view(&mut self, tree: &Tree) {
        self.came_from.clear();
        let Some(path) = path_up(tree, self.zoom, self.cursor) else {
            self.cursor = self.zoom;
            return;
        };
        let mut added = path_rows(tree, &path, self.cursor);
        let mut rows = 1 + added.iter().sum::<usize>();
        for (i, &n) in path.iter().enumerate() {
            if rows <= self.height {
                break;
            }
            rows -= added[i];
            self.cursor = n;
            // The nodes up to the first that is not unary now have the
            // cursor, one row, below them: their spacers may come back.
            let rest = &path[(i + 1).min(path.len())..];
            let last = rest
                .iter()
                .position(|&m| !unary(tree, m))
                .map_or(rest.len(), |j| j + 1);
            for (j, now) in path_rows(tree, &rest[..last], n).into_iter().enumerate() {
                rows = rows - added[i + 1 + j] + now;
                added[i + 1 + j] = now;
            }
        }
    }

    /// Follow an edit, undo or redo: keep what still exists, drop what is
    /// gone, and fall back to the whole tree.
    pub fn repair(&mut self, tree: &Tree, facts: &TreeFacts, revision: u64) {
        self.revision = revision;
        // A new root turns clades inside out: the zoomed or selected node
        // may hold other tips now. A tip is still itself.
        let rerooted = tree.root() != self.root;
        if rerooted || !facts.contains(self.zoom) {
            self.zoom = tree.root();
        }
        self.picked
            .retain(|&n| facts.contains(n) && (!rerooted || tree.is_tip(n)));
        self.found = self.found.filter(|&n| facts.contains(n));
        self.opened.retain(|&n| facts.contains(n));
        self.closed.retain(|&n| facts.contains(n));
        self.came_from.clear();
        if facts.contains(self.cursor) {
            self.refit(tree, facts, self.height);
        } else {
            self.cursor = self.zoom;
            self.refit(tree, facts, self.height);
            self.cursor = self.rows[0].node;
            self.refit(tree, facts, self.height);
        }
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use seqpeeq_core::{Command, Session, TreeDoc};

    pub(crate) const T: &str = "((A,B),(C,(D,E)),F);";

    /// A session holding one tree, opened from a temp file. Edits go
    /// through the session, the one path that changes data.
    pub(crate) struct Doc {
        session: Session,
        _dir: tempfile::TempDir,
    }

    impl Doc {
        pub(crate) fn get(&self) -> &TreeDoc {
            self.session.datasets()[0].tree().unwrap()
        }
        pub(crate) fn tree(&self) -> &Tree {
            self.get().tree()
        }
        pub(crate) fn facts(&self) -> &TreeFacts {
            self.get().facts()
        }
        pub(crate) fn revision(&self) -> u64 {
            self.get().revision()
        }
    }

    pub(crate) fn doc(text: &str) -> Doc {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("t.nwk");
        std::fs::write(&path, text).unwrap();
        let mut session = Session::new(None);
        let line = format!("open '{}'", path.display());
        session
            .execute(Command::parse_line(&line).unwrap())
            .unwrap();
        Doc { session, _dir: dir }
    }

    /// Run a command line, such as `tree prune --tip A` or `undo`.
    pub(crate) fn apply(doc: &mut Doc, line: &str) {
        doc.session
            .execute(Command::parse_line(line).unwrap())
            .unwrap();
    }

    /// The one tip named `name`.
    pub(crate) fn tip(tree: &Tree, name: &str) -> NodeId {
        let mut found = tree
            .tips()
            .into_iter()
            .filter(|&n| tree.label(n) == Some(name));
        let tip = found.next().unwrap();
        assert!(found.next().is_none(), "{name} is shared");
        tip
    }

    /// The rows as names; a collapsed clade as `▸` and its first tip.
    pub(crate) fn names(tree: &Tree, view: &TreeView) -> Vec<String> {
        view.rows
            .iter()
            .map(|row| {
                let mut n = row.node;
                while let Some(child) = tree.children(n).next() {
                    n = child;
                }
                let name = tree.label(n).unwrap_or_default();
                if row.spacer {
                    "-".to_string()
                } else if row.collapsed {
                    format!("▸{name}")
                } else {
                    name.to_string()
                }
            })
            .collect()
    }

    /// The tree, its facts and a fresh view fitted to `height` rows.
    pub(crate) fn view(text: &str, height: usize) -> (Tree, TreeFacts, TreeView) {
        let doc = doc(text);
        let (t, f) = (doc.tree().clone(), doc.facts().clone());
        let mut v = TreeView::new(&t);
        v.refit(&t, &f, height);
        (t, f, v)
    }

    pub(crate) fn fitted(text: &str, height: usize) -> Vec<String> {
        let (t, _, v) = view(text, height);
        names(&t, &v)
    }

    #[test]
    fn clades_open_largest_first_then_top_to_bottom() {
        // Spacer rows count: CDE opens first (+2), then AB (+2) does not
        // fit in 6 but DE (+1, as CDE's spacer goes) does.
        assert_eq!(fitted(T, 6), ["▸A", "C", "D", "-", "E", "F"]);
        assert_eq!(fitted(T, 5), ["▸A", "C", "-", "▸D", "F"]);
        assert_eq!(fitted(T, 4), ["▸A", "▸C", "F"]);
        assert_eq!(fitted(T, 3), ["▸A", "▸C", "F"]);
        assert_eq!(
            fitted(T, 1),
            ["▸A", "▸C", "F"],
            "the shown clade is always open; rows scroll"
        );
    }

    /// A random rooted binary tree of `n` tips named `t000000`…, with
    /// random lengths, as Newick text; built and written without recursion.
    pub(crate) fn random_tree_text(n: usize) -> String {
        let mut seed: u64 = 0x2545_f491_4f6c_dd1d;
        let mut next = move |below: usize| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed % below as u64) as usize
        };
        // Nodes 0..n are tips; each later one joins two earlier ones.
        let mut kids: Vec<(usize, usize)> = Vec::with_capacity(n);
        let mut pool: Vec<usize> = (0..n).collect();
        while pool.len() > 1 {
            let i = next(pool.len());
            let a = pool.swap_remove(i);
            let j = next(pool.len());
            let b = pool[j];
            pool[j] = n + kids.len();
            kids.push((a, b));
        }
        let mut text = String::with_capacity(n * 24);
        // Work: a node to write, or a piece of text.
        enum Work {
            Node(usize),
            Text(&'static str),
            Length(usize),
        }
        let mut stack = vec![Work::Text(";"), Work::Node(pool[0])];
        while let Some(work) = stack.pop() {
            match work {
                Work::Text(t) => text.push_str(t),
                Work::Length(k) => text.push_str(&format!(":0.{:03}", k % 1000 + 1)),
                Work::Node(v) if v < n => text.push_str(&format!("t{v:06}")),
                Work::Node(v) => {
                    let (a, b) = kids[v - n];
                    text.push('(');
                    stack.push(Work::Text(")"));
                    stack.push(Work::Length(b * 13));
                    stack.push(Work::Node(b));
                    stack.push(Work::Text(","));
                    stack.push(Work::Length(a * 11));
                    stack.push(Work::Node(a));
                }
            }
        }
        text
    }

    #[test]
    fn the_fit_counts_spacers_and_never_overflows() {
        assert_eq!(fitted(T, 8), ["A", "-", "B", "C", "D", "-", "E", "F"]);
        // The root opens (3 rows); then CDE (+1, +1 spacer); then AB (+1,
        // +1 spacer) makes 7. DE would net +1 (its row and spacer, less
        // CDE's spacer) and does not fit.
        assert_eq!(fitted(T, 7), ["A", "-", "B", "C", "-", "▸D", "F"]);
        for h in 3..40 {
            let (_, _, v) = view(&random_tree_text(30), h);
            assert!(v.rows.len() <= h, "height {h}: {} rows", v.rows.len());
        }
    }

    #[test]
    fn a_spacer_lost_through_a_unary_chain_is_counted() {
        // G's middle child U is a unary chain to X; the root's middle child
        // W is a unary chain to G. Opening G or X takes away the spacer of
        // the node above the chain, and the fit must count that.
        let text = "(((((A,B)X)U,C)G),D);";
        assert_eq!(fitted(text, 6), ["A", "-", "B", "C", "D"]);
    }

    #[test]
    fn a_path_through_a_unary_node_counts_its_spacer() {
        // With the cursor on A, U is one row, so P gets a spacer: A, -, B
        // is 3 rows and does not fit in 2.
        let (t, f, mut v) = view("(((A)U,B)P,(C,D)Q);", 2);
        v.cursor = tip(&t, "A");
        v.refit(&t, &f, 2);
        assert!(v.rows.len() <= 2, "{:?}", names(&t, &v));
        assert_eq!(v.shown, t.parent(tip(&t, "A")).unwrap());
    }

    #[test]
    fn a_cherry_gets_a_spacer_row_for_its_joint() {
        let (t, _, v) = view(T, 20);
        assert_eq!(names(&t, &v), ["A", "-", "B", "C", "D", "-", "E", "F"]);
        let ab = t.parent(tip(&t, "A")).unwrap();
        assert_eq!(v.junction[&ab], 1);
        assert!(!v.rows.first().unwrap().spacer && !v.rows.last().unwrap().spacer);
    }

    #[test]
    fn an_even_polytomy_of_tips_gets_one_spacer_and_an_odd_one_none() {
        assert_eq!(fitted("(A,B,C,D);", 10), ["A", "B", "-", "C", "D"]);
        assert_eq!(fitted("(A,B,C);", 10), ["A", "B", "C"]);
    }

    #[test]
    fn stepping_skips_spacers_and_paging_never_stops_on_one() {
        let (t, f, mut v) = view(T, 20);
        v.cursor = tip(&t, "A");
        v.refit(&t, &f, 20);
        v.step(&t, &f, 1);
        assert_eq!(v.cursor, tip(&t, "B"));
        v.step(&t, &f, -1);
        assert_eq!(v.cursor, tip(&t, "A"));
        v.cursor = tip(&t, "C");
        v.refit(&t, &f, 20);
        v.step(&t, &f, 2); // C, D, then a spacer: lands on E
        assert_eq!(v.cursor, tip(&t, "E"));
        assert!(!v.rows[v.cursor_row().unwrap()].spacer);
    }

    #[test]
    fn clades_opened_or_closed_by_hand_stay_so() {
        let (t, f, mut v) = view(T, 7);
        v.cursor = t.parent(tip(&t, "A")).unwrap();
        v.toggle(&t, &f); // close AB
        assert_eq!(names(&t, &v), ["▸A", "C", "D", "-", "E", "F"]);
        v.toggle(&t, &f); // and open it again
        assert_eq!(names(&t, &v), ["A", "-", "B", "C", "-", "▸D", "F"]);
    }

    #[test]
    fn the_path_to_the_cursor_is_open_and_the_shown_clade_moves_down_when_it_cannot_fit() {
        let (t, f, mut v) = view(T, 5);
        v.cursor = tip(&t, "E");
        v.refit(&t, &f, 5);
        assert_eq!(names(&t, &v), ["C", "D", "-", "E"]);
        assert_eq!(v.shown, t.parent(tip(&t, "C")).unwrap());
        assert_eq!(v.zoom, t.root(), "the zoom chosen by hand is unchanged");
        v.zoom_whole(&t, &f);
        let de = t.parent(tip(&t, "E")).unwrap();
        assert_eq!(
            (v.shown, v.cursor),
            (t.root(), de),
            "the cursor moves up to what fits"
        );
        assert_eq!(names(&t, &v), ["▸A", "C", "-", "▸D", "F"]);
        assert_eq!(v.shown, t.root());
    }

    #[test]
    fn the_cursor_moves_up_until_its_spacers_fit_too() {
        // From E the path costs DE 2, CDE 1, root 2. With the cursor on
        // DE, CDE gains a spacer: 1 + 2 + 2 > 4, so it moves up to CDE.
        let (t, f, mut v) = view(T, 4);
        v.cursor = tip(&t, "E");
        v.refit(&t, &f, 4);
        v.zoom_whole(&t, &f);
        let cde = t.parent(tip(&t, "C")).unwrap();
        assert_eq!((v.shown, v.cursor), (t.root(), cde));
        assert!(v.rows.len() <= 4, "{:?}", names(&t, &v));
    }

    #[test]
    fn moving_steps_rows_parents_and_back_down() {
        let (t, f, mut v) = view(T, 6);
        v.cursor = tip(&t, "D");
        v.go_parent(&t, &f);
        let de = t.parent(tip(&t, "D")).unwrap();
        assert_eq!(v.cursor, de);
        v.go_child(&t, &f);
        assert_eq!(v.cursor, tip(&t, "D"), "back to the child it came from");
        v.step(&t, &f, 1);
        assert_eq!(v.cursor, tip(&t, "E"));
        v.step(&t, &f, 10);
        assert_eq!(v.cursor, tip(&t, "F"), "stops at the last row");
    }

    #[test]
    fn a_star_too_wide_for_the_screen_scrolls_to_the_cursor() {
        let text = format!(
            "({});",
            (0..1000)
                .map(|i| format!("t{i}"))
                .collect::<Vec<_>>()
                .join(",")
        );
        let (t, f, mut v) = view(&text, 20);
        assert_eq!(v.rows.len(), 1001, "1000 tips and the joint's spacer");
        v.step(&t, &f, 500);
        let row = v.cursor_row().unwrap();
        assert!((v.top..v.top + 20).contains(&row), "{row} {}", v.top);
    }

    #[test]
    fn repair_keeps_the_cursor_tip_and_drops_what_is_gone() {
        // Two tips stay after both prunes: a tree needs at least two.
        let mut doc = doc("((A,B),(C,(D,E)),F,G);");
        let mut v = TreeView::new(doc.tree());
        v.refit(doc.tree(), doc.facts(), 6);
        let (e, ab) = (
            tip(doc.tree(), "E"),
            doc.tree().parent(tip(doc.tree(), "A")).unwrap(),
        );
        v.cursor = e;
        v.picked = vec![ab, e];
        v.opened.insert(ab);
        apply(&mut doc, "tree prune --mrca A --mrca B");
        v.repair(doc.tree(), doc.facts(), doc.revision());
        assert_eq!(
            (v.cursor, v.picked.clone(), v.opened.contains(&ab)),
            (e, vec![e], false)
        );
        let cde = doc.tree().parent(tip(doc.tree(), "C")).unwrap();
        v.zoom = cde;
        apply(&mut doc, "tree prune --mrca C --mrca E");
        v.repair(doc.tree(), doc.facts(), doc.revision());
        assert_eq!(
            (v.zoom, v.shown),
            (doc.tree().root(), doc.tree().root()),
            "gone: the whole tree"
        );
        assert_eq!(
            v.cursor, v.rows[0].node,
            "the cursor's tip is gone: the first row"
        );
        apply(&mut doc, "undo");
        v.repair(doc.tree(), doc.facts(), doc.revision());
        assert!(doc.facts().contains(v.cursor));
    }

    #[test]
    fn a_reroot_keeps_the_whole_tree_shown() {
        let mut doc = doc(T);
        let mut v = TreeView::new(doc.tree());
        v.refit(doc.tree(), doc.facts(), 6);
        v.cursor = tip(doc.tree(), "D");
        apply(&mut doc, "tree reroot --tip F");
        v.repair(doc.tree(), doc.facts(), doc.revision());
        assert_eq!((v.zoom, v.shown), (doc.tree().root(), doc.tree().root()));
        assert_eq!(v.rows.len(), 6);
        assert_eq!(v.cursor, tip(doc.tree(), "D"));
    }

    #[test]
    fn a_reroot_shows_the_whole_tree_when_the_zoomed_clade_changed() {
        let mut doc = doc(T);
        let mut v = TreeView::new(doc.tree());
        v.refit(doc.tree(), doc.facts(), 6);
        let (c, cde) = (
            tip(doc.tree(), "C"),
            doc.tree().parent(tip(doc.tree(), "C")).unwrap(),
        );
        v.cursor = c;
        v.zoom = cde;
        v.picked = vec![cde, c];
        v.refit(doc.tree(), doc.facts(), 6);
        apply(&mut doc, "tree reroot --tip D");
        v.repair(doc.tree(), doc.facts(), doc.revision());
        assert_eq!(v.zoom, doc.tree().root(), "not the clade's complement");
        assert_eq!(
            v.picked,
            vec![c],
            "the picked clade holds other tips now; a tip is still itself"
        );
        assert_eq!(v.cursor, c, "a tip is still itself");
    }

    /// A balanced tree of `2^depth` tips named t0, t1, ….
    fn balanced(depth: u32) -> String {
        fn clade(depth: u32, next: &mut u32) -> String {
            if depth == 0 {
                *next += 1;
                return format!("t{}", *next - 1);
            }
            format!("({},{})", clade(depth - 1, next), clade(depth - 1, next))
        }
        format!("{};", clade(depth, &mut 0))
    }

    fn searched(doc: &Doc, pattern: &str, height: usize) -> TreeView {
        let mut v = TreeView::new(doc.tree());
        v.revision = doc.revision();
        v.search = Some(TreeSearch::find(doc.get(), pattern).unwrap());
        v.refit(doc.tree(), doc.facts(), height);
        v
    }

    #[test]
    fn a_search_opens_the_clades_that_hold_matches() {
        let doc = doc(&balanced(6));
        // 15 nodes open on the three paths: 16 rows, and a spacer at each
        // match's cherry.
        let v = searched(&doc, "^t(3|40|62)$", 19);
        assert!(v.rows.len() <= 19);
        let matches = v.search.as_ref().unwrap().matches.clone();
        assert_eq!(matches.len(), 3);
        for m in matches {
            assert!(
                v.rows.iter().any(|r| r.node == m && !r.collapsed),
                "{:?} has its own row",
                doc.tree().label(m)
            );
        }
    }

    #[test]
    fn more_matches_than_rows_still_fit() {
        let doc = doc(&balanced(6));
        let v = searched(&doc, ".", 8);
        assert!(v.rows.len() <= 8, "{}", v.rows.len());
        let inside = &v.search.as_ref().unwrap().inside;
        for r in v.rows.iter().filter(|r| r.collapsed) {
            assert!(inside[r.node as usize] > 0);
        }
    }
}
