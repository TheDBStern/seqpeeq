//! Drawing a fitted tree, and finding what a click lands on.

use std::collections::HashMap;

use ratatui::Frame;
use ratatui::buffer::Buffer;
use ratatui::layout::{Position, Rect};
use ratatui::style::{Modifier, Style};
use seqpeeq_core::{NodeId, Tree, TreeDoc, length_text};
use unicode_width::UnicodeWidthStr;

use super::grid::fit;
use crate::clades::CladeColor;
use crate::palette;
use crate::tree_view::{Row, TreeView};

/// Where the parts of the tree view go.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TreeLayout {
    pub header: Rect,
    pub rows: Rect,
    /// The scale bar's row; empty when drawn with equal lengths or when
    /// there is no room.
    pub scale: Rect,
    /// Columns for branches; names get the rest.
    pub branch_width: u16,
}

/// Whether the shown clade is drawn to scale: lengths are wanted and some
/// tip in it lies beyond it.
fn to_scale(doc: &TreeDoc, view: &TreeView) -> bool {
    let (_, facts) = view.drawn(doc);
    !view.equal && facts.reach(view.shown) > facts.depth(view.shown)
}

pub fn tree_layout(area: Rect, doc: &TreeDoc, view: &TreeView) -> TreeLayout {
    let header = Rect {
        height: area.height.min(1),
        ..area
    };
    let rest = area.height - header.height;
    let scale_height = u16::from(to_scale(doc, view) && rest >= 2);
    let rows = Rect::new(area.x, header.bottom(), area.width, rest - scale_height);
    let scale = Rect::new(area.x, rows.bottom(), area.width, scale_height);
    let end = (view.top + rows.height as usize).min(view.rows.len());
    let widest = view.rows[view.top.min(end)..end]
        .iter()
        .map(|row| {
            let squares = squares_width(&row_squares(doc, view, row));
            row_text(doc, view, row).width() + row_note(doc, view, row).width() + squares
        })
        .max()
        .unwrap_or(0);
    let width = area.width as usize;
    let branch_width = (width / 2).max(width.saturating_sub(widest + 1));
    TreeLayout {
        header,
        rows,
        scale,
        branch_width: branch_width as u16,
    }
}

/// An open node as drawn: its branch runs from its parent's column `from`
/// to its junction at column `x`; its vertical line spans the rows of its
/// first and last child.
#[derive(Clone, Copy, Debug)]
struct Open {
    from: usize,
    x: usize,
    first: usize,
    last: usize,
}

/// Where branches end, relative to the rows' area. Open nodes are placed
/// up front; a row is placed when asked, so a frame costs the rows on
/// screen, not every row.
struct Geometry {
    open: HashMap<NodeId, Open>,
    /// Columns per unit of length, or per branch when `equal`.
    per: f64,
    equal: bool,
    /// The shown clade's distance and branches from the root.
    base: (f32, u32),
    /// The last column a branch may end at.
    cap: usize,
}

impl Geometry {
    /// Columns per unit of length; `None` when drawn with equal lengths.
    fn scale(&self) -> Option<f64> {
        (!self.equal).then_some(self.per)
    }

    /// The column a branch from the line at `from` ends at for node `n`:
    /// `from` itself for a tip with no branch.
    fn place(&self, doc: &TreeDoc, view: &TreeView, n: NodeId, from: usize) -> usize {
        if view.on_line(doc, n) {
            return from;
        }
        let (_, facts) = view.drawn(doc);
        let dist = if self.equal {
            f64::from(facts.steps(n).saturating_sub(self.base.1))
        } else {
            f64::from(facts.depth(n) - self.base.0)
        };
        let scaled = (dist * self.per).round().clamp(0.0, self.cap as f64) as usize;
        // An open node leaves a column for the branches of its tips, so
        // that none of them looks like a tip with no branch.
        let cap = if view.is_open(n) {
            self.cap.saturating_sub(1).max(1)
        } else {
            self.cap
        };
        // A child sits right of its parent while there is room; a ladder
        // deeper than the branches' width shares the last column instead
        // of running off the screen and taking its names with it.
        (1 + scaled).max(from + 1).min(cap).max(from)
    }

    /// Row `y`'s parent's column and the column its branch ends at.
    fn row(&self, doc: &TreeDoc, view: &TreeView, y: usize) -> (usize, usize) {
        let n = view.rows[y].node;
        if n == view.shown {
            return (0, 1);
        }
        let (tree, _) = view.drawn(doc);
        let from = tree
            .parent(n)
            .and_then(|p| self.open.get(&p))
            .map_or(0, |o| o.x);
        (from, self.place(doc, view, n, from))
    }
}

fn geometry(doc: &TreeDoc, view: &TreeView, branch_width: usize) -> Geometry {
    let (tree, facts) = view.drawn(doc);
    let (length, steps) = view.farthest;
    let equal = view.equal || length <= 0.0;
    let far = if equal {
        f64::from(steps)
    } else {
        f64::from(length)
    };
    let span = branch_width.saturating_sub(2) as f64;
    let mut g = Geometry {
        open: HashMap::new(),
        per: if far > 0.0 { span / far } else { 0.0 },
        equal,
        base: (facts.depth(view.shown), facts.steps(view.shown)),
        cap: branch_width.saturating_sub(1).max(1),
    };
    // Each open node's column follows from its parent's: walk up to the
    // nearest one already placed, then place the walk back down.
    for &n in view.junction.keys() {
        let mut walk = Vec::new();
        let mut at = n;
        while !g.open.contains_key(&at) {
            walk.push(at);
            if at == view.shown {
                break;
            }
            match tree.parent(at) {
                Some(parent) if view.is_open(parent) => at = parent,
                _ => break,
            }
        }
        for &m in walk.iter().rev() {
            let (from, x) = if m == view.shown {
                (0, 1)
            } else {
                let from = tree
                    .parent(m)
                    .and_then(|p| g.open.get(&p))
                    .map_or(0, |o| o.x);
                (from, g.place(doc, view, m, from))
            };
            let (first, last) = view.span.get(&m).copied().unwrap_or_default();
            g.open.insert(
                m,
                Open {
                    from,
                    x,
                    first,
                    last,
                },
            );
        }
    }
    g
}

/// Whether row `y` is in a picked clade.
fn selected(view: &TreeView, y: usize) -> bool {
    view.picked.iter().any(|s| match view.extent.get(s) {
        Some(&(first, last)) => (first..=last).contains(&y),
        None => view.rows[y].node == *s,
    })
}

const UP: u8 = 1;
const DOWN: u8 = 2;
const LEFT: u8 = 4;
const RIGHT: u8 = 8;

fn line_char(bits: u8) -> Option<char> {
    Some(match bits {
        0 => return None,
        b if b == UP | DOWN | LEFT | RIGHT => '┼',
        b if b == UP | DOWN | RIGHT => '├',
        b if b == UP | DOWN | LEFT => '┤',
        b if b == DOWN | LEFT | RIGHT => '┬',
        b if b == UP | LEFT | RIGHT => '┴',
        b if b == DOWN | RIGHT => '┌',
        b if b == UP | RIGHT => '└',
        b if b == DOWN | LEFT => '┐',
        b if b == UP | LEFT => '┘',
        b if b & (LEFT | RIGHT) == 0 => '│',
        _ => '─',
    })
}

/// The lines of the tree on screen, as the directions each cell joins.
struct Lines {
    bits: Vec<u8>,
    /// The clade color of each cell.
    colors: Vec<Option<CladeColor>>,
    /// The first row on screen.
    top: usize,
    height: usize,
    width: usize,
}

impl Lines {
    fn set(&mut self, x: usize, y: usize, b: u8) {
        if y >= self.top && y < self.top + self.height && x < self.width {
            self.bits[(y - self.top) * self.width + x] |= b;
        }
    }

    fn paint(&mut self, x: usize, y: usize, color: Option<CladeColor>) {
        if y >= self.top && y < self.top + self.height && x < self.width {
            self.colors[(y - self.top) * self.width + x] = color;
        }
    }

    /// Color a branch from `from` to `to`, but not the cell at `from`: it
    /// is on the line of the node above.
    fn paint_branch(&mut self, from: usize, to: usize, y: usize, color: Option<CladeColor>) {
        for x in from + 1..=to {
            self.paint(x, y, color);
        }
    }

    /// A branch along row `y` from the line at column `from` to `to`.
    fn branch(&mut self, from: usize, to: usize, y: usize, end: u8) {
        self.set(from, y, RIGHT);
        for x in from + 1..to {
            self.set(x, y, LEFT | RIGHT);
        }
        self.set(to, y, end);
    }
}

/// A length for the scale bar: the largest 1, 2 or 5 × 10^k of at most
/// `most`, written out.
fn bar_length(most: f64) -> Option<(f64, String)> {
    if most.is_nan() || most <= 0.0 || most.is_infinite() {
        return None;
    }
    let k = most.log10().floor() as i32;
    let unit = 10f64.powi(k);
    let m = [5.0, 2.0, 1.0]
        .into_iter()
        .find(|&m| m * unit <= most * (1.0 + 1e-9))
        .unwrap_or(1.0);
    let text = if k >= 0 {
        format!("{}", m * unit)
    } else {
        format!("0.{}{}", "0".repeat((-k - 1) as usize), m as u32)
    };
    Some((m * unit, text))
}

/// The columns of a name that its note never takes.
const LEAST_NAME: usize = 4;

/// Draw the tree in `area`: `header` on the first row, then the rows on
/// screen, then the scale bar when there is one.
pub fn draw_tree(frame: &mut Frame, doc: &TreeDoc, view: &TreeView, header: &str, area: Rect) {
    let layout = tree_layout(area, doc, view);
    let buffer = frame.buffer_mut();
    if layout.header.height > 0 && area.width > 1 {
        let room = area.width as usize - 1;
        buffer.set_string(area.x + 1, area.y, fit(header, room), Style::new());
    }
    let g = geometry(doc, view, layout.branch_width as usize);
    let (tree, _) = view.drawn(doc);
    let rows = layout.rows;
    let (top, height, width) = (view.top, rows.height as usize, rows.width as usize);
    let on_screen = |y: usize| y >= top && y < top + height;
    let mut lines = Lines {
        bits: vec![0u8; height * width],
        colors: vec![None; height * width],
        top,
        height,
        width,
    };
    let end = (top + height).min(view.rows.len());
    // A spacer row holds only its node's joint, drawn with the open nodes.
    for y in (top.min(end)..end).filter(|&y| !view.rows[y].spacer) {
        let (from, to) = g.row(doc, view, y);
        if view.on_line(doc, view.rows[y].node) {
            lines.set(from, y, RIGHT);
        } else {
            lines.branch(from, to, y, LEFT | RIGHT);
            lines.paint_branch(from, to, y, view.clades.color(view.rows[y].node));
        }
    }
    for (&n, o) in &g.open {
        let jy = view.junction.get(&n).copied().unwrap_or(o.first);
        lines.branch(o.from, o.x, jy, LEFT);
        for y in o.first.max(top)..=o.last.min((top + height).saturating_sub(1)) {
            let mut b = 0;
            if y > o.first {
                b |= UP;
            }
            if y < o.last {
                b |= DOWN;
            }
            lines.set(o.x, y, b);
        }
    }
    if !view.clades.is_empty() {
        // In a ladder deeper than the screen is wide, nodes share a column:
        // the lowest is painted last, so every frame shows the same one.
        let mut open: Vec<(&NodeId, &Open)> = g.open.iter().collect();
        open.sort_unstable_by_key(|&(&n, _)| doc.facts().order(n));
        for (&n, o) in open {
            let color = view.clades.color(n);
            let jy = view.junction.get(&n).copied().unwrap_or(o.first);
            lines.paint_branch(o.from, o.x, jy, color);
            for y in o.first.max(top)..=o.last.min((top + height).saturating_sub(1)) {
                lines.paint(o.x, y, color);
            }
        }
        // The branch of the clade shown starts on no line.
        if let Some(&jy) = view.junction.get(&view.shown) {
            lines.paint(0, jy, view.clades.color(view.shown));
        }
    }
    for (i, &b) in lines.bits.iter().enumerate() {
        if let Some(c) = line_char(b) {
            let (x, y) = ((i % width) as u16, (i / width) as u16);
            let cell = &mut buffer[(rows.x + x, rows.y + y)];
            cell.set_char(c);
            if let Some(color) = lines.colors[i] {
                cell.set_style(palette::clade(color));
            }
        }
    }
    let at = |x: usize, y: usize| Position::new(rows.x + x as u16, rows.y + (y - top) as u16);
    let dim = Style::new().add_modifier(Modifier::DIM);
    // A support sits on its node's own branch, just before its end.
    let support = |n: NodeId, from: usize, to: usize, y: usize, buffer: &mut Buffer| {
        if let Some(text) = tree.support(n)
            && on_screen(y)
            && to < width
            && to.saturating_sub(from) > text.width()
        {
            buffer.set_string(at(to - text.width(), y).x, at(0, y).y, text, dim);
        }
    };
    for (&n, o) in &g.open {
        let jy = view.junction.get(&n).copied().unwrap_or(o.first);
        support(n, o.from, o.x, jy, buffer);
    }
    let matches = view
        .search
        .as_ref()
        .filter(|search| search.revision == doc.revision());
    for y in (top.min(end)..end).filter(|&y| !view.rows[y].spacer) {
        let row = view.rows[y];
        let (from, to) = g.row(doc, view, y);
        if row.collapsed {
            support(row.node, from, to + 1, y, buffer);
        }
        let start = to + 2;
        if start >= width {
            continue;
        }
        let room = width - start;
        let (name, mut note) = (row_text(doc, view, &row), row_note(doc, view, &row));
        let mut squares = row_squares(doc, view, &row);
        // The name is cut before its note, which is shown whole or not at
        // all: part of a distance reads as another distance.
        // So with the squares, which give way to the note.
        let least = name.width().min(LEAST_NAME);
        if note.width() + squares_width(&squares) + least > room {
            squares.clear();
        }
        if note.width() + least > room {
            note.clear();
        }
        let text = fit(&name, room - note.width() - squares_width(&squares));
        let color = view.clades.color(row.node);
        let mut style = color.map_or(Style::new(), palette::clade);
        if view.target == Some(row.node) {
            style = style.add_modifier(Modifier::BOLD);
        }
        if selected(view, y) {
            style = style.patch(palette::SELECTED);
        }
        if matches
            .is_some_and(|search| search.inside.get(row.node as usize).is_some_and(|&k| k > 0))
        {
            style = style.patch(palette::MATCH);
        }
        if row.node == view.cursor {
            style = style.add_modifier(Modifier::REVERSED);
        }
        let p = at(start, y);
        let (end, _) = buffer.set_stringn(p.x, p.y, text, room, style);
        let (end, _) = buffer.set_stringn(end, p.y, note, room, dim);
        for (i, &color) in squares.iter().enumerate() {
            buffer.set_string(end + 2 + i as u16, p.y, SQUARE, palette::clade(color));
        }
    }
    if view.is_open(view.cursor)
        && let Some(o) = g.open.get(&view.cursor)
    {
        let jy = view.junction.get(&view.cursor).copied().unwrap_or(o.first);
        if on_screen(jy) && o.x < width {
            let p = at(o.x, jy);
            buffer[(p.x, p.y)].modifier.insert(Modifier::REVERSED);
        }
    }
    if layout.scale.height > 0
        && let Some(per) = g.scale()
        && per > 0.0
        && let Some((length, text)) = bar_length(layout.branch_width as f64 / 4.0 / per)
    {
        let n = ((length * per).round() as usize).max(1);
        let mut bar = String::from("├");
        bar.push_str(&"─".repeat(n.saturating_sub(1)));
        bar.push('┤');
        bar.push(' ');
        bar.push_str(&text);
        let room = (layout.scale.width as usize).saturating_sub(1);
        if room > 0 {
            buffer.set_string(
                layout.scale.x + 1,
                layout.scale.y,
                fit(&bar, room),
                Style::new(),
            );
        }
    }
}

fn tips(n: usize) -> String {
    if n == 1 {
        "1 tip".to_string()
    } else {
        format!("{n} tips")
    }
}

/// `1 branch` or `12 branches`.
pub fn branches(n: usize) -> String {
    if n == 1 {
        "1 branch".to_string()
    } else {
        format!("{n} branches")
    }
}

/// `t.nwk · 500 tips · 12 branches ≤ 0.000005 collapsed · linked to a.fa
/// (480 of 500) · showing 12 tips: A … B`.
pub fn header_text(file: &str, doc: &TreeDoc, view: &TreeView, linked: Option<&str>) -> String {
    let (tree, facts) = view.drawn(doc);
    let mut text = format!("{file} · {}", tips(facts.total_tips()));
    // First, as a narrow screen cuts the end: what is hidden is always said.
    if let Some(short) = &view.short
        && let Some(collapsed) = &short.collapsed
    {
        text.push_str(&format!(
            " · {} ≤ {} collapsed",
            branches(collapsed.hidden),
            short.most
        ));
    }
    if let (Some(name), Some(link)) = (linked, view.link) {
        text.push_str(&format!(
            " · linked to {name} ({} of {})",
            link.matched, link.tips
        ));
    }
    if view.shown != tree.root() {
        let name = |n| tree.label(n).unwrap_or_default();
        text.push_str(&format!(
            " · showing {}: {} … {}",
            tips(facts.tips(view.shown) as usize),
            name(facts.first_tip(view.shown)),
            name(facts.last_tip(view.shown))
        ));
    }
    text
}

/// A tip's name, or `▸ 12 tips  First … Last` for a collapsed clade (its
/// label instead of the ends when it has one that is not a support), with
/// `  (3 match)` when the search finds tips inside.
pub fn row_text(doc: &TreeDoc, view: &TreeView, row: &Row) -> String {
    let (tree, facts) = view.drawn(doc);
    let n = row.node;
    if row.spacer {
        return String::new();
    }
    if !row.collapsed {
        return tree.label(n).unwrap_or_default().to_string();
    }
    let name = |n| tree.label(n).unwrap_or_default();
    let mut text = match tree.label(n).filter(|_| tree.support(n).is_none()) {
        Some(label) => format!("▸ {}  {label}", tips(facts.tips(n) as usize)),
        None => format!(
            "▸ {}  {} … {}",
            tips(facts.tips(n) as usize),
            name(facts.first_tip(n)),
            name(facts.last_tip(n))
        ),
    };
    if let Some(search) = &view.search
        && search.revision == doc.revision()
        && let Some(&k) = search.inside.get(n as usize)
        && k > 0
    {
        text.push_str(&format!("  ({k} match)"));
    }
    text
}

/// What follows a row's name when there is a target: a tip's distance from
/// it, or that of a closed clade's nearest tip.
pub fn row_note(doc: &TreeDoc, view: &TreeView, row: &Row) -> String {
    let (Some(target), Some(distances)) = (view.target, &view.distances) else {
        return String::new();
    };
    if row.spacer {
        return String::new();
    }
    let n = row.node;
    let mut note = String::new();
    let (_, facts) = view.drawn(doc);
    let order = |n| facts.order(n);
    let here = (order(facts.first_tip(n))..=order(facts.last_tip(n))).contains(&order(target));
    if here {
        note.push_str("  ◂");
    }
    // The target alone has no other tip to be far from.
    if !here || facts.tips(n) > 1 {
        let from = if row.collapsed { "from " } else { "" };
        note.push_str(&format!("  {from}{}", distance_text(distances.nearest(n))));
    }
    note
}

/// Marks a colored clade within a closed one.
const SQUARE: &str = "■";

/// The clade colors hidden in a closed clade's row, top to bottom.
fn row_squares(doc: &TreeDoc, view: &TreeView, row: &Row) -> Vec<CladeColor> {
    if !row.collapsed || view.clades.is_empty() {
        return Vec::new();
    }
    view.clades.inside(doc.facts(), row.node)
}

/// The columns the squares take, with the gap before them.
fn squares_width(squares: &[CladeColor]) -> usize {
    if squares.is_empty() {
        0
    } else {
        squares.len() + 2
    }
}

/// A tip's name, or `(unnamed)`.
pub fn tip_name(tree: &Tree, n: NodeId) -> &str {
    tree.label(n)
        .filter(|name| !name.is_empty())
        .unwrap_or("(unnamed)")
}

/// `target NAME · closest: seqA 0.000002 (+2 as close)`, the names cut to
/// `most` columns. Without `closest`, only the target.
fn target_text(doc: &TreeDoc, view: &TreeView, most: usize, closest: bool) -> Option<String> {
    let (target, distances) = (view.target?, view.distances.as_ref()?);
    let name = |n| fit(tip_name(doc.tree(), n), most);
    let mut text = format!("target {}", name(target));
    if let Some((tip, length)) = distances.closest().filter(|_| closest) {
        text.push_str(&format!(
            " · closest: {} {}",
            name(tip),
            length_text(length)
        ));
        if distances.as_close() > 0 {
            text.push_str(&format!(" (+{} as close)", distances.as_close()));
        }
    }
    Some(text)
}

/// The distance between two picked tips, or (without a target) from the one
/// picked to the cursor's: `selected: 2 tips · 0.0021 apart`.
fn apart_text(doc: &TreeDoc, view: &TreeView) -> Option<String> {
    let (tree, facts) = (doc.tree(), doc.facts());
    let cursor = view.cursor;
    let (a, b, what) = match view.picked[..] {
        [a, b] => (a, b, "2 tips · {} apart"),
        [a] if view.distances.is_none() && a != cursor => (a, cursor, "1 tip · {} from cursor"),
        _ => return None,
    };
    let distance = (tree.is_tip(a) && tree.is_tip(b)).then(|| tree.distance(facts, a, b))?;
    Some(format!(
        "selected: {}",
        what.replace("{}", &distance_text(distance))
    ))
}

/// The right half of the information row in `room` columns: the target and
/// the closest tip, `jobs`, what is picked, and whether there are unsaved
/// edits. Only whole parts are shown, since part of a distance reads as
/// another distance; what was asked for last stays longest.
pub fn right_text(doc: &TreeDoc, view: &TreeView, jobs: Vec<String>, room: usize) -> String {
    const LEAST: usize = 8;
    const MOST: usize = 24;
    // Where each part goes; they are tried in another order.
    const TARGET: usize = 0;
    const JOBS: usize = 1;
    const PICKS: usize = 2;
    const UNSAVED: usize = 3;
    let mut parts: [Option<String>; 4] = Default::default();
    let line = |parts: &[Option<String>; 4]| {
        let shown: Vec<&str> = parts.iter().flatten().map(String::as_str).collect();
        shown.join(" · ")
    };
    let add = |parts: &mut [Option<String>; 4], at: usize, text: Option<String>| {
        if parts[at].is_none() && text.is_some() {
            parts[at] = text;
            if line(parts).width() > room {
                parts[at] = None;
            }
        }
    };
    add(&mut parts, PICKS, apart_text(doc, view));
    let mut closest = true;
    add(&mut parts, TARGET, target_text(doc, view, LEAST, closest));
    if parts[TARGET].is_none() {
        closest = false;
        add(&mut parts, TARGET, target_text(doc, view, LEAST, closest));
    }
    let unsaved = doc.is_modified().then(|| "unsaved".to_string());
    add(&mut parts, UNSAVED, unsaved);
    add(
        &mut parts,
        JOBS,
        (!jobs.is_empty()).then(|| jobs.join(" · ")),
    );
    let picked = match view.picked[..] {
        [] => None,
        [one] => Some(doc.facts().tips(one) as usize),
        _ => Some(view.picked_tips(doc.tree()).len()),
    };
    let picked = picked.map(|n| format!("selected: {}", tips(n)));
    add(&mut parts, PICKS, picked);
    // The names take what is left, up to a share of the row: the cursor's
    // tip is named on the left.
    if parts[TARGET].is_some() {
        let share = (room.saturating_sub(44) / 2).clamp(LEAST, MOST);
        for most in (LEAST..=share).rev() {
            parts[TARGET] = target_text(doc, view, most, closest);
            if line(&parts).width() <= room {
                break;
            }
        }
    }
    line(&parts)
}

/// As many of the parts of `text`, between ` · `, as fit in `room`
/// columns; the first is cut if it must be.
pub fn whole_parts(text: &str, room: usize) -> String {
    let mut text = text;
    while text.width() > room
        && let Some((before, _)) = text.rsplit_once(" · ")
    {
        text = before;
    }
    fit(text, room)
}

/// A distance, or `?` when a missing length hides it.
pub fn distance_text(distance: Option<f64>) -> String {
    distance.map_or("?".to_string(), length_text)
}

/// The node at a screen cell: a row's node anywhere right of its parent's
/// line, an internal node on its vertical line or its own branch.
pub fn hit(
    layout: &TreeLayout,
    doc: &TreeDoc,
    view: &TreeView,
    column: u16,
    row: u16,
) -> Option<NodeId> {
    if !layout.rows.contains(Position::new(column, row)) {
        return None;
    }
    let x = (column - layout.rows.x) as usize;
    let y = view.top + (row - layout.rows.y) as usize;
    let g = geometry(doc, view, layout.branch_width as usize);
    for (&n, o) in &g.open {
        if x == o.x && (o.first..=o.last).contains(&y) {
            return Some(n);
        }
    }
    for (&n, o) in &g.open {
        if view.junction.get(&n) == Some(&y) && o.from < x && x <= o.x {
            return Some(n);
        }
    }
    if y >= view.rows.len() || view.rows[y].spacer {
        return None;
    }
    let (from, _) = g.row(doc, view, y);
    (x > from).then(|| view.rows[y].node)
}

/// The screen cell of a node: an internal node's junction, or the end of
/// a row's branch; `None` when it is not on screen.
#[cfg_attr(not(test), allow(dead_code))] // tests click with it
pub fn node_position(
    layout: &TreeLayout,
    doc: &TreeDoc,
    view: &TreeView,
    n: NodeId,
) -> Option<(u16, u16)> {
    let g = geometry(doc, view, layout.branch_width as usize);
    let (x, y) = match g.open.get(&n) {
        Some(o) => (o.x, *view.junction.get(&n)?),
        None => {
            let i = view.rows.iter().position(|row| row.node == n)?;
            // A tip with no branch is clicked just right of the line.
            let on_line = view.on_line(doc, n);
            (g.row(doc, view, i).1 + usize::from(on_line), i)
        }
    };
    let rows = layout.rows;
    (y >= view.top && y < view.top + rows.height as usize && x < rows.width as usize)
        .then(|| (rows.x + x as u16, rows.y + (y - view.top) as u16))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tree_view::tests::{Doc, T, doc, random_tree_text, tip};
    use crate::tree_view::{TreeSearch, drawn};
    use ratatui::Terminal;
    use ratatui::backend::TestBackend;
    use unicode_width::UnicodeWidthStr;

    const T6: &str = T;

    /// The doc, a view fitted to the rows `area` leaves for them, and the
    /// layout.
    fn laid_out(text: &str, width: u16, height: u16) -> (Doc, TreeView, TreeLayout) {
        let doc = doc(text);
        let mut view = TreeView::new(doc.tree());
        let area = Rect::new(0, 0, width, height);
        let layout = tree_layout(area, doc.get(), &view);
        view.refit(doc.tree(), doc.facts(), layout.rows.height as usize);
        let layout = tree_layout(area, doc.get(), &view);
        (doc, view, layout)
    }

    /// [`laid_out`] with the short branches drawn as none.
    fn laid_out_short(text: &str, width: u16, height: u16) -> (Doc, TreeView, TreeLayout) {
        let (doc, mut view, layout) = laid_out(text, width, height);
        view.collapse(doc.get());
        refit(&doc, &mut view, layout.rows.height);
        let layout = tree_layout(Rect::new(0, 0, width, height), doc.get(), &view);
        (doc, view, layout)
    }

    fn refit(doc: &Doc, view: &mut TreeView, rows: u16) {
        let short = view.short.clone();
        let (tree, facts) = drawn(doc.get(), short.as_deref());
        view.refit(tree, facts, rows as usize);
    }

    fn draw_short(text: &str, width: u16, height: u16) -> String {
        let (doc, view, _) = laid_out_short(text, width, height);
        render(&doc, &view, width, height)
    }

    /// The line of `screen` that ends with the tip `name`.
    fn line_of<'a>(screen: &'a str, name: &str) -> &'a str {
        screen
            .lines()
            .find(|l| l.ends_with(&format!(" {name}")))
            .unwrap_or_else(|| panic!("no {name}:\n{screen}"))
    }

    fn render(doc: &Doc, view: &TreeView, width: u16, height: u16) -> String {
        let mut terminal = Terminal::new(TestBackend::new(width, height)).unwrap();
        let header = header_text("t.nwk", doc.get(), view, None);
        terminal
            .draw(|frame| draw_tree(frame, doc.get(), view, &header, frame.area()))
            .unwrap();
        let buffer = terminal.backend().buffer();
        (0..height)
            .map(|y| {
                // A wide character's second cell holds a filler.
                let mut row = String::new();
                let mut x = 0;
                while x < width {
                    let symbol = buffer[(x, y)].symbol();
                    row.push_str(symbol);
                    x += symbol.width().max(1) as u16;
                }
                row.trim_end().to_string()
            })
            .collect::<Vec<_>>()
            .join("\n")
    }

    fn draw(text: &str, width: u16, height: u16) -> String {
        draw_with(text, width, height, |_, _| {})
    }

    fn draw_with(
        text: &str,
        width: u16,
        height: u16,
        change: impl FnOnce(&TreeDoc, &mut TreeView),
    ) -> String {
        let (doc, mut view, _) = laid_out(text, width, height);
        change(doc.get(), &mut view);
        render(&doc, &view, width, height)
    }

    /// The tips matching `pattern`, counted into every clade above them.
    fn search(doc: &TreeDoc, pattern: &str) -> TreeSearch {
        let matches = doc.find_tips(pattern).unwrap();
        let mut inside = vec![0; doc.tree().preorder().len() * 2];
        for &m in &matches {
            let mut at = Some(m);
            while let Some(n) = at {
                inside[n as usize] += 1;
                at = doc.tree().parent(n);
            }
        }
        TreeSearch {
            pattern: pattern.to_string(),
            matches,
            inside,
            revision: doc.revision(),
        }
    }

    fn caterpillar_text(n: usize) -> String {
        let mut text = format!("t{}", n - 1);
        for i in (0..n - 1).rev() {
            text = format!("(t{i},{text})");
        }
        text + ";"
    }

    /// The tree as drawn, then the same screen with each cell's clade color
    /// in place of its character: `.` for a cell drawn without one.
    fn draw_colors(doc: &Doc, view: &TreeView, width: u16, height: u16) -> (String, String) {
        let mut terminal = Terminal::new(TestBackend::new(width, height)).unwrap();
        terminal
            .draw(|frame| draw_tree(frame, doc.get(), view, "", frame.area()))
            .unwrap();
        let buffer = terminal.backend().buffer();
        let color = |x, y| {
            let cell = &buffer[(x, y)];
            let place = (0..palette::CLADES.len() as u8)
                .find(|&c| palette::clade(c).fg == Some(cell.fg))
                .map(|c| (b'0' + c) as char);
            match cell.symbol() {
                " " => ' ',
                _ => place.unwrap_or('.'),
            }
        };
        let colors: Vec<String> = (0..height)
            .map(|y| {
                let row: String = (0..width).map(|x| color(x, y)).collect();
                row.trim_end().to_string()
            })
            .collect();
        (render(doc, view, width, height), colors.join("\n"))
    }

    /// Color the smallest clade holding `a` and `b`.
    fn color(doc: &Doc, view: &mut TreeView, a: &str, b: &str) {
        let (tree, facts) = (doc.tree(), doc.facts());
        let n = crate::tree_view::common_ancestor(tree, facts, tip(tree, a), tip(tree, b));
        view.clades.toggle(tree, facts, &[n]);
    }

    #[test]
    fn a_colored_clade_colors_its_stem_lines_and_names() {
        let (doc, mut view, _) = laid_out("(((A,B),(C,D)),E);", 24, 10);
        view.cursor = tip(doc.tree(), "E");
        color(&doc, &mut view, "A", "D");
        color(&doc, &mut view, "C", "D");
        let (screen, colors) = draw_colors(&doc, &view, 24, 10);
        insta::assert_snapshot!(format!("{screen}\n\n{colors}"));
    }

    #[test]
    fn a_closed_clade_shows_the_colors_within_it() {
        let (doc, mut view, _) = laid_out(T6, 40, 4);
        color(&doc, &mut view, "D", "D");
        color(&doc, &mut view, "E", "E");
        let (screen, colors) = draw_colors(&doc, &view, 40, 4);
        let (y, line) = screen
            .lines()
            .enumerate()
            .find(|(_, line)| line.contains("▸ 3 tips"))
            .unwrap_or_else(|| panic!("{screen}"));
        assert!(line.ends_with("C … E  ■■"), "{screen}");
        assert!(
            colors.lines().nth(y).unwrap().ends_with(".  01"),
            "{colors}"
        );
        // Its own color is on its name, and needs no square.
        color(&doc, &mut view, "C", "E");
        let (screen, colors) = draw_colors(&doc, &view, 40, 4);
        assert!(screen.lines().nth(y).unwrap().ends_with("  ■■"), "{screen}");
        assert!(
            colors.lines().nth(y).unwrap().ends_with("2  01"),
            "{colors}"
        );
    }

    #[test]
    fn squares_are_shown_whole_or_not_at_all() {
        for width in 1..40 {
            let (doc, mut view, _) = laid_out(T6, width, 4);
            color(&doc, &mut view, "D", "D");
            color(&doc, &mut view, "E", "E");
            let (screen, _) = draw_colors(&doc, &view, width, 4);
            let squares = screen.matches('■').count();
            assert!(squares == 0 || squares == 2, "width {width}:\n{screen}");
        }
    }

    #[test]
    fn a_selection_and_a_match_win_over_a_clade_color_on_names_only() {
        let (doc, mut view, layout) = laid_out("((A,B),C);", 30, 7);
        view.cursor = tip(doc.tree(), "C");
        color(&doc, &mut view, "A", "B");
        let style = |view: &TreeView, name: &str| {
            let mut terminal = Terminal::new(TestBackend::new(30, 7)).unwrap();
            terminal
                .draw(|frame| draw_tree(frame, doc.get(), view, "", frame.area()))
                .unwrap();
            let n = tip(doc.tree(), name);
            let (x, y) = node_position(&layout, doc.get(), view, n).unwrap();
            let buffer = terminal.backend().buffer();
            (buffer[(x, y)].fg, buffer[(x + 2, y)].fg)
        };
        let blue = palette::clade(0).fg.unwrap();
        assert_eq!(style(&view, "A"), (blue, blue));
        view.pick_only(tip(doc.tree(), "A"));
        assert_eq!(style(&view, "A"), (blue, palette::SELECTED.fg.unwrap()));
        view.search = Some(search(doc.get(), "B"));
        assert_eq!(style(&view, "B"), (blue, palette::MATCH.fg.unwrap()));
    }

    #[test]
    fn a_ladder_deeper_than_the_screen_is_colored_the_same_every_time() {
        let (doc, mut view, _) = laid_out(&caterpillar_text(60), 30, 70);
        for (a, b) in [("t10", "t59"), ("t30", "t59"), ("t50", "t59")] {
            color(&doc, &mut view, a, b);
        }
        let first = draw_colors(&doc, &view, 30, 70);
        for _ in 0..10 {
            // A fresh fit gives the open nodes another order in their map.
            let mut again = view.clone();
            refit(&doc, &mut again, 69);
            assert_eq!(draw_colors(&doc, &again, 30, 70), first);
        }
    }

    #[test]
    fn a_small_tree_draws_to_scale_with_supports_names_and_scale_bar() {
        let screen = draw("((A:1,B:2)90:3,(C:2,D:1)70:1,E:0.5);", 50, 9);
        insta::assert_snapshot!(screen);
    }

    #[test]
    fn a_cherry_draws_one_child_up_and_one_down() {
        let screen = draw("((A,B),C);", 30, 6);
        let lines: Vec<&str> = screen.lines().collect();
        assert!(
            lines[1].contains('┌') && lines[1].ends_with(" A"),
            "{screen}"
        );
        assert!(
            lines[2].contains('┤') && !lines[2].contains(['A', 'B']),
            "{screen}"
        );
        assert!(
            lines[3].contains('└') && lines[3].ends_with(" B"),
            "{screen}"
        );
        assert!(!screen.contains('┬') && !screen.contains('┼'), "{screen}");
    }

    #[test]
    fn an_odd_node_runs_its_middle_child_straight_out_of_the_joint() {
        let screen = draw("((A,B),(C,D),E);", 30, 10);
        let root = screen.lines().find(|l| l.starts_with('─')).unwrap();
        assert!(root.starts_with("─┼"), "{screen}");
    }

    #[test]
    fn a_click_on_a_spacer_hits_the_joint_or_nothing() {
        let (doc, view, layout) = laid_out("((A,B),C);", 30, 6);
        let doc = doc.get();
        let ab = doc.tree().parent(tip(doc.tree(), "A")).unwrap();
        let (x, y) = node_position(&layout, doc, &view, ab).unwrap();
        assert_eq!(hit(&layout, doc, &view, x, y), Some(ab));
        assert_eq!(hit(&layout, doc, &view, layout.rows.right() - 1, y), None);
    }

    #[test]
    fn collapsed_clades_say_their_size_and_ends_and_matches() {
        let screen = draw_with(T6, 60, 4, |doc, v| v.search = Some(search(doc, "D|E")));
        assert!(screen.contains("▸ 3 tips  C … E  (2 match)"), "{screen}");
    }

    #[test]
    fn equal_lengths_or_no_lengths_draw_without_a_scale_bar() {
        let a = draw("((A,B),C);", 30, 6);
        let b = draw("((A:0,B:0):0,C:0);", 30, 6);
        assert_eq!(a, b, "no lengths and zero lengths both draw equal lengths");
        let bar = |l: &str| {
            l.split("┤ ")
                .nth(1)
                .is_some_and(|rest| rest.parse::<f64>().is_ok())
        };
        assert!(!a.lines().any(bar), "no scale bar:\n{a}");
        assert!(draw("((A:1,B:2):1,C:1);", 30, 6).lines().any(bar));
    }

    #[test]
    fn long_and_wide_names_are_cut_by_width_and_tiny_screens_do_not_panic() {
        let screen = draw(
            "(名前名前名前名前名前名前,BBBBBBBBBBBBBBBBBBBBBBBBBBBB);",
            20,
            5,
        );
        assert!(
            screen.lines().all(|l| l.width() <= 20) && screen.contains('…'),
            "{screen}"
        );
        for (w, h) in [(1, 1), (5, 2), (20, 3), (3, 20)] {
            draw(&caterpillar_text(50), w, h);
        }
    }

    #[test]
    fn a_click_hits_a_tip_a_collapsed_clade_or_an_internal_node() {
        let (doc, view, layout) = laid_out(T6, 40, 8);
        let doc = doc.get();
        let a = tip(doc.tree(), "A");
        let ab = doc.tree().parent(a).unwrap();
        let (x, y) = node_position(&layout, doc, &view, ab).unwrap();
        assert_eq!(hit(&layout, doc, &view, x, y), Some(ab));
        let (_, y) = node_position(&layout, doc, &view, a).unwrap();
        assert_eq!(
            hit(&layout, doc, &view, layout.rows.right() - 1, y),
            Some(a),
            "on its name"
        );
        assert_eq!(hit(&layout, doc, &view, 0, layout.header.y), None);
    }

    #[test]
    fn a_star_wider_than_the_screen_draws_the_rows_around_the_cursor() {
        let names: Vec<String> = (0..1000).map(|i| format!("t{i}")).collect();
        let text = format!("({});", names.join(","));
        let screen = draw_with(&text, 30, 12, |doc, v| {
            v.step(doc.tree(), doc.facts(), 500);
        });
        let lines: Vec<&str> = screen.lines().collect();
        assert_eq!(lines.len(), 12);
        assert!(lines.iter().any(|l| l.ends_with(" t999")), "{screen}");
        assert!(
            lines[1..]
                .iter()
                .all(|l| l.starts_with(" ├") || l.starts_with(" └")),
            "{screen}"
        );
    }

    /// Issue 37's tree: sequences on near-zero branches, joined in an order
    /// that means nothing.
    const NEAR: &str = "((seqA:0.000001,(target:0.000001,(seqB:0.000002,\
seqC:0.00003):0.000001):0.000001):0.001,seqD:0.002);";

    #[test]
    fn short_branches_draw_as_one_polytomy() {
        insta::assert_snapshot!(draw_short(NEAR, 50, 10));
    }

    /// Make the tip `name` the target.
    fn aim(doc: &Doc, view: &mut TreeView, name: &str) {
        view.target = Some(tip(doc.tree(), name));
        view.measure(doc.get());
    }

    #[test]
    fn distances_follow_the_names() {
        let (doc, mut view, _) = laid_out_short(NEAR, 50, 10);
        aim(&doc, &mut view, "target");
        insta::assert_snapshot!(render(&doc, &view, 50, 10));
        let mut terminal = Terminal::new(TestBackend::new(50, 10)).unwrap();
        terminal
            .draw(|frame| draw_tree(frame, doc.get(), &view, "", frame.area()))
            .unwrap();
        let cells = terminal.backend().buffer().content();
        let bold: String = cells
            .iter()
            .filter(|cell| cell.modifier.contains(Modifier::BOLD))
            .map(|cell| cell.symbol())
            .collect();
        assert_eq!(bold, "target");
    }

    #[test]
    fn a_closed_clade_shows_its_nearest_tip() {
        let note = |text: &str, target: &str, clade: Option<&str>, name: &str| {
            let (doc, mut view, _) = laid_out(text, 50, 10);
            aim(&doc, &mut view, target);
            let n = tip(doc.tree(), clade.unwrap_or(name));
            let node = clade.map_or(n, |_| doc.tree().parent(n).unwrap());
            let row = Row {
                node,
                collapsed: clade.is_some(),
                spacer: false,
            };
            row_note(doc.get(), &view, &row)
        };
        let text = "((A:1,B:2):3,(C:4,D:5):6);";
        assert_eq!(note(text, "A", Some("C"), ""), "  from 14");
        assert_eq!(note(text, "A", Some("A"), ""), "  ◂  from 3");
        assert_eq!(note(text, "A", None, "A"), "  ◂");
        assert_eq!(note(text, "A", None, "D"), "  15");
        let missing = "((A:1,B):3,(C,D):6,(E:1)X:1);";
        assert_eq!(note(missing, "A", Some("C"), ""), "  from ?");
        assert_eq!(note(missing, "A", None, "C"), "  ?");
        assert_eq!(note(missing, "A", Some("A"), ""), "  ◂  from ?");
        assert_eq!(note(missing, "E", Some("E"), ""), "  ◂");
    }

    #[test]
    fn a_distance_is_shown_whole_or_not_at_all() {
        let name = |letter: &str| letter.repeat(30);
        let (a, b, t) = (name("a"), name("b"), name("t"));
        let text = format!("(({a}:0.021449,{b}:0.5):0.1,{t}:0.2);");
        let (mut whole, mut cut) = (0, 0);
        for width in 1..=90 {
            let (doc, mut view, _) = laid_out(&text, width, 8);
            view.equal = true;
            aim(&doc, &mut view, &t);
            let screen = render(&doc, &view, width, 8);
            for line in screen.lines().skip(1) {
                let note = match line.trim_start_matches([' ', '─', '│', '┌', '└', '┤']) {
                    rest if rest.starts_with('a') => "  0.321",
                    rest if rest.starts_with('b') => "  0.8",
                    rest if rest.starts_with('t') => "  ◂",
                    _ => continue,
                };
                if line.ends_with(note) {
                    whole += 1;
                    cut += usize::from(line.contains('…'));
                } else {
                    assert!(!line.contains(['0', '.', '◂']), "{width}: {line}");
                }
            }
        }
        assert!(
            whole > cut && cut > 0,
            "{whole} whole, {cut} with a cut name"
        );
    }

    #[test]
    fn a_tip_with_no_branch_is_clicked_by_its_name() {
        let (doc, view, layout) = laid_out_short(NEAR, 50, 10);
        let doc = doc.get();
        let target = tip(doc.tree(), "target");
        let polytomy = view.drawn(doc).0.parent(target).unwrap();
        let (x, y) = node_position(&layout, doc, &view, target).unwrap();
        assert_eq!(hit(&layout, doc, &view, x, y), Some(target));
        assert_eq!(hit(&layout, doc, &view, x - 1, y), Some(polytomy));
        assert_eq!(
            node_position(&layout, doc, &view, polytomy).unwrap().0,
            x - 1,
            "the tip is clicked right after the line"
        );
    }

    #[test]
    fn a_zoomed_clade_of_zero_lengths_keeps_its_tips_on_the_line() {
        let (doc, mut view, layout) = laid_out_short("(((A:0,B:0,C:0):1,D:1):1,E:2);", 40, 9);
        view.zoom = doc.tree().parent(tip(doc.tree(), "A")).unwrap();
        view.cursor = view.zoom;
        refit(&doc, &mut view, layout.rows.height);
        let screen = render(&doc, &view, 40, 9);
        assert!(line_of(&screen, "A").ends_with("┌ A"), "{screen}");
        assert!(line_of(&screen, "B").ends_with("┼ B"), "{screen}");
        view.equal = true;
        let screen = render(&doc, &view, 40, 9);
        assert!(line_of(&screen, "A").ends_with("─ A"), "{screen}");
        assert!(line_of(&screen, "B").ends_with("─ B"), "{screen}");
    }

    #[test]
    fn a_tree_with_only_short_branches_is_drawn_as_before() {
        let text = "((A:0,B:0):0,C:0);";
        let screen = draw_short(text, 40, 8);
        assert_eq!(screen, draw(text, 40, 8));
        assert!(!screen.contains("collapsed"), "{screen}");
    }

    #[test]
    fn a_real_branch_at_the_far_edge_still_has_a_column() {
        // A's parent is as far right as the farthest tip, within a column.
        let screen = draw_short("((A:0.0001,B:0,C:0.0001):1,D:0.5);", 40, 8);
        assert!(line_of(&screen, "A").ends_with("┌─ A"), "{screen}");
        assert!(line_of(&screen, "B").ends_with("┼ B"), "{screen}");
        assert!(line_of(&screen, "C").ends_with("└─ C"), "{screen}");
    }

    #[test]
    fn the_header_counts_the_collapsed_branches() {
        let header = |text| draw_short(text, 80, 10).lines().next().unwrap().to_string();
        assert!(header(NEAR).ends_with("5 tips · 2 branches ≤ 0.000005 collapsed"));
        assert!(header("((A:1,B:1):0.000001,C:1);").ends_with(" · 1 branch ≤ 0.000005 collapsed"));
        let only_tips = header("((A:0,B:1):1,C:1);");
        assert!(only_tips.ends_with("3 tips"), "{only_tips}");
    }

    #[test]
    fn the_collapsed_branches_are_counted_before_what_a_narrow_header_loses() {
        let (doc, mut view, _) = laid_out_short(NEAR, 80, 10);
        view.link = Some(seqpeeq_core::LinkSummary {
            alignment: 1,
            matched: 5,
            tips: 5,
        });
        view.zoom = view
            .drawn(doc.get())
            .0
            .parent(tip(doc.tree(), "seqA"))
            .unwrap();
        view.cursor = view.zoom;
        refit(&doc, &mut view, 8);
        assert_eq!(
            header_text("t.nwk", doc.get(), &view, Some("a.fa")),
            "t.nwk · 5 tips · 2 branches ≤ 0.000005 collapsed · linked to a.fa (5 of 5) \
             · showing 4 tips: seqA … seqC"
        );
    }

    /// `(t0:1,(t1:1,(…,t{n-1}:1)…));`, written in one pass.
    fn long_caterpillar_text(n: usize) -> String {
        let mut text = String::with_capacity(n * 16);
        for i in 0..n - 1 {
            text.push_str(&format!("(t{i:06}:1,"));
        }
        text.push_str(&format!("t{:06}:1", n - 1));
        text.push_str(&")".repeat(n - 1));
        text.push(';');
        text
    }

    /// A balanced tree of `n` tips, each on a branch of 0.01 and every
    /// clade on one of 0.000001.
    fn short_clades_text(n: usize) -> String {
        let mut level: Vec<String> = (0..n).map(|i| format!("t{i:06}:0.01")).collect();
        while level.len() > 1 {
            level = level
                .chunks(2)
                .map(|pair| format!("({}):0.000001", pair.join(",")))
                .collect();
        }
        level.remove(0) + ";"
    }

    #[test]
    #[ignore = "timing; run with: cargo test --release -p seqpeeq -- --ignored frames"]
    fn frames_on_a_million_tips() {
        use std::time::Instant;
        let (width, height) = (200, 60);
        for (what, text) in [
            ("random", random_tree_text(1_000_000)),
            ("caterpillar", long_caterpillar_text(1_000_000)),
            ("short clades", short_clades_text(1_000_000)),
            (
                "star",
                format!(
                    "({});",
                    (0..1_000_000)
                        .map(|i| format!("t{i:06}:1"))
                        .collect::<Vec<_>>()
                        .join(",")
                ),
            ),
        ] {
            let started = Instant::now();
            let doc = doc(&text);
            let opened = started.elapsed();
            let area = Rect::new(0, 0, width, height);
            let mut view = TreeView::new(doc.tree());
            let started = Instant::now();
            view.collapse(doc.get());
            let collapsed = started.elapsed();
            view.target = Some(doc.tree().tips()[500_000]);
            let started = Instant::now();
            view.measure(doc.get());
            let measured = started.elapsed();
            let short = view.short.clone();
            let (t, f) = drawn(doc.get(), short.as_deref());
            let mut terminal = Terminal::new(TestBackend::new(width, height)).unwrap();
            let mut frame = |view: &mut TreeView, change: &dyn Fn(&mut TreeView)| {
                let started = Instant::now();
                change(view);
                let rows = tree_layout(area, doc.get(), view).rows.height as usize;
                if view.height != rows {
                    view.refit(t, f, rows);
                }
                let header = header_text("t.nwk", doc.get(), view, None);
                terminal
                    .draw(|frame| draw_tree(frame, doc.get(), view, &header, frame.area()))
                    .unwrap();
                started.elapsed()
            };
            let first = frame(&mut view, &|v| v.refit(t, f, 58));
            let mut slowest = first;
            for i in 0..100 {
                let took = frame(&mut view, &|v| {
                    if i % 2 == 0 {
                        v.step(t, f, 1)
                    } else {
                        v.go_child(t, f)
                    }
                });
                slowest = slowest.max(took);
            }
            let started = Instant::now();
            let search = TreeSearch::find(doc.get(), "t99999").unwrap();
            let found = search.matches[search.matches.len() - 1];
            let searched = started.elapsed();
            let deep = frame(&mut view, &|v| {
                v.cursor = found;
                v.refit(t, f, v.height);
            });
            for _ in 0..20 {
                slowest = slowest.max(frame(&mut view, &|v| v.step(t, f, -1)));
            }
            slowest = slowest.max(deep);
            println!(
                "{what}: open {opened:?}, collapse {collapsed:?}, measure {measured:?}, first frame {first:?}, slowest frame {slowest:?}, \
                 search {searched:?}, to the deepest match {deep:?}"
            );
            assert!(slowest.as_millis() < 50, "{what}: {slowest:?}");
        }
    }

    #[test]
    fn a_ladder_deeper_than_the_branch_width_still_shows_every_name() {
        // Internal branches near zero: every level wants its own column.
        let mut text = String::new();
        for i in 0..49 {
            text.push_str(&format!("(t{i}:1,"));
        }
        text.push_str("t49:1");
        text.push_str(&"):0.000001".repeat(49));
        text.push(';');
        for equal in [false, true] {
            let screen = draw_with(&text, 40, 53, |doc, v| {
                v.equal = equal;
                v.refit(doc.tree(), doc.facts(), 51);
            });
            for i in 0..50 {
                assert!(
                    screen.lines().any(|l| l.ends_with(&format!(" t{i}"))),
                    "t{i} (equal: {equal}):\n{screen}"
                );
            }
        }
    }

    #[test]
    fn every_match_on_screen_is_drawn_as_a_match() {
        // Issue 8: every match is highlighted, not just the one gone to.
        let (doc, mut view, _) = laid_out(T6, 40, 10);
        view.search = Some(search(doc.get(), "D|E|A"));
        view.cursor = doc.tree().tips()[0];
        let mut terminal = Terminal::new(TestBackend::new(40, 10)).unwrap();
        let header = header_text("t.nwk", doc.get(), &view, None);
        terminal
            .draw(|frame| draw_tree(frame, doc.get(), &view, &header, frame.area()))
            .unwrap();
        let buffer = terminal.backend().buffer();
        let style_of = |name: &str| {
            let y = (0..10)
                .find(|&y| {
                    let line: String = (0..40).map(|x| buffer[(x, y)].symbol()).collect();
                    line.trim_end().ends_with(&format!(" {name}"))
                })
                .unwrap_or_else(|| panic!("{name} is drawn"));
            let x = (0..40)
                .rev()
                .find(|&x| buffer[(x, y)].symbol() == name)
                .unwrap();
            buffer[(x, y)].style()
        };
        for name in ["D", "E"] {
            assert_eq!(style_of(name).fg, palette::MATCH.fg, "{name}");
        }
        assert_ne!(style_of("B").fg, palette::MATCH.fg);
        // The cursor's tip (A) is still drawn as the cursor.
        assert!(style_of("A").add_modifier.contains(Modifier::REVERSED));
    }
}
