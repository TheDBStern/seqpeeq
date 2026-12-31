//! The alignment grid: where its parts go, what is under a screen position,
//! and drawing it.

use ratatui::Frame;
use ratatui::buffer::Buffer;
use ratatui::layout::{Position, Rect};
use ratatui::style::{Modifier, Style};
use seqpeeq_core::{Alignment, Comparison, Conservation, Shades, Site, Target};
use unicode_width::UnicodeWidthChar;

use crate::clades::CladeColor;
use crate::msa_view::{Cell, Colouring, MsaView, Pending, Shape};
use crate::palette;

/// The fewest columns the residues keep when the names have to give way.
const MIN_CELLS: u16 = 10;

/// Columns for the overview's match scores, `100% `.
pub const SCORE_WIDTH: u16 = 5;

/// Where the parts of the grid are on screen. Any of them may be empty in
/// a terminal too small to show it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GridLayout {
    /// One row of column numbers, above the cells.
    pub ruler: Rect,
    /// Row numbers.
    pub numbers: Rect,
    /// Sequence names.
    pub names: Rect,
    /// Match scores, in the overview; empty in the grid.
    pub score: Rect,
    /// The residues.
    pub cells: Rect,
    /// How many bands the grid is wrapped into; 1 unless wrapped. The
    /// rectangles above are the first band's.
    pub bands: u16,
    /// Lines from one band's ruler to the next.
    pub stride: u16,
}

/// The fewest sequence lines a band keeps when there are several.
pub const MIN_BAND_LINES: u16 = 3;

/// The most bands the grid wraps into.
pub const MAX_BANDS: u16 = 4;

impl GridLayout {
    /// Band `k` as a layout of one band.
    pub fn band(&self, k: u16) -> GridLayout {
        let down = |r: Rect| Rect {
            y: r.y + k * self.stride,
            ..r
        };
        GridLayout {
            ruler: down(self.ruler),
            numbers: down(self.numbers),
            names: down(self.names),
            score: down(self.score),
            cells: down(self.cells),
            bands: 1,
            stride: self.stride,
        }
    }
}

/// Lay the grid out in `body` wrapped into as many of `wanted` bands as fit,
/// one blank line apart. Each band shows the same sequences and carries on
/// the columns of the band above. A band is never taller than its
/// sequences need, so few sequences make short bands at the top.
pub fn wrapped_layout(body: Rect, rows: usize, name_width: u16, wanted: u16) -> GridLayout {
    for n in (2..=wanted.min(MAX_BANDS)).rev() {
        let Some(height) = ((body.height + 1) / n).checked_sub(1) else {
            continue;
        };
        if height < MIN_BAND_LINES + 1 {
            continue;
        }
        let height = height.min(u16::try_from(rows).unwrap_or(u16::MAX).saturating_add(1));
        return GridLayout {
            bands: n,
            stride: height + 1,
            ..grid_layout(Rect { height, ..body }, rows, name_width, 0)
        };
    }
    grid_layout(body, rows, name_width, 0)
}

/// Lay the grid out in `body` for an alignment of `rows` sequences, with
/// `name_width` columns wanted for names and `score_width` for scores.
pub fn grid_layout(body: Rect, rows: usize, name_width: u16, score_width: u16) -> GridLayout {
    let digits = rows.max(1).ilog10() as u16 + 1;
    // Each of the two left-hand parts ends in one blank column.
    let numbers = (digits + 1).min(body.width);
    let rest = body.width - numbers;
    let score = score_width.min(rest.saturating_sub(MIN_CELLS));
    let names = name_width
        .saturating_add(1)
        .min(rest.saturating_sub(MIN_CELLS + score));
    let ruler_height = body.height.min(1);
    let below = Rect {
        y: body.y + ruler_height,
        height: body.height - ruler_height,
        ..body
    };
    let cells = Rect {
        x: body.x + numbers + names + score,
        width: rest - names - score,
        ..below
    };
    GridLayout {
        ruler: Rect {
            y: body.y,
            height: ruler_height,
            ..cells
        },
        numbers: Rect {
            width: numbers,
            ..below
        },
        names: Rect {
            x: body.x + numbers,
            width: names,
            ..below
        },
        score: Rect {
            x: body.x + numbers + names,
            width: score,
            ..below
        },
        cells,
        bands: 1,
        stride: body.height,
    }
}

/// How many rows and columns of residues the layout shows: every band's
/// columns, one after another.
pub fn screen_shape(layout: &GridLayout) -> Shape {
    Shape {
        rows: layout.cells.height as usize,
        cols: layout.cells.width as usize * layout.bands as usize,
    }
}

/// What a screen position is on.
#[derive(Debug, PartialEq)]
pub enum Hit {
    Cell(Cell),
    /// A sequence's name or number; holds the row.
    Name(usize),
    /// The ruler above a column; holds the column.
    Ruler(usize),
    Outside,
}

/// What is drawn at screen position (`x`, `y`). Drawing and the mouse both
/// go by the same layout, so they cannot disagree. Zoomed out, a line is
/// `view.scale.rows` sequences and a cell `view.scale.cols` columns, and
/// the hit is the first of them.
///
/// Wrapped, the band holding `y` is found first; it shows the columns
/// after those of the bands above, and the blank line under it is outside.
pub fn hit(layout: &GridLayout, view: &MsaView, aln: Shape, x: u16, y: u16) -> Hit {
    let Some(below) = y.checked_sub(layout.ruler.y) else {
        return hit_band(layout, view, view.left, aln, x, y);
    };
    let k = below / layout.stride.max(1);
    if layout.bands <= 1 || k >= layout.bands {
        return hit_band(layout, view, view.left, aln, x, y);
    }
    let band = layout.band(k);
    if y >= band.cells.bottom() {
        return Hit::Outside;
    }
    hit_band(&band, view, band_left(layout, view, k), aln, x, y)
}

/// The first column band `k` shows.
pub fn band_left(layout: &GridLayout, view: &MsaView, k: u16) -> usize {
    view.left + k as usize * layout.cells.width as usize * view.scale.cols
}

/// The band nearest line `y`: a line between two bands goes with the one
/// above, and lines above or below them all with the first or last.
pub fn band_near(layout: &GridLayout, y: u16) -> u16 {
    let below = y.saturating_sub(layout.ruler.y);
    (below / layout.stride.max(1)).min(layout.bands.saturating_sub(1))
}

/// What is at (`x`, `y`) in one band whose first column is `left`.
fn hit_band(layout: &GridLayout, view: &MsaView, left: usize, aln: Shape, x: u16, y: u16) -> Hit {
    let cells = layout.cells;
    let col = (cells.left()..cells.right())
        .contains(&x)
        .then(|| left + (x - cells.x) as usize * view.scale.cols)
        .filter(|&col| col < aln.cols);
    if layout.ruler.contains(Position::new(x, y)) {
        return col.map_or(Hit::Outside, Hit::Ruler);
    }
    if !(cells.top()..cells.bottom()).contains(&y) {
        return Hit::Outside;
    }
    let row = view.top + (y - cells.y) as usize * view.scale.rows;
    if row >= aln.rows {
        return Hit::Outside;
    }
    let at = Position::new(x, y);
    let on_name =
        layout.numbers.contains(at) || layout.names.contains(at) || layout.score.contains(at);
    match col {
        _ if on_name => Hit::Name(row),
        Some(col) => Hit::Cell(Cell { row, col }),
        None => Hit::Outside,
    }
}

/// Where on screen the cursor's cell is, if it is on screen: wrapped, in
/// the band holding its column.
pub fn cursor_position(layout: &GridLayout, view: &MsaView) -> Option<Position> {
    let cells = layout.cells;
    let row = view.cursor.row.checked_sub(view.top)? / view.scale.rows;
    let along = view.cursor.col.checked_sub(view.left)? / view.scale.cols;
    let width = (cells.width as usize).max(1);
    let (k, col) = (along / width, along % width);
    (row < cells.height as usize && col < cells.width as usize && k < layout.bands as usize).then(
        || {
            let band = layout.band(k as u16).cells;
            Position::new(band.x + col as u16, band.y + row as u16)
        },
    )
}

/// `text` cut to `width` display columns, ending in `…` if anything was
/// cut. Control characters become spaces.
pub(super) fn fit(text: &str, width: usize) -> String {
    let printable = |c: char| if c.is_control() { ' ' } else { c };
    let total: usize = text
        .chars()
        .map(|c| printable(c).width().unwrap_or(0))
        .sum();
    if total <= width {
        return text.chars().map(printable).collect();
    }
    let mut out = String::new();
    let mut used = 0;
    for c in text.chars().map(printable) {
        let columns = c.width().unwrap_or(0);
        // Keep one column for the ellipsis.
        if used + columns + 1 > width {
            break;
        }
        out.push(c);
        used += columns;
    }
    if width > 0 {
        out.push('…');
    }
    out
}

/// What the residues are coloured by.
#[derive(Clone, Copy)]
pub struct Look<'a> {
    pub colouring: Colouring,
    /// The count of columns to shade by, when one is ready.
    pub conserved: Option<&'a Conservation>,
    /// The sequence the others are compared with, if there is one.
    pub target: Option<&'a Target>,
    /// How they compare, when that is known.
    pub all: Option<&'a Comparison>,
    /// The steps to shade zoomed-out cells by, if there are any.
    pub shades: Option<Shades>,
    /// The grouping sites, to mark on the ruler, ascending.
    pub sites: &'a [Site],
    /// The clade color of each row's name; empty when there are none.
    pub clades: &'a [Option<CladeColor>],
}

/// What stands over the columns of a grouping site.
const SITE: &str = "▼";

impl Look<'_> {
    /// The style of `row`'s name before it is marked in any way: the color
    /// of its clade in the linked tree, if it has one.
    pub(super) fn name(&self, row: usize) -> Style {
        let color = self.clades.get(row).copied().flatten();
        color.map_or(Style::new(), palette::clade)
    }

    /// Mark the cells of `ruler` that hold part of a grouping site, the
    /// first of them starting at column `left` and each `per_cell` wide.
    pub(super) fn mark_sites(
        &self,
        buffer: &mut Buffer,
        ruler: Rect,
        left: usize,
        per_cell: usize,
    ) {
        for offset in 0..ruler.width {
            if self.is_site(left, offset, 1, per_cell) {
                buffer.set_string(ruler.x + offset, ruler.y, SITE, palette::SITE);
            }
        }
    }

    /// Whether any of `width` cells of a ruler, from the one at `offset`,
    /// holds part of a grouping site: a number there would be cut by it.
    pub(super) fn is_site(&self, left: usize, offset: u16, width: u16, per_cell: usize) -> bool {
        let from = left + offset as usize * per_cell;
        let to = from + width as usize * per_cell;
        let next = self.sites.partition_point(|site| site.cols.end <= from);
        self.sites
            .get(next)
            .is_some_and(|site| site.cols.start < to)
    }
}

/// Draw the alignment in `layout`, each band of it carrying on the columns
/// of the one above. Only the rows and columns on screen are read, so the
/// cost does not depend on the size of the alignment.
pub fn draw_grid(
    frame: &mut Frame,
    alignment: &Alignment,
    view: &MsaView,
    look: Look,
    layout: &GridLayout,
) {
    for k in 0..layout.bands {
        let left = band_left(layout, view, k);
        draw_band(frame, alignment, view, look, layout.band(k), left);
    }
}

/// Draw one band of the grid, its first column `left`.
fn draw_band(
    frame: &mut Frame,
    alignment: &Alignment,
    view: &MsaView,
    look: Look,
    layout: GridLayout,
    left: usize,
) {
    let GridLayout {
        ruler,
        numbers,
        names,
        cells,
        ..
    } = layout;
    let buffer = frame.buffer_mut();
    let dim = Style::new().add_modifier(Modifier::DIM);
    let selected = view.region(Shape::of(alignment));
    let is_selected = |cell: Cell| {
        selected
            .as_ref()
            .is_some_and(|region| region.contains(cell))
    };
    // Whole sequences and whole columns are marked on the names and on the
    // ruler as well as in the cells.
    let whole_rows = selected
        .as_ref()
        .is_some_and(|region| region.cols.is_none());
    let whole_cols = selected
        .as_ref()
        .is_some_and(|region| region.rows.is_none());

    look.mark_sites(buffer, ruler, left, 1);
    // Column numbers: at column 1 and every tenth, each starting on its own
    // column, left out where it would run into the next or off the edge.
    let mut free_from = ruler.x;
    for offset in 0..ruler.width {
        let col = left + offset as usize;
        if col >= alignment.cols() {
            break;
        }
        let x = ruler.x + offset;
        let number = col + 1;
        if number == 1 || number.is_multiple_of(10) {
            let label = number.to_string();
            let width = label.len() as u16;
            if x >= free_from && x + width <= ruler.right() && !look.is_site(left, offset, width, 1)
            {
                buffer.set_string(x, ruler.y, &label, dim);
                free_from = x + label.len() as u16 + 1;
            }
        }
        // Marked after any number is written, so that a number running on
        // over the next column does not carry the mark with it.
        if whole_cols && is_selected(Cell { row: 0, col }) {
            buffer[(x, ruler.y)].set_style(palette::SELECTED);
        }
    }

    // A file whose sequences differ in length has no columns to compare.
    let colouring = match look.colouring {
        Colouring::Conserved if !alignment.is_aligned() => Colouring::Residue,
        chosen => chosen,
    };
    // What is typed and not yet a command, as the row will read once it is.
    let preview = view
        .typed
        .as_ref()
        .map(|pending| pending.preview(alignment.view()));
    let typed_at = |row: usize, col: usize| {
        let (at, start, bytes) = preview.as_ref()?;
        let offset = col.checked_sub(*start)?;
        bytes.get(offset).copied().filter(|_| *at == row)
    };
    let mut residues = Vec::with_capacity(cells.width as usize);
    for line in 0..cells.height {
        let row = view.top + line as usize;
        if row >= alignment.rows() {
            break;
        }
        let y = cells.y + line;
        let marked = whole_rows && is_selected(Cell { row, col: 0 });
        let is_target = look.target.is_some_and(|target| target.row() == row);
        if numbers.width > 1 {
            let width = numbers.width as usize - 1;
            let number = format!("{:>width$}", row + 1);
            buffer.set_stringn(numbers.x, y, number, width, dim);
        }
        if names.width > 1 {
            let width = names.width as usize - 1;
            let name = fit(alignment.name(row), width);
            // Matches are marked only while they are of the state shown.
            let found = view.search.as_ref().is_some_and(|search| {
                search.revision == alignment.revision() && search.is_match(row)
            });
            let mut style = look.name(row);
            if found {
                style = style.add_modifier(Modifier::UNDERLINED);
            }
            if is_target {
                style = style.add_modifier(Modifier::BOLD);
            }
            buffer.set_stringn(names.x, y, name, width, style);
        }
        if marked {
            let label = Rect {
                y,
                height: 1,
                width: (numbers.width + names.width).saturating_sub(1),
                ..numbers
            };
            buffer.set_style(label, palette::SELECTED);
        }
        residues.clear();
        let on_screen = left..left + cells.width as usize;
        alignment.residues(row, on_screen, &mut residues);
        for (offset, &residue) in residues.iter().enumerate() {
            let col = left + offset;
            let differs = look
                .target
                .filter(|_| colouring == Colouring::Differences)
                .and_then(|target| target.difference(col, residue));
            let style = match colouring {
                // In a selection too, or what sets it apart would not show.
                _ if let Some(base) = differs => palette::difference(alignment.alphabet(), base),
                _ if is_selected(Cell { row, col }) => palette::SELECTED,
                Colouring::Plain => Style::new(),
                Colouring::Residue => palette::residue(alignment.alphabet(), residue),
                // Plain until the count is ready, and where it says no.
                Colouring::Differences if is_target => Style::new(),
                Colouring::Differences => dim,
                Colouring::Conserved => match look.conserved {
                    Some(found) if found.matches(col, residue) => palette::SHADE,
                    _ => Style::new(),
                },
            };
            // What is typed and not yet made a command shows in place of
            // the residues it will change, marked as provisional.
            let (residue, style) = match typed_at(row, col) {
                Some(typed) => (
                    typed,
                    style.add_modifier(Modifier::BOLD | Modifier::UNDERLINED),
                ),
                None => (residue, style),
            };
            let shown = if residue.is_ascii_graphic() {
                residue as char
            } else {
                '?'
            };
            buffer[(cells.x + offset as u16, y)]
                .set_char(shown)
                .set_style(style);
        }
        // The gap columns a run being typed adds at the end: its own row's
        // residues there, and gaps in every other row.
        let added = view.typed.as_ref().map_or(0, Pending::added);
        let typing = Style::new().add_modifier(Modifier::BOLD | Modifier::UNDERLINED);
        for col in alignment.cols()..alignment.cols() + added {
            let Some(offset) = col
                .checked_sub(left)
                .filter(|&offset| offset < cells.width as usize)
            else {
                continue;
            };
            let shown = typed_at(row, col).unwrap_or(b'-');
            let shown = if shown.is_ascii_graphic() {
                shown as char
            } else {
                '?'
            };
            buffer[(cells.x + offset as u16, y)]
                .set_char(shown)
                .set_style(typing);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn layout() -> GridLayout {
        // 5 sequences, names 24 wide, in an 80 x 10 body starting at row 1.
        grid_layout(Rect::new(0, 1, 80, 10), 5, 24, 0)
    }

    #[test]
    fn the_parts_of_the_grid_do_not_overlap() {
        let l = layout();
        assert_eq!(l.numbers, Rect::new(0, 2, 2, 9));
        assert_eq!(l.names, Rect::new(2, 2, 25, 9));
        assert_eq!(l.cells, Rect::new(27, 2, 53, 9));
        assert_eq!(l.ruler, Rect::new(27, 1, 53, 1));
        assert_eq!(screen_shape(&l), Shape { rows: 9, cols: 53 });
        // A narrow body shrinks the names before the cells.
        let narrow = grid_layout(Rect::new(0, 1, 30, 10), 5, 24, 0);
        assert_eq!(narrow.cells.width, 10);
        // A body with no room at all gives empty rectangles, not a panic.
        for (w, h) in [(0, 0), (1, 1), (3, 1), (5, 3)] {
            let tiny = grid_layout(Rect::new(0, 0, w, h), 100_000, 60, SCORE_WIDTH);
            assert!(tiny.cells.right() <= w && tiny.cells.bottom() <= h);
            assert!(tiny.names.right() <= w && tiny.numbers.right() <= w);
        }
    }

    #[test]
    fn one_band_is_the_plain_grid() {
        let body = Rect::new(0, 1, 80, 30);
        assert_eq!(
            wrapped_layout(body, 50, 24, 1),
            grid_layout(body, 50, 24, 0)
        );
    }

    #[test]
    fn bands_split_the_height_with_a_blank_line_between() {
        // 30 lines, 3 bands: stride 10, each band 9 lines (ruler + 8 sequences).
        let l = wrapped_layout(Rect::new(0, 1, 80, 30), 50, 24, 3);
        assert_eq!((l.bands, l.stride), (3, 10));
        assert_eq!(l.ruler, Rect::new(28, 1, 52, 1));
        assert_eq!(l.cells.height, 8);
        assert_eq!(l.band(2).ruler.y, 21);
        assert_eq!(l.band(2).cells, Rect::new(28, 22, 52, 8));
        assert_eq!(screen_shape(&l), Shape { rows: 8, cols: 156 });
    }

    #[test]
    fn too_short_a_body_gives_fewer_bands() {
        // 10 lines: 4 bands would leave 1 sequence line each; 2 bands leave 3.
        assert_eq!(wrapped_layout(Rect::new(0, 0, 80, 10), 50, 24, 4).bands, 2);
        assert_eq!(wrapped_layout(Rect::new(0, 0, 80, 6), 50, 24, 4).bands, 1);
    }

    #[test]
    fn a_tiny_body_never_gets_bands_bigger_than_itself() {
        for height in 0..4 {
            for wanted in 2..=MAX_BANDS {
                let body = Rect::new(0, 0, 40, height);
                let l = wrapped_layout(body, 50, 24, wanted);
                assert_eq!(l.bands, 1, "height {height}, {wanted} wanted");
                assert!(l.cells.bottom() <= body.bottom());
            }
        }
    }

    #[test]
    fn few_sequences_make_short_bands() {
        // 5 sequences: each band is a ruler and 5 lines, stacked at the top.
        let l = wrapped_layout(Rect::new(0, 1, 80, 40), 5, 24, 4);
        assert_eq!((l.bands, l.stride, l.cells.height), (4, 7, 5));
    }

    #[test]
    fn a_position_in_a_lower_band_maps_to_its_columns() {
        // Stride 10, cells from x 28 and 52 wide.
        let l = wrapped_layout(Rect::new(0, 1, 80, 30), 50, 24, 3);
        let aln = Shape {
            rows: 50,
            cols: 500,
        };
        let mut view = MsaView::new();
        view.left = 7;
        view.top = 1;
        assert_eq!(
            hit(&l, &view, aln, 28, 12),
            Hit::Cell(Cell { row: 1, col: 59 })
        );
        assert_eq!(hit(&l, &view, aln, 30, 11), Hit::Ruler(61));
        assert_eq!(hit(&l, &view, aln, 5, 13), Hit::Name(2));
        assert_eq!(
            hit(&l, &view, aln, 30, 10),
            Hit::Outside,
            "the blank line between bands"
        );
        assert_eq!(
            hit(&l, &view, aln, 30, 31),
            Hit::Outside,
            "below the last band"
        );
        let short = Shape { rows: 50, cols: 70 };
        assert_eq!(
            hit(&l, &view, short, 60, 22),
            Hit::Outside,
            "past the last column"
        );
    }

    #[test]
    fn the_cursor_shows_in_the_band_holding_its_column() {
        let l = wrapped_layout(Rect::new(0, 1, 80, 30), 50, 24, 3);
        let mut view = MsaView::new();
        view.cursor = Cell { row: 2, col: 52 }; // the first column of band 1
        assert_eq!(cursor_position(&l, &view), Some(Position::new(28, 14)));
        view.cursor.col = 156; // one past the last band
        assert_eq!(cursor_position(&l, &view), None);
    }

    #[test]
    fn a_position_on_screen_maps_to_what_is_drawn_there() {
        let l = layout();
        let aln = Shape { rows: 5, cols: 60 };
        let mut view = MsaView::new();
        view.left = 7;
        view.top = 1;
        assert_eq!(
            hit(&l, &view, aln, 27, 2),
            Hit::Cell(Cell { row: 1, col: 7 })
        );
        assert_eq!(
            hit(&l, &view, aln, 30, 4),
            Hit::Cell(Cell { row: 3, col: 10 })
        );
        assert_eq!(hit(&l, &view, aln, 5, 3), Hit::Name(2));
        assert_eq!(
            hit(&l, &view, aln, 0, 3),
            Hit::Name(2),
            "the row number counts as the name"
        );
        assert_eq!(hit(&l, &view, aln, 29, 1), Hit::Ruler(9));
        assert_eq!(hit(&l, &view, aln, 5, 1), Hit::Outside, "left of the ruler");
        assert_eq!(
            hit(&l, &view, aln, 30, 7),
            Hit::Outside,
            "below the last sequence"
        );
        assert_eq!(hit(&l, &view, aln, 79, 0), Hit::Outside, "the tab bar");
        let short = Shape { rows: 5, cols: 9 };
        assert_eq!(
            hit(&l, &view, short, 40, 2),
            Hit::Outside,
            "right of the last column"
        );
        assert_eq!(
            cursor_position(&l, &view),
            None,
            "the cursor (0,0) is scrolled out of view"
        );
        view.cursor = Cell { row: 2, col: 9 };
        assert_eq!(cursor_position(&l, &view), Some(Position::new(29, 3)));
    }
}
