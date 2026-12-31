//! Drawing the BAM tab: the whole-contig strip, the ruler, the reference,
//! coverage, the reads, and the details of the read under the cursor.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::sync::Arc;

use ratatui::Frame;
use ratatui::buffer::Buffer;
use ratatui::layout::{Position, Rect};
use ratatui::style::{Modifier, Style};
use seqpeeq_core::annot::{Annotations, Gene, Strand, effect};
use seqpeeq_core::bam::{
    BamSource, Contig, Coverage, Edit, MIN_CLIP, Piece, Read, STRIP_BINS, Tally, grouped,
};
use unicode_width::UnicodeWidthStr;

use crate::app::survey::Survey;
use crate::app::{App, Mode};
use crate::bam_view::{
    BamView, ContigList, ContigSort, GenePack, Loaded, READS_WIDTH, ReadId, details, pack_genes,
    read_kind, same_annotations,
};
use crate::palette;
use crate::ui::{dim, put};

/// Where each row of the BAM tab goes. A row not shown has no height.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BamLayout {
    pub strip: Rect,
    pub ruler: Rect,
    /// Only at a base a column.
    pub reference: Rect,
    /// Three reading frames' amino acids, without annotations.
    pub frames: Rect,
    /// The gene track.
    pub genes: Rect,
    pub coverage: Rect,
    pub reads: Rect,
    pub details: Rect,
}

/// The rows the coverage track takes when there is room.
pub const COVERAGE_ROWS: u16 = 4;

/// The rows of the tracks a view may add: the gene track's, and the three
/// frames'.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Tracks {
    pub genes: u16,
    pub frames: u16,
}

/// The gene track's transcripts, when it is shown.
pub fn gene_pack(view: &BamView, source: &BamSource) -> Option<GenePack> {
    let annotations = source.annotations().filter(|_| view.show_genes)?;
    let length = source.contigs()[view.contig].length;
    Some(pack_genes(view, annotations, length))
}

/// The tracks' rows: the gene track's (at least one while it is shown,
/// so the reads keep still as genes come and go), and three frames' at a
/// base a column with `t` on, a reference and no annotations.
pub fn tracks(view: &BamView, source: &BamSource, pack: Option<&GenePack>) -> Tracks {
    let genes = pack.map_or(0, |p| p.rows.len().max(1) as u16);
    let frames = view.amino
        && view.per_col == 1
        && source.annotations().is_none()
        && source.reference().is_some();
    Tracks {
        genes,
        frames: if frames { 3 } else { 0 },
    }
}

/// The layout of a BAM on its own, with its tracks.
pub fn bam_layout_of(area: Rect, view: &BamView, source: &BamSource) -> BamLayout {
    let pack = gene_pack(view, source);
    bam_layout(area, view, tracks(view, source, pack.as_ref()))
}

/// Give rows up from `rows` in `order` (a part, and the rows it keeps),
/// one at a time, until they take at most `room`.
fn give_up(rows: &mut [u16], order: &[(usize, u16)], room: u16) {
    for &(part, keeps) in order {
        while rows.iter().sum::<u16>() > room && rows[part] > keeps {
            rows[part] -= 1;
        }
    }
}

/// Lay the tab out in `area`. When it is short, rows go in this order
/// until the reads keep one: the coverage track's rows past its first,
/// the gene track's past its first, the details, the frames, the gene
/// track, the reference, the strip, the ruler, the coverage.
pub fn bam_layout(area: Rect, view: &BamView, tracks: Tracks) -> BamLayout {
    // strip, ruler, reference, frames, genes, coverage, details
    let mut rows = [
        1,
        1,
        u16::from(view.per_col == 1),
        tracks.frames,
        tracks.genes,
        COVERAGE_ROWS,
        1,
    ];
    let order = [
        (5, 1),
        (4, 1),
        (6, 0),
        (3, 0),
        (4, 0),
        (2, 0),
        (0, 0),
        (1, 0),
        (5, 0),
    ];
    give_up(&mut rows, &order, area.height.saturating_sub(1));
    let mut y = area.y;
    let mut take = |height: u16| {
        let height = height.min(area.bottom().saturating_sub(y));
        let rect = Rect { y, height, ..area };
        y += height;
        rect
    };
    let strip = take(rows[0]);
    let ruler = take(rows[1]);
    let reference = take(rows[2]);
    let frames = take(rows[3]);
    let genes = take(rows[4]);
    let coverage = take(rows[5]);
    let reads = take(area.height.saturating_sub(rows.iter().sum()));
    let details = take(rows[6]);
    BamLayout {
        strip,
        ruler,
        reference,
        frames,
        genes,
        coverage,
        reads,
        details,
    }
}

/// One BAM's rows in a stack.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MemberRows {
    /// Its file name, marked when it has the focus.
    pub name: Rect,
    pub coverage: Rect,
    pub reads: Rect,
}

/// Where each row of a stack of BAMs goes: the rows they share, and each
/// BAM's own. A row not shown has no height.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StackLayout {
    pub strip: Rect,
    pub ruler: Rect,
    pub reference: Rect,
    pub frames: Rect,
    pub genes: Rect,
    pub details: Rect,
    pub members: Vec<MemberRows>,
}

impl StackLayout {
    /// The layout as member `i` sees it: the shared rows, and its own
    /// coverage and reads.
    pub fn member(&self, i: usize) -> BamLayout {
        BamLayout {
            strip: self.strip,
            ruler: self.ruler,
            reference: self.reference,
            frames: self.frames,
            genes: self.genes,
            coverage: self.members[i].coverage,
            reads: self.members[i].reads,
            details: self.details,
        }
    }
}

/// Lay a stack out in `area`, `needs` being the rows of reads each BAM
/// has (`usize::MAX` while unknown). The shared strip, ruler, reference
/// (at a base a column), frames and gene track go on top and the details
/// at the bottom; each BAM has a name line, a coverage row and at least
/// one row of reads. When that does not fit, rows go in this order: the
/// gene track's past its first, the details, the frames, the gene track,
/// the reference, the strip, the ruler, then every coverage row. Rows to
/// spare go first to the coverage tracks, alike, up to
/// [`COVERAGE_ROWS`] each; the rest to the BAMs whose reads need them.
pub fn stack_layout(area: Rect, base_level: bool, tracks: Tracks, needs: &[usize]) -> StackLayout {
    let n = needs.len() as u16;
    // strip, ruler, reference, frames, genes, details, and each BAM's
    // coverage row (all of them, as one)
    let mut rows = [
        1,
        1,
        u16::from(base_level),
        tracks.frames,
        tracks.genes,
        1,
        n,
    ];
    let order = [(4, 1), (5, 0), (3, 0), (4, 0), (2, 0), (0, 0), (1, 0)];
    // Each BAM's name line and a row of reads are kept; the coverage rows
    // go all together, last.
    let room = area.height.saturating_sub(2 * n);
    give_up(&mut rows, &order, room);
    if rows.iter().sum::<u16>() > room {
        rows[6] = 0;
    }
    let coverage = rows[6] > 0;
    let mut spare = area.height.saturating_sub(rows.iter().sum::<u16>() + 2 * n);
    let tall = if coverage && n > 0 {
        (spare / n).min(COVERAGE_ROWS - 1)
    } else {
        0
    };
    spare -= tall * n;
    let wants: Vec<usize> = needs.iter().map(|need| need.saturating_sub(1)).collect();
    let extra = share(usize::from(spare), &wants);

    let mut y = area.y;
    let mut take = |height: u16| {
        let height = height.min(area.bottom().saturating_sub(y));
        let rect = Rect { y, height, ..area };
        y += height;
        rect
    };
    let strip = take(rows[0]);
    let ruler = take(rows[1]);
    let reference = take(rows[2]);
    let frames = take(rows[3]);
    let genes = take(rows[4]);
    let members = extra
        .iter()
        .map(|&more| MemberRows {
            name: take(1),
            coverage: take(u16::from(coverage) + tall),
            reads: take(1 + more as u16),
        })
        .collect();
    let details = take(rows[5]);
    StackLayout {
        strip,
        ruler,
        reference,
        frames,
        genes,
        details,
        members,
    }
}

/// Share `spare` rows out among wants: each want no bigger than an even
/// share is met in full, and what is left is split evenly among the rest
/// (or, when every want is met, among those that wanted any, or else
/// all), the first getting any odd rows.
fn share(mut spare: usize, wants: &[usize]) -> Vec<usize> {
    let mut got = vec![0; wants.len()];
    let mut open: Vec<usize> = (0..wants.len()).collect();
    while let Some(at) = open.iter().position(|&i| wants[i] <= spare / open.len()) {
        let i = open.remove(at);
        got[i] = wants[i];
        spare -= wants[i];
    }
    // With every want met, the rest goes to those that wanted any, so a
    // BAM with one row of reads keeps one; failing that, to all.
    let wanting: Vec<usize> = (0..wants.len()).filter(|&i| wants[i] > 0).collect();
    let rest: Vec<usize> = if !open.is_empty() {
        open
    } else if !wanting.is_empty() {
        wanting
    } else {
        (0..wants.len()).collect()
    };
    if let Some(each) = spare.checked_div(rest.len()) {
        let odd = spare % rest.len();
        for (k, &i) in rest.iter().enumerate() {
            got[i] += each + usize::from(k < odd);
        }
    }
    got
}

const BARS: [char; 9] = [' ', '▁', '▂', '▃', '▄', '▅', '▆', '▇', '█'];

/// A bar for `value` out of `most`: blank for nothing, at least the
/// lowest bar for anything.
fn bar(value: f32, most: f32) -> char {
    if value <= 0.0 || most <= 0.0 {
        return BARS[0];
    }
    let step = 1 + ((value / most) * 7.0).round() as usize;
    BARS[step.min(8)]
}

/// A bar for `value` out of `most` stacked over `rows` rows, bottom row
/// first: eighths of a row, blank for nothing, at least the lowest bar
/// for anything.
fn bars(value: f32, most: f32, rows: u16) -> Vec<char> {
    let levels = 8 * usize::from(rows);
    let step = if value <= 0.0 || most <= 0.0 {
        0
    } else {
        (1 + ((value / most) * (levels - 1) as f32).round() as usize).min(levels)
    };
    (0..usize::from(rows))
        .map(|row| BARS[step.saturating_sub(8 * row).min(8)])
        .collect()
}

/// The mean of the bins of `values` (spread evenly over `1..=length`)
/// that overlap `a..=b`.
fn resample(values: &[f32], length: u64, a: u64, b: u64) -> f32 {
    let n = values.len() as u64;
    if n == 0 || length == 0 || b < a {
        return 0.0;
    }
    let first = ((a - 1) * n / length).min(n - 1) as usize;
    let last = ((b.min(length) - 1) * n / length).min(n - 1) as usize;
    let part = &values[first..=last.max(first)];
    part.iter().sum::<f32>() / part.len() as f32
}

/// The strip's head: the contig's name, length and reads.
fn strip_head(contig: &Contig) -> String {
    let reads = contig.mapped.map_or("?".to_string(), grouped);
    format!(
        "{}  {} bp  {reads} reads  ",
        contig.name,
        grouped(contig.length)
    )
}

/// The part of the strip that pictures the whole contig.
pub fn strip_bar(strip: Rect, contig: &Contig) -> Rect {
    let head = (strip_head(contig).width() as u16).min(strip.width);
    Rect {
        x: strip.x + head,
        width: strip.width - head,
        ..strip
    }
}

/// What is under a point of the BAM tab.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BamHit {
    /// The whole-contig strip, at this position.
    Strip(u64),
    /// The ruler or reference, at the first position of a column.
    Ruler(u64),
    /// The coverage row, at the first position of a column.
    Coverage(u64),
    /// The reads, at a column and a row counted from the first shown.
    Read {
        col: usize,
        row: usize,
    },
    /// A transcript on the gene track, by gene and transcript index, at the
    /// first position of a column.
    Gene {
        gene: usize,
        transcript: usize,
        pos: u64,
    },
    Nothing,
}

pub fn bam_hit(
    layout: &BamLayout,
    view: &BamView,
    contig: &Contig,
    pack: Option<(&GenePack, &Annotations)>,
    column: u16,
    row: u16,
) -> BamHit {
    let at = Position::new(column, row);
    let bar = strip_bar(layout.strip, contig);
    if bar.contains(at) {
        let (pos, _) = strip_span(column - bar.x, bar.width, contig.length);
        return BamHit::Strip(pos);
    }
    let col = (column.saturating_sub(layout.reads.x)) as usize;
    let past_end = view.span_of(col).0 > contig.length;
    if layout.coverage.contains(at) && !past_end {
        return BamHit::Coverage(view.span_of(col).0);
    }
    if layout.genes.contains(at)
        && let Some((pack, annotations)) = pack
    {
        let (a, b) = view.span_of(col);
        let row = pack.rows.get(usize::from(row - layout.genes.y));
        let found = row.into_iter().flatten().find(|&&(g, t)| {
            let t = &annotations.genes()[g].transcripts[t];
            t.start <= b && t.end >= a
        });
        return match found {
            Some(&(gene, transcript)) => BamHit::Gene {
                gene,
                transcript,
                pos: a,
            },
            None => BamHit::Nothing,
        };
    }
    for band in [layout.ruler, layout.reference] {
        if band.contains(at) && !past_end {
            return BamHit::Ruler(view.span_of(col).0);
        }
    }
    if layout.reads.contains(at) {
        return BamHit::Read {
            col,
            row: (row - layout.reads.y) as usize,
        };
    }
    BamHit::Nothing
}

/// The positions column `i` of a `width`-column strip covers.
pub fn strip_span(i: u16, width: u16, length: u64) -> (u64, u64) {
    let (i, width) = (u64::from(i), u64::from(width.max(1)));
    let a = 1 + i * length / width;
    (a, ((i + 1) * length / width).max(a))
}

/// The reference base at each position the view can show, from the
/// reference read with the window or else from the reads' MD tags.
fn reference_bases(view: &BamView, length: u64) -> HashMap<u64, u8> {
    let mut bases = HashMap::new();
    let Some(loaded) = &view.loaded else {
        return bases;
    };
    let (left, end) = (view.left, view.end(length));
    if let Some(reference) = &loaded.reference {
        let start = loaded.window.region.start;
        for pos in left.max(start)..=end {
            if let Some(&b) = reference.get((pos - start) as usize) {
                bases.insert(pos, b.to_ascii_uppercase());
            }
        }
        return bases;
    }
    for read in view.reads() {
        if read.end < left || read.start > end {
            continue;
        }
        for (pos, b) in read.md_reference().unwrap_or_default() {
            if (left..=end).contains(&pos) {
                bases.insert(pos, b);
            }
        }
    }
    bases
}

/// The rows of contigs the contig list shows: the body less its border,
/// the filter and the column heads.
pub fn contig_list_rows(app: &App) -> usize {
    let screen = Rect::new(0, 0, app.screen.width, app.screen.height);
    crate::ui::regions(app, screen)
        .body
        .height
        .saturating_sub(4) as usize
}

/// Where a click lands in the contig list.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ContigHit {
    /// On a contig: its index into `ContigList::rows`.
    Row(usize),
    Heading,
    /// Anywhere else in the box, its border too.
    Inside,
    Outside,
}

/// What is at `column`, `row` in the contig list, as `draw_contigs` lays
/// it out over the body.
pub fn contig_hit(app: &App, list: &ContigList, column: u16, row: u16) -> ContigHit {
    use ratatui::widgets::Block;
    let screen = Rect::new(0, 0, app.screen.width, app.screen.height);
    let area = crate::ui::regions(app, screen).body;
    let at = Position::new(column, row);
    if !area.contains(at) {
        return ContigHit::Outside;
    }
    let inner = Block::bordered().inner(area);
    if !inner.contains(at) {
        return ContigHit::Inside;
    }
    if row == inner.y + 1 {
        return ContigHit::Heading;
    }
    let Some(line) = (row - inner.y).checked_sub(2) else {
        return ContigHit::Inside;
    };
    let shown = app
        .bam()
        .filter(|(d, _, _)| d.id == list.dataset)
        .map_or(0, |(_, doc, _)| list.rows(doc.source().contigs()).len());
    let i = list.top + line as usize;
    if i < shown {
        ContigHit::Row(i)
    } else {
        ContigHit::Inside
    }
}

/// The columns of numbers after the names in the contig list, each with
/// its head and its width, a space before each included: all of them, or
/// only the first two in a narrow list.
const NUMBERS: [(&str, usize); 4] = [("length", 13), ("reads", 12), ("depth", 9), ("covered", 9)];
/// A narrower strip than this in the contig list says too little.
const MIN_STRIP: usize = 8;

/// The width of the first `n` columns of numbers.
fn numbers_width(n: usize) -> usize {
    NUMBERS[..n].iter().map(|(_, w)| w).sum()
}

/// The width of the contig list's names, how many columns of numbers
/// follow them, and the width of the strip after those, 0 for none.
fn contig_columns(width: usize, longest: usize) -> (usize, usize, usize) {
    // Enough of the names to tell contigs apart come first.
    let shown = if width >= numbers_width(4) + longest.min(12) {
        4
    } else {
        2
    };
    let room = width.saturating_sub(numbers_width(shown)).max(1);
    let name = longest.max("name ▾".width()).min(room);
    // A space on both sides of the strip.
    let strip = (room - name).saturating_sub(2);
    if shown == 4 && strip >= MIN_STRIP {
        (name, shown, strip.min(STRIP_BINS))
    } else {
        (room, shown, 0)
    }
}

/// A mean depth: `31.2×`, or `~31×` for an estimate, whose tenths say
/// something only below 10. Not 0 when there is any.
pub fn mean_depth(depth: f64, estimated: bool) -> String {
    let about = if estimated { "~" } else { "" };
    let tenths = if estimated { 10.0 } else { 100.0 };
    if depth > 0.0 && depth < 0.1 {
        "<0.1×".to_string()
    } else if depth < tenths {
        format!("{about}{depth:.1}×")
    } else {
        format!("{about}{}×", grouped(depth.round() as u64))
    }
}

/// A share covered, from 0 to 1: `92.6%`, or `~93%` for an estimate.
/// Neither 0% nor 100% unless it is exactly that.
pub fn share_covered(share: f64, estimated: bool) -> String {
    let percent = share * 100.0;
    if estimated {
        return match percent.round() {
            p if p < 1.0 && percent > 0.0 => "<1%".to_string(),
            p if p >= 100.0 && percent < 100.0 => ">99%".to_string(),
            p => format!("~{p:.0}%"),
        };
    }
    if percent > 0.0 && percent < 0.1 {
        "<0.1%".to_string()
    } else {
        // Rounded down, so that 100.0% is all of it.
        format!("{:.1}%", (percent * 10.0 + 1e-6).floor() / 10.0)
    }
}

/// What is known of the whole BAM, for the contig list's bottom edge.
fn whole_text(survey: &Survey) -> Option<String> {
    if let Some((depth, breadth, estimated)) = survey.whole {
        return Some(format!(
            " all contigs: {} mean depth, {} covered ",
            mean_depth(depth, estimated),
            share_covered(breadth, estimated)
        ));
    }
    survey.running.as_ref()?;
    let done = survey.measures.len() + survey.failed.len();
    Some(format!(
        " measured {} of {} contigs ",
        grouped(done as u64),
        grouped(survey.total as u64)
    ))
}

/// A contig's strip in the contig list, `width` columns of it.
fn draw_list_strip(buf: &mut Buffer, x: u16, y: u16, width: usize, values: &[f32], style: Style) {
    let n = values.len();
    if n == 0 {
        return;
    }
    let shown: Vec<f32> = (0..width)
        .map(|i| {
            let from = i * n / width;
            let part = &values[from..((i + 1) * n / width).max(from + 1)];
            part.iter().sum::<f32>() / part.len() as f32
        })
        .collect();
    let most = shown.iter().copied().fold(0.0, f32::max);
    for (i, &value) in shown.iter().enumerate() {
        put(buf, x + i as u16, y, bar(value, most), style);
    }
}

/// `c`: the contig list over the body.
pub fn draw_contigs(frame: &mut Frame, app: &App, list: &ContigList, area: Rect) {
    use ratatui::widgets::{Block, Clear};
    let Some((_, doc, _)) = app.bam().filter(|(d, _, _)| d.id == list.dataset) else {
        return;
    };
    let source = doc.source();
    let contigs = source.contigs();
    let survey = app.surveys.get(&list.dataset);
    let rows = list.rows(contigs);
    let mut title = format!("{} contigs", grouped(rows.len() as u64));
    if !list.all && list.hidden > 0 {
        title.push_str(&format!(
            " ({} with no reads hidden; Ctrl-A shows them)",
            grouped(list.hidden as u64)
        ));
    }
    let mut block = Block::bordered().title(title);
    if let Some(whole) = survey.and_then(whole_text) {
        block = block.title_bottom(whole);
    }
    let inner = block.inner(area);
    frame.render_widget(Clear, area);
    frame.render_widget(block, area);
    if inner.height == 0 || inner.width == 0 {
        return;
    }
    let width = inner.width as usize;
    let buf = frame.buffer_mut();
    let lead = "filter: ";
    buf.set_stringn(inner.x, inner.y, lead, width, Style::new());
    buf.set_stringn(
        inner.x + lead.len() as u16,
        inner.y,
        list.filter.text(),
        width.saturating_sub(lead.len()),
        Style::new(),
    );
    let next = match list.next_sort() {
        ContigSort::Name => "Tab: by name",
        ContigSort::Reads => "Tab: by reads",
        ContigSort::Depth => "Tab: by depth",
        ContigSort::Breadth => "Tab: by covered",
    };
    // Clear of the filter's text and the cursor after it.
    if lead.len() + list.filter.text().width() + 2 + next.len() <= width {
        let x = inner.right() - next.len() as u16;
        buf.set_stringn(x, inner.y, next, next.len(), dim());
    }

    let (name_width, shown, strip) = contig_columns(width, list.longest);
    let line = |name: &str, numbers: [&str; 4]| {
        let name: String = name.chars().take(name_width).collect();
        let mut line = format!("{name:<name_width$}");
        for (text, (_, w)) in numbers.iter().zip(NUMBERS).take(shown) {
            line.push_str(&format!("{text:>w$}"));
        }
        line
    };
    if inner.height > 1 {
        let sorted = [ContigSort::Reads, ContigSort::Depth, ContigSort::Breadth];
        let head = |i: usize| match i > 0 && list.sort == sorted[i - 1] {
            true => format!("{} ▾", NUMBERS[i].0),
            false => NUMBERS[i].0.to_string(),
        };
        let name = match list.sort {
            ContigSort::Name => "name ▾",
            _ => "name",
        };
        let heads = [head(0), head(1), head(2), head(3)];
        let mut heads = line(name, heads.each_ref().map(String::as_str));
        if strip > 0 {
            heads.push_str(" coverage");
        }
        buf.set_stringn(inner.x, inner.y + 1, heads, width, dim());
    }
    for (line_no, &i) in rows.iter().enumerate().skip(list.top) {
        let y = inner.y + 2 + (line_no - list.top) as u16;
        if y >= inner.bottom() {
            break;
        }
        let c = &contigs[i];
        let reads = c.mapped.map_or("?".to_string(), grouped);
        let measure = survey.and_then(|s| s.measures.get(&i));
        let (depth, covered) = match measure {
            Some(m) => (
                mean_depth(m.depth, m.estimated),
                share_covered(m.breadth, m.estimated),
            ),
            None if c.mapped == Some(0) => (mean_depth(0.0, false), share_covered(0.0, false)),
            None if survey.is_some_and(|s| s.failed.contains(&i)) => ("?".into(), "?".into()),
            None => ("…".into(), "…".into()),
        };
        let style = if line_no == list.cursor {
            palette::SELECTED
        } else {
            Style::new()
        };
        let text = line(&c.name, [&grouped(c.length), &reads, &depth, &covered]);
        let text = format!("{text:<width$}");
        buf.set_stringn(inner.x, y, text, width, style);
        if strip > 0 {
            let x = inner.x + (name_width + numbers_width(shown) + 1) as u16;
            let style = style.patch(palette::DEPTH);
            match measure {
                Some(m) => draw_list_strip(buf, x, y, strip, &m.strip, style),
                // Only what the index says, until it is measured.
                None => {
                    let sketch = source.sketch(i, strip);
                    draw_list_strip(buf, x, y, strip, &sketch, style.patch(dim()));
                }
            }
        }
    }
    let x = inner.x + (lead.len() + list.filter.text()[..list.filter.cursor()].width()) as u16;
    if x < inner.right() {
        frame.set_cursor_position(Position::new(x, inner.y));
    }
}

/// Whether the view can say where reads differ from the reference. True
/// while no reads are loaded, since only reads' MD tags can say otherwise.
pub fn knows_reference(app: &App) -> bool {
    let Some((_, doc, view)) = app.bam() else {
        return true;
    };
    let reads = view.reads();
    doc.source().reference().is_some() || reads.is_empty() || reads.iter().any(|r| r.md.is_some())
}

/// What the status line says about amino acids that `t` asked for and
/// cannot be drawn.
pub fn amino_hint(app: &App) -> Option<&'static str> {
    let (_, doc, view) = app.bam()?;
    if !view.amino {
        return None;
    }
    if doc.source().reference().is_none() {
        Some("amino acids need a reference (bam ref FILE)")
    } else if view.per_col > 1 {
        Some("zoom in for amino acids")
    } else {
        None
    }
}

/// Draw one codon's three cells on row `y`: its letter on its middle
/// base, on a background that alternates from codon to codon.
fn draw_codon(
    buf: &mut Buffer,
    area: Rect,
    view: &BamView,
    y: u16,
    bases: [u64; 3],
    aa: u8,
    odd: bool,
) {
    let bg = if odd {
        palette::CODON_B
    } else {
        palette::CODON_A
    };
    for (i, pos) in bases.into_iter().enumerate() {
        let Some(col) = view.col_of(pos).filter(|&c| c < area.width as usize) else {
            continue;
        };
        // A stop keeps its own red background.
        let (ch, style) = match (i, aa) {
            (1, b'M') => ('M', palette::START.bg(bg)),
            (1, b'*') => ('*', palette::STOP_AA),
            (1, aa) => (aa as char, palette::AMINO.bg(bg)),
            _ => (' ', Style::new().bg(bg)),
        };
        put(buf, area.x + col as u16, y, ch, style);
    }
}

/// Three rows of amino acids, frames +1, +2 and +3 of the forward strand
/// (codons starting at positions 1, 2 and 3 on), labelled on their left.
fn draw_frames(
    buf: &mut Buffer,
    area: Rect,
    view: &BamView,
    length: u64,
    bases: &HashMap<u64, u8>,
) {
    let label = 3;
    for frame in 0..area.height.min(3) {
        let y = area.y + frame;
        let (left, end) = (view.left, view.end(length));
        // The first codon of this frame reaching into view.
        let offset = u64::from(frame) + 1;
        let mut start = left.saturating_sub(2).max(offset);
        start += (3 - (start - offset) % 3) % 3;
        while start <= end {
            let codon = [start, start + 1, start + 2];
            let seq = codon.map(|p| bases.get(&p).copied());
            if let [Some(a), Some(b), Some(c)] = seq {
                let aa = seqpeeq_core::annot::amino([a, b, c]);
                let odd = (start - offset) / 3 % 2 == 1;
                draw_codon(buf, area, view, y, codon, aa, odd);
            }
            start += 3;
        }
        let text = format!("+{}", frame + 1);
        let blank = " ".repeat(label.min(area.width as usize));
        buf.set_stringn(area.x, y, &blank, label, Style::new());
        buf.set_stringn(area.x, y, &text, label, dim());
    }
}

pub fn draw_bam(frame: &mut Frame, app: &App, area: Rect) {
    let Some((dataset, doc, view)) = app.bam() else {
        return;
    };
    let source = doc.source();
    let length = source.contigs()[view.contig].length;
    let pack = gene_pack(view, source);
    let layout = bam_layout(area, view, tracks(view, source, pack.as_ref()));
    let pass = app.passes.get(&(dataset.id, view.contig));
    let buf = frame.buffer_mut();
    draw_strip(buf, layout.strip, view, source, pass);
    draw_ruler(buf, layout.ruler, view, length);
    let bases = bases_shown(view, length);
    draw_reference(buf, layout.reference, view, length, &bases);
    draw_frames(buf, layout.frames, view, length, &bases);
    draw_genes(buf, layout.genes, view, source, pack.as_ref());
    draw_coverage(buf, layout.coverage, view, source, pass);
    draw_reads(buf, layout.reads, view, length, &bases);
    draw_details(buf, layout.details, view, source);
    place_cursor(frame, app, area, view, layout.reads, layout.ruler);
}

/// Draw a stack of BAMs (`members`, dataset ids in stack order): the
/// shared strip, ruler and reference of the BAM shown, then each BAM's
/// name line, coverage and reads, then the details line.
pub fn draw_stack(frame: &mut Frame, app: &App, members: &[u64], area: Rect) {
    let Some((dataset, doc, view)) = app.bam() else {
        return;
    };
    let shown: Vec<_> = members
        .iter()
        .filter_map(|id| {
            let dataset = app.session.dataset(*id)?;
            Some((dataset, dataset.bam()?, app.bams.get(id)?))
        })
        .collect();
    let needs: Vec<usize> = shown
        .iter()
        .map(|(_, _, v)| match v.loaded {
            Some(_) => v.packed.rows.len(),
            None => usize::MAX,
        })
        .collect();
    let source = doc.source();
    let pack = gene_pack(view, source);
    let tracks = tracks(view, source, pack.as_ref());
    let layout = stack_layout(area, view.per_col == 1, tracks, &needs);
    let length = source.contigs()[view.contig].length;
    let pass = app.passes.get(&(dataset.id, view.contig));
    let buf = frame.buffer_mut();
    draw_strip(buf, layout.strip, view, source, pass);
    draw_ruler(buf, layout.ruler, view, length);
    let bases = bases_shown(view, length);
    draw_reference(buf, layout.reference, view, length, &bases);
    draw_frames(buf, layout.frames, view, length, &bases);
    draw_genes(buf, layout.genes, view, source, pack.as_ref());
    let mut focused_reads = layout.ruler;
    for ((member, doc, member_view), rows) in shown.iter().zip(&layout.members) {
        let focused = member.id == dataset.id;
        if focused {
            focused_reads = rows.reads;
        }
        if rows.name.height > 0 {
            let mark = if focused { "▸" } else { " " };
            let head = format!("{mark}{} ", name(member));
            let rule = (rows.name.width as usize).saturating_sub(head.width());
            let line = format!("{head}{}", "─".repeat(rule));
            buf.set_stringn(
                rows.name.x,
                rows.name.y,
                &line,
                rows.name.width as usize,
                dim(),
            );
        }
        let source = doc.source();
        let length = source.contigs()[member_view.contig].length;
        let pass = app.passes.get(&(member.id, member_view.contig));
        draw_coverage(buf, rows.coverage, member_view, source, pass);
        let bases = bases_shown(member_view, length);
        // Zoomed out past reads, draw_reads says to zoom in; no read is
        // coming then.
        let past_reads = member_view.cols() * member_view.per_col >= READS_WIDTH;
        if member_view.loaded.is_none() && !past_reads && rows.reads.height > 0 {
            let reads = rows.reads;
            buf.set_stringn(reads.x, reads.y, "reading…", reads.width as usize, dim());
        } else {
            draw_reads(buf, rows.reads, member_view, length, &bases);
        }
    }
    draw_details(buf, layout.details, view, source);
    place_cursor(frame, app, area, view, focused_reads, layout.ruler);
}

/// The file name a dataset is shown by, as on its tab.
fn name(dataset: &seqpeeq_core::Dataset) -> String {
    match dataset.path.file_name() {
        Some(name) => name.to_string_lossy().into_owned(),
        None => dataset.path.display().to_string(),
    }
}

/// The contig strip: the sketch from the index until the pass is done.
fn draw_strip(
    buf: &mut Buffer,
    area: Rect,
    view: &BamView,
    source: &seqpeeq_core::bam::BamSource,
    pass: Option<&Coverage>,
) {
    if area.height == 0 {
        return;
    }
    let contig = &source.contigs()[view.contig];
    let length = contig.length;
    let finished = pass.filter(|p| p.done_to >= length);
    let head = strip_head(contig);
    buf.set_stringn(area.x, area.y, &head, area.width as usize, Style::new());
    let bar_area = strip_bar(area, contig);
    let width = bar_area.width;
    let values: Vec<f32> = match finished {
        Some(pass) => (0..width)
            .map(|i| {
                let (a, b) = strip_span(i, width, length);
                resample(&pass.bins, length, a, b)
            })
            .collect(),
        None => source.sketch(view.contig, width as usize),
    };
    let most = values.iter().copied().fold(0.0, f32::max);
    let (left, end) = (view.left, view.end(length));
    for (i, &value) in values.iter().enumerate() {
        let (a, b) = strip_span(i as u16, width, length);
        let style = if a <= end && b >= left {
            palette::IN_VIEW
        } else {
            palette::DEPTH
        };
        let style = palette::DEPTH.patch(style);
        put(
            buf,
            bar_area.x + i as u16,
            bar_area.y,
            bar(value, most),
            style,
        );
    }
}

/// The reference bases in view, at a base a column; none otherwise.
fn bases_shown(view: &BamView, length: u64) -> HashMap<u64, u8> {
    if view.per_col == 1 {
        reference_bases(view, length)
    } else {
        HashMap::new()
    }
}

/// The reference row, with the marked stretch.
fn draw_reference(
    buf: &mut Buffer,
    area: Rect,
    view: &BamView,
    length: u64,
    bases: &HashMap<u64, u8>,
) {
    if area.height > 0 {
        for col in 0..area.width {
            let pos = view.left + u64::from(col);
            if pos > length {
                break;
            }
            if let Some(&b) = bases.get(&pos) {
                put(buf, area.x + col, area.y, b as char, palette::base(b));
            }
        }
    }
    highlight_stretch(buf, area, view);
}

fn draw_coverage(
    buf: &mut Buffer,
    area: Rect,
    view: &BamView,
    source: &seqpeeq_core::bam::BamSource,
    pass: Option<&Coverage>,
) {
    if area.height == 0 {
        return;
    }
    let length = source.contigs()[view.contig].length;
    let depths = column_depths(view, length, pass, source);
    let most = depths.iter().copied().fold(0.0, f32::max);
    let tally = tally_of(view, length);
    for (col, &depth) in depths.iter().enumerate() {
        let (a, b) = view.span_of(col);
        let style = tally
            .and_then(|t| t.strongest(a, b.min(length), view.min_clip))
            .map_or(palette::DEPTH, |signal| palette::variant(&signal));
        let bottom = area.bottom() - 1;
        for (row, c) in bars(depth, most, area.height).into_iter().enumerate() {
            put(buf, area.x + col as u16, bottom - row as u16, c, style);
        }
    }
}

/// What was read for the view while it shows reads: the reads of a window
/// covering what it shows. `None` zoomed out past reads, where a window
/// read for an earlier view can linger.
fn reads_loaded(view: &BamView, length: u64) -> Option<&Loaded> {
    let region = &view.loaded.as_ref()?.window.region;
    let shown = view.cols() * view.per_col < READS_WIDTH
        && region.contig == view.contig
        && region.start <= view.left
        && region.end >= view.end(length);
    view.loaded
        .as_ref()
        .filter(|l| shown && l.asked_reads && l.window.reads.is_some())
}

/// The tally of the reads in view, while they are shown.
fn tally_of(view: &BamView, length: u64) -> Option<&Tally> {
    reads_loaded(view, length)?.tally.as_ref()
}

/// The details line in readout mode: the allele counts at the strongest
/// position in the cursor's column (at the cursor, a base a column). From
/// a sample, the counts are estimates for every read, marked `~`.
#[cfg(test)]
pub fn readout_text(view: &BamView, contig: &Contig) -> String {
    readout_fitted(view, contig, usize::MAX)
}

/// What each gene there says of position `pos` changing from `reference`
/// to `alt`: for each transcript shown (a gene's main one, or all of them
/// with `N`, the main first), its codon and amino acid change, or the part
/// it falls in.
fn effects_at(
    view: &BamView,
    loaded: &Loaded,
    pos: u64,
    reference: Option<u8>,
    alt: Option<u8>,
) -> Vec<String> {
    let Some(annotations) = &loaded.annotations else {
        return Vec::new();
    };
    let mut parts = Vec::new();
    for g in annotations.overlapping(view.contig, pos, pos) {
        let gene = &annotations.genes()[g];
        let mut shown = vec![gene.main];
        if view.all_transcripts {
            shown.extend((0..gene.transcripts.len()).filter(|&t| t != gene.main));
        }
        for t in shown {
            let transcript = &gene.transcripts[t];
            if transcript.start > pos || transcript.end < pos {
                continue;
            }
            let codons = loaded.codons.get(&(g, t)).map_or(&[][..], Vec::as_slice);
            let reference = reference.unwrap_or(b'N');
            parts.push(effect(transcript, pos, codons, reference, alt));
        }
    }
    parts
}

/// `head`, then as many of `parts` as fit in `width` columns, joined by
/// ` · `, then how many did not fit.
fn with_parts(head: String, parts: &[String], width: usize) -> String {
    if parts.is_empty() {
        return head;
    }
    let mut line = head;
    line.push_str("   ");
    for (i, part) in parts.iter().enumerate() {
        let sep = if i == 0 { "" } else { " · " };
        let rest = parts.len() - i - 1;
        let more = if rest > 0 {
            format!(" · +{rest} more")
        } else {
            String::new()
        };
        if line.width() + sep.width() + part.width() + more.width() > width {
            let left = parts.len() - i;
            line.push_str(&format!("{sep}+{left} more"));
            return line;
        }
        line.push_str(sep);
        line.push_str(part);
    }
    line
}

/// The readout for a details line `width` columns wide: the effects on
/// genes there that fit, whole, and how many more there are.
pub fn readout_fitted(view: &BamView, contig: &Contig, width: usize) -> String {
    let Some(loaded) = reads_loaded(view, contig.length) else {
        return "allele counts appear once the reads are read".to_string();
    };
    let Some(tally) = &loaded.tally else {
        return "allele counts need a reference or MD tags (bam ref FILE)".to_string();
    };
    let (pos, more) = match view.col_of(view.cursor).filter(|_| view.per_col > 1) {
        Some(col) => {
            let (a, b) = view.span_of(col);
            let b = b.min(contig.length);
            let strongest = tally.strongest(a, b, view.min_clip).map(|s| s.pos);
            let more = tally.qualifying(a, b, view.min_clip).saturating_sub(1);
            (strongest.unwrap_or(a), more)
        }
        None => (view.cursor, 0),
    };
    let here = format!("{}:{}", contig.name, grouped(pos));
    let Some(e) = tally.estimate(pos).filter(|e| e.depth() > 0.0) else {
        let parts = effects_at(view, loaded, pos, None, None);
        return with_parts(format!("{here}  no reads here"), &parts, width);
    };
    // The non-reference base with the most reads, for its effects.
    let alt = b"ACGT"
        .iter()
        .zip(e.bases)
        .filter(|&(&base, n)| n > 0.0 && e.reference != Some(base))
        .max_by(|x, y| x.1.total_cmp(&y.1))
        .map(|(&base, _)| base);
    let parts = effects_at(view, loaded, pos, e.reference, alt);
    let depth = e.depth();
    let clipped = tally.clipped(pos, view.min_clip).1;
    // From a sample, estimates of every read: rounded, grouped, marked.
    let n = |n: f64| {
        if tally.is_estimate() && n > 0.0 {
            format!("~{}", grouped(n.round() as u64))
        } else {
            format!("{}", n.round() as u64)
        }
    };
    let pct = |n: f64| {
        if n > 0.0 {
            format!(" ({:.0}%)", n * 100.0 / depth)
        } else {
            String::new()
        }
    };
    // Each allele with reads: (base, count, whether it is the reference's).
    // Reads with an N or another ambiguity code count as N.
    let mut alleles: Vec<(char, f64, bool)> = b"ACGT"
        .iter()
        .zip(e.bases)
        .map(|(&base, n)| (base as char, n, e.reference == Some(base)))
        .collect();
    alleles.push(('N', e.other, false));
    alleles.retain(|&(_, n, _)| n > 0.0);
    alleles.sort_by(|x, y| y.1.total_cmp(&x.1));
    let alleles: Vec<String> = alleles
        .iter()
        .map(|&(base, count, reference)| {
            if reference {
                format!("{base} {}", n(count))
            } else {
                format!("{base} {}{}", n(count), pct(count))
            }
        })
        .collect();
    let reference = e.reference.map_or('?', char::from);
    let more = if more > 0 {
        format!("   (+{more} more in column)")
    } else {
        String::new()
    };
    // With effects to show, counts of nothing give way to them.
    let mut counts = alleles;
    for (what, count) in [("del", e.deleted), ("ins", e.inserted), ("clip", clipped)] {
        if count > 0.0 || parts.is_empty() {
            counts.push(format!("{what} {}{}", n(count), pct(count)));
        }
    }
    counts.push(format!("depth {}{more}", n(depth)));
    let head = format!("{here}  ref {reference}   {}", counts.join(" · "));
    with_parts(head, &parts, width)
}

/// The details line for a gene clicked on the track: the gene, then the
/// transcript.
pub fn gene_text(gene: &Gene, t: usize, contigs: &[Contig]) -> String {
    let contig = &contigs[gene.contig];
    let transcript = &gene.transcripts[t];
    let strand = match gene.strand {
        Strand::Forward => "+",
        Strand::Reverse => "−",
        Strand::Unknown => ".",
    };
    let plural = |n: usize, what: &str| {
        if n == 1 || what == "CDS" {
            format!("{n} {what}")
        } else {
            format!("{n} {what}s")
        }
    };
    let mut parts = vec![gene.name.clone()];
    if gene.id != gene.name {
        parts.push(gene.id.clone());
    }
    parts.extend(gene.biotype.clone());
    parts.push(format!(
        "{}:{}-{} ({strand})",
        contig.name,
        grouped(gene.start),
        grouped(gene.end)
    ));
    parts.push(transcript.name.clone());
    let mut shape = plural(transcript.exons.len(), "exon");
    if !transcript.cds.is_empty() {
        shape.push_str(&format!(", {}", plural(transcript.cds.len(), "CDS")));
    }
    parts.push(shape);
    parts.join(" · ")
}

/// What a cell of a transcript on the gene track shows.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum GenePart {
    Coding,
    Exon,
    Intron,
}

/// The gene track: each transcript packed into its row, as blocks for its
/// coding sequence (`█`), lower blocks for the rest of its exons (`▄`) and
/// a line for its introns, marked with its strand every ten columns and
/// ending in an arrowhead at its 3' end; its name on its left when there
/// is room. The last row ends with a count of those that did not fit.
fn draw_genes(
    buf: &mut Buffer,
    area: Rect,
    view: &BamView,
    source: &BamSource,
    pack: Option<&GenePack>,
) {
    let (Some(pack), Some(annotations)) = (pack, source.annotations()) else {
        return;
    };
    if area.height == 0 {
        return;
    }
    let length = source.contigs()[view.contig].length;
    let cols = (area.width as usize).min(view.cols() as usize);
    let style = Style::new().fg(palette::GENE);
    let codons = view
        .loaded
        .as_ref()
        .filter(|_| view.amino && view.per_col == 1)
        .filter(|l| same_annotations(l.annotations.as_ref(), Some(annotations)))
        .map(|l| &l.codons);
    for (r, row) in pack.rows.iter().enumerate().take(area.height as usize) {
        let y = area.y + r as u16;
        for &(g, t) in row {
            let gene = &annotations.genes()[g];
            let transcript = &gene.transcripts[t];
            let touches = |spans: &[(u64, u64)], a: u64, b: u64| {
                let i = spans.partition_point(|&(_, e)| e < a);
                spans.get(i).is_some_and(|&(s, _)| s <= b)
            };
            let parts: Vec<Option<GenePart>> = (0..cols)
                .map(|col| {
                    let (a, b) = view.span_of(col);
                    if a > length || transcript.end < a || transcript.start > b {
                        None
                    } else if touches(&transcript.cds, a, b) {
                        Some(GenePart::Coding)
                    } else if touches(&transcript.exons, a, b) {
                        Some(GenePart::Exon)
                    } else {
                        Some(GenePart::Intron)
                    }
                })
                .collect();
            let first = parts.iter().position(Option::is_some);
            // The strand's mark, and its arrowhead with the 3' end.
            let arrows = match transcript.strand {
                Strand::Forward => Some(('›', '▸', transcript.end)),
                Strand::Reverse => Some(('‹', '◂', transcript.start)),
                Strand::Unknown => None,
            };
            let head = arrows.and_then(|(_, head, end)| {
                let holds = |&col: &usize| {
                    let (a, b) = view.span_of(col);
                    parts[col].is_some() && (a..=b).contains(&end)
                };
                (0..cols).find(holds).map(|col| (col, head))
            });
            let is_head = |col: usize| head.is_some_and(|(c, _)| c == col);
            for (col, part) in parts.iter().enumerate() {
                let Some(part) = *part else {
                    continue;
                };
                // Only amid an exon, so that no narrow one is hidden.
                let amid = |c: usize| parts.get(c) == Some(&Some(part)) && !is_head(c);
                let mark = arrows.map(|(mark, _, _)| mark).filter(|_| {
                    col % 10 == 0
                        && (part == GenePart::Intron || col > 0 && amid(col - 1) && amid(col + 1))
                });
                let (ch, style) = match (part, mark) {
                    (GenePart::Coding, Some(mark)) => (mark, palette::GENE_MARK),
                    (_, Some(mark)) => (mark, style),
                    (GenePart::Coding, None) => ('█', style),
                    (GenePart::Exon, None) => ('▄', style),
                    (GenePart::Intron, None) => ('─', style),
                };
                put(buf, area.x + col as u16, y, ch, style);
            }
            // Its amino acids, at a base a column, from codons read with
            // the annotations attached now.
            if let Some(codons) = codons.and_then(|c| c.get(&(g, t))) {
                for codon in codons {
                    draw_codon(
                        buf,
                        area,
                        view,
                        y,
                        codon.bases,
                        codon.aa,
                        codon.number % 2 == 0,
                    );
                }
            }
            // Over the amino acids too: the end of a codon holds no letter.
            if let Some((col, head)) = head {
                let x = area.x + col as u16;
                if let Some(cell) = buf.cell_mut(Position::new(x, y)) {
                    cell.set_char(head).set_fg(palette::GENE);
                }
            }
            // The name, on the left when there is room.
            let name = match view.all_transcripts {
                true => &transcript.name,
                false => &gene.name,
            };
            let width = name.width();
            if let Some(first) = first.filter(|&f| f > width) {
                let (start, _) = view.span_of(first);
                if start <= transcript.start {
                    buf.set_stringn(
                        area.x + (first - width - 1) as u16,
                        y,
                        name,
                        width,
                        Style::new().fg(palette::GENE_LABEL),
                    );
                }
            }
        }
    }
    // Those packed into rows a short tab has no room for count too.
    let dropped: usize = pack
        .rows
        .iter()
        .skip(area.height as usize)
        .map(Vec::len)
        .sum();
    let hidden = pack.hidden + dropped;
    if hidden > 0 {
        let what = if view.all_transcripts {
            "transcript"
        } else {
            "gene"
        };
        let s = if hidden == 1 { "" } else { "s" };
        let text = format!(" +{} {what}{s}", grouped(hidden as u64));
        let y = area.y + (pack.rows.len() as u16).min(area.height).saturating_sub(1);
        let x = area.right().saturating_sub(text.width() as u16);
        buf.set_stringn(x, y, &text, text.width(), dim());
    }
}

/// The details line: the read under the cursor.
fn draw_details(
    buf: &mut Buffer,
    area: Rect,
    view: &BamView,
    source: &seqpeeq_core::bam::BamSource,
) {
    // Only in the annotations attached now.
    let gene = view.gene_details.as_ref().and_then(|d| {
        let annotations = source.annotations()?;
        if !Arc::ptr_eq(annotations, &d.annotations) {
            return None;
        }
        let gene = annotations.genes().get(d.gene)?;
        (d.transcript < gene.transcripts.len()).then_some((gene, d.transcript))
    });
    if area.height > 0
        && let Some((gene, t)) = gene
    {
        buf.set_stringn(
            area.x,
            area.y,
            gene_text(gene, t, source.contigs()),
            area.width as usize,
            Style::new(),
        );
    } else if area.height > 0 && view.readout {
        let contig = &source.contigs()[view.contig];
        buf.set_stringn(
            area.x,
            area.y,
            readout_fitted(view, contig, area.width as usize),
            area.width as usize,
            Style::new(),
        );
    } else if area.height > 0
        && let Some(read) = view.cursor_read()
    {
        buf.set_stringn(
            area.x,
            area.y,
            details(read, source.contigs(), view.cursor),
            area.width as usize,
            Style::new(),
        );
    }
}

/// The terminal cursor: on the cursor's column, at the row cursor when it
/// is in `reads`, else on the ruler.
fn place_cursor(
    frame: &mut Frame,
    app: &App,
    area: Rect,
    view: &BamView,
    reads: Rect,
    ruler: Rect,
) {
    if matches!(app.mode, Mode::Normal)
        && let Some(col) = view.col_of(view.cursor)
        && (col as u16) < area.width
    {
        let on_screen = view.row >= view.top && view.row - view.top < reads.height as usize;
        let y = if on_screen {
            reads.y + (view.row - view.top) as u16
        } else {
            ruler.y
        };
        if y < area.bottom() {
            frame.set_cursor_position(Position::new(area.x + col as u16, y));
        }
    }
}

/// The tick spacing for the ruler: 1, 2 or 5 times a power of ten, at
/// least `n`.
pub(crate) fn nice(n: u64) -> u64 {
    let mut decade = 1u64;
    loop {
        for step in [1, 2, 5] {
            let tick = decade.saturating_mul(step);
            if tick >= n || tick == u64::MAX {
                return tick;
            }
        }
        decade = decade.saturating_mul(10);
    }
}

fn draw_ruler(buf: &mut Buffer, area: Rect, view: &BamView, length: u64) {
    if area.height == 0 || area.width == 0 {
        return;
    }
    let end = view.end(length);
    let spacing = nice(view.per_col * 10);
    let mut labels = vec![view.left];
    let mut tick = view.left.div_ceil(spacing) * spacing;
    while tick <= end {
        if tick > view.left {
            labels.push(tick);
        }
        tick += spacing;
    }
    let mut free = 0u16;
    for pos in labels {
        let Some(col) = view.col_of(pos) else {
            continue;
        };
        let col = col as u16;
        let text = pos.to_string();
        if col < free || col + text.len() as u16 > area.width {
            continue;
        }
        buf.set_string(area.x + col, area.y, &text, Style::new());
        free = col + text.len() as u16 + 1;
    }
    highlight_stretch(buf, area, view);
    if let Some(col) = view
        .col_of(view.cursor)
        .filter(|&c| (c as u16) < area.width)
        && let Some(cell) = buf.cell_mut(Position::new(area.x + col as u16, area.y))
    {
        cell.set_style(palette::SELECTED);
    }
}

/// Patch the stretch's style onto the columns of `area` it meets.
fn highlight_stretch(buf: &mut Buffer, area: Rect, view: &BamView) {
    let Some((a, b)) = view.stretch() else {
        return;
    };
    if area.height == 0 {
        return;
    }
    for col in 0..area.width {
        let (start, end) = view.span_of(col as usize);
        if start <= b
            && end >= a
            && let Some(cell) = buf.cell_mut(Position::new(area.x + col, area.y))
        {
            cell.set_style(palette::STRETCH);
        }
    }
}

/// The mean depth under each column in view, when the loaded window was
/// read at this zoom and covers the view.
fn window_depths(view: &BamView, length: u64) -> Option<Vec<f32>> {
    let end = view.end(length);
    let w = &view.loaded.as_ref()?.window;
    let serves = w.region.contig == view.contig
        && w.bin == view.per_col
        && w.region.start <= view.left
        && w.region.end >= end;
    serves.then(|| {
        (0..view.width)
            .map(|c| view.span_of(c).0)
            .take_while(|&a| a <= end)
            .map(|a| {
                let i = ((a - w.region.start) / w.bin) as usize;
                w.depth.get(i).copied().unwrap_or(0.0)
            })
            .collect()
    })
}

/// The depth under the cursor, `depth 7` a base a column or `mean depth
/// 7.3` zoomed out; nothing until the reads in view are read.
pub fn depth_text(view: &BamView, length: u64) -> Option<String> {
    let col = view.col_of(view.cursor)?;
    let depth = *window_depths(view, length)?.get(col)?;
    Some(if view.per_col == 1 {
        format!("depth {}", depth.round() as u64)
    } else {
        format!("mean depth {depth:.1}")
    })
}

/// When the reads in view are a sample of them, how big a share, for the
/// status line: `sampled 3.4% of reads`.
pub fn sampled_text(view: &BamView, length: u64) -> Option<String> {
    let window = &reads_loaded(view, length)?.window;
    if !window.sampled() || window.count == 0 {
        return None;
    }
    let kept = window.reads.as_ref()?.len();
    let share = kept as f64 / window.count as f64 * 100.0;
    Some(format!("sampled {} of reads", percent_text(share)))
}

/// A percentage, rounded down so that a part never reads as the whole:
/// whole from 10, to one place below, and `<0.1%` under that.
fn percent_text(share: f64) -> String {
    if share >= 10.0 {
        format!("{}%", share.floor())
    } else if share >= 0.1 {
        format!("{:.1}%", (share * 10.0).floor() / 10.0)
    } else {
        "<0.1%".to_string()
    }
}

/// How far the reads in view differ from the reference, for the status
/// line: `mismatches 0.52%  indels 0.32/kb`. Nothing until the reads in
/// view are read, nor without a reference or MD tags (the status line's
/// `no reference` note says so then).
pub fn variant_summary_text(view: &BamView, length: u64) -> Option<String> {
    let summary = tally_of(view, length)?.summary(view.left, view.end(length))?;
    Some(format!(
        "mismatches {:.2}%  indels {:.2}/kb",
        summary.mismatch_rate * 100.0,
        summary.indels_per_kb
    ))
}

/// The shortest clip counted, for the status line: `clips ≥ 25 bp`, while
/// the reads in view are tallied and `C` has set another than the
/// default, which would only crowd out what follows.
pub fn clip_text(view: &BamView, length: u64) -> Option<String> {
    tally_of(view, length)?;
    (view.min_clip != MIN_CLIP).then(|| format!("clips ≥ {} bp", view.min_clip))
}

/// The mean depth under each column in view: from the window when it was
/// read at this zoom, else from the coverage pass, else from the sketch.
fn column_depths(
    view: &BamView,
    length: u64,
    pass: Option<&Coverage>,
    source: &seqpeeq_core::bam::BamSource,
) -> Vec<f32> {
    let end = view.end(length);
    let cols: Vec<(u64, u64)> = (0..view.width)
        .map(|c| view.span_of(c))
        .take_while(|&(a, _)| a <= end)
        .map(|(a, b)| (a, b.min(length)))
        .collect();
    if let Some(depths) = window_depths(view, length) {
        return depths;
    }
    // A pass still running has zeros past its front; the sketch stands
    // in until it is done.
    let values = match pass.filter(|p| p.done_to >= length) {
        Some(pass) => pass.bins.clone(),
        None => source.sketch(view.contig, crate::bam_view::PASS_BINS as usize),
    };
    cols.iter()
        .map(|&(a, b)| resample(&values, length, a, b))
        .collect()
}

fn draw_reads(buf: &mut Buffer, area: Rect, view: &BamView, length: u64, bases: &HashMap<u64, u8>) {
    if area.height == 0 || area.width == 0 {
        return;
    }
    let dim = Style::new().add_modifier(Modifier::DIM);
    let say = |buf: &mut Buffer, text: &str| {
        buf.set_stringn(area.x, area.y, text, area.width as usize, dim);
    };
    if view.width as u64 * view.per_col >= READS_WIDTH {
        return say(buf, "zoom in to see reads");
    }
    let Some(loaded) = view
        .loaded
        .as_ref()
        .filter(|l| l.asked_reads && l.window.region.contig == view.contig)
    else {
        return;
    };
    let Some(reads) = &loaded.window.reads else {
        return say(buf, "zoom in to see reads");
    };
    // Looked up for each read drawn; a drag can select very many.
    let selected: HashSet<Key> = view.selected.iter().map(ReadId::key).collect();
    let rows = view.packed.rows.len();
    for line in 0..area.height {
        let row = view.top + line as usize;
        let y = area.y + line;
        if row < rows {
            for &i in &view.packed.rows[row] {
                let read = &reads[i];
                let picked = selected.contains(&key(read));
                let line = Rect {
                    y,
                    height: 1,
                    ..area
                };
                draw_read(buf, line, view, length, read, bases, picked);
            }
            if view.per_col > 1 {
                for &i in &view.packed.rows[row] {
                    if let Some(Some(edits)) = loaded.edits.get(i) {
                        let read = &reads[i];
                        let line = Rect {
                            y,
                            height: 1,
                            ..area
                        };
                        tick_read(
                            buf,
                            line,
                            view,
                            length,
                            read,
                            edits,
                            selected.contains(&key(read)),
                        );
                    }
                }
            }
        } else if row == rows && view.packed.not_drawn > 0 {
            let text = format!("+{} reads not drawn", grouped(view.packed.not_drawn as u64));
            buf.set_stringn(area.x, y, text, area.width as usize, dim);
        }
    }
}

/// What [`ReadId`] names a read by, borrowed from the read.
type Key<'a> = (&'a str, u16, usize, u64, u64);

fn key(read: &Read) -> Key<'_> {
    (&read.name, read.flags, read.contig, read.start, read.end)
}

/// `style` for a cell of `read`: dim when it doesn't count or has mapping
/// quality 0, and the selection's colours when `selected`.
fn finish_read(mut style: Style, read: &Read, selected: bool) -> Style {
    if read.mapq == 0 || !read.counts() {
        style = style.add_modifier(Modifier::DIM);
    }
    if selected {
        style = style.patch(palette::SELECTED);
    }
    style
}

/// Colour the cells of zoomed-out `read` on `line` where it differs from
/// the reference: drawn after every bar of the row, so that no neighbour
/// covers them. Cells keep their symbols.
fn tick_read(
    buf: &mut Buffer,
    line: Rect,
    view: &BamView,
    length: u64,
    read: &Read,
    edits: &[(u64, Edit)],
    selected: bool,
) {
    let end = view.end(length);
    let mut cells: BTreeMap<usize, (u32, bool)> = BTreeMap::new();
    for &(pos, edit) in edits {
        if pos < view.left.max(read.start) || pos > end.min(read.end) {
            continue;
        }
        let Some(col) = view.col_of(pos).filter(|&c| (c as u16) < line.width) else {
            continue;
        };
        let cell = cells.entry(col).or_default();
        match edit {
            Edit::Mismatch(_) => cell.0 += 1,
            Edit::Deleted | Edit::Inserted => cell.1 = true,
        }
    }
    for (col, (mismatches, indel)) in cells {
        let style = finish_read(palette::tick(mismatches, indel), read, selected);
        if let Some(cell) = buf.cell_mut(Position::new(line.x + col as u16, line.y)) {
            cell.set_style(style);
        }
    }
}

/// Draw `read` on `line`, one screen row of the reads.
fn draw_read(
    buf: &mut Buffer,
    line: Rect,
    view: &BamView,
    length: u64,
    read: &Read,
    bases: &HashMap<u64, u8>,
    selected: bool,
) {
    let (area, y) = (line, line.y);
    let finish = |style: Style| finish_read(style, read, selected);
    let style = finish(palette::read(read_kind(read)));
    let end = view.end(length);
    let at = |pos: u64| {
        view.col_of(pos)
            .filter(|&c| (c as u16) < area.width && pos <= end)
            .map(|c| area.x + c as u16)
    };
    let reverse = read.reverse();
    if view.per_col > 1 {
        let (from, to) = view.span(read);
        let clip = finish(palette::read(read_kind(read)).patch(palette::CLIP));
        for (a, b) in [(from, read.start.saturating_sub(1)), (read.end + 1, to)] {
            let (a, b) = (a.max(view.left), b.min(end));
            if let (true, Some(first), Some(last)) = (a <= b, at(a), at(b)) {
                for x in first..=last {
                    put(buf, x, y, '─', clip);
                }
            }
        }
        let (a, b) = (read.start.max(view.left), read.end.min(end));
        if a > b {
            return;
        }
        let (Some(first), Some(last)) = (at(a), at(b)) else {
            return;
        };
        for x in first..=last {
            put(buf, x, y, '━', style);
        }
        if !reverse && read.end <= end {
            put(buf, last, y, '▸', style);
        } else if reverse && read.start >= view.left {
            put(buf, first, y, '◂', style);
        }
        return;
    }
    let mut inserted = Vec::new();
    for piece in read.pieces() {
        match piece {
            Piece::Base { pos, base } => {
                let Some(x) = at(pos) else { continue };
                let differs = match (base, bases.get(&pos)) {
                    (Some(b), Some(r)) => !b.eq_ignore_ascii_case(r),
                    _ => false,
                };
                match base.filter(|_| differs) {
                    Some(b) => {
                        let ch = if reverse {
                            b.to_ascii_lowercase()
                        } else {
                            b.to_ascii_uppercase()
                        };
                        put(buf, x, y, ch as char, style.patch(palette::base(b)));
                    }
                    None => put(buf, x, y, if reverse { ',' } else { '.' }, style),
                }
            }
            Piece::Deleted { pos } => {
                if let Some(x) = at(pos) {
                    put(buf, x, y, '*', style);
                }
            }
            Piece::Skipped { start, end: last } => {
                for pos in start.max(view.left)..=last.min(end) {
                    if let Some(x) = at(pos) {
                        put(buf, x, y, '─', style);
                    }
                }
            }
            Piece::Inserted { before, .. } => inserted.push(before),
            Piece::Clipped { pos, base } if !view.hide_clips => {
                if let Some(x) = at(pos) {
                    let faint = style.patch(palette::base(base)).add_modifier(Modifier::DIM);
                    put(buf, x, y, base.to_ascii_lowercase() as char, faint);
                }
            }
            Piece::Clipped { .. } => {}
        }
    }
    for before in inserted {
        if let Some(x) = at(before)
            && let Some(cell) = buf.cell_mut(Position::new(x, y))
        {
            cell.set_style(palette::INSERTION);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::app::App;
    use crate::app::bam::tests::{id, with_bam};
    use crate::palette;
    use crate::ui::tests::{render, rows, settle};
    use ratatui::layout::Size;
    use ratatui::style::Color;
    use seqpeeq_core::bam::testing::{bam_from_sam, ref_bases};
    use seqpeeq_core::bam::{RefSlice, Signal, SignalKind};
    use seqpeeq_core::{BamCmd, Command, Session};
    use tempfile::TempDir;

    /// Tell `app` the screen is `width` by `height` and let it catch up.
    /// SAM for reads of 50 `A`s on `c` (a reference of `A`s as far as the
    /// MD tags say): each entry is a read's start, the positions where it
    /// reads `C`, and a position it deletes.
    fn variant_sam(reads: &[(u64, &[u64], Option<u64>)]) -> String {
        let mut sam = HEAD.to_string();
        for (i, &(start, mismatches, deleted)) in reads.iter().enumerate() {
            let mut seq = Vec::new();
            let (mut cigar, mut md, mut run, mut matched) = (String::new(), String::new(), 0, 0);
            let mut pos = start;
            while seq.len() < 50 {
                if Some(pos) == deleted {
                    cigar.push_str(&format!("{matched}M1D"));
                    md.push_str(&format!("{run}^A"));
                    (run, matched) = (0, 0);
                } else if mismatches.contains(&pos) {
                    seq.push(b'C');
                    md.push_str(&format!("{run}A"));
                    run = 0;
                    matched += 1;
                } else {
                    seq.push(b'A');
                    run += 1;
                    matched += 1;
                }
                pos += 1;
            }
            cigar.push_str(&format!("{matched}M"));
            md.push_str(&run.to_string());
            let seq = String::from_utf8(seq).unwrap();
            sam.push_str(&format!(
                "v{i}\t0\tc\t{start}\t60\t{cigar}\t*\t0\t0\t{seq}\t*\tMD:Z:{md}\n"
            ));
        }
        sam
    }

    /// Show `per_col` bases a column from `left`, cursor there.
    fn zoomed_at(app: &mut App, left: u64, per_col: u64) {
        let id = id(app);
        let view = app.bams.get_mut(&id).unwrap();
        view.per_col = per_col;
        view.left = left;
        view.cursor = left;
        view.repack();
        settle(app);
    }

    /// The BAM tab's layout on an 80 x 14 screen.
    fn layout_of(app: &App) -> BamLayout {
        let screen = Rect::new(0, 0, app.screen.width, app.screen.height);
        let body = crate::ui::regions(app, screen).body;
        let (_, doc, view) = app.bam().unwrap();
        bam_layout_of(body, view, doc.source())
    }

    #[test]
    fn palette_variant_buckets() {
        let fg = |fraction: f32, indel: bool| {
            palette::variant(&Signal {
                pos: 1,
                fraction,
                kind: if indel {
                    SignalKind::Indel
                } else {
                    SignalKind::Snp
                },
            })
            .fg
        };
        let c = |i| Some(Color::Indexed(i));
        assert_eq!((fg(0.15, false), fg(0.349, false)), (c(226), c(226)));
        assert_eq!(fg(0.35, false), c(214));
        assert_eq!(fg(0.65, false), c(202));
        assert_eq!((fg(0.9, false), fg(1.0, false)), (c(160), c(160)));
        assert_eq!(fg(0.15, true), c(183));
        assert_eq!(fg(0.65, true), c(129));
        let clip = |fraction: f32| {
            palette::variant(&Signal {
                pos: 1,
                fraction,
                kind: SignalKind::Clip,
            })
            .fg
        };
        assert_eq!((clip(0.15), clip(0.649)), (c(80), c(80)));
        assert_eq!((clip(0.65), clip(1.0)), (c(37), c(37)));
    }

    #[test]
    fn coverage_is_coloured_by_allele_fraction() {
        let entries: Vec<(u64, Vec<u64>, Option<u64>)> = (0..10)
            .map(|i| {
                let mut at = vec![10];
                if i < 5 {
                    at.push(20);
                }
                if i < 2 {
                    at.push(30);
                }
                (1, at, (i < 4).then_some(40))
            })
            .collect();
        let entries: Vec<_> = entries
            .iter()
            .map(|(s, at, d)| (*s, at.as_slice(), *d))
            .collect();
        let (mut app, _dir) = with_sam(&variant_sam(&entries));
        zoomed_at(&mut app, 1, 2);
        let terminal = render(&app, 80, 14);
        let buffer = terminal.backend().buffer();
        let y = layout_of(&app).coverage.y;
        let fg = |col: u16| buffer[(col, y)].fg;
        assert_eq!(fg(4), Color::Indexed(160), "position 10, every read");
        assert_eq!(fg(9), Color::Indexed(214), "position 20, half");
        assert_eq!(fg(14), palette::DEPTH.fg.unwrap(), "position 30, 2 reads");
        assert_eq!(fg(19), Color::Indexed(183), "position 40, 40% deleted");
        assert_eq!(fg(2), palette::DEPTH.fg.unwrap(), "no variant");
    }

    #[test]
    fn palette_tick_steps() {
        let fg = |n, indel| palette::tick(n, indel).fg;
        let c = |i| Some(Color::Indexed(i));
        assert_eq!(fg(1, false), c(180));
        assert_eq!((fg(2, false), fg(4, false)), (c(137), c(137)));
        assert_eq!(fg(5, false), c(94));
        assert_eq!((fg(0, true), fg(3, true)), (c(135), c(135)));
    }

    /// The cells of the first row of reads, on an 80 x 14 screen.
    fn first_read_row(app: &App) -> Vec<ratatui::buffer::Cell> {
        let terminal = render(app, 80, 14);
        let buffer = terminal.backend().buffer();
        let y = layout_of(app).reads.y;
        (0..80).map(|x| buffer[(x, y)].clone()).collect()
    }

    #[test]
    fn zoomed_out_reads_are_ticked() {
        let at: Vec<u64> = [3, 25].into_iter().chain(41..47).collect();
        let (mut app, _dir) = with_sam(&variant_sam(&[(1, &at, None)]));
        zoomed_at(&mut app, 1, 10);
        let row = first_read_row(&app);
        assert_eq!(row[0].fg, Color::Indexed(180), "one mismatch");
        assert_eq!(row[1].fg, Color::Reset, "none");
        assert_eq!(row[2].fg, Color::Indexed(180), "one mismatch");
        assert_eq!(row[4].fg, Color::Indexed(94), "six mismatches");
        assert_eq!(row[4].symbol(), "▸", "the arrowhead keeps its shape");
    }

    #[test]
    fn a_tick_survives_a_plain_neighbour_in_its_cell() {
        let (mut app, _dir) = with_sam(&variant_sam(&[(1, &[48], None), (41, &[], None)]));
        zoomed_at(&mut app, 1, 10);
        // Packing keeps reads a column apart; force the plain read into
        // the same row, drawn after the ticked one, over its last cell.
        let view = app.bams.get_mut(&id(&app)).unwrap();
        let reads = view.reads();
        let ticked = reads.iter().position(|r| r.start == 1).unwrap();
        let plain = reads.iter().position(|r| r.start == 41).unwrap();
        view.packed.rows = vec![vec![ticked, plain]];
        assert_eq!(first_read_row(&app)[4].fg, Color::Indexed(180));
    }

    #[test]
    fn ticks_keep_dim_and_selection() {
        let sam = variant_sam(&[(1, &[3], None)]).replace("\tc\t1\t60\t", "\tc\t1\t0\t");
        let (mut app, _dir) = with_sam(&sam);
        zoomed_at(&mut app, 1, 10);
        let cell = &first_read_row(&app)[0];
        assert_eq!(cell.fg, Color::Indexed(180));
        assert!(cell.modifier.contains(Modifier::DIM), "MAPQ 0 stays dim");

        let (mut app, _dir) = with_sam(&variant_sam(&[(1, &[3], None)]));
        zoomed_at(&mut app, 1, 10);
        let view = app.bams.get_mut(&id(&app)).unwrap();
        view.selected = vec![ReadId::of(&view.reads()[0])];
        assert_eq!(first_read_row(&app)[0].bg, palette::SELECTED.bg.unwrap());
    }

    #[test]
    fn the_status_line_gives_mismatch_and_indel_rates() {
        let entries: Vec<(u64, &[u64], Option<u64>)> = (0..10)
            .map(|i| match i {
                0 => (1, &[3, 7, 9][..], None),
                1 => (1, &[12, 30][..], Some(40)),
                _ => (1, &[][..], None),
            })
            .collect();
        let (mut app, _dir) = with_sam(&variant_sam(&entries));
        zoomed_at(&mut app, 1, 2);
        let want = "mismatches 1.00%  indels 2.00/kb";
        let view = app.bams.get(&id(&app)).unwrap();
        assert_eq!(variant_summary_text(view, 1000).as_deref(), Some(want));
        let screen = rows(&render(&app, 80, 14));
        assert!(screen[12].contains(want), "{}", screen[12]);
    }

    #[test]
    fn zoomed_out_without_a_reference_the_status_line_says_so() {
        let sam = format!("{HEAD}a\t0\tc\t1\t60\t5M\t*\t0\t0\tACGTA\t*\n");
        let (mut app, _dir) = with_sam(&sam);
        zoomed_at(&mut app, 1, 2);
        let view = app.bams.get(&id(&app)).unwrap();
        assert_eq!(variant_summary_text(view, 1000), None);
        let screen = rows(&render(&app, 80, 14));
        assert!(
            screen[12].ends_with("no reference (bam ref FILE)"),
            "{screen:#?}"
        );
        assert!(!screen[12].contains("mismatches"), "{}", screen[12]);
    }

    #[test]
    fn no_summary_before_reads_load() {
        let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:big\tLN:1000000\n\
                   a\t0\tbig\t1\t60\t10M\t*\t0\t0\t*\t*\n";
        let (app, _dir) = with_sam(sam);
        let view = app.bams.get(&id(&app)).unwrap();
        assert_eq!(variant_summary_text(view, 1_000_000), None);
    }

    /// Thirty reads at 1: `c_at_20` of them read C at 20 and `c_at_15` at 15.
    fn readout_app(c_at_20: usize, c_at_15: usize) -> (App, TempDir) {
        let at: Vec<Vec<u64>> = (0..30)
            .map(|i| {
                let mut at = Vec::new();
                if i < c_at_15 {
                    at.push(15);
                }
                if i < c_at_20 {
                    at.push(20);
                }
                at
            })
            .collect();
        let entries: Vec<_> = at.iter().map(|a| (1, a.as_slice(), None)).collect();
        with_sam(&variant_sam(&entries))
    }

    /// The readout for the current BAM with the cursor at `cursor`.
    fn readout_at(app: &mut App, cursor: u64) -> String {
        let id = id(app);
        let view = app.bams.get_mut(&id).unwrap();
        view.cursor = cursor;
        view.readout = true;
        let (_, doc, view) = app.bam().unwrap();
        readout_text(view, &doc.source().contigs()[view.contig])
    }

    #[test]
    fn readout_text_for_the_strongest_position() {
        let (mut app, _dir) = readout_app(29, 0);
        zoomed_at(&mut app, 1, 10);
        assert_eq!(
            readout_at(&mut app, 11),
            "c:20  ref A   C 29 (97%) · A 1 · del 0 · ins 0 · clip 0 · depth 30"
        );
        let screen = rows(&render(&app, 80, 14));
        assert!(screen[11].starts_with("c:20  ref A"), "{screen:#?}");
    }

    /// 30 reads of `A` from 1, the first `clipped` aligned over 1-20 and
    /// soft-clipped by 30 after, the rest aligned over 1-50.
    fn clip_app(clipped: usize) -> (App, TempDir) {
        let mut sam = HEAD.to_string();
        let seq = "A".repeat(50);
        for i in 0..30 {
            let (cigar, md) = if i < clipped {
                ("20M30S", "20")
            } else {
                ("50M", "50")
            };
            sam.push_str(&format!(
                "k{i}\t0\tc\t1\t60\t{cigar}\t*\t0\t0\t{seq}\t*\tMD:Z:{md}\n"
            ));
        }
        with_sam(&sam)
    }

    #[test]
    fn readout_counts_clipped_reads() {
        let (mut app, _dir) = clip_app(10);
        zoomed_at(&mut app, 1, 1);
        assert_eq!(
            readout_at(&mut app, 20),
            "c:20  ref A   A 30 · del 0 · ins 0 · clip 10 (33%) · depth 30"
        );
        let id = id(&app);
        app.bams.get_mut(&id).unwrap().min_clip = 31;
        let text = readout_at(&mut app, 20);
        assert!(text.contains(" · clip 0 · depth 30"), "{text}");
    }

    #[test]
    fn a_clip_pile_up_colours_its_coverage_column_teal() {
        let colours = |clipped: usize, min_clip: u32| {
            let (mut app, _dir) = clip_app(clipped);
            zoomed_at(&mut app, 1, 1);
            let id = id(&app);
            app.bams.get_mut(&id).unwrap().min_clip = min_clip;
            let terminal = render(&app, 80, 14);
            let buffer = terminal.backend().buffer();
            let y = layout_of(&app).coverage.y + layout_of(&app).coverage.height - 1;
            (buffer[(18, y)].fg, buffer[(19, y)].fg)
        };
        let depth = palette::DEPTH.fg.unwrap();
        assert_eq!(colours(10, 10), (depth, Color::Indexed(80)), "10 of 30");
        assert_eq!(colours(25, 10), (depth, Color::Indexed(37)), "25 of 30");
        assert_eq!(colours(25, 31), (depth, depth), "the clips are 30 long");
    }

    #[test]
    fn the_status_line_gives_a_minimum_clip_other_than_the_default() {
        let (mut app, _dir) = clip_app(10);
        zoomed_at(&mut app, 1, 1);
        let status = |app: &App| rows(&render(app, 160, 14))[12].trim_end().to_string();
        assert!(!status(&app).contains("clips"), "{}", status(&app));
        let id = id(&app);
        app.bams.get_mut(&id).unwrap().min_clip = 25;
        assert!(
            status(&app).ends_with("·  clips ≥ 25 bp"),
            "{}",
            status(&app)
        );
        let view = app.bams.get_mut(&id).unwrap();
        assert_eq!(clip_text(view, 1000).as_deref(), Some("clips ≥ 25 bp"));
        view.loaded = None;
        assert_eq!(clip_text(view, 1000), None);
    }

    #[test]
    fn readout_counts_other_positions_in_the_column() {
        let (mut app, _dir) = readout_app(29, 10);
        zoomed_at(&mut app, 1, 10);
        let text = readout_at(&mut app, 11);
        assert!(text.starts_with("c:20  "), "{text}");
        assert!(text.ends_with("depth 30   (+1 more in column)"), "{text}");
    }

    /// Make the loaded window a sample, each read standing for `weight` of
    /// it reads, and tally it again.
    fn weighted_by(app: &mut App, weight: impl Fn(&Read) -> f32) {
        let id = id(app);
        let loaded = app.bams.get_mut(&id).unwrap().loaded.as_mut().unwrap();
        let window = &mut loaded.window;
        let reads = window.reads.as_ref().unwrap();
        let weights: Vec<f32> = reads.iter().map(&weight).collect();
        window.count = weights.iter().sum::<f32>() as usize;
        let slice = loaded.reference.as_deref().map(|bases| RefSlice {
            start: window.region.start,
            bases,
        });
        let (tally, _) = Tally::with_edits(
            reads,
            Some(&weights),
            slice,
            window.region.start,
            window.region.end,
        );
        window.weights = Some(weights);
        loaded.tally = tally;
    }

    #[test]
    fn a_sampled_readout_estimates_every_read() {
        // 29 reads read C at 20 and one A; the A read stands for 31.
        let a_weighs_31 = |r: &Read| {
            if r.seq[(20 - r.start) as usize] == b'C' {
                1.0
            } else {
                31.0
            }
        };
        let expected = "c:20  ref A   A ~31 · C ~29 (48%) · del 0 · ins 0 · clip 0 · depth ~60";
        let (mut app, _dir) = readout_app(29, 0);
        base_level_at(&mut app, 1);
        weighted_by(&mut app, a_weighs_31);
        assert_eq!(readout_at(&mut app, 20), expected);

        let (mut app, _dir) = readout_app(29, 0);
        zoomed_at(&mut app, 1, 10);
        weighted_by(&mut app, a_weighs_31);
        assert_eq!(readout_at(&mut app, 11), expected);
    }

    #[test]
    fn readout_at_base_level_is_the_cursor() {
        let (mut app, _dir) = readout_app(29, 0);
        base_level_at(&mut app, 1);
        let text = readout_at(&mut app, 5);
        assert!(text.starts_with("c:5  ref A   A 30 · del 0"), "{text}");
    }

    #[test]
    fn readout_counts_n_reads_apart_from_the_reference() {
        let mut sam = HEAD.to_string();
        for i in 0..10 {
            let (seq, md) = if i < 4 {
                (format!("AAAAN{}", "A".repeat(45)), "4A45")
            } else {
                ("A".repeat(50), "50")
            };
            sam.push_str(&format!(
                "n{i}\t0\tc\t1\t60\t50M\t*\t0\t0\t{seq}\t*\tMD:Z:{md}\n"
            ));
        }
        let (mut app, _dir) = with_sam(&sam);
        base_level_at(&mut app, 1);
        assert_eq!(
            readout_at(&mut app, 5),
            "c:5  ref A   A 6 · N 4 (40%) · del 0 · ins 0 · clip 0 · depth 10"
        );
    }

    #[test]
    fn without_reads_loaded_the_status_line_does_not_say_no_reference() {
        let (mut app, _dir) = readout_app(10, 0);
        zoomed_at(&mut app, 1, 2);
        let screen = rows(&render(&app, 80, 14));
        assert!(!screen[12].contains("no reference"), "{}", screen[12]);
        let view = app.bams.get_mut(&id(&app)).unwrap();
        view.loaded = None;
        view.repack();
        let screen = rows(&render(&app, 80, 14));
        assert!(!screen[12].contains("no reference"), "{}", screen[12]);
    }

    #[test]
    fn readout_without_counts_says_why() {
        let sam = format!("{HEAD}a\t0\tc\t1\t60\t5M\t*\t0\t0\tACGTA\t*\n");
        let (mut app, _dir) = with_sam(&sam);
        zoomed_at(&mut app, 1, 10);
        assert_eq!(
            readout_at(&mut app, 1),
            "allele counts need a reference or MD tags (bam ref FILE)"
        );

        let (mut app, _dir) = readout_app(29, 0);
        zoomed_at(&mut app, 1, 10);
        assert_eq!(readout_at(&mut app, 5_000), "c:5,000  no reads here");
        app.bams.get_mut(&id(&app)).unwrap().loaded = None;
        assert_eq!(
            readout_at(&mut app, 11),
            "allele counts appear once the reads are read"
        );
    }

    #[test]
    fn zoomed_out_past_reads_the_old_tally_is_not_drawn() {
        let entry: (u64, &[u64], Option<u64>) = (1, &[10], None);
        let sam = variant_sam(&[entry; 10]).replace("SN:c\tLN:1000", "SN:c\tLN:100000000");
        let (mut app, _dir) = with_sam(&sam);
        zoomed_at(&mut app, 1, 2);
        let view = app.bams.get(&id(&app)).unwrap();
        assert!(variant_summary_text(view, 100_000_000).is_some());
        // The whole contig: no window is read, so the reads' window stays.
        let whole = *crate::bam_view::zoom_levels(100_000_000, 80)
            .last()
            .unwrap();
        zoomed_at(&mut app, 1, whole);
        let view = app.bams.get(&id(&app)).unwrap();
        assert!(view.loaded.as_ref().is_some_and(|l| l.tally.is_some()));
        assert_eq!(variant_summary_text(view, 100_000_000), None);
        let timer = std::time::Instant::now();
        let terminal = render(&app, 80, 14);
        assert!(timer.elapsed().as_millis() < 200, "{:?}", timer.elapsed());
        let y = layout_of(&app).coverage.y;
        let buffer = terminal.backend().buffer();
        assert_eq!(buffer[(0, y)].fg, palette::DEPTH.fg.unwrap());
    }

    fn sized(app: &mut App, width: u16, height: u16) {
        app.resize(Size::new(width, height));
        settle(app);
        // A long "opened …" would wrap and push the rows up.
        app.status.clear();
    }

    /// Show base level from `pos` on the current contig, cursor there.
    fn base_level_at(app: &mut App, pos: u64) {
        let id = id(app);
        let view = app.bams.get_mut(&id).unwrap();
        view.per_col = 1;
        view.left = pos;
        view.cursor = pos;
        view.repack();
        settle(app);
    }

    /// The fixture at base level from `pos` on c1, on an 80 x 14 screen.
    fn bam_at(pos: u64, with_ref: bool) -> (App, TempDir) {
        let (mut app, dir) = with_bam();
        if with_ref {
            app.enqueue(Command::Bam(BamCmd::Ref {
                file: dir.path().join("ref.fa"),
            }));
        }
        sized(&mut app, 80, 14);
        base_level_at(&mut app, pos);
        (app, dir)
    }

    /// An app showing a BAM made from `sam`, on an 80 x 14 screen.
    fn with_sam(sam: &str) -> (App, TempDir) {
        let dir = tempfile::tempdir().unwrap();
        let bam = bam_from_sam(dir.path(), "t.bam", sam);
        let mut app = App::new(Session::new(None));
        app.enqueue(Command::Open {
            path: bam,
            kind: None,
        });
        settle(&mut app);
        sized(&mut app, 80, 14);
        (app, dir)
    }

    const HEAD: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:1000\n";

    #[test]
    fn bam_base_level() {
        let (app, _dir) = bam_at(101, true);
        let terminal = render(&app, 80, 14);
        insta::assert_snapshot!(terminal.backend());
        let screen = rows(&terminal);
        assert!(
            screen[1].starts_with("c1  1,000 bp  7 reads  "),
            "{}",
            screen[1]
        );
        assert!(screen[2].starts_with("101"), "{}", screen[2]);
        assert_eq!(screen[3], ref_bases("c1", 101, 180));
        let y = layout_of(&app).reads.y as usize;
        assert!(screen[y].starts_with(".........G........"), "{}", screen[y]);
        assert!(
            screen[y + 1].contains("..........*****.........."),
            "{}",
            screen[y + 1]
        );
        assert!(
            screen[11].starts_with("r1 · c1:101-150 (+)"),
            "{}",
            screen[11]
        );
        assert!(screen[12].starts_with("c1:101"), "{}", screen[12]);
    }

    #[test]
    fn bam_zoomed_out_bars_and_hidden_reads() {
        let (mut app, _dir) = with_bam();
        sized(&mut app, 80, 12);
        let terminal = render(&app, 80, 12);
        insta::assert_snapshot!(terminal.backend());
        let screen = rows(&terminal);
        assert!(screen.iter().any(|r| r.contains("━━▸")), "{screen:#?}");
        assert!(screen.iter().any(|r| r.contains("◂━━")), "{screen:#?}");

        let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:big\tLN:1000000\n\
                   a\t0\tbig\t1\t60\t10M\t*\t0\t0\t*\t*\n";
        let (app, _dir) = with_sam(sam);
        let screen = rows(&render(&app, 80, 14));
        assert!(
            screen.iter().any(|r| r.contains("zoom in to see reads")),
            "{screen:#?}"
        );
    }

    #[test]
    fn insertions_and_mapq_0_are_styled() {
        let sam = format!(
            "{HEAD}i\t0\tc\t1\t60\t3M2I3M\t*\t0\t0\tACGTTACG\t*\n\
             z\t0\tc\t1\t0\t8M\t*\t0\t0\tACGTACGT\t*\n"
        );
        let (mut app, _dir) = with_sam(&sam);
        base_level_at(&mut app, 1);
        let terminal = render(&app, 80, 14);
        let buffer = terminal.backend().buffer();
        // i on the first row of reads, z on the second.
        let y = layout_of(&app).reads.y;
        assert_eq!(buffer[(3, y)].bg, palette::INSERTION.bg.unwrap());
        assert_ne!(buffer[(2, y)].bg, palette::INSERTION.bg.unwrap());
        assert!(
            buffer[(0, y + 1)]
                .modifier
                .contains(ratatui::style::Modifier::DIM)
        );
        assert!(
            !buffer[(0, y)]
                .modifier
                .contains(ratatui::style::Modifier::DIM)
        );
    }

    /// The cells of the screen row holding `mark`, with their symbols.
    fn row_with<'a>(buffer: &'a Buffer, mark: &str) -> Vec<&'a ratatui::buffer::Cell> {
        let area = buffer.area;
        (area.y..area.y + area.height)
            .map(|y| {
                (area.x..area.x + area.width)
                    .map(|x| &buffer[(x, y)])
                    .collect::<Vec<_>>()
            })
            .find(|row| row.iter().any(|c| c.symbol() == mark))
            .unwrap_or_else(|| panic!("no row holds {mark}"))
    }

    #[test]
    fn zoomed_out_reads_show_their_clips_until_hidden() {
        let sam = format!("{HEAD}k\t0\tc\t101\t60\t20S40M20S\t*\t0\t0\t*\t*\n");
        let (mut app, _dir) = with_sam(&sam);
        let id = id(&app);
        let view = app.bams.get_mut(&id).unwrap();
        view.per_col = 2;
        view.left = 1;
        view.repack();
        settle(&mut app);
        let terminal = render(&app, 80, 14);
        let row = row_with(terminal.backend().buffer(), "━");
        let text: String = row.iter().map(|c| c.symbol()).collect();
        let clip: Vec<_> = row.iter().filter(|c| c.symbol() == "─").collect();
        assert_eq!(clip.len(), 20, "10 columns of clip at each end: {text}");
        assert!(clip.iter().all(|c| c.fg == palette::CLIP.fg.unwrap()));
        assert!(text.contains("─━") && text.contains("━▸─"), "{text}");

        app.bams.get_mut(&id).unwrap().hide_clips = true;
        app.bams.get_mut(&id).unwrap().repack();
        let terminal = render(&app, 80, 14);
        let row = row_with(terminal.backend().buffer(), "━");
        assert!(!row.iter().any(|c| c.symbol() == "─"), "S hides them");
    }

    #[test]
    fn clipped_bases_are_coloured_by_base() {
        let sam = format!("{HEAD}k\t0\tc\t11\t60\t3S5M\t*\t0\t0\tACGAAAAA\t*\n");
        let (mut app, _dir) = with_sam(&sam);
        base_level_at(&mut app, 1);
        let terminal = render(&app, 80, 14);
        let row = row_with(terminal.backend().buffer(), "g");
        for (letter, base) in [("a", b'A'), ("c", b'C'), ("g", b'G')] {
            let cell = row.iter().find(|c| c.symbol() == letter).unwrap();
            assert_eq!(cell.fg, palette::base(base).fg.unwrap(), "{letter}");
            assert!(
                cell.modifier.contains(Modifier::DIM),
                "{letter} stays faint"
            );
        }
    }

    #[test]
    fn rows_past_the_limit_are_counted() {
        let mut sam = HEAD.to_string();
        for i in 0..1005 {
            sam.push_str(&format!("r{i}\t0\tc\t1\t60\t5M\t*\t0\t0\t*\t*\n"));
        }
        let (mut app, _dir) = with_sam(&sam);
        base_level_at(&mut app, 1);
        let id = id(&app);
        let view = app.bams.get_mut(&id).unwrap();
        assert_eq!((view.packed.rows.len(), view.packed.not_drawn), (1000, 5));
        view.top = 1000 + 1 - view.height;
        let screen = rows(&render(&app, 80, 14));
        assert_eq!(screen[10], "+5 reads not drawn");
    }

    #[test]
    fn mismatches_come_from_md_without_a_reference() {
        let (app, _dir) = bam_at(101, false);
        let screen = rows(&render(&app, 80, 14));
        let y = layout_of(&app).reads.y as usize;
        assert!(screen[y].starts_with(".........G"), "{}", screen[y]);
        assert!(!screen[12].contains("no reference"), "{}", screen[12]);

        let sam = format!("{HEAD}a\t0\tc\t11\t60\t5M\t*\t0\t0\tACGTA\t*\n");
        let (mut app, _dir) = with_sam(&sam);
        base_level_at(&mut app, 1);
        let screen = rows(&render(&app, 80, 14));
        assert!(
            screen[12].contains("no reference (bam ref FILE)"),
            "{}",
            screen[12]
        );
    }

    #[test]
    fn seq_star_reads_and_tiny_terminals_do_not_panic() {
        let (mut app, _dir) = bam_at(701, true);
        let id = id(&app);
        let view = app.bams.get_mut(&id).unwrap();
        view.show_filtered = true;
        view.repack();
        let screen = rows(&render(&app, 80, 14));
        let y = layout_of(&app).reads.y as usize;
        assert_eq!(
            screen[y + 1],
            format!("{:10}{}", "", ".".repeat(40)),
            "r4 has no SEQ"
        );
        for (w, h) in [(20, 5), (1, 1), (80, 3), (0, 0)] {
            sized(&mut app, w, h);
            render(&app, w, h);
        }
    }

    #[test]
    fn small_areas_drop_the_details_before_the_reads() {
        let view = crate::bam_view::BamView::new(0, 1000, 80);
        let layout = bam_layout(Rect::new(0, 0, 80, 3), &view, Tracks::default());
        assert!(layout.reads.height >= 1);
        assert_eq!(layout.details.height, 0);
        let layout = bam_layout(Rect::new(0, 0, 80, 10), &view, Tracks::default());
        assert_eq!(
            [
                layout.strip,
                layout.ruler,
                layout.reference,
                layout.coverage,
                layout.details
            ]
            .map(|r| r.height),
            [1, 1, 0, 4, 1],
            "no reference row when zoomed out"
        );
        assert_eq!(layout.reads.height, 3);
    }

    #[test]
    fn the_coverage_track_gives_up_its_extra_rows_first() {
        let view = crate::bam_view::BamView::new(0, 1000, 80);
        let heights = |h: u16| {
            let l = bam_layout(Rect::new(0, 0, 80, h), &view, Tracks::default());
            [l.strip, l.ruler, l.coverage, l.reads, l.details].map(|r| r.height)
        };
        assert_eq!(heights(40), [1, 1, 4, 33, 1]);
        assert_eq!(heights(8), [1, 1, 4, 1, 1]);
        assert_eq!(heights(6), [1, 1, 2, 1, 1]);
        assert_eq!(heights(5), [1, 1, 1, 1, 1]);
        assert_eq!(heights(4), [1, 1, 1, 1, 0]);
    }

    #[test]
    fn the_track_sits_under_the_reference() {
        let mut view = crate::bam_view::BamView::new(0, 1000, 80);
        view.per_col = 1;
        let genes = Tracks {
            genes: 2,
            frames: 0,
        };
        let l = bam_layout(Rect::new(0, 0, 80, 20), &view, genes);
        assert_eq!((l.reference.y, l.genes.y, l.genes.height), (2, 3, 2));
        assert_eq!((l.frames.height, l.coverage.y), (0, 5));
        let frames = Tracks {
            genes: 0,
            frames: 3,
        };
        let l = bam_layout(Rect::new(0, 0, 80, 20), &view, frames);
        assert_eq!((l.frames.y, l.frames.height, l.coverage.y), (3, 3, 6));
    }

    #[test]
    fn a_short_tab_drops_gene_rows_before_reads() {
        let mut view = crate::bam_view::BamView::new(0, 1000, 80);
        view.per_col = 1;
        let tracks = Tracks {
            genes: 3,
            frames: 0,
        };
        let heights = |h: u16| {
            let l = bam_layout(Rect::new(0, 0, 80, h), &view, tracks);
            [
                l.strip,
                l.ruler,
                l.reference,
                l.genes,
                l.coverage,
                l.reads,
                l.details,
            ]
            .map(|r| r.height)
        };
        assert_eq!(heights(20), [1, 1, 1, 3, 4, 9, 1]);
        assert_eq!(heights(12), [1, 1, 1, 3, 4, 1, 1]);
        assert_eq!(heights(11), [1, 1, 1, 3, 3, 1, 1]);
        assert_eq!(heights(9), [1, 1, 1, 3, 1, 1, 1]);
        assert_eq!(heights(8), [1, 1, 1, 2, 1, 1, 1]);
        assert_eq!(heights(7), [1, 1, 1, 1, 1, 1, 1]);
        assert_eq!(heights(6), [1, 1, 1, 1, 1, 1, 0]);
        assert_eq!(heights(5), [1, 1, 1, 0, 1, 1, 0]);
        assert_eq!(heights(4), [1, 1, 0, 0, 1, 1, 0]);
    }

    #[test]
    fn a_stack_shares_its_gene_rows() {
        let area = Rect::new(0, 0, 80, 30);
        let tracks = Tracks {
            genes: 2,
            frames: 0,
        };
        let l = stack_layout(area, true, tracks, &[5, 5]);
        assert_eq!((l.reference.y, l.genes.y, l.genes.height), (2, 3, 2));
        assert_eq!(l.members[0].name.y, 5);
        assert_eq!(l.member(1).genes, l.genes);
        assert_fits(&l, area);
    }

    /// A GFF3 over the fixture's c1: ABC forward with an intron, two
    /// transcripts (the second with no coding part), and XYZ reverse.
    const GENES: &str = "\
c1\t.\tgene\t101\t400\t.\t+\t.\tID=gene:G1;Name=ABC;biotype=protein_coding
c1\t.\tmRNA\t101\t400\t.\t+\t.\tID=T1;Parent=gene:G1;Name=ABC-201;tag=Ensembl_canonical
c1\t.\texon\t101\t130\t.\t+\t.\tParent=T1
c1\t.\texon\t161\t400\t.\t+\t.\tParent=T1
c1\t.\tCDS\t111\t130\t.\t+\t0\tParent=T1
c1\t.\tCDS\t161\t390\t.\t+\t1\tParent=T1
c1\t.\tmRNA\t101\t200\t.\t+\t.\tID=T2;Parent=gene:G1;Name=ABC-202
c1\t.\texon\t101\t200\t.\t+\t.\tParent=T2
c1\t.\tgene\t140\t175\t.\t-\t.\tID=gene:G2;Name=XYZ
c1\t.\tmRNA\t140\t175\t.\t-\t.\tID=T3;Parent=gene:G2;Name=XYZ-201
c1\t.\texon\t140\t175\t.\t-\t.\tParent=T3
c1\t.\tCDS\t143\t172\t.\t-\t0\tParent=T3
";

    /// The fixture at base level from `pos` on c1 with `GENES` (and the
    /// reference), on an 80 x 16 screen.
    fn genes_at(pos: u64, text: &str) -> (App, TempDir) {
        let (mut app, dir) = bam_at(pos, true);
        crate::app::bam::tests::annotate(&mut app, dir.path(), "genes.gff3", text);
        settle(&mut app);
        sized(&mut app, 80, 16);
        base_level_at(&mut app, pos);
        (app, dir)
    }

    #[test]
    fn gene_track_collapsed() {
        let (app, _dir) = genes_at(101, GENES);
        let terminal = render(&app, 80, 16);
        insta::assert_snapshot!(terminal.backend());
        let l = layout_of(&app);
        assert_eq!(l.genes.height, 2);
        let screen = rows(&terminal);
        let abc = &screen[l.genes.y as usize];
        // 101-110 UTR, 111-130 CDS, then the intron to 160.
        assert!(
            abc.starts_with("▄▄▄▄▄▄▄▄▄▄██████████›█████████›──"),
            "{abc}"
        );
        assert!(abc.contains('›'), "{abc}");
        let xyz = &screen[l.genes.y as usize + 1];
        assert!(xyz.contains("XYZ "), "{xyz}");
    }

    #[test]
    fn gene_track_expanded() {
        let (mut app, _dir) = genes_at(101, GENES);
        let id = id(&app);
        app.bams.get_mut(&id).unwrap().all_transcripts = true;
        let terminal = render(&app, 80, 16);
        insta::assert_snapshot!(terminal.backend());
        let l = layout_of(&app);
        assert_eq!(l.genes.height, 3);
    }

    #[test]
    fn gene_track_zoomed_out() {
        let (mut app, _dir) = genes_at(101, GENES);
        let id = id(&app);
        let view = app.bams.get_mut(&id).unwrap();
        view.per_col = 20;
        view.left = 1;
        view.repack();
        settle(&mut app);
        let terminal = render(&app, 80, 16);
        insta::assert_snapshot!(terminal.backend());
        let l = layout_of(&app);
        let abc = &rows(&terminal)[l.genes.y as usize];
        // Columns of 20: 101-120 has CDS; 381-400 ends the gene.
        assert_eq!(abc.chars().nth(5), Some('█'), "{abc}");
        assert_eq!(abc.chars().nth(19), Some('▸'), "{abc}");
        assert!(abc.starts_with(" ABC █"), "{abc}");
    }

    /// The gene track's row that names `name`.
    fn gene_row(app: &App, name: &str) -> (String, u16) {
        let terminal = render(app, 80, 16);
        let screen = rows(&terminal);
        let l = layout_of(app);
        let y = (l.genes.y..l.genes.bottom())
            .find(|&y| screen[y as usize].contains(name))
            .unwrap_or_else(|| panic!("no {name} in {screen:#?}"));
        (screen[y as usize].clone(), y)
    }

    /// A one-exon gene from `start` to `end`, all of it coding.
    fn one_exon(name: &str, strand: char, start: u64, end: u64) -> String {
        format!(
            "c1\t.\tgene\t{start}\t{end}\t.\t{strand}\t.\tID={name};Name={name}\n\
             c1\t.\tCDS\t{start}\t{end}\t.\t{strand}\t0\tID=cds-{name};Parent={name}\n"
        )
    }

    #[test]
    fn a_one_exon_gene_points_to_its_3_prime_end() {
        let text = one_exon("FWD", '+', 111, 170) + &one_exon("REV", '-', 111, 170);
        let (app, _dir) = genes_at(101, &text);
        // Columns 10 to 69: a mark every ten, an arrowhead at the 3' end.
        let nine = "█".repeat(9);
        let (fwd, y) = gene_row(&app, "FWD");
        let marks = format!("›{nine}").repeat(4);
        assert_eq!(
            fwd.trim_end(),
            format!("      FWD ██████████{marks}›████████▸")
        );
        let (rev, _) = gene_row(&app, "REV");
        let marks = format!("‹{nine}").repeat(5);
        assert_eq!(rev.trim_end(), format!("      REV ◂{nine}{marks}"));
        // A mark is dark on the gene's colour; the arrowhead is bare.
        let terminal = render(&app, 80, 16);
        let buffer = terminal.backend().buffer();
        assert_eq!(buffer[(20, y)].bg, palette::GENE);
        assert_eq!(buffer[(69, y)].fg, palette::GENE);
        assert_ne!(buffer[(69, y)].bg, palette::GENE);
    }

    #[test]
    fn no_arrowhead_when_the_3_prime_end_is_out_of_view() {
        let text = one_exon("FWD", '+', 111, 400) + &one_exon("REV", '-', 50, 130);
        let (app, _dir) = genes_at(101, &text);
        let terminal = render(&app, 80, 16);
        let l = layout_of(&app);
        let screen = rows(&terminal);
        let track = screen[l.genes.y as usize..l.genes.bottom() as usize].concat();
        assert!(track.contains('›') && track.contains('‹'), "{track}");
        assert!(!track.contains('▸') && !track.contains('◂'), "{track}");
    }

    #[test]
    fn marks_never_hide_a_narrow_exon() {
        // Exons of one base and of two where marks would go (columns 20
        // and 30), and one of three, with room for a mark at column 40.
        let text = "\
c1\t.\tgene\t111\t170\t.\t+\t.\tID=g;Name=NAR
c1\t.\tlnc_RNA\t111\t170\t.\t+\t.\tID=t;Parent=g
c1\t.\texon\t111\t112\t.\t+\t.\tParent=t
c1\t.\texon\t121\t121\t.\t+\t.\tParent=t
c1\t.\texon\t131\t132\t.\t+\t.\tParent=t
c1\t.\texon\t140\t142\t.\t+\t.\tParent=t
c1\t.\texon\t169\t170\t.\t+\t.\tParent=t
";
        let (app, _dir) = genes_at(101, text);
        let (row, _) = gene_row(&app, "NAR");
        let at = |col: usize| row.chars().nth(col).unwrap();
        assert_eq!([at(20), at(30), at(31)], ['▄'; 3], "{row}");
        assert_eq!([at(39), at(40), at(41)], ['▄', '›', '▄'], "{row}");
        assert_eq!([at(50), at(60)], ['›'; 2], "{row}");
    }

    #[test]
    fn a_gene_of_unknown_strand_has_no_arrows() {
        let (app, _dir) = genes_at(101, "c1\t.\tgene\t111\t170\t.\t.\t.\tID=g;Name=UNK\n");
        let (row, _) = gene_row(&app, "UNK");
        assert_eq!(row.trim_end(), format!("      UNK {}", "▄".repeat(60)));
    }

    #[test]
    fn small_genes_zoomed_out_still_point() {
        // At 20 bases a column: three columns, and one.
        let text = one_exon("TRI", '-', 181, 240) + &one_exon("ONE", '+', 401, 418);
        let (mut app, _dir) = genes_at(101, &text);
        let id = id(&app);
        let view = app.bams.get_mut(&id).unwrap();
        view.per_col = 20;
        view.left = 1;
        view.repack();
        settle(&mut app);
        let (row, _) = gene_row(&app, "TRI");
        assert!(row.contains("TRI ◂██ "), "{row}");
        let (row, _) = gene_row(&app, "ONE");
        assert!(row.ends_with("ONE ▸"), "{row}");
    }

    #[test]
    fn amino_acids_leave_the_arrowhead() {
        let text = one_exon("FWD", '+', 111, 170) + &one_exon("REV", '-', 111, 170);
        let (mut app, _dir) = genes_at(101, &text);
        amino_on(&mut app);
        settle(&mut app);
        let (fwd, _) = gene_row(&app, "FWD");
        assert_eq!(fwd.chars().nth(69), Some('▸'), "{fwd}");
        assert!(!fwd.contains('█') && !fwd.contains('›'), "{fwd}");
        let (rev, _) = gene_row(&app, "REV");
        assert_eq!(rev.chars().nth(10), Some('◂'), "{rev}");
    }

    #[test]
    fn gene_track_overflow() {
        let text: String = (0..10)
            .map(|i| {
                format!(
                    "c1\t.\tgene\t{}\t300\t.\t+\t.\tID=g{i};Name=G{i}\n",
                    100 + i
                )
            })
            .collect();
        let (app, _dir) = genes_at(101, &text);
        let terminal = render(&app, 80, 16);
        insta::assert_snapshot!(terminal.backend());
        let l = layout_of(&app);
        assert_eq!(l.genes.height, 3);
        let last = &rows(&terminal)[l.genes.bottom() as usize - 1];
        assert!(last.ends_with("+7 genes"), "{last}");
    }

    /// The fixture's c1 bases at `positions`, as a codon.
    fn codon_at(positions: [u64; 3], reverse: bool) -> u8 {
        let base = |p: u64| ref_bases("c1", p, p).as_bytes()[0];
        let complement = |b: u8| match b {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            _ => b'C',
        };
        let codon = positions.map(|p| {
            if reverse {
                complement(base(p))
            } else {
                base(p)
            }
        });
        seqpeeq_core::annot::amino(codon)
    }

    /// The character at column `col` of screen row `y`.
    fn char_at(
        terminal: &ratatui::Terminal<ratatui::backend::TestBackend>,
        col: u16,
        y: u16,
    ) -> char {
        terminal.backend().buffer()[(col, y)]
            .symbol()
            .chars()
            .next()
            .unwrap()
    }

    fn amino_on(app: &mut App) {
        let id = id(app);
        app.bams.get_mut(&id).unwrap().amino = true;
    }

    #[test]
    fn amino_acids_on_both_strands() {
        let (mut app, _dir) = genes_at(101, GENES);
        amino_on(&mut app);
        let terminal = render(&app, 80, 16);
        insta::assert_snapshot!(terminal.backend());
        let l = layout_of(&app);
        let (abc, xyz) = (l.genes.y, l.genes.y + 1);
        // ABC-201's first codon, 111-113, has its letter on 112 (column
        // 11); codon 7 is split, 129 130 | 161, its letter on 130.
        let aa = |positions, reverse| codon_at(positions, reverse) as char;
        assert_eq!(char_at(&terminal, 11, abc), aa([111, 112, 113], false));
        assert_eq!(char_at(&terminal, 10, abc), ' ');
        assert_eq!(char_at(&terminal, 29, abc), aa([129, 130, 161], false));
        // XYZ-201 reads down from 172: codon 1 is 172 171 170.
        assert_eq!(char_at(&terminal, 70, xyz), aa([172, 171, 170], true));
        // Alternate codons alternate their backgrounds.
        let bg = |col: u16| terminal.backend().buffer()[(col, abc)].bg;
        assert_ne!(bg(11), bg(14));
        assert_eq!(bg(11), bg(17));
    }

    #[test]
    fn amino_acids_only_at_base_level() {
        let (mut app, _dir) = genes_at(101, GENES);
        amino_on(&mut app);
        let id = id(&app);
        let view = app.bams.get_mut(&id).unwrap();
        view.per_col = 2;
        view.left = 101;
        view.repack();
        settle(&mut app);
        let terminal = render(&app, 80, 16);
        let l = layout_of(&app);
        // 111-112 is coding.
        assert_eq!(char_at(&terminal, 5, l.genes.y), '█');
        let screen = rows(&terminal).join("\n");
        assert!(screen.contains("zoom in for amino acids"), "{screen}");
    }

    #[test]
    fn amino_acids_need_a_reference() {
        let (mut app, dir) = with_bam();
        crate::app::bam::tests::annotate(&mut app, dir.path(), "genes.gff3", GENES);
        settle(&mut app);
        sized(&mut app, 80, 16);
        base_level_at(&mut app, 101);
        amino_on(&mut app);
        let terminal = render(&app, 80, 16);
        let l = layout_of(&app);
        assert_eq!(char_at(&terminal, 11, l.genes.y), '█');
        let screen = rows(&terminal).join("\n");
        assert!(
            screen.contains("amino acids need a reference (bam ref FILE)"),
            "{screen}"
        );
    }

    #[test]
    fn three_frames_without_annotations() {
        let (mut app, _dir) = bam_at(101, true);
        sized(&mut app, 80, 16);
        base_level_at(&mut app, 101);
        amino_on(&mut app);
        let terminal = render(&app, 80, 16);
        insta::assert_snapshot!(terminal.backend());
        let l = layout_of(&app);
        assert_eq!(l.frames.height, 3);
        let screen = rows(&terminal);
        for (i, label) in ["+1", "+2", "+3"].iter().enumerate() {
            let row = &screen[l.frames.y as usize + i];
            assert!(row.starts_with(label), "{row}");
        }
        // Frame +1's codons start at positions 1, 4, 7, …: 103-105 has
        // its letter on 104 (column 3).
        let aa = |positions| codon_at(positions, false) as char;
        assert_eq!(char_at(&terminal, 3, l.frames.y), aa([103, 104, 105]));
        assert_eq!(char_at(&terminal, 4, l.frames.y + 1), aa([104, 105, 106]));
        assert_eq!(char_at(&terminal, 5, l.frames.y + 2), aa([105, 106, 107]));
    }

    #[test]
    fn a_stop_keeps_its_red_background() {
        let view = crate::bam_view::BamView::new(0, 1000, 80);
        let mut view = view;
        view.per_col = 1;
        view.left = 1;
        let area = Rect::new(0, 0, 80, 1);
        let mut buf = Buffer::empty(area);
        draw_codon(&mut buf, area, &view, 0, [1, 2, 3], b'*', false);
        draw_codon(&mut buf, area, &view, 0, [4, 5, 6], b'M', true);
        assert_eq!(buf[(1, 0)].symbol(), "*");
        assert_eq!(Some(buf[(1, 0)].bg), palette::STOP_AA.bg);
        assert_eq!(buf[(0, 0)].bg, palette::CODON_A, "the rest of the codon");
        assert_eq!(buf[(4, 0)].bg, palette::CODON_B);
    }

    #[test]
    fn genes_the_short_tab_drops_are_counted() {
        let text: String = (0..3)
            .map(|i| {
                format!(
                    "c1\t.\tgene\t{}\t300\t.\t+\t.\tID=g{i};Name=G{i}\n",
                    100 + i
                )
            })
            .collect();
        let (mut app, _dir) = genes_at(101, &text);
        // A height at which the track keeps one of its three rows.
        let height = (8..16)
            .find(|&h| {
                sized(&mut app, 80, h);
                layout_of(&app).genes.height == 1
            })
            .expect("a height with one gene row");
        let terminal = render(&app, 80, height);
        let l = layout_of(&app);
        let row = &rows(&terminal)[l.genes.y as usize];
        assert!(row.ends_with("+2 genes"), "{row}");
    }

    #[test]
    fn stale_codons_are_not_drawn() {
        let (mut app, _dir) = genes_at(101, GENES);
        amino_on(&mut app);
        let id = id(&app);
        let loaded = app.bams.get_mut(&id).unwrap().loaded.as_mut().unwrap();
        loaded.annotations = None;
        let terminal = render(&app, 80, 16);
        let l = layout_of(&app);
        assert_eq!(char_at(&terminal, 11, l.genes.y), '█');
    }

    /// ABC forward over c1 101-400, coding from 101 (r1 reads G at 110,
    /// where the reference has C), with a second transcript ABC-202 made
    /// main by its tag.
    const CODING: &str = "\
c1\t.\tgene\t101\t400\t.\t+\t.\tID=g1;Name=ABC
c1\t.\tmRNA\t101\t400\t.\t+\t.\tID=T1;Parent=g1;Name=ABC-201;tag=MANE_Select
c1\t.\texon\t101\t400\t.\t+\t.\tParent=T1
c1\t.\tCDS\t101\t400\t.\t+\t0\tParent=T1
c1\t.\tmRNA\t102\t400\t.\t+\t.\tID=T2;Parent=g1;Name=ABC-202
c1\t.\texon\t102\t400\t.\t+\t.\tParent=T2
c1\t.\tCDS\t102\t400\t.\t+\t0\tParent=T2
";

    #[test]
    fn readout_names_the_amino_acid_change() {
        let (mut app, _dir) = genes_at(101, CODING);
        let text = readout_at(&mut app, 110);
        // Codon 4 is 110-112, CGT (R); G at 110 makes GGT (G).
        assert!(text.ends_with("   ABC-201 c.10C>G p.R4G"), "{text}");
    }

    #[test]
    fn an_80_column_readout_has_room_for_the_effect() {
        let (mut app, _dir) = genes_at(101, CODING);
        let id = id(&app);
        let view = app.bams.get_mut(&id).unwrap();
        view.cursor = 110;
        view.readout = true;
        let terminal = render(&app, 80, 16);
        let line = rows(&terminal)[layout_of(&app).details.y as usize].clone();
        // Counts of nothing give way to the effect.
        assert_eq!(
            line,
            "c1:110  ref C   G 1 (100%) · depth 1   ABC-201 c.10C>G p.R4G"
        );
    }

    #[test]
    fn readout_without_a_variant_names_the_codon() {
        let (mut app, _dir) = genes_at(101, CODING);
        let text = readout_at(&mut app, 105);
        // Codon 2 is 104-106, TAC (Y).
        assert!(text.ends_with("   ABC-201 CDS codon 2 Y"), "{text}");
    }

    #[test]
    fn readout_lists_every_shown_transcript() {
        let (mut app, _dir) = genes_at(101, CODING);
        let text = readout_at(&mut app, 110);
        assert!(!text.contains("ABC-202"), "{text}");
        let id = id(&app);
        app.bams.get_mut(&id).unwrap().all_transcripts = true;
        let text = readout_at(&mut app, 110);
        // ABC-202 codes from 102: 110 ends its codon 3, 108-110, TAC (Y),
        // which G makes TAG, a stop.
        assert!(
            text.ends_with("   ABC-201 c.10C>G p.R4G · ABC-202 c.9C>G p.Y3*"),
            "{text}"
        );
    }

    #[test]
    fn readout_names_introns_and_utrs() {
        let (mut app, _dir) = genes_at(101, GENES);
        let text = readout_at(&mut app, 105);
        assert!(text.ends_with("   ABC-201 5′UTR"), "{text}");
        let text = readout_at(&mut app, 140);
        assert!(
            text.ends_with("   ABC-201 intron · XYZ-201 3′UTR"),
            "{text}"
        );
    }

    #[test]
    fn a_long_readout_ends_with_more() {
        let text: String = (0..5)
            .map(|i| {
                format!(
                    "c1\t.\tmRNA\t101\t400\t.\t+\t.\tID=T{i};Parent=g;Name=LONGNAME-20{i}\n\
                     c1\t.\texon\t101\t400\t.\t+\t.\tParent=T{i}\n\
                     c1\t.\tCDS\t101\t400\t.\t+\t0\tParent=T{i}\n"
                )
            })
            .collect();
        let text = format!("c1\t.\tgene\t101\t400\t.\t+\t.\tID=g;Name=LONG\n{text}");
        let (mut app, _dir) = genes_at(101, &text);
        let id = id(&app);
        let view = app.bams.get_mut(&id).unwrap();
        view.all_transcripts = true;
        view.cursor = 110;
        view.readout = true;
        let terminal = render(&app, 80, 16);
        let l = layout_of(&app);
        let line = rows(&terminal)[l.details.y as usize].clone();
        // One transcript fits in 80 columns; the rest are counted.
        assert!(
            line.ends_with("depth 1   LONGNAME-200 c.10C>G p.R4G · +4 more"),
            "{line}"
        );
        // Wider, more fit.
        let line = readout_fitted(
            &app.bams[&id],
            &app.bam().unwrap().1.source().contigs()[0],
            120,
        );
        assert!(
            line.ends_with("p.R4G · LONGNAME-201 c.10C>G p.R4G · +3 more"),
            "{line}"
        );
    }

    /// Show the details of gene `gene`'s transcript `transcript`.
    fn describe(app: &mut App, gene: usize, transcript: usize) {
        let annotations = app
            .bam()
            .unwrap()
            .1
            .source()
            .annotations()
            .cloned()
            .unwrap();
        let id = id(app);
        app.bams.get_mut(&id).unwrap().gene_details = Some(crate::bam_view::GeneDetails {
            annotations,
            gene,
            transcript,
        });
    }

    #[test]
    fn gene_details_name_the_gene_s_contig_and_end_with_new_annotations() {
        let (mut app, dir) = genes_at(101, GENES);
        describe(&mut app, 0, 0);
        let id = id(&app);
        app.bams.get_mut(&id).unwrap().go(1, 1, 500);
        settle(&mut app);
        let details = |app: &App| {
            let terminal = render(app, 80, 16);
            rows(&terminal)[layout_of(app).details.y as usize].clone()
        };
        assert!(details(&app).contains("c1:101-400"), "{}", details(&app));
        crate::app::bam::tests::annotate(&mut app, dir.path(), "other.gff3", CODING);
        settle(&mut app);
        assert!(!details(&app).contains("ABC"), "{}", details(&app));
    }

    #[test]
    fn the_details_line_describes_a_clicked_gene() {
        let (mut app, _dir) = genes_at(101, GENES);
        describe(&mut app, 0, 0);
        let terminal = render(&app, 80, 16);
        let l = layout_of(&app);
        assert_eq!(
            rows(&terminal)[l.details.y as usize],
            "ABC · gene:G1 · protein_coding · c1:101-400 (+) · ABC-201 · 2 exons, 2 CDS"
        );
        let (_, doc, _) = app.bam().unwrap();
        let a = doc.source().annotations().unwrap();
        assert_eq!(
            gene_text(&a.genes()[1], 0, doc.source().contigs()),
            "XYZ · gene:G2 · c1:140-175 (−) · XYZ-201 · 1 exon, 1 CDS"
        );
    }

    #[test]
    fn bars_stack_up_over_rows() {
        assert_eq!(bars(1.0, 1.0, 4), ['█'; 4]);
        assert_eq!(bars(0.5, 1.0, 4), ['█', '█', '▁', ' ']);
        assert_eq!(bars(0.001, 1.0, 4), ['▁', ' ', ' ', ' ']);
        assert_eq!(bars(0.0, 1.0, 4), [' '; 4]);
        for v in [0.0, 0.1, 0.3, 0.5, 0.99, 1.0] {
            assert_eq!(bars(v, 1.0, 1), [bar(v, 1.0)], "{v}");
        }
    }

    #[test]
    fn the_contig_list() {
        let (mut app, _dir) = with_bam();
        sized(&mut app, 60, 14);
        app.handle_event(&ratatui::crossterm::event::Event::Key(
            ratatui::crossterm::event::KeyEvent::new(
                ratatui::crossterm::event::KeyCode::Char('c'),
                ratatui::crossterm::event::KeyModifiers::NONE,
            ),
        ));
        settle(&mut app);
        let terminal = render(&app, 60, 14);
        insta::assert_snapshot!(terminal.backend());
        let screen = rows(&terminal);
        assert!(
            screen
                .iter()
                .any(|r| r.contains("2 contigs (1 with no reads hidden; Ctrl-A shows them)")),
            "{screen:#?}"
        );
    }

    #[test]
    fn the_contig_list_with_strips() {
        let (mut app, _dir) = with_bam();
        sized(&mut app, 90, 14);
        app.handle_event(&ratatui::crossterm::event::Event::Key(
            ratatui::crossterm::event::KeyEvent::new(
                ratatui::crossterm::event::KeyCode::Char('c'),
                ratatui::crossterm::event::KeyModifiers::NONE,
            ),
        ));
        let before = rows(&render(&app, 90, 14));
        assert!(before[5].contains('…'), "not measured yet: {before:#?}");
        settle(&mut app);
        insta::assert_snapshot!(render(&app, 90, 14).backend());
    }

    #[test]
    fn the_contig_list_s_columns_fit_its_width() {
        // Names in full and a strip; no room for a strip; then for only
        // the length and the reads.
        assert_eq!(contig_columns(78, 5), (6, 4, 27));
        assert_eq!(contig_columns(200, 5).2, STRIP_BINS);
        assert_eq!(contig_columns(58, 5), (15, 4, 0));
        assert_eq!(contig_columns(78, 40), (35, 4, 0));
        assert_eq!(contig_columns(40, 30), (15, 2, 0));
        assert_eq!(contig_columns(3, 30).0, 1);
    }

    #[test]
    fn depth_and_share_covered_say_no_more_than_is_known() {
        assert_eq!(mean_depth(0.0, false), "0.0×");
        assert_eq!(mean_depth(0.02, false), "<0.1×");
        assert_eq!(mean_depth(31.24, false), "31.2×");
        assert_eq!(mean_depth(31.24, true), "~31×");
        assert_eq!(mean_depth(4.52, true), "~4.5×");
        assert_eq!(mean_depth(1691.3, false), "1,691×");
        assert_eq!(share_covered(0.0, false), "0.0%");
        assert_eq!(share_covered(0.0002, false), "<0.1%");
        assert_eq!(share_covered(0.2, false), "20.0%");
        assert_eq!(share_covered(0.9999, false), "99.9%");
        assert_eq!(share_covered(1.0, false), "100.0%");
        assert_eq!(share_covered(0.004, true), "<1%");
        assert_eq!(share_covered(0.926, true), "~93%");
        assert_eq!(share_covered(0.998, true), ">99%");
    }

    #[test]
    fn the_coverage_row_uses_the_sketch_until_the_pass_is_done() {
        let (app, _dir) = with_bam();
        let (dataset, doc, view) = app.bam().unwrap();
        let source = doc.source();
        let mut partial = app.passes[&(dataset.id, 0)].clone();
        partial.done_to = 100;
        partial.bins.iter_mut().for_each(|b| *b = 0.0);
        let mut view = view.clone();
        view.loaded = None;
        let sketched = column_depths(&view, 1000, None, source);
        assert!(sketched.iter().any(|&d| d > 0.0));
        assert_eq!(column_depths(&view, 1000, Some(&partial), source), sketched);
    }

    #[test]
    fn a_stretch_is_highlighted_and_named_on_the_bottom_row() {
        let (mut app, _dir) = bam_at(101, true);
        let id = id(&app);
        let v = app.bams.get_mut(&id).unwrap();
        v.cursor = 120;
        v.marked = Some((113, 131));
        let terminal = render(&app, 80, 14);
        let buf = terminal.backend().buffer();
        for y in [2u16, 3] {
            for x in 0..40u16 {
                let bg = buf[(x, y)].bg;
                if x == 19 && y == 2 {
                    assert_eq!(bg, palette::SELECTED.bg.unwrap(), "the cursor wins");
                } else if (12..=30).contains(&x) {
                    assert_eq!(bg, palette::STRETCH.bg.unwrap(), "{x},{y}");
                } else {
                    assert_ne!(bg, palette::STRETCH.bg.unwrap(), "{x},{y}");
                }
            }
        }
        let screen = rows(&terminal);
        assert_eq!(
            screen[12].trim_end(),
            "c1:113-131  19 bp  E reference  e reads over it  Esc clear"
        );
        let v = app.bams.get_mut(&id).unwrap();
        v.marked = None;
        v.marking = Some(113);
        let screen = rows(&render(&app, 80, 14));
        assert_eq!(
            screen[12].trim_end(),
            "c1:113-120  8 bp  v ends the stretch  Esc clear"
        );
    }

    fn length_of(app: &App) -> u64 {
        let (_, doc, view) = app.bam().unwrap();
        doc.source().contigs()[view.contig].length
    }

    #[test]
    fn depth_under_the_cursor_is_a_number() {
        let (mut app, _dir) = bam_at(101, true);
        let id = id(&app);
        for (pos, depth) in [(101, "depth 1"), (125, "depth 2"), (153, "depth 0")] {
            app.bams.get_mut(&id).unwrap().cursor = pos;
            let (_, _, view) = app.bam().unwrap();
            assert_eq!(
                depth_text(view, length_of(&app)).as_deref(),
                Some(depth),
                "{pos}"
            );
        }
        app.bams.get_mut(&id).unwrap().cursor = 125;
        let screen = rows(&render(&app, 80, 14));
        assert!(
            screen[12].starts_with("c1:125  depth 2  column = 1 bp"),
            "{}",
            screen[12]
        );
    }

    #[test]
    fn percent_is_whole_from_ten_and_one_place_below() {
        assert_eq!(percent_text(34.4), "34%");
        assert_eq!(percent_text(3.44), "3.4%");
        assert_eq!(percent_text(0.1), "0.1%");
        assert_eq!(percent_text(0.04), "<0.1%");
        assert_eq!(percent_text(99.97), "99%", "a sample is never 100%");
    }

    #[test]
    fn the_status_line_says_when_reads_are_sampled() {
        let (mut app, _dir) = bam_at(101, false);
        let screen = rows(&render(&app, 80, 14));
        assert!(!screen[12].contains("sampled"), "{}", screen[12]);

        let id = id(&app);
        let loaded = app.bams.get_mut(&id).unwrap().loaded.as_mut().unwrap();
        let kept = loaded.window.reads.as_ref().unwrap().len();
        loaded.window.weights = Some(vec![4.0; kept]);
        loaded.window.count = 4 * kept;
        let screen = rows(&render(&app, 80, 14));
        assert!(
            screen[12].contains("column = 1 bp  ·  sampled 25% of reads"),
            "{}",
            screen[12]
        );

        // Zoomed out past reads, the old window's sample is not in view.
        let length = length_of(&app);
        let view = app.bams.get_mut(&id).unwrap();
        view.per_col = crate::bam_view::READS_WIDTH;
        let (_, _, view) = app.bam().unwrap();
        assert_eq!(sampled_text(view, length), None);
    }

    #[test]
    fn zoomed_out_the_depth_is_a_mean() {
        let (mut app, _dir) = with_bam();
        sized(&mut app, 80, 14);
        let id = id(&app);
        let v = app.bams.get_mut(&id).unwrap();
        v.per_col = 10;
        v.place(0, 125, 1000);
        settle(&mut app);
        let (_, _, view) = app.bam().unwrap();
        let text = depth_text(view, length_of(&app)).unwrap();
        let number = text.strip_prefix("mean depth ").expect(&text);
        assert_eq!(number.split('.').nth(1).map(str::len), Some(1), "{text}");
    }

    #[test]
    fn selected_reads_say_what_to_do_with_them() {
        let (mut app, _dir) = bam_at(101, true);
        let id = id(&app);
        let r = app.bams[&id].reads().to_vec();
        let v = app.bams.get_mut(&id).unwrap();
        v.select(crate::bam_view::ReadId::of(&r[0]));
        let screen = rows(&render(&app, 120, 14));
        assert!(
            screen[12].contains("1 read selected  e export  Esc clear"),
            "{}",
            screen[12]
        );
        let v = app.bams.get_mut(&id).unwrap();
        v.select(crate::bam_view::ReadId::of(&r[1]));
        let screen = rows(&render(&app, 120, 14));
        assert!(
            screen[12].contains("2 reads selected  e export  Esc clear"),
            "{}",
            screen[12]
        );
    }

    #[test]
    fn no_depth_is_shown_until_the_reads_are_read() {
        let (mut app, _dir) = bam_at(101, true);
        let id = id(&app);
        app.bams.get_mut(&id).unwrap().place(1, 1, 500);
        let (_, _, view) = app.bam().unwrap();
        assert_eq!(depth_text(view, 500), None);
        let screen = rows(&render(&app, 80, 14));
        assert!(!screen[12].contains("depth"), "{}", screen[12]);
    }

    #[test]
    fn the_no_reference_note_keeps_its_advice_on_80_columns() {
        let (mut app, _dir) = crate::app::bam::tests::with_multi();
        sized(&mut app, 80, 14);
        crate::app::bam::tests::at_base_level(&mut app, 0, 101, 0);
        app.status.clear();
        let screen = rows(&render(&app, 80, 14));
        assert!(screen[12].ends_with("(bam ref FILE)"), "{}", screen[12]);
    }

    /// The reads heights of a stack layout's members.
    fn reads_heights(l: &StackLayout) -> Vec<u16> {
        l.members.iter().map(|m| m.reads.height).collect()
    }

    /// Every rect of `l` lies inside `area`, and the members' rows do not
    /// overlap one another or the shared rows.
    fn assert_fits(l: &StackLayout, area: Rect) {
        let mut rects = vec![l.strip, l.ruler, l.reference, l.frames, l.genes, l.details];
        for m in &l.members {
            rects.extend([m.name, m.coverage, m.reads]);
        }
        let shown: Vec<Rect> = rects.into_iter().filter(|r| r.height > 0).collect();
        for (i, r) in shown.iter().enumerate() {
            assert!(
                area.contains(r.as_position()) && r.bottom() <= area.bottom(),
                "{r:?}"
            );
            for other in &shown[i + 1..] {
                assert!(!r.intersects(*other), "{r:?} overlaps {other:?}");
            }
        }
    }

    #[test]
    fn a_stack_shares_rows_out_by_need() {
        // Each BAM's coverage track takes its three extra rows first.
        let area = Rect::new(0, 0, 80, 26);
        let l = stack_layout(area, true, Tracks::default(), &[30, 2]);
        assert_eq!(
            (l.strip.y, l.ruler.y, l.reference.y, l.details.y),
            (0, 1, 2, 25)
        );
        let m = &l.members;
        assert_eq!((m[0].name.y, m[0].coverage.y, m[0].reads.y), (3, 4, 8));
        assert_eq!((m[1].name.y, m[1].coverage.y, m[1].reads.y), (18, 19, 23));
        assert!(m.iter().all(|m| m.coverage.height == 4));
        assert_eq!(reads_heights(&l), [10, 2]);
        assert_fits(&l, area);

        let area = Rect::new(0, 0, 80, 29);
        let l = stack_layout(area, true, Tracks::default(), &[usize::MAX, usize::MAX, 1]);
        assert_eq!(reads_heights(&l), [5, 4, 1]);
        assert_fits(&l, area);

        // Rows left once every need is met go to the BAMs with more than
        // one row of reads; a one-row BAM keeps its one row.
        let l = stack_layout(area, true, Tracks::default(), &[2, 2, 1]);
        assert_eq!(reads_heights(&l), [5, 4, 1]);
        assert_fits(&l, area);

        // With none, they are split evenly.
        let area = Rect::new(0, 0, 80, 26);
        let l = stack_layout(area, false, Tracks::default(), &[1, 1]);
        assert_eq!(l.reference.height, 0);
        assert_eq!(reads_heights(&l), [7, 6]);
        assert_fits(&l, area);

        let member = l.member(1);
        assert_eq!(
            (member.strip, member.ruler, member.reference, member.details),
            (l.strip, l.ruler, l.reference, l.details)
        );
        assert_eq!(
            (member.coverage, member.reads),
            (l.members[1].coverage, l.members[1].reads)
        );
    }

    #[test]
    fn a_stack_shares_out_the_extra_coverage_rows_evenly() {
        let area = Rect::new(0, 0, 80, 20);
        let l = stack_layout(area, true, Tracks::default(), &[usize::MAX; 3]);
        assert!(l.members.iter().all(|m| m.coverage.height == 3), "{l:?}");
        assert_eq!(reads_heights(&l), [2, 1, 1]);
        assert_fits(&l, area);
    }

    #[test]
    fn a_short_stack_drops_shared_rows_then_coverage() {
        let unknown = [usize::MAX; 3];
        let area = Rect::new(0, 0, 80, 13);
        let l = stack_layout(area, true, Tracks::default(), &unknown);
        assert_eq!(
            (l.strip.y, l.ruler.y, l.reference.y, l.details.y),
            (0, 1, 2, 12)
        );
        assert_eq!(reads_heights(&l), [1, 1, 1]);
        assert!(l.members.iter().all(|m| m.coverage.height == 1));
        assert_fits(&l, area);

        let area = Rect::new(0, 0, 80, 10);
        let l = stack_layout(area, true, Tracks::default(), &unknown);
        assert_eq!(
            (
                l.strip.height,
                l.ruler.height,
                l.reference.height,
                l.details.height
            ),
            (0, 1, 0, 0)
        );
        assert_eq!(l.members[0].name.y, 1);
        assert_eq!(reads_heights(&l), [1, 1, 1]);
        assert_fits(&l, area);

        let area = Rect::new(0, 0, 80, 8);
        let l = stack_layout(area, true, Tracks::default(), &unknown);
        assert_eq!(l.ruler.height, 0);
        assert!(l.members.iter().all(|m| m.coverage.height == 0));
        assert_eq!(reads_heights(&l), [2, 2, 1]);
        assert_eq!(
            l.members.iter().map(|m| m.name.y).collect::<Vec<_>>(),
            [0, 3, 6]
        );
        assert_fits(&l, area);

        let area = Rect::new(0, 0, 80, 6);
        let l = stack_layout(area, true, Tracks::default(), &[0, 5, 9]);
        assert_eq!(reads_heights(&l), [1, 1, 1]);
        assert!(l.members.iter().all(|m| m.name.height == 1));
        assert_fits(&l, area);

        // Too short even for that: rows stop at the bottom, nothing past it.
        let area = Rect::new(0, 0, 80, 4);
        assert_fits(&stack_layout(area, true, Tracks::default(), &unknown), area);
    }

    /// An app with the fixture's reads.bam, a copy (b.bam) and then each
    /// of `more` (name, SAM text) opened, ref.fa attached, at base level
    /// from c1:101 on an 80 x 24 screen.
    fn stack_at_101(more: &[(&str, String)]) -> (App, TempDir) {
        let dir = tempfile::tempdir().unwrap();
        let f = seqpeeq_core::bam::testing::fixture(dir.path());
        let copy = dir.path().join("b.bam");
        std::fs::copy(&f.bam, &copy).unwrap();
        let mut paths = vec![f.bam.clone(), copy];
        for (name, sam) in more {
            paths.push(bam_from_sam(dir.path(), name, sam));
        }
        let mut app = App::new(Session::new(None));
        for path in paths {
            app.enqueue(Command::Open { path, kind: None });
        }
        app.enqueue(Command::Bam(BamCmd::Ref {
            file: f.reference.clone(),
        }));
        settle(&mut app);
        sized(&mut app, 80, 24);
        base_level_at(&mut app, 101);
        app.status.clear();
        (app, dir)
    }

    /// The row whose text starts with `start`.
    fn row_starting(screen: &[String], start: &str) -> usize {
        screen
            .iter()
            .position(|row| row.starts_with(start))
            .unwrap_or_else(|| panic!("no row starts with {start:?}: {screen:#?}"))
    }

    #[test]
    fn stack_of_two_at_base_level() {
        let (app, _dir) = stack_at_101(&[]);
        let terminal = render(&app, 80, 24);
        insta::assert_snapshot!(terminal.backend());
        let screen = rows(&terminal);
        assert!(screen[1].starts_with("c1  1,000 bp"), "{}", screen[1]);
        assert!(screen[2].starts_with("101"), "{}", screen[2]);
        assert_eq!(screen[3], ref_bases("c1", 101, 180));
        let first = row_starting(&screen, " reads.bam ─");
        let second = row_starting(&screen, "▸b.bam ─");
        assert_eq!(first, 4);
        // The same reads, under each name and its four rows of coverage.
        assert!(screen[first + 5].starts_with(".."), "{}", screen[first + 5]);
        assert_eq!(screen[first + 1..first + 6], screen[second + 1..second + 6]);
    }

    #[test]
    fn stack_of_three_with_a_one_row_member() {
        let sam = format!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:1000\n@SQ\tSN:c2\tLN:500\n@SQ\tSN:c3\tLN:300\n\
             r9\t0\tc1\t101\t60\t50M\t*\t0\t0\t{}\t*\n",
            ref_bases("c1", 101, 150)
        );
        let (app, _dir) = stack_at_101(&[("c.bam", sam)]);
        let terminal = render(&app, 80, 24);
        insta::assert_snapshot!(terminal.backend());
        let screen = rows(&terminal);
        // Under its name and three rows of coverage, as many as there is
        // room for in each of three BAMs.
        let third = row_starting(&screen, "▸c.bam ─");
        assert!(
            screen[third + 4].starts_with(".................................................."),
            "{}",
            screen[third + 4]
        );
        let datasets = app.session.datasets();
        let heights: Vec<usize> = datasets.iter().map(|d| app.bams[&d.id].height).collect();
        assert_eq!(heights[2], 1);
        assert!(heights[0] > 1 && heights[1] > 1, "{heights:?}");
    }

    #[test]
    fn a_stack_zoomed_out_past_reads_says_to_zoom_in() {
        let dir = tempfile::tempdir().unwrap();
        let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:248956422\n");
        for i in 0..50 {
            let start = 1_000_000 + i * 100;
            sam.push_str(&format!(
                "r{i}\t0\tchr1\t{start}\t60\t10M\t*\t0\t0\tACGTACGTAC\t*\n"
            ));
        }
        let a = bam_from_sam(dir.path(), "a.bam", &sam);
        let b = bam_from_sam(dir.path(), "b.bam", &sam);
        let mut app = App::new(Session::new(None));
        for path in [a, b] {
            app.enqueue(Command::Open { path, kind: None });
        }
        settle(&mut app);
        sized(&mut app, 80, 24);
        let screen = rows(&render(&app, 80, 24));
        assert!(
            !screen.iter().any(|r| r.contains("reading…")),
            "{screen:#?}"
        );
        let said = screen
            .iter()
            .filter(|r| r.starts_with("zoom in to see reads"))
            .count();
        assert_eq!(said, 2, "{screen:#?}");
    }
}
