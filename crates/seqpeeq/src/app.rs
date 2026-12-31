//! Interface state and how input events change it. No drawing, no terminal I/O.

use ratatui::crossterm::event::{
    Event, KeyCode, KeyEvent, KeyEventKind, KeyModifiers, MouseButton, MouseEvent, MouseEventKind,
};
use std::collections::{HashMap, HashSet, VecDeque};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use ratatui::layout::Size;
use seqpeeq_core::bam::{
    BamDoc, BamSource, Coverage, Direction, Measure, Read, Stretch, SurveyQueue,
};
use seqpeeq_core::{
    Alignment, Command, Comparison, Conservation, Dataset, Error, Finished, HelpPage, Job, MsaCmd,
    NameMatch, NodeId, NodeSel, Progress, Ranges, Session, Site, Started, Summary, Target, TreeCmd,
    TreeDoc, View, help_request, summary_block,
};

use crate::bam_view::{BamView, Loaded, Want};
use crate::clades::{CladeColor, Toggled};
use crate::line::{History, LineEdit};
use crate::msa_view::{
    Axis, Cell, Colouring, MsaView, Pending, Picked, Region, Search, SelKind, Shape, Typed,
    parse_goto,
};
use crate::tree_view::{TreeSearch, TreeView, common_ancestor, drawn};
use crate::ui;
use crate::ui::grid::{self, Hit};
use crate::zoom::{self, Scale};

use survey::Survey;
use target::{Compared, Grouping};

mod axis;
pub(crate) mod bam;
pub(crate) mod link;
pub mod survey;
pub(crate) mod target;

pub enum Mode {
    Normal,
    /// Typing one line at the bottom of the screen.
    Prompt(Prompt),
    /// Typing into residues: letters are text, not commands.
    Edit(Typing),
    /// `f` was pressed: the next key is the character to fill with.
    FillChar,
    /// Waiting for `y` or anything else in answer to a question.
    Confirm(Confirm),
    /// `?`: the keys of the tab in view, in a box.
    Help(Scroll),
    /// `:CMD -h`: a command's help, in a box.
    CommandHelp(CommandHelp),
    /// `c` on a BAM tab: picking a contig.
    Contigs(Box<crate::bam_view::ContigList>),
    /// `p` on a tree tab: picking the alignment to link to.
    Links(Box<link::LinkList>),
}

/// A command's help on screen, and how far it is scrolled.
pub struct CommandHelp {
    pub page: HelpPage,
    pub scroll: Scroll,
}

/// How far a box of text is scrolled.
#[derive(Debug)]
pub struct Scroll {
    /// The first line shown.
    pub at: usize,
    /// The furthest `at` can go and the lines the box shows, as last
    /// drawn: only drawing knows the screen's size.
    pub max: std::cell::Cell<usize>,
    pub shown: std::cell::Cell<usize>,
}

impl Default for Scroll {
    fn default() -> Scroll {
        Scroll {
            at: 0,
            max: std::cell::Cell::new(0),
            shown: std::cell::Cell::new(1),
        }
    }
}

/// Where `code` moves `scroll` to, or `None` if it is not a scrolling key.
fn scroll_key(code: KeyCode, scroll: &Scroll) -> Option<usize> {
    let max = scroll.max.get();
    let page = scroll.shown.get().max(1);
    let at = scroll.at.min(max);
    Some(match code {
        KeyCode::Char('j') | KeyCode::Down => (at + 1).min(max),
        KeyCode::Char('k') | KeyCode::Up => at.saturating_sub(1),
        KeyCode::PageDown | KeyCode::Char(' ') => (at + page).min(max),
        KeyCode::PageUp => at.saturating_sub(page),
        KeyCode::Home | KeyCode::Char('g') => 0,
        KeyCode::End | KeyCode::Char('G') => max,
        _ => return None,
    })
}

impl CommandHelp {
    pub fn new(page: HelpPage) -> CommandHelp {
        CommandHelp {
            page,
            scroll: Scroll::default(),
        }
    }
}

/// How typed characters go into a row.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Typing {
    /// In front of the cursor, shifting what follows (`i`).
    Insert,
    /// Over the residues (`R`).
    Replace,
}

/// What the user is being asked to confirm.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Confirm {
    /// Quitting while an alignment has edits not written to a file.
    Quit,
    /// Closing such an alignment.
    Close,
}

pub struct Prompt {
    pub kind: PromptKind,
    pub line: LineEdit,
    /// The names Tab is stepping through, if it was the last key.
    completing: Option<Completion>,
}

impl Prompt {
    /// A line of this kind holding `line`.
    pub fn new(kind: PromptKind, line: LineEdit) -> Prompt {
        Prompt {
            kind,
            line,
            completing: None,
        }
    }
}

/// Tab after `tree link `: what was typed, and the name it has reached.
struct Completion {
    /// The line up to the name.
    lead: String,
    /// What was typed of the name.
    prefix: String,
    /// Which of the names starting with `prefix` is on the line.
    index: usize,
}

/// Step the name after `tree link ` through the open alignments' file
/// names that start with what was typed: forward for Tab, back for
/// Shift-Tab. Anywhere else, or with the cursor inside the line, nothing.
fn complete(prompt: &mut Prompt, names: &[String], step: isize) {
    let text = prompt.line.text();
    if prompt.line.cursor() != text.len() {
        return;
    }
    let (lead, prefix, at) = match prompt.completing.take() {
        Some(c) => (c.lead, c.prefix, Some(c.index)),
        None => {
            let Some(rest) = text.trim_start().strip_prefix("tree link ") else {
                return;
            };
            let prefix = rest.trim_start();
            if prefix.contains(char::is_whitespace) {
                return;
            }
            let lead = text[..text.len() - prefix.len()].to_string();
            (lead, prefix.to_string(), None)
        }
    };
    let matching: Vec<&String> = names.iter().filter(|n| n.starts_with(&prefix)).collect();
    if matching.is_empty() {
        return;
    }
    let count = matching.len() as isize;
    let index = match at {
        Some(i) => (i as isize + step).rem_euclid(count),
        None if step > 0 => 0,
        None => count - 1,
    } as usize;
    let name = shlex::try_quote(matching[index])
        .map_or_else(|_| matching[index].clone(), |q| q.into_owned());
    prompt.line.set(&format!("{lead}{name}"));
    prompt.completing = Some(Completion {
        lead,
        prefix,
        index,
    });
}

/// What a line being typed is for.
pub enum PromptKind {
    /// The `:` command line.
    Command,
    /// Where to move the cursor: a column, or a row and a column.
    Goto,
    /// A new name for the sequence in `row`.
    Rename { row: usize },
    /// A regular expression to look for in the sequence names.
    Search,
    /// A new name for the tip `node` of the visible tree.
    RenameTip { node: NodeId },
    /// The longest branch to draw as none; nothing to draw every branch.
    Collapse,
    /// The shortest clip a BAM counts.
    MinClip,
    /// The file to write the clade at `at` to.
    TreeOut { at: NodeSel },
    /// The file for that clade's sequences, or nothing.
    TreeSeqs { at: NodeSel, out: String },
}

impl PromptKind {
    /// What is shown in front of the text.
    pub fn lead(&self) -> &'static str {
        match self {
            PromptKind::Command => ":",
            PromptKind::Goto => "go to: ",
            PromptKind::Rename { .. } => "name: ",
            PromptKind::Search => "/",
            PromptKind::RenameTip { .. } => "name: ",
            PromptKind::Collapse => "collapse branches up to: ",
            PromptKind::MinClip => "minimum clip length (bases): ",
            PromptKind::TreeOut { .. } => "tree file: ",
            PromptKind::TreeSeqs { .. } => "sequence file (Enter for none): ",
        }
    }
}

/// Work for the event loop to hand to a worker thread.
pub enum Request {
    /// The slow part of a command.
    Run(Job),
    /// Count the columns of one state of an alignment.
    Conserve {
        /// The [`Dataset::id`] of the alignment.
        dataset: u64,
        view: View,
        progress: Arc<Progress>,
    },
    /// Tally every row of one state of an alignment for the overview.
    Summarise {
        /// The [`Dataset::id`] of the alignment.
        dataset: u64,
        view: View,
        /// The count of that state's columns.
        conserved: Conservation,
        progress: Arc<Progress>,
    },
    /// Compare every row of one state of an alignment with its target.
    Compare {
        /// The [`Dataset::id`] of the alignment.
        dataset: u64,
        view: View,
        /// The target in that state.
        target: Arc<Target>,
        progress: Arc<Progress>,
    },
    /// Find the sites that set the target and some rows apart.
    Group {
        /// The [`Dataset::id`] of the alignment.
        dataset: u64,
        view: View,
        target: Arc<Target>,
        /// Every row compared with it.
        all: Arc<Comparison>,
        group: Ranges,
        progress: Arc<Progress>,
    },
    /// Read the depth, and perhaps the reads, of one stretch of a BAM.
    Window {
        dataset: u64,
        /// The view's [`BamView::generation`] when asked.
        generation: u64,
        source: BamSource,
        want: Want,
        /// The bases the stretch would cover were it not cut at the
        /// contig's ends: what a sample of its reads is spread over.
        span: u64,
        progress: Arc<Progress>,
    },
    /// One pass over a contig's reads for its coverage.
    Pass {
        dataset: u64,
        contig: usize,
        source: BamSource,
        progress: Arc<Progress>,
    },
    /// Measure the coverage of the contigs in a queue.
    Survey {
        dataset: u64,
        source: BamSource,
        queue: Arc<SurveyQueue>,
        progress: Arc<Progress>,
    },
    /// Fetch a read's mate and split parts through the index.
    Gather {
        dataset: u64,
        read: Read,
        source: BamSource,
        progress: Arc<Progress>,
    },
    /// Read the whole BAM for every record of some names.
    Search {
        dataset: u64,
        names: Vec<String>,
        source: BamSource,
        progress: Arc<Progress>,
    },
    /// Find the next stretch of a kind by reading the BAM.
    Jump {
        dataset: u64,
        contig: usize,
        from: u64,
        dir: Direction,
        want: Stretch,
        source: BamSource,
        progress: Arc<Progress>,
    },
}

impl Request {
    /// The handle that cancels this request's work.
    pub fn progress(&self) -> Arc<Progress> {
        match self {
            Request::Run(job) => job.progress(),
            Request::Conserve { progress, .. }
            | Request::Summarise { progress, .. }
            | Request::Compare { progress, .. }
            | Request::Group { progress, .. }
            | Request::Window { progress, .. }
            | Request::Pass { progress, .. }
            | Request::Survey { progress, .. }
            | Request::Gather { progress, .. }
            | Request::Search { progress, .. }
            | Request::Jump { progress, .. } => Arc::clone(progress),
        }
    }
}

/// Work that a worker thread has finished.
pub enum Done {
    Command(Finished),
    /// A count of columns; `None` if it was cancelled.
    Conservation {
        dataset: u64,
        result: Option<Conservation>,
    },
    /// A summary for the overview; `None` if it was cancelled.
    Summary {
        dataset: u64,
        result: Option<Summary>,
    },
    /// Every row compared with the target; `None` if it was cancelled.
    Comparison {
        dataset: u64,
        result: Option<Comparison>,
    },
    /// The sites that set a group apart; `None` if it was cancelled.
    Group {
        dataset: u64,
        result: Option<Vec<Site>>,
        /// The search's own progress, which tells it from a later one.
        progress: Arc<Progress>,
    },
    /// A window of a BAM, read for the view whose generation it names.
    Window {
        dataset: u64,
        generation: u64,
        /// Boxed: a window's reads and tally are big beside the others.
        result: seqpeeq_core::Result<Box<Loaded>>,
    },
    /// A coverage pass so far (`finished` false), or how it ended.
    Pass {
        dataset: u64,
        contig: usize,
        coverage: seqpeeq_core::Result<Coverage>,
        finished: bool,
    },
    /// One contig measured.
    Measured {
        dataset: u64,
        contig: usize,
        result: seqpeeq_core::Result<Measure>,
    },
    /// A survey of contigs has ended, cancelled or not.
    Surveyed {
        dataset: u64,
        /// The survey's own progress, which tells it from a later one.
        progress: Arc<Progress>,
    },
    /// A read's mate and parts, fetched for the axis views of its name.
    Gather {
        dataset: u64,
        name: String,
        result: seqpeeq_core::Result<Vec<Read>>,
    },
    /// The records of the names searched for.
    Search {
        dataset: u64,
        names: Vec<String>,
        result: seqpeeq_core::Result<Vec<Read>>,
        /// The search's own progress, which tells it from a later one.
        progress: Arc<Progress>,
    },
    /// Where a jump read from the BAM landed.
    Jump {
        dataset: u64,
        contig: usize,
        from: u64,
        dir: Direction,
        want: Stretch,
        result: seqpeeq_core::Result<Option<u64>>,
        /// The jump's own progress, which tells it from an identical one
        /// asked again.
        progress: Arc<Progress>,
    },
}

/// Alignments of up to this many residues are counted for conservation at
/// once, which takes a few milliseconds; larger ones on a worker thread.
pub const INLINE_CELLS: usize = 4_000_000;

/// The command that is running in the background.
pub struct Busy {
    /// What it is doing, such as `opening a.fa`.
    pub label: String,
    pub progress: Arc<Progress>,
    /// Whether the visible tab should move to the current file when it ends.
    follow: bool,
    /// Whether it came from the queue rather than from the user just now.
    queued: bool,
}

/// The clade color of each row of one state of an alignment.
struct RowColors {
    /// What they were worked out for: the tree, its revision, when it was
    /// last colored, and the alignment's revision.
    key: (u64, u64, u64, u64),
    rows: Vec<Option<CladeColor>>,
}

pub struct App {
    pub session: Session,
    pub mode: Mode,
    /// The last outcome or error, shown on the bottom line.
    pub status: String,
    /// Index of the dataset whose tab is shown.
    pub active: usize,
    pub show_log: bool,
    pub quit: bool,
    /// The command running in the background, if any. Until it ends, every
    /// other command is refused.
    pub busy: Option<Busy>,
    /// Work waiting for the event loop to hand to a thread.
    pub outbox: Vec<Request>,
    /// Commands waiting for the session to be free, oldest first.
    pub queue: VecDeque<Command>,
    /// The size of the terminal.
    pub screen: Size,
    /// Where the user is in each open alignment, by [`Dataset::id`].
    ///
    /// [`Dataset::id`]: seqpeeq_core::Dataset::id
    pub views: HashMap<u64, MsaView>,
    /// Where the user is in each open tree, by [`Dataset::id`].
    pub trees: HashMap<u64, TreeView>,
    /// The clade color of each row of an alignment linked to a tree with
    /// colored clades, by [`Dataset::id`].
    row_colors: HashMap<u64, RowColors>,
    /// Counts the times `C` was pressed, to tell which tree was last.
    colorings: u64,
    /// The largest alignment, in residues, to count on the spot.
    pub inline_cells: usize,
    /// The newest count of each alignment's columns, by [`Dataset::id`].
    pub conserved: HashMap<u64, Conservation>,
    /// The count running in the background: the dataset, the revision
    /// being counted, and its progress.
    pub counting: Option<(u64, u64, Arc<Progress>)>,
    /// The newest summary of each alignment, by [`Dataset::id`].
    pub summaries: HashMap<u64, Summary>,
    /// The summary being made in the background: the dataset, the
    /// revision, and its progress.
    pub summarising: Option<(u64, u64, Arc<Progress>)>,
    /// What each alignment with a target is compared with, by
    /// [`Dataset::id`].
    pub compared: HashMap<u64, Compared>,
    /// The comparison running in the background: the dataset, the
    /// revision, and its progress.
    pub comparing: Option<(u64, u64, Arc<Progress>)>,
    /// The search for grouping sites running in the background.
    pub grouping: Option<Grouping>,
    /// Where the user is in each open BAM, by [`Dataset::id`].
    pub bams: HashMap<u64, BamView>,
    /// Each contig's coverage, by dataset and contig: whole once its pass
    /// has finished (kept for the session), partial while it runs.
    pub passes: HashMap<(u64, usize), Coverage>,
    /// The coverage pass running: dataset, contig and progress.
    pub passing: Option<(u64, usize, Arc<Progress>)>,
    /// Passes that failed, not to be tried again.
    pub pass_failed: HashSet<(u64, usize)>,
    /// What is known of the coverage of each open BAM's contigs, by
    /// [`Dataset::id`].
    pub surveys: HashMap<u64, Survey>,
    /// The window being read for a BAM view.
    pub reading: Option<bam::Reading>,
    /// A drag across a BAM's reads, while the button is held.
    pub bam_drag: Option<bam::BamDrag>,
    /// The span of the column pressed on the ruler band, for a drag there
    /// to mark a stretch.
    pub ruler_drag: Option<(u64, u64)>,
    /// The jump reading the BAM.
    pub jumping: Option<bam::Jumping>,
    /// The last window that failed to read, not to be asked for again.
    pub window_failed: Option<(u64, Want)>,
    /// What each open BAM has been searched for, by [`Dataset::id`].
    pub searches: HashMap<u64, axis::Searches>,
    /// Gathers running: the dataset, the read's name and the progress.
    pub gathering: Vec<(u64, String, Arc<Progress>)>,
    /// Lines entered on the command line.
    history: History,
    /// Whether a button went down on the grid and is still held, so that
    /// mouse movement is a drag across it.
    dragging: bool,
    /// Whether that button is the right one, picking sequences or columns:
    /// the run it picks is kept as picks when it comes up.
    picking: bool,
    /// The band of a wrapped grid the drag started in. The drag stays in
    /// it: past any of its edges, the screen moves on.
    drag_band: u16,
}

impl App {
    pub fn new(session: Session) -> App {
        App {
            session,
            mode: Mode::Normal,
            status: String::new(),
            active: 0,
            show_log: false,
            quit: false,
            busy: None,
            outbox: Vec::new(),
            queue: VecDeque::new(),
            screen: Size::new(80, 24),
            views: HashMap::new(),
            trees: HashMap::new(),
            row_colors: HashMap::new(),
            colorings: 0,
            inline_cells: INLINE_CELLS,
            conserved: HashMap::new(),
            counting: None,
            summaries: HashMap::new(),
            summarising: None,
            compared: HashMap::new(),
            comparing: None,
            grouping: None,
            bams: HashMap::new(),
            passes: HashMap::new(),
            passing: None,
            pass_failed: HashSet::new(),
            surveys: HashMap::new(),
            reading: None,
            jumping: None,
            bam_drag: None,
            ruler_drag: None,
            window_failed: None,
            searches: HashMap::new(),
            gathering: Vec::new(),
            history: History::default(),
            dragging: false,
            drag_band: 0,
            picking: false,
        }
    }

    /// Add a command to run when the session is free.
    pub fn enqueue(&mut self, cmd: Command) {
        self.queue.push_back(cmd);
    }

    /// Called once per turn of the event loop: start queued commands while
    /// nothing is running.
    pub fn pump(&mut self) {
        self.sync_views();
        self.rescale();
        while self.busy.is_none() {
            let Some(cmd) = self.queue.pop_front() else {
                break;
            };
            let ran = self.run_command(cmd);
            if let Some(busy) = &mut self.busy {
                busy.queued = true;
            }
            self.report(ran, true);
        }
        // First: without a target other colors are drawn, which need counts.
        self.refresh_comparison();
        self.refresh_shades();
        self.refresh_sites();
        self.refresh_conservation();
        self.refresh_summary();
    }

    /// Make sure the visible alignment has, or is getting, a summary of the
    /// state it is in, while its lines hold several sequences. It waits for
    /// a count of exactly that state.
    fn refresh_summary(&mut self) {
        // Differences from a target are drawn from the comparison instead.
        let wanted = self.colouring() != Colouring::Differences;
        let current = self
            .session
            .datasets()
            .get(self.active)
            .and_then(|dataset| {
                let (alignment, view) = (dataset.msa()?, self.views.get(&dataset.id)?);
                (wanted
                    && view.zoom > 0
                    && alignment.is_aligned()
                    && summary_block(alignment.rows(), alignment.cols()).is_some())
                .then_some((dataset.id, alignment.revision()))
            });
        if let Some((id, revision, progress)) = &self.summarising
            && current != Some((*id, *revision))
        {
            progress.cancel();
            self.summarising = None;
        }
        let Some(dataset) = self.session.datasets().get(self.active) else {
            return;
        };
        let (Some(alignment), Some(view)) = (dataset.msa(), self.views.get(&dataset.id)) else {
            return;
        };
        // Drawn from at every level of the overview: a line's score, or a
        // cell of many columns, read straight from the file costs the
        // whole row on every frame.
        let too_many = summary_block(alignment.rows(), alignment.cols()).is_none();
        if !wanted || view.zoom == 0 || !alignment.is_aligned() || too_many {
            return;
        }
        let (id, revision) = (dataset.id, alignment.revision());
        if self
            .summaries
            .get(&id)
            .is_some_and(|summary| summary.revision() == revision)
        {
            return;
        }
        let Some(conserved) = self
            .conserved
            .get(&id)
            .filter(|found| found.revision() == revision)
        else {
            return;
        };
        if alignment.rows().saturating_mul(alignment.cols()) <= self.inline_cells {
            if let Some(summary) = alignment.view().summary(conserved, &Progress::new()) {
                self.summaries.insert(id, summary);
            }
            return;
        }
        if let Some((summarising, of, progress)) = &self.summarising {
            if (*summarising, *of) == (id, revision) {
                return;
            }
            // A summary of a state that is no longer shown is wasted work.
            progress.cancel();
        }
        let progress = Arc::new(Progress::new());
        self.summarising = Some((id, revision, Arc::clone(&progress)));
        self.outbox.push(Request::Summarise {
            dataset: id,
            view: alignment.view().clone(),
            conserved: conserved.clone(),
            progress,
        });
    }

    /// Make sure the visible alignment has, or is getting, a count of its
    /// columns for the state it is in, if its colouring needs one.
    fn refresh_conservation(&mut self) {
        let Some(dataset) = self.session.datasets().get(self.active) else {
            return;
        };
        let (Some(alignment), Some(view)) = (dataset.msa(), self.views.get(&dataset.id)) else {
            return;
        };
        // The overview's colours and scores need the count, whatever the
        // grid's colouring, unless they are of differences from a target.
        let counted = match self.colouring() {
            Colouring::Conserved => true,
            Colouring::Differences => false,
            Colouring::Residue | Colouring::Plain => view.zoom > 0,
        };
        if !counted || !alignment.is_aligned() {
            return;
        }
        let (id, revision) = (dataset.id, alignment.revision());
        if self
            .conserved
            .get(&id)
            .is_some_and(|found| found.revision() == revision)
        {
            return;
        }
        if alignment.rows().saturating_mul(alignment.cols()) <= self.inline_cells {
            if let Some(found) = alignment.view().conservation(&Progress::new()) {
                self.conserved.insert(id, found);
            }
            return;
        }
        if let Some((counting, of, progress)) = &self.counting {
            if (*counting, *of) == (id, revision) {
                return;
            }
            // A count of a state that is no longer shown is wasted work.
            progress.cancel();
        }
        let progress = Arc::new(Progress::new());
        self.counting = Some((id, revision, Arc::clone(&progress)));
        self.outbox.push(Request::Conserve {
            dataset: id,
            view: alignment.view().clone(),
            progress,
        });
    }

    /// The count to shade the visible alignment with, if there is one that
    /// fits it: of the state shown, or of an earlier state of the same
    /// width, which is close enough to show while the new count runs.
    pub fn conservation(&self) -> Option<&Conservation> {
        let dataset = self.session.datasets().get(self.active)?;
        let alignment = dataset.msa()?;
        self.conserved
            .get(&dataset.id)
            .filter(|found| found.cols() == alignment.cols())
    }

    /// The summary to draw the visible alignment's lines of several
    /// sequences from: of the state shown, or of an earlier state of the
    /// same shape, which is close enough to show while the new one is made.
    pub fn summary(&self) -> Option<&Summary> {
        let dataset = self.session.datasets().get(self.active)?;
        let alignment = dataset.msa()?;
        self.summaries.get(&dataset.id).filter(|summary| {
            summary.rows() == alignment.rows() && summary.cols() == alignment.cols()
        })
    }

    /// The zoom levels for the visible alignment on this screen. Only the
    /// grid when the alignment fits it whole, or is unaligned.
    pub fn levels(&self) -> Vec<Scale> {
        let (Some(aln), Some(grid), Some(overview)) = (
            self.shape(),
            ui::plain_shape(self),
            ui::overview_shape(self),
        ) else {
            return vec![Scale::ONE];
        };
        let aligned = self
            .alignment()
            .is_some_and(|(alignment, _)| alignment.is_aligned());
        let fits = aln.rows <= grid.rows && aln.cols <= grid.cols;
        if !aligned || fits {
            return vec![Scale::ONE];
        }
        zoom::levels(aln, overview, summary_block(aln.rows, aln.cols))
    }

    /// Keep the visible view's zoom level among the levels there are, and
    /// its scale the level's.
    fn rescale(&mut self) {
        let levels = self.levels();
        let aln = self.shape();
        if let Some(view) = self.view_mut() {
            view.zoom = view.zoom.min(levels.len() - 1);
            let scale = levels[view.zoom];
            // The ends of a run go to the starts of their lines, which adds
            // and drops rows. Beside a target that would change the group,
            // and so the sites, so the rows of the run are picked instead.
            if let Some(aln) = aln
                && view.scale.rows != scale.rows
                && view.target.is_some()
                && view.select.is_some_and(|run| run.kind == SelKind::Rows)
            {
                view.fold(aln);
            }
            if view.scale != scale {
                view.scale = scale;
                view.snap();
            }
        }
    }

    /// `-`, `+` and `z`: go to another zoom level, centred on the cursor.
    fn zoom(&mut self, key: KeyCode) {
        let Some((alignment, view)) = self.alignment() else {
            return;
        };
        let zooming_out = matches!(key, KeyCode::Char('-' | 'z'));
        if zooming_out && !alignment.is_aligned() {
            self.status = "error: the overview needs sequences of one length".to_string();
            return;
        }
        let last = self.levels().len() - 1;
        if zooming_out && last == 0 {
            self.status = "the whole alignment already fits on screen".to_string();
            return;
        }
        let zoom = match key {
            KeyCode::Char('-') => (view.zoom + 1).min(last),
            KeyCode::Char('z') if view.zoom == 0 => last,
            KeyCode::Char('z') => 0,
            _ => view.zoom.saturating_sub(1),
        };
        if zoom == view.zoom {
            return;
        }
        // Zooming in on a cell that holds the site last gone to is to see it.
        let site = view
            .site_under_cursor()
            .filter(|_| !zooming_out || zoom == 0);
        if let Some(view) = self.view_mut() {
            view.zoom = zoom;
        }
        self.rescale();
        let (Some(aln), screen) = (self.shape(), self.screen_shape()) else {
            return;
        };
        if let Some(view) = self.view_mut() {
            if site.is_some() {
                view.move_to(None, site, aln);
            }
            view.centre(screen, aln);
        }
    }

    /// Ask every job running in the background to stop.
    pub fn cancel_jobs(&self) {
        if let Some(busy) = &self.busy {
            busy.progress.cancel();
        }
        for (_, _, progress) in [&self.counting, &self.summarising, &self.comparing]
            .into_iter()
            .flatten()
        {
            progress.cancel();
        }
        if let Some(grouping) = &self.grouping {
            grouping.progress.cancel();
        }
        if let Some((_, _, progress)) = &self.passing {
            progress.cancel();
        }
        for (_, progress) in self.surveys.values().filter_map(|s| s.running.as_ref()) {
            progress.cancel();
        }
        if let Some(reading) = &self.reading {
            reading.progress.cancel();
        }
        if let Some(jumping) = &self.jumping {
            jumping.progress.cancel();
        }
        for (_, _, progress) in &self.gathering {
            progress.cancel();
        }
        for (_, progress) in self.searches.values().filter_map(|s| s.running.as_ref()) {
            progress.cancel();
        }
    }

    /// Take in work a thread has finished.
    pub fn handle_done(&mut self, done: Done) {
        match done {
            Done::Command(finished) => {
                let Some(busy) = self.busy.take() else {
                    return;
                };
                let stamps = self.order_stamps();
                let mut ended = self.session.finish(finished);
                if let (Ok(outcome), Some(dropped)) = (&mut ended, self.unselect_moved(&stamps)) {
                    outcome.message.push_str(dropped);
                }
                // A queued open does not take the tab from a prompt, a
                // pending fill, a question or a typed run: those were aimed
                // at the file on screen and must land on it.
                let pending = !matches!(
                    self.mode,
                    Mode::Normal | Mode::Help(_) | Mode::CommandHelp(_)
                );
                if ended.is_ok()
                    && busy.follow
                    && !(busy.queued && pending)
                    && let Some(current) = self.session.current()
                {
                    self.focus(current);
                }
                self.report(ended.map(|outcome| Some(outcome.message)), busy.queued);
            }
            Done::Conservation { dataset, result } => {
                // A cancelled count has nothing to say; whatever cancelled
                // it has already asked for the count it wants.
                let Some(found) = result else {
                    return;
                };
                if self
                    .counting
                    .as_ref()
                    .is_some_and(|(id, of, _)| (*id, *of) == (dataset, found.revision()))
                {
                    self.counting = None;
                }
                // Kept only if the alignment is still in the state counted.
                let datasets = self.session.datasets().iter();
                let now = datasets
                    .filter(|open| open.id == dataset)
                    .find_map(Dataset::msa)
                    .map(Alignment::revision);
                if now == Some(found.revision()) {
                    self.conserved.insert(dataset, found);
                }
            }
            Done::Comparison { dataset, result } => self.comparison_done(dataset, result),
            Done::Group {
                dataset,
                result,
                progress,
            } => self.group_done(dataset, result, &progress),
            Done::Window {
                dataset,
                generation,
                result,
            } => self.window_done(dataset, generation, result.map(|loaded| *loaded)),
            Done::Pass {
                dataset,
                contig,
                coverage,
                finished,
            } => self.pass_done(dataset, contig, coverage, finished),
            Done::Measured {
                dataset,
                contig,
                result,
            } => self.contig_measured(dataset, contig, result),
            Done::Surveyed { dataset, progress } => self.survey_done(dataset, &progress),
            Done::Jump {
                dataset,
                contig,
                from,
                dir,
                want,
                result,
                progress,
            } => self.jump_done(dataset, (contig, from, dir, want), result, &progress),
            Done::Gather {
                dataset,
                name,
                result,
            } => self.gather_done(dataset, &name, result),
            Done::Search {
                dataset,
                names,
                result,
                progress,
            } => self.search_done(dataset, names, result, &progress),
            Done::Summary { dataset, result } => {
                let Some(summary) = result else {
                    return;
                };
                if self
                    .summarising
                    .as_ref()
                    .is_some_and(|(id, of, _)| (*id, *of) == (dataset, summary.revision()))
                {
                    self.summarising = None;
                }
                // Kept only if the alignment is still in the state summarised.
                let datasets = self.session.datasets().iter();
                let now = datasets
                    .filter(|open| open.id == dataset)
                    .find_map(Dataset::msa)
                    .map(Alignment::revision);
                if now == Some(summary.revision()) {
                    self.summaries.insert(dataset, summary);
                }
            }
        }
    }

    pub fn resize(&mut self, size: Size) {
        if size != self.screen {
            self.screen = size;
            self.reveal();
        }
    }

    /// The alignment on the visible tab and where the user is in it.
    pub fn alignment(&self) -> Option<(&Alignment, &MsaView)> {
        let dataset = self.session.datasets().get(self.active)?;
        Some((dataset.msa()?, self.views.get(&dataset.id)?))
    }

    /// The size of the alignment on the visible tab.
    fn shape(&self) -> Option<Shape> {
        let (alignment, _) = self.alignment()?;
        Some(Shape::of(alignment))
    }

    /// Each open alignment's dataset id and revision.
    fn alignment_revisions(&self) -> Vec<(u64, u64)> {
        self.session
            .datasets()
            .iter()
            .filter_map(|d| Some((d.id, d.msa()?.revision())))
            .collect()
    }

    /// Each alignment's id and order stamp, to see whose rows moved.
    fn order_stamps(&self) -> Vec<(u64, u64)> {
        self.session
            .datasets()
            .iter()
            .filter_map(|d| Some((d.id, d.msa()?.order_stamp())))
            .collect()
    }

    /// Let go of the selection on every alignment whose rows were
    /// reordered or deleted since `before` was taken: it named rows by
    /// place. So do a rename prompt and a fill waiting for its character
    /// on the visible tab; returns what the status line should add then.
    fn unselect_moved(&mut self, before: &[(u64, u64)]) -> Option<&'static str> {
        let visible = self.session.datasets().get(self.active).map(|d| d.id);
        let mut dropped = None;
        for (id, stamp) in self.order_stamps() {
            let moved = before.iter().any(|&(was, old)| was == id && old != stamp);
            if !moved {
                continue;
            }
            if let Some(view) = self.views.get_mut(&id) {
                view.clear_selection();
            }
            if Some(id) != visible {
                continue;
            }
            dropped = match &self.mode {
                Mode::Prompt(prompt) if matches!(prompt.kind, PromptKind::Rename { .. }) => {
                    Some("; rows moved, so the rename was dropped")
                }
                Mode::FillChar => Some("; rows moved, so the fill was dropped"),
                _ => continue,
            };
            self.mode = Mode::Normal;
        }
        dropped
    }

    fn view_mut(&mut self) -> Option<&mut MsaView> {
        let dataset = self.session.datasets().get(self.active)?;
        self.views.get_mut(&dataset.id)
    }

    /// How many rows and columns of residues are on screen.
    fn screen_shape(&self) -> Shape {
        match ui::grid_of(self) {
            Some(layout) => ui::grid::screen_shape(&layout),
            None => Shape { rows: 0, cols: 0 },
        }
    }

    /// The tree on the visible tab and where the user is in it.
    pub fn tree(&self) -> Option<(&Dataset, &TreeDoc, &TreeView)> {
        let dataset = self.session.datasets().get(self.active)?;
        Some((dataset, dataset.tree()?, self.trees.get(&dataset.id)?))
    }

    fn tree_view_mut(&mut self) -> Option<(&TreeDoc, &mut TreeView)> {
        let dataset = self.session.datasets().get(self.active)?;
        Some((dataset.tree()?, self.trees.get_mut(&dataset.id)?))
    }

    /// The rows the tree view of dataset `id` has on screen.
    fn tree_height(&self, id: u64) -> Option<usize> {
        let doc = self.session.dataset(id)?.tree()?;
        let view = self.trees.get(&id)?;
        let screen = ratatui::layout::Rect::new(0, 0, self.screen.width, self.screen.height);
        let body = ui::regions(self, screen).body;
        Some(ui::tree::tree_layout(body, doc, view).rows.height as usize)
    }

    /// Keep one view per open tree, fitted to the screen and following
    /// every edit, undo and redo of its tree.
    fn sync_trees(&mut self) {
        let ids: Vec<u64> = self
            .session
            .datasets()
            .iter()
            .filter(|d| d.tree().is_some())
            .map(|d| d.id)
            .collect();
        self.trees.retain(|id, _| ids.contains(id));
        for id in ids {
            // The counts walk every tip: work them out again only when the
            // tree or its alignment has changed.
            let key = self.session.link_of(id).and_then(|aln| {
                let tree = self.session.dataset(id)?.tree()?.revision();
                let msa = self.session.dataset(aln)?.msa()?.revision();
                Some((tree, aln, msa))
            });
            let link = match self.trees.get(&id) {
                Some(view) if view.link_key == key => view.link,
                _ => self.session.link_summary(id),
            };
            let fresh = !self.trees.contains_key(&id);
            let Some(doc) = self.session.dataset(id) else {
                continue;
            };
            let Some(doc) = doc.tree() else {
                continue;
            };
            if fresh {
                let mut view = TreeView::new(doc.tree());
                view.revision = doc.revision();
                view.collapse(doc);
                self.trees.insert(id, view);
            } else if let Some(view) = self.trees.get_mut(&id)
                && view.revision != doc.revision()
            {
                // Follow the edit before measuring: the layout reads the
                // rows, which may hold nodes the edit removed.
                view.collapse(doc);
                let short = view.short.clone();
                let (tree, facts) = drawn(doc, short.as_deref());
                view.repair(tree, facts, doc.revision());
                view.measure(doc);
                let hidden = view.clades.locate(doc.tree(), doc.facts());
                if hidden > 0 {
                    let colors = if hidden == 1 { "color" } else { "colors" };
                    self.status
                        .push_str(&format!("; {hidden} clade {colors} hidden"));
                }
            }
            let height = self.tree_height(id).unwrap_or(1);
            let doc = self.session.dataset(id);
            let (Some(doc), Some(view)) = (doc.and_then(Dataset::tree), self.trees.get_mut(&id))
            else {
                continue;
            };
            view.link = link;
            view.link_key = key;
            let short = view.short.clone();
            let (tree, facts) = drawn(doc, short.as_deref());
            if fresh {
                // The cursor starts on the first row.
                view.refit(tree, facts, height);
                if let Some(first) = view.rows.first() {
                    view.cursor = first.node;
                }
                view.refit(tree, facts, height);
            } else if view.height != height {
                view.refit(tree, facts, height);
            }
        }
        self.sync_row_colors();
    }

    /// Keep the rows of each linked alignment in the colors of their tips,
    /// working them out again only when either file or the colors change.
    /// Of several trees linked to one alignment, the last colored counts.
    fn sync_row_colors(&mut self) {
        let App {
            session,
            trees,
            row_colors,
            ..
        } = self;
        let mut colored: HashMap<u64, (u64, u64)> = HashMap::new();
        for (&id, view) in trees.iter().filter(|(_, view)| !view.clades.is_empty()) {
            if let Some(alignment) = session.link_of(id) {
                let last = colored.entry(alignment).or_default();
                *last = (*last).max((view.colored_at, id));
            }
        }
        row_colors.retain(|id, _| colored.contains_key(id));
        for (id, (colored_at, tree_id)) in colored {
            let (Some(alignment), Some(doc)) = (
                session.dataset(id).and_then(Dataset::msa),
                session.dataset(tree_id).and_then(Dataset::tree),
            ) else {
                continue;
            };
            let key = (tree_id, doc.revision(), colored_at, alignment.revision());
            if row_colors.get(&id).is_some_and(|known| known.key == key) {
                continue;
            }
            let matched = NameMatch::with_ids(alignment, session.matches_ids());
            let (tree, clades) = (doc.tree(), &trees[&tree_id].clades);
            let mut rows = vec![None; alignment.rows()];
            for tip in tree.tips() {
                if let Some(color) = clades.color(tip) {
                    for &row in matched.rows(tree.label(tip).unwrap_or_default()) {
                        rows[row] = Some(color);
                    }
                }
            }
            row_colors.insert(id, RowColors { key, rows });
        }
    }

    /// The clade color of each row of the visible alignment; empty when no
    /// tree colors it.
    pub fn row_colors(&self) -> &[Option<CladeColor>] {
        self.alignment()
            .and_then(|(alignment, _)| {
                let id = self.session.datasets()[self.active].id;
                let known = self.row_colors.get(&id)?;
                (known.key.3 == alignment.revision()).then_some(&known.rows[..])
            })
            .unwrap_or_default()
    }

    /// Scroll the visible alignment just enough to show its cursor.
    fn reveal(&mut self) {
        self.sync_trees();
        self.rescale();
        let screen = self.screen_shape();
        if let Some(view) = self.view_mut() {
            view.reveal(screen);
        }
    }

    /// Keep one view per open alignment, each inside its alignment: files
    /// are opened and closed, and edits can shrink what a view points into.
    fn sync_views(&mut self) {
        let mut open = Vec::new();
        for dataset in self.session.datasets() {
            if let Some(alignment) = dataset.msa() {
                let view = self.views.entry(dataset.id).or_insert_with(MsaView::new);
                view.clamp(Shape {
                    rows: alignment.rows(),
                    cols: alignment.cols(),
                });
                open.push(dataset.id);
            }
        }
        self.views.retain(|id, _| open.contains(id));
        self.sync_trees();
        self.sync_bams();
        self.conserved.retain(|id, _| open.contains(id));
        self.summaries.retain(|id, _| open.contains(id));
        self.compared.retain(|id, _| open.contains(id));
        self.stop_grouping(|grouping| !open.contains(&grouping.dataset()));
        for job in [
            &mut self.counting,
            &mut self.summarising,
            &mut self.comparing,
        ] {
            if let Some((id, _, progress)) = job
                && !open.contains(id)
            {
                progress.cancel();
                *job = None;
            }
        }
    }

    /// Background work is running, so the screen should be redrawn soon to
    /// show progress.
    pub fn wants_tick(&self) -> bool {
        self.busy.is_some()
            || self.counting.is_some()
            || self.summarising.is_some()
            || self.comparing.is_some()
            || self.grouping.is_some()
            || self.passing.is_some()
            || self.surveys.values().any(|s| s.running.is_some())
            || self.reading.is_some()
            || self.jumping.is_some()
            || !self.gathering.is_empty()
            || self.searches.values().any(|s| s.running.is_some())
            || self.bam_drag.as_ref().is_some_and(|d| d.edge != (0, 0))
    }

    /// Show how a command went. `None` means it is running in the
    /// background. A queued command never replaces an error on screen:
    /// several run in a row at start-up, and a failure among them must
    /// still be there to read when they are done.
    fn report(&mut self, ran: seqpeeq_core::Result<Option<String>>, queued: bool) {
        let text = match ran {
            Ok(Some(message)) => message,
            Ok(None) => match &self.busy {
                Some(busy) => format!("{}…", busy.label),
                None => return,
            },
            Err(Error::Cancelled) => "cancelled".to_string(),
            // Nothing more can be logged, so nothing more will be done;
            // say how to get the work out all the same.
            Err(error @ Error::Log { .. }) => {
                format!("error: {error}; :rescue FILE still writes the file")
            }
            Err(error) => format!("error: {error}"),
        };
        if !(queued && self.status.starts_with("error:")) {
            self.status = text;
        }
        self.sync_views();
    }

    pub fn handle_event(&mut self, event: &Event) {
        match event {
            Event::Key(key) if key.kind == KeyEventKind::Press => self.handle_key(key),
            Event::Mouse(mouse) => self.handle_mouse(mouse),
            Event::Paste(text) => self.handle_paste(text),
            Event::Resize(width, height) => self.resize(Size::new(*width, *height)),
            _ => {}
        }
        // Tabs, the log pane and the status line change the rows a tree has.
        self.sync_trees();
    }

    fn handle_key(&mut self, key: &KeyEvent) {
        let ctrl = key.modifiers.contains(KeyModifiers::CONTROL);
        if ctrl && key.code == KeyCode::Char('c') {
            self.quit = true;
            return;
        }
        // The filter of the list of reads aligning elsewhere takes every
        // key while it is typed.
        if matches!(self.mode, Mode::Normal) && !ctrl && self.typing_filter() {
            return self.list_key(key);
        }
        match &mut self.mode {
            Mode::Normal if ctrl => {}
            Mode::Normal => match key.code {
                // Esc lets go of the selection if there is one; otherwise it
                // stops the work running in the background.
                KeyCode::Esc => {
                    self.bam_drag = None;
                    if self.bam_esc() {
                        return;
                    }
                    if let Some((_, view)) = self
                        .bam_mut()
                        .filter(|(_, view)| view.readout || view.gene_details.is_some())
                    {
                        view.readout = false;
                        view.gene_details = None;
                        return;
                    }
                    if let Some((_, view)) = self.tree_view_mut()
                        && !view.picked.is_empty()
                    {
                        view.picked.clear();
                    } else if let Some(view) = self.view_mut().filter(|view| view.has_selection()) {
                        view.clear_selection();
                    } else if let Some((_, view)) = self
                        .bam_mut()
                        .filter(|(_, view)| !view.selected.is_empty() || view.stretch().is_some())
                    {
                        view.selected.clear();
                        view.clear_stretch();
                    } else if let Some(jumping) = &self.jumping {
                        jumping.progress.cancel();
                        self.status = "cancelling the jump…".to_string();
                    } else if self.cancel_search() {
                        // Said so on the status line.
                    } else if let Some(busy) = &self.busy {
                        busy.progress.cancel();
                        self.status = "cancelling…".to_string();
                    }
                }
                KeyCode::Char('q') => self.ask_quit(),
                KeyCode::Char(':') => self.open_prompt(PromptKind::Command, ""),
                KeyCode::Char('?') => self.mode = Mode::Help(Scroll::default()),
                KeyCode::Char('L') => self.show_log = !self.show_log,
                KeyCode::Tab => self.step_tab(1),
                KeyCode::BackTab => self.step_tab(-1),
                _ if self.tree().is_some() => self.tree_key(key),
                _ if self.bam().is_some() => self.bam_key(key),
                _ => self.grid_key(key),
            },
            Mode::Prompt(prompt) => match key.code {
                KeyCode::Esc => self.mode = Mode::Normal,
                KeyCode::Backspace if prompt.line.text().is_empty() => self.mode = Mode::Normal,
                KeyCode::Enter => {
                    let Mode::Prompt(prompt) = std::mem::replace(&mut self.mode, Mode::Normal)
                    else {
                        unreachable!("the mode was just matched");
                    };
                    self.submit(prompt);
                }
                KeyCode::Tab | KeyCode::BackTab if matches!(prompt.kind, PromptKind::Command) => {
                    let names: Vec<String> = self
                        .session
                        .datasets()
                        .iter()
                        .filter(|d| d.msa().is_some())
                        .filter_map(|d| Some(d.path.file_name()?.to_string_lossy().into_owned()))
                        .collect();
                    let step = if key.code == KeyCode::Tab { 1 } else { -1 };
                    complete(prompt, &names, step);
                }
                KeyCode::Tab if matches!(prompt.kind, PromptKind::Goto) => self.goto_tab(),
                KeyCode::Up if matches!(prompt.kind, PromptKind::Command) => {
                    prompt.completing = None;
                    if let Some(older) = self.history.older(prompt.line.text()) {
                        prompt.line.set(older);
                    }
                }
                KeyCode::Down if matches!(prompt.kind, PromptKind::Command) => {
                    prompt.completing = None;
                    if let Some(newer) = self.history.newer() {
                        prompt.line.set(newer);
                    }
                }
                _ => {
                    prompt.completing = None;
                    prompt.line.key(key);
                }
            },
            Mode::Edit(_) if ctrl => {}
            Mode::Edit(Typing::Replace) => self.edit_key(key),
            Mode::Edit(Typing::Insert) => self.insert_key(key),
            Mode::FillChar => {
                self.mode = Mode::Normal;
                if let (KeyCode::Char(with), false) = (key.code, ctrl) {
                    self.fill(with);
                }
            }
            Mode::Confirm(confirm) => {
                let confirm = *confirm;
                self.mode = Mode::Normal;
                let yes = matches!(key.code, KeyCode::Char('y' | 'Y'));
                match confirm {
                    Confirm::Quit if yes => self.quit = true,
                    Confirm::Quit => self.status = "not quitting".to_string(),
                    Confirm::Close if yes => self.act(Command::Close),
                    Confirm::Close => self.status = "not closed".to_string(),
                }
            }
            Mode::Help(scroll) => match key.code {
                KeyCode::Esc | KeyCode::Char('q' | '?') => self.mode = Mode::Normal,
                code => match scroll_key(code, scroll) {
                    Some(at) => scroll.at = at,
                    None => self.mode = Mode::Normal,
                },
            },
            Mode::CommandHelp(help) => match key.code {
                KeyCode::Esc | KeyCode::Enter | KeyCode::Char('q' | '?') => {
                    self.mode = Mode::Normal;
                }
                code => {
                    if let Some(at) = scroll_key(code, &help.scroll) {
                        help.scroll.at = at;
                    }
                }
            },
            Mode::Contigs(_) => self.contigs_key(key),
            Mode::Links(_) => self.links_key(key),
        }
    }

    /// The names of the open files that have edits not written to a
    /// file.
    pub fn unwritten(&self) -> Vec<String> {
        let titles = ui::tab_titles(self);
        let datasets = self.session.datasets().iter();
        datasets
            .zip(titles)
            .filter(|(dataset, _)| dataset.is_modified())
            .map(|(_, title)| title)
            .collect()
    }

    /// Quit, asking first if that would lose edits or stop a running job.
    fn ask_quit(&mut self) {
        if self.unwritten().is_empty() && self.busy.is_none() {
            self.quit = true;
        } else {
            self.mode = Mode::Confirm(Confirm::Quit);
        }
    }

    /// Run a command built from a gesture and show how it went.
    fn act(&mut self, cmd: Command) {
        let ran = self.run_command(cmd);
        self.report(ran, false);
        self.reveal();
    }

    /// Look for `pattern` in the sequence names and go to the first match
    /// at or after the cursor. A search that fails leaves the last one be.
    fn search(&mut self, pattern: &str) {
        if pattern.is_empty() {
            return;
        }
        if self.tree().is_some() {
            return self.tree_search(Some(pattern), true);
        }
        let Some((alignment, view)) = self.alignment() else {
            return;
        };
        let search = match alignment.find_names(pattern) {
            Ok(matches) if matches.is_empty() => {
                self.status = format!("error: no sequence name matches '{pattern}'");
                return;
            }
            Ok(matches) => Search {
                pattern: pattern.to_string(),
                matches,
                revision: alignment.revision(),
                names: None,
            },
            Err(error) => {
                self.status = format!("error: {error}");
                return;
            }
        };
        let found = search.step(view.cursor.row, true, true);
        if let Some(view) = self.view_mut() {
            view.search = Some(search);
        }
        self.go_to_match(found);
    }

    /// `n` and `N`: go to the next or the previous match.
    fn search_step(&mut self, forward: bool) {
        if self.tree().is_some() {
            return self.tree_search(None, forward);
        }
        let Some((alignment, view)) = self.alignment() else {
            return;
        };
        let Some(search) = &view.search else {
            self.status = "error: nothing to search for; press / first".to_string();
            return;
        };
        // Rows have moved if the alignment changed: look again.
        let fresh = if search.revision == alignment.revision() {
            None
        } else {
            Some(Search {
                pattern: search.pattern.clone(),
                matches: search.rows_in(alignment, self.session.matches_ids()),
                revision: alignment.revision(),
                names: search.names.clone(),
            })
        };
        // Step from the match last gone to while the cursor is still on
        // its line, so that `n` moves on past it.
        let line = view.cursor.row..view.cursor.row + view.scale.rows;
        let row = match view.found {
            Some(at) if fresh.is_none() && line.contains(&at) => at,
            _ => view.cursor.row,
        };
        let Some(view) = self.view_mut() else {
            return;
        };
        if let Some(fresh) = fresh {
            view.search = Some(fresh);
        }
        let found = view
            .search
            .as_ref()
            .and_then(|search| search.step(row, forward, false));
        self.go_to_match(found);
    }

    /// Put the cursor on a match and say which one it is; or say there is
    /// none.
    fn go_to_match(&mut self, found: Option<(usize, usize)>) {
        let (Some((alignment, view)), Some(aln)) = (self.alignment(), self.shape()) else {
            return;
        };
        let Some(search) = &view.search else {
            return;
        };
        let Some((index, row)) = found else {
            self.status = format!("error: no sequence name matches '{}'", search.pattern);
            return;
        };
        self.status = format!(
            "match {} of {}: {}",
            index + 1,
            search.matches.len(),
            alignment.name(row)
        );
        if let Some(view) = self.view_mut() {
            view.move_to(Some(row), None, aln);
            view.found = Some(row);
        }
        self.reveal();
    }

    /// `:rescue FILE`: write the alignment out when the log has failed and
    /// no command can run any more.
    fn rescue(&mut self, file: &str) {
        if file.is_empty() {
            self.status = "error: rescue needs a file name".to_string();
            return;
        }
        let home = std::env::var_os("HOME").map(PathBuf::from);
        let path = match (Path::new(file).strip_prefix("~"), home) {
            (Ok(rest), Some(home)) => home.join(rest),
            _ => PathBuf::from(file),
        };
        self.status = match self.session.rescue(self.active, &path) {
            Ok(outcome) => outcome.message,
            Err(error) => format!("error: {error}"),
        };
    }

    /// `i` or `R`: start inserting, or typing over residues.
    fn start_typing(&mut self, typing: Typing) {
        let Some((alignment, _)) = self.alignment() else {
            return;
        };
        // Refused here, rather than when the first run is entered, so that
        // nothing is typed only to be thrown away.
        let refusal = if !alignment.is_aligned() {
            Some("sequences differ in length, so columns cannot be selected".to_string())
        } else {
            self.busy
                .as_ref()
                .map(|busy| format!("still busy: {} (Esc cancels)", busy.label))
        };
        if let Some(refusal) = refusal {
            self.status = format!("error: {refusal}");
            return;
        }
        if let Some(view) = self.view_mut() {
            view.clear_selection();
            view.append = typing == Typing::Insert;
        }
        self.mode = Mode::Edit(typing);
    }

    /// Esc while typing: the run becomes a command, and the cursor goes
    /// back inside the alignment if it was past the end.
    fn stop_typing(&mut self) {
        self.commit_typed();
        self.mode = Mode::Normal;
        let aln = self.shape();
        if let Some(view) = self.view_mut() {
            view.append = false;
            if let Some(aln) = aln {
                view.clamp(aln);
            }
        }
        self.reveal();
    }

    /// A key while typing over residues.
    fn edit_key(&mut self, key: &KeyEvent) {
        let Some(aln) = self.shape() else {
            self.mode = Mode::Normal;
            return;
        };
        let Some(Cell { row, col }) = self.view_mut().map(|view| view.cursor) else {
            return;
        };
        // What to put where, and where the cursor goes then.
        let last = aln.cols.saturating_sub(1);
        let (at, byte, next) = match key.code {
            KeyCode::Esc => return self.stop_typing(),
            KeyCode::Char('>') => {
                self.status = "error: '>' cannot be typed into a sequence".to_string();
                return;
            }
            KeyCode::Char(c) if c.is_ascii_graphic() => (col, c as u8, (col + 1).min(last)),
            KeyCode::Delete => (col, b'-', (col + 1).min(last)),
            KeyCode::Backspace if col > 0 => (col - 1, b'-', col - 1),
            KeyCode::Left
            | KeyCode::Right
            | KeyCode::Up
            | KeyCode::Down
            | KeyCode::PageUp
            | KeyCode::PageDown
            | KeyCode::Home
            | KeyCode::End => {
                // Moving away ends the run; the same keys then move as usual.
                self.commit_typed();
                self.grid_key(key);
                return;
            }
            _ => return,
        };
        let grown = match self.view_mut().and_then(|view| view.typed.as_mut()) {
            Some(Pending::Replace(typed)) => typed.row == row && typed.put(at, byte),
            _ => false,
        };
        if !grown {
            // Not beside what was typed so far: that run is finished.
            self.commit_typed();
            if let Some(view) = self.view_mut() {
                view.typed = Some(Pending::Replace(Typed::new(row, at, byte)));
            }
        }
        if let Some(view) = self.view_mut() {
            view.cursor.col = next;
        }
        self.reveal();
    }

    /// A key while inserting: characters go in front of the cursor, and
    /// Delete and Backspace remove, each shifting the residues up to the
    /// next gap. A run of one kind of key is one command.
    fn insert_key(&mut self, key: &KeyEvent) {
        let Some(aln) = self.shape() else {
            self.mode = Mode::Normal;
            return;
        };
        let Some(view) = self.view_mut() else {
            return;
        };
        let Cell { row, col } = view.cursor;
        // The run as it stands, if it is on this row.
        let pending = view.typed.clone().filter(|pending| pending.row() == row);
        // The run this key makes, whether it carries on the one pending,
        // and where the cursor goes.
        let (next, carries_on, cursor) = match key.code {
            KeyCode::Esc => return self.stop_typing(),
            KeyCode::Char('>') => {
                self.status = "error: '>' cannot be typed into a sequence".to_string();
                return;
            }
            KeyCode::Char(c) if c.is_ascii_graphic() => match pending {
                Some(Pending::Insert {
                    col: start,
                    mut seq,
                    ..
                }) if start + seq.len() == col => {
                    seq.push(c as u8);
                    let next = Pending::Insert {
                        row,
                        col: start,
                        seq,
                        added: 0,
                    };
                    (next, true, col + 1)
                }
                _ => {
                    let seq = vec![c as u8];
                    let next = Pending::Insert {
                        row,
                        col,
                        seq,
                        added: 0,
                    };
                    (next, false, col + 1)
                }
            },
            KeyCode::Delete
                if col
                    >= aln.cols.saturating_add(match &pending {
                        Some(Pending::Insert { added, .. }) => *added,
                        _ => 0,
                    }) =>
            {
                self.status = "error: nothing under the cursor to remove".to_string();
                return;
            }
            KeyCode::Delete => match pending {
                Some(Pending::Remove {
                    col: start,
                    count,
                    back: false,
                    ..
                }) if start == col && start + count < aln.cols => {
                    let count = count + 1;
                    let next = Pending::Remove {
                        row,
                        col,
                        count,
                        back: false,
                    };
                    (next, true, col)
                }
                _ => {
                    let next = Pending::Remove {
                        row,
                        col,
                        count: 1,
                        back: false,
                    };
                    (next, false, col)
                }
            },
            // Backspace straight after letters not yet made a command
            // takes the last of them back.
            KeyCode::Backspace
                if matches!(&pending, Some(Pending::Insert { col: start, seq, .. })
                    if start + seq.len() == col) =>
            {
                let Some(Pending::Insert {
                    col: start,
                    mut seq,
                    ..
                }) = pending
                else {
                    return;
                };
                seq.pop();
                let next = (!seq.is_empty()).then_some(Pending::Insert {
                    row,
                    col: start,
                    seq,
                    added: 0,
                });
                self.set_typed(next, col - 1);
                return;
            }
            KeyCode::Backspace if col > 0 => {
                let carried = match pending {
                    Some(Pending::Remove {
                        col: start,
                        count,
                        back: true,
                        ..
                    }) if start == col => Some(count),
                    _ => None,
                };
                let next = Pending::Remove {
                    row,
                    col: col - 1,
                    count: carried.map_or(1, |count| count + 1),
                    back: true,
                };
                (next, carried.is_some(), col - 1)
            }
            KeyCode::Left
            | KeyCode::Right
            | KeyCode::Up
            | KeyCode::Down
            | KeyCode::PageUp
            | KeyCode::PageDown
            | KeyCode::Home
            | KeyCode::End => {
                // Moving away ends the run; the same keys then move as usual.
                self.commit_typed();
                self.grid_key(key);
                return;
            }
            _ => return,
        };
        if !carries_on {
            self.commit_typed();
        }
        // Removing a gap that only gaps follow up to the next residue
        // changes nothing: logged, it would still take an undo step.
        if let Pending::Remove {
            row, col, count: 1, ..
        } = next
            && !carries_on
            && self.removes_nothing(row, col)
        {
            self.status = "error: nothing to remove: the row would stay the same".to_string();
            self.set_typed(None, cursor);
            return;
        }
        self.set_typed(Some(next), cursor);
    }

    /// Make `typed` the run pending, its added columns planned against the
    /// alignment as it now is, and put the cursor at `col`.
    fn set_typed(&mut self, typed: Option<Pending>, col: usize) {
        let typed = match (typed, self.alignment()) {
            (Some(Pending::Insert { row, col, seq, .. }), Some((alignment, _))) => {
                let added = alignment.view().plan_insert(row, col, &seq).added;
                Some(Pending::Insert {
                    row,
                    col,
                    seq,
                    added,
                })
            }
            (typed, _) => typed,
        };
        if let Some(view) = self.view_mut() {
            view.typed = typed;
            view.cursor.col = col;
        }
        self.reveal();
    }

    /// Whether removing the cell of `row` at `col` leaves the row as it is.
    fn removes_nothing(&self, row: usize, col: usize) -> bool {
        let Some((alignment, _)) = self.alignment() else {
            return true;
        };
        let view = alignment.view();
        let shift = view.plan_remove(row, col, 1);
        let mut now = Vec::with_capacity(shift.bytes.len());
        view.residues(row, col..col + shift.bytes.len(), &mut now);
        now == shift.bytes
    }

    /// Turn what has been typed into one command. If the command is
    /// refused, the typed characters are dropped and the reason is shown.
    fn commit_typed(&mut self) {
        if let Some(typed) = self.view_mut().and_then(|view| view.typed.take()) {
            self.act(Command::Msa(typed.command()));
        }
    }

    /// `d`: delete the selected sequences or columns; a block, or with no
    /// selection the cell under the cursor, is replaced with gaps.
    fn delete(&mut self) {
        let Some((alignment, view)) = self.alignment() else {
            return;
        };
        let aln = Shape::of(alignment);
        let cmd = match view.region(aln) {
            Some(region @ Region { cols: None, .. }) => MsaCmd::DeleteRows {
                rows: region.flags().0,
            },
            Some(region @ Region { rows: None, .. }) => match region.flags().1 {
                Some(cols) => MsaCmd::DeleteCols { cols },
                None => return,
            },
            _ => {
                let (rows, cols) = view.target(aln).flags();
                MsaCmd::Fill {
                    rows,
                    cols,
                    with: '-',
                }
            }
        };
        self.act(Command::Msa(cmd));
    }

    /// `f` then a character: overwrite the selection, or the cell under the
    /// cursor, with it.
    fn fill(&mut self, with: char) {
        let Some((alignment, view)) = self.alignment() else {
            return;
        };
        let (rows, cols) = view.target(Shape::of(alignment)).flags();
        self.act(Command::Msa(MsaCmd::Fill { rows, cols, with }));
    }

    /// `w`: save the whole alignment or tree to a new file, whatever is
    /// selected and wherever the cursor is.
    fn start_save(&mut self) {
        if self.tree().is_some() {
            return self.open_prompt(
                PromptKind::TreeOut {
                    at: NodeSel::default(),
                },
                "",
            );
        }
        if self.alignment().is_some() {
            self.open_prompt(PromptKind::Command, "msa extract --out ");
        }
    }

    /// `e`: open the command line holding the extract for the selection,
    /// ready for the file name.
    fn start_extract(&mut self) {
        let Some((alignment, view)) = self.alignment() else {
            return;
        };
        let mut line = "msa extract".to_string();
        if let Some(region) = view.region(Shape::of(alignment)) {
            let (rows, cols) = region.flags();
            if let Some(rows) = rows.rows {
                line.push_str(&format!(" --rows {rows}"));
            }
            if let Some(cols) = cols {
                line.push_str(&format!(" --cols {cols}"));
            }
        }
        line.push_str(" --out ");
        self.open_prompt(PromptKind::Command, &line);
    }

    /// Give the sequence in `row` the name that was typed, if it changed.
    fn rename(&mut self, row: usize, name: &str) {
        let Some((alignment, _)) = self.alignment() else {
            return;
        };
        // Any linked tree is renamed too; with more than one, the session
        // says why it cannot.
        let id = self.session.datasets()[self.active].id;
        let tree = !self.session.trees_linked_to(id).is_empty();
        let name = name.trim();
        if name.is_empty() || row >= alignment.rows() || name == alignment.name(row) {
            return;
        }
        let rows = Region {
            rows: Ranges::one(row..row + 1),
            cols: None,
        };
        self.act(Command::Msa(MsaCmd::Rename {
            rows: rows.flags().0,
            to: Some(name.to_string()),
            regex: None,
            replace: None,
            tree,
        }));
    }

    /// `W`: wrap the grid into one more band, back to none after the most,
    /// and say how many there are.
    fn cycle_wrap(&mut self) {
        let Some(view) = self.view_mut() else {
            return;
        };
        view.cycle_wrap();
        let (wanted, zoomed) = (view.wrap, view.zoom > 0);
        // The status takes lines from the body, so the bands that fit are
        // counted with the new one in place.
        self.status = match wanted {
            1 => "wrap off".to_string(),
            _ if zoomed => format!("wrap: {wanted} bands (zoom in to see)"),
            _ => format!("wrap: {wanted} bands"),
        };
        // A longer message can take another line in turn, so count again
        // until the count it gives is the one shown.
        // At most one try per band wanted.
        for _ in 0..u32::from(wanted) {
            if zoomed {
                break;
            }
            let fit = ui::grid_of(self).map_or(1, |layout| layout.bands);
            let said = format!("wrap: {wanted} bands, {fit} fit");
            if fit >= wanted || self.status == said {
                break;
            }
            self.status = said;
        }
        self.reveal();
    }

    /// A key that acts on the alignment on the visible tab.
    fn grid_key(&mut self, key: &KeyEvent) {
        let Some(aln) = self.shape() else {
            return;
        };
        let zoomed = self.alignment().is_some_and(|(_, view)| view.zoom > 0);
        match key.code {
            KeyCode::Char('i' | 'R' | 'r') if zoomed => {
                return self.status = "zoom in to edit".to_string();
            }
            KeyCode::Char('-' | '+' | '=' | 'z') | KeyCode::Enter => return self.zoom(key.code),
            KeyCode::Char('g') => return self.open_prompt(PromptKind::Goto, ""),
            KeyCode::Char('i') => return self.start_typing(Typing::Insert),
            KeyCode::Char('R') => return self.start_typing(Typing::Replace),
            KeyCode::Char('/') => return self.open_prompt(PromptKind::Search, ""),
            KeyCode::Char('n') => return self.search_step(true),
            KeyCode::Char('N') => return self.search_step(false),
            KeyCode::Char('d') | KeyCode::Delete | KeyCode::Backspace => return self.delete(),
            KeyCode::Char('f') => return self.mode = Mode::FillChar,
            KeyCode::Char('e') => return self.start_extract(),
            KeyCode::Char('w') => return self.start_save(),
            KeyCode::Char('u') => return self.act(Command::Undo),
            KeyCode::Char('U') => return self.act(Command::Redo),
            KeyCode::Char('W') => return self.cycle_wrap(),
            KeyCode::Char('t') => return self.toggle_target(),
            KeyCode::Char('}') => return self.site_step(true),
            KeyCode::Char('{') => return self.site_step(false),
            KeyCode::Char('c') => return self.cycle_colouring(),
            KeyCode::Char('s') => {
                if let Some(sort) = self.sort_command() {
                    self.act(Command::Msa(sort));
                }
                return;
            }
            KeyCode::Char('r') => {
                let Some((alignment, view)) = self.alignment() else {
                    return;
                };
                let row = view.cursor.row;
                let name = alignment.name(row).to_string();
                return self.open_prompt(PromptKind::Rename { row }, &name);
            }
            _ => {}
        }
        let screen = self.screen_shape();
        let page = screen.rows.max(1) as isize;
        let width = screen.cols.max(1) as isize;
        let shift = key.modifiers.contains(KeyModifiers::SHIFT);
        let Some(view) = self.view_mut() else {
            return;
        };
        match key.code {
            // Shift with an arrow scrolls a screen at a time, the cursor
            // going with it.
            KeyCode::Left | KeyCode::Right | KeyCode::Up | KeyCode::Down if shift => {
                let (rows, cols) = match key.code {
                    KeyCode::Left => (0, -width),
                    KeyCode::Right => (0, width),
                    KeyCode::Up => (-page, 0),
                    _ => (page, 0),
                };
                view.scroll(rows, cols, aln, screen);
                view.move_by(rows, cols, aln);
            }
            KeyCode::Left | KeyCode::Char('h') => view.move_by(0, -1, aln),
            KeyCode::Right | KeyCode::Char('l') => view.move_by(0, 1, aln),
            KeyCode::Up | KeyCode::Char('k') => view.move_by(-1, 0, aln),
            KeyCode::Down | KeyCode::Char('j') => view.move_by(1, 0, aln),
            KeyCode::PageUp => view.move_by(-page, 0, aln),
            KeyCode::PageDown => view.move_by(page, 0, aln),
            KeyCode::Home => view.move_to(None, Some(0), aln),
            KeyCode::End => view.move_to(None, Some(usize::MAX), aln),
            KeyCode::Char(kind @ ('v' | 'V' | 'C')) => view.start_run(match kind {
                'v' => SelKind::Block,
                'V' => SelKind::Rows,
                _ => SelKind::Cols,
            }),
            KeyCode::Char(' ') => view.space(aln),
            KeyCode::Char('[') => view.widen_names(-1),
            KeyCode::Char(']') => view.widen_names(1),
            _ => return,
        }
        self.reveal();
    }

    /// Move the cursor to what was typed at the go-to prompt.
    fn go_to(&mut self, text: &str) {
        let Some(aln) = self.shape() else {
            return;
        };
        let target = parse_goto(text).and_then(|(row, col)| {
            if let Some(row) = row.filter(|&row| row >= aln.rows) {
                return Err(format!(
                    "row {} is past the last row ({})",
                    row + 1,
                    aln.rows
                ));
            }
            if let Some(col) = col.filter(|&col| col >= aln.cols) {
                return Err(format!(
                    "column {} is past the last column ({})",
                    col + 1,
                    aln.cols
                ));
            }
            Ok((row, col))
        });
        match target {
            Ok((row, col)) => {
                if let Some(view) = self.view_mut() {
                    view.move_to(row, col, aln);
                }
                self.reveal();
            }
            Err(message) => self.status = format!("error: {message}"),
        }
    }

    /// Scroll the alignment under the mouse wheel. The cursor stays put.
    fn wheel(&mut self, mouse: &MouseEvent) {
        const ROWS: isize = 3;
        const COLS: isize = 10;
        // Few terminals report sideways scrolling; many pass on the wheel
        // with Shift or Alt held instead. Some, Apple's Terminal among them,
        // pass on neither: there the wheel over the column numbers does.
        let over_ruler = ui::grid_of(self)
            .is_some_and(|layout| (0..layout.bands).any(|k| mouse.row == layout.band(k).ruler.y));
        let sideways = over_ruler
            || mouse
                .modifiers
                .intersects(KeyModifiers::SHIFT | KeyModifiers::ALT);
        let (rows, cols) = match mouse.kind {
            MouseEventKind::ScrollUp if sideways => (0, -COLS),
            MouseEventKind::ScrollDown if sideways => (0, COLS),
            MouseEventKind::ScrollUp => (-ROWS, 0),
            MouseEventKind::ScrollDown => (ROWS, 0),
            MouseEventKind::ScrollLeft => (0, -COLS),
            MouseEventKind::ScrollRight => (0, COLS),
            _ => return,
        };
        let (Some(aln), screen) = (self.shape(), self.screen_shape()) else {
            return;
        };
        if let Some(view) = self.view_mut() {
            view.scroll(rows, cols, aln, screen);
        }
    }

    /// Pasted text goes into a line being typed and nowhere else: letters
    /// are commands outside a prompt, so a paste there could do anything.
    fn handle_paste(&mut self, text: &str) {
        let Mode::Prompt(prompt) = &mut self.mode else {
            self.status = "paste ignored: press : first to paste into the command line".to_string();
            return;
        };
        let (first, rest) = match text.find(['\n', '\r']) {
            Some(end) => (&text[..end], &text[end..]),
            None => (text, ""),
        };
        prompt.completing = None;
        prompt.line.insert(first);
        if !rest.trim().is_empty() {
            self.status = "pasted text was cut at its first line break".to_string();
        }
    }

    /// Start typing a line, with `text` already on it.
    fn open_prompt(&mut self, kind: PromptKind, text: &str) {
        self.history.reset();
        self.mode = Mode::Prompt(Prompt::new(kind, LineEdit::new(text)));
    }

    /// Act on a line that was entered.
    fn submit(&mut self, prompt: Prompt) {
        match prompt.kind {
            PromptKind::Command => {
                self.history.push(prompt.line.text());
                self.run_line(prompt.line.text());
            }
            PromptKind::Goto if self.bam().is_some() => self.bam_go(prompt.line.text()),
            PromptKind::Goto => self.go_to(prompt.line.text()),
            PromptKind::Rename { row } => self.rename(row, prompt.line.text()),
            PromptKind::Search => self.search(prompt.line.text()),
            PromptKind::RenameTip { node } => self.rename_tip(node, prompt.line.text()),
            PromptKind::Collapse => self.collapse_up_to(prompt.line.text()),
            PromptKind::MinClip => self.min_clip_to(prompt.line.text()),
            PromptKind::TreeOut { at } => self.tree_out(at, prompt.line.text()),
            PromptKind::TreeSeqs { at, out } => {
                let seqs = prompt.line.text().trim();
                let seqs = (!seqs.is_empty()).then(|| PathBuf::from(seqs));
                self.act(Command::Tree(TreeCmd::Extract {
                    at,
                    out: PathBuf::from(out),
                    seqs,
                    wrap: None,
                }));
            }
        }
    }

    fn handle_mouse(&mut self, mouse: &MouseEvent) {
        // A release, or the pointer moving with no button held (the button
        // was let go where the terminal did not see it), ends a drag
        // across a BAM's reads, whatever mode it comes in.
        if matches!(mouse.kind, MouseEventKind::Up(_) | MouseEventKind::Moved) {
            self.bam_drag = None;
        }
        if matches!(self.mode, Mode::Edit(_)) {
            self.wheel(mouse);
            // A press ends the run being typed and puts the cursor there.
            if mouse.kind == MouseEventKind::Down(MouseButton::Left) {
                self.commit_typed();
                let (Some(layout), Some(aln)) = (ui::grid_of(self), self.shape()) else {
                    return;
                };
                if let Some(view) = self.view_mut()
                    && let Hit::Cell(cell) = grid::hit(&layout, view, aln, mouse.column, mouse.row)
                {
                    view.cursor = cell;
                }
            }
            return;
        }
        if matches!(self.mode, Mode::Contigs(_)) {
            return self.contigs_mouse(mouse);
        }
        if matches!(self.mode, Mode::Links(_)) {
            return self.links_mouse(mouse);
        }
        if !matches!(self.mode, Mode::Normal) {
            return;
        }
        let left_click = mouse.kind == MouseEventKind::Down(MouseButton::Left);
        if left_click {
            // A readout lasts until a click elsewhere; a click on a coverage
            // row starts one again.
            for view in self.bams.values_mut() {
                view.readout = false;
                view.gene_details = None;
            }
        }
        if left_click && mouse.row == 0 {
            let ranges = ui::tab_ranges(
                &ui::tab_labels(self),
                self.screen.width,
                ui::active_tab(self),
            );
            if let Some(tab) = ranges.iter().position(|r| r.contains(&mouse.column)) {
                self.focus(ui::tab_groups(self)[tab][0]);
                return;
            }
        }
        if self.tree().is_some() {
            return self.tree_mouse(mouse);
        }
        if self.bam().is_some() {
            return self.bam_mouse(mouse);
        }
        self.wheel(mouse);
        self.grid_mouse(mouse);
    }

    /// A key on the tree tab.
    fn tree_key(&mut self, key: &KeyEvent) {
        let Some((doc, view)) = self.tree_view_mut() else {
            return;
        };
        let short = view.short.clone();
        let (tree, facts) = drawn(doc, short.as_deref());
        let page = view.height.max(1) as isize;
        match key.code {
            KeyCode::Up | KeyCode::Char('k') => view.step(tree, facts, -1),
            KeyCode::Down | KeyCode::Char('j') => view.step(tree, facts, 1),
            KeyCode::PageUp => view.step(tree, facts, -page),
            KeyCode::PageDown => view.step(tree, facts, page),
            KeyCode::Left | KeyCode::Char('h') => view.go_parent(tree, facts),
            KeyCode::Right | KeyCode::Char('l') => view.go_child(tree, facts),
            KeyCode::Enter => view.toggle(tree, facts),
            KeyCode::Char('+' | '=') => view.zoom_in(tree, facts),
            KeyCode::Char('-') => view.zoom_out(tree, facts),
            KeyCode::Char('z') => view.zoom_whole(tree, facts),
            KeyCode::Char('b') => view.equal = !view.equal,
            KeyCode::Char('c') => {
                let text = view.threshold.map(|most| most.to_string());
                self.open_prompt(PromptKind::Collapse, &text.unwrap_or_default());
            }
            KeyCode::Char('C') => self.color_clades(),
            KeyCode::Char('t') => self.tree_target(),
            KeyCode::Char('v') => view.pick_only(view.cursor),
            KeyCode::Char(' ') => view.toggle_pick(view.cursor),
            KeyCode::Char('/') => self.open_prompt(PromptKind::Search, ""),
            KeyCode::Char('n') => self.search_step(true),
            KeyCode::Char('N') => self.search_step(false),
            KeyCode::Char('u') => self.act(Command::Undo),
            KeyCode::Char('U') => self.act(Command::Redo),
            KeyCode::Char('s') => self.act(Command::Tree(TreeCmd::Ladderize { reverse: false })),
            // The midpoint is a property of the whole tree, not of the cursor.
            KeyCode::Char('O') => self.act(Command::Tree(TreeCmd::Reroot {
                at: NodeSel::default(),
                outgroup: Vec::new(),
                midpoint: true,
            })),
            KeyCode::Char('d' | 'o' | 'r' | 'e') => self.tree_act(key.code),
            KeyCode::Char('w') => self.start_save(),
            KeyCode::Char('a') => self.show_sequences(),
            KeyCode::Char('p') => self.open_links(),
            _ => {}
        }
    }

    /// `d` `o` `r` `e`: act on the selected clade, or the cursor's.
    fn tree_act(&mut self, code: KeyCode) {
        let Some((dataset, doc, view)) = self.tree() else {
            return;
        };
        let (tree, facts) = (doc.tree(), doc.facts());
        if let [_, _, ..] = view.picked[..] {
            let KeyCode::Char(key) = code else {
                return;
            };
            let picks = view.picked.len();
            self.status = format!(
                "error: {key} acts on one clade; a takes the {picks} picks to the alignment"
            );
            return;
        }
        let n = view.picked.first().copied().unwrap_or(view.cursor);
        let at = tree.sel_for(n, facts);
        // A linked pair is kept matched: the gesture edits both files.
        let seqs = self.session.link_of(dataset.id).is_some();
        match code {
            KeyCode::Char('d') => self.act(Command::Tree(TreeCmd::Prune { at, seqs })),
            KeyCode::Char('o') => self.act(Command::Tree(TreeCmd::Reroot {
                at,
                outgroup: Vec::new(),
                midpoint: false,
            })),
            KeyCode::Char('r') if tree.is_tip(n) => {
                let name = tree.label(n).unwrap_or_default().to_string();
                self.open_prompt(PromptKind::RenameTip { node: n }, &name);
            }
            KeyCode::Char('r') => {
                self.status =
                    "error: r renames a tip; to rename many, :tree rename --regex … --replace …"
                        .to_string();
            }
            _ => {
                // The whole tree is written with no node named: a save.
                let at = if n == tree.root() {
                    NodeSel::default()
                } else {
                    at
                };
                self.open_prompt(PromptKind::TreeOut { at }, "");
            }
        }
    }

    /// `a`: show the linked alignment with the sequences of the selected
    /// clade (or the cursor's) marked as search matches.
    fn show_sequences(&mut self) {
        let Some((dataset, doc, view)) = self.tree() else {
            return;
        };
        let Some(linked) = self.session.link_of(dataset.id) else {
            self.status = "error: this tree is not linked; :tree link FILE".to_string();
            return;
        };
        let datasets = self.session.datasets();
        let Some(index) = self.session.position(linked) else {
            return;
        };
        let Some(alignment) = datasets[index].msa() else {
            return;
        };
        let (tree, facts) = (doc.tree(), doc.facts());
        let name = |n| tree.label(n).unwrap_or_default();
        let (tips, pattern) = match view.picked[..] {
            [] | [_] => {
                let n = view.picked.first().copied().unwrap_or(view.cursor);
                let tips: Vec<NodeId> = tree
                    .preorder_from(n)
                    .into_iter()
                    .filter(|&n| tree.is_tip(n))
                    .collect();
                let pattern = format!(
                    "tips of {} … {}",
                    name(facts.first_tip(n)),
                    name(facts.last_tip(n))
                );
                (tips, pattern)
            }
            _ => (
                view.picked_tips(tree),
                format!("tips of {} picks", view.picked.len()),
            ),
        };
        let names: std::collections::HashSet<String> =
            tips.iter().map(|&n| name(n).to_string()).collect();
        let tips = tips.len();
        let search = Search {
            pattern,
            matches: Vec::new(),
            revision: alignment.revision(),
            names: Some(Arc::new(names)),
        };
        let matched = NameMatch::with_ids(alignment, self.session.matches_ids());
        let matches = search.rows_matched(&matched);
        if matches.is_empty() {
            let file = datasets[index].path.file_name().unwrap_or_default();
            self.status = format!(
                "error: none of these {tips} tips has a sequence in {}",
                file.to_string_lossy()
            );
            return;
        }
        let found = search
            .names
            .as_deref()
            .into_iter()
            .flatten()
            .filter(|name| matched.contains(name))
            .count();
        let have = if tips == 1 { "tip has" } else { "tips have" };
        let message = format!("{found} of {tips} {have} a sequence; e extract  d delete  n N step");
        let first = matches[0];
        let rows = Ranges::new(matches.iter().map(|&row| row..row + 1));
        self.active = index;
        if let Some(view) = self.views.get_mut(&linked) {
            view.clear_selection();
            view.picked = rows.map(|ranges| Picked {
                axis: Axis::Rows,
                ranges,
            });
            view.search = Some(Search { matches, ..search });
        }
        self.go_to_match(Some((0, first)));
        self.status = message;
    }

    /// Give the tip `node` the name typed, if it changed.
    fn rename_tip(&mut self, node: NodeId, name: &str) {
        let Some((dataset, doc, _)) = self.tree() else {
            return;
        };
        let seqs = self.session.link_of(dataset.id).is_some();
        let (tree, facts) = (doc.tree(), doc.facts());
        let name = name.trim();
        if name.is_empty() || !facts.contains(node) || tree.label(node) == Some(name) {
            return;
        }
        let at = tree.sel_for(node, facts);
        self.act(Command::Tree(TreeCmd::Rename {
            at,
            to: Some(name.to_string()),
            regex: None,
            replace: None,
            seqs,
        }));
    }

    /// `t`: measure distances from the cursor's tip, or stop measuring
    /// them from it.
    fn tree_target(&mut self) {
        let Some((doc, view)) = self.tree_view_mut() else {
            return;
        };
        let (tree, n) = (doc.tree(), view.cursor);
        if !tree.is_tip(n) {
            self.status = "error: t needs a tip; this is a clade".to_string();
            return;
        }
        let status = if view.target == Some(n) {
            view.target = None;
            "target cleared".to_string()
        } else if !tree.has_lengths() {
            "error: this tree has no branch lengths".to_string()
        } else {
            view.target = Some(n);
            format!("target: {}", ui::tree::tip_name(tree, n))
        };
        view.measure(doc);
        self.status = status;
    }

    /// `C`: color the picked clades, or the cursor's, or take their color
    /// off; at the root, take every color off.
    fn color_clades(&mut self) {
        let at = self.colorings + 1;
        let Some((doc, view)) = self.tree_view_mut() else {
            return;
        };
        let (tree, facts) = (doc.tree(), doc.facts());
        let targets = match &view.picked[..] {
            [] => vec![view.cursor],
            picked => picked.to_vec(),
        };
        let what = match targets[..] {
            [n] if tree.is_tip(n) => ui::tree::tip_name(tree, n).to_string(),
            [n] => format!("{} tips", facts.tips(n)),
            _ => format!("{} picks", targets.len()),
        };
        let status = match view.clades.toggle(tree, facts, &targets) {
            Toggled::Colored(_) => format!("colored {what}; C again removes the color"),
            Toggled::Removed => format!("color removed from {what}"),
            Toggled::Cleared => "all clade colors removed".to_string(),
            Toggled::Nothing => {
                "error: C colors a clade or a tip; this is the whole tree".to_string()
            }
        };
        view.colored_at = at;
        self.colorings = at;
        self.status = status;
    }

    /// The longest branch to draw as none was typed.
    fn collapse_up_to(&mut self, text: &str) {
        let typed = text.trim();
        let threshold = if typed.is_empty() {
            None
        } else {
            match typed.parse::<f64>() {
                // Adding 0 makes -0 a plain 0.
                Ok(most) if most.is_finite() && most >= 0.0 => Some(most + 0.0),
                _ => {
                    self.status = format!("error: '{typed}' is not a length of zero or more");
                    return;
                }
            }
        };
        let Some((doc, view)) = self.tree_view_mut() else {
            return;
        };
        view.threshold = threshold;
        view.collapse(doc);
        let short = view.short.clone();
        let (tree, facts) = drawn(doc, short.as_deref());
        view.repair(tree, facts, doc.revision());
        view.measure(doc);
        let hidden = short
            .as_ref()
            .map(|short| short.collapsed.as_ref().map_or(0, |c| c.hidden));
        self.status = match (threshold, hidden) {
            (None, _) => "short branches are drawn".to_string(),
            (Some(most), None) => format!("every branch is ≤ {most}: none is collapsed"),
            (Some(most), Some(0)) => format!("no clade is on a branch ≤ {most}"),
            (Some(most), Some(n)) => format!("collapsed {} ≤ {most}", ui::tree::branches(n)),
        };
    }

    /// The tree file for `e` was typed: write it, or first ask for a
    /// sequence file when the tree is linked.
    fn tree_out(&mut self, at: NodeSel, out: &str) {
        let out = out.trim();
        if out.is_empty() {
            return;
        }
        let linked = self
            .tree()
            .is_some_and(|(dataset, _, _)| self.session.link_of(dataset.id).is_some());
        if linked {
            let out = out.to_string();
            return self.open_prompt(PromptKind::TreeSeqs { at, out }, "");
        }
        self.act(Command::Tree(TreeCmd::Extract {
            at,
            out: PathBuf::from(out),
            seqs: None,
            wrap: None,
        }));
    }

    /// Search the tree's tip names: a new `pattern` from the cursor on, or
    /// (with `None`) the next or previous match, searching again if the
    /// tree has changed. The cursor goes to the match, its path opened.
    fn tree_search(&mut self, pattern: Option<&str>, forward: bool) {
        let Some((doc, view)) = self.tree_view_mut() else {
            return;
        };
        let short = view.short.clone();
        let (tree, facts) = drawn(doc, short.as_deref());
        let again = match (pattern, &view.search) {
            (Some(pattern), _) => Some(pattern.to_string()),
            (None, Some(search)) if search.revision != doc.revision() => {
                Some(search.pattern.clone())
            }
            (None, Some(_)) => None,
            (None, None) => {
                self.status = "error: nothing to search for; press / first".to_string();
                return;
            }
        };
        if let Some(pattern) = again {
            match TreeSearch::find(doc, &pattern) {
                Ok(search) if search.matches.is_empty() => {
                    self.status = format!("error: no tip name matches '{pattern}'");
                    return;
                }
                Ok(search) => view.search = Some(search),
                Err(error) => {
                    self.status = format!("error: {error}");
                    return;
                }
            }
        }
        let search = view.search.as_ref().expect("a search");
        let Some((index, tip)) = search.next(facts, view.cursor, forward, pattern.is_some()) else {
            return;
        };
        let total = search.matches.len();
        if common_ancestor(tree, facts, view.zoom, tip) != view.zoom {
            view.zoom = tree.root();
        }
        view.cursor = tip;
        view.found = Some(tip);
        view.refit(tree, facts, view.height);
        self.status = format!(
            "match {} of {total}: {}",
            index + 1,
            tree.label(tip).unwrap_or_default()
        );
    }

    /// The mouse on the tree tab: click selects, right-click picks or
    /// unpicks, Shift-click widens the last pick, the wheel moves the
    /// cursor three rows.
    fn tree_mouse(&mut self, mouse: &MouseEvent) {
        const ROWS: isize = 3;
        let screen = ratatui::layout::Rect::new(0, 0, self.screen.width, self.screen.height);
        let body = ui::regions(self, screen).body;
        let Some((doc, view)) = self.tree_view_mut() else {
            return;
        };
        let short = view.short.clone();
        let (tree, facts) = drawn(doc, short.as_deref());
        let shift = mouse.modifiers.contains(KeyModifiers::SHIFT);
        let button = match mouse.kind {
            MouseEventKind::ScrollUp => return view.step(tree, facts, -ROWS),
            MouseEventKind::ScrollDown => return view.step(tree, facts, ROWS),
            MouseEventKind::Down(button) => button,
            _ => return,
        };
        let layout = ui::tree::tree_layout(body, doc, view);
        let Some(n) = ui::tree::hit(&layout, doc, view, mouse.column, mouse.row) else {
            return;
        };
        match button {
            MouseButton::Right => view.toggle_pick(n),
            MouseButton::Left if shift => view.extend_last(tree, facts, n),
            MouseButton::Left => {
                view.pick_only(n);
                view.cursor = n;
                view.refit(tree, facts, view.height);
            }
            MouseButton::Middle => {}
        }
    }

    /// The mouse on the alignment: press to place the cursor or to select a
    /// sequence or column, drag to select, right-click to extend.
    fn grid_mouse(&mut self, mouse: &MouseEvent) {
        let (Some(layout), Some(aln)) = (ui::grid_of(self), self.shape()) else {
            return;
        };
        let screen = grid::screen_shape(&layout);
        let was_dragging = self.dragging;
        let mut picking = self.picking;
        if matches!(mouse.kind, MouseEventKind::Down(_)) {
            self.drag_band = grid::band_near(&layout, mouse.row);
        }
        let k = self.drag_band.min(layout.bands.saturating_sub(1));
        let Some(view) = self.view_mut() else {
            return;
        };
        let at = grid::hit(&layout, view, aln, mouse.column, mouse.row);
        // Many terminals keep Shift-click for their own selection, so the
        // right button extends too.
        let shift = mouse.modifiers.contains(KeyModifiers::SHIFT);
        let mut dragging = was_dragging;
        match mouse.kind {
            MouseEventKind::Down(MouseButton::Left) if !shift => {
                dragging = at != Hit::Outside;
                picking = false;
                match at {
                    Hit::Cell(cell) => {
                        view.cursor = cell;
                        view.clear_selection();
                    }
                    Hit::Name(row) => {
                        view.cursor.row = row;
                        view.clear_selection();
                        view.start_run(SelKind::Rows);
                    }
                    Hit::Ruler(col) => {
                        view.cursor.col = col;
                        view.clear_selection();
                        view.start_run(SelKind::Cols);
                    }
                    Hit::Outside => {}
                }
            }
            // The right button picks a sequence or column, or unpicks it;
            // dragging on from one not picked picks a run.
            MouseEventKind::Down(MouseButton::Right)
                if matches!(at, Hit::Name(_) | Hit::Ruler(_)) =>
            {
                let (axis, kind, at) = match at {
                    Hit::Name(row) => (Axis::Rows, SelKind::Rows, Cell { row, ..view.cursor }),
                    Hit::Ruler(col) => (Axis::Cols, SelKind::Cols, Cell { col, ..view.cursor }),
                    _ => unreachable!("matched above"),
                };
                let picked = view.region(aln).is_some_and(|region| match axis {
                    Axis::Rows => region.cols.is_none() && region.contains(at),
                    Axis::Cols => region.rows.is_none() && region.contains(at),
                });
                if picked {
                    let index = if axis == Axis::Rows { at.row } else { at.col };
                    view.toggle(axis, index, aln);
                    dragging = false;
                } else {
                    view.fold(aln);
                    view.cursor = at;
                    view.start_run(kind);
                    dragging = true;
                    picking = true;
                }
            }
            MouseEventKind::Down(MouseButton::Left | MouseButton::Right) => {
                let (kind, to) = match at {
                    Hit::Cell(cell) => (SelKind::Block, cell),
                    Hit::Name(row) => (SelKind::Rows, Cell { row, ..view.cursor }),
                    Hit::Ruler(col) => (SelKind::Cols, Cell { col, ..view.cursor }),
                    Hit::Outside => return,
                };
                if view.select.is_none() {
                    view.start_run(kind);
                }
                view.cursor = to;
            }
            MouseEventKind::Drag(MouseButton::Left | MouseButton::Right) if was_dragging => {
                let kind = view.select.map_or(SelKind::Block, |select| select.kind);
                let (x, y) = (mouse.column, mouse.row);
                // Wrapped, the drag stays in the band it started in, whose
                // edges move the screen as the unwrapped grid's do.
                let cells = layout.band(k).cells;
                if cells.is_empty() {
                    return;
                }
                // Past an edge, the screen first moves one step that way.
                // There is nothing right of the cells to drag onto, so their
                // last column stands in for "further right".
                let down = match () {
                    _ if kind == SelKind::Cols => 0,
                    _ if y < cells.top() => -1,
                    _ if y >= cells.bottom() => 1,
                    _ => 0,
                };
                let right = match () {
                    _ if kind == SelKind::Rows => 0,
                    _ if x < cells.left() => -1,
                    _ if x + 1 >= cells.right() => 1,
                    _ => 0,
                };
                let left = view.left;
                view.scroll(down, right, aln, screen);
                // Where the screen can go no further, the drag goes on
                // across the bands instead, a column at a time: the first
                // and last columns are in other bands than its own.
                let stuck = view.left == left;
                let column = x.clamp(cells.left(), cells.right() - 1) - cells.x;
                let line = y.clamp(cells.top(), cells.bottom() - 1) - cells.y;
                let to = Cell {
                    row: (view.top + line as usize * view.scale.rows)
                        .min(aln.rows.saturating_sub(1)),
                    col: (grid::band_left(&layout, view, k) + column as usize * view.scale.cols)
                        .min(aln.cols.saturating_sub(1)),
                };
                let to = match right {
                    1 if stuck => Cell {
                        col: to
                            .col
                            .max(view.cursor.col + view.scale.cols)
                            .min(aln.cols.saturating_sub(1)),
                        ..to
                    },
                    -1 if stuck => Cell {
                        col: to.col.min(view.cursor.col.saturating_sub(view.scale.cols)),
                        ..to
                    },
                    _ => to,
                };
                if view.select.is_none() {
                    view.start_run(kind);
                }
                match kind {
                    SelKind::Block => view.cursor = to,
                    SelKind::Rows => view.cursor.row = to.row,
                    SelKind::Cols => view.cursor.col = to.col,
                }
                view.snap();
            }
            MouseEventKind::Up(MouseButton::Left | MouseButton::Right) => {
                dragging = false;
                // A right-click or right-drag picks: the cursor moving on
                // afterwards does not stretch it.
                if std::mem::take(&mut picking) {
                    view.fold(aln);
                }
            }
            _ => {}
        }
        self.dragging = dragging;
        self.picking = picking;
    }

    /// Move one file right (`step` 1) or left (-1): through the BAMs of a
    /// stack first, then on to the next tab, wrapping at the ends.
    /// Show the file at `index`. Moves made in a stack since the last turn
    /// reach the rest of it first, so the BAM shown next leads from there.
    fn focus(&mut self, index: usize) {
        self.mirror_stacks(&[]);
        self.active = index;
    }

    fn step_tab(&mut self, step: isize) {
        self.mirror_stacks(&[]);
        let groups = ui::tab_groups(self);
        let Some(tab) = groups.iter().position(|g| g.contains(&self.active)) else {
            return;
        };
        let group = &groups[tab];
        let at = group.iter().position(|&i| i == self.active).unwrap_or(0);
        let next = at as isize + step;
        self.active = if (0..group.len() as isize).contains(&next) {
            group[next as usize]
        } else {
            let other = &groups[(tab as isize + step).rem_euclid(groups.len() as isize) as usize];
            if step > 0 {
                other[0]
            } else {
                other[other.len() - 1]
            }
        };
        self.reveal();
    }

    /// Run a command on behalf of the user looking at the visible tab. Every
    /// change to the data goes through here.
    ///
    /// Returns the outcome's message, or `None` if the command is slow and
    /// is now running in the background ([`App::busy`] says what it is).
    pub(crate) fn run_command(&mut self, cmd: Command) -> seqpeeq_core::Result<Option<String>> {
        if let Some(busy) = &self.busy {
            return Err(Error::Invalid(format!(
                "still busy: {} (Esc cancels)",
                busy.label
            )));
        }
        let chooses_file = matches!(cmd, Command::Open { .. } | Command::Use { .. });
        // Data commands apply to the session's current file. If that is not
        // the tab on screen, say so first, so the log shows which file each
        // command changed.
        if !chooses_file
            && !self.session.datasets().is_empty()
            && self.session.current() != Some(self.active)
        {
            self.session.execute(Command::Use {
                dataset: self.active + 1,
            })?;
        }
        let follow = chooses_file || cmd == Command::Close;
        // What these remove or bring back, a selection may have pointed at.
        let unselects = matches!(
            cmd,
            Command::Undo
                | Command::Redo
                | Command::Msa(MsaCmd::DeleteRows { .. } | MsaCmd::DeleteCols { .. })
        );
        let revisions = self.alignment_revisions();
        let stamps = self.order_stamps();
        match self.session.start(cmd)? {
            Started::Done(mut outcome) => {
                if let Some(dropped) = self.unselect_moved(&stamps) {
                    outcome.message.push_str(dropped);
                }
                if unselects && let Some(view) = self.view_mut() {
                    view.clear_selection();
                }
                // An edit to two files may have changed an alignment on
                // another tab: its selection may name rows that are gone.
                let visible = self.session.datasets().get(self.active).map(|d| d.id);
                let changed: Vec<u64> = self
                    .alignment_revisions()
                    .into_iter()
                    .filter(|now| Some(now.0) != visible && !revisions.contains(now))
                    .map(|(id, _)| id)
                    .collect();
                for id in changed {
                    if let Some(view) = self.views.get_mut(&id) {
                        view.clear_selection();
                    }
                }
                if follow {
                    self.focus(self.session.current().unwrap_or(0));
                }
                Ok(Some(outcome.message))
            }
            Started::Running(job) => {
                self.busy = Some(Busy {
                    label: job.label().to_string(),
                    progress: job.progress(),
                    follow,
                    queued: false,
                });
                self.outbox.push(Request::Run(job));
                Ok(None)
            }
        }
    }

    /// Run one line typed on the command line.
    fn run_line(&mut self, line: &str) {
        let line = line.trim();
        if line.is_empty() {
            return;
        }
        // Leaving is an interface action, not a change to the data: not logged.
        match line {
            "q" | "quit" => return self.ask_quit(),
            "q!" | "quit!" => return self.quit = true,
            "rescue" => return self.rescue(""),
            _ => {}
        }
        // Not a command either: commands are logged, and this is for when
        // the log cannot be written.
        if let Some(file) = line.strip_prefix("rescue ") {
            return self.rescue(file.trim());
        }
        // Asking for help runs nothing and is not logged.
        match help_request(line) {
            Some(Ok(page)) => return self.mode = Mode::CommandHelp(CommandHelp::new(page)),
            Some(Err(message)) => return self.status = format!("error: {message}"),
            None => {}
        }
        let home = std::env::var_os("HOME").map(PathBuf::from);
        let parsed = Command::parse_line(line).map(|cmd| expand_home(cmd, home.as_deref()));
        // Closing a file throws its edits away, so ask first. The file
        // closed is the tab on screen, which run_command makes current.
        let datasets = self.session.datasets();
        let unwritten = datasets.get(self.active).is_some_and(|d| d.is_modified());
        if matches!(parsed, Ok(Command::Close)) && unwritten {
            self.mode = Mode::Confirm(Confirm::Close);
            return;
        }
        let ran = parsed.and_then(|cmd| self.run_command(cmd));
        self.report(ran, false);
        self.reveal();
    }
}

/// Put the home directory in place of a leading `~` in the path a typed
/// command names, so that the log holds a path that means the same thing
/// to whoever replays it.
fn expand_home(mut cmd: Command, home: Option<&Path>) -> Command {
    let path = match &mut cmd {
        Command::Open { path, .. } => path,
        Command::Msa(MsaCmd::Extract { out, .. }) => out,
        _ => return cmd,
    };
    if let (Some(home), Ok(rest)) = (home, path.strip_prefix("~")) {
        *path = if rest.as_os_str().is_empty() {
            home.to_path_buf()
        } else {
            home.join(rest)
        };
    }
    cmd
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ui::tab_ranges;
    use ratatui::crossterm::event::{
        Event, KeyCode, KeyEvent, KeyEventKind, KeyModifiers, MouseButton, MouseEvent,
        MouseEventKind,
    };
    use seqpeeq_core::Session;
    use std::fs;
    use std::path::PathBuf;
    use tempfile::TempDir;

    pub(super) fn press(code: KeyCode) -> Event {
        Event::Key(KeyEvent::new(code, KeyModifiers::NONE))
    }

    pub(super) fn key(c: char) -> Event {
        press(KeyCode::Char(c))
    }

    pub(super) fn type_str(app: &mut App, text: &str) {
        for c in text.chars() {
            app.handle_event(&key(c));
        }
    }

    fn ctrl(c: char) -> Event {
        Event::Key(KeyEvent::new(KeyCode::Char(c), KeyModifiers::CONTROL))
    }

    fn paste(text: &str) -> Event {
        Event::Paste(text.to_string())
    }

    /// The text of the prompt being typed into, if one is open.
    fn typed(app: &App) -> Option<&str> {
        match &app.mode {
            Mode::Prompt(prompt) => Some(prompt.line.text()),
            _ => None,
        }
    }

    /// Do, on this thread, the work the loop would hand to worker threads.
    pub(super) fn settle(app: &mut App) {
        loop {
            app.pump();
            let Some(request) = app.outbox.pop() else {
                break;
            };
            crate::worker::perform(request, &mut |done| app.handle_done(done));
        }
    }

    pub(super) fn enter(app: &mut App) {
        app.handle_event(&press(KeyCode::Enter));
        settle(app);
    }

    fn click(column: u16, row: u16) -> Event {
        Event::Mouse(MouseEvent {
            kind: MouseEventKind::Down(MouseButton::Left),
            column,
            row,
            modifiers: KeyModifiers::NONE,
        })
    }

    /// A fresh app plus a temp dir holding `a.fa` and `t.nwk`.
    fn setup() -> (App, TempDir, PathBuf, PathBuf) {
        let dir = tempfile::tempdir().unwrap();
        let (fa, nwk) = (dir.path().join("a.fa"), dir.path().join("t.nwk"));
        fs::write(&fa, ">a\nA").unwrap();
        fs::write(&nwk, "(a,b);").unwrap();
        (App::new(Session::new(None)), dir, fa, nwk)
    }

    /// An app with both files open; the second is active.
    fn with_two_tabs() -> (App, TempDir) {
        let (mut app, dir, fa, nwk) = setup();
        for path in [fa, nwk] {
            type_str(&mut app, &format!(":open {}", path.display()));
            enter(&mut app);
        }
        (app, dir)
    }

    #[test]
    fn colon_command_opens_file() {
        let (mut app, _dir, fa, _) = setup();
        type_str(&mut app, &format!(":open {}", fa.display()));
        enter(&mut app);
        assert!(matches!(app.mode, Mode::Normal));
        assert_eq!(app.session.datasets().len(), 1);
        assert!(app.status.starts_with("opened "), "{}", app.status);
    }

    #[test]
    fn bad_command_shows_one_line_error() {
        let (mut app, ..) = setup();
        type_str(&mut app, ":bogus");
        enter(&mut app);
        assert!(
            app.status.starts_with("error: ") && !app.status.contains('\n'),
            "{}",
            app.status
        );
        assert!(app.session.history().is_empty());
        assert!(matches!(app.mode, Mode::Normal));
    }

    #[test]
    fn quit_paths() {
        let (mut app, ..) = setup();
        app.handle_event(&key('q'));
        assert!(app.quit);

        for typed in [":q", ":quit"] {
            let (mut app, ..) = setup();
            type_str(&mut app, typed);
            assert!(!app.quit);
            enter(&mut app);
            assert!(app.quit, "{typed}");
            assert!(app.session.history().is_empty());
        }

        let (mut app, ..) = setup();
        type_str(&mut app, ":open");
        app.handle_event(&ctrl('c'));
        assert!(app.quit);
    }

    #[test]
    fn q_inside_command_buffer_is_text() {
        let (mut app, ..) = setup();
        type_str(&mut app, ":open q");
        assert!(!app.quit);
        assert_eq!(typed(&app), Some("open q"));
    }

    #[test]
    fn escape_and_backspace_leave_command_mode() {
        let (mut app, ..) = setup();
        type_str(&mut app, ":ab");
        app.handle_event(&press(KeyCode::Esc));
        assert!(matches!(app.mode, Mode::Normal));

        type_str(&mut app, ":");
        app.handle_event(&press(KeyCode::Backspace));
        assert!(matches!(app.mode, Mode::Normal));

        type_str(&mut app, ":é");
        app.handle_event(&press(KeyCode::Backspace));
        assert_eq!(typed(&app), Some(""));
    }

    #[test]
    fn tabs_cycle_and_wrap() {
        let (mut app, ..) = setup();
        app.handle_event(&press(KeyCode::Tab));
        app.handle_event(&press(KeyCode::BackTab));
        assert_eq!(app.active, 0);

        let (mut app, _dir) = with_two_tabs();
        app.active = 0;
        app.handle_event(&press(KeyCode::Tab));
        assert_eq!(app.active, 1);
        app.handle_event(&press(KeyCode::Tab));
        assert_eq!(app.active, 0);
        app.handle_event(&press(KeyCode::BackTab));
        assert_eq!(app.active, 1);
    }

    #[test]
    fn new_open_becomes_active() {
        let (app, _dir) = with_two_tabs();
        assert_eq!(app.active, 1);
    }

    #[test]
    fn click_selects_tab() {
        let titles = ["a.fa".to_string(), "t.nwk".to_string()];
        assert_eq!(tab_ranges(&titles, 80, 0), [0..6, 7..14]);

        let (mut app, _dir) = with_two_tabs();
        app.active = 0;
        app.handle_event(&click(9, 1));
        assert_eq!(app.active, 0, "a click below the tab bar selects nothing");
        app.handle_event(&click(6, 0));
        assert_eq!(app.active, 0, "a click on the separator selects nothing");
        app.handle_event(&click(9, 0));
        assert_eq!(app.active, 1);
        app.handle_event(&click(0, 0));
        assert_eq!(app.active, 0);
    }

    #[test]
    fn toggles_log_pane() {
        let (mut app, ..) = setup();
        app.handle_event(&key('L'));
        assert!(app.show_log);
        app.handle_event(&key('L'));
        assert!(!app.show_log);
    }

    #[test]
    fn h_after_a_command_opens_its_help_and_runs_nothing() {
        let mut app = App::new(Session::new(None));
        app.handle_event(&key(':'));
        type_str(&mut app, "msa fill -h");
        app.handle_event(&press(KeyCode::Enter));
        let Mode::CommandHelp(help) = &app.mode else {
            panic!("no help box")
        };
        assert_eq!(help.page.title, "help: msa fill");
        assert!(app.session.history().is_empty());
        app.handle_event(&press(KeyCode::Esc));
        assert!(matches!(app.mode, Mode::Normal));
    }

    #[test]
    fn h_after_an_unknown_command_is_an_error() {
        let mut app = App::new(Session::new(None));
        app.handle_event(&key(':'));
        type_str(&mut app, "msa foo -h");
        app.handle_event(&press(KeyCode::Enter));
        assert!(matches!(app.mode, Mode::Normal));
        assert_eq!(
            app.status,
            "error: no command 'msa foo'; :msa -h lists them"
        );
        assert!(app.session.history().is_empty());
    }

    #[test]
    fn command_help_closes_only_on_its_keys() {
        for close in [
            press(KeyCode::Esc),
            press(KeyCode::Enter),
            key('q'),
            key('?'),
        ] {
            let mut app = App::new(Session::new(None));
            app.handle_event(&key(':'));
            type_str(&mut app, "help");
            app.handle_event(&press(KeyCode::Enter));
            app.handle_event(&key('x'));
            assert!(matches!(app.mode, Mode::CommandHelp(_)), "x closed it");
            app.handle_event(&close);
            assert!(matches!(app.mode, Mode::Normal), "{close:?} left it open");
            assert!(!app.quit);
        }
    }

    #[test]
    fn help_closes_on_any_key_but_scrolling() {
        let (mut app, ..) = setup();
        app.handle_event(&key('?'));
        let Mode::Help(scroll) = &app.mode else {
            panic!("help did not open")
        };
        // Only drawing knows how far it can scroll.
        scroll.max.set(5);
        app.handle_event(&key('j'));
        assert!(matches!(&app.mode, Mode::Help(s) if s.at == 1));
        app.handle_event(&key('G'));
        assert!(matches!(&app.mode, Mode::Help(s) if s.at == 5));
        app.handle_event(&key('x'));
        assert!(matches!(app.mode, Mode::Normal));
        for close in [press(KeyCode::Esc), key('q'), key('?')] {
            app.handle_event(&key('?'));
            assert!(matches!(app.mode, Mode::Help(_)));
            app.handle_event(&close);
            assert!(matches!(app.mode, Mode::Normal), "{close:?} left it open");
            assert!(!app.quit);
        }
    }

    #[test]
    fn key_release_is_ignored() {
        let (mut app, ..) = setup();
        let mut release = KeyEvent::new(KeyCode::Char('q'), KeyModifiers::NONE);
        release.kind = KeyEventKind::Release;
        app.handle_event(&Event::Key(release));
        assert!(!app.quit);
    }

    const TRIO: &str = ">s1\nACGT-ACGTA\n>s2\nACGTTACG-A\n>s3 third one\nAC--TACGTA\n";
    /// Scores r1 75%, r2 75%, r3 100%; its tree's tip order is r2, r3, r1.
    const SORTABLE: &str = ">r1\nac-AC\n>r2\n-CGAG\n>r3\nACGAT\n";
    const SORTABLE_TREE: &str = "((r2,r3),r1);";

    /// The names of the visible alignment's rows, top to bottom.
    pub(super) fn row_names(app: &App) -> Vec<String> {
        let (alignment, _) = app.alignment().unwrap();
        (0..alignment.rows())
            .map(|row| alignment.name(row).to_string())
            .collect()
    }

    #[test]
    fn s_sorts_the_rows() {
        let (mut app, _dir) = with_text(SORTABLE);
        app.handle_event(&key('s'));
        settle(&mut app);
        assert_eq!(last(&app), "msa sort --by identity");
        assert_eq!(row_names(&app), ["r3", "r1", "r2"]);
    }

    #[test]
    fn a_sort_clears_the_selection() {
        let (mut app, _dir) = with_text(SORTABLE);
        app.handle_event(&key('V'));
        assert!(view(&app).has_selection());
        app.handle_event(&key('s'));
        settle(&mut app);
        assert!(!view(&app).has_selection());
    }

    /// Press `s`, then `keys` while the sort runs, then let it finish.
    fn sort_under(keys: &str) -> (App, tempfile::TempDir) {
        let (mut app, dir) = with_text(SORTABLE);
        app.handle_event(&key('s'));
        type_str(&mut app, keys);
        settle(&mut app);
        assert_eq!(row_names(&app), ["r3", "r1", "r2"]);
        (app, dir)
    }

    #[test]
    fn a_rename_aimed_at_a_moved_row_is_dropped() {
        let (mut app, _dir) = sort_under("rx");
        assert!(matches!(app.mode, Mode::Normal));
        assert!(
            app.status
                .ends_with("; rows moved, so the rename was dropped"),
            "{}",
            app.status
        );
        enter(&mut app);
        assert_eq!(row_names(&app), ["r3", "r1", "r2"], "nothing renamed");
    }

    #[test]
    fn typing_cannot_start_while_a_sort_runs() {
        let (mut app, _dir) = with_text(SORTABLE);
        app.handle_event(&key('s'));
        app.handle_event(&key('R'));
        assert!(
            app.status.starts_with("error: still busy: sorting"),
            "{}",
            app.status
        );
        assert!(matches!(app.mode, Mode::Normal));
    }

    #[test]
    fn a_fill_waiting_for_its_character_is_dropped_when_rows_move() {
        let (app, _dir) = sort_under("f");
        assert!(matches!(app.mode, Mode::Normal));
        assert!(
            app.status
                .ends_with("; rows moved, so the fill was dropped"),
            "{}",
            app.status
        );
    }

    #[test]
    fn s_on_an_unaligned_file_says_why() {
        let (mut app, _dir) = with_text(">a\nACGT\n>b\nAC\n");
        let before = app.session.history().len();
        app.handle_event(&key('s'));
        settle(&mut app);
        assert!(
            app.status
                .starts_with("error: sorting needs every sequence to be the same length"),
            "{}",
            app.status
        );
        assert_eq!(app.session.history().len(), before);
    }

    #[test]
    fn a_ladderize_clears_the_linked_alignments_selection() {
        let (mut app, dir) = with_text(SORTABLE);
        let tree = dir.path().join("t.nwk");
        fs::write(&tree, SORTABLE_TREE).unwrap();
        type_str(&mut app, &format!(":open {}", tree.display()));
        enter(&mut app);
        app.focus(0);
        app.handle_event(&key('V'));
        assert!(view(&app).has_selection());
        app.focus(1);
        app.handle_event(&key('s'));
        settle(&mut app);
        app.focus(0);
        assert_eq!(row_names(&app), ["r1", "r2", "r3"]);
        assert!(!view(&app).has_selection());
    }

    #[test]
    fn a_fill_keeps_the_selection() {
        let (mut app, _dir) = with_text(SORTABLE);
        app.handle_event(&key('V'));
        type_str(&mut app, ":msa fill --rows 1 --with N");
        enter(&mut app);
        assert_eq!(last(&app), "msa fill --rows 1 --with N");
        assert!(view(&app).has_selection());
    }

    #[test]
    fn sorting_a_linked_alignment_clears_its_selection() {
        let (mut app, dir) = with_text(SORTABLE);
        let tree = dir.path().join("t.nwk");
        fs::write(&tree, SORTABLE_TREE).unwrap();
        type_str(&mut app, &format!(":open {}", tree.display()));
        enter(&mut app);
        app.focus(0);
        app.handle_event(&key('V'));
        app.handle_event(&key('s'));
        settle(&mut app);
        assert_eq!(row_names(&app), ["r3", "r2", "r1"]);
        assert!(!view(&app).has_selection());
    }

    /// An app with two ten-column alignments open; the second is visible.
    fn with_two_alignments() -> (App, TempDir) {
        let dir = tempfile::tempdir().unwrap();
        let mut app = App::new(Session::new(None));
        for name in ["a.fa", "b.fa"] {
            let path = dir.path().join(name);
            fs::write(&path, TRIO).unwrap();
            type_str(&mut app, &format!(":open {}", path.display()));
            enter(&mut app);
        }
        (app, dir)
    }

    fn cols(app: &App, dataset: usize) -> usize {
        app.session.datasets()[dataset].msa().unwrap().cols()
    }

    #[test]
    fn a_typed_command_applies_to_the_visible_tab() {
        let (mut app, _dir) = with_two_alignments();
        app.handle_event(&press(KeyCode::Tab));
        assert_eq!((app.active, app.session.current()), (0, Some(1)));

        type_str(&mut app, ":msa delete-cols --cols 1");
        enter(&mut app);
        let history = app.session.history();
        assert_eq!(
            history[history.len() - 2..],
            ["use 1", "msa delete-cols --cols 1"]
        );
        assert_eq!((cols(&app, 0), cols(&app, 1)), (9, 10));

        // The file is now current, so no second `use` is needed.
        let before = app.session.history().len();
        type_str(&mut app, ":msa delete-cols --cols 1");
        enter(&mut app);
        assert_eq!(app.session.history().len(), before + 1);
        assert_eq!((cols(&app, 0), cols(&app, 1)), (8, 10));
    }

    #[test]
    fn typed_use_moves_the_visible_tab() {
        let (mut app, _dir) = with_two_alignments();
        assert_eq!(app.active, 1);
        type_str(&mut app, ":use 1");
        enter(&mut app);
        assert_eq!((app.active, app.status.as_str()), (0, "using 1: a.fa"));
        type_str(&mut app, ":use 9");
        enter(&mut app);
        assert_eq!(app.status, "error: there is no file 9 (2 are open)");
        assert_eq!(app.active, 0);
    }

    #[test]
    fn opening_a_file_does_not_log_a_use_first() {
        let (mut app, dir) = with_two_alignments();
        app.handle_event(&press(KeyCode::Tab));
        let path = dir.path().join("a.fa");
        type_str(&mut app, &format!(":open {}", path.display()));
        enter(&mut app);
        assert_eq!(app.session.history().len(), 3);
        assert_eq!(app.active, 2);
    }

    #[test]
    fn a_paste_outside_a_prompt_does_nothing() {
        let (mut app, _dir) = with_two_alignments();
        let before = app.session.history().len();
        app.handle_event(&paste("dd\nq\n:msa delete-rows --rows 1\n"));
        assert!(!app.quit && matches!(app.mode, Mode::Normal));
        assert_eq!(app.session.history().len(), before);
        assert_eq!(
            app.status,
            "paste ignored: press : first to paste into the command line"
        );
        app.mode = Mode::Help(Scroll::default());
        app.handle_event(&paste("q"));
        assert!(!app.quit && matches!(app.mode, Mode::Help(_)));
    }

    #[test]
    fn a_paste_into_the_command_line_stops_at_the_first_line_break() {
        let (mut app, ..) = setup();
        type_str(&mut app, ":open ");
        app.handle_event(&paste("/data/x.fa\nq\n"));
        assert_eq!(typed(&app), Some("open /data/x.fa"));
        assert_eq!(app.status, "pasted text was cut at its first line break");
        assert!(app.session.history().is_empty(), "nothing ran");

        // A line break at the very end is not worth a warning.
        let (mut app, ..) = setup();
        type_str(&mut app, ":");
        app.handle_event(&paste("undo\r\n"));
        assert_eq!((typed(&app), app.status.as_str()), (Some("undo"), ""));
    }

    #[test]
    fn the_command_line_is_edited_in_place_and_remembers_lines() {
        let (mut app, ..) = setup();
        type_str(&mut app, ":opn x");
        for _ in 0..3 {
            app.handle_event(&press(KeyCode::Left));
        }
        type_str(&mut app, "e");
        assert_eq!(typed(&app), Some("open x"));
        enter(&mut app);
        assert!(app.status.starts_with("error: "), "{}", app.status);
        type_str(&mut app, ":");
        app.handle_event(&press(KeyCode::Up));
        assert_eq!(typed(&app), Some("open x"));
        app.handle_event(&press(KeyCode::Down));
        assert_eq!(typed(&app), Some(""));
        // Leaving part-way through the history does not carry over.
        app.handle_event(&press(KeyCode::Up));
        app.handle_event(&press(KeyCode::Esc));
        type_str(&mut app, ":");
        app.handle_event(&ctrl('a'));
        app.handle_event(&press(KeyCode::Up));
        assert_eq!(typed(&app), Some("open x"));
    }

    #[test]
    fn an_empty_command_line_is_not_an_error() {
        let (mut app, ..) = setup();
        app.status = "kept".to_string();
        type_str(&mut app, ":  ");
        enter(&mut app);
        assert!(matches!(app.mode, Mode::Normal));
        assert_eq!(app.status, "kept");
    }

    #[test]
    fn a_leading_tilde_becomes_the_home_directory() {
        use std::path::Path;
        let home = Path::new("/home/u");
        let open = |path: &str| Command::Open {
            path: path.into(),
            kind: None,
        };
        assert_eq!(
            expand_home(open("~/x.fa"), Some(home)),
            open("/home/u/x.fa")
        );
        assert_eq!(expand_home(open("~"), Some(home)), open("/home/u"));
        assert_eq!(
            expand_home(open("~user/x.fa"), Some(home)),
            open("~user/x.fa")
        );
        assert_eq!(expand_home(open("a~/x.fa"), Some(home)), open("a~/x.fa"));
        assert_eq!(expand_home(open("~/x.fa"), None), open("~/x.fa"));
        let extract = Command::parse_line("msa extract --out ~/o.fa").unwrap();
        assert_eq!(
            expand_home(extract, Some(home)).to_line().unwrap(),
            "msa extract --out /home/u/o.fa"
        );
    }

    #[test]
    fn an_open_runs_in_the_background() {
        let (mut app, _dir, fa, _) = setup();
        type_str(&mut app, &format!(":open {}", fa.display()));
        app.handle_event(&press(KeyCode::Enter));
        assert_eq!(app.status, "opening a.fa…");
        assert!(app.wants_tick() && app.session.datasets().is_empty());
        assert_eq!(app.outbox.len(), 1);
        settle(&mut app);
        assert!(app.status.starts_with("opened "), "{}", app.status);
        assert!(!app.wants_tick() && app.busy.is_none());
        assert_eq!((app.session.datasets().len(), app.active), (1, 0));
    }

    #[test]
    fn commands_are_refused_while_a_job_runs() {
        let (mut app, dir) = with_two_alignments();
        type_str(
            &mut app,
            &format!(":open {}", dir.path().join("a.fa").display()),
        );
        app.handle_event(&press(KeyCode::Enter));
        let before = app.session.history().len();
        type_str(&mut app, ":msa delete-cols --cols 1");
        app.handle_event(&press(KeyCode::Enter));
        assert_eq!(app.status, "error: still busy: opening a.fa (Esc cancels)");
        assert_eq!(app.session.history().len(), before);
        assert_eq!(
            cols(&app, 1),
            10,
            "the refused command was not kept for later"
        );
        settle(&mut app);
        assert_eq!(cols(&app, 1), 10);
        assert_eq!(app.session.datasets().len(), 3);
        assert_eq!(app.active, 2, "the file that was opened is shown");
    }

    #[test]
    fn escape_cancels_the_running_job() {
        let (mut app, _dir, fa, _) = setup();
        type_str(&mut app, &format!(":open {}", fa.display()));
        app.handle_event(&press(KeyCode::Enter));
        app.handle_event(&press(KeyCode::Esc));
        assert_eq!(app.status, "cancelling…");
        settle(&mut app);
        assert_eq!(app.status, "cancelled");
        assert!(app.session.datasets().is_empty() && app.busy.is_none());
    }

    #[test]
    fn queued_opens_run_one_after_another_and_an_error_stays_visible() {
        let (mut app, dir, fa, nwk) = setup();
        let bad = dir.path().join("bad.fa");
        fs::write(&bad, "this is not fasta").unwrap();
        for path in [&fa, &bad, &nwk] {
            app.enqueue(Command::Open {
                path: path.clone(),
                kind: None,
            });
        }
        settle(&mut app);
        assert_eq!(app.session.datasets().len(), 2);
        assert!(
            app.status.starts_with("error: ") && app.status.contains("bad.fa"),
            "{}",
            app.status
        );
        assert!(app.queue.is_empty());
        // What the user does next is reported as usual.
        type_str(&mut app, ":use 1");
        enter(&mut app);
        assert_eq!(app.status, "using 1: a.fa");
    }

    /// a.fa is open and shown; b.fa is queued and its open has started.
    fn with_b_loading() -> (App, TempDir) {
        let dir = tempfile::tempdir().unwrap();
        let mut app = App::new(Session::new(None));
        app.resize(Size::new(80, 12));
        let (a, b) = (dir.path().join("a.fa"), dir.path().join("b.fa"));
        fs::write(&a, TRIO).unwrap();
        fs::write(&b, TRIO).unwrap();
        open_file(&mut app, &a);
        app.enqueue(Command::Open {
            path: b,
            kind: None,
        });
        app.pump();
        assert!(app.busy.is_some());
        (app, dir)
    }

    #[test]
    fn a_queued_open_does_not_take_the_tab_from_a_pending_gesture() {
        // A rename prompt started on a.fa renames a.fa.
        let (mut app, _dir) = with_b_loading();
        type_str(&mut app, "jjr");
        settle(&mut app);
        assert_eq!(app.session.datasets().len(), 2);
        assert_eq!(app.active, 0, "the tab stays on a.fa");
        for _ in 0.."s3 third one".len() {
            app.handle_event(&press(KeyCode::Backspace));
        }
        type_str(&mut app, "renamed");
        enter(&mut app);
        assert_eq!(app.session.datasets()[0].msa().unwrap().name(2), "renamed");
        assert_eq!(
            app.session.datasets()[1].msa().unwrap().name(2),
            "s3 third one"
        );

        // So does a fill waiting for its character.
        let (mut app, _dir) = with_b_loading();
        type_str(&mut app, "f");
        settle(&mut app);
        type_str(&mut app, "N");
        settle(&mut app);
        assert_eq!(app.active, 0);
        assert!(app.session.datasets()[0].msa().unwrap().is_modified());
        assert!(!app.session.datasets()[1].msa().unwrap().is_modified());

        // With nothing pending, the newly opened file is shown, as before.
        let (mut app, _dir) = with_b_loading();
        settle(&mut app);
        assert_eq!(app.active, 1);
    }

    #[test]
    fn a_tab_chosen_during_an_extract_stays_chosen() {
        let (mut app, dir) = with_two_alignments();
        type_str(
            &mut app,
            &format!(":msa extract --out {}", dir.path().join("o.fa").display()),
        );
        app.handle_event(&press(KeyCode::Enter));
        assert_eq!(app.status, "writing o.fa…");
        app.handle_event(&press(KeyCode::Tab));
        settle(&mut app);
        assert!(app.status.starts_with("wrote "), "{}", app.status);
        assert_eq!(app.active, 0);
    }

    use crate::msa_view::{Cell, Colouring, MsaView};
    use crate::ui::grid::{GridLayout, cursor_position};
    use ratatui::layout::Size;

    /// An app showing the 5 x 60 fixture on a 70 x 9 screen.
    fn with_grid() -> App {
        let mut app = App::new(Session::new(None));
        app.resize(Size::new(70, 9));
        app.enqueue(Command::Open {
            path: "tests/data/grid.fa".into(),
            kind: None,
        });
        settle(&mut app);
        app
    }

    /// The view of the alignment on the visible tab.
    pub(super) fn view(app: &App) -> &MsaView {
        app.alignment().expect("an alignment is shown").1
    }

    fn view_of(app: &App) -> &MsaView {
        view(app)
    }

    fn active_layout(app: &App) -> GridLayout {
        ui::grid_of(app).expect("an alignment is shown")
    }

    fn wheel(kind: MouseEventKind, modifiers: KeyModifiers) -> Event {
        Event::Mouse(MouseEvent {
            kind,
            column: 30,
            row: 3,
            modifiers,
        })
    }

    /// 40 sequences x 300 columns: too wide and too tall for 80 x 12.
    fn big() -> String {
        (0..40)
            .map(|i| format!(">s{i}\n{}\n", "ACGT".repeat(75)))
            .collect()
    }

    /// `W` as a terminal sends it: Shift held.
    fn wrap_key() -> Event {
        Event::Key(KeyEvent::new(KeyCode::Char('W'), KeyModifiers::SHIFT))
    }

    #[test]
    fn w_cycles_the_bands_and_says_how_many_fit() {
        let (mut app, _dir) = with_text(&big());
        let width = app.screen_shape().cols;
        app.handle_event(&wrap_key());
        assert_eq!(active_layout(&app).bands, 2);
        assert_eq!(app.screen_shape().cols, 2 * width);
        assert_eq!(app.status, "wrap: 2 bands");
        app.handle_event(&wrap_key());
        assert_eq!(app.status, "wrap: 3 bands, 2 fit");
        app.handle_event(&wrap_key());
        app.handle_event(&wrap_key());
        assert_eq!(active_layout(&app).bands, 1);
        assert_eq!(app.status, "wrap off");
        assert_eq!(app.screen_shape().cols, width);
    }

    #[test]
    fn shift_right_pages_by_every_band() {
        let (mut app, _dir) = with_text(&big());
        app.handle_event(&wrap_key());
        let wrapped = app.screen_shape().cols;
        app.handle_event(&Event::Key(KeyEvent::new(
            KeyCode::Right,
            KeyModifiers::SHIFT,
        )));
        assert_eq!(view(&app).left, wrapped);
        assert_eq!(view(&app).cursor.col, wrapped);
    }

    #[test]
    fn the_wheel_over_a_lower_band_ruler_scrolls_sideways() {
        let (mut app, _dir) = with_text(&big());
        app.handle_event(&wrap_key());
        let ruler = active_layout(&app).band(1).ruler;
        app.handle_event(&mouse(
            MouseEventKind::ScrollDown,
            (ruler.x + 5, ruler.y),
            NONE,
        ));
        assert_eq!((view(&app).left, view(&app).top), (10, 0));
    }

    #[test]
    fn a_click_in_a_lower_band_puts_the_cursor_on_its_column() {
        let (mut app, _dir) = with_text(&big());
        app.handle_event(&wrap_key());
        let l = active_layout(&app);
        let cells = l.band(1).cells;
        let press = MouseEventKind::Down(MouseButton::Left);
        app.handle_event(&mouse(press, (cells.x + 2, cells.y + 1), NONE));
        let col = l.cells.width as usize + 2;
        assert_eq!(view(&app).cursor, Cell { row: 1, col });
    }

    #[test]
    fn a_drag_in_a_lower_band_selects_its_cells_without_scrolling() {
        let (mut app, _dir) = with_text(&big());
        app.handle_event(&wrap_key());
        let l = active_layout(&app);
        let (cells, w) = (l.band(1).cells, l.cells.width as usize);
        let press = MouseEventKind::Down(MouseButton::Left);
        let drag = MouseEventKind::Drag(MouseButton::Left);
        app.handle_event(&mouse(press, (cells.x + 2, cells.y + 1), NONE));
        app.handle_event(&mouse(drag, (cells.x + 5, cells.y + 2), NONE));
        assert_eq!((view(&app).top, view(&app).left), (0, 0));
        assert_eq!(view(&app).cursor, Cell { row: 2, col: w + 5 });
    }

    #[test]
    fn a_column_drag_on_a_lower_ruler_picks_its_columns() {
        let (mut app, _dir) = with_text(&big());
        app.handle_event(&wrap_key());
        let l = active_layout(&app);
        let (ruler, w) = (l.band(1).ruler, l.cells.width as usize);
        let press = MouseEventKind::Down(MouseButton::Left);
        let drag = MouseEventKind::Drag(MouseButton::Left);
        app.handle_event(&mouse(press, (ruler.x + 2, ruler.y), NONE));
        app.handle_event(&mouse(drag, (ruler.x + 6, ruler.y), NONE));
        assert_eq!(view(&app).left, 0);
        assert_eq!(view(&app).cursor.col, w + 6);
    }

    #[test]
    fn a_drag_past_the_bottom_of_its_band_scrolls_rows() {
        // The pointer going on into the band below still means "further
        // down" for a drag that started in the band above.
        let (mut app, _dir) = with_text(&big());
        app.handle_event(&wrap_key());
        let l = active_layout(&app);
        let (cells, below) = (l.cells, l.band(1).cells);
        let press = MouseEventKind::Down(MouseButton::Left);
        let drag = MouseEventKind::Drag(MouseButton::Left);
        app.handle_event(&mouse(press, (cells.x + 2, cells.y + 1), NONE));
        app.handle_event(&mouse(drag, (cells.x + 4, below.y + 1), NONE));
        assert_eq!((view(&app).top, view(&app).left), (1, 0));
        let last_line = cells.height as usize - 1;
        assert_eq!(
            view(&app).cursor,
            Cell {
                row: 1 + last_line,
                col: 4
            }
        );
    }

    #[test]
    fn a_drag_to_the_edge_of_its_band_scrolls_columns() {
        let (mut app, _dir) = with_text(&big());
        app.handle_event(&wrap_key());
        let cells = active_layout(&app).cells;
        let press = MouseEventKind::Down(MouseButton::Left);
        let drag = MouseEventKind::Drag(MouseButton::Left);
        app.handle_event(&mouse(press, (cells.x + 2, cells.y + 1), NONE));
        app.handle_event(&mouse(drag, (cells.right() - 1, cells.y + 1), NONE));
        assert_eq!((view(&app).top, view(&app).left), (0, 1));
        assert_eq!(view(&app).cursor.col, cells.width as usize);
        // A drag in the lower band scrolls back at its left edge.
        let lower = active_layout(&app).band(1).cells;
        app.handle_event(&mouse(MouseEventKind::Up(MouseButton::Left), (0, 0), NONE));
        app.handle_event(&mouse(press, (lower.x + 3, lower.y + 1), NONE));
        app.handle_event(&mouse(drag, (lower.x.saturating_sub(1), lower.y + 1), NONE));
        assert_eq!(view(&app).left, 0);
    }

    #[test]
    fn the_fit_count_matches_the_bands_shown() {
        // A narrow terminal, where the longer status takes another line.
        let (mut app, _dir) = with_text(&big());
        app.resize(Size::new(17, 12));
        for _ in 0..3 {
            app.handle_event(&wrap_key());
            let shown = active_layout(&app).bands;
            let wanted = view(&app).wrap;
            if shown < wanted {
                assert!(
                    app.status.ends_with(&format!("{shown} fit")),
                    "{wanted} wanted, {shown} shown: {:?}",
                    app.status
                );
            }
        }
    }

    /// Drag with the left button held at `at`, `times` times over.
    fn drag_at(app: &mut App, at: (u16, u16), times: usize) {
        for _ in 0..times {
            app.handle_event(&mouse(MouseEventKind::Drag(MouseButton::Left), at, NONE));
        }
    }

    #[test]
    fn a_drag_in_the_top_band_reaches_the_last_column() {
        let (mut app, _dir) = with_text(&big());
        app.handle_event(&wrap_key());
        let cells = active_layout(&app).cells;
        let press = MouseEventKind::Down(MouseButton::Left);
        app.handle_event(&mouse(press, (cells.x + 2, cells.y + 1), NONE));
        drag_at(&mut app, (cells.right() - 1, cells.y + 1), 400);
        assert_eq!(view(&app).cursor.col, 299);
    }

    #[test]
    fn a_drag_in_a_lower_band_reaches_the_first_column() {
        let (mut app, _dir) = with_text(&big());
        app.handle_event(&wrap_key());
        let lower = active_layout(&app).band(1).cells;
        let press = MouseEventKind::Down(MouseButton::Left);
        app.handle_event(&mouse(press, (lower.x + 2, lower.y + 1), NONE));
        drag_at(&mut app, (lower.x - 1, lower.y + 1), 400);
        assert_eq!(view(&app).cursor.col, 0);
        assert_eq!(view(&app).left, 0);
    }

    #[test]
    fn zooming_out_and_in_keeps_the_wrap() {
        let (mut app, _dir) = with_text(&big());
        app.handle_event(&wrap_key());
        app.handle_event(&key('-'));
        assert_eq!(active_layout(&app).bands, 1);
        app.handle_event(&wrap_key());
        assert_eq!(app.status, "wrap: 3 bands (zoom in to see)");
        app.handle_event(&key('+'));
        assert_eq!(active_layout(&app).bands, 2);
    }

    #[test]
    fn the_wheel_over_the_column_numbers_scrolls_sideways() {
        // For terminals that never pass on sideways scrolling, Apple's
        // Terminal among them.
        let (mut app, _dir) = with_text(&big());
        let ruler = active_layout(&app).ruler;
        let over_ruler = (ruler.x + 5, ruler.y);
        app.handle_event(&mouse(MouseEventKind::ScrollDown, over_ruler, NONE));
        assert_eq!((view(&app).left, view(&app).top), (10, 0));
        app.handle_event(&mouse(MouseEventKind::ScrollUp, over_ruler, NONE));
        assert_eq!((view(&app).left, view(&app).top), (0, 0));
        // Over the sequences the wheel still scrolls rows.
        let over_cells = (ruler.x + 5, ruler.y + 3);
        app.handle_event(&mouse(MouseEventKind::ScrollDown, over_cells, NONE));
        assert_eq!((view(&app).left, view(&app).top), (0, 3));
    }

    #[test]
    fn shift_arrows_move_a_screen_at_a_time() {
        let (mut app, _dir) = with_text(&big());
        let screen = app.screen_shape();
        let shifted = |code| Event::Key(KeyEvent::new(code, KeyModifiers::SHIFT));
        app.handle_event(&shifted(KeyCode::Right));
        assert_eq!(view(&app).cursor.col, screen.cols);
        assert_eq!(view(&app).left, screen.cols, "the next screen of columns");
        app.handle_event(&shifted(KeyCode::Down));
        assert_eq!(view(&app).cursor.row, screen.rows);
        app.handle_event(&shifted(KeyCode::Left));
        app.handle_event(&shifted(KeyCode::Up));
        assert_eq!(view(&app).cursor, Cell { row: 0, col: 0 });
        // Unshifted, the arrows still move one cell.
        app.handle_event(&press(KeyCode::Right));
        assert_eq!(view(&app).cursor.col, 1);
    }

    #[test]
    fn keys_move_the_cursor_and_the_screen_follows() {
        let mut app = with_grid();
        for c in "lllj".chars() {
            app.handle_event(&key(c));
        }
        assert_eq!(view(&app).cursor, Cell { row: 1, col: 3 });
        app.handle_event(&key('h'));
        app.handle_event(&key('k'));
        app.handle_event(&press(KeyCode::Right));
        app.handle_event(&press(KeyCode::Down));
        assert_eq!(view(&app).cursor, Cell { row: 1, col: 3 });
        app.handle_event(&press(KeyCode::End));
        assert_eq!(view(&app).cursor.col, 59);
        assert_eq!(
            view(&app).left,
            17,
            "43 columns fit; the last one is on screen"
        );
        app.handle_event(&press(KeyCode::Home));
        assert_eq!((view(&app).cursor.col, view(&app).left), (0, 0));
        app.handle_event(&press(KeyCode::PageDown));
        assert_eq!(view(&app).cursor.row, 4, "stops at the last row");
        app.handle_event(&press(KeyCode::PageUp));
        assert_eq!(view(&app).cursor.row, 0);
    }

    #[test]
    fn go_to_moves_or_explains() {
        let mut app = with_grid();
        type_str(&mut app, "g3,50");
        enter(&mut app);
        assert_eq!(view(&app).cursor, Cell { row: 2, col: 49 });
        assert_eq!(view(&app).left, 7);
        for (typed, status) in [
            ("g99,1", "error: row 99 is past the last row (5)"),
            ("g999", "error: column 999 is past the last column (60)"),
            (
                "gx",
                "error: go to: give a column (27), a row and column (12,27) or a row (12,)",
            ),
        ] {
            type_str(&mut app, typed);
            enter(&mut app);
            assert_eq!(app.status, status);
            assert_eq!(view(&app).cursor, Cell { row: 2, col: 49 });
        }
        assert_eq!(app.session.history().len(), 1, "moving is not logged");
    }

    #[test]
    fn the_wheel_scrolls_and_view_keys_change_only_the_view() {
        let mut app = with_grid();
        app.handle_event(&wheel(MouseEventKind::ScrollRight, KeyModifiers::NONE));
        assert_eq!((view(&app).left, view(&app).cursor.col), (10, 0));
        app.handle_event(&wheel(MouseEventKind::ScrollUp, KeyModifiers::SHIFT));
        assert_eq!(view(&app).left, 0);
        app.handle_event(&wheel(MouseEventKind::ScrollDown, KeyModifiers::NONE));
        assert_eq!(
            view(&app).top,
            0,
            "five rows fit, so there is nothing to scroll"
        );
        app.handle_event(&key(']'));
        app.handle_event(&key('c'));
        assert_eq!(
            (view(&app).name_width, view(&app).colouring),
            (28, Colouring::Residue)
        );
        assert_eq!(app.session.history().len(), 1);
    }

    #[test]
    fn each_file_keeps_its_own_place_and_closing_forgets_it() {
        let (mut app, _dir) = with_two_alignments();
        app.handle_event(&key('l'));
        app.handle_event(&press(KeyCode::Tab));
        assert_eq!(view(&app).cursor, Cell::default());
        app.handle_event(&press(KeyCode::Tab));
        assert_eq!(view(&app).cursor, Cell { row: 0, col: 1 });
        type_str(&mut app, ":close");
        enter(&mut app);
        assert_eq!(app.views.len(), 1);
        assert_eq!(app.active, 0);
    }

    #[test]
    fn shrinking_the_terminal_keeps_the_cursor_on_screen() {
        let mut app = with_grid();
        app.handle_event(&press(KeyCode::End));
        app.handle_event(&Event::Resize(40, 6));
        let l = active_layout(&app);
        assert!(cursor_position(&l, view(&app)).is_some());
    }

    #[test]
    fn grid_keys_are_harmless_without_an_alignment() {
        let (mut app, ..) = setup();
        for c in "hjklgc[]".chars() {
            app.handle_event(&key(c));
        }
        app.handle_event(&wheel(MouseEventKind::ScrollDown, KeyModifiers::NONE));
        assert!(matches!(app.mode, Mode::Normal) && !app.quit);
    }

    use crate::msa_view::Region;
    use ratatui::layout::Rect;

    fn open_file(app: &mut App, path: &std::path::Path) {
        app.enqueue(Command::Open {
            path: path.to_path_buf(),
            kind: None,
        });
        settle(app);
        assert!(app.status.starts_with("opened "), "{}", app.status);
    }

    /// An app showing `text`, saved as `a.fa`, on an 80 x 12 screen.
    pub(super) fn with_text(text: &str) -> (App, TempDir) {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("a.fa");
        fs::write(&path, text).unwrap();
        let mut app = App::new(Session::new(None));
        app.resize(Size::new(80, 12));
        open_file(&mut app, &path);
        (app, dir)
    }

    fn with_trio() -> (App, TempDir) {
        with_text(TRIO)
    }

    /// The newest line of the log.
    pub(super) fn last(app: &App) -> &str {
        app.session.history().last().unwrap()
    }

    /// One whole row of the visible alignment.
    fn seq(app: &App, row: usize) -> String {
        let (alignment, _) = app.alignment().unwrap();
        let mut out = Vec::new();
        alignment.residues(row, 0..alignment.cols(), &mut out);
        String::from_utf8(out).unwrap()
    }

    /// Where on screen a cell is.
    fn at(app: &App, row: usize, col: usize) -> (u16, u16) {
        let (cells, view) = (active_layout(app).cells, view(app));
        (
            cells.x + (col - view.left) as u16,
            cells.y + (row - view.top) as u16,
        )
    }

    fn name_at(app: &App, row: usize) -> (u16, u16) {
        (
            active_layout(app).names.x + 1,
            at(app, row, view(app).left).1,
        )
    }

    fn ruler_at(app: &App, col: usize) -> (u16, u16) {
        (at(app, view(app).top, col).0, active_layout(app).ruler.y)
    }

    fn mouse(kind: MouseEventKind, (column, row): (u16, u16), modifiers: KeyModifiers) -> Event {
        Event::Mouse(MouseEvent {
            kind,
            column,
            row,
            modifiers,
        })
    }

    const NONE: KeyModifiers = KeyModifiers::NONE;
    const LEFT: MouseButton = MouseButton::Left;

    #[test]
    fn keys_select_and_d_does_the_right_thing_for_each_kind() {
        // (keys typed, command logged, sequence 1 afterwards)
        for (keys, logged, first) in [
            ("jVd", "msa delete-rows --rows 2", "ACGT-ACGTA"),
            ("jVjd", "msa delete-rows --rows 2-3", "ACGT-ACGTA"),
            ("lllCld", "msa delete-cols --cols 4-5", "ACGACGTA"),
            (
                "lvljd",
                "msa fill --rows 1-2 --cols 2-3 --with=-",
                "A--T-ACGTA",
            ),
            ("d", "msa fill --rows 1 --cols 1 --with=-", "-CGT-ACGTA"),
            ("fN", "msa fill --rows 1 --cols 1 --with N", "NCGT-ACGTA"),
            ("VfN", "msa fill --rows 1 --with N", "NNNNNNNNNN"),
            ("llClfx", "msa fill --cols 3-4 --with x", "ACxx-ACGTA"),
        ] {
            let (mut app, _dir) = with_trio();
            type_str(&mut app, keys);
            assert_eq!(last(&app), logged, "{keys}");
            assert_eq!(seq(&app, 0), first, "{keys}");
            assert!(!app.status.starts_with("error"), "{keys}: {}", app.status);
        }
    }

    #[test]
    fn delete_and_backspace_are_d() {
        for code in [KeyCode::Delete, KeyCode::Backspace] {
            let (mut app, _dir) = with_trio();
            type_str(&mut app, "V");
            app.handle_event(&press(code));
            assert_eq!(last(&app), "msa delete-rows --rows 1");
        }
    }

    #[test]
    fn the_selection_goes_after_a_deletion_and_stays_after_a_fill() {
        let (mut app, _dir) = with_trio();
        type_str(&mut app, "jjVd");
        assert_eq!(view(&app).select, None);
        assert_eq!(
            view(&app).cursor.row,
            1,
            "the cursor was on the row that went"
        );
        type_str(&mut app, "vlfN");
        assert!(view(&app).select.is_some());
        app.handle_event(&press(KeyCode::Esc));
        assert_eq!(view(&app).select, None);
    }

    #[test]
    fn undo_redo_and_their_refusals() {
        let (mut app, _dir) = with_trio();
        type_str(&mut app, "u");
        assert_eq!(app.status, "error: nothing to undo");
        type_str(&mut app, "du");
        assert_eq!((last(&app), seq(&app, 0).as_str()), ("undo", "ACGT-ACGTA"));
        type_str(&mut app, "U");
        assert_eq!((last(&app), seq(&app, 0).as_str()), ("redo", "-CGT-ACGTA"));
    }

    #[test]
    fn fill_waits_for_a_character_and_escape_cancels() {
        let (mut app, _dir) = with_trio();
        type_str(&mut app, "f");
        assert!(matches!(app.mode, Mode::FillChar));
        app.handle_event(&press(KeyCode::Esc));
        assert!(matches!(app.mode, Mode::Normal));
        assert_eq!(app.session.history().len(), 1);
        type_str(&mut app, "f>");
        assert!(
            app.status.starts_with("error: the fill character"),
            "{}",
            app.status
        );
        assert!(matches!(app.mode, Mode::Normal));
    }

    #[test]
    fn rename_edits_the_name_in_a_prompt() {
        let (mut app, _dir) = with_trio();
        type_str(&mut app, "jjr");
        assert_eq!(typed(&app), Some("s3 third one"));
        app.handle_event(&ctrl('u'));
        type_str(&mut app, "new name");
        enter(&mut app);
        assert_eq!(last(&app), "msa rename --rows 3 --to 'new name'");
        let before = app.session.history().len();
        type_str(&mut app, "r");
        enter(&mut app);
        type_str(&mut app, "r");
        app.handle_event(&press(KeyCode::Esc));
        assert_eq!(
            app.session.history().len(),
            before,
            "unchanged or cancelled: nothing logged"
        );
    }

    #[test]
    fn extract_opens_the_command_line_filled_in() {
        for (keys, line) in [
            ("e", "msa extract --out "),
            ("jVe", "msa extract --rows 2 --out "),
            ("lCle", "msa extract --cols 2-3 --out "),
            ("vjle", "msa extract --rows 1-2 --cols 1-2 --out "),
        ] {
            let (mut app, _dir) = with_trio();
            type_str(&mut app, keys);
            assert_eq!(typed(&app), Some(line), "{keys}");
        }
        let (mut app, dir) = with_trio();
        let out = dir.path().join("part.fa");
        type_str(&mut app, "vjle");
        type_str(&mut app, out.to_str().unwrap());
        enter(&mut app);
        assert_eq!(fs::read_to_string(&out).unwrap(), ">s1\nAC\n>s2\nAC\n");
    }

    #[test]
    fn the_mouse_selects_blocks_sequences_and_columns() {
        let (mut app, _dir) = with_trio();
        app.handle_event(&mouse(MouseEventKind::Down(LEFT), at(&app, 0, 2), NONE));
        assert_eq!(
            (view(&app).cursor, view(&app).select),
            (Cell { row: 0, col: 2 }, None)
        );
        app.handle_event(&mouse(MouseEventKind::Drag(LEFT), at(&app, 1, 4), NONE));
        app.handle_event(&mouse(MouseEventKind::Up(LEFT), at(&app, 1, 4), NONE));
        assert_eq!(
            view(&app).region(Shape::of(app.alignment().unwrap().0)),
            Some(Region {
                rows: Ranges::one(0..2),
                cols: Ranges::one(2..5)
            })
        );

        app.handle_event(&mouse(MouseEventKind::Down(LEFT), name_at(&app, 1), NONE));
        assert_eq!(
            view(&app).region(Shape::of(app.alignment().unwrap().0)),
            Some(Region {
                rows: Ranges::one(1..2),
                cols: None
            })
        );
        app.handle_event(&mouse(MouseEventKind::Drag(LEFT), name_at(&app, 2), NONE));
        assert_eq!(
            view(&app).region(Shape::of(app.alignment().unwrap().0)),
            Some(Region {
                rows: Ranges::one(1..3),
                cols: None
            })
        );
        app.handle_event(&mouse(MouseEventKind::Up(LEFT), name_at(&app, 2), NONE));

        app.handle_event(&mouse(MouseEventKind::Down(LEFT), ruler_at(&app, 3), NONE));
        app.handle_event(&mouse(MouseEventKind::Drag(LEFT), ruler_at(&app, 6), NONE));
        assert_eq!(
            view(&app).region(Shape::of(app.alignment().unwrap().0)),
            Some(Region {
                rows: None,
                cols: Ranges::one(3..7)
            })
        );
        type_str(&mut app, "d");
        assert_eq!(last(&app), "msa delete-cols --cols 4-7");
    }

    /// The selected rows and columns as a command names them, `-` for all
    /// and `none` with nothing selected.
    fn selected(app: &App) -> String {
        let text = |r: &Option<Ranges>| r.as_ref().map_or("-".to_string(), Ranges::to_string);
        match view(app).region(Shape::of(app.alignment().unwrap().0)) {
            Some(region) => format!("{} × {}", text(&region.rows), text(&region.cols)),
            None => "none".to_string(),
        }
    }

    fn press_at(app: &mut App, button: MouseButton, place: impl Fn(&App) -> (u16, u16)) {
        let at = place(app);
        app.handle_event(&mouse(MouseEventKind::Down(button), at, NONE));
        app.handle_event(&mouse(MouseEventKind::Up(button), at, NONE));
    }

    #[test]
    fn space_picks_scattered_rows_and_d_deletes_them() {
        for (keys, logged) in [
            (" jj d", "msa delete-rows --rows 1,3"),
            ("V jj d", "msa delete-rows --rows 1,3"),
            ("C ll Cld", "msa delete-cols --cols 1,3-4"),
        ] {
            let (mut app, _dir) = with_trio();
            type_str(&mut app, keys);
            assert_eq!(last(&app), logged, "{keys}");
            assert!(!app.status.starts_with("error"), "{keys}: {}", app.status);
        }
        let (mut app, _dir) = with_trio();
        type_str(&mut app, " jj e");
        assert_eq!(prompt_text(&app), ":msa extract --rows 1,3 --out ");
    }

    #[test]
    fn right_click_toggles_names_and_column_numbers() {
        let (mut app, _dir) = with_trio();
        press_at(&mut app, MouseButton::Right, |a| name_at(a, 0));
        press_at(&mut app, MouseButton::Right, |a| name_at(a, 2));
        assert_eq!(selected(&app), "1,3 × -");
        press_at(&mut app, MouseButton::Right, |a| name_at(a, 2));
        assert_eq!(selected(&app), "1 × -", "a second right-click unpicks");
        press_at(&mut app, MouseButton::Right, |a| ruler_at(a, 4));
        assert_eq!(selected(&app), "- × 5");
        press_at(&mut app, MouseButton::Right, |a| ruler_at(a, 7));
        assert_eq!(selected(&app), "- × 5,8");
    }

    #[test]
    fn a_right_drag_adds_a_run_of_names() {
        let (mut app, _dir) = with_trio();
        let right = MouseButton::Right;
        press_at(&mut app, right, |a| name_at(a, 0));
        app.handle_event(&mouse(MouseEventKind::Down(right), name_at(&app, 1), NONE));
        app.handle_event(&mouse(MouseEventKind::Drag(right), name_at(&app, 2), NONE));
        app.handle_event(&mouse(MouseEventKind::Up(right), name_at(&app, 2), NONE));
        assert_eq!(selected(&app), "1-3 × -");
        // Every sequence cannot go, so columns show the delete.
        press_at(&mut app, right, |a| ruler_at(a, 0));
        app.handle_event(&mouse(MouseEventKind::Down(right), ruler_at(&app, 3), NONE));
        app.handle_event(&mouse(MouseEventKind::Drag(right), ruler_at(&app, 5), NONE));
        app.handle_event(&mouse(MouseEventKind::Up(right), ruler_at(&app, 5), NONE));
        type_str(&mut app, "d");
        assert_eq!(last(&app), "msa delete-cols --cols 1,4-6");
    }

    #[test]
    fn a_right_click_picks_one_and_the_cursor_does_not_stretch_it() {
        let (mut app, _dir) = with_trio();
        press_at(&mut app, MouseButton::Right, |a| name_at(a, 0));
        type_str(&mut app, "jj");
        assert_eq!(selected(&app), "1 × -");
        type_str(&mut app, " ");
        assert_eq!(selected(&app), "1,3 × -");
        // A right-press on a cell still extends the block it is part of.
        press_at(&mut app, LEFT, |a| at(a, 0, 1));
        press_at(&mut app, MouseButton::Right, |a| at(a, 1, 2));
        type_str(&mut app, "l");
        assert_eq!(selected(&app), "1-2 × 2-4");
    }

    #[test]
    fn a_left_click_starts_over() {
        let (mut app, _dir) = with_trio();
        press_at(&mut app, MouseButton::Right, |a| name_at(a, 0));
        press_at(&mut app, MouseButton::Right, |a| name_at(a, 2));
        press_at(&mut app, LEFT, |a| at(a, 1, 1));
        assert!(!view(&app).has_selection());
        press_at(&mut app, MouseButton::Right, |a| name_at(a, 0));
        press_at(&mut app, LEFT, |a| name_at(a, 2));
        assert_eq!(
            selected(&app),
            "3 × -",
            "a left-click on a name starts over"
        );
    }

    #[test]
    fn picks_go_after_a_delete_and_an_undo() {
        let (mut app, _dir) = with_trio();
        type_str(&mut app, " jj d");
        assert!(!view(&app).has_selection());
        type_str(&mut app, " ");
        assert!(view(&app).has_selection());
        type_str(&mut app, "u");
        assert!(!view(&app).has_selection());
        // Unpicking the last row leaves nothing selected: d gaps a cell.
        type_str(&mut app, "jj  d");
        assert_eq!(last(&app), "msa fill --rows 3 --cols 1 --with=-");
    }

    #[test]
    fn esc_clears_picks() {
        let (mut app, _dir) = with_trio();
        type_str(&mut app, " jj ");
        app.handle_event(&press(KeyCode::Esc));
        assert!(!view(&app).has_selection());
    }

    #[test]
    fn right_click_and_shift_click_extend() {
        for (button, modifiers) in [
            (MouseButton::Right, NONE),
            (MouseButton::Left, KeyModifiers::SHIFT),
        ] {
            let (mut app, _dir) = with_trio();
            app.handle_event(&mouse(MouseEventKind::Down(LEFT), at(&app, 0, 1), NONE));
            app.handle_event(&mouse(MouseEventKind::Up(LEFT), at(&app, 0, 1), NONE));
            app.handle_event(&mouse(
                MouseEventKind::Down(button),
                at(&app, 2, 3),
                modifiers,
            ));
            assert_eq!(
                view(&app).region(Shape::of(app.alignment().unwrap().0)),
                Some(Region {
                    rows: Ranges::one(0..3),
                    cols: Ranges::one(1..4)
                })
            );
        }
    }

    #[test]
    fn clicks_that_miss_the_alignment_do_nothing() {
        let (mut app, _dir) = with_trio();
        type_str(&mut app, "lv");
        let before = (view(&app).cursor, view(&app).select);
        let regions = ui::regions(&app, Rect::new(0, 0, 80, 12));
        let below = (at(&app, 2, 0).0, at(&app, 2, 0).1 + 2);
        let right = (at(&app, 0, 9).0 + 5, at(&app, 0, 9).1);
        for position in [
            below,
            right,
            (3, regions.info.y),
            (3, regions.bottom.y),
            (79, 11),
        ] {
            for kind in [
                MouseEventKind::Down(LEFT),
                MouseEventKind::Down(MouseButton::Right),
                MouseEventKind::Drag(LEFT),
                MouseEventKind::Up(LEFT),
            ] {
                app.handle_event(&mouse(kind, position, NONE));
            }
        }
        assert_eq!((view(&app).cursor, view(&app).select), before);
        // During a prompt the mouse is ignored altogether.
        let inside = at(&app, 2, 2);
        type_str(&mut app, ":");
        app.handle_event(&mouse(MouseEventKind::Down(LEFT), inside, NONE));
        app.handle_event(&press(KeyCode::Esc));
        assert_eq!(view(&app).cursor, before.0);
        // And a tiny screen has no cells to hit.
        app.handle_event(&Event::Resize(5, 3));
        for kind in [MouseEventKind::Down(LEFT), MouseEventKind::Drag(LEFT)] {
            app.handle_event(&mouse(kind, (4, 2), NONE));
        }
    }

    #[test]
    fn a_drag_past_the_edge_is_clamped_and_scrolls() {
        let mut app = with_grid(); // 60 columns, 43 on screen
        app.handle_event(&mouse(MouseEventKind::Down(LEFT), at(&app, 0, 40), NONE));
        // Column 69 is the last one on a 70-column screen; row 7 is the
        // information row.
        app.handle_event(&mouse(MouseEventKind::Drag(LEFT), (69, 7), NONE));
        assert_eq!(view(&app).left, 1, "one step to the right");
        assert_eq!(
            view(&app).cursor,
            Cell { row: 4, col: 43 },
            "the cell now under the pointer, last sequence"
        );
        assert_eq!(
            view(&app).region(Shape::of(app.alignment().unwrap().0)),
            Some(Region {
                rows: Ranges::one(0..5),
                cols: Ranges::one(40..44)
            })
        );
    }

    #[test]
    fn actions_name_rows_and_columns_that_still_exist() {
        let (mut app, _dir) = with_trio();
        type_str(&mut app, "jjV");
        type_str(&mut app, ":msa delete-rows --rows 2-3");
        enter(&mut app);
        assert_eq!((view(&app).cursor.row, view(&app).select), (0, None));
        type_str(&mut app, "d");
        assert_eq!(last(&app), "msa fill --rows 1 --cols 1 --with=-");
        type_str(&mut app, "uu");
        type_str(&mut app, "jjV:close");
        enter(&mut app); // both edits were undone, so there is no question
        assert!(app.session.datasets().is_empty() && app.alignment().is_none());
        type_str(&mut app, "dfNuUevVCr"); // no alignment: every key is harmless
        assert!(!app.quit && matches!(app.mode, Mode::Normal));
    }

    #[test]
    fn gestures_apply_to_the_visible_tab_and_are_refused_while_busy() {
        let (mut app, dir) = with_two_alignments();
        app.handle_event(&press(KeyCode::Tab));
        type_str(&mut app, "d");
        let history = app.session.history();
        assert_eq!(
            history[history.len() - 2..],
            ["use 1", "msa fill --rows 1 --cols 1 --with=-"]
        );

        type_str(
            &mut app,
            &format!(":msa extract --out {}", dir.path().join("o.fa").display()),
        );
        app.handle_event(&press(KeyCode::Enter));
        let before = app.session.history().len();
        type_str(&mut app, "d");
        type_str(&mut app, "u");
        assert_eq!(app.status, "error: still busy: writing o.fa (Esc cancels)");
        assert_eq!(app.session.history().len(), before);
        settle(&mut app);
        assert_eq!(
            seq(&app, 0),
            "-CGT-ACGTA",
            "the refused undo was not applied later"
        );
    }

    #[test]
    fn column_actions_on_an_unaligned_file_are_explained() {
        let (mut app, _dir) = with_text(">a\nAC\n>b\nACGT\n");
        type_str(&mut app, "d");
        assert_eq!(
            app.status,
            "error: sequences differ in length, so columns cannot be selected"
        );
        type_str(&mut app, "jVd");
        assert_eq!(last(&app), "msa delete-rows --rows 2");
    }

    #[test]
    fn quitting_while_a_file_is_being_written_asks_first() {
        let (mut app, dir) = with_trio();
        let out = dir.path().join("o.fa");
        type_str(&mut app, &format!(":msa extract --out {}", out.display()));
        // Enter and `q` arrive in the same turn, before any thread starts.
        app.handle_event(&press(KeyCode::Enter));
        type_str(&mut app, "q");
        assert!(!app.quit, "the write would be lost");
        assert!(matches!(app.mode, Mode::Confirm(Confirm::Quit)));
        assert_eq!(
            crate::ui::bottom_text(&app),
            "Still writing o.fa; quitting stops it. Quit anyway? (y/n)"
        );
        // The write ends while the question is still open.
        settle(&mut app);
        assert!(out.exists());
        assert_eq!(crate::ui::bottom_text(&app), "Quit? (y/n)");
        type_str(&mut app, "n");
        // Once it has ended and nothing is unwritten, `q` just quits.
        type_str(&mut app, "q");
        assert!(app.quit);
    }

    #[test]
    fn quitting_or_closing_with_an_edited_tree_asks_first() {
        let (mut app, _dir) = with_two_tabs(); // the tree's tab is active
        settle(&mut app);
        type_str(&mut app, ":tree rename --tip a --to x");
        enter(&mut app);
        settle(&mut app);
        assert_eq!(app.status, "renamed 'a' to 'x'");
        type_str(&mut app, "q");
        assert!(matches!(app.mode, Mode::Confirm(Confirm::Quit)) && !app.quit);
        type_str(&mut app, "n");
        type_str(&mut app, ":close");
        enter(&mut app);
        assert!(matches!(app.mode, Mode::Confirm(Confirm::Close)));
    }

    #[test]
    fn closing_asks_about_the_tab_on_screen_not_the_last_file_used() {
        let (mut app, _dir, fa, nwk) = setup();
        type_str(&mut app, &format!(":open {}", nwk.display()));
        enter(&mut app);
        settle(&mut app);
        type_str(&mut app, ":tree rename --tip a --to x");
        enter(&mut app);
        settle(&mut app);
        type_str(&mut app, &format!(":open {}", fa.display()));
        enter(&mut app);
        settle(&mut app);
        app.handle_event(&press(KeyCode::BackTab));
        assert_eq!(app.active, 0, "the edited tree is on screen");
        type_str(&mut app, ":close");
        enter(&mut app);
        assert!(matches!(app.mode, Mode::Confirm(Confirm::Close)));
        assert_eq!(app.session.datasets().len(), 2);
    }

    #[test]
    fn quitting_and_closing_ask_when_edits_are_unwritten() {
        let (mut app, dir) = with_trio();
        type_str(&mut app, "q");
        assert!(app.quit, "nothing was changed, so no question");

        let (mut app, _dir) = with_trio();
        type_str(&mut app, "dq");
        assert!(matches!(app.mode, Mode::Confirm(Confirm::Quit)) && !app.quit);
        type_str(&mut app, "n");
        assert_eq!(app.status, "not quitting");
        type_str(&mut app, ":close");
        enter(&mut app);
        assert!(matches!(app.mode, Mode::Confirm(Confirm::Close)));
        type_str(&mut app, "x");
        assert_eq!(
            (app.status.as_str(), app.session.datasets().len()),
            ("not closed", 1)
        );
        type_str(&mut app, ":close");
        enter(&mut app);
        type_str(&mut app, "y");
        assert!(app.session.datasets().is_empty());
        assert_eq!(last(&app), "close");

        // Writing it out is enough to quit without a question.
        let (mut app, _dir) = with_trio();
        type_str(&mut app, "d");
        type_str(
            &mut app,
            &format!(
                ":msa extract --out {}",
                dir.path().join("saved.fa").display()
            ),
        );
        enter(&mut app);
        type_str(&mut app, "q");
        assert!(app.quit);

        let (mut app, _dir) = with_trio();
        type_str(&mut app, "d:q");
        enter(&mut app);
        assert!(!app.quit);
        type_str(&mut app, "y");
        assert!(app.quit);
        let (mut app, _dir) = with_trio();
        type_str(&mut app, "d:q!");
        enter(&mut app);
        assert!(app.quit);
        let (mut app, _dir) = with_trio();
        type_str(&mut app, "d");
        app.handle_event(&ctrl('c'));
        assert!(app.quit);
    }

    #[test]
    fn typing_overwrites_and_is_logged_as_one_command() {
        let (mut app, _dir) = with_trio();
        type_str(&mut app, "jlllR");
        assert!(matches!(app.mode, Mode::Edit(Typing::Replace)));
        let before = app.session.history().len();
        type_str(&mut app, "NN");
        assert_eq!(app.session.history().len(), before, "not a command yet");
        assert_eq!(view(&app).cursor, Cell { row: 1, col: 5 });
        app.handle_event(&press(KeyCode::Esc));
        assert!(matches!(app.mode, Mode::Normal));
        assert_eq!(last(&app), "msa overwrite --row 2 --col 4 --seq NN");
        assert_eq!(seq(&app, 1), "ACGNNACG-A");
        type_str(&mut app, "u");
        assert_eq!(
            seq(&app, 1),
            "ACGTTACG-A",
            "one step of undo takes back the whole run"
        );
    }

    #[test]
    fn backspace_and_delete_put_gaps() {
        let (mut app, _dir) = with_trio();
        type_str(&mut app, "lllllR");
        app.handle_event(&press(KeyCode::Backspace));
        app.handle_event(&press(KeyCode::Backspace));
        assert_eq!(view(&app).cursor.col, 3);
        type_str(&mut app, "A");
        app.handle_event(&press(KeyCode::Esc));
        assert_eq!(last(&app), "msa overwrite --row 1 --col 4 --seq A-");

        let (mut app, _dir) = with_trio();
        type_str(&mut app, "R");
        app.handle_event(&press(KeyCode::Backspace));
        app.handle_event(&press(KeyCode::Delete));
        app.handle_event(&press(KeyCode::Delete));
        app.handle_event(&press(KeyCode::Esc));
        assert_eq!(last(&app), "msa overwrite --row 1 --col 1 --seq=--");
    }

    #[test]
    fn moving_away_ends_the_run() {
        let (mut app, _dir) = with_trio();
        type_str(&mut app, "RA");
        app.handle_event(&press(KeyCode::Down));
        type_str(&mut app, "C");
        app.handle_event(&press(KeyCode::Esc));
        let history = app.session.history();
        assert_eq!(
            history[history.len() - 2..],
            [
                "msa overwrite --row 1 --col 1 --seq A",
                "msa overwrite --row 2 --col 2 --seq C",
            ]
        );
        // A click ends it too, and moves the cursor.
        type_str(&mut app, "RG");
        let to = at(&app, 2, 7);
        app.handle_event(&mouse(MouseEventKind::Down(LEFT), to, NONE));
        assert_eq!(last(&app), "msa overwrite --row 2 --col 3 --seq G");
        assert_eq!(view(&app).cursor, Cell { row: 2, col: 7 });
        assert!(matches!(app.mode, Mode::Edit(Typing::Replace)));
    }

    #[test]
    fn letters_are_text_while_typing_and_nothing_typed_logs_nothing() {
        let (mut app, _dir) = with_trio();
        let before = app.session.history().len();
        type_str(&mut app, "R");
        app.handle_event(&press(KeyCode::Esc));
        assert_eq!(app.session.history().len(), before);
        type_str(&mut app, "Rdquvf:");
        assert!(!app.quit && matches!(app.mode, Mode::Edit(Typing::Replace)));
        app.handle_event(&press(KeyCode::Esc));
        assert_eq!(last(&app), "msa overwrite --row 1 --col 1 --seq dquvf:");
        type_str(&mut app, "R>");
        assert_eq!(app.status, "error: '>' cannot be typed into a sequence");
        app.handle_event(&paste("ACGT"));
        assert_eq!(view(&app).typed, None, "a paste never reaches the grid");
        app.handle_event(&ctrl('c'));
        assert!(app.quit);
    }

    #[test]
    fn typing_at_the_last_column_stays_there() {
        let (mut app, _dir) = with_trio();
        app.handle_event(&press(KeyCode::End));
        type_str(&mut app, "RAC");
        app.handle_event(&press(KeyCode::Esc));
        assert_eq!(last(&app), "msa overwrite --row 1 --col 10 --seq C");
    }

    #[test]
    fn typing_is_refused_where_it_cannot_work() {
        let (mut app, _dir) = with_text(">a\nAC\n>b\nACGT\n");
        type_str(&mut app, "R");
        assert!(matches!(app.mode, Mode::Normal));
        assert_eq!(
            app.status,
            "error: sequences differ in length, so columns cannot be selected"
        );

        let (mut app, dir) = with_trio();
        type_str(
            &mut app,
            &format!(":msa extract --out {}", dir.path().join("o.fa").display()),
        );
        app.handle_event(&press(KeyCode::Enter));
        type_str(&mut app, "R");
        assert!(matches!(app.mode, Mode::Normal));
        assert_eq!(app.status, "error: still busy: writing o.fa (Esc cancels)");
        settle(&mut app);
    }

    /// 4 sequences x 201 columns: does not fit 80 columns; the rows do.
    fn wide() -> String {
        let row = |unit: &str| unit.repeat(50) + "A";
        format!(
            ">a\n{}\n>b\n{}\n>c\n{}\n>d\n{}\n",
            row("ACGT"),
            row("ACGT"),
            row("AC--"),
            row("TTTT")
        )
    }

    /// 40 sequences x 20 columns: the columns fit; the rows do not.
    fn tall() -> String {
        (0..40)
            .map(|i| {
                let row = if i == 7 {
                    "TTTTTTTTTTTTTTTTTTTT"
                } else {
                    "ACGTACGTACGTACGTACGT"
                };
                format!(">n{i}\n{row}\n")
            })
            .collect()
    }

    #[test]
    fn a_shrunk_line_shows_its_lowest_score_once_summarised() {
        let (mut app, _dir) = with_text(&tall());
        type_str(&mut app, "z");
        settle(&mut app);
        let summary = app.summary().expect("summarised at once: it is small");
        assert_eq!(summary.row(7).score(), Some(25));
        assert!(app.outbox.is_empty() && app.summarising.is_none());
    }

    #[test]
    fn large_alignments_are_summarised_in_the_background_and_old_results_dropped() {
        let (mut app, _dir) = with_text(&tall());
        app.inline_cells = 0;
        type_str(&mut app, "z");
        settle(&mut app); // count, then summary, both through the outbox
        assert!(app.summary().is_some() && app.summarising.is_none() && !app.wants_tick());
        let first = app.summary().unwrap().revision();
        type_str(&mut app, "fN"); // a new state of the same shape
        assert!(app.summary().is_some(), "the old picture stays meanwhile");

        // The count of the new state, then its summary, which comes back
        // only after the alignment has moved on again.
        app.pump();
        let Some(Request::Conserve {
            dataset,
            view: counted,
            progress,
        }) = app.outbox.pop()
        else {
            panic!("a count was asked for")
        };
        let result = counted.conservation(&progress);
        app.handle_done(Done::Conservation { dataset, result });
        app.pump();
        let Some(Request::Summarise {
            dataset,
            view,
            conserved,
            progress,
        }) = app.outbox.pop()
        else {
            panic!("a summary was asked for")
        };
        assert!(app.wants_tick(), "a summary is running");
        let stale = view.summary(&conserved, &progress);
        type_str(&mut app, "fA");
        app.pump();
        assert!(progress.is_cancelled(), "the old summary is cancelled");
        assert!(app.summarising.is_none(), "the old job is cleared");
        let stale_revision = stale.as_ref().unwrap().revision();
        app.handle_done(Done::Summary {
            dataset,
            result: stale,
        });
        let kept = app.summary().unwrap().revision();
        assert_eq!(kept, first, "the stale summary is dropped");
        assert_ne!(kept, stale_revision);

        type_str(&mut app, "z:close");
        enter(&mut app);
        type_str(&mut app, "y");
        settle(&mut app);
        assert!(app.session.datasets().is_empty());
        assert!(app.summaries.is_empty() && app.summarising.is_none());
    }

    #[test]
    fn n_and_shift_n_visit_every_match_in_the_overview() {
        let (mut app, _dir) = with_text(&tall());
        type_str(&mut app, "z");
        settle(&mut app);
        assert!(view(&app).scale.rows > 1, "lines hold several sequences");
        type_str(&mut app, "/n1");
        enter(&mut app);
        let mut seen = vec![app.status.clone()];
        for _ in 0..3 {
            type_str(&mut app, "n");
            seen.push(app.status.clone());
        }
        assert_eq!(
            seen,
            [
                "match 1 of 11: n1",
                "match 2 of 11: n10",
                "match 3 of 11: n11",
                "match 4 of 11: n12"
            ]
        );
        type_str(&mut app, "N");
        assert_eq!(app.status, "match 3 of 11: n11");
    }

    #[test]
    fn the_overview_is_summarised_at_one_sequence_per_line_too() {
        // Drawing a line's score or a wide cell straight from the file
        // reads the whole row, every frame.
        let (mut app, _dir) = with_text(&wide());
        type_str(&mut app, "-");
        settle(&mut app);
        assert_eq!(view(&app).scale.rows, 1);
        let summary = app.summary().expect("summarised");
        assert_eq!(
            summary.row(3).score(),
            Some(25),
            "all T: every fourth column"
        );
    }

    #[test]
    fn a_zoom_key_that_changes_no_level_leaves_the_view_where_it_is() {
        let (mut app, _dir) = with_text(&wide());
        type_str(&mut app, &"l".repeat(120));
        let left = view(&app).left;
        assert!(left > 0);
        type_str(&mut app, "+");
        assert_eq!(view(&app).left, left, "+ at the grid");
        type_str(&mut app, "z");
        let (zoom, left) = (view(&app).zoom, view(&app).left);
        type_str(&mut app, "-");
        assert_eq!(
            (view(&app).zoom, view(&app).left),
            (zoom, left),
            "- at the last level"
        );
    }

    #[test]
    fn quitting_cancels_every_background_job() {
        let (mut app, _dir) = with_text(TRIO);
        let jobs: Vec<_> = (0..2).map(|_| Arc::new(Progress::new())).collect();
        app.counting = Some((1, 1, Arc::clone(&jobs[0])));
        app.summarising = Some((1, 1, Arc::clone(&jobs[1])));
        app.cancel_jobs();
        assert!(jobs.iter().all(|job| job.is_cancelled()));
    }

    #[test]
    fn a_delete_that_would_change_nothing_is_refused_and_logs_nothing() {
        let (mut app, _dir) = with_text(TRIO);
        type_str(&mut app, "fN");
        app.handle_event(&press(KeyCode::End));
        type_str(&mut app, "i");
        for _ in 0..5 {
            app.handle_event(&press(KeyCode::Delete));
        }
        assert!(app.status.contains("nothing to remove"), "{}", app.status);
        app.handle_event(&press(KeyCode::Esc));
        assert_eq!(shown(&app, 0), "NCGT-ACGT-");
        type_str(&mut app, "uu");
        assert_eq!(shown(&app, 0), "ACGT-ACGTA", "two undos reach the fill");
    }

    #[test]
    fn a_no_op_backspace_still_moves_left_without_logging() {
        let (mut app, _dir) = with_text(">a\nA--T\n");
        type_str(&mut app, "lli");
        let before = app.session.history().len();
        app.handle_event(&press(KeyCode::Backspace));
        assert_eq!(view(&app).cursor.col, 1);
        assert_eq!(shown(&app, 0), "A--T");
        assert_eq!(app.session.history().len(), before);
    }

    #[test]
    fn minus_plus_and_z_step_through_the_levels() {
        let (mut app, _dir) = with_text(&wide());
        let levels = app.levels();
        assert_eq!(levels.last(), Some(&Scale { rows: 1, cols: 8 }));
        type_str(&mut app, "-");
        assert_eq!(
            (view(&app).zoom, view(&app).scale),
            (1, Scale { rows: 1, cols: 2 })
        );
        type_str(&mut app, "z");
        assert_eq!(
            view(&app).zoom,
            0,
            "from any overview level back to the grid"
        );
        type_str(&mut app, "z");
        assert_eq!(view(&app).zoom, levels.len() - 1);
        type_str(&mut app, "-");
        assert_eq!(view(&app).zoom, levels.len() - 1, "no further out");
        type_str(&mut app, "+");
        assert_eq!(view(&app).zoom, levels.len() - 2);
        app.handle_event(&press(KeyCode::Enter));
        assert_eq!(view(&app).zoom, levels.len() - 3);
        type_str(&mut app, "=");
        assert_eq!(view(&app).zoom, levels.len() - 4);
        type_str(&mut app, "+");
        assert_eq!((view(&app).zoom, view(&app).scale), (0, Scale::ONE));
    }

    #[test]
    fn a_file_that_fits_or_is_unaligned_has_no_overview() {
        let (mut app, _dir) = with_trio();
        type_str(&mut app, "-");
        assert_eq!(
            (view(&app).zoom, app.status.as_str()),
            (0, "the whole alignment already fits on screen")
        );
        let (mut app, _dir) = with_text(">a\nAC\n>b\nACGT\n");
        type_str(&mut app, "z");
        assert_eq!(
            app.status,
            "error: the overview needs sequences of one length"
        );
    }

    #[test]
    fn editing_keys_are_refused_in_the_overview() {
        let (mut app, _dir) = with_text(&wide());
        type_str(&mut app, "-");
        for key in ["i", "R", "r"] {
            app.status.clear();
            type_str(&mut app, key);
            assert!(matches!(app.mode, Mode::Normal), "{key}");
            assert_eq!(app.status, "zoom in to edit", "{key}");
        }
    }

    /// How many cells on screen are shaded as selected, line by line.
    fn shaded_lines(app: &App, width: u16, height: u16) -> Vec<usize> {
        let mut terminal =
            ratatui::Terminal::new(ratatui::backend::TestBackend::new(width, height)).unwrap();
        terminal.draw(|frame| ui::draw(frame, app)).unwrap();
        let buffer = terminal.backend().buffer();
        (0..height)
            .map(|y| {
                (0..width)
                    .filter(|&x| buffer[(x, y)].bg == crate::palette::SELECTED.bg.unwrap())
                    .count()
            })
            .collect()
    }

    #[test]
    fn picks_off_a_lines_first_row_are_shown_zoomed_out() {
        let (mut app, _dir) = with_text(&tall());
        type_str(&mut app, "j "); // row 2 alone
        type_str(&mut app, "z");
        assert!(view(&app).scale.rows > 1, "{:?}", view(&app).scale);
        let shaded = shaded_lines(&app, 80, 12);
        let rows_shown = shaded.iter().any(|&n| n > 0);
        // A column picked off a cell's first column too.
        let (mut app, _dir) = with_text(&wide());
        type_str(&mut app, "lC z");
        assert!(view(&app).scale.cols > 1, "{:?}", view(&app).scale);
        assert!(rows_shown, "the line holding row 2 is shaded: {shaded:?}");
        assert!(
            shaded_lines(&app, 80, 12).iter().any(|&n| n > 0),
            "the cell holding column 2 is shaded"
        );
    }

    #[test]
    fn a_selection_in_the_overview_names_real_columns() {
        let (mut app, _dir) = with_text(&wide());
        type_str(&mut app, "-Cld"); // two blocks of 2 columns
        assert_eq!(last(&app), "msa delete-cols --cols 1-4");
        app.handle_event(&press(KeyCode::End));
        type_str(&mut app, "Cd"); // the last block holds one column
        assert_eq!(last(&app), "msa delete-cols --cols 197");
    }

    #[test]
    fn the_level_follows_the_screen_and_the_alignment() {
        let (mut app, _dir) = with_text(&wide());
        type_str(&mut app, "z");
        app.resize(Size::new(400, 40));
        assert_eq!(
            (view(&app).zoom, view(&app).scale),
            (0, Scale::ONE),
            "it all fits now"
        );
        app.resize(Size::new(80, 12));
        type_str(&mut app, "z:msa delete-cols --cols 50-201");
        enter(&mut app);
        assert_eq!(view(&app).zoom, 0, "49 columns fit the grid");
        assert!(view(&app).cursor.col < 49);
        for (w, h) in [(5, 3), (1, 1), (0, 0)] {
            app.resize(Size::new(w, h));
            type_str(&mut app, "-z+");
        }
    }

    #[test]
    fn typing_starts_without_a_selection() {
        let (mut app, _dir) = with_trio();
        type_str(&mut app, "VR");
        assert_eq!(view(&app).select, None);
    }

    /// A row as it is drawn: the alignment with the pending run's preview
    /// over it.
    fn shown(app: &App, row: usize) -> String {
        let mut text = seq(app, row).into_bytes();
        let (alignment, view) = app.alignment().unwrap();
        if let Some(pending) = &view.typed {
            let (at, start, bytes) = pending.preview(alignment.view());
            if at == row {
                // A run may reach past the last column, into ones it adds.
                text.resize(text.len().max(start + bytes.len()), b'-');
                for (offset, byte) in bytes.into_iter().enumerate() {
                    text[start + offset] = byte;
                }
            }
        }
        String::from_utf8(text).unwrap()
    }

    #[test]
    fn insert_mode_shifts_and_logs_one_insert() {
        let (mut app, _dir) = with_trio();
        type_str(&mut app, "jjli");
        assert!(matches!(app.mode, Mode::Edit(Typing::Insert)));
        let before = app.session.history().len();
        type_str(&mut app, "NN");
        assert_eq!(app.session.history().len(), before, "not a command yet");
        assert_eq!(view(&app).cursor, Cell { row: 2, col: 3 });
        assert_eq!(shown(&app, 2), "ANNCTACGTA");
        app.handle_event(&press(KeyCode::Esc));
        assert_eq!(last(&app), "msa insert --row 3 --col 2 --seq NN");
        assert_eq!(seq(&app, 2), "ANNCTACGTA", "the preview was the result");
        type_str(&mut app, "u");
        assert_eq!(seq(&app, 2), "AC--TACGTA");
    }

    #[test]
    fn delete_and_backspace_runs_are_one_remove_each() {
        let (mut app, _dir) = with_trio();
        type_str(&mut app, "jjlllli");
        app.handle_event(&press(KeyCode::Delete));
        app.handle_event(&press(KeyCode::Delete));
        assert_eq!(
            (view(&app).cursor.col, shown(&app, 2)),
            (4, "AC--CGTA--".to_string())
        );
        app.handle_event(&press(KeyCode::Esc));
        assert_eq!(last(&app), "msa remove --row 3 --col 5 --count 2");

        let (mut app, _dir) = with_trio();
        type_str(&mut app, "llllllli");
        app.handle_event(&press(KeyCode::Backspace));
        app.handle_event(&press(KeyCode::Backspace));
        assert_eq!(view(&app).cursor.col, 5);
        app.handle_event(&press(KeyCode::Delete)); // another kind of key ends the run
        app.handle_event(&press(KeyCode::Esc));
        let history = app.session.history();
        assert_eq!(
            history[history.len() - 2..],
            [
                "msa remove --row 1 --col 6 --count 2",
                "msa remove --row 1 --col 6 --count 1"
            ]
        );
    }

    #[test]
    fn insert_mode_adds_at_the_end_of_a_row_as_one_insert() {
        let (mut app, _dir) = with_trio();
        app.handle_event(&press(KeyCode::End));
        type_str(&mut app, "i");
        app.handle_event(&press(KeyCode::Right));
        assert_eq!(view(&app).cursor.col, 10, "one past the last column");
        let before = app.session.history().len();
        type_str(&mut app, "TG");
        assert_eq!(app.session.history().len(), before, "not a command yet");
        assert_eq!(view(&app).cursor.col, 12, "past the columns the run adds");
        assert_eq!(shown(&app, 0), "ACGT-ACGTATG");
        app.handle_event(&press(KeyCode::Delete));
        assert_eq!(app.status, "error: nothing under the cursor to remove");
        app.handle_event(&press(KeyCode::Esc));
        assert_eq!(last(&app), "msa insert --row 1 --col 11 --seq TG");
        assert_eq!(
            (seq(&app, 0), seq(&app, 1)),
            ("ACGT-ACGTATG".into(), "ACGTTACG-A--".into())
        );
        assert_eq!(view(&app).cursor.col, 11, "back inside the alignment");
        type_str(&mut app, "u");
        assert_eq!(seq(&app, 0), "ACGT-ACGTA", "one undo takes the whole run");
    }

    #[test]
    fn delete_can_remove_a_residue_after_pending_added_columns() {
        let (mut app, _dir) = with_text(">a\nACGT\n");
        app.handle_event(&press(KeyCode::End));
        type_str(&mut app, "iXX");
        assert_eq!(shown(&app, 0), "ACGXXT");
        app.handle_event(&press(KeyCode::Delete));
        assert_ne!(app.status, "error: nothing under the cursor to remove");
        assert_eq!(shown(&app, 0), "ACGXX-");
        app.handle_event(&press(KeyCode::Esc));
        let history = app.session.history();
        assert_eq!(
            history[history.len() - 2..],
            [
                "msa insert --row 1 --col 4 --seq XX",
                "msa remove --row 1 --col 6 --count 1",
            ]
        );
        assert_eq!(seq(&app, 0), "ACGXX-");
    }

    #[test]
    fn letters_typed_past_the_gaps_of_a_row_are_one_insert() {
        let (mut app, _dir) = with_trio();
        type_str(&mut app, "i");
        let before = app.session.history().len();
        type_str(&mut app, "XYZ");
        assert_eq!(app.session.history().len(), before, "not a command yet");
        assert_eq!(shown(&app, 0), "XYZACGTACGTA");
        app.handle_event(&press(KeyCode::Esc));
        assert_eq!(last(&app), "msa insert --row 1 --col 1 --seq XYZ");
        assert_eq!(seq(&app, 1), "ACGTTACG-A--");
        type_str(&mut app, "u");
        assert_eq!(seq(&app, 0), "ACGT-ACGTA");
    }

    #[test]
    fn backspace_takes_back_letters_not_yet_made_a_command() {
        let (mut app, _dir) = with_trio();
        type_str(&mut app, "jjliNX");
        let before = app.session.history().len();
        app.handle_event(&press(KeyCode::Backspace));
        assert_eq!(app.session.history().len(), before, "no command");
        assert_eq!(
            (view(&app).cursor.col, shown(&app, 2)),
            (2, "ANC-TACGTA".to_string())
        );
        app.handle_event(&press(KeyCode::Esc));
        assert_eq!(last(&app), "msa insert --row 3 --col 2 --seq N");
        assert_eq!(seq(&app, 2), "ANC-TACGTA");
        type_str(&mut app, "u");
        assert_eq!(seq(&app, 2), "AC--TACGTA");

        // Taking back every letter leaves nothing to make a command of;
        // a Backspace after that removes as usual.
        let (mut app, _dir) = with_trio();
        type_str(&mut app, "jjliNX");
        let before = app.session.history().len();
        app.handle_event(&press(KeyCode::Backspace));
        app.handle_event(&press(KeyCode::Backspace));
        assert_eq!(view(&app).cursor.col, 1);
        assert!(view(&app).typed.is_none());
        app.handle_event(&press(KeyCode::Backspace));
        app.handle_event(&press(KeyCode::Esc));
        assert_eq!(app.session.history().len(), before + 1);
        assert_eq!(last(&app), "msa remove --row 3 --col 1 --count 1");
    }

    use seqpeeq_core::{Conservation, Progress};

    /// Open a file holding `text` without asking for anything further: the
    /// open is run to its end, and the loop is not turned again.
    fn open_text(app: &mut App, dir: &TempDir, name: &str, text: &str) {
        let path = dir.path().join(name);
        fs::write(&path, text).unwrap();
        app.enqueue(Command::Open { path, kind: None });
        app.pump();
        let Some(Request::Run(job)) = app.outbox.pop() else {
            panic!("an alignment opens in the background")
        };
        app.handle_done(Done::Command(job.run()));
    }

    /// An app that counts every alignment in the background, however small,
    /// showing the 4 x 6 example.
    fn with_background_counting() -> (App, TempDir) {
        let dir = tempfile::tempdir().unwrap();
        let mut app = App::new(Session::new(None));
        app.resize(Size::new(80, 12));
        app.inline_cells = 0;
        open_text(
            &mut app,
            &dir,
            "c.fa",
            ">1\nACGT-A\n>2\nACGA-C\n>3\nACTT-G\n>4\nAGGTTT\n",
        );
        (app, dir)
    }

    #[test]
    fn small_alignments_are_counted_at_once() {
        let (mut app, _dir) = with_trio();
        assert_eq!(app.inline_cells, INLINE_CELLS);
        assert!(app.outbox.is_empty() && !app.wants_tick());
        assert_eq!(app.conservation().map(Conservation::cols), Some(10));
        type_str(&mut app, "Cd");
        app.pump();
        assert_eq!(app.conservation().map(Conservation::cols), Some(9));
        assert!(app.outbox.is_empty());
    }

    #[test]
    fn large_alignments_are_counted_in_the_background() {
        let (mut app, _dir) = with_background_counting();
        assert!(app.conservation().is_none());
        app.pump();
        assert!(matches!(app.outbox.as_slice(), [Request::Conserve { .. }]));
        assert!(app.wants_tick());
        app.pump();
        assert_eq!(
            app.outbox.len(),
            1,
            "one count per state, however often asked"
        );
        let (_, right) = ui::info_text(&app);
        assert!(right.starts_with("counting columns"), "{right}");
        settle(&mut app);
        assert_eq!(app.conservation().map(Conservation::cols), Some(6));
        assert!(app.counting.is_none() && !app.wants_tick());
    }

    #[test]
    fn an_old_count_shades_only_while_the_width_is_unchanged() {
        let (mut app, _dir) = with_background_counting();
        settle(&mut app);
        type_str(&mut app, "fN"); // same width
        assert!(
            app.conservation().is_some(),
            "the old shading stays while the new count runs"
        );
        settle(&mut app);
        let id = app.session.datasets()[0].id;
        assert_eq!(
            app.conserved[&id].revision(),
            app.alignment().unwrap().0.revision()
        );
        type_str(&mut app, "Cd"); // one column fewer
        assert!(
            app.conservation().is_none(),
            "the old count no longer lines up"
        );
        settle(&mut app);
        assert_eq!(app.conservation().map(Conservation::cols), Some(5));
    }

    #[test]
    fn a_result_for_a_state_that_has_gone_is_dropped() {
        let (mut app, _dir) = with_background_counting();
        app.pump();
        let Some(Request::Conserve {
            dataset,
            view: counted,
            progress,
        }) = app.outbox.pop()
        else {
            panic!("a count was asked for")
        };
        type_str(&mut app, "Cd"); // the alignment moves on
        let result = counted.conservation(&Progress::new());
        app.handle_done(Done::Conservation { dataset, result });
        assert!(app.conserved.is_empty());
        assert!(progress.is_cancelled() || app.counting.is_none());
        type_str(&mut app, ":close");
        enter(&mut app);
        type_str(&mut app, "y");
        settle(&mut app);
        assert!(app.session.datasets().is_empty());
        assert!(
            app.conserved.is_empty() && app.counting.is_none(),
            "nothing is kept for a closed file"
        );
    }

    #[test]
    fn a_new_state_cancels_the_count_of_the_old_one() {
        let (mut app, _dir) = with_background_counting();
        app.pump();
        let Some(Request::Conserve {
            progress: first, ..
        }) = app.outbox.pop()
        else {
            panic!("a count was asked for")
        };
        type_str(&mut app, "fN");
        app.pump();
        assert!(first.is_cancelled());
        assert_eq!(app.outbox.len(), 1);
        // The cancelled count comes back empty and disturbs nothing.
        let dataset = app.session.datasets()[0].id;
        app.handle_done(Done::Conservation {
            dataset,
            result: None,
        });
        assert!(app.counting.is_some());
    }

    #[test]
    fn other_colourings_and_other_tabs_need_no_count() {
        let (mut app, _dir) = with_background_counting();
        app.handle_event(&key('c'));
        app.pump();
        assert!(app.outbox.is_empty());
    }

    #[test]
    fn search_finds_names_and_steps_through_them() {
        let mut app = with_grid();
        type_str(&mut app, "/_a1$");
        enter(&mut app);
        assert_eq!(app.status, "match 1 of 4: Homo_sapiens_A1");
        type_str(&mut app, "nn");
        assert_eq!(
            (view(&app).cursor.row, app.status.as_str()),
            (3, "match 3 of 4: Pongo_abelii_A1")
        );
        type_str(&mut app, "nn");
        assert_eq!(view(&app).cursor.row, 0, "wraps past the last match");
        type_str(&mut app, "N");
        assert_eq!(view(&app).cursor.row, 4);
        assert_eq!(app.session.history().len(), 1, "searching is not logged");
    }

    #[test]
    fn search_refusals_keep_the_earlier_search() {
        let mut app = with_grid();
        type_str(&mut app, "n");
        assert_eq!(app.status, "error: nothing to search for; press / first");
        type_str(&mut app, "/gorilla");
        enter(&mut app);
        assert_eq!(view(&app).cursor.row, 2);
        for (typed, status) in [
            ("/(", "error: bad regular expression '('"),
            ("/zebra", "error: no sequence name matches 'zebra'"),
        ] {
            type_str(&mut app, typed);
            enter(&mut app);
            assert_eq!(app.status, status);
            assert_eq!(view(&app).search.as_ref().unwrap().pattern, "gorilla");
        }
        // An empty search line changes nothing.
        type_str(&mut app, "/");
        enter(&mut app);
        assert_eq!(view(&app).search.as_ref().unwrap().pattern, "gorilla");
    }

    #[test]
    fn matches_are_found_again_after_the_rows_change() {
        let mut app = with_grid();
        type_str(&mut app, "/pan|macaca");
        enter(&mut app);
        assert_eq!(view(&app).cursor.row, 1);
        type_str(&mut app, ":msa delete-rows --rows 1-2");
        enter(&mut app);
        type_str(&mut app, "n");
        assert_eq!(app.status, "match 1 of 1: Macaca_mulatta_A1");
        assert_eq!(view(&app).cursor.row, 2);
        type_str(&mut app, ":msa delete-rows --rows 3");
        enter(&mut app);
        type_str(&mut app, "n");
        assert_eq!(app.status, "error: no sequence name matches 'pan|macaca'");
        assert!(view(&app).cursor.row < 2);
    }

    /// An app showing TRIO whose log has room for the `open` and no more.
    fn with_trio_and_a_full_log() -> (App, TempDir) {
        use seqpeeq_core::SessionLog;
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("a.fa");
        fs::write(&path, TRIO).unwrap();
        let open = Command::Open {
            path: path.clone(),
            kind: None,
        };
        // How much of a log one `open` of this file takes.
        let probe = dir.path().join("probe.log");
        let mut session = Session::new(Some(SessionLog::new(probe.clone())));
        session.execute(open).unwrap();
        drop(session);
        let used = fs::metadata(&probe).unwrap().len() as usize;

        let log = SessionLog::with_limit(dir.path().join("s.log"), used + 10);
        let mut app = App::new(Session::new(Some(log)));
        app.resize(Size::new(80, 12));
        open_file(&mut app, &path);
        (app, dir)
    }

    #[test]
    fn rescue_writes_the_file_on_screen() {
        use seqpeeq_core::SessionLog;
        let dir = tempfile::tempdir().unwrap();
        let (a, b) = (dir.path().join("a.fa"), dir.path().join("b.fa"));
        fs::write(&a, TRIO).unwrap();
        fs::write(&b, TRIO).unwrap();
        // Edit a.fa, then open b.fa, which becomes current.
        let script = |log: SessionLog| {
            let mut app = App::new(Session::new(Some(log)));
            app.resize(Size::new(80, 12));
            open_file(&mut app, &a);
            type_str(&mut app, "fT");
            open_file(&mut app, &b);
            app
        };
        let probe = dir.path().join("probe.log");
        drop(script(SessionLog::new(probe.clone())));
        let used = fs::metadata(&probe).unwrap().len() as usize;
        let mut app = script(SessionLog::with_limit(dir.path().join("s.log"), used + 10));

        // Back to a.fa; the `use 1` that `d` needs cannot be logged.
        app.handle_event(&press(KeyCode::Tab));
        type_str(&mut app, "d");
        assert!(
            app.status.contains("cannot write session log"),
            "{}",
            app.status
        );
        assert_eq!((app.active, app.session.current()), (0, Some(1)));

        let out = dir.path().join("saved.fa");
        type_str(&mut app, &format!(":rescue {}", out.display()));
        enter(&mut app);
        assert!(app.status.contains("from a.fa"), "{}", app.status);
        assert!(
            fs::read_to_string(&out)
                .unwrap()
                .starts_with(">s1\nTCGT-ACGTA\n"),
            "the file on screen, with its edit"
        );
    }

    #[test]
    fn rescue_is_offered_and_works_when_the_log_fails() {
        let (mut app, dir) = with_trio_and_a_full_log();
        type_str(&mut app, "d");
        assert!(
            app.status.starts_with("error: cannot write session log"),
            "{}",
            app.status
        );
        assert!(
            app.status.ends_with("; :rescue FILE still writes the file"),
            "{}",
            app.status
        );
        assert_eq!(seq(&app, 0), "ACGT-ACGTA", "the edit did not stand");
        let out = dir.path().join("saved.fa");
        type_str(&mut app, &format!(":rescue {}", out.display()));
        enter(&mut app);
        assert!(app.status.contains("not logged"), "{}", app.status);
        assert_eq!(fs::read_to_string(&out).unwrap(), TRIO);

        let (mut app, dir) = with_trio();
        type_str(
            &mut app,
            &format!(":rescue {}", dir.path().join("x.fa").display()),
        );
        enter(&mut app);
        assert_eq!(
            app.status,
            "error: the session log has not failed; use msa extract --out PATH"
        );
        type_str(&mut app, ":rescue");
        enter(&mut app);
        assert_eq!(app.status, "error: rescue needs a file name");
    }

    #[test]
    fn a_click_selects_the_tab_drawn_there_when_the_bar_is_scrolled() {
        let dir = tempfile::tempdir().unwrap();
        let mut app = App::new(Session::new(None));
        for n in 1..=6 {
            let path = dir.path().join(format!("file{n}.fa"));
            fs::write(&path, TRIO).unwrap();
            open_file(&mut app, &path);
        }
        app.resize(Size::new(25, 10));
        app.active = 4;
        // Tabs 4, 5 and part of 6 are drawn; tab 4 starts at the left edge.
        app.handle_event(&click(12, 0));
        assert_eq!(app.active, 4);
        app.handle_event(&click(0, 0));
        assert_eq!(app.active, 3);
    }

    // The tree tab.

    /// An app showing `t.nwk` holding `text`, on an 80 x 24 screen.
    fn with_tree(text: &str) -> (App, TempDir) {
        let dir = tempfile::tempdir().unwrap();
        let nwk = dir.path().join("t.nwk");
        fs::write(&nwk, text).unwrap();
        let mut app = App::new(Session::new(None));
        type_str(&mut app, &format!(":open {}", nwk.display()));
        enter(&mut app);
        assert!(app.status.starts_with("opened "), "{}", app.status);
        (app, dir)
    }

    const T6: &str = "((A,B),(C,(D,E)),F);";

    fn tree_view(app: &App) -> &TreeView {
        app.tree().expect("a tree is shown").2
    }

    fn shown_tree(app: &App) -> &seqpeeq_core::Tree {
        app.tree().expect("a tree is shown").1.tree()
    }

    fn tip_of(app: &App, name: &str) -> NodeId {
        crate::tree_view::tests::tip(shown_tree(app), name)
    }

    fn parent_of(app: &App, name: &str) -> NodeId {
        shown_tree(app).parent(tip_of(app, name)).unwrap()
    }

    fn root_of(app: &App) -> NodeId {
        shown_tree(app).root()
    }

    /// The text of the tree's rows on screen.
    fn rows_of(app: &App) -> Vec<String> {
        let (_, doc, view) = app.tree().unwrap();
        view.rows
            .iter()
            .map(|row| ui::tree::row_text(doc, view, row))
            .collect()
    }

    fn tree_layout_of(app: &App) -> ui::tree::TreeLayout {
        let (_, doc, view) = app.tree().unwrap();
        let screen = ratatui::layout::Rect::new(0, 0, app.screen.width, app.screen.height);
        ui::tree::tree_layout(ui::regions(app, screen).body, doc, view)
    }

    /// Click the tip `name` with `button`.
    fn click_node(app: &mut App, name: &str, modifiers: KeyModifiers, button: MouseButton) {
        let n = tip_of(app, name);
        let layout = tree_layout_of(app);
        let (_, doc, view) = app.tree().unwrap();
        let at = ui::tree::node_position(&layout, doc, view, n).expect("on screen");
        app.handle_event(&mouse(MouseEventKind::Down(button), at, modifiers));
    }

    /// The screen's rows as text, trailing spaces removed.
    fn render_rows(app: &App, width: u16, height: u16) -> Vec<String> {
        let mut terminal =
            ratatui::Terminal::new(ratatui::backend::TestBackend::new(width, height)).unwrap();
        terminal.draw(|frame| ui::draw(frame, app)).unwrap();
        let buffer = terminal.backend().buffer();
        (0..height)
            .map(|y| {
                let row: String = (0..width).map(|x| buffer[(x, y)].symbol()).collect();
                row.trim_end().to_string()
            })
            .collect()
    }

    #[test]
    fn a_tree_tab_moves_opens_and_zooms_with_keys() {
        let (mut app, _dir) = with_tree(T6);
        let (c, cde) = (tip_of(&app, "C"), parent_of(&app, "C"));
        assert_eq!(
            tree_view(&app).cursor,
            tip_of(&app, "A"),
            "on the first row"
        );
        type_str(&mut app, "jj");
        assert_eq!(tree_view(&app).cursor, c);
        type_str(&mut app, "h");
        assert_eq!(tree_view(&app).cursor, cde);
        enter(&mut app);
        assert!(tree_view(&app).closed.contains(&cde));
        assert!(rows_of(&app).contains(&"▸ 3 tips  C … E".to_string()));
        enter(&mut app);
        type_str(&mut app, "+");
        assert_eq!(tree_view(&app).shown, cde);
        type_str(&mut app, "-");
        assert_eq!(tree_view(&app).shown, root_of(&app));
        type_str(&mut app, "+z");
        assert_eq!(tree_view(&app).shown, root_of(&app));
        type_str(&mut app, "b");
        assert!(tree_view(&app).equal);
        type_str(&mut app, "l");
        assert_eq!(tree_view(&app).cursor, c, "back down to where h came from");
    }

    #[test]
    fn clicks_select_extend_and_escape_clears() {
        let (mut app, _dir) = with_tree(T6);
        let (a, c) = (tip_of(&app, "A"), tip_of(&app, "C"));
        click_node(&mut app, "A", NONE, LEFT);
        assert_eq!(tree_view(&app).picked, [a]);
        click_node(&mut app, "B", KeyModifiers::SHIFT, LEFT);
        assert_eq!(tree_view(&app).picked, [parent_of(&app, "A")]);
        click_node(&mut app, "C", NONE, MouseButton::Right);
        assert_eq!(tree_view(&app).picked, [parent_of(&app, "A"), c]);
        click_node(&mut app, "C", NONE, MouseButton::Right);
        assert_eq!(tree_view(&app).picked, [parent_of(&app, "A")]);
        click_node(&mut app, "C", NONE, MouseButton::Right);
        click_node(&mut app, "D", KeyModifiers::SHIFT, LEFT);
        assert_eq!(
            tree_view(&app).picked,
            [parent_of(&app, "A"), parent_of(&app, "C")],
            "Shift-click widens the last pick"
        );
        app.handle_event(&press(KeyCode::Esc));
        assert!(tree_view(&app).picked.is_empty());
        type_str(&mut app, "v");
        assert_eq!(tree_view(&app).picked, [tree_view(&app).cursor]);
    }

    #[test]
    fn space_toggles_picks_and_the_count_is_their_tips() {
        let (mut app, _dir) = with_tree(T6);
        put_cursor(&mut app, "A");
        type_str(&mut app, " ");
        put_cursor(&mut app, "D");
        type_str(&mut app, " ");
        assert_eq!(tree_view(&app).picked.len(), 2);
        assert!(ui::info_text(&app).1.contains("selected: 2 tips"));
        let ab = parent_of(&app, "A");
        put_cursor_on(&mut app, ab);
        type_str(&mut app, " ");
        assert!(
            ui::info_text(&app).1.contains("selected: 3 tips"),
            "A is counted once: {}",
            ui::info_text(&app).1
        );
        type_str(&mut app, " ");
        assert_eq!(tree_view(&app).picked.len(), 2, "Space again unpicks");
    }

    #[test]
    fn several_picks_refuse_d_o_r_e() {
        let (mut app, _dir) = with_tree(T6);
        put_cursor(&mut app, "A");
        type_str(&mut app, " ");
        put_cursor(&mut app, "D");
        type_str(&mut app, " ");
        let before = last(&app).to_string();
        for key in ['d', 'o', 'r', 'e'] {
            type_str(&mut app, &key.to_string());
            assert_eq!(
                app.status,
                format!("error: {key} acts on one clade; a takes the 2 picks to the alignment")
            );
            assert!(matches!(app.mode, Mode::Normal), "{key}");
            assert_eq!(last(&app), before, "{key} logged nothing");
        }
        assert_eq!(shown_tree(&app).tips().len(), 6, "nothing was pruned");
    }

    #[test]
    fn the_wheel_moves_the_cursor_three_rows() {
        let (mut app, _dir) = with_tree(T6);
        app.handle_event(&wheel(MouseEventKind::ScrollDown, NONE));
        // A, the AB spacer, B, C: a spacer is a screen row like any other.
        assert_eq!(tree_view(&app).cursor, tip_of(&app, "C"));
    }

    #[test]
    fn the_tab_shows_the_tree_header_and_the_cursor_in_the_information_row() {
        let (app, _dir) = with_tree("((A:1,B:2)90:3,C:1);");
        let screen = render_rows(&app, 80, 24);
        assert!(screen[1].contains("t.nwk · 3 tips"), "{screen:?}");
        let (left, right) = ui::info_text(&app);
        assert_eq!((left.as_str(), right.as_str()), ("A · length 1", ""));
    }

    #[test]
    fn the_tree_fits_the_rows_the_screen_leaves_it() {
        let (mut app, _dir) = with_tree(T6);
        app.resize(Size::new(80, 8));
        let rows = tree_layout_of(&app).rows.height as usize;
        assert_eq!(tree_view(&app).height, rows);
        assert!(tree_view(&app).rows.len() <= rows.max(3));
    }

    /// `/pattern` and Enter.
    fn search_for(app: &mut App, pattern: &str) {
        type_str(app, &format!("/{pattern}"));
        enter(app);
    }

    /// `:line` and Enter.
    fn run_typed(app: &mut App, line: &str) {
        type_str(app, &format!(":{line}"));
        enter(app);
    }

    #[test]
    fn search_finds_tips_opens_the_path_and_steps_through_matches() {
        let (mut app, _dir) = with_tree("((a1,b),((c,a2),(d,(e,a3))));");
        // Tabs, header, 3 rows, information row, bottom line: the open
        // message, with a long temp path, would take two.
        app.status.clear();
        app.resize(Size::new(80, 7));
        assert_eq!(tree_view(&app).height, 3);
        search_for(&mut app, "A");
        assert_eq!(app.status, "match 1 of 3: a1");
        type_str(&mut app, "n");
        assert_eq!(
            (app.status.as_str(), tree_view(&app).cursor),
            ("match 2 of 3: a2", tip_of(&app, "a2"))
        );
        assert!(
            rows_of(&app).contains(&"a2".to_string()),
            "its path is open"
        );
        type_str(&mut app, "n");
        assert_eq!(app.status, "match 3 of 3: a3");
        type_str(&mut app, "n");
        assert_eq!(app.status, "match 1 of 3: a1");
        type_str(&mut app, "N");
        assert_eq!(app.status, "match 3 of 3: a3");
        run_typed(&mut app, "tree prune --tip a2");
        type_str(&mut app, "n");
        assert_eq!(
            app.status, "match 1 of 2: a1",
            "the tree changed: searched again"
        );
        search_for(&mut app, "zzz");
        assert_eq!(app.status, "error: no tip name matches 'zzz'");
        search_for(&mut app, "(");
        assert_eq!(app.status, "error: bad regular expression '('");
    }

    #[test]
    fn a_match_outside_the_zoomed_clade_shows_the_whole_tree() {
        let (mut app, _dir) = with_tree(T6);
        type_str(&mut app, "+"); // the cursor is on A: zoom to A and B
        assert_eq!(tree_view(&app).zoom, parent_of(&app, "A"));
        search_for(&mut app, "^E$");
        assert_eq!(tree_view(&app).zoom, root_of(&app));
        assert_eq!(tree_view(&app).cursor, tip_of(&app, "E"));
    }

    fn tree_doc(app: &App) -> &TreeDoc {
        app.tree().expect("a tree is shown").1
    }

    /// Put the cursor on `n` and refit, as moving there would.
    fn put_cursor_on(app: &mut App, n: NodeId) {
        let (doc, view) = app.tree_view_mut().unwrap();
        let short = view.short.clone();
        let (tree, facts) = drawn(doc, short.as_deref());
        view.cursor = n;
        view.refit(tree, facts, view.height);
    }

    fn put_cursor(app: &mut App, name: &str) {
        let n = tip_of(app, name);
        put_cursor_on(app, n);
    }

    fn put_cursor_root(app: &mut App) {
        let n = root_of(app);
        put_cursor_on(app, n);
    }

    fn put_cursor_row(app: &mut App, row: usize) {
        let n = tree_view(app).rows[row].node;
        put_cursor_on(app, n);
    }

    /// The cursor to the smallest clade holding `a` and `b`, then `v`.
    fn select_node(app: &mut App, a: &str, b: &str) {
        let (doc, _) = app.tree_view_mut().unwrap();
        let (tree, facts) = (doc.tree(), doc.facts());
        let n = common_ancestor(
            tree,
            facts,
            crate::tree_view::tests::tip(tree, a),
            crate::tree_view::tests::tip(tree, b),
        );
        put_cursor_on(app, n);
        type_str(app, "v");
    }

    fn prompt_lead(app: &App) -> &'static str {
        match &app.mode {
            Mode::Prompt(prompt) => prompt.kind.lead(),
            _ => panic!("no prompt is open"),
        }
    }

    fn prompt_text(app: &App) -> String {
        format!("{}{}", prompt_lead(app), typed(app).unwrap())
    }

    fn clear_prompt_and_type(app: &mut App, text: &str) {
        for _ in 0..typed(app).unwrap().chars().count() {
            app.handle_event(&press(KeyCode::Backspace));
        }
        type_str(app, text);
    }

    /// Open `a.fa` holding `fasta`, go back to the tree and link them.
    fn link_alignment(app: &mut App, dir: &TempDir, fasta: &str) {
        let fa = dir.path().join("a.fa");
        fs::write(&fa, fasta).unwrap();
        run_typed(app, &format!("open {}", fa.display()));
        run_typed(app, "use 1");
        run_typed(app, &format!("tree link {}", fa.display()));
        assert!(app.status.starts_with("linked "), "{}", app.status);
    }

    /// The text of `tree extract` as logged.
    fn extract_line(at: NodeSel, out: PathBuf, seqs: Option<PathBuf>) -> String {
        Command::Tree(TreeCmd::Extract {
            at,
            out,
            seqs,
            wrap: None,
        })
        .to_line()
        .unwrap()
    }

    /// The tree as the app has it now, written to a file and read back.
    fn saved_newick(app: &mut App, dir: &TempDir) -> String {
        let out = dir.path().join("now.nwk");
        run_typed(app, &format!("tree extract --out {}", out.display()));
        fs::read_to_string(out).unwrap()
    }

    /// Run the app's logged lines in a new session and write its tree.
    fn replay_into_fresh_session(app: &App, dir: &TempDir) -> String {
        let mut session = Session::new(None);
        for line in app.session.history() {
            session.execute(Command::parse_line(line).unwrap()).unwrap();
        }
        let out = dir.path().join("replayed.nwk");
        let line = format!("tree extract --out {}", out.display());
        session
            .execute(Command::parse_line(&line).unwrap())
            .unwrap();
        fs::read_to_string(out).unwrap()
    }

    #[test]
    fn keys_act_on_the_selection_or_the_cursor_and_are_logged() {
        let (mut app, _dir) = with_tree("((A,B),(C,D),E);");
        select_node(&mut app, "A", "B");
        type_str(&mut app, "d");
        assert_eq!(last(&app), "tree prune --mrca A --mrca B");
        assert!(tree_doc(&app).facts().contains(tree_view(&app).cursor));
        put_cursor(&mut app, "C");
        type_str(&mut app, "o");
        assert_eq!(last(&app), "tree reroot --tip C");
        type_str(&mut app, "s");
        assert_eq!(last(&app), "tree ladderize");
        type_str(&mut app, "u");
        assert_eq!(last(&app), "undo");
        type_str(&mut app, "U");
        assert_eq!(last(&app), "redo");
    }

    /// How many internal nodes the tree's view hides.
    fn hidden(app: &App) -> usize {
        tree_view(app)
            .short
            .as_ref()
            .and_then(|short| short.collapsed.as_ref())
            .map_or(0, |collapsed| collapsed.hidden)
    }

    /// `c`, `text` in place of what the line holds, and Enter.
    fn set_threshold(app: &mut App, text: &str) {
        type_str(app, "c");
        clear_prompt_and_type(app, text);
        enter(app);
    }

    const SHORTS: &str = "((A:1,B:1):0.01,(C:1,D:1):0.000001,E:1);";

    #[test]
    fn c_changes_the_collapse_threshold() {
        let (mut app, _dir) = with_tree(SHORTS);
        let logged = app.session.history().len();
        assert_eq!(hidden(&app), 1);
        type_str(&mut app, "c");
        assert_eq!(prompt_text(&app), "collapse branches up to: 0.000005");
        app.handle_event(&press(KeyCode::Esc));
        assert_eq!(hidden(&app), 1, "Esc changes nothing");
        set_threshold(&mut app, "0.01");
        assert_eq!(
            (hidden(&app), app.status.as_str()),
            (2, "collapsed 2 branches ≤ 0.01")
        );
        assert_eq!(rows_of(&app), ["A", "B", "C", "D", "E"]);
        set_threshold(&mut app, "0");
        assert_eq!(
            (hidden(&app), app.status.as_str()),
            (0, "no clade is on a branch ≤ 0")
        );
        set_threshold(&mut app, "5");
        assert_eq!(
            (hidden(&app), app.status.as_str()),
            (0, "every branch is ≤ 5: none is collapsed")
        );
        set_threshold(&mut app, "");
        assert!(tree_view(&app).short.is_none());
        assert_eq!(app.status, "short branches are drawn");
        type_str(&mut app, "c");
        assert_eq!(prompt_text(&app), "collapse branches up to: ");
        type_str(&mut app, "1e-5");
        enter(&mut app);
        assert_eq!(app.status, "collapsed 1 branch ≤ 0.00001");
        assert_eq!(app.session.history().len(), logged, "nothing is logged");
        assert!(!tree_doc(&app).is_modified());
    }

    #[test]
    fn a_bad_threshold_is_refused() {
        let (mut app, _dir) = with_tree(SHORTS);
        for text in ["inf", "nan", "-1", "x"] {
            set_threshold(&mut app, text);
            assert_eq!(
                app.status,
                format!("error: '{text}' is not a length of zero or more")
            );
            assert_eq!(tree_view(&app).threshold, Some(0.000005));
            assert_eq!(hidden(&app), 1);
        }
    }

    #[test]
    fn a_hidden_cursor_moves_up() {
        let (mut app, _dir) = with_tree(SHORTS);
        let (ab, c) = (parent_of(&app, "A"), tip_of(&app, "C"));
        put_cursor(&mut app, "C");
        type_str(&mut app, " ");
        put_cursor_on(&mut app, ab);
        type_str(&mut app, " +");
        let view = tree_view(&app);
        assert_eq!((view.cursor, view.zoom), (ab, ab));
        assert_eq!(view.picked, [c, ab]);
        set_threshold(&mut app, "0.01");
        let (view, root) = (tree_view(&app), root_of(&app));
        assert_eq!((view.cursor, view.zoom, view.shown), (root, root, root));
        assert_eq!(view.picked, [c], "a pick on a hidden node is dropped");
    }

    const FAR: &str = "((A:1,B:2):3,(C:4,D:5):6);";

    /// Put the cursor on the tip `name` and press `t`.
    fn aim(app: &mut App, name: &str) {
        put_cursor(app, name);
        type_str(app, "t");
    }

    #[test]
    fn t_sets_moves_and_clears_the_target() {
        let (mut app, _dir) = with_tree(FAR);
        let logged = app.session.history().len();
        aim(&mut app, "A");
        assert_eq!(app.status, "target: A");
        aim(&mut app, "B");
        assert_eq!(app.status, "target: B");
        assert_eq!(tree_view(&app).target, Some(tip_of(&app, "B")));
        type_str(&mut app, "t");
        assert_eq!(app.status, "target cleared");
        assert!(tree_view(&app).distances.is_none());
        assert_eq!(ui::info_text(&app).1, "");
        assert_eq!(app.session.history().len(), logged, "nothing is logged");
        assert!(!tree_doc(&app).is_modified());
    }

    #[test]
    fn t_needs_a_tip_and_lengths() {
        let (mut app, _dir) = with_tree(FAR);
        aim(&mut app, "A");
        let ab = parent_of(&app, "A");
        put_cursor_on(&mut app, ab);
        type_str(&mut app, "t");
        assert_eq!(app.status, "error: t needs a tip; this is a clade");
        assert_eq!(tree_view(&app).target, Some(tip_of(&app, "A")));
        let (mut app, _dir) = with_tree(T6);
        aim(&mut app, "A");
        assert_eq!(app.status, "error: this tree has no branch lengths");
        assert_eq!(tree_view(&app).target, None);
    }

    #[test]
    fn the_information_row_names_the_closest() {
        let (mut app, _dir) = with_tree(FAR);
        aim(&mut app, "A");
        let (left, right) = ui::info_text(&app);
        assert_eq!(
            (left.as_str(), right.as_str()),
            ("A · length 1", "target A · closest: B 3")
        );
        put_cursor(&mut app, "B");
        assert_eq!(ui::info_text(&app).0, "B · 3 from target · length 2");
        let (mut app, _dir) = with_tree("(T:0,A:0.000003,B:0.000002,C:0.000006,D:0.1);");
        aim(&mut app, "T");
        assert_eq!(
            ui::info_text(&app).1,
            "target T · closest: B 0.000002 (+2 as close)"
        );
        set_threshold(&mut app, "0");
        assert_eq!(ui::info_text(&app).1, "target T · closest: B 0.000002");
        let (mut app, _dir) = with_tree("(:1,:2,C:9);");
        put_cursor_row(&mut app, 0);
        type_str(&mut app, "t");
        assert_eq!(app.status, "target: (unnamed)");
        assert_eq!(
            ui::info_text(&app).1,
            "target (unnamed) · closest: (unnamed) 3"
        );
        let (mut app, _dir) = with_tree("((A:1,B):3,C);");
        aim(&mut app, "A");
        assert_eq!(ui::info_text(&app).1, "target A", "no distance is known");
        put_cursor(&mut app, "B");
        assert_eq!(ui::info_text(&app).0, "B · ? from target");
    }

    #[test]
    fn two_picked_tips_say_how_far_apart_they_are() {
        let (mut app, _dir) = with_tree(FAR);
        for name in ["A", "D"] {
            put_cursor(&mut app, name);
            type_str(&mut app, " ");
        }
        assert_eq!(ui::info_text(&app).1, "selected: 2 tips · 15 apart");
        aim(&mut app, "A");
        assert_eq!(
            ui::info_text(&app).1,
            "target A · closest: B 3 · selected: 2 tips · 15 apart"
        );
        type_str(&mut app, "t");
        put_cursor(&mut app, "B");
        type_str(&mut app, " ");
        assert_eq!(ui::info_text(&app).1, "selected: 3 tips");
        app.handle_event(&press(KeyCode::Esc));
        let ab = parent_of(&app, "A");
        put_cursor_on(&mut app, ab);
        type_str(&mut app, " ");
        put_cursor(&mut app, "C");
        type_str(&mut app, " ");
        assert_eq!(ui::info_text(&app).1, "selected: 3 tips", "one is a clade");
    }

    #[test]
    fn one_pick_and_the_cursor_say_their_distance() {
        let (mut app, _dir) = with_tree(FAR);
        put_cursor(&mut app, "A");
        type_str(&mut app, " ");
        assert_eq!(ui::info_text(&app).1, "selected: 1 tip", "the cursor's own");
        put_cursor(&mut app, "C");
        assert_eq!(ui::info_text(&app).1, "selected: 1 tip · 14 from cursor");
        let cd = parent_of(&app, "C");
        put_cursor_on(&mut app, cd);
        assert_eq!(ui::info_text(&app).1, "selected: 1 tip");
        let (mut app, _dir) = with_tree("((A:1,B):3,C);");
        put_cursor(&mut app, "A");
        type_str(&mut app, " ");
        put_cursor(&mut app, "B");
        assert_eq!(ui::info_text(&app).1, "selected: 1 tip · ? from cursor");
    }

    #[test]
    fn a_pruned_target_leaves_the_picks_their_distance() {
        let (mut app, _dir) = with_tree(FAR);
        aim(&mut app, "A");
        run_typed(&mut app, "tree prune --tip A");
        put_cursor(&mut app, "C");
        type_str(&mut app, " ");
        put_cursor(&mut app, "D");
        assert_eq!(
            ui::info_text(&app).1,
            "selected: 1 tip · 9 from cursor · unsaved"
        );
    }

    #[test]
    fn distances_follow_edits() {
        let (mut app, _dir) = with_tree(FAR);
        let right = |app: &App| ui::info_text(app).1.replace(" · unsaved", "");
        aim(&mut app, "A");
        assert_eq!(right(&app), "target A · closest: B 3");
        run_typed(&mut app, "tree prune --tip B");
        assert_eq!(right(&app), "target A · closest: C 14");
        type_str(&mut app, "u");
        run_typed(&mut app, "tree prune --tip A");
        assert!(tree_view(&app).distances.is_none());
        assert_eq!(right(&app), "unsaved", "the target is gone");
        type_str(&mut app, "u");
        assert_eq!(right(&app), "target A · closest: B 3");
        run_typed(&mut app, "tree reroot --tip C");
        assert_eq!(right(&app), "target A · closest: B 3");
        run_typed(&mut app, "tree rename --tip B --to X");
        assert_eq!(right(&app), "target A · closest: X 3");
    }

    #[test]
    fn the_information_row_keeps_its_numbers_at_80_columns() {
        let name = |letter: &str| letter.repeat(40);
        let (mut app, _dir) = with_tree(&format!(
            "({}:0,{}:0.000002,B:0.000003,C:0.000003,D:1);",
            name("t"),
            name("a")
        ));
        aim(&mut app, &name("t"));
        let screen = render_rows(&app, 80, 24);
        let row = screen.iter().find(|row| row.contains("closest:")).unwrap();
        assert!(row.contains("… 0.000002 (+2 as close)"), "{row}");
        assert!(row.contains("target ttt"), "{row}");
    }

    /// The information row at `width` columns.
    fn information_row(app: &mut App, width: u16) -> String {
        app.status.clear();
        app.resize(Size::new(width, 24));
        let screen = render_rows(app, width, 24);
        screen[22].clone()
    }

    #[test]
    fn the_information_row_never_cuts_a_number() {
        for long in [1, 4, 18, 40] {
            let name = |letter: &str| letter.repeat(long);
            let (t, a, b, c) = (name("t"), name("a"), name("b"), name("c"));
            let (mut app, _dir) = with_tree(&format!(
                "({t}:0.00001,{a}:0.00002,{b}:0.00002,({c}:0.00213,z:0.5):0.1,y:0.00002);"
            ));
            let whole = [
                "0.00001", "0.00002", "0.00003", "0.00213", "0.102", "1", "2", "(+2",
            ];
            let check = |app: &mut App, what: &str| {
                for width in 1..=130 {
                    let row = information_row(app, width);
                    for word in row.split_whitespace() {
                        if word.starts_with(['0', '1', '2', '3', '4', '5', '.', '(']) {
                            assert!(whole.contains(&word), "{what}, {width}: {row}");
                        }
                    }
                    assert_eq!(
                        row.contains("closest:"),
                        row.contains(" 0.00003 (+2 as close)"),
                        "the closest is never named without its ties: {width}: {row}"
                    );
                }
            };
            check(&mut app, "no target");
            aim(&mut app, &t);
            check(&mut app, "a target");
            put_cursor(&mut app, &c);
            check(&mut app, "the cursor elsewhere");
            run_typed(&mut app, "tree ladderize");
            type_str(&mut app, "v");
            check(&mut app, "one pick, unsaved");
            assert!(information_row(&mut app, 80).contains("closest:"));
            put_cursor(&mut app, &t);
            type_str(&mut app, " ");
            check(&mut app, "two picks, unsaved");
            let row = information_row(&mut app, 80);
            assert!(row.contains("selected: 2 tips · 0.102 apart"), "{row}");
        }
    }

    #[test]
    fn an_undo_that_hides_the_cursor_moves_it_up() {
        // Without C, the branches above A and B are joined into one of 1.
        let (mut app, _dir) = with_tree("(((A:1,B:1):0.000003,C:1):1,D:1,E:1);");
        let abc = parent_of(&app, "C");
        let ab = parent_of(&app, "A");
        put_cursor(&mut app, "C");
        type_str(&mut app, "d");
        assert_eq!(last(&app), "tree prune --tip C");
        put_cursor_on(&mut app, ab);
        type_str(&mut app, "u");
        assert_eq!(hidden(&app), 1);
        assert_eq!(tree_view(&app).cursor, abc);
    }

    #[test]
    fn edits_with_nodes_hidden_act_on_the_real_tree() {
        let (mut app, dir) = with_tree("(((A:1,B:1):0,C:1):1,(D:1,E:1):1);");
        assert_eq!(hidden(&app), 1);
        select_node(&mut app, "A", "C");
        type_str(&mut app, "d");
        assert_eq!(last(&app), "tree prune --mrca A --mrca C");
        type_str(&mut app, "u");
        let (_, doc, view) = app.tree().unwrap();
        assert!(view.drawn(doc).1.contains(view.cursor));
        select_node(&mut app, "A", "C");
        type_str(&mut app, "e");
        let out = dir.path().join("clade.nwk");
        type_str(&mut app, &out.display().to_string());
        enter(&mut app);
        let clade = fs::read_to_string(out).unwrap();
        assert!(clade.starts_with("((A:1,B:1):0,C:1)"), "{clade}");
        type_str(&mut app, "o");
        assert_eq!(last(&app), "tree reroot --mrca A --mrca C");
        let saved = saved_newick(&mut app, &dir);
        assert!(saved.contains("(A:1,B:1):0"), "{saved}");
    }

    #[test]
    fn searching_and_clicking_work_with_nodes_hidden() {
        let (mut app, _dir) = with_tree("((A:1,(B:1,(C:1,D:1):0):0):1,E:1);");
        assert_eq!(rows_of(&app), ["A", "B", "", "C", "D", "E"]);
        search_for(&mut app, "^D$");
        assert_eq!(tree_view(&app).cursor, tip_of(&app, "D"));
        type_str(&mut app, "h");
        assert_eq!(tree_view(&app).cursor, parent_of(&app, "A"));
        click_node(&mut app, "B", NONE, LEFT);
        click_node(&mut app, "C", KeyModifiers::SHIFT, LEFT);
        assert_eq!(
            tree_view(&app).picked,
            [parent_of(&app, "A")],
            "widened to the clade as drawn"
        );
    }

    #[test]
    fn capital_o_roots_at_the_midpoint_wherever_the_cursor_is() {
        let (mut app, dir) = with_tree("((A:1,B:1):1,(C:1,D:8):1);");
        put_cursor(&mut app, "A");
        type_str(&mut app, "O");
        assert_eq!(last(&app), "tree reroot --midpoint");
        // The longest path is A to D (11); its midpoint lies on D's branch.
        let out = dir.path().join("rooted.nwk");
        run_typed(&mut app, &format!("tree extract --out {}", out.display()));
        let rooted = fs::read_to_string(out).unwrap();
        assert!(rooted.contains("D:5.5"), "{rooted}");
    }

    #[test]
    fn capital_o_without_branch_lengths_says_why_and_logs_nothing() {
        let (mut app, _dir) = with_tree("((A,B),(C,D));");
        let before = app.session.history().len();
        type_str(&mut app, "O");
        assert!(
            app.status
                .contains("midpoint rooting needs every branch length"),
            "{}",
            app.status
        );
        assert_eq!(app.session.history().len(), before);
    }

    #[test]
    fn rename_and_extract_ask_in_the_bottom_line() {
        let (mut app, dir) = with_tree("((A,B),(C,D));");
        put_cursor(&mut app, "A");
        type_str(&mut app, "r");
        assert_eq!(prompt_text(&app), "name: A");
        clear_prompt_and_type(&mut app, "x y");
        enter(&mut app);
        assert_eq!(last(&app), "tree rename --tip A --to 'x y'");
        put_cursor_root(&mut app);
        type_str(&mut app, "r");
        assert_eq!(
            app.status,
            "error: r renames a tip; to rename many, :tree rename --regex … --replace …"
        );
        type_str(&mut app, "e");
        assert_eq!(prompt_lead(&app), "tree file: ");
        let out = dir.path().join("o.nwk");
        type_str(&mut app, &out.display().to_string());
        enter(&mut app);
        assert_eq!(last(&app), extract_line(NodeSel::default(), out, None));
        link_alignment(&mut app, &dir, ">C\nAA\n>D\nCC\n");
        select_node(&mut app, "C", "D");
        type_str(&mut app, "e");
        let (out, seqs) = (dir.path().join("c.nwk"), dir.path().join("c.fa"));
        type_str(&mut app, &out.display().to_string());
        enter(&mut app);
        assert_eq!(prompt_lead(&app), "sequence file (Enter for none): ");
        type_str(&mut app, &seqs.display().to_string());
        enter(&mut app);
        let at = NodeSel {
            mrca: vec!["C".to_string(), "D".to_string()],
            ..NodeSel::default()
        };
        assert_eq!(last(&app), extract_line(at, out, Some(seqs.clone())));
        assert!(seqs.exists());
    }

    #[test]
    fn shared_names_are_acted_on_by_number_and_replay_to_the_same_tree() {
        let (mut app, dir) = with_tree("((A,A),(B,C));");
        put_cursor_row(&mut app, 2); // the second A, below the spacer
        type_str(&mut app, "d");
        assert_eq!(last(&app), "tree prune --node 4");
        let replayed = replay_into_fresh_session(&app, &dir);
        assert_eq!(replayed, saved_newick(&mut app, &dir));
        assert_eq!(replayed, "(A,(B,C));\n");
    }

    #[test]
    fn an_edit_that_removes_the_cursor_or_shown_clade_leaves_a_working_view() {
        let (mut app, _dir) = with_tree("((A,B),(C,(D,E)),F);");
        put_cursor(&mut app, "D");
        type_str(&mut app, "h+"); // show (D,E)
        put_cursor(&mut app, "D");
        type_str(&mut app, "d");
        let facts = tree_doc(&app).facts();
        let view = tree_view(&app);
        assert!(facts.contains(view.cursor) && facts.contains(view.shown));
        assert!(!view.rows.is_empty());
        type_str(&mut app, "u");
        let facts = tree_doc(&app).facts();
        let view = tree_view(&app);
        assert!(facts.contains(view.cursor) && facts.contains(view.shown));
        assert!(!view.rows.is_empty());
    }

    /// Show the tree's tab again: it is the first file.
    fn to_tree_tab(app: &mut App) {
        run_typed(app, "use 1");
        assert!(app.tree().is_some());
    }

    #[test]
    fn a_with_two_picks_selects_both_clades_rows() {
        let (mut app, dir) = with_tree("((A,B),(C,X));");
        link_alignment(&mut app, &dir, ">A\nAA\n>B\nCC\n>C\nGG\n>D\nTT\n");
        put_cursor(&mut app, "A");
        type_str(&mut app, " ");
        put_cursor(&mut app, "C");
        type_str(&mut app, " a");
        assert_eq!(view_of(&app).search.as_ref().unwrap().matches, [0, 2]);
        assert_eq!(selected(&app), "1,3 × -");
        assert_eq!(
            app.status,
            "2 of 2 tips have a sequence; e extract  d delete  n N step"
        );
        type_str(&mut app, "e");
        assert_eq!(prompt_text(&app), ":msa extract --rows 1,3 --out ");
        app.handle_event(&press(KeyCode::Esc));
        type_str(&mut app, "d");
        assert_eq!(last(&app), "msa delete-rows --rows 1,3");
    }

    /// Each row of the alignment `a.fa`, second open, with its clade color.
    fn row_colors_of(app: &mut App) -> String {
        run_typed(app, "use 2");
        let (alignment, _) = app.alignment().expect("the alignment's tab is visible");
        let colors = app.row_colors();
        let rows: Vec<String> = (0..alignment.rows())
            .map(|row| {
                let color = colors.get(row).copied().flatten();
                let color = color.map_or("-".to_string(), |c| c.to_string());
                format!("{}{color}", alignment.name(row))
            })
            .collect();
        let rows = rows.join(" ");
        to_tree_tab(app);
        rows
    }

    #[test]
    fn capital_c_colors_a_clade_and_says_so() {
        let (mut app, _dir) = with_tree(T6);
        let (logged, revision) = (
            app.session.history().len(),
            app.tree().unwrap().1.revision(),
        );
        let ab = parent_of(&app, "A");
        put_cursor_on(&mut app, ab);
        type_str(&mut app, "C");
        assert_eq!(app.status, "colored 2 tips; C again removes the color");
        assert_eq!(tree_view(&app).clades.color(tip_of(&app, "B")), Some(0));
        type_str(&mut app, "C");
        assert_eq!(app.status, "color removed from 2 tips");
        assert_eq!(tree_view(&app).clades.color(tip_of(&app, "B")), None);
        put_cursor(&mut app, "F");
        type_str(&mut app, " ");
        put_cursor(&mut app, "C");
        type_str(&mut app, " C");
        assert_eq!(app.status, "colored 2 picks; C again removes the color");
        app.handle_event(&press(KeyCode::Esc));
        type_str(&mut app, "C");
        assert_eq!(app.status, "color removed from C");
        put_cursor_root(&mut app);
        type_str(&mut app, "C");
        assert_eq!(app.status, "all clade colors removed");
        type_str(&mut app, "C");
        assert_eq!(
            app.status,
            "error: C colors a clade or a tip; this is the whole tree"
        );
        // A view of the file, not a change to it.
        assert_eq!(app.session.history().len(), logged);
        assert_eq!(app.tree().unwrap().1.revision(), revision);
        assert!(!app.session.datasets()[0].is_modified());
    }

    #[test]
    fn a_reroot_within_a_colored_clade_says_the_color_is_hidden() {
        let (mut app, _dir) = with_tree(T6);
        select_node(&mut app, "C", "D");
        type_str(&mut app, "C");
        app.handle_event(&press(KeyCode::Esc));
        put_cursor(&mut app, "C");
        type_str(&mut app, "o");
        assert!(
            app.status.starts_with("rerooted ") && app.status.ends_with("; 1 clade color hidden"),
            "{}",
            app.status
        );
        assert_eq!(tree_view(&app).clades.color(tip_of(&app, "C")), None);
        type_str(&mut app, "u");
        assert!(!app.status.contains("hidden"), "{}", app.status);
        assert_eq!(tree_view(&app).clades.color(tip_of(&app, "C")), Some(0));
    }

    #[test]
    fn a_clade_on_a_collapsed_branch_still_colors_its_tips() {
        let (mut app, _dir) = with_tree("((A:1,B:1):0,(C:1,D:1):1);");
        type_str(&mut app, "c");
        clear_prompt_and_type(&mut app, "");
        enter(&mut app);
        select_node(&mut app, "A", "B");
        type_str(&mut app, "C");
        type_str(&mut app, "c0");
        enter(&mut app);
        let short = tree_view(&app).short.clone().unwrap();
        assert_eq!(short.collapsed.as_ref().unwrap().hidden, 1);
        assert_eq!(tree_view(&app).clades.color(tip_of(&app, "A")), Some(0));
        assert_eq!(tree_view(&app).clades.color(tip_of(&app, "C")), None);
        render_rows(&app, 80, 12);
    }

    #[test]
    fn a_clades_color_reaches_its_sequences_and_follows_edits() {
        let (mut app, dir) = with_tree("((A,B),(C,D),X);");
        link_alignment(
            &mut app,
            &dir,
            ">A one\nAA\n>B\nCC\n>C\nCC\n>D\nCC\n>Y\nTT\n",
        );
        assert_eq!(row_colors_of(&mut app), "A one- B- C- D- Y-");
        select_node(&mut app, "A", "B");
        type_str(&mut app, "C");
        put_cursor(&mut app, "D");
        type_str(&mut app, "vC");
        assert_eq!(row_colors_of(&mut app), "A one0 B0 C- D1 Y-");
        // From the alignment's side: the clades and the rows move.
        run_typed(&mut app, "use 2");
        run_typed(&mut app, "msa sort --by identity");
        assert_eq!(row_colors_of(&mut app), "C- D1 B0 A one0 Y-");
        run_typed(&mut app, "tree prune --tip B --seqs");
        assert_eq!(row_colors_of(&mut app), "C- D1 A one0 Y-");
        run_typed(&mut app, "undo");
        assert_eq!(row_colors_of(&mut app), "C- D1 B0 A one0 Y-");
        run_typed(&mut app, "tree unlink");
        assert_eq!(row_colors_of(&mut app), "C- D- B- A one- Y-");
    }

    #[test]
    fn of_two_linked_trees_the_last_colored_counts() {
        let (mut app, dir) = with_tree("((A,B),(C,D));");
        link_alignment(&mut app, &dir, ">A\nAA\n>B\nCC\n>C\nCC\n>D\nCC\n");
        let other = dir.path().join("u.nwk");
        fs::write(&other, "((A,C),(B,D));").unwrap();
        run_typed(&mut app, &format!("open {}", other.display()));
        run_typed(&mut app, "tree link a.fa");
        select_node(&mut app, "A", "C");
        type_str(&mut app, "C");
        assert_eq!(row_colors_of(&mut app).matches('0').count(), 2);
        select_node(&mut app, "D", "D");
        type_str(&mut app, "C");
        let colors = row_colors_of(&mut app);
        assert!(
            colors.contains("D0") && colors.matches('0').count() == 1,
            "{colors}"
        );
        // Without colors in the first tree, the second's show again.
        put_cursor_root(&mut app);
        app.handle_event(&press(KeyCode::Esc));
        type_str(&mut app, "C");
        assert!(row_colors_of(&mut app).contains("C0"));
    }

    #[test]
    fn a_marks_rows_matched_by_id() {
        let (mut app, dir) = with_tree("((A,B),(C,X));");
        link_alignment(&mut app, &dir, ">A one\nAA\n>B\ttwo\nCC\n>C\nGG\n");
        select_node(&mut app, "A", "B");
        type_str(&mut app, "a");
        let (_, view) = app.alignment().expect("the alignment's tab is visible");
        assert_eq!(view.search.as_ref().unwrap().matches, [0, 1]);
        assert_eq!(
            app.status,
            "2 of 2 tips have a sequence; e extract  d delete  n N step"
        );
    }

    #[test]
    fn a_follows_the_sessions_rule_for_ids() {
        let (mut app, dir) = with_tree("((A,B),(C,X));");
        // A log from before IDs were matched turns ID matching off.
        seqpeeq_core::replay("# seqpeeq 0.4.0\n", &mut app.session).unwrap();
        link_alignment(&mut app, &dir, ">A one\nAA\n>B\nCC\n>C\nGG\n");
        select_node(&mut app, "A", "B");
        type_str(&mut app, "a");
        let (_, view) = app.alignment().expect("the alignment's tab is visible");
        assert_eq!(view.search.as_ref().unwrap().matches, [1]);
        assert_eq!(
            app.status,
            "1 of 2 tips have a sequence; e extract  d delete  n N step"
        );
    }

    #[test]
    fn a_marks_the_clades_sequences_in_the_linked_alignment() {
        let (mut app, dir) = with_tree("((A,B),(C,X));");
        link_alignment(&mut app, &dir, ">A\nAA\n>B\nCC\n>C\nGG\n>D\nTT\n");
        select_node(&mut app, "C", "X");
        type_str(&mut app, "a");
        let (alignment, view) = app.alignment().expect("the alignment's tab is visible");
        assert_eq!(view.search.as_ref().unwrap().matches, [2]);
        assert_eq!(view.cursor.row, 2);
        assert_eq!(alignment.name(2), "C");
        assert_eq!(selected(&app), "3 × -", "the rows are selected too");
        assert_eq!(
            app.status,
            "1 of 2 tips have a sequence; e extract  d delete  n N step"
        );
        run_typed(&mut app, "msa rename --rows 3 --to Q");
        type_str(&mut app, "n");
        assert_eq!(
            app.status,
            "error: no sequence name matches 'tips of C … X'"
        );
        to_tree_tab(&mut app);
        select_node(&mut app, "A", "B");
        type_str(&mut app, "a");
        assert_eq!(view_of(&app).search.as_ref().unwrap().matches, [0, 1]);
        run_typed(&mut app, "close");
        type_str(&mut app, "y");
        to_tree_tab(&mut app);
        type_str(&mut app, "a");
        assert_eq!(
            app.status,
            "error: this tree is not linked; :tree link FILE"
        );
    }

    #[test]
    fn a_says_when_no_tip_of_the_clade_has_a_sequence() {
        let (mut app, dir) = with_tree("((A,B),(Y,Z));");
        link_alignment(&mut app, &dir, ">A\nAA\n>B\nCC\n");
        select_node(&mut app, "Y", "Z");
        type_str(&mut app, "a");
        assert_eq!(
            app.status,
            "error: none of these 2 tips has a sequence in a.fa"
        );
        assert!(app.tree().is_some(), "the tree's tab stays");
    }

    #[test]
    fn the_link_counts_are_worked_out_again_only_when_something_changed() {
        let (mut app, dir) = with_tree("((A,B),(C,X));");
        link_alignment(&mut app, &dir, ">A\nAA\n>B\nCC\n>C\nGG\n");
        let key = tree_view(&app).link_key;
        assert!(key.is_some());
        assert_eq!(tree_view(&app).link.unwrap().matched, 3);
        type_str(&mut app, "jjk");
        assert_eq!(tree_view(&app).link_key, key, "moving changes nothing");
        run_typed(&mut app, "use 2");
        run_typed(&mut app, "msa rename --rows 1 --to Q");
        let view = &app.trees[&app.session.datasets()[0].id];
        assert_ne!(view.link_key, key, "the alignment changed");
        assert_eq!(view.link.unwrap().matched, 2);
    }

    #[test]
    #[ignore = "timing; run with: cargo test --release -p seqpeeq -- --ignored many_described"]
    fn a_linked_rename_of_many_described_rows_is_quick() {
        use std::time::Instant;
        let n = 10_000;
        let tips: Vec<String> = (0..n).map(|i| format!("s{i}")).collect();
        let (mut app, dir) = with_tree(&format!("({});", tips.join(",")));
        let fasta: String = (0..n)
            .map(|i| format!(">s{i} desc number {i}\nACGT\n"))
            .collect();
        link_alignment(&mut app, &dir, &fasta);
        for line in [
            "use 2",
            "msa rename --tree --rows 1-10000 --regex ^s --replace t",
            "use 1",
            "tree rename --regex ^t --replace u --seqs",
        ] {
            let started = Instant::now();
            run_typed(&mut app, line);
            assert!(!app.status.starts_with("error"), "{line}: {}", app.status);
            assert!(
                started.elapsed() < crate::time_budget(500),
                "{line}: {:?}",
                started.elapsed()
            );
        }
    }

    #[test]
    #[ignore = "timing; run with: cargo test --release -p seqpeeq -- --ignored keys_on"]
    fn keys_on_a_large_linked_tree_stay_fast() {
        use std::time::Instant;
        let n = 1_000_000;
        let mut text = String::with_capacity(n * 12);
        for i in 0..n - 1 {
            text.push_str(&format!("(t{i},"));
        }
        text.push_str(&format!("t{}", n - 1));
        text.push_str(&")".repeat(n - 1));
        text.push(';');
        let (mut app, dir) = with_tree(&text);
        let fasta: String = (0..1000).map(|i| format!(">t{i}\nACGT\n")).collect();
        link_alignment(&mut app, &dir, &fasta);
        // A tip in a color, and the lower half of the ladder in another.
        for (name, gesture) in [("t999999", "C"), ("t500000", "hC")] {
            put_cursor(&mut app, name);
            let started = Instant::now();
            type_str(&mut app, gesture);
            println!("{gesture}: {:?}", started.elapsed());
            assert!(app.status.starts_with("colored "), "{}", app.status);
            assert!(started.elapsed() < crate::time_budget(1000));
        }
        put_cursor(&mut app, "t0");
        for tab in ["use 1", "use 2"] {
            run_typed(&mut app, tab);
            let mut slowest = std::time::Duration::ZERO;
            for _ in 0..20 {
                let started = Instant::now();
                type_str(&mut app, "j");
                slowest = slowest.max(started.elapsed());
            }
            println!("{tab}: slowest key {slowest:?}");
            assert!(slowest.as_millis() < 10, "{tab}: {slowest:?}");
        }
    }

    #[test]
    fn d_on_a_linked_tree_prunes_the_sequences_too() {
        let (mut app, dir) = with_tree("((A,B),(C,D));");
        link_alignment(&mut app, &dir, ">A\nAC\n>B\nGG\n>C\nTT\n");
        // On the alignment's tab: rows 1-3 selected, the cursor on row 3.
        run_typed(&mut app, "use 2");
        type_str(&mut app, "Vjj");
        assert!(view_of(&app).select.is_some());
        to_tree_tab(&mut app);
        let ab = parent_of(&app, "A");
        put_cursor_on(&mut app, ab);
        type_str(&mut app, "d");
        assert_eq!(last(&app), "tree prune --mrca A --mrca B --seqs");
        let alignment = app.session.datasets()[1].msa().unwrap();
        assert_eq!((alignment.rows(), alignment.name(0)), (1, "C"));
        run_typed(&mut app, "use 2");
        assert_eq!(view_of(&app).select, None, "the rows it held are gone");
        assert!(
            view_of(&app).cursor.row < 1,
            "the cursor is on a row that is there"
        );
        render_rows(&app, 80, 12);
    }

    #[test]
    fn renaming_from_either_tab_writes_the_flag() {
        let (mut app, dir) = with_tree("((A,B),(C,D));");
        link_alignment(&mut app, &dir, ">A\nAC\n>B\nGG\n>C\nTT\n");
        put_cursor(&mut app, "A");
        type_str(&mut app, "r");
        clear_prompt_and_type(&mut app, "Q");
        enter(&mut app);
        assert_eq!(last(&app), "tree rename --tip A --to Q --seqs");
        run_typed(&mut app, "use 2");
        type_str(&mut app, "jr");
        app.handle_event(&ctrl('u'));
        type_str(&mut app, "R");
        enter(&mut app);
        assert_eq!(last(&app), "msa rename --rows 2 --to R --tree");
        assert!(
            app.status.ends_with("; renamed 1 tip in t.nwk"),
            "{}",
            app.status
        );
    }

    #[test]
    fn a_linked_session_replays_to_the_same_files() {
        let (mut app, dir) = with_tree("((A,B),(C,D),E);");
        link_alignment(&mut app, &dir, ">A\nAC\n>B\nGG\n>C\nTT\n>E\nCA\n");
        put_cursor(&mut app, "E");
        type_str(&mut app, "r");
        clear_prompt_and_type(&mut app, "Q");
        enter(&mut app);
        let ab = parent_of(&app, "A");
        put_cursor_on(&mut app, ab);
        type_str(&mut app, "d");
        run_typed(&mut app, "use 2");
        run_typed(&mut app, "msa rename --name C --to Z --tree");
        run_typed(&mut app, "undo");
        run_typed(&mut app, "redo");
        to_tree_tab(&mut app);
        let history = app.session.history().to_vec();
        let write = |session: &mut Session, name: &str| {
            let (nwk, fa) = (
                dir.path().join(format!("{name}.nwk")),
                dir.path().join(format!("{name}.fa")),
            );
            let line = format!(
                "tree extract --out {} --seqs {}",
                nwk.display(),
                fa.display()
            );
            session
                .execute(Command::parse_line(&line).unwrap())
                .unwrap();
            (fs::read(nwk).unwrap(), fs::read(fa).unwrap())
        };
        let made = write(&mut app.session, "made");
        let mut fresh = Session::new(None);
        for line in &history {
            fresh.execute(Command::parse_line(line).unwrap()).unwrap();
        }
        assert_eq!(write(&mut fresh, "replayed"), made);
        assert_eq!(String::from_utf8(made.1).unwrap(), ">Z\nTT\n>Q\nCA\n");
    }

    // Issue 9: w saves the whole file.

    #[test]
    fn w_on_an_alignment_fills_the_whole_extract() {
        let (mut app, _dir) = with_text(">a\nACGT\n>b\nACGA\n>c\nTTTT\n");
        app.handle_event(&key('v'));
        app.handle_event(&key('j'));
        app.handle_event(&key('w'));
        assert_eq!(typed(&app), Some("msa extract --out "));
    }

    #[test]
    fn w_on_a_tree_saves_the_whole_tree_wherever_the_cursor_is() {
        let (mut app, dir) = with_tree(T6);
        for _ in 0..4 {
            app.handle_event(&key('j'));
        }
        assert_ne!(tree_view(&app).cursor, shown_tree(&app).root());
        app.handle_event(&key('w'));
        let out = dir.path().join("all.nwk");
        type_str(&mut app, out.to_str().unwrap());
        enter(&mut app);
        let written = fs::read_to_string(&out).unwrap();
        for tip in ["A", "B", "C", "D", "E", "F"] {
            assert!(written.contains(tip), "{tip} in {written}");
        }
    }

    // Tab completes an open alignment's name after `tree link`.

    /// An app with `names` open, each a two-sequence alignment.
    fn with_alignments(names: &[&str]) -> (App, TempDir) {
        let dir = tempfile::tempdir().unwrap();
        let mut app = App::new(Session::new(None));
        for name in names {
            let path = dir.path().join(name);
            fs::write(&path, ">A\nAC\n>B\nAG\n").unwrap();
            open_file(&mut app, &path);
        }
        (app, dir)
    }

    #[test]
    fn tab_completes_an_open_alignment_after_tree_link() {
        let (mut app, _dir) = with_alignments(&["full.fa", "part.fa"]);
        type_str(&mut app, ":tree link p");
        app.handle_event(&press(KeyCode::Tab));
        assert_eq!(typed(&app), Some("tree link part.fa"));
    }

    #[test]
    fn tab_cycles_and_shift_tab_goes_back() {
        let (mut app, _dir) = with_alignments(&["full.fa", "part.fa"]);
        type_str(&mut app, ":tree link ");
        for want in ["full.fa", "part.fa", "full.fa"] {
            app.handle_event(&press(KeyCode::Tab));
            assert_eq!(typed(&app), Some(format!("tree link {want}").as_str()));
        }
        app.handle_event(&press(KeyCode::BackTab));
        assert_eq!(typed(&app), Some("tree link part.fa"));
    }

    #[test]
    fn tab_quotes_a_name_with_a_space() {
        let (mut app, _dir) = with_alignments(&["my aln.fa"]);
        type_str(&mut app, ":tree link m");
        app.handle_event(&press(KeyCode::Tab));
        assert_eq!(typed(&app), Some("tree link 'my aln.fa'"));
    }

    #[test]
    fn tab_elsewhere_does_nothing() {
        let (mut app, _dir) = with_alignments(&["full.fa"]);
        type_str(&mut app, ":use ");
        app.handle_event(&press(KeyCode::Tab));
        assert_eq!(typed(&app), Some("use "));
    }

    #[test]
    fn typing_after_a_completion_starts_over() {
        let (mut app, _dir) = with_alignments(&["full.fa", "part.fa"]);
        type_str(&mut app, ":tree link ");
        app.handle_event(&press(KeyCode::Tab));
        type_str(&mut app, "x");
        app.handle_event(&press(KeyCode::Tab));
        assert_eq!(typed(&app), Some("tree link full.fax"));
    }

    /// seqpeeq-only numbers for the benchmark page, on the largest
    /// alignment and tree that `bench/make_data.py` makes.
    #[test]
    #[ignore = "timing on bench/data; run with SEQPEEQ_BENCH_DATA=… SEQPEEQ_BENCH_OUT=… cargo test --release -p seqpeeq -- --ignored bench_timings"]
    fn bench_timings_on_the_benchmark_files() {
        use std::time::Instant;
        let data = PathBuf::from(std::env::var("SEQPEEQ_BENCH_DATA").expect("SEQPEEQ_BENCH_DATA"));
        let out = std::env::var("SEQPEEQ_BENCH_OUT").expect("SEQPEEQ_BENCH_OUT");
        let draw = |app: &App| {
            crate::ui::tests::render(app, 200, 60);
        };
        fn time(steps: &mut Vec<(&'static str, f64)>, what: &'static str, step: impl FnOnce()) {
            let started = Instant::now();
            step();
            let seconds = started.elapsed().as_secs_f64();
            eprintln!("{what}: {seconds:.4} s");
            steps.push((what, seconds));
        }
        let shape = |app: &App| {
            let msa = app.session.datasets()[app.active]
                .msa()
                .expect("an alignment");
            (msa.rows(), msa.cols())
        };

        // The interface hands column counts and overview summaries to its
        // worker thread and keeps drawing meanwhile. `settle` does that work
        // inline, so each step is timed to the frame that shows it, and the
        // background work after it is timed on its own.
        fn shown(app: &mut App) {
            loop {
                app.pump();
                let Some(i) = app.outbox.iter().position(|request| {
                    !matches!(
                        request,
                        Request::Conserve { .. } | Request::Summarise { .. }
                    )
                }) else {
                    break;
                };
                let request = app.outbox.remove(i);
                crate::worker::perform(request, &mut |done| app.handle_done(done));
            }
        }
        let mut alignment = Vec::new();
        let mut app = App::new(Session::new(None));
        app.resize(Size::new(200, 60));
        time(&mut alignment, "open and first frame", || {
            app.enqueue(Command::Open {
                path: data.join("aln_100k.fa"),
                kind: None,
            });
            shown(&mut app);
            draw(&app);
        });
        assert!(app.status.starts_with("opened "), "{}", app.status);
        time(&mut alignment, "background: count the columns", || {
            settle(&mut app)
        });
        time(&mut alignment, "frame after PageDown", || {
            app.handle_event(&press(KeyCode::PageDown));
            shown(&mut app);
            draw(&app);
        });
        time(&mut alignment, "frame after a zoom-out step", || {
            app.handle_event(&key('-'));
            shown(&mut app);
            draw(&app);
        });
        time(
            &mut alignment,
            "background: summary for the overview",
            || {
                settle(&mut app);
            },
        );
        app.handle_event(&key('+'));
        settle(&mut app);
        let (rows, cols) = shape(&app);
        let typed = |app: &mut App, line: &str| {
            type_str(app, &format!(":{line}"));
            app.handle_event(&press(KeyCode::Enter));
            shown(app);
            draw(app);
        };
        time(&mut alignment, "delete 1,000 columns", || {
            typed(&mut app, "msa delete-cols --cols 1-1000");
        });
        assert_eq!(shape(&app), (rows, cols - 1000), "{}", app.status);
        time(
            &mut alignment,
            "background: count the columns again",
            || {
                settle(&mut app);
            },
        );
        time(&mut alignment, "delete 1,000 rows", || {
            typed(&mut app, "msa delete-rows --rows 1-1000");
        });
        assert_eq!(shape(&app), (rows - 1000, cols - 1000), "{}", app.status);
        settle(&mut app);
        time(&mut alignment, "search names", || {
            type_str(&mut app, "/s05000");
            app.handle_event(&press(KeyCode::Enter));
            shown(&mut app);
            draw(&app);
        });
        assert!(app.status.starts_with("match 1 of"), "{}", app.status);
        drop(app);

        let mut tree = Vec::new();
        let mut app = App::new(Session::new(None));
        app.resize(Size::new(200, 60));
        time(&mut tree, "open and first frame", || {
            open_file(&mut app, &data.join("tree_1m.nwk"));
            settle(&mut app);
            draw(&app);
        });
        time(&mut tree, "frame after PageDown", || {
            app.handle_event(&press(KeyCode::PageDown));
            draw(&app);
        });
        let before = app.tree().expect("a tree").1.tips();
        app.handle_event(&key('l'));
        app.handle_event(&key('l'));
        time(&mut tree, "prune a clade", || {
            app.handle_event(&key('d'));
            settle(&mut app);
            draw(&app);
        });
        let after = app.tree().expect("a tree").1.tips();
        assert!(
            after < before,
            "{before} tips before, {after} after: {}",
            app.status
        );
        time(&mut tree, "tip search", || {
            type_str(&mut app, "/^t500000$");
            enter(&mut app);
            draw(&app);
        });
        assert!(app.status.starts_with("match 1 of"), "{}", app.status);

        let json = |steps: &[(&str, f64)]| {
            steps
                .iter()
                .map(|(what, s)| format!("\"{what}\": {s:.6}"))
                .collect::<Vec<_>>()
                .join(", ")
        };
        let text = format!(
            "{{\"alignment\": {{{}}}, \"tree\": {{{}}}}}\n",
            json(&alignment),
            json(&tree)
        );
        fs::write(&out, text).unwrap();
    }

    /// Time `msa sort` and the linked re-align on the benchmark files. The
    /// trees' tips are renamed copies (`t123` → `s000123`) so they match
    /// the alignment's names.
    #[test]
    #[ignore = "timing on bench/data; run with SEQPEEQ_BENCH_DATA=… SEQPEEQ_SORT_TREES=… SEQPEEQ_SORT_ALN=… cargo test --release -p seqpeeq -- --ignored sort_timings"]
    fn sort_timings_on_the_benchmark_files() {
        use std::time::Instant;
        let data = PathBuf::from(std::env::var("SEQPEEQ_BENCH_DATA").expect("SEQPEEQ_BENCH_DATA"));
        let trees = PathBuf::from(std::env::var("SEQPEEQ_SORT_TREES").expect("SEQPEEQ_SORT_TREES"));
        fn time<T>(what: &str, step: impl FnOnce() -> T) -> T {
            let started = Instant::now();
            let out = step();
            eprintln!("{what}: {:.4} s", started.elapsed().as_secs_f64());
            out
        }
        /// Start `cmd`. A quick one is timed whole; a job is timed in two
        /// parts: its work (on the worker in the app) and taking in its
        /// result (on the interface thread).
        fn run(app: &mut App, what: &str, cmd: Command) {
            app.enqueue(cmd);
            time(&format!("{what}: quick part"), || app.pump());
            let Some(at) = app.outbox.iter().position(|r| matches!(r, Request::Run(_))) else {
                eprintln!("  -> {}", app.status);
                return;
            };
            let Request::Run(job) = app.outbox.remove(at) else {
                unreachable!()
            };
            let finished = time(&format!("{what}: job, on the worker"), || job.run());
            time(&format!("{what}: finish, on the interface thread"), || {
                app.handle_done(Done::Command(finished))
            });
            eprintln!("  -> {}", app.status);
        }
        let line = |text: &str| Command::parse_line(text).unwrap();
        // bench/make_data.py's residues are uniformly random, so its
        // alignment has no consensus to sort by: SEQPEEQ_SORT_ALN names one
        // of the same size that has.
        let aln = std::env::var("SEQPEEQ_SORT_ALN")
            .map(PathBuf::from)
            .unwrap_or_else(|_| data.join("aln_100k.fa"));
        let mut app = App::new(Session::new(None));
        app.resize(Size::new(200, 60));
        let open = |path: &Path| Command::Open {
            path: path.to_path_buf(),
            kind: None,
        };
        run(&mut app, "open the alignment", open(&aln));
        app.outbox.clear();
        run(&mut app, "sort, unlinked", line("msa sort --by identity"));
        assert!(app.status.starts_with("sorted "), "{}", app.status);
        run(&mut app, "undo the sort", line("undo"));
        run(
            &mut app,
            "open tree_100k_s.nwk, auto-link and re-align",
            open(&trees.join("tree_100k_s.nwk")),
        );
        assert!(app.status.contains("rows follow"), "{}", app.status);
        run(
            &mut app,
            "ladderize 100k tree + re-align",
            line("tree ladderize"),
        );
        run(&mut app, "use the alignment", line("use 1"));
        run(&mut app, "sort, linked", line("msa sort --by identity"));
        assert!(app.status.contains("clades to match"), "{}", app.status);
        run(&mut app, "use the tree", line("use 2"));
        run(&mut app, "close the 100k tree", line("close"));
        app.outbox.clear();
        run(
            &mut app,
            "open tree_1m_s.nwk",
            open(&trees.join("tree_1m_s.nwk")),
        );
        app.outbox.clear();
        run(
            &mut app,
            "link the 1m tree + re-align",
            line(&format!("tree link {}", aln.display())),
        );
        assert!(app.status.contains("rows follow"), "{}", app.status);
        run(
            &mut app,
            "ladderize 1m tree + re-align",
            line("tree ladderize"),
        );
        run(&mut app, "unlink", line("tree unlink"));
        run(
            &mut app,
            "ladderize 1m tree, unlinked (baseline)",
            line("tree ladderize --reverse"),
        );
        run(
            &mut app,
            "relink the 1m tree + re-align",
            line(&format!("tree link {}", aln.display())),
        );
        run(&mut app, "use the alignment", line("use 1"));
        run(
            &mut app,
            "sort, linked to the 1m tree",
            line("msa sort --by identity"),
        );
        assert!(app.status.contains("clades to match"), "{}", app.status);
    }

    #[test]
    fn a_stack_is_one_tab_and_tab_walks_its_members() {
        use crate::ui::{active_tab, tab_groups, tab_labels};
        let dir = tempfile::tempdir().unwrap();
        let f = seqpeeq_core::bam::testing::fixture(dir.path());
        fs::write(dir.path().join("t.nwk"), "(A,B);").unwrap();
        fs::copy(&f.bam, dir.path().join("b.bam")).unwrap();
        let mut app = App::new(Session::new(None));
        app.handle_event(&Event::Resize(80, 24));
        for path in [
            f.bam.clone(),
            dir.path().join("t.nwk"),
            dir.path().join("b.bam"),
        ] {
            open_file(&mut app, &path);
        }
        assert_eq!(tab_labels(&app), ["reads.bam +1", "t.nwk"]);
        assert_eq!(tab_groups(&app), [vec![0, 2], vec![1]]);
        app.active = 0;
        let mut seen = Vec::new();
        for _ in 0..3 {
            app.handle_event(&press(KeyCode::Tab));
            seen.push(app.active);
        }
        assert_eq!(seen, [2, 1, 0]);
        let mut seen = Vec::new();
        for _ in 0..2 {
            app.handle_event(&press(KeyCode::BackTab));
            seen.push(app.active);
        }
        assert_eq!(seen, [1, 2]);
        assert_eq!(active_tab(&app), 0);
        let ranges = tab_ranges(&tab_labels(&app), 80, active_tab(&app));
        app.handle_event(&click(ranges[1].start, 0));
        assert_eq!(app.active, 1);
        app.handle_event(&click(ranges[0].start, 0));
        assert_eq!(app.active, 0);
    }
}
