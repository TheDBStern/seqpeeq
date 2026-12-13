//! Comparing an alignment with one of its sequences, the target: choosing
//! it and keeping the comparison up to date.

use std::sync::Arc;

use seqpeeq_core::{
    Alignment, Comparison, MsaCmd, Progress, Ranges, Shades, Site, SiteKind, SortKey, Target,
    short_name,
};

use super::{App, Request};
use crate::msa_view::{Chosen, Colouring, Shape};
use crate::zoom::Scale;

/// An alignment's target, as it is in the state shown, and what comparing
/// the other sequences with it found.
pub struct Compared {
    pub target: Arc<Target>,
    /// `None` until every row has been compared.
    pub all: Option<Arc<Comparison>>,
    /// The places to step through; `None` until they are found.
    pub sites: Option<Sites>,
    /// The steps to shade zoomed-out cells by, or that there are none, and
    /// the zoom level that is so for.
    shades: Option<(Scale, Option<Shades>)>,
}

/// The places `}` and `{` go to.
pub struct Sites {
    /// The rows selected, the target left out: the sites set these and the
    /// target apart from the rest. `None`, with no such row, for every
    /// column where a sequence differs from the target.
    pub group: Option<Ranges>,
    pub list: Vec<Site>,
    /// Whether the site last gone to is one of these, and not of a list
    /// found before the target, the group or the alignment changed.
    visited: bool,
}

/// A search for grouping sites running in the background.
pub struct Grouping {
    dataset: u64,
    group: Ranges,
    pub progress: Arc<Progress>,
}

impl Grouping {
    /// The alignment searched.
    pub fn dataset(&self) -> u64 {
        self.dataset
    }
}

/// `n noun`, the noun plural unless there is one.
fn counted(n: usize, noun: &str) -> String {
    match n {
        1 => format!("1 {noun}"),
        _ => format!("{n} {noun}s"),
    }
}

impl App {
    /// The target of the visible alignment, if it has one that is not
    /// deleted, for the state the alignment is in.
    pub fn compared(&self) -> Option<&Compared> {
        let (alignment, view) = self.alignment()?;
        let chosen = view.target?;
        let id = self.session.datasets()[self.active].id;
        self.compared.get(&id).filter(|compared| {
            compared.target.id() == chosen.id && compared.target.revision() == alignment.revision()
        })
    }

    /// The target's name, as messages give it.
    pub fn target_name(&self) -> Option<&str> {
        let (alignment, _) = self.alignment()?;
        Some(short_name(alignment.name(self.compared()?.target.row())))
    }

    /// The colors the visible alignment is drawn in. Without a target to
    /// differ from, those there were before it was chosen.
    pub fn colouring(&self) -> Colouring {
        let Some((_, view)) = self.alignment() else {
            return Colouring::Plain;
        };
        match (view.colouring, view.target) {
            (Colouring::Differences, Some(chosen)) if self.compared().is_none() => chosen.before,
            (colouring, _) => colouring,
        }
    }

    /// `c`: the next colors, those of the differences only with a target.
    pub(super) fn cycle_colouring(&mut self) {
        let next = self.colouring().next(self.compared().is_some());
        if let Some(view) = self.view_mut() {
            view.colouring = next;
        }
    }

    /// `t`: make the cursor's sequence the target and color the others by
    /// their differences from it; on the target, stop comparing.
    pub(super) fn toggle_target(&mut self) {
        let before = self.colouring();
        let Some((alignment, view)) = self.alignment() else {
            return;
        };
        if !alignment.is_aligned() {
            self.status = "error: comparing to a target needs every sequence to be the same length"
                .to_string();
            return;
        }
        let row = view.cursor.row;
        if row >= alignment.rows() {
            return;
        }
        // Zoomed out, the cursor is on every sequence of its line.
        let line = row..row + view.scale.rows;
        let now = view.target.and_then(|chosen| alignment.row_of(chosen.id));
        let (target, colouring) = match view.target {
            Some(chosen) if now.is_some_and(|row| line.contains(&row)) => (None, {
                if before == Colouring::Differences {
                    chosen.before
                } else {
                    before
                }
            }),
            old => {
                let before = match (before, old) {
                    (Colouring::Differences, Some(old)) => old.before,
                    _ => before,
                };
                let id = alignment.row_id(row);
                (Some(Chosen { id, before }), Colouring::Differences)
            }
        };
        self.status = match target {
            Some(_) => format!("target: {}", short_name(alignment.name(row))),
            None => "target cleared".to_string(),
        };
        if let Some(view) = self.view_mut() {
            view.target = target;
            view.colouring = colouring;
        }
    }

    /// Make sure the visible alignment's target is as it now is, and that
    /// the other sequences have been, or are being, compared with it.
    pub(super) fn refresh_comparison(&mut self) {
        let Some((alignment, view)) = self.alignment() else {
            return;
        };
        let id = self.session.datasets()[self.active].id;
        let revision = alignment.revision();
        let Some(chosen) = view.target else {
            self.compared.remove(&id);
            self.stop_comparing(id);
            return;
        };
        if self.compared().is_none() {
            let target = Target::of(alignment, chosen.id);
            self.stop_comparing(id);
            let Some(target) = target else {
                self.compared.remove(&id);
                return;
            };
            let target = Arc::new(target);
            self.compared.insert(
                id,
                Compared {
                    target,
                    all: None,
                    sites: None,
                    shades: None,
                },
            );
        }
        let Some((alignment, _)) = self.alignment() else {
            return;
        };
        let Some(Compared {
            target, all: None, ..
        }) = self.compared.get(&id)
        else {
            return;
        };
        let (target, view) = (Arc::clone(target), alignment.view().clone());
        if view.rows().saturating_mul(view.cols()) <= self.inline_cells {
            let all = view.compare(&target, &Progress::new()).map(Arc::new);
            if let Some(compared) = self.compared.get_mut(&id) {
                compared.all = all;
            }
            return;
        }
        if let Some((comparing, of, progress)) = &self.comparing {
            if (*comparing, *of) == (id, revision) {
                return;
            }
            // A comparison for a file that is not shown can wait.
            progress.cancel();
        }
        let progress = Arc::new(Progress::new());
        self.comparing = Some((id, revision, Arc::clone(&progress)));
        self.outbox.push(Request::Compare {
            dataset: id,
            view,
            target,
            progress,
        });
    }

    /// Make sure there are steps to shade the visible alignment by, if it is
    /// zoomed out beside a target every row has been compared with.
    pub(super) fn refresh_shades(&mut self) {
        if self.colouring() != Colouring::Differences {
            return;
        }
        let Some((alignment, view)) = self.alignment().filter(|(_, view)| view.zoom > 0) else {
            return;
        };
        let Some(Compared {
            target,
            all: Some(all),
            shades,
            ..
        }) = self.compared()
        else {
            return;
        };
        let scale = view.scale;
        if shades.is_some_and(|(fitted, _)| fitted == scale) {
            return;
        }
        let found = alignment.view().shades(all, target, scale.rows, scale.cols);
        let id = self.session.datasets()[self.active].id;
        if let Some(compared) = self.compared.get_mut(&id) {
            compared.shades = Some((scale, found));
        }
    }

    /// The steps the visible alignment's cells are shaded by. `None` too
    /// while cells are not shaded, or not yet.
    pub fn shades(&self) -> Option<Shades> {
        let (_, view) = self.alignment()?;
        if view.zoom == 0 || self.colouring() != Colouring::Differences {
            return None;
        }
        let (scale, shades) = self.compared()?.shades?;
        shades.filter(|_| scale == view.scale)
    }

    /// Give up comparing the alignment `id`: what it is compared with, or
    /// the alignment itself, has changed.
    fn stop_comparing(&mut self, id: u64) {
        if let Some((comparing, _, progress)) = &self.comparing
            && *comparing == id
        {
            progress.cancel();
            self.comparing = None;
        }
        self.stop_grouping(|grouping| grouping.dataset == id);
    }

    /// Take in a comparison, if it is of the state and the target it was
    /// last asked for.
    pub(super) fn comparison_done(&mut self, dataset: u64, result: Option<Comparison>) {
        let Some(found) = result else {
            return;
        };
        let Some(compared) = self.compared.get_mut(&dataset) else {
            return;
        };
        let target = &compared.target;
        if (target.id(), target.revision()) != (found.target(), found.revision()) {
            return;
        }
        compared.all = Some(Arc::new(found));
        if self.comparing.as_ref().is_some_and(|c| c.0 == dataset) {
            self.comparing = None;
        }
    }
}

/// Grouping sites, and stepping through them.
impl App {
    /// The rows selected as whole sequences, the target left out.
    fn group(&self) -> Option<Ranges> {
        let (alignment, view) = self.alignment()?;
        let region = view.region(Shape::of(alignment))?;
        let target = self.compared()?.target.row();
        let rows = region.rows.filter(|_| region.cols.is_none())?;
        rows.without(target..target + 1)
    }

    /// Make sure the sites for what is now selected have been, or are
    /// being, found, once every row has been compared with the target.
    pub(super) fn refresh_sites(&mut self) {
        let group = self.group();
        let Some(Compared {
            target,
            all: Some(all),
            sites,
            ..
        }) = self.compared()
        else {
            return;
        };
        if sites.as_ref().is_some_and(|sites| sites.group == group) {
            return;
        }
        let (target, all) = (Arc::clone(target), Arc::clone(all));
        let Some((alignment, _)) = self.alignment() else {
            return;
        };
        let view = alignment.view().clone();
        let id = self.session.datasets()[self.active].id;
        let list = match &group {
            None => Some(all.differences(&target)),
            Some(group) if group.count().saturating_mul(view.cols()) <= self.inline_cells => {
                all.grouping_sites(&view, &target, group, &Progress::new())
            }
            Some(_) => None,
        };
        // A search for another group is no longer wanted.
        self.stop_grouping(|grouping| {
            grouping.dataset != id || Some(&grouping.group) != group.as_ref()
        });
        let found = list.map(|list| Sites {
            group: group.clone(),
            list,
            visited: false,
        });
        let is_found = found.is_some();
        if let Some(compared) = self.compared.get_mut(&id) {
            compared.sites = found;
        }
        let Some(group) = group.filter(|_| !is_found && self.grouping.is_none()) else {
            return;
        };
        let progress = Arc::new(Progress::new());
        self.grouping = Some(Grouping {
            dataset: id,
            group: group.clone(),
            progress: Arc::clone(&progress),
        });
        self.outbox.push(Request::Group {
            dataset: id,
            view,
            target,
            all,
            group,
            progress,
        });
    }

    /// Stop the search for grouping sites if it is one `unwanted` picks.
    pub(super) fn stop_grouping(&mut self, unwanted: impl Fn(&Grouping) -> bool) {
        if let Some(grouping) = self.grouping.take_if(|grouping| unwanted(grouping)) {
            grouping.progress.cancel();
        }
    }

    /// Take in the sites found for a group, if that search is still the one
    /// running: a change of target, group or alignment ends it.
    pub(super) fn group_done(
        &mut self,
        dataset: u64,
        list: Option<Vec<Site>>,
        progress: &Arc<Progress>,
    ) {
        let running = |grouping: &mut Grouping| Arc::ptr_eq(&grouping.progress, progress);
        let Some(Grouping { group, .. }) = self.grouping.take_if(running) else {
            return;
        };
        if let (Some(list), Some(compared)) = (list, self.compared.get_mut(&dataset)) {
            compared.sites = Some(Sites {
                group: Some(group),
                list,
                visited: false,
            });
        }
    }

    /// `}` and `{`: go to the next or the previous site, round the ends.
    pub(super) fn site_step(&mut self, forward: bool) {
        // Keys can come faster than the screen is drawn.
        self.refresh_comparison();
        self.refresh_sites();
        let (Some((alignment, view)), Some(name)) = (self.alignment(), self.target_name()) else {
            self.status = "press t on a sequence to make it the target first".to_string();
            return;
        };
        let Some(sites) = self.compared().and_then(|compared| compared.sites.as_ref()) else {
            self.status = format!("still comparing to {name}; try again when it is done");
            return;
        };
        let Some(last) = sites.list.len().checked_sub(1) else {
            self.status = match &sites.group {
                Some(group) => format!(
                    "no grouping sites: nothing sets the target and {} apart",
                    counted(group.count(), "selected sequence")
                ),
                None => format!("no differences from {name}"),
            };
            return;
        };
        // Zoomed out, a cell can hold several sites: step from the one last
        // gone to while the cursor is on its cell.
        let visited = view.site_under_cursor().filter(|_| sites.visited);
        let from = visited.unwrap_or(view.cursor.col);
        let before = sites.list.partition_point(|site| site.cols.start < from);
        let index = if forward {
            let on = sites.list.get(before).is_some_and(|s| s.cols.start == from);
            let passed = on && (visited.is_some() || view.zoom == 0);
            Some(before + usize::from(passed)).filter(|&index| index <= last)
        } else {
            before.checked_sub(1)
        };
        let index = index.unwrap_or(if forward { 0 } else { last });
        let col = sites.list[index].cols.start;
        self.status = self.site_text(alignment, index).unwrap_or_default();
        let (Some(aln), screen) = (self.shape(), self.screen_shape()) else {
            return;
        };
        if let Some(view) = self.view_mut() {
            view.move_to(None, Some(col), aln);
            view.site = Some(col);
            view.show_col(aln, screen);
        }
        let id = self.session.datasets()[self.active].id;
        if let Some(Compared {
            sites: Some(sites), ..
        }) = self.compared.get_mut(&id)
        {
            sites.visited = true;
        }
        self.reveal();
    }

    /// What the status line says of the site numbered `index`.
    fn site_text(&self, alignment: &Alignment, index: usize) -> Option<String> {
        let Compared {
            target,
            all: Some(all),
            sites: Some(sites),
            ..
        } = self.compared()?
        else {
            return None;
        };
        let site = sites.list.get(index)?;
        let facts = all.facts(alignment.view(), target, sites.group.as_ref(), site);
        let number = format!("{} of {}", index + 1, sites.list.len());
        let place = match site.cols.len() {
            1 => format!("column {}", site.cols.end),
            _ => format!("columns {}-{}", site.cols.start + 1, site.cols.end),
        };
        let own = target.base(site.cols.start).map_or('-', char::from);
        // A column of a protein can hold twenty residues.
        const NAMED: usize = 3;
        let (named, rest) = facts.bases.split_at(facts.bases.len().min(NAMED));
        let mut bases: Vec<String> = named
            .iter()
            .map(|&(base, n)| format!("{} in {n}", char::from(base)))
            .collect();
        if !rest.is_empty() {
            let rows: usize = rest.iter().map(|&(_, n)| n).sum();
            bases.push(format!("+{} more in {rows}", rest.len()));
        }
        let bases = bases.join(", ");
        if site.kind == SiteKind::Difference {
            return Some(format!(
                "difference {number} · {place}: target {own}, {bases}"
            ));
        }
        let with = format!("target + {} selected", facts.agree);
        let others = if facts.against == 1 {
            "other"
        } else {
            "others"
        };
        let against = facts.against;
        let (what, also) = match site.kind {
            SiteKind::Deletion => (
                format!("deleted in {with}, present in {against} {others}"),
                "deleted".to_string(),
            ),
            SiteKind::Insertion => (
                format!("inserted in {with}, absent from {against} {others}"),
                "inserted".to_string(),
            ),
            _ => (
                format!("{own} in {with}, {bases} {others}"),
                own.to_string(),
            ),
        };
        let mut text = format!("grouping site {number} · {place}: {what}");
        if !facts.sharers.is_empty() {
            let named = facts.sharers.iter().take(NAMED);
            let names: Vec<&str> = named.map(|&row| short_name(alignment.name(row))).collect();
            text.push_str(&format!(" · also {also}: {}", names.join(", ")));
            if facts.sharers.len() > NAMED {
                text.push_str(&format!(" +{} more", facts.sharers.len() - NAMED));
            }
        }
        Some(text)
    }

    /// `s`: the command that sorts by identity to the target, or to the
    /// consensus without one.
    pub(super) fn sort_command(&self) -> Option<MsaCmd> {
        let (alignment, view) = self.alignment()?;
        let row = view.target.and_then(|chosen| alignment.row_of(chosen.id));
        // By name where that says which, so that the log can be read.
        let name = row.map(|row| alignment.name(row)).filter(|&name| {
            let same = (0..alignment.rows()).filter(|&row| alignment.name(row) == name);
            !name.is_empty() && same.take(2).count() == 1
        });
        Some(MsaCmd::Sort {
            by: SortKey::Identity,
            to: name.map(str::to_string),
            to_row: row.filter(|_| name.is_none()).map(|row| row + 1),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::app::Done;
    use crate::app::tests::{enter, last, row_names, settle, type_str, view, with_text};
    use ratatui::crossterm::event::{Event, KeyCode, KeyEvent, KeyModifiers};
    use seqpeeq_core::Command;

    /// Against t: a has a T for its G and an A for its last T; b has an N, a
    /// gap and gaps at the end; c is the same in lower case.
    const FOUR: &str = ">a\nACTTACGA\n>t x\nACGTACGT\n>b\nNC-TAC--\n>c\nacguacgu\n";

    fn press_keys(app: &mut App, keys: &str) {
        type_str(app, keys);
        settle(app);
    }

    fn target_name(app: &App) -> Option<String> {
        let (alignment, _) = app.alignment()?;
        let compared = app.compared()?;
        Some(alignment.name(compared.target.row()).to_string())
    }

    #[test]
    fn t_sets_moves_and_clears_the_target() {
        let (mut app, _dir) = with_text(FOUR);
        press_keys(&mut app, "cjt");
        assert_eq!(app.status, "target: t");
        assert_eq!(target_name(&app).as_deref(), Some("t x"));
        assert_eq!(app.colouring(), Colouring::Differences);
        press_keys(&mut app, "jt");
        assert_eq!(app.status, "target: b");
        assert_eq!(target_name(&app).as_deref(), Some("b"));
        press_keys(&mut app, "t");
        assert_eq!(app.status, "target cleared");
        assert_eq!(target_name(&app), None);
        assert_eq!(app.colouring(), Colouring::Residue, "as before the target");
    }

    #[test]
    fn the_target_is_not_logged_or_undone() {
        let (mut app, _dir) = with_text(FOUR);
        press_keys(&mut app, "d");
        let logged = app.session.history().len();
        press_keys(&mut app, "jt");
        assert_eq!(app.session.history().len(), logged);
        press_keys(&mut app, "u");
        assert_eq!(last(&app), "undo");
        assert_eq!(target_name(&app).as_deref(), Some("t x"));
    }

    #[test]
    fn the_target_follows_its_sequence() {
        let (mut app, _dir) = with_text(FOUR);
        press_keys(&mut app, "jt");
        type_str(&mut app, ":msa sort --by identity --to c");
        enter(&mut app);
        assert_eq!(row_names(&app), ["c", "t x", "b", "a"]);
        assert_eq!(target_name(&app).as_deref(), Some("t x"));
        type_str(&mut app, ":msa delete-rows --name c");
        enter(&mut app);
        type_str(&mut app, ":msa rename --rows 1 --to new");
        enter(&mut app);
        assert_eq!(target_name(&app).as_deref(), Some("new"));
        let (_, right) = crate::ui::info_text(&app);
        assert!(right.starts_with("target new"), "{right}");
    }

    #[test]
    fn deleting_the_target_clears_it_and_undo_restores_it() {
        let (mut app, _dir) = with_text(FOUR);
        press_keys(&mut app, "jt");
        press_keys(&mut app, "Vd");
        assert_eq!(row_names(&app), ["a", "b", "c"]);
        assert_eq!(target_name(&app), None);
        assert_eq!(app.colouring(), Colouring::Conserved);
        assert!(app.conservation().is_some(), "counted for the old colors");
        press_keys(&mut app, "u");
        assert_eq!(target_name(&app).as_deref(), Some("t x"));
        assert_eq!(app.colouring(), Colouring::Differences);
    }

    #[test]
    fn c_offers_the_difference_colors_only_with_a_target() {
        let (mut app, _dir) = with_text(FOUR);
        let cycle = |app: &mut App| {
            (0..4)
                .map(|_| {
                    press_keys(app, "c");
                    app.colouring()
                })
                .collect::<Vec<_>>()
        };
        use Colouring::{Conserved, Differences, Plain, Residue};
        assert_eq!(cycle(&mut app), [Residue, Plain, Conserved, Residue]);
        press_keys(&mut app, "t");
        assert_eq!(cycle(&mut app), [Conserved, Residue, Plain, Differences]);
        // Cleared while other colors are on, those stay.
        press_keys(&mut app, "ct");
        assert_eq!(app.colouring(), Conserved);
    }

    #[test]
    fn an_unaligned_file_takes_no_target() {
        let (mut app, _dir) = with_text(">a\nAC\n>b\nACGT\n");
        press_keys(&mut app, "t");
        assert_eq!(
            app.status,
            "error: comparing to a target needs every sequence to be the same length"
        );
        assert!(view(&app).target.is_none());
    }

    #[test]
    fn a_large_comparison_runs_in_the_background() {
        let (mut app, _dir) = with_text(FOUR);
        app.inline_cells = 0;
        type_str(&mut app, "jt");
        app.pump();
        assert!(app.compared().unwrap().all.is_none());
        assert!(app.wants_tick());
        let (_, right) = crate::ui::info_text(&app);
        assert!(right.contains("comparing to t"), "{right}");
        app.pump();
        let Some(Request::Compare {
            dataset,
            view: was,
            target,
            progress,
        }) = app.outbox.pop()
        else {
            panic!("a comparison was asked for")
        };
        assert!(app.outbox.is_empty(), "asked for once");
        // The alignment moves on: the old comparison is stopped, and dropped
        // if it ends all the same.
        type_str(&mut app, "fA");
        app.pump();
        assert!(progress.is_cancelled());
        let stale = was.compare(&target, &Progress::new());
        app.handle_done(Done::Comparison {
            dataset,
            result: stale,
        });
        assert!(app.compared().unwrap().all.is_none() && app.comparing.is_some());
        settle(&mut app);
        let revision = app.alignment().unwrap().0.revision();
        let all = app.compared().unwrap().all.clone().unwrap();
        assert_eq!(all.revision(), revision);
        assert!(!app.wants_tick());
        // So is one to a target no longer chosen, at the same revision.
        type_str(&mut app, "jt");
        app.pump();
        app.handle_done(Done::Comparison {
            dataset,
            result: Some((*all).clone()),
        });
        assert!(app.compared().unwrap().all.is_none() && app.comparing.is_some());
    }

    #[test]
    fn clearing_the_target_or_closing_the_file_stops_the_comparison() {
        for end in ["t", ":close"] {
            let (mut app, _dir) = with_text(FOUR);
            app.inline_cells = 0;
            type_str(&mut app, "t");
            app.pump();
            let Some(request) = app.outbox.pop() else {
                panic!("a comparison was asked for")
            };
            type_str(&mut app, end);
            enter(&mut app);
            assert!(request.progress().is_cancelled(), "{end}");
            assert!(app.comparing.is_none() && app.compared.is_empty(), "{end}");
        }
    }

    #[test]
    fn each_alignment_has_its_own_target() {
        let (mut app, dir) = with_text(FOUR);
        press_keys(&mut app, "jt");
        let path = dir.path().join("b.fa");
        std::fs::write(&path, ">x\nAC\n>y\nAG\n").unwrap();
        app.enqueue(Command::Open { path, kind: None });
        settle(&mut app);
        assert_eq!(target_name(&app), None);
        assert_eq!(app.colouring(), Colouring::Conserved);
        press_keys(&mut app, "t");
        assert_eq!(target_name(&app).as_deref(), Some("x"));
        app.active = 0;
        settle(&mut app);
        assert_eq!(target_name(&app).as_deref(), Some("t x"));
    }

    /// In column 3, t, r and far have C where the others have T; t and r
    /// lack columns 5-7; s2 alone has an A in column 10.
    const GROUPED: &str = ">t\nACCT---ACG\n>r\nACCT---ACG\n>s1\nACTTGGGACG\n\
                           >s2\nACTTGGGACA\n>s3\nACTTGGGACG\n>far\nACCTGGGACG\n";

    fn col(app: &App) -> usize {
        view(app).cursor.col + 1
    }

    #[test]
    fn braces_visit_the_grouping_sites() {
        let (mut app, _dir) = with_text(GROUPED);
        press_keys(&mut app, "tj ");
        let snp = "grouping site 1 of 2 · column 3: C in target + 1 selected, T in 3 others · \
                   also C: far";
        let deletion = "grouping site 2 of 2 · columns 5-7: deleted in target + 1 selected, \
                        present in 4 others";
        for (press, at, said) in [
            ("}", 3, snp),
            ("}", 5, deletion),
            ("}", 3, snp),
            ("{", 5, deletion),
            ("{", 3, snp),
        ] {
            press_keys(&mut app, press);
            assert_eq!((col(&app), app.status.as_str()), (at, said), "{press}");
        }
        assert_eq!(view(&app).cursor.row, 1, "the row stays");
        assert_eq!(app.session.history().len(), 1, "going to a site is no edit");
    }

    #[test]
    fn an_insertion_is_told_from_the_side_of_the_target() {
        let text = ">t\nACGGGTA\n>r\nACGGGTA\n>1\nAC---TA\n>2\nAC---TA\n>3\nACGGGTA\n";
        let (mut app, _dir) = with_text(text);
        press_keys(&mut app, "tj }");
        assert_eq!(
            app.status,
            "grouping site 1 of 1 · columns 3-5: inserted in target + 1 selected, absent from 2 \
             others · also inserted: 3"
        );
    }

    #[test]
    fn many_sharers_and_bases_are_cut_short() {
        // 50 others: 5 share the C, 43 have T and 2 A.
        let mut text = ">t\nACG\n>r\nACG\n".to_string();
        for i in 0..50 {
            let base = match i {
                0..5 => 'C',
                5..7 => 'A',
                _ => 'T',
            };
            text.push_str(&format!(">n{i} more words\nA{base}G\n"));
        }
        let (mut app, _dir) = with_text(&text);
        press_keys(&mut app, "tj }");
        assert_eq!(
            app.status,
            "grouping site 1 of 1 · column 2: C in target + 1 selected, T in 43, A in 2 others · \
             also C: n0, n1, n2 +2 more"
        );
    }

    #[test]
    fn many_residues_in_a_column_are_cut_short() {
        // 14 others: 5 have D, 3 E, 2 F and one each of K, L, M and S.
        let mut text = ">t\nMWY\n>r\nMWY\n".to_string();
        for (i, residue) in "DDDDDEEEFFKLMS".chars().enumerate() {
            text.push_str(&format!(">n{i}\nM{residue}Y\n"));
        }
        let (mut app, _dir) = with_text(&text);
        press_keys(&mut app, "t}");
        assert_eq!(
            app.status,
            "difference 1 of 1 · column 2: target W, D in 5, E in 3, F in 2, +4 more in 4"
        );
        press_keys(&mut app, "j }");
        assert_eq!(
            app.status,
            "grouping site 1 of 1 · column 2: W in target + 1 selected, D in 5, E in 3, F in 2, \
             +4 more in 4 others"
        );
    }

    #[test]
    fn with_nothing_selected_braces_visit_differences() {
        let (mut app, _dir) = with_text(GROUPED);
        press_keys(&mut app, "t}");
        assert_eq!(
            (col(&app), app.status.as_str()),
            (3, "difference 1 of 2 · column 3: target C, T in 3")
        );
        press_keys(&mut app, "}");
        assert_eq!(
            (col(&app), app.status.as_str()),
            (10, "difference 2 of 2 · column 10: target G, A in 1")
        );
        // A block is no group: its rows are only partly selected.
        press_keys(&mut app, "vj}");
        assert!(
            app.status.starts_with("difference 1 of 2"),
            "{}",
            app.status
        );
    }

    #[test]
    fn the_target_in_the_selection_is_not_part_of_the_group() {
        let (mut app, _dir) = with_text(GROUPED);
        press_keys(&mut app, "tVj}");
        assert!(
            app.status.contains("C in target + 1 selected"),
            "{}",
            app.status
        );
        app.handle_event(&Event::Key(KeyEvent::new(KeyCode::Esc, KeyModifiers::NONE)));
        press_keys(&mut app, "kV}");
        assert!(
            app.status.starts_with("difference "),
            "only the target is selected: {}",
            app.status
        );
    }

    #[test]
    fn no_site_no_target_and_not_ready_each_say_so() {
        let (mut app, _dir) = with_text(GROUPED);
        press_keys(&mut app, "}");
        assert_eq!(
            app.status,
            "press t on a sequence to make it the target first"
        );
        // s1 with t: nothing sets the two apart.
        press_keys(&mut app, "tjj }");
        assert_eq!(
            app.status,
            "no grouping sites: nothing sets the target and 1 selected sequence apart"
        );
        press_keys(&mut app, "jjj }");
        assert_eq!(
            app.status,
            "no grouping sites: nothing sets the target and 2 selected sequences apart"
        );
        assert_eq!(col(&app), 1, "the cursor stays");
        let (mut app, _dir) = with_text(">t\nACG\n>r\nACG\n");
        press_keys(&mut app, "t}");
        assert_eq!(app.status, "no differences from t");
        let (mut app, _dir) = with_text(GROUPED);
        app.inline_cells = 0;
        type_str(&mut app, "t}");
        assert_eq!(
            app.status,
            "still comparing to t; try again when it is done"
        );
        settle(&mut app);
        type_str(&mut app, "}");
        assert!(app.status.starts_with("difference 1"), "{}", app.status);
    }

    /// GROUPED's first two rows and three others, 600 columns wide, with
    /// SNPs at 301 and 303 that set the first two apart.
    fn wide() -> String {
        let row = "ACGT".repeat(150);
        let mut other = row.clone();
        other.replace_range(300..303, "TCT");
        format!(">t\n{row}\n>r\n{row}\n>a\n{other}\n>b\n{other}\n>c\n{other}\n")
    }

    #[test]
    fn zoomed_out_every_site_is_visited_and_zooming_in_lands_on_it() {
        let (mut app, _dir) = with_text(&wide());
        press_keys(&mut app, "tj z");
        let per_cell = view(&app).scale.cols;
        assert_eq!(300 / per_cell, 302 / per_cell, "both in one cell");
        press_keys(&mut app, "}");
        assert!(
            app.status.contains("1 of 2 · column 301:"),
            "{}",
            app.status
        );
        press_keys(&mut app, "}");
        assert!(
            app.status.contains("2 of 2 · column 303:"),
            "{}",
            app.status
        );
        assert_eq!(view(&app).cursor.col, 300 / per_cell * per_cell);
        press_keys(&mut app, "+");
        let per_cell = view(&app).scale.cols;
        assert_eq!(view(&app).cursor.col, 302 / per_cell * per_cell);
        press_keys(&mut app, "z");
        assert_eq!((view(&app).zoom, col(&app)), (0, 303));
    }

    #[test]
    fn zoomed_out_the_cursors_own_cell_is_not_passed_over() {
        let (mut app, _dir) = with_text(&wide());
        press_keys(&mut app, "tj z");
        type_str(&mut app, "g300");
        enter(&mut app);
        press_keys(&mut app, "}");
        assert!(app.status.contains("1 of 2"), "{}", app.status);
        // Once the cursor has moved away, zooming in goes where it is.
        press_keys(&mut app, "hz");
        assert!(view(&app).cursor.col < 300);
    }

    #[test]
    fn zoomed_out_a_new_list_of_sites_is_stepped_through_from_the_cell() {
        // Row c alone also differs at 401, which is a difference but no
        // grouping site.
        let mut text = wide();
        let c = text.rfind(">c\n").unwrap() + 3;
        text.replace_range(c + 400..c + 401, "G");
        // The selection goes, or row a becomes the target.
        for change in [" ", " jt"] {
            let (mut app, _dir) = with_text(&text);
            press_keys(&mut app, "tj z}}");
            assert!(app.status.contains("2 of 2 · column 303:"));
            press_keys(&mut app, change);
            press_keys(&mut app, "}");
            assert!(
                app.status.starts_with("difference 1 of 3 · column 301:"),
                "{change:?}: {}",
                app.status
            );
        }
    }

    #[test]
    fn zooming_in_lands_on_the_site_after_the_selection_is_gone() {
        let (mut app, _dir) = with_text(&wide());
        press_keys(&mut app, "tj z}} z");
        assert_eq!((view(&app).zoom, col(&app)), (0, 303));
    }

    #[test]
    fn a_jump_keeps_the_row_and_centers_a_far_column() {
        let (mut app, _dir) = with_text(&wide());
        press_keys(&mut app, "tj }");
        let screen = app.screen_shape();
        assert_eq!(
            view(&app).cursor,
            crate::msa_view::Cell { row: 1, col: 300 }
        );
        assert_eq!(view(&app).left, 300 - screen.cols / 2);
        let left = view(&app).left;
        press_keys(&mut app, "}");
        assert_eq!(view(&app).left, left, "in view already: nothing scrolls");
    }

    #[test]
    fn s_sorts_to_the_target() {
        let (mut app, _dir) = with_text(FOUR);
        press_keys(&mut app, "jts");
        assert_eq!(last(&app), "msa sort --by identity --to 't x'");
        assert_eq!(row_names(&app), ["t x", "c", "b", "a"]);
        assert_eq!(target_name(&app).as_deref(), Some("t x"));
        // Whatever the colors; and to the consensus without a target.
        press_keys(&mut app, "cs");
        assert_eq!(last(&app), "msa sort --by identity --to 't x'");
        press_keys(&mut app, "kts");
        assert_eq!(last(&app), "msa sort --by identity");
    }

    #[test]
    fn s_uses_the_row_for_a_shared_name() {
        let (mut app, _dir) = with_text(">x\nACGT\n>x\nTCGA\n>y\nTCGT\n");
        press_keys(&mut app, "jts");
        assert_eq!(last(&app), "msa sort --by identity --to-row 2");
        assert_eq!(row_names(&app), ["x", "y", "x"]);
        assert_eq!(app.compared().unwrap().target.row(), 0);
    }

    /// t and two relatives, then 20 others that all have a T in column 301.
    fn wide_and_tall() -> String {
        let row = "ACGT".repeat(150);
        let mut other = row.clone();
        other.replace_range(300..301, "T");
        let mut text = format!(">t\n{row}\n>r1\n{row}\n>r2\n{row}\n");
        for i in 0..20 {
            text.push_str(&format!(">n{i}\n{other}\n"));
        }
        text
    }

    #[test]
    fn zooming_out_keeps_the_rows_of_a_run_as_the_group() {
        let said = "grouping site 1 of 1 · column 301: A in target + 2 selected, T in 20 others";
        let (mut app, _dir) = with_text(&wide_and_tall());
        press_keys(&mut app, "tjVj");
        let group = app.group();
        press_keys(&mut app, "z");
        assert!(view(&app).scale.rows > 1, "several sequences a line");
        assert_eq!(app.group(), group);
        press_keys(&mut app, "}");
        assert_eq!(app.status, said);
        press_keys(&mut app, "z");
        assert_eq!((view(&app).zoom, app.group()), (0, group.clone()));
        press_keys(&mut app, "}");
        assert_eq!(app.status, said);
        // So does a window made shorter, which moves the levels.
        let (mut app, _dir) = with_text(&wide_and_tall());
        app.resize(ratatui::layout::Size::new(80, 40));
        press_keys(&mut app, "z");
        assert_eq!(view(&app).scale.rows, 1);
        press_keys(&mut app, "tjVj-");
        app.resize(ratatui::layout::Size::new(80, 12));
        press_keys(&mut app, "-");
        assert!(view(&app).scale.rows > 1);
        assert_eq!(app.group(), group);
    }

    #[test]
    fn without_a_target_a_run_goes_on_while_zoomed_out() {
        let (mut app, _dir) = with_text(&wide_and_tall());
        press_keys(&mut app, "jVz");
        assert!(view(&app).select.is_some(), "moving on still extends it");
    }

    #[test]
    fn a_large_group_is_compared_in_the_background() {
        let (mut app, _dir) = with_text(GROUPED);
        app.inline_cells = 0;
        type_str(&mut app, "t");
        settle(&mut app);
        type_str(&mut app, "j ");
        app.pump();
        assert!(app.wants_tick());
        type_str(&mut app, "}");
        assert_eq!(
            app.status,
            "still comparing to t; try again when it is done"
        );
        let Some(request) = app.outbox.pop() else {
            panic!("the group's rows are to be read")
        };
        assert!(matches!(request, Request::Group { .. }));
        assert!(app.outbox.is_empty(), "asked for once");
        // Another pick: the first group's sites are no longer wanted.
        type_str(&mut app, "j ");
        app.pump();
        assert!(request.progress().is_cancelled());
        assert!(app.grouping.is_some());
        crate::worker::perform(request, &mut |done| app.handle_done(done));
        assert!(app.compared().unwrap().sites.is_none());
        settle(&mut app);
        assert!(!app.wants_tick());
        press_keys(&mut app, "}");
        assert!(
            app.status.starts_with("no grouping sites"),
            "{}",
            app.status
        );
        press_keys(&mut app, " ");
        press_keys(&mut app, "}");
        assert!(app.status.starts_with("grouping site"), "{}", app.status);
    }

    #[test]
    fn sorting_lets_go_of_the_group_and_keeps_the_target() {
        let (mut app, _dir) = with_text(GROUPED);
        press_keys(&mut app, "jjtj }");
        assert!(app.status.starts_with("grouping site"), "{}", app.status);
        press_keys(&mut app, "s");
        press_keys(&mut app, "}");
        assert!(app.status.starts_with("difference"), "{}", app.status);
    }

    /// Time everything a target brings on a large alignment, each step on
    /// the thread it runs on in the app.
    #[test]
    #[ignore = "timing on a large alignment; run with SEQPEEQ_BIG=… cargo test --release -p seqpeeq -- --ignored target_timings --nocapture"]
    fn target_timings_on_a_large_alignment() {
        use ratatui::Terminal;
        use ratatui::backend::TestBackend;
        use std::time::Instant;
        let path = std::path::PathBuf::from(std::env::var("SEQPEEQ_BIG").expect("SEQPEEQ_BIG"));
        fn time<T>(what: &str, step: impl FnOnce() -> T) -> T {
            let started = Instant::now();
            let out = step();
            eprintln!("{what}: {:.4} s", started.elapsed().as_secs_f64());
            out
        }
        /// Run what `what` left for the worker, then take it in.
        fn finish(app: &mut App, what: &str) {
            while let Some(request) = app.outbox.pop() {
                let mut done = Vec::new();
                time(&format!("{what}: on the worker"), || {
                    crate::worker::perform(request, &mut |d| done.push(d))
                });
                time(&format!("{what}: taken in, interface"), || {
                    done.into_iter().for_each(|d| app.handle_done(d));
                    app.pump();
                });
            }
        }
        let mut terminal = Terminal::new(TestBackend::new(200, 60)).unwrap();
        let mut frame = |app: &App, what: &str| {
            time(&format!("{what}: frame, interface"), || {
                terminal.draw(|frame| crate::ui::draw(frame, app)).unwrap();
            })
        };
        let mut app = App::new(seqpeeq_core::Session::new(None));
        app.resize(ratatui::layout::Size::new(200, 60));
        app.enqueue(Command::Open { path, kind: None });
        settle(&mut app);
        let mut press = |app: &mut App, keys: &str, what: &str| {
            time(&format!("{what}: key, interface"), || {
                type_str(app, keys);
                app.pump();
            });
            finish(app, what);
            frame(app, what);
            eprintln!("  -> {}", app.status);
        };
        press(&mut app, "jjjt", "t");
        press(&mut app, "}", "next difference");
        press(&mut app, "s", "sort to the target");
        press(&mut app, "kkkjVjjjjjjjjj", "select 10 rows");
        press(&mut app, "}", "next grouping site");
        press(&mut app, "}", "the one after");
        app.pump();
        for level in 1..12 {
            press(&mut app, "-", &format!("zoom level {level}"));
        }
        press(&mut app, "z", "full size");
    }
}
