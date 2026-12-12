//! Comparing an alignment with one of its sequences, the target: choosing
//! it and keeping the comparison up to date.

use std::sync::Arc;

use seqpeeq_core::{Comparison, Progress, Target, short_name};

use super::{App, Request};
use crate::msa_view::{Chosen, Colouring};

/// An alignment's target, as it is in the state shown, and what comparing
/// the other sequences with it found.
pub struct Compared {
    pub target: Arc<Target>,
    /// `None` until every row has been compared.
    pub all: Option<Arc<Comparison>>,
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
            self.compared.insert(id, Compared { target, all: None });
        }
        let Some((alignment, _)) = self.alignment() else {
            return;
        };
        let Some(Compared { target, all: None }) = self.compared.get(&id) else {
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

    /// Give up comparing the alignment `id`: what it is compared with, or
    /// the alignment itself, has changed.
    fn stop_comparing(&mut self, id: u64) {
        if let Some((comparing, _, progress)) = &self.comparing
            && *comparing == id
        {
            progress.cancel();
            self.comparing = None;
        }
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::app::Done;
    use crate::app::tests::{enter, last, row_names, settle, type_str, view, with_text};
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
}
