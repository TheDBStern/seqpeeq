//! Measuring every contig of a BAM while its contig list is open.

use super::*;
use crate::bam_view::ContigList;
use seqpeeq_core::bam::{Contig, Measure, SurveyQueue};

/// What is known of the coverage of a BAM's contigs.
#[derive(Default)]
pub struct Survey {
    /// By contig; one with no reads may be missing.
    pub measures: HashMap<usize, Measure>,
    /// Contigs that could not be read, not to be tried again.
    pub failed: HashSet<usize>,
    /// The contigs with reads.
    pub total: usize,
    /// Whether every contig has been measured, or has failed.
    pub complete: bool,
    /// The whole BAM's mean depth and breadth, once every contig has been
    /// measured, and whether any was estimated.
    pub whole: Option<(f64, f64, bool)>,
    /// The reading going on: what is still to read, and its handle.
    pub running: Option<(Arc<SurveyQueue>, Arc<Progress>)>,
}

impl Survey {
    /// Add up the contigs, unless one is missing.
    fn sum(&mut self, contigs: &[Contig]) {
        self.whole = None;
        if !self.complete || !self.failed.is_empty() {
            return;
        }
        let length: u64 = contigs.iter().map(|c| c.length).sum();
        let (mut depth, mut breadth, mut estimated) = (0.0, 0.0, false);
        for (&contig, m) in &self.measures {
            let share = contigs[contig].length as f64 / length as f64;
            depth += m.depth * share;
            breadth += m.breadth * share;
            estimated |= m.estimated;
        }
        self.whole = Some((depth, breadth, estimated));
    }
}

impl App {
    /// Measure the contigs of the BAM whose contig list is open, those on
    /// screen first; stop once the list is closed, keeping what is done.
    pub(super) fn sync_survey(&mut self) {
        let listed = match &self.mode {
            Mode::Contigs(list) => Some(list.dataset),
            _ => None,
        };
        for (id, survey) in &mut self.surveys {
            if Some(*id) != listed
                && let Some((_, progress)) = survey.running.take()
            {
                progress.cancel();
            }
        }
        let visible = ui::bam::contig_list_rows(self);
        let Mode::Contigs(list) = &mut self.mode else {
            return;
        };
        let Some(doc) = self.session.dataset(list.dataset).and_then(Dataset::bam) else {
            return;
        };
        let source = doc.source();
        let contigs = source.contigs();
        let survey = self.surveys.entry(list.dataset).or_default();
        let known = |survey: &Survey, c: &usize| {
            survey.measures.contains_key(c) || survey.failed.contains(c)
        };
        if survey.running.is_none() && !survey.complete {
            let with_reads: Vec<usize> = (0..contigs.len())
                .filter(|&c| contigs[c].mapped != Some(0))
                .collect();
            survey.total = with_reads.len();
            let left: Vec<usize> = with_reads
                .into_iter()
                .filter(|c| !known(survey, c))
                .collect();
            if left.is_empty() {
                survey.complete = true;
                survey.sum(contigs);
            } else {
                let queue = Arc::new(SurveyQueue::new(left));
                let progress = Arc::new(Progress::new());
                self.outbox.push(Request::Survey {
                    dataset: list.dataset,
                    source: source.clone(),
                    queue: Arc::clone(&queue),
                    progress: Arc::clone(&progress),
                });
                survey.running = Some((queue, progress));
            }
        }
        if let Some((queue, _)) = &survey.running {
            let shown = list.rows(contigs).into_iter().skip(list.top).take(visible);
            queue.put_first(shown.filter(|c| !known(survey, c)).collect());
        }
        if survey.complete {
            list.measured(contigs, &survey.measures);
        }
    }

    /// Keep a contig's measure. One read whole stays over an estimate.
    pub(super) fn contig_measured(
        &mut self,
        dataset: u64,
        contig: usize,
        result: seqpeeq_core::Result<Measure>,
    ) {
        let Some(doc) = self.session.dataset(dataset).and_then(Dataset::bam) else {
            return;
        };
        let survey = self.surveys.entry(dataset).or_default();
        match result {
            Ok(measure) => {
                let exact = |m: &Measure| !m.estimated;
                if !(measure.estimated && survey.measures.get(&contig).is_some_and(exact)) {
                    survey.measures.insert(contig, measure);
                    survey.failed.remove(&contig);
                }
                if survey.complete {
                    survey.sum(doc.source().contigs());
                }
            }
            Err(Error::Cancelled) => {}
            Err(e) => {
                survey.failed.insert(contig);
                self.status = e.to_string();
            }
        }
    }

    /// A survey has ended; `progress` tells it from one started since.
    pub(super) fn survey_done(&mut self, dataset: u64, progress: &Arc<Progress>) {
        let Some(survey) = self.surveys.get_mut(&dataset) else {
            return;
        };
        let ours = |running: &(Arc<SurveyQueue>, Arc<Progress>)| Arc::ptr_eq(&running.1, progress);
        if survey.running.as_ref().is_some_and(ours) {
            // Whether that was all of them is worked out next turn.
            survey.running = None;
        }
    }

    /// The contig list of the BAM on show, opened on the contig in view.
    pub(super) fn open_contig_list(&mut self) {
        let visible = ui::bam::contig_list_rows(self).max(1);
        let Some((dataset, doc, view)) = self.bam() else {
            return;
        };
        let contigs = doc.source().contigs();
        let mut list = ContigList::new(dataset.id, contigs);
        let at = list.rows(contigs).iter().position(|&c| c == view.contig);
        list.cursor = at.unwrap_or(0);
        list.top = (list.cursor + 1).saturating_sub(visible);
        self.mode = Mode::Contigs(Box::new(list));
    }
}
