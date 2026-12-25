//! Core of seqpeeq: the command language, session log and replay.
//!
//! This crate has no terminal dependencies. Interfaces build [`Command`]s and
//! hand them to a session; they never change data directly.

pub mod annot;
pub mod bam;
pub mod command;
#[cfg(any(test, feature = "testing"))]
pub mod demo;
pub mod error;
mod gzip;
pub mod log;
pub mod msa;
mod pair;
pub mod progress;
pub mod ranges;
pub mod replay;
pub mod session;
pub mod tree;
mod write;

pub use command::bam::BamCmd;
pub use command::help::{HelpPage, help_request};
pub use command::msa::{MsaCmd, RowSel, SortKey};
pub use command::tree::{NodeSel, TreeCmd};
pub use command::{Command, Kind};
pub use error::{Error, Result};
pub use log::SessionLog;
pub use msa::{
    Alignment, Alphabet, Comparison, Conservation, Differs, Mark, NameMatch, RowCount,
    SUMMARY_BYTES, Shades, Shift, Site, SiteFacts, SiteKind, Summary, Tally, Target, View,
    sequence_id, short_name, summary_block,
};
pub use progress::Progress;
pub use ranges::Ranges;
pub use replay::{ReplayReport, replay};
pub use session::{
    Content, Dataset, Finished, Job, LinkSummary, Outcome, Session, Started, check_input,
};
pub use tree::{Collapsed, Distances, NodeId, Parsed, Tree, TreeDoc, TreeFacts, length_text};
