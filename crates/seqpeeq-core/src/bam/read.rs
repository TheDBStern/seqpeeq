//! The alignments of a region, as the view and the coverage need them.

use std::fs::File;
use std::io;

use noodles::bam;
use noodles::core::{Position, Region as CoreRegion};
use noodles::sam::alignment::Record as _;
use noodles::sam::alignment::record::cigar::op::Kind as OpKind;
use noodles::sam::alignment::record::data::field::{Tag, Value};

use crate::bam::{BamSource, Region};
use crate::progress::Progress;
use crate::{Error, Result};

/// bwa's tags for alternative hits and the best other score.
const XA: Tag = Tag::new(b'X', b'A');
const XS: Tag = Tag::new(b'X', b'S');

/// Records read between checks for cancelling.
pub(crate) const BATCH: usize = 4096;

/// Where an alignment starts: a contig (by its place in the header), a
/// 1-based position, and its strand.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Place {
    pub contig: usize,
    pub pos: u64,
    pub reverse: bool,
}

/// Another part of a split read, from the SA tag.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Part {
    pub place: Place,
    pub cigar: String,
    pub mapq: u8,
    /// The edit distance the SA entry gives, when it gives one.
    pub nm: Option<u32>,
}

/// An alternative placement from bwa's XA tag.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Alt {
    pub place: Place,
    pub cigar: String,
    pub nm: Option<u32>,
}

/// One mapped alignment.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Read {
    pub name: String,
    pub flags: u16,
    pub contig: usize,
    /// The first and last reference positions it covers, 1-based.
    pub start: u64,
    pub end: u64,
    pub mapq: u8,
    pub cigar: Vec<(char, u32)>,
    /// The bases as stored (on the reference's strand); empty for SEQ `*`.
    pub seq: Vec<u8>,
    pub md: Option<String>,
    /// Where the mate is, when it is mapped.
    pub mate: Option<Place>,
    pub parts: Vec<Part>,
    /// The NM, AS and XS tags, when present.
    pub nm: Option<u32>,
    pub score: Option<i64>,
    pub suboptimal: Option<i64>,
    /// Alternative placements from the XA tag, on contigs this BAM names.
    pub alts: Vec<Alt>,
    /// XA entries left out: unreadable, or on a contig the header lacks.
    pub alts_skipped: usize,
}

const UNMAPPED: u16 = 0x4;
const REVERSE: u16 = 0x10;
const SECONDARY: u16 = 0x100;
const QC_FAIL: u16 = 0x200;
const DUPLICATE: u16 = 0x400;

impl Read {
    /// Whether it counts towards coverage: mapped, and not secondary,
    /// QC-failed or a duplicate (as samtools depth counts).
    pub fn counts(&self) -> bool {
        self.flags & (UNMAPPED | SECONDARY | QC_FAIL | DUPLICATE) == 0
    }

    pub fn reverse(&self) -> bool {
        self.flags & REVERSE != 0
    }

    /// The reference stretches its M, = and X operations cover, inclusive,
    /// with touching stretches joined.
    #[cfg(test)]
    pub fn blocks(&self) -> Vec<(u64, u64)> {
        blocks(self.start, &self.cigar)
    }
}

/// The inclusive reference stretches that `cigar`'s M, = and X operations
/// cover, from `start`.
pub(crate) fn blocks(start: u64, cigar: &[(char, u32)]) -> Vec<(u64, u64)> {
    let mut out: Vec<(u64, u64)> = Vec::new();
    let mut pos = start;
    for &(op, len) in cigar {
        let len = u64::from(len);
        match op {
            'M' | '=' | 'X' if len > 0 => {
                match out.last_mut() {
                    Some(last) if last.1 + 1 == pos => last.1 = pos + len - 1,
                    _ => out.push((pos, pos + len - 1)),
                }
                pos += len;
            }
            'D' | 'N' => pos += len,
            _ => {}
        }
    }
    out
}

fn op_char(kind: OpKind) -> char {
    match kind {
        OpKind::Match => 'M',
        OpKind::Insertion => 'I',
        OpKind::Deletion => 'D',
        OpKind::Skip => 'N',
        OpKind::SoftClip => 'S',
        OpKind::HardClip => 'H',
        OpKind::Pad => 'P',
        OpKind::SequenceMatch => '=',
        OpKind::SequenceMismatch => 'X',
    }
}

impl BamSource {
    /// Every record noodles' query returns for `region`, mapped or not, in
    /// file order.
    #[cfg(any(test, feature = "testing"))]
    pub(crate) fn records(&self, region: &Region, progress: &Progress) -> Result<Vec<bam::Record>> {
        let mut records = Vec::new();
        self.scan(region, progress, |record| {
            records.push(record.clone());
            Ok(true)
        })?;
        Ok(records)
    }

    /// Hand each record noodles' query returns for `region` to `each`, in
    /// file order, until `each` says to stop by returning `false`.
    pub(crate) fn scan(
        &self,
        region: &Region,
        progress: &Progress,
        mut each: impl FnMut(&bam::Record) -> io::Result<bool>,
    ) -> Result<()> {
        let failed = |cause: io::Error| Error::Io {
            path: self.path.clone(),
            cause,
        };
        if progress.is_cancelled() {
            return Err(Error::Cancelled);
        }
        // The query seeks straight to its chunks, so the header (parsed once
        // at open) is not read again: with 100,000 contigs that costs tens
        // of milliseconds per query.
        let mut reader = File::open(&self.path)
            .map(bam::io::Reader::new)
            .map_err(failed)?;
        let name = self.contigs[region.contig].name.as_bytes();
        let position = |p: u64| Position::try_from(p as usize).expect("positions count from 1");
        let core = CoreRegion::new(name, position(region.start.max(1))..=position(region.end));
        let query = reader
            .query(&self.header, &*self.index, &core)
            .map_err(failed)?;
        for (i, record) in query.records().enumerate() {
            if i % BATCH == BATCH - 1 && progress.is_cancelled() {
                return Err(Error::Cancelled);
            }
            if !each(&record.map_err(failed)?).map_err(failed)? {
                break;
            }
        }
        Ok(())
    }

    /// The mapped alignments overlapping `region`, in file order.
    #[cfg(any(test, feature = "testing"))]
    pub fn reads(&self, region: &Region, progress: &Progress) -> Result<Vec<Read>> {
        let records = self.records(region, progress)?;
        let mut reads = Vec::with_capacity(records.len());
        for record in &records {
            if record.flags().is_unmapped() {
                continue;
            }
            reads.push(self.read(record).map_err(|cause| Error::Io {
                path: self.path.clone(),
                cause,
            })?);
        }
        Ok(reads)
    }

    /// One mapped record as a [`Read`].
    pub(crate) fn read(&self, record: &bam::Record) -> io::Result<Read> {
        let flags = record.flags();
        let contig = record.reference_sequence_id().transpose()?.unwrap_or(0);
        let start = record
            .alignment_start()
            .transpose()?
            .map_or(0, |p| p.get() as u64);
        let end = record
            .alignment_end()
            .transpose()?
            .map_or(start, |p| p.get() as u64);
        let cigar = cigar_of(record)?;
        let data = record.data();
        let text = |tag: Tag| -> io::Result<Option<String>> {
            match data.get(&tag).transpose()? {
                Some(Value::String(s)) => Ok(Some(s.to_string())),
                _ => Ok(None),
            }
        };
        let mate = match (
            flags.is_segmented() && !flags.is_mate_unmapped(),
            record.mate_reference_sequence_id().transpose()?,
            record.mate_alignment_start().transpose()?,
        ) {
            (true, Some(contig), Some(pos)) => Some(Place {
                contig,
                pos: pos.get() as u64,
                reverse: flags.is_mate_reverse_complemented(),
            }),
            _ => None,
        };
        let parts = self.sa_parts(record)?;
        let int = |tag: Tag| -> io::Result<Option<i64>> {
            Ok(data.get(&tag).transpose()?.and_then(|v| v.as_int()))
        };
        let (alts, alts_skipped) = match text(XA)? {
            Some(xa) => self.parse_xa(&xa),
            None => (Vec::new(), 0),
        };
        Ok(Read {
            name: record.name().map(|n| n.to_string()).unwrap_or_default(),
            flags: flags.bits(),
            contig,
            start,
            end,
            mapq: record.mapping_quality().map_or(255, |q| q.get()),
            cigar,
            seq: record.sequence().iter().collect(),
            md: text(Tag::MISMATCHED_POSITIONS)?,
            mate,
            parts,
            nm: int(Tag::EDIT_DISTANCE)?.and_then(|n| u32::try_from(n).ok()),
            score: int(Tag::ALIGNMENT_SCORE)?,
            suboptimal: int(XS)?,
            alts,
            alts_skipped,
        })
    }

    /// The placements an XA tag lists, and how many entries were left out.
    fn parse_xa(&self, xa: &str) -> (Vec<Alt>, usize) {
        let mut alts = Vec::new();
        let mut skipped = 0;
        for entry in xa.split(';').filter(|e| !e.is_empty()) {
            let alt = (|| {
                let [name, pos, cigar, nm, ..] = entry.split(',').collect::<Vec<_>>()[..] else {
                    return None;
                };
                let reverse = match pos.chars().next()? {
                    '+' => false,
                    '-' => true,
                    _ => return None,
                };
                let pos: u64 = pos[1..].parse().ok().filter(|&p| p > 0)?;
                crate::bam::parse_cigar(cigar)?;
                let contig = self
                    .header
                    .reference_sequences()
                    .get_index_of(name.as_bytes())?;
                Some(Alt {
                    place: Place {
                        contig,
                        pos,
                        reverse,
                    },
                    cigar: cigar.to_string(),
                    nm: Some(nm.parse().ok()?),
                })
            })();
            match alt {
                Some(alt) => alts.push(alt),
                None => skipped += 1,
            }
        }
        (alts, skipped)
    }

    /// The other parts of a split read, from its SA tag, leaving out any on
    /// a contig this BAM's header does not name.
    pub(crate) fn sa_parts(&self, record: &bam::Record) -> io::Result<Vec<Part>> {
        let data = record.data();
        match data.get(&Tag::OTHER_ALIGNMENTS).transpose()? {
            Some(Value::String(sa)) => Ok(self.parse_sa(&sa.to_string())),
            _ => Ok(Vec::new()),
        }
    }

    /// The parts an SA tag lists, leaving out any on a contig this BAM's
    /// header does not name.
    fn parse_sa(&self, sa: &str) -> Vec<Part> {
        sa.split(';')
            .filter(|entry| !entry.is_empty())
            .filter_map(|entry| {
                let fields: Vec<&str> = entry.split(',').collect();
                let [name, pos, strand, cigar, mapq, ..] = fields.as_slice() else {
                    return None;
                };
                let contig = self
                    .header
                    .reference_sequences()
                    .get_index_of(name.as_bytes())?;
                Some(Part {
                    place: Place {
                        contig,
                        pos: pos.parse().ok()?,
                        reverse: *strand == "-",
                    },
                    cigar: (*cigar).to_string(),
                    mapq: mapq.parse().ok()?,
                    nm: fields.get(5).and_then(|n| n.parse().ok()),
                })
            })
            .collect()
    }
}

/// The inclusive reference stretches a read spans, for covered and empty
/// stretches: its M, = and X operations and the deletions between them,
/// which do not end a stretch (long reads have one every few dozen bases).
/// An N (an intron) still does.
pub(crate) fn spans(start: u64, cigar: &[(char, u32)]) -> Vec<(u64, u64)> {
    let mut out: Vec<(u64, u64)> = Vec::new();
    let mut pos = start;
    // Whether the next aligned base continues the last stretch.
    let mut open = false;
    for &(op, len) in cigar {
        let len = u64::from(len);
        match op {
            'M' | '=' | 'X' if len > 0 => {
                match out.last_mut() {
                    Some(last) if open => last.1 = pos + len - 1,
                    _ => out.push((pos, pos + len - 1)),
                }
                pos += len;
                open = true;
            }
            'D' => pos += len,
            'N' => {
                pos += len;
                open = false;
            }
            _ => {}
        }
    }
    out
}

/// A CIGAR as (operation, length) pairs.
pub(crate) type Cigar = Vec<(char, u32)>;

/// A record that counts towards coverage: its start and CIGAR; `None` for
/// one that does not.
pub(crate) fn counted(record: &bam::Record) -> io::Result<Option<(u64, Cigar)>> {
    let flags = record.flags().bits();
    if flags & (UNMAPPED | SECONDARY | QC_FAIL | DUPLICATE) != 0 {
        return Ok(None);
    }
    let Some(start) = record.alignment_start().transpose()? else {
        return Ok(None);
    };
    Ok(Some((start.get() as u64, cigar_of(record)?)))
}

/// A record's CIGAR as (operation, length) pairs.
pub(crate) fn cigar_of(record: &bam::Record) -> io::Result<Vec<(char, u32)>> {
    record
        .cigar()
        .iter()
        .map(|op| op.map(|op| (op_char(op.kind()), op.len() as u32)))
        .collect()
}
