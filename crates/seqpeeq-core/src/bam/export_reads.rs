//! `bam export-reads`: a region's reads (or some of them, by name) to a new
//! BAM, FASTA or FASTQ, with their mates and split parts if asked, or the
//! pairs among them to two files.

use std::collections::{HashMap, HashSet};
use std::io::{self, Write};
use std::path::{Path, PathBuf};

use noodles::bam;

use crate::bam::export::{refuse_taken, with_suffix, write_bam};
use crate::bam::gather::Sought;
use crate::bam::index::file_name;
use crate::bam::read::cigar_of;
use crate::bam::{BamSource, Region, parse_region};
use crate::msa::{Applied, count};
use crate::progress::Progress;
use crate::tree::full_path;
use crate::write::create_text;
use crate::{Error, Result};

const PAIRED: u16 = 0x1;
const UNMAPPED: u16 = 0x4;
const REVERSE: u16 = 0x10;
const FIRST: u16 = 0x40;
const LAST: u16 = 0x80;
const SECONDARY: u16 = 0x100;
const SUPPLEMENTARY: u16 = 0x800;

/// Records written between checks for cancelling.
const BATCH: usize = 4096;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Format {
    Bam,
    Fasta,
    Fastq,
}

/// The output format, from `out`'s name.
fn format_of(out: &Path) -> Result<Format> {
    let name = file_name(out).to_ascii_lowercase();
    let name = name.strip_suffix(".gz").unwrap_or(&name);
    let ext = name.rsplit_once('.').map(|(_, ext)| ext);
    match ext {
        Some("bam") => Ok(Format::Bam),
        Some("fa" | "fasta" | "fna") => Ok(Format::Fasta),
        Some("fq" | "fastq") => Ok(Format::Fastq),
        _ => Err(Error::Invalid(
            "--out must end in .bam, .fa, .fasta, .fna, .fq or .fastq (or those with .gz)"
                .to_string(),
        )),
    }
}

/// The names in a names file, one per line; blank lines are skipped.
fn read_names(file: &Path) -> Result<Vec<String>> {
    let text = std::fs::read_to_string(file).map_err(|cause| Error::Io {
        path: file.to_path_buf(),
        cause,
    })?;
    let names: Vec<String> = text
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty())
        .map(str::to_string)
        .collect();
    if names.is_empty() {
        return Err(Error::Invalid(format!(
            "{} names no reads",
            file_name(file)
        )));
    }
    Ok(names)
}

/// The arguments of `bam export-reads`, as the command gives them.
pub(crate) struct ReadsArgs<'a> {
    pub region: Option<&'a str>,
    pub everywhere: bool,
    pub names: &'a [String],
    pub names_file: Option<&'a Path>,
    pub out: &'a Path,
    /// Where R2 goes, for pairs in two files.
    pub out2: Option<&'a Path>,
    pub with_mates: bool,
    pub clip: bool,
}

/// `bam export-reads`, checked and ready to write.
pub(crate) struct ReadsExport {
    source: BamSource,
    /// `None` with `--everywhere`: the whole file is read.
    region: Option<Region>,
    cut: Option<String>,
    /// Only these names; `None` for every read.
    names: Option<Vec<String>>,
    out: PathBuf,
    /// With this, `out` gets each pair's R1 and this its R2.
    out2: Option<PathBuf>,
    format: Format,
    with_mates: bool,
    clip: bool,
}

/// What is said after the count of reads written.
#[derive(Default)]
struct Tally {
    written: usize,
    no_mate: usize,
    unclear: usize,
    secondary: usize,
    from_part: usize,
    not_found: usize,
    no_base: usize,
}

/// A read's identity: its name and which segment of a pair it is (0 when
/// it is not paired).
type Key = (Vec<u8>, u8);

pub(crate) fn name_bytes(record: &bam::Record) -> &[u8] {
    record.name().map_or(&[], |name| name.as_ref())
}

pub(crate) fn name_of(record: &bam::Record) -> Vec<u8> {
    name_bytes(record).to_vec()
}

pub(crate) fn segment(flags: u16) -> u8 {
    if flags & PAIRED == 0 {
        0
    } else if flags & FIRST != 0 {
        1
    } else if flags & LAST != 0 {
        2
    } else {
        0
    }
}

fn key_of(record: &bam::Record) -> Key {
    (name_of(record), segment(record.flags().bits()))
}

pub(crate) fn start_of(record: &bam::Record) -> io::Result<Option<u64>> {
    Ok(record
        .alignment_start()
        .transpose()?
        .map(|p| p.get() as u64))
}

/// Where a record is placed, if it is.
fn place_of(record: &bam::Record) -> Option<(usize, u64)> {
    let contig = record.reference_sequence_id().transpose().ok()??;
    Some((contig, start_of(record).ok()??))
}

/// Where a record says its mate is placed.
fn mate_place_of(record: &bam::Record) -> Option<(usize, u64)> {
    let contig = record.mate_reference_sequence_id().transpose().ok()??;
    let pos = record.mate_alignment_start().transpose().ok()??;
    Some((contig, pos.get() as u64))
}

/// What tells one record from another.
fn identity(record: &bam::Record) -> (Vec<u8>, u16, Option<(usize, u64)>) {
    (name_of(record), record.flags().bits(), place_of(record))
}

fn write_error(path: &Path, cause: io::Error) -> Error {
    Error::Io {
        path: path.to_path_buf(),
        cause,
    }
}

fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'a' => b't',
        b'c' => b'g',
        b'g' => b'c',
        b't' => b'a',
        other => other,
    }
}

/// A record's bases and FASTQ qualities as stored (on the reference's
/// strand); missing qualities are `!`.
fn bases_and_qualities(record: &bam::Record) -> (Vec<u8>, Vec<u8>) {
    let bases: Vec<u8> = record.sequence().iter().collect();
    let scores = record.quality_scores();
    let qualities = if scores.len() == bases.len() {
        scores.iter().map(|q| q.min(93) + 33).collect()
    } else {
        vec![b'!'; bases.len()]
    };
    (bases, qualities)
}

/// The read indices of the bases aligned inside `start..=end` (M, = and X,
/// plus insertions between two such bases), and the reference span they
/// cover there; `None` when no base is inside.
fn clipped(
    record: &bam::Record,
    start: u64,
    end: u64,
) -> io::Result<Option<(Vec<usize>, u64, u64)>> {
    let Some(mut pos) = start_of(record)? else {
        return Ok(None);
    };
    let mut read = 0usize;
    let mut kept = Vec::new();
    let mut span: Option<(u64, u64)> = None;
    let mut last_inside = false;
    let mut pending: Option<std::ops::Range<usize>> = None;
    for (op, len) in cigar_of(record)? {
        let len = len as usize;
        match op {
            'M' | '=' | 'X' => {
                for _ in 0..len {
                    let inside = (start..=end).contains(&pos);
                    if let Some(insertion) = pending.take()
                        && inside
                        && last_inside
                    {
                        kept.extend(insertion);
                    }
                    if inside {
                        kept.push(read);
                        span = Some(span.map_or((pos, pos), |(a, _)| (a, pos)));
                    }
                    last_inside = inside;
                    pos += 1;
                    read += 1;
                }
            }
            'I' => {
                pending = last_inside.then_some(read..read + len);
                read += len;
            }
            'S' => {
                pending = None;
                read += len;
            }
            'D' | 'N' => pos += len as u64,
            _ => {}
        }
    }
    Ok(span.map(|(a, b)| (kept, a, b)))
}

impl ReadsExport {
    pub(crate) fn plan(source: &BamSource, args: ReadsArgs) -> Result<ReadsExport> {
        let format = format_of(args.out)?;
        if args.clip && format == Format::Bam {
            return Err(Error::Invalid(
                "--clip is for FASTA or FASTQ output".to_string(),
            ));
        }
        if args.clip && args.with_mates {
            return Err(Error::Invalid(
                "--clip keeps only the bases inside the region, so it cannot take --with-mates"
                    .to_string(),
            ));
        }
        if let Some(out2) = args.out2 {
            let other = format_of(out2).map_err(|_| {
                Error::Invalid(
                    "--out2 must end in .fa, .fasta, .fna, .fq or .fastq (or those with .gz)"
                        .to_string(),
                )
            })?;
            if format == Format::Bam || other == Format::Bam {
                return Err(Error::Invalid(
                    "--out2 is for FASTA or FASTQ output".to_string(),
                ));
            }
            if format != other {
                return Err(Error::Invalid(
                    "--out and --out2 must both be FASTA or both be FASTQ".to_string(),
                ));
            }
            if args.clip {
                return Err(Error::Invalid(
                    "--clip keeps only the bases inside the region, so it cannot take --out2"
                        .to_string(),
                ));
            }
            if std::path::absolute(args.out).ok() == std::path::absolute(out2).ok() {
                return Err(Error::Invalid(
                    "--out and --out2 need two different files".to_string(),
                ));
            }
        }
        let names = match args.names_file {
            Some(file) => Some(read_names(file)?),
            None if args.names.is_empty() => None,
            None => Some(args.names.to_vec()),
        };
        if args.everywhere {
            if names.is_none() {
                return Err(Error::Invalid(
                    "--everywhere needs --name or --names-file".to_string(),
                ));
            }
            if args.with_mates {
                return Err(Error::Invalid(
                    "--everywhere already writes every record of the names, so it cannot take --with-mates"
                        .to_string(),
                ));
            }
            if args.clip {
                return Err(Error::Invalid(
                    "--everywhere reads no region, so it cannot take --clip".to_string(),
                ));
            }
        }
        let (region, cut) = match args.region {
            Some(text) if !args.everywhere => {
                let (region, cut) = parse_region(text, source.contigs(), &source.file_name())?;
                (Some(region), cut)
            }
            _ => (None, None),
        };
        refuse_taken(args.out)?;
        if let Some(out2) = args.out2 {
            refuse_taken(out2)?;
        }
        if format == Format::Bam {
            refuse_taken(&with_suffix(args.out, ".bai"))?;
            refuse_taken(&with_suffix(args.out, ".csi"))?;
        }
        Ok(ReadsExport {
            source: source.clone(),
            region,
            cut,
            names,
            out: args.out.to_path_buf(),
            out2: args.out2.map(Path::to_path_buf),
            format,
            with_mates: args.with_mates,
            clip: args.clip,
        })
    }

    /// Hand each record of the region, or of the whole file with
    /// `--everywhere`, to `each`, until it says to stop.
    fn walk(
        &self,
        progress: &Progress,
        each: impl FnMut(&bam::Record) -> io::Result<bool>,
    ) -> Result<()> {
        match &self.region {
            Some(region) => self.source.scan(region, progress, each),
            None => self.source.each_record(progress, each),
        }
    }

    pub(crate) fn out(&self) -> &Path {
        &self.out
    }

    pub(crate) fn run(&self, progress: &Progress) -> Result<Applied> {
        let wanted: Option<HashSet<&[u8]>> = self
            .names
            .as_ref()
            .map(|names| names.iter().map(|n| n.as_bytes()).collect());
        let mut matched: HashSet<Vec<u8>> = HashSet::new();
        let mut tally = Tally::default();
        // Is this record one of the selection? Named if names were given,
        // and mapped unless the whole file is read for the names.
        let everywhere = self.region.is_none();
        let mut select = |record: &bam::Record| -> bool {
            if record.flags().bits() & UNMAPPED != 0 && !everywhere {
                return false;
            }
            match &wanted {
                None => true,
                Some(wanted) => {
                    let name = name_of(record);
                    let hit = wanted.contains(name.as_slice());
                    if hit {
                        matched.insert(name);
                    }
                    hit
                }
            }
        };

        let mut applied = if self.with_mates || self.out2.is_some() {
            let mut selected = Vec::new();
            self.walk(progress, |record| {
                if select(record) {
                    selected.push(record.clone());
                }
                Ok(true)
            })?;
            // The whole file's records of the names hold their mates too.
            let added = if everywhere {
                Vec::new()
            } else {
                self.mates_and_parts(&selected, &mut tally, progress)?
            };
            match (&self.out2, self.format) {
                (Some(out2), _) => {
                    self.write_pairs(out2, &selected, &added, &mut tally, progress)?
                }
                (None, Format::Bam) => {
                    let mut all: Vec<&bam::Record> = selected.iter().chain(&added).collect();
                    let mut seen = HashSet::new();
                    let mut unique = Vec::with_capacity(all.len());
                    for record in all.drain(..) {
                        if seen.insert(identity(record)) {
                            unique.push(record);
                        }
                    }
                    // Placed records by contig and position; any others last.
                    unique.sort_by_key(|record| {
                        let contig = record.reference_sequence_id().transpose().ok().flatten();
                        (contig.is_none(), contig, start_of(record).ok().flatten())
                    });
                    write_bam(&self.source, &self.out, progress, |put| {
                        for (i, record) in unique.iter().enumerate() {
                            if i % BATCH == BATCH - 1 && progress.is_cancelled() {
                                return Err(Error::Cancelled);
                            }
                            put(record).map_err(|cause| write_error(&self.out, cause))?;
                        }
                        Ok(())
                    })?
                }
                (None, Format::Fasta | Format::Fastq) => {
                    let all = selected.iter().chain(&added);
                    self.write_records(&self.out, all, &mut tally, progress)?
                }
            }
        } else {
            match self.format {
                Format::Bam => write_bam(&self.source, &self.out, progress, |put| {
                    self.walk(progress, |record| {
                        if select(record) {
                            put(record)?;
                        }
                        Ok(true)
                    })
                })?,
                Format::Fasta | Format::Fastq => {
                    self.write_text(&self.out, &mut tally, progress, |emit| {
                        // Reading stops at the first failure to write, which is
                        // kept whole.
                        let mut failed = None;
                        self.walk(progress, |record| {
                            if !select(record) {
                                return Ok(true);
                            }
                            match emit(record) {
                                Ok(()) => Ok(true),
                                Err(error) => {
                                    failed = Some(error);
                                    Ok(false)
                                }
                            }
                        })?;
                        failed.map_or(Ok(()), Err)
                    })?
                }
            }
        };
        if progress.is_cancelled() {
            for path in &applied.created {
                let _ = std::fs::remove_file(path);
            }
            return Err(Error::Cancelled);
        }
        let mut extra = String::new();
        if let Some(names) = &self.names {
            let distinct: HashSet<&str> = names.iter().map(String::as_str).collect();
            let missing = distinct
                .iter()
                .filter(|n| !matched.contains(n.as_bytes()))
                .count();
            if missing > 0 {
                let had = if missing == 1 {
                    "name had"
                } else {
                    "names had"
                };
                extra.push_str(&format!("; {missing} {had} no read in the region"));
            }
        }
        if tally.no_mate > 0 {
            extra.push_str(&format!(
                "; left out {} with no mate",
                count(tally.no_mate, "read")
            ));
        }
        if tally.unclear > 0 {
            extra.push_str(&format!(
                "; left out {} with repeated names and unclear mates",
                count(tally.unclear, "read")
            ));
        }
        if tally.secondary > 0 {
            extra.push_str(&format!(
                "; left out {}",
                count(tally.secondary, "secondary alignment")
            ));
        }
        if tally.from_part > 0 {
            extra.push_str(&format!(
                "; {} written from a split part (no primary found)",
                count(tally.from_part, "read")
            ));
        }
        if tally.not_found > 0 {
            let what = if tally.not_found == 1 {
                "mate or part"
            } else {
                "mates or parts"
            };
            extra.push_str(&format!("; {} {what} not found", tally.not_found));
        }
        if tally.no_base > 0 {
            let had = if tally.no_base == 1 {
                "read had"
            } else {
                "reads had"
            };
            extra.push_str(&format!("; {} {had} no base in the region", tally.no_base));
        }
        if let Some(cut) = &self.cut {
            extra.push_str(&format!("; {cut}"));
        }
        applied.message.push_str(&extra);
        Ok(applied)
    }

    fn read_error(&self, cause: io::Error) -> Error {
        Error::Io {
            path: self.source.path().to_path_buf(),
            cause,
        }
    }

    /// Each selected record's mate and the other parts of its read, in the
    /// order looked for, and only those not among the selected records. For
    /// pairs in two files, only the primary records.
    fn mates_and_parts(
        &self,
        selected: &[bam::Record],
        tally: &mut Tally,
        progress: &Progress,
    ) -> Result<Vec<bam::Record>> {
        let pairs = self.out2.is_some();
        let mut in_hand: HashMap<(usize, u64, &[u8]), Vec<&bam::Record>> = HashMap::new();
        for record in selected {
            if let Some((contig, pos)) = place_of(record) {
                let key = (contig, pos, name_bytes(record));
                in_hand.entry(key).or_default().push(record);
            }
        }
        let mut sought: Vec<Sought> = Vec::new();
        let mut asked: HashSet<Sought> = HashSet::new();
        let mut look = |want: Sought| {
            let here = in_hand.get(&(want.contig, want.pos, want.name.as_slice()));
            let have = here.is_some_and(|records| records.iter().any(|r| want.is_surely(r)));
            if !have && asked.insert(want.clone()) {
                sought.push(want);
            }
        };
        for record in selected {
            let flags = record.flags().bits();
            if flags & SECONDARY != 0 {
                continue;
            }
            let seg = segment(flags);
            let mate_contig = record
                .mate_reference_sequence_id()
                .transpose()
                .map_err(|e| self.read_error(e))?;
            let mate_pos = record
                .mate_alignment_start()
                .transpose()
                .map_err(|e| self.read_error(e))?;
            if flags & PAIRED != 0
                && let (Some(contig), Some(pos)) = (mate_contig, mate_pos)
            {
                // A mate flagged unmapped but placed beside its pair is
                // still found and written.
                look(Sought {
                    contig,
                    pos: pos.get() as u64,
                    name: name_of(record),
                    segment: if seg == 1 { 2 } else { 1 },
                    primary: true,
                });
            }
            if pairs && flags & SUPPLEMENTARY == 0 {
                continue;
            }
            let parts = self
                .source
                .sa_parts(record)
                .map_err(|e| self.read_error(e))?;
            // A part's SA tag gives the primary record first.
            for part in parts.iter().take(if pairs { 1 } else { usize::MAX }) {
                look(Sought {
                    contig: part.place.contig,
                    pos: part.place.pos,
                    name: name_of(record),
                    segment: seg,
                    primary: pairs,
                });
            }
        }
        let mut added = Vec::new();
        // A secondary alignment in hand is looked past, and may be found again.
        let mut seen: HashSet<_> = selected
            .iter()
            .filter(|r| r.flags().bits() & SECONDARY != 0)
            .map(identity)
            .collect();
        for record in self.source.find_all(&sought, progress)? {
            match record {
                Some(record) if seen.insert(identity(&record)) => added.push(record),
                Some(_) => {}
                None => tally.not_found += 1,
            }
        }
        Ok(added)
    }

    /// Write the pairs among the `selected` records and their mates, R1 to
    /// `self.out` and R2 to `out2`, in the order the selection meets them.
    /// If the second file cannot be written the first is removed again.
    fn write_pairs(
        &self,
        out2: &Path,
        selected: &[bam::Record],
        added: &[bam::Record],
        tally: &mut Tally,
        progress: &Progress,
    ) -> Result<Applied> {
        // A mate that was not found is told as a read with no mate.
        tally.not_found = 0;
        let is = |record: &bam::Record, flag: u16| record.flags().bits() & flag != 0;
        let secondary = selected.iter().filter(|r| is(r, SECONDARY)).count();
        tally.secondary += secondary;
        // Each name's records by segment: the primary ones, or a part where
        // that is all there is.
        let mut reads: HashMap<&[u8], [Vec<&bam::Record>; 3]> = HashMap::new();
        for part in [false, true] {
            for record in selected.iter().chain(added) {
                if is(record, SECONDARY) || is(record, SUPPLEMENTARY) != part {
                    continue;
                }
                let read = &mut reads.entry(name_bytes(record)).or_default()
                    [usize::from(segment(record.flags().bits()))];
                if !part || read.is_empty() {
                    read.push(record);
                }
            }
        }
        let (mut firsts, mut seconds) = (Vec::new(), Vec::new());
        for record in selected {
            // Each name once, where it is first met.
            let Some([unpaired, ones, twos]) = reads.remove(name_bytes(record)) else {
                continue;
            };
            tally.no_mate += unpaired.len();
            if let ([one], [two]) = (ones.as_slice(), twos.as_slice()) {
                firsts.push(*one);
                seconds.push(*two);
                continue;
            }
            // More than one pair has the name: mates say where each other is.
            let mut waiting: HashMap<_, Vec<&bam::Record>> = HashMap::new();
            for two in twos.iter().rev() {
                if let Some(ends) = place_of(two).zip(mate_place_of(two)) {
                    waiting.entry(ends).or_default().push(two);
                }
            }
            let before = firsts.len();
            for one in &ones {
                let ends = mate_place_of(one).zip(place_of(one));
                let mates = ends.and_then(|ends| waiting.get_mut(&ends));
                if let Some(two) = mates.and_then(Vec::pop) {
                    firsts.push(*one);
                    seconds.push(two);
                }
            }
            let matched = firsts.len() - before;
            let left = [ones.len() - matched, twos.len() - matched];
            if left.contains(&0) {
                tally.no_mate += left[0] + left[1];
            } else {
                tally.unclear += left[0] + left[1];
            }
        }
        let one = self.write_records(&self.out, firsts.iter().copied(), tally, progress)?;
        let two = self
            .write_records(out2, seconds.iter().copied(), tally, progress)
            .inspect_err(|_| {
                let _ = std::fs::remove_file(&self.out);
            })?;
        Ok(Applied {
            message: format!(
                "wrote {} to {} and {}",
                count(firsts.len(), "pair"),
                file_name(&self.out),
                file_name(out2)
            ),
            note: one.note.zip(two.note).map(|(a, b)| format!("{a}; {b}")),
            created: [one.created, two.created].concat(),
        })
    }

    /// Write `records` to a FASTA or FASTQ.
    fn write_records<'r>(
        &self,
        out: &Path,
        records: impl Iterator<Item = &'r bam::Record>,
        tally: &mut Tally,
        progress: &Progress,
    ) -> Result<Applied> {
        self.write_text(out, tally, progress, |emit| {
            for (i, record) in records.enumerate() {
                if i % BATCH == BATCH - 1 && progress.is_cancelled() {
                    return Err(Error::Cancelled);
                }
                emit(record)?;
            }
            Ok(())
        })
    }

    /// Write a FASTA or FASTQ, `fill` handing each record to `emit`.
    fn write_text(
        &self,
        out: &Path,
        tally: &mut Tally,
        progress: &Progress,
        fill: impl FnOnce(&mut dyn FnMut(&bam::Record) -> Result<()>) -> Result<()>,
    ) -> Result<Applied> {
        let mut seen: HashSet<Key> = HashSet::new();
        let mut failure: Option<Error> = None;
        let size = create_text(out, |w| {
            let filled = fill(&mut |record| self.emit(w, out, record, &mut seen, tally, progress));
            if let Err(error) = filled {
                failure = Some(error);
                return Err(io::Error::other("export-reads failed"));
            }
            Ok(())
        });
        let size = match (size, failure) {
            (_, Some(error)) => return Err(error),
            (result, None) => result?,
        };
        Ok(Applied {
            message: format!(
                "wrote {} to {}",
                count(tally.written, "read"),
                file_name(out)
            ),
            note: Some(format!("output {} size={size}", full_path(out).display())),
            created: vec![out.to_path_buf()],
        })
    }

    /// Write one read for `record`, unless it is secondary or its read was
    /// written already.
    fn emit(
        &self,
        w: &mut dyn Write,
        out: &Path,
        record: &bam::Record,
        seen: &mut HashSet<Key>,
        tally: &mut Tally,
        progress: &Progress,
    ) -> Result<()> {
        let flags = record.flags().bits();
        if flags & SECONDARY != 0 {
            tally.secondary += 1;
            return Ok(());
        }
        let key = key_of(record);
        // Pairs are already told apart, and may share a name.
        if !seen.insert(key.clone()) && self.out2.is_none() {
            return Ok(());
        }
        let mut label = String::from_utf8_lossy(&key.0).into_owned();
        // In two files, a pair's reads have the same name.
        if key.1 > 0 && self.out2.is_none() {
            label.push_str(&format!("/{}", key.1));
        }
        let (bases, qualities) = if self.clip {
            let (bases, qualities) = bases_and_qualities(record);
            // --clip is refused with --everywhere, so a region is there.
            let region = self.region.expect("--clip reads a region");
            let inside =
                clipped(record, region.start, region.end).map_err(|e| self.read_error(e))?;
            let Some((kept, a, b)) = inside else {
                tally.no_base += 1;
                return Ok(());
            };
            label.push_str(&format!(":{a}-{b}"));
            let pick = |from: &[u8]| kept.iter().filter_map(|&i| from.get(i).copied()).collect();
            (pick(&bases), pick(&qualities))
        } else {
            let primary = if flags & SUPPLEMENTARY != 0 {
                self.primary_of(record, &key, progress)?
            } else {
                None
            };
            if flags & SUPPLEMENTARY != 0 && primary.is_none() {
                tally.from_part += 1;
            }
            let from = primary.as_ref().unwrap_or(record);
            let (mut bases, mut qualities) = bases_and_qualities(from);
            if from.flags().bits() & REVERSE != 0 {
                bases.reverse();
                bases.iter_mut().for_each(|b| *b = complement(*b));
                qualities.reverse();
            }
            (bases, qualities)
        };
        let written = if self.format == Format::Fastq {
            w.write_all(b"@")
                .and_then(|()| w.write_all(label.as_bytes()))
                .and_then(|()| w.write_all(b"\n"))
                .and_then(|()| w.write_all(&bases))
                .and_then(|()| w.write_all(b"\n+\n"))
                .and_then(|()| w.write_all(&qualities))
                .and_then(|()| w.write_all(b"\n"))
        } else {
            w.write_all(b">")
                .and_then(|()| w.write_all(label.as_bytes()))
                .and_then(|()| w.write_all(b"\n"))
                .and_then(|()| w.write_all(&bases))
                .and_then(|()| w.write_all(b"\n"))
        };
        written.map_err(|cause| write_error(out, cause))?;
        tally.written += 1;
        Ok(())
    }

    /// The primary record of a supplementary one, at its SA tag's first
    /// entry.
    fn primary_of(
        &self,
        record: &bam::Record,
        key: &Key,
        progress: &Progress,
    ) -> Result<Option<bam::Record>> {
        let parts = self
            .source
            .sa_parts(record)
            .map_err(|e| self.read_error(e))?;
        let Some(first) = parts.first() else {
            return Ok(None);
        };
        self.source
            .record_at(first.place.contig, first.place.pos, progress, |r| {
                r.flags().bits() & (SECONDARY | SUPPLEMENTARY) == 0 && &key_of(r) == key
            })
    }
}
