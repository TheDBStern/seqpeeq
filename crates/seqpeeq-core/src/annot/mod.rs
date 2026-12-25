//! Gene annotations (GFF3, GTF, BED) attached to a BAM: genes and their
//! transcripts, found by position or name, and their coding sequences
//! read codon by codon.

mod bed;
mod build;
mod codon;
mod gff;

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::bam::{Contig, grouped};
use crate::progress::Progress;
use crate::{Error, Result};

pub(crate) use bed::bed_line;
use build::Builder;
pub use codon::{Codon, GeneticCode, Place, amino, amino_in, codons, effect, place};
pub(crate) use gff::{gff3_line, gtf_line};

/// A transcript: its exons and coding sequence, 1-based inclusive spans
/// sorted from the lowest.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Transcript {
    pub id: String,
    pub name: String,
    pub start: u64,
    pub end: u64,
    pub strand: Strand,
    pub exons: Vec<(u64, u64)>,
    pub cds: Vec<(u64, u64)>,
    /// Bases before the first codon at the coding sequence's 5' end;
    /// `None` when not known or there is no coding sequence.
    pub phase: Option<u8>,
    pub biotype: Option<String>,
    /// Tagged MANE Select.
    pub mane: bool,
    /// Tagged Ensembl canonical.
    pub canonical: bool,
    /// The genetic code it is read in; `None` when seqpeeq does not know
    /// it (a table it lacks, or a mitochondrion naming none), so that no
    /// amino acid is drawn rather than a wrong one.
    pub code: Option<GeneticCode>,
}

impl Transcript {
    /// Bases in the coding sequence.
    pub fn cds_length(&self) -> u64 {
        self.cds.iter().map(|(s, e)| e - s + 1).sum()
    }

    /// Bases in the exons.
    pub fn exon_length(&self) -> u64 {
        self.exons.iter().map(|(s, e)| e - s + 1).sum()
    }
}

/// A gene on one of the BAM's contigs, with its transcripts.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Gene {
    pub id: String,
    pub name: String,
    /// The contig's place among the BAM's.
    pub contig: usize,
    pub start: u64,
    pub end: u64,
    pub strand: Strand,
    pub biotype: Option<String>,
    pub transcripts: Vec<Transcript>,
    /// The transcript shown for the gene.
    pub main: usize,
}

/// The genes of an annotation file on a BAM's contigs, found by position
/// or name.
#[derive(Debug)]
pub struct Annotations {
    path: PathBuf,
    /// Sorted by contig, then start.
    genes: Vec<Gene>,
    /// Each BAM contig's genes, as a range of `genes`.
    by_contig: Vec<Range<usize>>,
    /// Each BAM contig's longest gene, in bases.
    longest: Vec<u64>,
    /// Lowercase names and ids, of genes and transcripts, to genes.
    names: HashMap<String, Vec<usize>>,
    /// Distinct gene names, sorted case-insensitively.
    sorted_names: Vec<(String, String)>,
    /// The names of the BAM's contigs, which `Gene::contig` counts in.
    contig_names: Vec<String>,
    notes: Vec<String>,
}

/// A reader that counts what is read from it towards `progress`.
struct Counted<'a, R> {
    inner: R,
    progress: &'a Progress,
}

impl<R: Read> Read for Counted<'_, R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.progress.add(n as u64);
        Ok(n)
    }
}

/// Whether a line holds a feature rather than a comment or a header.
fn is_data(line: &str) -> bool {
    let line = line.trim();
    !(line.is_empty()
        || line.starts_with('#')
        || line.starts_with("track")
        || line.starts_with("browser"))
}

impl Annotations {
    /// Index `genes`, sorted by contig then start, on a BAM of `contigs`
    /// contigs.
    fn indexed(
        path: &Path,
        genes: Vec<Gene>,
        contig_names: Vec<String>,
        notes: Vec<String>,
    ) -> Annotations {
        let contigs = contig_names.len();
        let mut by_contig = vec![0..0; contigs];
        let mut longest = vec![0u64; contigs];
        let mut names: HashMap<String, Vec<usize>> = HashMap::new();
        let mut sorted_names: Vec<(String, String)> = Vec::new();
        for (i, g) in genes.iter().enumerate() {
            let range = &mut by_contig[g.contig];
            if range.start == range.end {
                *range = i..i + 1;
            } else {
                range.end = i + 1;
            }
            longest[g.contig] = longest[g.contig].max(g.end - g.start + 1);
            // Names and ids, and ids past a `gene:` or `transcript:`.
            let mut keys: Vec<String> = Vec::new();
            let mut add = |text: &str| {
                let lower = text.to_lowercase();
                if let Some((_, after)) = lower.rsplit_once(':') {
                    keys.push(after.to_string());
                }
                keys.push(lower);
            };
            add(&g.name);
            add(&g.id);
            for t in &g.transcripts {
                add(&t.name);
                add(&t.id);
            }
            keys.sort_unstable();
            keys.dedup();
            for key in keys {
                names.entry(key).or_default().push(i);
            }
            sorted_names.push((g.name.to_lowercase(), g.name.clone()));
        }
        sorted_names.sort_unstable();
        sorted_names.dedup_by(|a, b| a.0 == b.0);
        Annotations {
            path: path.to_path_buf(),
            genes,
            by_contig,
            longest,
            names,
            sorted_names,
            contig_names,
            notes,
        }
    }

    /// These annotations for a BAM of `contigs`: the same, or, for a BAM
    /// with the same contigs in another order (a stack allows it), a copy
    /// with each gene on its contig there. `None` when a contig of these
    /// is not among `contigs`.
    pub(crate) fn on_contigs(self: &Arc<Self>, contigs: &[Contig]) -> Option<Arc<Annotations>> {
        let same = contigs.len() == self.contig_names.len()
            && contigs
                .iter()
                .zip(&self.contig_names)
                .all(|(c, n)| &c.name == n);
        if same {
            return Some(Arc::clone(self));
        }
        let index: HashMap<&str, usize> = contigs
            .iter()
            .enumerate()
            .map(|(i, c)| (c.name.as_str(), i))
            .collect();
        let to: Vec<Option<usize>> = self
            .contig_names
            .iter()
            .map(|n| index.get(n.as_str()).copied())
            .collect();
        let mut genes = self.genes.clone();
        for gene in &mut genes {
            gene.contig = to[gene.contig]?;
        }
        // Stable: genes at one place keep their order.
        genes.sort_by_key(|g| (g.contig, g.start));
        let names = contigs.iter().map(|c| c.name.clone()).collect();
        Some(Arc::new(Annotations::indexed(
            &self.path,
            genes,
            names,
            self.notes.clone(),
        )))
    }

    /// Read an annotation file, plain or gzipped, keeping the genes on
    /// `contigs`.
    pub fn load(path: &Path, contigs: &[Contig], progress: &Progress) -> Result<Annotations> {
        let failed = |cause: std::io::Error| Error::Io {
            path: path.to_path_buf(),
            cause,
        };
        let file = File::open(path).map_err(failed)?;
        progress.set_total(file.metadata().map_or(0, |m| m.len()));
        let mut head = BufReader::new(Counted {
            inner: file,
            progress,
        });
        let gzipped = head.fill_buf().map_err(failed)?.starts_with(&[0x1f, 0x8b]);
        let mut reader: Box<dyn BufRead + '_> = if gzipped {
            Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(head)))
        } else {
            Box::new(head)
        };
        let mut builder = Builder::new(contigs);
        let mut format = None;
        let mut bytes = Vec::new();
        let mut n = 0u64;
        loop {
            if n.is_multiple_of(4096) && progress.is_cancelled() {
                return Err(Error::Cancelled);
            }
            bytes.clear();
            if reader.read_until(b'\n', &mut bytes).map_err(failed)? == 0 {
                break;
            }
            n += 1;
            let line = String::from_utf8_lossy(&bytes);
            let format = match format {
                Some(f) => f,
                None if is_data(&line) => *format.insert(sniff(path, &line)),
                None => continue,
            };
            if !builder.line(format, &line, n) {
                break;
            }
        }
        builder.finish(path)
    }

    /// Read annotations from `text`, as if from a file called `name`.
    #[cfg(any(test, feature = "testing"))]
    pub fn from_text(
        name: &str,
        text: &str,
        format: Format,
        contigs: &[Contig],
    ) -> Result<Annotations> {
        let mut builder = Builder::new(contigs);
        for (i, line) in text.lines().enumerate() {
            if !builder.line(format, line, i as u64 + 1) {
                break;
            }
        }
        builder.finish(Path::new(name))
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    pub fn genes(&self) -> &[Gene] {
        &self.genes
    }

    /// The genes overlapping `start..=end` on `contig`, as indexes into
    /// [`Annotations::genes`], by start.
    pub fn overlapping(&self, contig: usize, start: u64, end: u64) -> Vec<usize> {
        let Some(range) = self.by_contig.get(contig) else {
            return Vec::new();
        };
        let genes = &self.genes[range.clone()];
        let from = start.saturating_sub(self.longest[contig]);
        let first = genes.partition_point(|g| g.start < from);
        genes[first..]
            .iter()
            .enumerate()
            .take_while(|(_, g)| g.start <= end)
            .filter(|(_, g)| g.end >= start)
            .map(|(i, _)| range.start + first + i)
            .collect()
    }

    /// The genes with this name or id, or with a transcript of this name or
    /// id, case-insensitively.
    pub fn find(&self, name: &str) -> Vec<usize> {
        self.names
            .get(&name.trim().to_lowercase())
            .cloned()
            .unwrap_or_default()
    }

    /// Distinct gene names starting with `prefix`, case-insensitively,
    /// sorted; at most `limit`.
    pub fn names_starting(&self, prefix: &str, limit: usize) -> Vec<&str> {
        let prefix = prefix.to_lowercase();
        let first = self
            .sorted_names
            .partition_point(|(lower, _)| lower.as_str() < prefix.as_str());
        self.sorted_names[first..]
            .iter()
            .take_while(|(lower, _)| lower.starts_with(&prefix))
            .take(limit)
            .map(|(_, name)| name.as_str())
            .collect()
    }

    /// What the file holds, for messages:
    /// `genes.gtf: 61,533 genes, 252,416 transcripts on 25 contigs`, then
    /// any notes.
    pub fn summary(&self) -> String {
        let plural = |n: usize, what: &str| {
            format!(
                "{} {what}{}",
                grouped(n as u64),
                if n == 1 { "" } else { "s" }
            )
        };
        let transcripts = self.genes.iter().map(|g| g.transcripts.len()).sum();
        let contigs = self.by_contig.iter().filter(|r| !r.is_empty()).count();
        let mut text = format!(
            "{}: {}, {} on {}",
            file_name(&self.path),
            plural(self.genes.len(), "gene"),
            plural(transcripts, "transcript"),
            plural(contigs, "contig")
        );
        for note in &self.notes {
            text.push_str("; ");
            text.push_str(note);
        }
        text
    }
}

/// A path's file name, for messages.
pub(crate) fn file_name(path: &Path) -> String {
    path.file_name().map_or_else(
        || path.display().to_string(),
        |n| n.to_string_lossy().into_owned(),
    )
}

/// The kind of annotation file.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    Gff3,
    Gtf,
    Bed,
}

/// Which strand a gene or transcript is read from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Strand {
    Forward,
    Reverse,
    Unknown,
}

impl Strand {
    pub(crate) fn of(text: &str) -> Strand {
        match text {
            "+" => Strand::Forward,
            "-" => Strand::Reverse,
            _ => Strand::Unknown,
        }
    }
}

/// What a line of an annotation file describes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Kind {
    Gene,
    Transcript,
    Exon,
    Cds,
    StopCodon,
    Other,
}

/// One line of an annotation file, as read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Feature {
    pub seqid: String,
    pub kind: Kind,
    /// 1-based, inclusive.
    pub start: u64,
    pub end: u64,
    pub strand: Strand,
    /// For a CDS: the bases before its first codon; `None` for `.`.
    pub phase: Option<u8>,
    pub id: Option<String>,
    pub parents: Vec<String>,
    pub name: Option<String>,
    pub gene_id: Option<String>,
    pub transcript_id: Option<String>,
    pub gene_name: Option<String>,
    pub transcript_name: Option<String>,
    pub biotype: Option<String>,
    pub tags: Vec<String>,
    /// GFF3's `locus_tag`, a name for a feature that has no other.
    pub locus_tag: Option<String>,
    /// GFF3's `transl_table`: NCBI's number for the genetic code; 0 when
    /// it is not a number.
    pub table: Option<u32>,
}

impl Feature {
    pub(crate) fn new(seqid: &str, kind: Kind, start: u64, end: u64, strand: Strand) -> Feature {
        Feature {
            seqid: seqid.to_string(),
            kind,
            start,
            end,
            strand,
            phase: None,
            id: None,
            parents: Vec::new(),
            name: None,
            gene_id: None,
            transcript_id: None,
            gene_name: None,
            transcript_name: None,
            biotype: None,
            tags: Vec::new(),
            locus_tag: None,
            table: None,
        }
    }
}

/// What reading a line gave.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum Parsed {
    Feature(Box<Feature>),
    /// A BED line: its transcript, then its exons and CDS pieces.
    Blocks(Vec<Feature>),
    /// A comment, header or blank line.
    Skip,
    /// `##FASTA`: no more features follow.
    End,
}

/// The format of `path`, by its extension (past any `.gz`), else by its
/// first data line.
pub(crate) fn sniff(path: &Path, first_data_line: &str) -> Format {
    let name = path
        .file_name()
        .map(|n| n.to_string_lossy().to_ascii_lowercase())
        .unwrap_or_default();
    let name = name.strip_suffix(".gz").unwrap_or(&name);
    if name.ends_with(".gff") || name.ends_with(".gff3") {
        return Format::Gff3;
    }
    if name.ends_with(".gtf") {
        return Format::Gtf;
    }
    if name.ends_with(".bed") {
        return Format::Bed;
    }
    let line = first_data_line.trim_end_matches(['\r', '\n']);
    let columns: Vec<&str> = line.split('\t').collect();
    match columns.get(8) {
        Some(attributes) if columns.len() == 9 && attributes.contains('"') => Format::Gtf,
        Some(attributes) if columns.len() == 9 && attributes.contains('=') => Format::Gff3,
        _ => Format::Bed,
    }
}

/// The 1-based start and end in columns 4 and 5 of a GFF3 or GTF line.
pub(crate) fn span(start: &str, end: &str) -> std::result::Result<(u64, u64), String> {
    let number = |text: &str, what: &str| {
        text.parse::<u64>()
            .map_err(|_| format!("{what} '{text}' is not a number"))
    };
    let start = number(start, "start")?;
    let end = number(end, "end")?;
    if start == 0 {
        return Err("start must be at least 1".to_string());
    }
    if end < start {
        return Err("end before start".to_string());
    }
    Ok((start, end))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sniff_by_extension_then_content() {
        let any = "c1\t0\t10";
        assert_eq!(sniff(Path::new("a.gff3.gz"), any), Format::Gff3);
        assert_eq!(sniff(Path::new("a.GFF"), any), Format::Gff3);
        assert_eq!(sniff(Path::new("a.gtf"), any), Format::Gtf);
        assert_eq!(sniff(Path::new("a.bed"), any), Format::Bed);
        let gff = "c1\t.\tgene\t1\t9\t.\t+\t.\tID=g1;Name=a";
        let gtf = "c1\t.\texon\t1\t9\t.\t+\t.\tgene_id \"g1\";";
        assert_eq!(sniff(Path::new("a.txt"), gff), Format::Gff3);
        assert_eq!(sniff(Path::new("a.txt"), gtf), Format::Gtf);
        assert_eq!(sniff(Path::new("a.txt"), "c1\t0\t10"), Format::Bed);
    }
}
