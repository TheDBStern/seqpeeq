//! Gene annotations (GFF3, GTF, BED) attached to a BAM: genes and their
//! transcripts, found by position or name, and their coding sequences
//! read codon by codon.

// Until the builder (task 2) uses the parsers.
#![allow(dead_code, unused_imports)]

mod bed;
mod gff;

use std::path::Path;

pub(crate) use bed::bed_line;
pub(crate) use gff::{gff3_line, gtf_line};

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
pub(crate) fn span(start: &str, end: &str) -> Result<(u64, u64), String> {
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
