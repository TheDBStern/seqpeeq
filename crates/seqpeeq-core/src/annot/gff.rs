//! GFF3 and GTF lines: nine tab-separated columns, differing in how the
//! ninth holds attributes.

use super::{Feature, Kind, Parsed, Strand, span};

/// The columns of a GFF3 or GTF line, or `None` for a comment or blank
/// line.
fn columns(line: &str) -> Result<Option<[&str; 9]>, String> {
    let line = line.trim_end_matches(['\r', '\n']);
    if line.trim().is_empty() || line.starts_with('#') {
        return Ok(None);
    }
    let parts: Vec<&str> = line.split('\t').collect();
    <[&str; 9]>::try_from(parts.as_slice())
        .map(Some)
        .map_err(|_| format!("9 columns expected, found {}", parts.len()))
}

/// A feature from the first eight columns.
fn feature(c: &[&str; 9], kind: Kind) -> Result<Feature, String> {
    let (start, end) = span(c[3], c[4])?;
    let mut f = Feature::new(c[0], kind, start, end, Strand::of(c[6]));
    if kind == Kind::Cds {
        f.phase = match c[7] {
            "0" => Some(0),
            "1" => Some(1),
            "2" => Some(2),
            _ => None,
        };
    }
    Ok(f)
}

fn gff3_kind(kind: &str) -> Kind {
    match kind {
        "gene" | "pseudogene" | "ncRNA_gene" => Kind::Gene,
        "mRNA"
        | "transcript"
        | "primary_transcript"
        | "lnc_RNA"
        | "lncRNA"
        | "ncRNA"
        | "rRNA"
        | "tRNA"
        | "snRNA"
        | "snoRNA"
        | "miRNA"
        | "misc_RNA"
        | "pseudogenic_transcript"
        | "unconfirmed_transcript"
        | "V_gene_segment"
        | "C_gene_segment"
        | "D_gene_segment"
        | "J_gene_segment"
        | "scRNA"
        | "antisense_RNA" => Kind::Transcript,
        "exon" | "pseudogenic_exon" => Kind::Exon,
        "CDS" => Kind::Cds,
        "stop_codon" => Kind::StopCodon,
        _ => Kind::Other,
    }
}

/// `%2C` and the like decoded; anything malformed kept as it is.
fn decode(text: &str) -> String {
    if !text.contains('%') {
        return text.to_string();
    }
    let bytes = text.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        let hex = |b: u8| (b as char).to_digit(16);
        if bytes[i] == b'%'
            && i + 2 < bytes.len()
            && let (Some(a), Some(b)) = (hex(bytes[i + 1]), hex(bytes[i + 2]))
        {
            out.push((a * 16 + b) as u8);
            i += 3;
        } else {
            out.push(bytes[i]);
            i += 1;
        }
    }
    String::from_utf8_lossy(&out).into_owned()
}

/// Read a GFF3 line.
pub(crate) fn gff3_line(line: &str) -> Result<Parsed, String> {
    if line.trim_end_matches(['\r', '\n']).trim() == "##FASTA" {
        return Ok(Parsed::End);
    }
    let Some(c) = columns(line)? else {
        return Ok(Parsed::Skip);
    };
    let mut f = feature(&c, gff3_kind(c[2]))?;
    let mut gene = None;
    for pair in c[8].split(';') {
        let Some((key, value)) = pair.trim().split_once('=') else {
            continue;
        };
        let list = || value.split(',').map(decode).filter(|v| !v.is_empty());
        match key {
            "ID" => f.id = Some(decode(value)),
            "Parent" => f.parents = list().collect(),
            "Name" => f.name = Some(decode(value)),
            "gene" | "gene_name" => gene = Some(decode(value)),
            "biotype" | "gene_biotype" | "gene_type" | "transcript_biotype" | "transcript_type" => {
                f.biotype.get_or_insert_with(|| decode(value));
            }
            "tag" => f.tags.extend(list()),
            "locus_tag" => f.locus_tag = Some(decode(value)),
            "transl_table" => f.table = Some(value.trim().parse().unwrap_or(0)),
            _ => {}
        }
    }
    if f.name.is_none() && f.kind == Kind::Gene {
        f.name = gene.clone();
    }
    f.gene_name = gene;
    Ok(Parsed::Feature(Box::new(f)))
}

/// Read a GTF line.
pub(crate) fn gtf_line(line: &str) -> Result<Parsed, String> {
    let Some(c) = columns(line)? else {
        return Ok(Parsed::Skip);
    };
    let kind = match c[2] {
        "gene" => Kind::Gene,
        "transcript" => Kind::Transcript,
        "exon" => Kind::Exon,
        "CDS" => Kind::Cds,
        "stop_codon" => Kind::StopCodon,
        _ => Kind::Other,
    };
    let mut f = feature(&c, kind)?;
    for pair in c[8].split(';') {
        let Some((key, value)) = pair.trim().split_once(' ') else {
            continue;
        };
        let value = value.trim();
        let value = value
            .strip_prefix('"')
            .and_then(|v| v.strip_suffix('"'))
            .unwrap_or(value)
            .to_string();
        match key {
            "gene_id" => f.gene_id = Some(value),
            "transcript_id" => f.transcript_id = Some(value),
            "gene_name" => f.gene_name = Some(value),
            "transcript_name" => f.transcript_name = Some(value),
            "gene_type" | "gene_biotype" => {
                f.biotype.get_or_insert(value);
            }
            "tag" => f.tags.push(value),
            _ => {}
        }
    }
    Ok(Parsed::Feature(Box::new(f)))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn feature(parsed: Parsed) -> Feature {
        match parsed {
            Parsed::Feature(f) => *f,
            other => panic!("not a feature: {other:?}"),
        }
    }

    fn gff(line: &str) -> Feature {
        feature(gff3_line(line).unwrap())
    }

    fn gtf(line: &str) -> Feature {
        feature(gtf_line(line).unwrap())
    }

    #[test]
    fn gff3_gene_mrna_exon_cds() {
        let gene =
            gff("c1\tens\tgene\t100\t900\t.\t+\t.\tID=gene:G1;Name=ABC;biotype=protein_coding");
        assert_eq!(gene.kind, Kind::Gene);
        assert_eq!(gene.id.as_deref(), Some("gene:G1"));
        assert_eq!(gene.name.as_deref(), Some("ABC"));
        assert_eq!(gene.biotype.as_deref(), Some("protein_coding"));
        assert_eq!((gene.start, gene.end), (100, 900));
        let mrna = gff("c1\tens\tmRNA\t100\t900\t.\t+\t.\t\
             ID=transcript:T1;Parent=gene:G1;Name=ABC-201;tag=basic,Ensembl_canonical");
        assert_eq!(mrna.kind, Kind::Transcript);
        assert_eq!(mrna.parents, ["gene:G1"]);
        assert_eq!(mrna.tags, ["basic", "Ensembl_canonical"]);
        let exon = gff("c1\tens\texon\t100\t300\t.\t+\t.\tParent=transcript:T1");
        assert_eq!(exon.kind, Kind::Exon);
        assert_eq!(exon.parents, ["transcript:T1"]);
        let cds = gff("c1\tens\tCDS\t150\t300\t.\t+\t2\tID=cds1;Parent=transcript:T1");
        assert_eq!(cds.kind, Kind::Cds);
        assert_eq!(cds.phase, Some(2));
    }

    #[test]
    fn gff3_percent_and_crlf() {
        let gene = gff("c1\t.\tgene\t1\t9\t.\t+\t.\tID=g;Name=ABC%2C1\r");
        assert_eq!(gene.name.as_deref(), Some("ABC,1"));
        assert_eq!(gene.strand, Strand::Forward);
    }

    #[test]
    fn gff3_comments_and_fasta() {
        assert_eq!(gff3_line("##gff-version 3").unwrap(), Parsed::Skip);
        assert_eq!(gff3_line("# a comment").unwrap(), Parsed::Skip);
        assert_eq!(gff3_line("").unwrap(), Parsed::Skip);
        assert_eq!(gff3_line("##FASTA").unwrap(), Parsed::End);
    }

    #[test]
    fn gff3_types() {
        let kind = |t: &str| gff(&format!("c1\t.\t{t}\t1\t9\t.\t-\t.\tID=x")).kind;
        assert_eq!(kind("gene"), Kind::Gene);
        assert_eq!(kind("pseudogene"), Kind::Gene);
        assert_eq!(kind("ncRNA_gene"), Kind::Gene);
        assert_eq!(kind("mRNA"), Kind::Transcript);
        assert_eq!(kind("transcript"), Kind::Transcript);
        assert_eq!(kind("lnc_RNA"), Kind::Transcript);
        assert_eq!(kind("five_prime_UTR"), Kind::Other);
        let cds = gff("c1\t.\tCDS\t1\t9\t.\t-\t.\tParent=t");
        assert_eq!(cds.phase, None);
        assert_eq!(cds.strand, Strand::Reverse);
        // The gene's name from `gene` when it has no Name (NCBI).
        let ncbi =
            gff("c1\t.\tgene\t1\t9\t.\t+\t.\tID=gene-x;gene=xyz;gene_biotype=protein_coding");
        assert_eq!(ncbi.name.as_deref(), Some("xyz"));
        assert_eq!(ncbi.biotype.as_deref(), Some("protein_coding"));
    }

    #[test]
    fn gff3_bad_lines() {
        assert_eq!(
            gff3_line("c1\t.\tgene\t1\t9\t.\t+").unwrap_err(),
            "9 columns expected, found 7"
        );
        assert_eq!(
            gff3_line("c1\t.\tgene\t20\t10\t.\t+\t.\tID=g").unwrap_err(),
            "end before start"
        );
        assert!(
            gff3_line("c1\t.\tgene\tx\t10\t.\t+\t.\tID=g")
                .unwrap_err()
                .contains("start")
        );
    }

    #[test]
    fn gtf_attributes() {
        let exon = gtf("c1\thavana\texon\t100\t300\t.\t+\t.\t\
             gene_id \"G1\"; transcript_id \"T1\"; gene_name \"ABC\"; transcript_name \"ABC-201\"; \
             tag \"basic\"; tag \"MANE_Select\"; gene_type \"protein_coding\";");
        assert_eq!(exon.kind, Kind::Exon);
        assert_eq!(exon.gene_id.as_deref(), Some("G1"));
        assert_eq!(exon.transcript_id.as_deref(), Some("T1"));
        assert_eq!(exon.gene_name.as_deref(), Some("ABC"));
        assert_eq!(exon.transcript_name.as_deref(), Some("ABC-201"));
        assert_eq!(exon.tags, ["basic", "MANE_Select"]);
        assert_eq!(exon.biotype.as_deref(), Some("protein_coding"));
        let stop =
            gtf("c1\t.\tstop_codon\t301\t303\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1\";");
        assert_eq!(stop.kind, Kind::StopCodon);
        let cds = gtf("c1\t.\tCDS\t150\t300\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1\";");
        assert_eq!(cds.kind, Kind::Cds);
        assert_eq!(cds.phase, Some(0));
        // Unquoted values, and no trailing semicolon.
        let bare = gtf("c1\t.\tgene\t1\t9\t.\t+\t.\tgene_id G2; gene_name XYZ");
        assert_eq!(bare.kind, Kind::Gene);
        assert_eq!(bare.gene_id.as_deref(), Some("G2"));
        assert_eq!(bare.gene_name.as_deref(), Some("XYZ"));
    }
}
