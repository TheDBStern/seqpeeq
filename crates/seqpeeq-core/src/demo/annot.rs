//! `genes.gff3`: three genes on `chr1` of the example reference, written
//! into it as open reading frames, over the example reads' variants.

use std::fmt::Write as _;

use super::Lcg;
use crate::annot::amino;

/// A random codon that is not a stop.
fn sense(rng: &mut Lcg) -> [u8; 3] {
    loop {
        let codon = [rng.base(), rng.base(), rng.base()];
        if amino(codon) != b'*' {
            return codon;
        }
    }
}

/// An open reading frame of `n` codons: ATG, random codons with `fixed`
/// ones at their numbers (from 1), then TAA.
fn orf(rng: &mut Lcg, n: u32, fixed: &[(u32, &[u8; 3])]) -> Vec<u8> {
    let mut bases = Vec::with_capacity(3 * n as usize);
    for number in 1..=n {
        let codon = match fixed.iter().find(|(at, _)| *at == number) {
            Some((_, codon)) => **codon,
            None if number == 1 => *b"ATG",
            None if number == n => *b"TAA",
            None => sense(rng),
        };
        bases.extend(codon);
    }
    bases
}

/// Write `bases` into `seq` from position `start` (1-based).
fn put(seq: &mut [u8], start: u64, bases: &[u8]) {
    let at = start as usize - 1;
    seq[at..at + bases.len()].copy_from_slice(bases);
}

fn reverse_complement(bases: &[u8]) -> Vec<u8> {
    bases
        .iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            _ => b'C',
        })
        .collect()
}

/// Write the example genes into `reference` (its `chr1` first) and return
/// their GFF3:
///
/// - `alpha` (+), coding 1,001-1,204, over the reads' SNPs: 1,020 makes
///   codon 7 (TGG) a stop, 1,045 leaves codon 15 (CTG) a leucine, 1,071
///   turns codon 24 (GCA) from alanine to valine;
/// - `beta` (−), coding 2,051-2,548;
/// - `gamma` (+), with `gamma-201` coding across an intron (8,061-8,860,
///   which the spliced reads at 8,001 skip; codon 37 is split 2 + 1) and
///   `gamma-202`, a single exon coding nothing.
pub fn genes(reference: &mut [(String, Vec<u8>)]) -> String {
    let mut rng = Lcg(0x5eed_0a57);
    let chr1 = &mut reference[0].1;
    let alpha = orf(&mut rng, 68, &[(7, b"TGG"), (15, b"CTG"), (24, b"GCA")]);
    put(chr1, 1_001, &alpha);
    let beta = orf(&mut rng, 166, &[]);
    put(chr1, 2_051, &reverse_complement(&beta));
    let gamma = orf(&mut rng, 81, &[]);
    put(chr1, 7_951, &gamma[..110]);
    put(chr1, 8_861, &gamma[110..]);
    put(chr1, 8_061, b"GT");
    put(chr1, 8_859, b"AG");

    // (kind, start, end, strand, phase, attributes)
    let rows: &[(&str, u64, u64, char, &str, &str)] = &[
        (
            "gene",
            951,
            1_260,
            '+',
            ".",
            "ID=gene-alpha;Name=alpha;biotype=protein_coding",
        ),
        (
            "mRNA",
            951,
            1_260,
            '+',
            ".",
            "ID=alpha-201;Parent=gene-alpha;Name=alpha-201;tag=Ensembl_canonical",
        ),
        ("exon", 951, 1_260, '+', ".", "Parent=alpha-201"),
        ("CDS", 1_001, 1_204, '+', "0", "Parent=alpha-201"),
        (
            "gene",
            2_001,
            2_600,
            '-',
            ".",
            "ID=gene-beta;Name=beta;biotype=protein_coding",
        ),
        (
            "mRNA",
            2_001,
            2_600,
            '-',
            ".",
            "ID=beta-201;Parent=gene-beta;Name=beta-201;tag=Ensembl_canonical",
        ),
        ("exon", 2_001, 2_600, '-', ".", "Parent=beta-201"),
        ("CDS", 2_051, 2_548, '-', "0", "Parent=beta-201"),
        (
            "gene",
            7_901,
            9_100,
            '+',
            ".",
            "ID=gene-gamma;Name=gamma;biotype=protein_coding",
        ),
        (
            "mRNA",
            7_901,
            9_100,
            '+',
            ".",
            "ID=gamma-201;Parent=gene-gamma;Name=gamma-201;tag=Ensembl_canonical",
        ),
        ("exon", 7_901, 8_060, '+', ".", "Parent=gamma-201"),
        ("exon", 8_861, 9_100, '+', ".", "Parent=gamma-201"),
        ("CDS", 7_951, 8_060, '+', "0", "Parent=gamma-201"),
        ("CDS", 8_861, 8_993, '+', "1", "Parent=gamma-201"),
        (
            "lnc_RNA",
            7_901,
            8_200,
            '+',
            ".",
            "ID=gamma-202;Parent=gene-gamma;Name=gamma-202",
        ),
        ("exon", 7_901, 8_200, '+', ".", "Parent=gamma-202"),
    ];
    let mut text = String::from("##gff-version 3\n");
    for &(kind, start, end, strand, phase, attributes) in rows {
        writeln!(
            text,
            "chr1\tseqpeeq\t{kind}\t{start}\t{end}\t.\t{strand}\t{phase}\t{attributes}"
        )
        .expect("writing to a string");
    }
    text
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::annot::{Annotations, Format, amino, codons, effect};
    use crate::bam::Contig;

    /// The example reference with the genes written in, and their GFF3.
    fn examples() -> (Vec<(String, Vec<u8>)>, Annotations) {
        let mut reference = crate::demo::bam::reference(0x5eed_0e01);
        let text = genes(&mut reference);
        let contigs: Vec<Contig> = reference
            .iter()
            .map(|(name, seq)| Contig {
                name: name.clone(),
                length: seq.len() as u64,
                mapped: None,
                unmapped: None,
            })
            .collect();
        let annotations =
            Annotations::from_text("genes.gff3", &text, Format::Gff3, &contigs).unwrap();
        (reference, annotations)
    }

    #[test]
    fn example_genes_translate_cleanly() {
        let (reference, a) = examples();
        let chr1 = &reference[0].1;
        let names: Vec<&str> = a.genes().iter().map(|g| g.name.as_str()).collect();
        assert_eq!(names, ["alpha", "beta", "gamma"]);
        let mut coding = 0;
        for g in a.genes() {
            for t in g.transcripts.iter().filter(|t| !t.cds.is_empty()) {
                let all = codons(t, 1, chr1.len() as u64, &mut |p| {
                    chr1.get(p as usize - 1).copied()
                });
                let protein: String = all.iter().map(|c| c.aa as char).collect();
                assert_eq!(all.len() as u64 * 3, t.cds_length(), "{}", t.name);
                assert!(protein.starts_with('M'), "{}: {protein}", t.name);
                assert!(protein.ends_with('*'), "{}: {protein}", t.name);
                assert_eq!(protein.matches('*').count(), 1, "{}: {protein}", t.name);
                coding += 1;
            }
        }
        assert_eq!(coding, 3);
        // gamma-201's codon 37 is split 2 + 1 across its intron, which
        // starts GT and ends AG.
        let gamma = &a.genes()[2];
        let t = &gamma.transcripts[gamma.main];
        assert_eq!(t.name, "gamma-201");
        let all = codons(t, 8_000, 9_000, &mut |p| chr1.get(p as usize - 1).copied());
        let split = all.iter().find(|c| c.number == 37).unwrap();
        assert_eq!(split.bases, [8_059, 8_060, 8_861]);
        assert_eq!(&chr1[8_060..8_062], b"GT");
        assert_eq!(&chr1[8_858..8_860], b"AG");
        assert_eq!(gamma.transcripts.len(), 2);
        assert_eq!(amino(*b"ATG"), b'M');
    }

    #[test]
    fn example_snps_have_the_documented_effects() {
        let (reference, a) = examples();
        let chr1 = &reference[0].1;
        let alpha = &a.genes()[0];
        let t = &alpha.transcripts[alpha.main];
        let all = codons(t, 1, 2_000, &mut |p| chr1.get(p as usize - 1).copied());
        let at = |pos: u64| {
            let base = chr1[pos as usize - 1];
            effect(t, pos, &all, base, Some(crate::demo::bam::alt(base)))
        };
        assert_eq!(at(1_020), "alpha-201 c.20G>A p.W7*");
        assert_eq!(at(1_045), "alpha-201 c.45G>A p.L15=");
        assert_eq!(at(1_071), "alpha-201 c.71C>T p.A24V");
    }
}
