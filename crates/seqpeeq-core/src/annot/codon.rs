//! A transcript's coding sequence read codon by codon, where a position
//! falls in a transcript, and what a base change there does.

use super::{Strand, Transcript};

/// A codon of a transcript's coding sequence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Codon {
    /// Its bases' positions, in the order the transcript reads them.
    pub bases: [u64; 3],
    /// Its bases as the transcript reads them (complemented on the reverse
    /// strand), uppercase.
    pub seq: [u8; 3],
    pub aa: u8,
    /// Counting from 1 at the coding sequence's 5' end.
    pub number: u32,
}

/// A genetic code seqpeeq knows: NCBI's tables 1 (and 11, whose amino
/// acids are the same) and 2.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GeneticCode {
    Standard,
    /// Table 2: AGA and AGG stop, ATA is methionine, TGA tryptophan.
    VertebrateMitochondrial,
}

impl GeneticCode {
    /// The code NCBI's `transl_table` number names, if seqpeeq knows it.
    pub fn of_table(table: u32) -> Option<GeneticCode> {
        match table {
            1 | 11 => Some(GeneticCode::Standard),
            2 => Some(GeneticCode::VertebrateMitochondrial),
            _ => None,
        }
    }

    /// Its amino acids, codons in TCAG order.
    fn table(self) -> &'static [u8; 64] {
        match self {
            GeneticCode::Standard => {
                b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
            }
            GeneticCode::VertebrateMitochondrial => {
                b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG"
            }
        }
    }
}

/// The amino acid a codon codes for in the standard code: `*` for a stop,
/// `X` when a base is not one of ACGT.
pub fn amino(codon: [u8; 3]) -> u8 {
    amino_in(GeneticCode::Standard, codon)
}

/// The amino acid a codon codes for in `code`.
pub fn amino_in(code: GeneticCode, codon: [u8; 3]) -> u8 {
    let mut i = 0;
    for b in codon {
        let n = match b.to_ascii_uppercase() {
            b'T' | b'U' => 0,
            b'C' => 1,
            b'A' => 2,
            b'G' => 3,
            _ => return b'X',
        };
        i = i * 4 + n;
    }
    code.table()[i]
}

fn complement(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        other => other,
    }
}

/// The coding pieces in the order the transcript reads them, each with the
/// offset of its first base read in the coding sequence.
fn pieces(t: &Transcript) -> Vec<((u64, u64), u64)> {
    let mut ordered = t.cds.clone();
    if t.strand == Strand::Reverse {
        ordered.reverse();
    }
    let mut offset = 0;
    ordered
        .into_iter()
        .map(|(s, e)| {
            let here = offset;
            offset += e - s + 1;
            ((s, e), here)
        })
        .collect()
}

/// The position at `offset` into the coding sequence.
fn position(pieces: &[((u64, u64), u64)], reverse: bool, offset: u64) -> Option<u64> {
    let i = pieces
        .partition_point(|&(_, first)| first <= offset)
        .checked_sub(1)?;
    let ((s, e), first) = pieces[i];
    let into = offset - first;
    (into <= e - s).then(|| if reverse { e - into } else { s + into })
}

/// The codons with any base in `from..=to`. `base` gives the forward
/// strand's base at a position; a codon any of whose bases it cannot give
/// is left out. A transcript of unknown phase or strand has none.
pub fn codons(
    t: &Transcript,
    from: u64,
    to: u64,
    base: &mut dyn FnMut(u64) -> Option<u8>,
) -> Vec<Codon> {
    let (Some(phase), Some(code), false) = (t.phase, t.code, t.strand == Strand::Unknown) else {
        return Vec::new();
    };
    let reverse = t.strand == Strand::Reverse;
    let pieces = pieces(t);
    // The offsets of the range's bases.
    let mut lowest = u64::MAX;
    let mut highest = 0;
    for &((s, e), first) in &pieces {
        let (a, b) = (s.max(from), e.min(to));
        if a > b {
            continue;
        }
        let (x, y) = if reverse {
            (first + (e - b), first + (e - a))
        } else {
            (first + (a - s), first + (b - s))
        };
        lowest = lowest.min(x);
        highest = highest.max(y);
    }
    if lowest > highest {
        return Vec::new();
    }
    let phase = u64::from(phase);
    let first = lowest.saturating_sub(phase) / 3;
    let last = highest.saturating_sub(phase) / 3;
    let mut out = Vec::new();
    'codon: for k in first..=last {
        let mut bases = [0u64; 3];
        let mut seq = [0u8; 3];
        for i in 0..3 {
            let Some(pos) = position(&pieces, reverse, phase + 3 * k + i as u64) else {
                continue 'codon;
            };
            let Some(b) = base(pos) else {
                continue 'codon;
            };
            bases[i] = pos;
            seq[i] = if reverse {
                complement(b)
            } else {
                b.to_ascii_uppercase()
            };
        }
        out.push(Codon {
            bases,
            seq,
            aa: amino_in(code, seq),
            number: k as u32 + 1,
        });
    }
    out
}

/// Where a position falls in a transcript.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Place {
    Utr5,
    Utr3,
    Intron,
    /// The first or last two bases of an intron.
    Splice,
    /// An exon of a transcript with no coding sequence.
    Exon,
    Cds,
}

/// Where `pos` falls in `t`, or `None` outside it.
pub fn place(t: &Transcript, pos: u64) -> Option<Place> {
    if pos < t.start || pos > t.end {
        return None;
    }
    let inside = |spans: &[(u64, u64)]| spans.iter().any(|&(s, e)| s <= pos && pos <= e);
    if inside(&t.exons) {
        if inside(&t.cds) {
            return Some(Place::Cds);
        }
        let (Some(&(first, _)), Some(_)) = (t.cds.first(), t.cds.last()) else {
            return Some(Place::Exon);
        };
        let before = pos < first;
        return Some(match (before, t.strand == Strand::Reverse) {
            (true, false) | (false, true) => Place::Utr5,
            _ => Place::Utr3,
        });
    }
    let near_edge = t.exons.windows(2).any(|w| {
        let (end, start) = (w[0].1, w[1].0);
        (end + 1..=end + 2).contains(&pos) || (start.saturating_sub(2)..start).contains(&pos)
    });
    Some(if near_edge {
        Place::Splice
    } else {
        Place::Intron
    })
}

/// What changing `reference` to `alt` (forward strand bases) at `pos` does
/// to `t`, named as the transcript then an HGVS-like change in its coding
/// sequence (`T c.20G>A p.W7*`) or the part it falls in (`T intron`). With
/// no change, the codon there (`T CDS codon 7 W`). `codons` are the
/// transcript's codons read so far.
pub fn effect(
    t: &Transcript,
    pos: u64,
    codons: &[Codon],
    reference: u8,
    alt: Option<u8>,
) -> String {
    let name = &t.name;
    let Some(place) = place(t, pos) else {
        return format!("{name} outside");
    };
    let part = match place {
        Place::Utr5 => "5′UTR",
        Place::Utr3 => "3′UTR",
        Place::Intron => "intron",
        Place::Splice => "splice",
        Place::Exon => "exon",
        Place::Cds => "CDS",
    };
    // A base read twice (a programmed frameshift) is in two codons.
    let found: Vec<(&Codon, usize)> = codons
        .iter()
        .filter_map(|c| c.bases.iter().position(|&b| b == pos).map(|i| (c, i)))
        .collect();
    if place != Place::Cds || found.is_empty() {
        return format!("{name} {part}");
    }
    let alt = alt
        .map(|b| b.to_ascii_uppercase())
        .filter(|&b| b != reference.to_ascii_uppercase());
    let Some(alt) = alt else {
        let each: Vec<String> = found
            .iter()
            .map(|(c, _)| format!("codon {} {}", c.number, c.aa as char))
            .collect();
        return format!("{name} CDS {}", each.join(", "));
    };
    let alt = if t.strand == Strand::Reverse {
        complement(alt)
    } else {
        alt
    };
    let code = t.code.unwrap_or(GeneticCode::Standard);
    let phase = u64::from(t.phase.unwrap_or(0));
    let changes: Vec<String> = found
        .iter()
        .map(|&(codon, i)| {
            let aa = codon.aa as char;
            let n = codon.number;
            let mut changed = codon.seq;
            changed[i] = alt;
            let new = amino_in(code, changed) as char;
            let c = phase + (u64::from(n) - 1) * 3 + i as u64 + 1;
            let p = if new == aa {
                format!("{aa}{n}=")
            } else if n == 1 && aa == 'M' && t.phase == Some(0) {
                "M1?".to_string()
            } else {
                format!("{aa}{n}{new}")
            };
            format!("c.{c}{}>{} p.{p}", codon.seq[i] as char, alt as char)
        })
        .collect();
    format!("{name} {}", changes.join(" "))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn transcript(strand: Strand, exons: &[(u64, u64)], cds: &[(u64, u64)]) -> Transcript {
        Transcript {
            id: "T".to_string(),
            name: "T".to_string(),
            start: exons.first().unwrap().0,
            end: exons.last().unwrap().1,
            strand,
            exons: exons.to_vec(),
            cds: cds.to_vec(),
            phase: (!cds.is_empty()).then_some(0),
            biotype: None,
            mane: false,
            canonical: false,
            code: Some(GeneticCode::Standard),
        }
    }

    /// A base lookup over `seq` placed at `start`.
    fn bases(start: u64, seq: &str) -> impl FnMut(u64) -> Option<u8> + '_ {
        move |pos| {
            pos.checked_sub(start)
                .and_then(|i| seq.as_bytes().get(i as usize).copied())
        }
    }

    fn aas(codons: &[Codon]) -> String {
        codons.iter().map(|c| c.aa as char).collect()
    }

    #[test]
    fn amino_standard_code() {
        assert_eq!(amino(*b"ATG"), b'M');
        assert_eq!(amino(*b"TGG"), b'W');
        for stop in [b"TAA", b"TAG", b"TGA"] {
            assert_eq!(amino(*stop), b'*');
        }
        for gcn in [b"GCA", b"GCC", b"GCG", b"GCT"] {
            assert_eq!(amino(*gcn), b'A');
        }
        assert_eq!(amino(*b"ANG"), b'X');
        assert_eq!(amino(*b"atg"), b'M');
        // The whole table, in TCAG order.
        let order = b"TCAG";
        let mut table = String::new();
        for a in order {
            for b in order {
                for c in order {
                    table.push(amino([*a, *b, *c]) as char);
                }
            }
        }
        assert_eq!(
            table,
            "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
        );
    }

    #[test]
    fn forward_codons_follow_phase() {
        let t = transcript(Strand::Forward, &[(1, 30)], &[(10, 18)]);
        let seq = "ATGAAATAA";
        let found = codons(&t, 1, 30, &mut bases(10, seq));
        assert_eq!(aas(&found), "MK*");
        assert_eq!(found[0].bases, [10, 11, 12]);
        assert_eq!(found[0].seq, *b"ATG");
        assert_eq!(
            found.iter().map(|c| c.number).collect::<Vec<_>>(),
            [1, 2, 3]
        );
        let mut skipped = t.clone();
        skipped.phase = Some(1);
        let found = codons(&skipped, 1, 30, &mut bases(10, seq));
        assert_eq!(found[0].bases, [11, 12, 13]);
        assert_eq!(found.len(), 2);
        // Only those reaching into the range.
        let some = codons(&t, 14, 14, &mut bases(10, seq));
        assert_eq!(aas(&some), "K");
    }

    #[test]
    fn split_codon_across_intron() {
        let t = transcript(
            Strand::Forward,
            &[(10, 14), (30, 33)],
            &[(10, 14), (30, 33)],
        );
        let mut lookup = |pos: u64| {
            Some(if pos < 20 {
                b"ATGAA"[(pos - 10) as usize]
            } else {
                b"ATAA"[(pos - 30) as usize]
            })
        };
        let all = codons(&t, 1, 40, &mut lookup);
        assert_eq!(all[1].bases, [13, 14, 30]);
        assert_eq!(aas(&all), "MK*");
        let late = codons(&t, 30, 33, &mut lookup);
        assert_eq!(late[0].number, 2);
        assert_eq!(late[0].bases, [13, 14, 30]);
    }

    #[test]
    fn reverse_strand_reads_the_complement_downward() {
        let t = transcript(Strand::Reverse, &[(10, 18)], &[(10, 18)]);
        let found = codons(&t, 1, 30, &mut bases(10, "TTATTTCAT"));
        assert_eq!(found[0].bases, [18, 17, 16]);
        assert_eq!(found[0].seq, *b"ATG");
        assert_eq!(aas(&found), "MK*");
    }

    #[test]
    fn unknown_phase_gives_no_codons() {
        let mut t = transcript(Strand::Forward, &[(10, 18)], &[(10, 18)]);
        t.phase = None;
        assert!(codons(&t, 1, 30, &mut bases(10, "ATGAAATAA")).is_empty());
        let mut t = transcript(Strand::Unknown, &[(10, 18)], &[(10, 18)]);
        t.phase = Some(0);
        assert!(codons(&t, 1, 30, &mut bases(10, "ATGAAATAA")).is_empty());
    }

    #[test]
    fn missing_bases_leave_the_codon_out() {
        let t = transcript(Strand::Forward, &[(10, 18)], &[(10, 18)]);
        let mut lookup = bases(10, "ATGAAATAA");
        let mut holey = |pos: u64| if pos == 16 { None } else { lookup(pos) };
        let found = codons(&t, 1, 30, &mut holey);
        assert_eq!(found.iter().map(|c| c.number).collect::<Vec<_>>(), [1, 2]);
    }

    #[test]
    fn places() {
        let t = transcript(Strand::Forward, &[(1, 20), (41, 60)], &[(11, 50)]);
        assert_eq!(place(&t, 5), Some(Place::Utr5));
        assert_eq!(place(&t, 15), Some(Place::Cds));
        assert_eq!(place(&t, 21), Some(Place::Splice));
        assert_eq!(place(&t, 22), Some(Place::Splice));
        assert_eq!(place(&t, 23), Some(Place::Intron));
        assert_eq!(place(&t, 38), Some(Place::Intron));
        assert_eq!(place(&t, 39), Some(Place::Splice));
        assert_eq!(place(&t, 40), Some(Place::Splice));
        assert_eq!(place(&t, 55), Some(Place::Utr3));
        assert_eq!(place(&t, 61), None);
        let mut r = t.clone();
        r.strand = Strand::Reverse;
        assert_eq!(place(&r, 5), Some(Place::Utr3));
        assert_eq!(place(&r, 55), Some(Place::Utr5));
        let plain = transcript(Strand::Forward, &[(1, 20)], &[]);
        assert_eq!(place(&plain, 5), Some(Place::Exon));
    }

    /// A forward transcript T over a CDS from 1 whose codons are `seq`.
    fn coding(seq: &str) -> (Transcript, Vec<Codon>) {
        let end = seq.len() as u64;
        let t = transcript(Strand::Forward, &[(1, end)], &[(1, end)]);
        let all = codons(&t, 1, end, &mut bases(1, seq));
        (t, all)
    }

    #[test]
    fn effects() {
        // Codon 7 TGG (bases 19-21), codon 15 CTG (43-45), codon 1 ATG.
        let mut seq = String::from("ATG");
        seq.push_str(&"GCA".repeat(5));
        seq.push_str("TGG");
        seq.push_str(&"GCA".repeat(7));
        seq.push_str("CTG");
        seq.push_str("TAA");
        let (t, all) = coding(&seq);
        assert_eq!(effect(&t, 20, &all, b'G', Some(b'A')), "T c.20G>A p.W7*");
        assert_eq!(effect(&t, 45, &all, b'G', Some(b'A')), "T c.45G>A p.L15=");
        assert_eq!(effect(&t, 2, &all, b'T', Some(b'C')), "T c.2T>C p.M1?");
        assert_eq!(effect(&t, 46, &all, b'T', Some(b'C')), "T c.46T>C p.*16Q");
        assert_eq!(effect(&t, 5, &all, b'C', Some(b'T')), "T c.5C>T p.A2V");
        assert_eq!(effect(&t, 20, &all, b'G', None), "T CDS codon 7 W");
        assert_eq!(effect(&t, 20, &all, b'G', Some(b'G')), "T CDS codon 7 W");
        let spliced = transcript(Strand::Forward, &[(1, 20), (41, 60)], &[(11, 50)]);
        assert_eq!(effect(&spliced, 30, &[], b'A', Some(b'C')), "T intron");
        assert_eq!(effect(&spliced, 21, &[], b'A', Some(b'C')), "T splice");
        assert_eq!(effect(&spliced, 5, &[], b'A', Some(b'C')), "T 5′UTR");
        assert_eq!(effect(&spliced, 55, &[], b'A', Some(b'C')), "T 3′UTR");
        // In the CDS with its codon unread.
        assert_eq!(effect(&spliced, 15, &[], b'A', Some(b'C')), "T CDS");
        let plain = transcript(Strand::Forward, &[(1, 20)], &[]);
        assert_eq!(effect(&plain, 5, &[], b'A', Some(b'C')), "T exon");
    }

    #[test]
    fn the_vertebrate_mitochondrial_code() {
        let mito = GeneticCode::VertebrateMitochondrial;
        assert_eq!(amino_in(mito, *b"TGA"), b'W');
        assert_eq!(amino_in(mito, *b"AGA"), b'*');
        assert_eq!(amino_in(mito, *b"AGG"), b'*');
        assert_eq!(amino_in(mito, *b"ATA"), b'M');
        assert_eq!(amino_in(mito, *b"GCA"), b'A');
        assert_eq!(amino_in(GeneticCode::Standard, *b"TGA"), b'*');
        let mut t = transcript(Strand::Forward, &[(1, 9)], &[(1, 9)]);
        t.code = Some(mito);
        let all = codons(&t, 1, 9, &mut bases(1, "ATGTGAAGA"));
        assert_eq!(aas(&all), "MW*");
        // A changed base is judged by the same code.
        assert_eq!(effect(&t, 6, &all, b'A', Some(b'G')), "T c.6A>G p.W2=");
        // No code known: no codons.
        t.code = None;
        assert!(codons(&t, 1, 9, &mut bases(1, "ATGTGAAGA")).is_empty());
    }

    #[test]
    fn a_base_read_twice_reports_both_codons() {
        // A slip back at 3: codon 1 is 1-3, codon 2 is 3-5.
        let t = transcript(Strand::Forward, &[(1, 5)], &[(1, 3), (3, 5)]);
        let all = codons(&t, 1, 5, &mut bases(1, "GCGAA"));
        assert_eq!(aas(&all), "AE");
        assert_eq!(
            effect(&t, 3, &all, b'G', Some(b'T')),
            "T c.3G>T p.A1= c.4G>T p.E2*"
        );
        assert_eq!(
            effect(&t, 3, &all, b'G', None),
            "T CDS codon 1 A, codon 2 E"
        );
    }

    #[test]
    fn codon_1_is_a_start_only_with_phase_0() {
        // Phase 1: codon 1 is 2-4 (ATG), not the coding sequence's start.
        let mut t = transcript(Strand::Forward, &[(1, 10)], &[(1, 10)]);
        t.phase = Some(1);
        let all = codons(&t, 1, 10, &mut bases(1, "CATGAAATAA"));
        assert_eq!(all[0].bases, [2, 3, 4]);
        assert_eq!(effect(&t, 3, &all, b'T', Some(b'C')), "T c.3T>C p.M1T");
    }

    #[test]
    fn reverse_effects_name_bases_on_the_transcript() {
        // Forward TTATTTCAT: the transcript reads ATG AAA TAA from 18 down.
        let t = transcript(Strand::Reverse, &[(10, 18)], &[(10, 18)]);
        let all = codons(&t, 1, 30, &mut bases(10, "TTATTTCAT"));
        // Base 17 is forward A, the transcript's T (c.2); forward G is C.
        assert_eq!(effect(&t, 17, &all, b'A', Some(b'G')), "T c.2T>C p.M1?");
    }
}
