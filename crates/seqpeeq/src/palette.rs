//! The colours. All are indexes into the 256-colour palette, which works
//! over SSH and inside tmux where 24-bit colour often does not.

use ratatui::style::{Color, Modifier, Style};
use seqpeeq_core::{Alphabet, Differs, Mark, Shades, Tally};

/// Cells that carry their column's conserved residue.
pub const SHADE: Style = Style::new().bg(Color::Indexed(24)).fg(Color::Indexed(255));

/// A stretch of reference marked with `v` or a drag on the ruler.
pub const STRETCH: Style = Style::new().bg(Color::Indexed(23)).fg(Color::Indexed(255));

/// The mark over a grouping site.
pub const SITE: Style = Style::new()
    .fg(Color::Indexed(214))
    .add_modifier(Modifier::BOLD);

/// Selected cells, names and ruler columns.
/// A tip a search matched, or a collapsed clade holding one.
pub const MATCH: Style = Style::new()
    .fg(Color::Indexed(226))
    .add_modifier(Modifier::BOLD);

pub const SELECTED: Style = Style::new().bg(Color::Indexed(240)).fg(Color::Indexed(255));

/// The style of one residue when colouring by residue: black on a colour
/// for the residues that have one, dim for gaps and everything else.
pub fn residue(alphabet: Alphabet, residue: u8) -> Style {
    let residue = residue.to_ascii_uppercase();
    let colour = match alphabet {
        Alphabet::Nucleotide => match residue {
            b'A' => Some(71),
            b'C' => Some(68),
            b'G' => Some(178),
            b'T' | b'U' => Some(167),
            _ => None,
        },
        // Grouped by chemistry, after the scheme Clustal made familiar.
        Alphabet::Protein => match residue {
            b'A' | b'I' | b'L' | b'M' | b'F' | b'W' | b'V' => Some(68),
            b'K' | b'R' => Some(167),
            b'D' | b'E' => Some(133),
            b'N' | b'Q' | b'S' | b'T' => Some(71),
            b'C' => Some(175),
            b'G' => Some(172),
            b'P' => Some(178),
            b'H' | b'Y' => Some(37),
            _ => None,
        },
    };
    match colour {
        Some(index) => Style::new()
            .bg(Color::Indexed(index))
            .fg(Color::Indexed(16)),
        None => Style::new().add_modifier(Modifier::DIM),
    }
}

/// A residue that differs from the target's: its own colour, or that of a
/// stop for the few in a protein that have none.
pub fn difference(alphabet: Alphabet, base: u8) -> Style {
    match residue(alphabet, base) {
        Style { bg: None, .. } => Style::new().bg(Color::Indexed(STOP)).fg(Color::Indexed(16)),
        style => style,
    }
}

/// A protein's stop where the target has none. The rare residues U and O,
/// which have no colour either, share it.
pub const STOP: u8 = 196;

/// Overview cells holding several different residues that are not the
/// target's, from those where the fewest differ to the most.
pub const SHADES: [u8; 4] = [97, 140, 183, 225];

/// Such a cell while there are no steps to shade it by.
pub const SEVERAL: u8 = SHADES[1];

/// A base with bases inserted just before it.
pub const INSERTION: Style = Style::new().bg(Color::Indexed(93)).fg(Color::Indexed(255));

/// The part of the whole-contig strip that the view shows.
pub const IN_VIEW: Style = Style::new().bg(Color::Indexed(238));

/// Stretches of a read that no placement covers, on its axis.
pub const UNALIGNED: Style = Style::new().bg(Color::Indexed(236));

/// A read's soft-clipped ends, zoomed out.
pub const CLIP: Style = Style::new().fg(Color::Indexed(244));

/// The coverage row's bars.
pub const DEPTH: Style = Style::new().fg(Color::Indexed(68));

/// A coverage bar over a column whose strongest departure from the
/// reference is `signal`: yellow, amber, orange and red as more of the
/// reads carry a SNP; light purple, then purple, for an indel; light
/// teal, then teal, for reads clipped there.
pub fn variant(signal: &seqpeeq_core::bam::Signal) -> Style {
    let f = signal.fraction;
    use seqpeeq_core::bam::SignalKind;
    let colour = match (signal.kind, f) {
        (SignalKind::Indel, f) if f >= 0.65 => 129,
        (SignalKind::Indel, _) => 183,
        (SignalKind::Clip, f) if f >= 0.65 => 37,
        (SignalKind::Clip, _) => 80,
        (SignalKind::Snp, f) if f >= 0.9 => 160,
        (SignalKind::Snp, f) if f >= 0.65 => 202,
        (SignalKind::Snp, f) if f >= 0.35 => 214,
        (SignalKind::Snp, _) => 226,
    };
    Style::new().fg(Color::Indexed(colour))
}

/// A cell of a zoomed-out read holding `mismatches` of its mismatches, or
/// an indel: tan, darker for more; purple for an indel.
pub fn tick(mismatches: u32, indel: bool) -> Style {
    let colour = match (indel, mismatches) {
        (true, _) => 135,
        (false, 0..=1) => 180,
        (false, 2..=4) => 137,
        (false, _) => 94,
    };
    Style::new().fg(Color::Indexed(colour))
}

/// A mismatching base's letter, coloured as the residue colours are.
pub fn base(base: u8) -> Style {
    match base.to_ascii_uppercase() {
        b'A' => Style::new().fg(Color::Indexed(71)),
        b'C' => Style::new().fg(Color::Indexed(68)),
        b'G' => Style::new().fg(Color::Indexed(178)),
        b'T' | b'U' => Style::new().fg(Color::Indexed(167)),
        _ => Style::new(),
    }
}

/// A read's colour, for what is unusual about it.
pub fn read(kind: crate::bam_view::ReadKind) -> Style {
    use crate::bam_view::ReadKind;
    match kind {
        ReadKind::Split => Style::new().fg(Color::Indexed(170)),
        ReadKind::MateElsewhere => Style::new().fg(Color::Indexed(208)),
        ReadKind::Improper => Style::new().fg(Color::Indexed(75)),
        ReadKind::Plain => Style::new(),
    }
}

/// The overview's blue ramp, from few residues matching their column's
/// conserved residue to all of them.
pub const RAMP: [u8; 5] = [189, 153, 111, 68, 24];

/// An overview cell of residues before the conserved residues are counted.
pub const UNCOUNTED: u8 = 245;

/// How an overview cell holding `tally` is drawn. A cell more than half
/// gaps has no colour; otherwise its background is the ramp's step for the
/// share of residues that match, or grey while nothing is `counted`.
pub fn overview(tally: Tally, counted: bool) -> Style {
    if tally.cells == 0 || tally.is_gappy() {
        return Style::new();
    }
    let colour = if counted {
        let step = (5 * tally.matches / tally.residues).min(4) as usize;
        RAMP[step]
    } else {
        UNCOUNTED
    };
    Style::new().bg(Color::Indexed(colour))
}

/// The ground of an overview in which only differences are coloured.
pub const QUIET: u8 = 236;

/// How an overview cell holding `mark` is drawn beside a target: in the
/// colour of the residue that differs, however few do, or in the one of
/// `shades` for how much differs if several do; otherwise grey, or without
/// colour if it is more than half gaps. A selection shows only where
/// nothing differs.
pub fn mark(alphabet: Alphabet, mark: Mark, shades: Option<Shades>, selected: bool) -> Style {
    match mark.differs {
        Differs::One(base) => difference(alphabet, base),
        Differs::Several => {
            let shade = shades.map_or(SEVERAL, |shades| SHADES[shades.step(mark.share())]);
            Style::new().bg(Color::Indexed(shade))
        }
        Differs::No if selected => SELECTED,
        Differs::No if mark.is_gappy() => Style::new(),
        Differs::No => Style::new().bg(Color::Indexed(QUIET)),
    }
}

/// The colors of clades, in the order they are given: far apart one after
/// another, and readable as text on a dark or a light ground.
pub const CLADES: [u8; 8] = [33, 208, 35, 170, 160, 37, 136, 99];

/// A clade's branches and names.
pub fn clade(color: crate::clades::CladeColor) -> Style {
    Style::new().fg(Color::Indexed(CLADES[color as usize % CLADES.len()]))
}

/// The gene track's exons and introns.
pub const GENE: Color = Color::Indexed(75);

/// A strand mark within a coding exon.
pub const GENE_MARK: Style = Style::new().bg(GENE).fg(Color::Indexed(16));

/// A gene's name on the gene track.
pub const GENE_LABEL: Color = Color::Indexed(252);

/// The backgrounds of alternate codons.
pub const CODON_A: Color = Color::Indexed(237);
pub const CODON_B: Color = Color::Indexed(239);

/// A codon's amino acid.
pub const AMINO: Style = Style::new().fg(Color::Indexed(255));

/// A methionine, which may start a protein.
pub const START: Style = Style::new()
    .fg(Color::Indexed(46))
    .add_modifier(Modifier::BOLD);

/// A stop codon.
pub const STOP_AA: Style = Style::new().bg(Color::Indexed(STOP)).fg(Color::Indexed(16));

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn overview_cells_step_up_the_ramp_with_matches() {
        let cell = |residues, matches| Tally {
            cells: 10,
            residues,
            matches,
        };
        let bg = |tally, counted| overview(tally, counted).bg;
        assert_eq!(bg(cell(10, 10), true), Some(Color::Indexed(RAMP[4])));
        assert_eq!(bg(cell(10, 1), true), Some(Color::Indexed(RAMP[0])));
        assert_eq!(bg(cell(10, 5), true), Some(Color::Indexed(RAMP[2])));
        assert_eq!(bg(cell(5, 5), false), Some(Color::Indexed(UNCOUNTED)));
        assert_eq!(bg(cell(4, 4), true), None, "more than half gaps");
        assert_eq!(bg(Tally::default(), true), None);
    }

    #[test]
    fn case_does_not_change_the_colour_and_gaps_have_none() {
        for alphabet in [Alphabet::Nucleotide, Alphabet::Protein] {
            assert_eq!(residue(alphabet, b'a'), residue(alphabet, b'A'));
            for gap in [b'-', b'.', b'?', b'X', 0xff] {
                assert_eq!(residue(alphabet, gap).bg, None, "{gap}");
            }
        }
        assert_eq!(
            residue(Alphabet::Nucleotide, b'U').bg,
            residue(Alphabet::Nucleotide, b'T').bg
        );
        assert_ne!(
            residue(Alphabet::Protein, b'K').bg,
            residue(Alphabet::Protein, b'D').bg
        );
    }
}
