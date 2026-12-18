//! BED lines, BED3 to BED12: 0-based half-open spans, read as 1-based
//! inclusive ones.

use super::{Feature, Kind, Parsed, Strand};

/// Read a BED line. An unnamed line is named by its span.
pub(crate) fn bed_line(line: &str) -> Result<Parsed, String> {
    let line = line.trim_end_matches(['\r', '\n']);
    if line.trim().is_empty()
        || line.starts_with('#')
        || line.starts_with("track")
        || line.starts_with("browser")
    {
        return Ok(Parsed::Skip);
    }
    let c: Vec<&str> = line.split('\t').collect();
    if c.len() < 3 {
        return Err(format!("3 columns or more expected, found {}", c.len()));
    }
    let number = |i: usize, what: &str| {
        c[i].trim()
            .parse::<u64>()
            .map_err(|_| format!("{what} '{}' is not a number", c[i]))
    };
    let (zero_start, end) = (number(1, "start")?, number(2, "end")?);
    if end < zero_start {
        return Err("end before start".to_string());
    }
    if end == zero_start {
        return Err("an empty span".to_string());
    }
    let seqid = c[0];
    let start = zero_start + 1;
    let name = match c.get(3).map(|s| s.trim()).filter(|s| !s.is_empty()) {
        Some(name) => name.to_string(),
        None => format!("{seqid}:{start}-{end}"),
    };
    let strand = c.get(5).map_or(Strand::Unknown, |s| Strand::of(s.trim()));
    let mut transcript = Feature::new(seqid, Kind::Transcript, start, end, strand);
    transcript.id = Some(name.clone());
    transcript.name = Some(name.clone());
    // Exons: the blocks, or the whole span.
    let mut exons = vec![(start, end)];
    if c.len() >= 12 {
        let list = |i: usize, what: &str| -> Result<Vec<u64>, String> {
            c[i].split(',')
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(|s| {
                    s.parse::<u64>()
                        .map_err(|_| format!("block {what} '{s}' is not a number"))
                })
                .collect()
        };
        let count = number(9, "block count")? as usize;
        let sizes = list(10, "size")?;
        let starts = list(11, "start")?;
        if sizes.len() != count || starts.len() != count {
            return Err(format!(
                "{count} blocks, but {} block sizes and {} block starts",
                sizes.len(),
                starts.len()
            ));
        }
        exons = starts
            .iter()
            .zip(&sizes)
            .filter(|(_, size)| **size > 0)
            .map(|(&s, &size)| (zero_start + s + 1, zero_start + s + size))
            .collect();
        exons.sort_unstable();
    }
    // The coding part: thickStart..thickEnd, within the exons.
    let mut cds = Vec::new();
    if c.len() >= 8 {
        let (thick_start, thick_end) = (number(6, "thickStart")?, number(7, "thickEnd")?);
        if thick_end > thick_start {
            let (a, b) = (thick_start + 1, thick_end);
            cds = exons
                .iter()
                .filter_map(|&(s, e)| {
                    let (s, e) = (s.max(a), e.min(b));
                    (s <= e).then_some((s, e))
                })
                .collect();
        }
    }
    let mut features = vec![transcript];
    let part = |kind: Kind, (s, e): (u64, u64)| {
        let mut f = Feature::new(seqid, kind, s, e, strand);
        f.parents = vec![name.clone()];
        if kind == Kind::Cds {
            f.phase = Some(0);
        }
        f
    };
    features.extend(exons.into_iter().map(|span| part(Kind::Exon, span)));
    features.extend(cds.into_iter().map(|span| part(Kind::Cds, span)));
    Ok(Parsed::Blocks(features))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn blocks(line: &str) -> Vec<Feature> {
        match bed_line(line).unwrap() {
            Parsed::Blocks(b) => b,
            other => panic!("not blocks: {other:?}"),
        }
    }

    fn spans(features: &[Feature], kind: Kind) -> Vec<(u64, u64)> {
        features
            .iter()
            .filter(|f| f.kind == kind)
            .map(|f| (f.start, f.end))
            .collect()
    }

    #[test]
    fn bed12_blocks() {
        let b = blocks("c1\t99\t500\tT1\t0\t-\t149\t450\t0\t2\t100,101,\t0,300,");
        let t = &b[0];
        assert_eq!(t.kind, Kind::Transcript);
        assert_eq!((t.start, t.end), (100, 500));
        assert_eq!(t.strand, Strand::Reverse);
        assert_eq!(t.id.as_deref(), Some("T1"));
        assert_eq!(t.name.as_deref(), Some("T1"));
        assert_eq!(spans(&b, Kind::Exon), [(100, 199), (400, 500)]);
        assert_eq!(spans(&b, Kind::Cds), [(150, 199), (400, 450)]);
        assert!(
            b.iter()
                .filter(|f| f.kind == Kind::Cds)
                .all(|f| f.phase == Some(0))
        );
        assert!(
            b[1..]
                .iter()
                .all(|f| f.parents == ["T1"] && f.seqid == "c1")
        );
    }

    #[test]
    fn bed_without_a_thick_part_has_no_cds() {
        let b = blocks("c1\t99\t500\tT1\t0\t+\t500\t500");
        assert_eq!(spans(&b, Kind::Exon), [(100, 500)]);
        assert!(spans(&b, Kind::Cds).is_empty());
        let b = blocks("c1\t99\t500\tT1\t0\t+\t199\t300");
        assert_eq!(spans(&b, Kind::Cds), [(200, 300)]);
    }

    #[test]
    fn bed3_unnamed() {
        let b = blocks("c1\t0\t10");
        assert_eq!(b.len(), 2);
        assert_eq!(b[0].name.as_deref(), Some("c1:1-10"));
        assert_eq!(b[0].strand, Strand::Unknown);
        assert_eq!(spans(&b, Kind::Exon), [(1, 10)]);
        assert!(spans(&b, Kind::Cds).is_empty());
    }

    #[test]
    fn bed_headers_and_bad_lines() {
        for line in ["track name=x", "browser position c1", "# c", ""] {
            assert_eq!(bed_line(line).unwrap(), Parsed::Skip);
        }
        assert_eq!(
            bed_line("c1\t10").unwrap_err(),
            "3 columns or more expected, found 2"
        );
        assert_eq!(bed_line("c1\t10\t5").unwrap_err(), "end before start");
        assert!(bed_line("c1\tx\t5").unwrap_err().contains("start"));
        assert!(
            bed_line("c1\t0\t500\tT\t0\t+\t0\t500\t0\t2\t100\t0,300")
                .unwrap_err()
                .contains("block")
        );
    }
}
