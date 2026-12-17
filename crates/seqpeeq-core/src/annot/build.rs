//! Assembling the lines of an annotation file into genes and their
//! transcripts, on the BAM's contigs.

use super::*;

/// A gene as read so far.
#[derive(Default)]
struct GeneB {
    name: Option<String>,
    seqid: Option<u32>,
    strand: Option<Strand>,
    span: Option<(u64, u64)>,
    biotype: Option<String>,
    order: usize,
}

/// A transcript as read so far: declared by a transcript line, or only
/// named as the parent of exons and coding pieces.
#[derive(Default)]
struct TxB {
    /// The id shown, when it differs from the key (BED).
    id: Option<String>,
    name: Option<String>,
    gene: Option<String>,
    seqid: Option<u32>,
    strand: Option<Strand>,
    span: Option<(u64, u64)>,
    biotype: Option<String>,
    mane: bool,
    canonical: bool,
    declared: bool,
    exons: Vec<(u64, u64)>,
    /// Coding pieces: span, phase, and which of `groups` they belong to.
    cds: Vec<(u64, u64, Option<u8>, Option<usize>)>,
    /// The ids and names of the coding sequences among `cds`: more than
    /// one when several coding sequences sit under a gene directly (NCBI's
    /// viruses and prokaryotes).
    groups: Vec<(String, Option<String>)>,
    stops: Vec<(u64, u64)>,
    /// The `transl_table` its coding pieces name.
    table: Option<u32>,
    order: usize,
}

/// A feature of no kind seqpeeq knows that has an id and a parent: a
/// transcript (NCBI's `Y_RNA`, `vault_RNA` …) if exons name it.
struct OtherB {
    parent: String,
    name: Option<String>,
    seqid: u32,
    strand: Strand,
    span: (u64, u64),
    biotype: Option<String>,
}

/// Lines read into genes and transcripts, then [`Builder::finish`]ed on the
/// BAM's contigs.
pub(super) struct Builder<'a> {
    contigs: &'a [Contig],
    seqids: Vec<String>,
    seqid_of: HashMap<String, u32>,
    genes: HashMap<String, GeneB>,
    txs: HashMap<String, TxB>,
    others: HashMap<String, OtherB>,
    order: usize,
    skipped: u64,
    first_bad: Option<(u64, String)>,
}

fn widen(span: &mut Option<(u64, u64)>, start: u64, end: u64) {
    *span = Some(match *span {
        Some((s, e)) => (s.min(start), e.max(end)),
        None => (start, end),
    });
}

fn plural(n: usize, what: &str) -> String {
    format!(
        "{} {what}{}",
        grouped(n as u64),
        if n == 1 { "" } else { "s" }
    )
}

impl<'a> Builder<'a> {
    pub(super) fn new(contigs: &'a [Contig]) -> Builder<'a> {
        Builder {
            contigs,
            seqids: Vec::new(),
            seqid_of: HashMap::new(),
            genes: HashMap::new(),
            txs: HashMap::new(),
            others: HashMap::new(),
            order: 0,
            skipped: 0,
            first_bad: None,
        }
    }

    /// Take in line `n`. Returns false once no more features can follow.
    pub(super) fn line(&mut self, format: Format, line: &str, n: u64) -> bool {
        let parsed = match format {
            Format::Gff3 => gff3_line(line),
            Format::Gtf => gtf_line(line),
            Format::Bed => bed_line(line),
        };
        match parsed {
            Ok(Parsed::Feature(f)) if format == Format::Gff3 => self.gff3(*f, n),
            Ok(Parsed::Feature(f)) => self.gtf(*f),
            Ok(Parsed::Blocks(blocks)) => self.bed(blocks, n),
            Ok(Parsed::Skip) => {}
            Ok(Parsed::End) => return false,
            Err(why) => {
                self.skipped += 1;
                self.first_bad.get_or_insert((n, why));
            }
        }
        true
    }

    fn seqid(&mut self, name: &str) -> u32 {
        if let Some(&i) = self.seqid_of.get(name) {
            return i;
        }
        let i = self.seqids.len() as u32;
        self.seqids.push(name.to_string());
        self.seqid_of.insert(name.to_string(), i);
        i
    }

    fn gene(&mut self, key: &str) -> &mut GeneB {
        if !self.genes.contains_key(key) {
            self.order += 1;
            let gene = GeneB {
                order: self.order,
                ..GeneB::default()
            };
            self.genes.insert(key.to_string(), gene);
        }
        self.genes.get_mut(key).expect("just added")
    }

    fn tx(&mut self, key: &str) -> &mut TxB {
        if !self.txs.contains_key(key) {
            self.order += 1;
            let tx = TxB {
                order: self.order,
                ..TxB::default()
            };
            self.txs.insert(key.to_string(), tx);
        }
        self.txs.get_mut(key).expect("just added")
    }

    /// An exon, coding piece or stop codon of the transcript `key`.
    fn part(&mut self, key: &str, f: &Feature, seqid: u32) {
        let tx = self.tx(key);
        tx.seqid.get_or_insert(seqid);
        if f.strand != Strand::Unknown {
            tx.strand.get_or_insert(f.strand);
        }
        match f.kind {
            Kind::Exon => tx.exons.push((f.start, f.end)),
            Kind::Cds => {
                let group =
                    f.id.as_ref()
                        .map(|id| match tx.groups.iter().position(|(g, _)| g == id) {
                            Some(i) => i,
                            None => {
                                tx.groups.push((id.clone(), f.name.clone()));
                                tx.groups.len() - 1
                            }
                        });
                tx.cds.push((f.start, f.end, f.phase, group));
                if f.table.is_some() {
                    tx.table = tx.table.or(f.table);
                }
            }
            Kind::StopCodon => tx.stops.push((f.start, f.end)),
            _ => {}
        }
    }

    fn tags(tx: &mut TxB, tags: &[String]) {
        for tag in tags {
            match tag.as_str() {
                "MANE_Select" => tx.mane = true,
                "Ensembl_canonical" => tx.canonical = true,
                _ => {}
            }
        }
    }

    fn gff3(&mut self, f: Feature, n: u64) {
        let seqid = self.seqid(&f.seqid);
        let key = f.id.clone().unwrap_or_else(|| format!("\0{n}"));
        match f.kind {
            Kind::Gene => {
                let gene = self.gene(&key);
                gene.name = f.name;
                gene.seqid = Some(seqid);
                gene.strand = Some(f.strand);
                widen(&mut gene.span, f.start, f.end);
                gene.biotype = f.biotype;
            }
            Kind::Transcript => {
                let tx = self.tx(&key);
                tx.declared = true;
                tx.name = f.name;
                tx.gene = f.parents.into_iter().next();
                tx.seqid = Some(seqid);
                tx.strand = Some(f.strand);
                widen(&mut tx.span, f.start, f.end);
                tx.biotype = f.biotype;
                Self::tags(tx, &f.tags);
            }
            Kind::Exon | Kind::Cds | Kind::StopCodon => {
                for parent in &f.parents {
                    self.part(parent, &f, seqid);
                }
                // A coding piece with no parent stands for a gene of its
                // own, as Prokka writes them: its lines share its id.
                if let (true, Some(id)) = (f.parents.is_empty(), &f.id) {
                    let name = f
                        .name
                        .clone()
                        .or_else(|| f.gene_name.clone())
                        .or_else(|| f.locus_tag.clone());
                    let tx = self.tx(id);
                    if tx.name.is_none() {
                        tx.name = name;
                    }
                    let id = id.clone();
                    let mut piece = f;
                    piece.id = None;
                    self.part(&id, &piece, seqid);
                }
            }
            Kind::Other => {
                if let (Some(id), Some(parent)) = (f.id, f.parents.into_iter().next()) {
                    self.others.insert(
                        id,
                        OtherB {
                            parent,
                            name: f.name.or(f.gene_name),
                            seqid,
                            strand: f.strand,
                            span: (f.start, f.end),
                            biotype: f.biotype,
                        },
                    );
                }
            }
        }
    }

    fn gtf(&mut self, f: Feature) {
        let seqid = self.seqid(&f.seqid);
        if let Some(gene_id) = &f.gene_id {
            let gene = self.gene(gene_id);
            gene.seqid.get_or_insert(seqid);
            if f.strand != Strand::Unknown {
                gene.strand.get_or_insert(f.strand);
            }
            if gene.name.is_none() {
                gene.name = f.gene_name.clone();
            }
            if gene.biotype.is_none() {
                gene.biotype = f.biotype.clone();
            }
            if f.kind == Kind::Gene {
                widen(&mut gene.span, f.start, f.end);
            }
        }
        let Some(tx_id) = &f.transcript_id else {
            return;
        };
        let tx = self.tx(tx_id);
        if tx.gene.is_none() {
            tx.gene = f.gene_id.clone();
        }
        if tx.name.is_none() {
            tx.name = f.transcript_name.clone();
        }
        Self::tags(tx, &f.tags);
        if f.kind == Kind::Transcript {
            tx.declared = true;
            tx.seqid = Some(seqid);
            tx.strand = Some(f.strand);
            widen(&mut tx.span, f.start, f.end);
        } else {
            self.part(tx_id, &f, seqid);
        }
    }

    /// A BED line: one gene with one transcript, however its name repeats.
    fn bed(&mut self, blocks: Vec<Feature>, n: u64) {
        let Some(head) = blocks.first() else {
            return;
        };
        let seqid = self.seqid(&head.seqid);
        let key = format!("\0{n}");
        let gene = self.gene(&key);
        gene.name = head.name.clone();
        gene.seqid = Some(seqid);
        gene.strand = Some(head.strand);
        widen(&mut gene.span, head.start, head.end);
        let tx = self.tx(&key);
        tx.declared = true;
        tx.id = head.id.clone();
        tx.name = head.name.clone();
        tx.gene = Some(key.clone());
        tx.seqid = Some(seqid);
        tx.strand = Some(head.strand);
        widen(&mut tx.span, head.start, head.end);
        for part in &blocks[1..] {
            self.part(&key, part, seqid);
        }
    }

    /// The BAM contig a file's sequence name is, if any: the same name, or
    /// with `chr` added or taken away, or the mitochondrion by its other
    /// names.
    fn contig_of(index: &HashMap<&str, usize>, name: &str) -> Option<usize> {
        if let Some(&i) = index.get(name) {
            return Some(i);
        }
        let other = match name.strip_prefix("chr") {
            Some(bare) => bare.to_string(),
            None => format!("chr{name}"),
        };
        if let Some(&i) = index.get(other.as_str()) {
            return Some(i);
        }
        if matches!(name, "chrM" | "chrMT" | "MT" | "M") {
            return ["chrM", "chrMT", "MT", "M"]
                .iter()
                .find_map(|n| index.get(n).copied());
        }
        None
    }

    /// The genes, on the BAM's contigs.
    pub(super) fn finish(mut self, path: &Path) -> Result<Annotations> {
        let index: HashMap<&str, usize> = self
            .contigs
            .iter()
            .enumerate()
            .map(|(i, c)| (c.name.as_str(), i))
            .collect();
        let contig_of: Vec<Option<usize>> = self
            .seqids
            .iter()
            .map(|name| Self::contig_of(&index, name))
            .collect();
        // Transcripts to their genes. A transcript naming no gene stands in
        // for one; pieces under a gene itself (NCBI's prokaryotes) make a
        // transcript keyed like the gene.
        let mut members: HashMap<String, Vec<(String, TxB)>> = HashMap::new();
        let mut txs: Vec<(String, TxB)> = std::mem::take(&mut self.txs).into_iter().collect();
        txs.sort_by_key(|(_, tx)| tx.order);
        // Features of other kinds that exons name are transcripts.
        for (key, tx) in &mut txs {
            if tx.declared {
                continue;
            }
            if let Some(other) = self.others.remove(key.as_str()) {
                tx.declared = true;
                tx.gene = Some(other.parent);
                tx.name = tx.name.take().or(other.name);
                tx.seqid = Some(other.seqid);
                tx.strand = Some(other.strand);
                widen(&mut tx.span, other.span.0, other.span.1);
                tx.biotype = tx.biotype.take().or(other.biotype);
            }
        }
        // A transcript whose parent is a transcript (a miRNA under its
        // primary transcript) belongs to that one's gene.
        let parent_of: HashMap<String, Option<String>> = txs
            .iter()
            .map(|(key, tx)| (key.clone(), tx.gene.clone()))
            .collect();
        for (_, tx) in &mut txs {
            for _ in 0..8 {
                let Some(parent) = tx.gene.as_ref() else {
                    break;
                };
                if self.genes.contains_key(parent) {
                    break;
                }
                match parent_of.get(parent) {
                    Some(Some(up)) if up != parent => tx.gene = Some(up.clone()),
                    _ => break,
                }
            }
        }
        // Several coding sequences under a gene directly, told apart by
        // their ids, are transcripts of their own.
        let mut split: Vec<(String, TxB)> = Vec::with_capacity(txs.len());
        for (key, tx) in txs {
            if tx.declared || tx.groups.len() < 2 || !self.genes.contains_key(&key) {
                split.push((key, tx));
                continue;
            }
            for (i, (id, name)) in tx.groups.iter().enumerate() {
                let part = TxB {
                    name: name.clone(),
                    gene: Some(key.clone()),
                    seqid: tx.seqid,
                    strand: tx.strand,
                    declared: true,
                    cds: tx.cds.iter().filter(|p| p.3 == Some(i)).copied().collect(),
                    table: tx.table,
                    order: tx.order,
                    ..TxB::default()
                };
                split.push((id.clone(), part));
            }
        }
        for (key, tx) in split {
            let gene_key = tx.gene.clone().unwrap_or_else(|| key.clone());
            let named = (gene_key == key).then(|| tx.name.clone()).flatten();
            let gene = self.gene(&gene_key);
            if gene.name.is_none() {
                gene.name = named;
            }
            if gene.seqid.is_none() {
                gene.seqid = tx.seqid;
            }
            if gene.strand.is_none() {
                gene.strand = tx.strand;
            }
            members.entry(gene_key).or_default().push((key, tx));
        }
        let mut dropped: Vec<(u32, usize)> = Vec::new();
        let mut genes: Vec<(usize, Gene)> = Vec::new();
        let mut keyed: Vec<(String, GeneB)> = std::mem::take(&mut self.genes).into_iter().collect();
        keyed.sort_by_key(|(_, g)| g.order);
        for (key, g) in keyed {
            let Some(seqid) = g.seqid else {
                continue;
            };
            let Some(contig) = contig_of[seqid as usize] else {
                match dropped.iter_mut().find(|(s, _)| *s == seqid) {
                    Some((_, n)) => *n += 1,
                    None => dropped.push((seqid, 1)),
                }
                continue;
            };
            let length = self.contigs[contig].length;
            let order = g.order;
            let parts = members.remove(&key).unwrap_or_default();
            let mito = is_mito(&self.contigs[contig].name) || is_mito(&self.seqids[seqid as usize]);
            if let Some(gene) = gene_of(key, g, parts, contig, length, mito) {
                genes.push((order, gene));
            }
        }
        genes.sort_by_key(|(order, g)| (g.contig, g.start, *order));
        let genes: Vec<Gene> = genes.into_iter().map(|(_, g)| g).collect();

        let mut notes = Vec::new();
        if !dropped.is_empty() {
            let count: usize = dropped.iter().map(|(_, n)| n).sum();
            let mut names: Vec<&str> = dropped
                .iter()
                .take(3)
                .map(|&(s, _)| self.seqids[s as usize].as_str())
                .collect();
            if dropped.len() > 3 {
                names.push("…");
            }
            if genes.is_empty() {
                return Err(Error::Format {
                    path: path.to_path_buf(),
                    message: format!(
                        "no gene is on a contig of the BAM; the file's contigs include {}",
                        names.join(", ")
                    ),
                });
            }
            notes.push(format!(
                "{} on {} the BAM lacks: {}",
                plural(count, "gene"),
                plural(dropped.len(), "contig"),
                names.join(", ")
            ));
        }
        let bad = self
            .first_bad
            .as_ref()
            .map(|(n, why)| format!("line {}: {why}", grouped(*n)));
        if genes.is_empty() {
            let mut message = "no genes found".to_string();
            if let Some(bad) = bad {
                message.push_str("; ");
                message.push_str(&bad);
            }
            return Err(Error::Format {
                path: path.to_path_buf(),
                message,
            });
        }
        if let Some(bad) = bad {
            notes.push(format!(
                "skipped {}; {bad}",
                plural(self.skipped as usize, "line")
            ));
        }
        let names = self.contigs.iter().map(|c| c.name.clone()).collect();
        Ok(Annotations::indexed(path, genes, names, notes))
    }
}

/// Spans sorted, and those that touch or overlap joined.
fn joined(mut spans: Vec<(u64, u64)>) -> Vec<(u64, u64)> {
    spans.sort_unstable();
    let mut out: Vec<(u64, u64)> = Vec::with_capacity(spans.len());
    for (s, e) in spans {
        match out.last_mut() {
            Some(last) if s <= last.1 + 1 => last.1 = last.1.max(e),
            _ => out.push((s, e)),
        }
    }
    out
}

/// Spans sorted, and those that touch joined. Overlapping ones stay apart:
/// a coding sequence that slips back a base (a programmed frameshift)
/// reads that base twice.
fn touching(mut spans: Vec<(u64, u64)>) -> Vec<(u64, u64)> {
    spans.sort_unstable();
    let mut out: Vec<(u64, u64)> = Vec::with_capacity(spans.len());
    for (s, e) in spans {
        match out.last_mut() {
            Some(last) if s == last.1 + 1 => last.1 = e,
            _ => out.push((s, e)),
        }
    }
    out
}

/// Spans cut to a contig of `length` bases; those past its end dropped.
fn cut(spans: Vec<(u64, u64)>, length: u64) -> Vec<(u64, u64)> {
    spans
        .into_iter()
        .filter(|&(s, _)| s <= length)
        .map(|(s, e)| (s, e.min(length)))
        .collect()
}

/// A transcript from what was read of it, or none if it has no span.
/// Whether a contig is called as a mitochondrion is.
fn is_mito(name: &str) -> bool {
    matches!(
        name.to_ascii_lowercase().as_str(),
        "chrm" | "chrmt" | "mt" | "m" | "mito" | "mitochondrion"
    )
}

/// The genetic code a transcript naming `table` is read in: the standard
/// code by default, but none (no amino acids) for a table seqpeeq lacks
/// or for a mitochondrion's genes naming none, whose code is not standard.
fn code_of(table: Option<u32>, mito: bool) -> Option<GeneticCode> {
    match table {
        Some(table) => GeneticCode::of_table(table),
        None if mito => None,
        None => Some(GeneticCode::Standard),
    }
}

fn transcript_of(
    key: String,
    tx: TxB,
    strand: Strand,
    length: u64,
    mito: bool,
) -> Option<Transcript> {
    let strand = tx.strand.unwrap_or(strand);
    let mut pieces = tx.cds;
    pieces.sort_unstable_by_key(|&(s, e, _, _)| (s, e));
    pieces.dedup_by_key(|p| (p.0, p.1));
    // The phase of the 5'-most piece, unless the contig's end cut it off.
    let phase = match strand {
        Strand::Forward => pieces.first().filter(|p| p.0 <= length).and_then(|p| p.2),
        Strand::Reverse => pieces.last().filter(|p| p.1 <= length).and_then(|p| p.2),
        Strand::Unknown => None,
    };
    let mut cds: Vec<(u64, u64)> = pieces.iter().map(|&(s, e, _, _)| (s, e)).collect();
    // A stop codon outside the coding sequence (GTF's) joins it; one the
    // coding sequence already holds (GFF3's) adds nothing.
    for (s, e) in tx.stops {
        if !cds.iter().any(|&(a, b)| a <= e && s <= b) {
            cds.push((s, e));
        }
    }
    let cds = cut(touching(cds), length);
    let mut exons = cut(joined(tx.exons), length);
    if exons.is_empty() {
        exons = cds.clone();
    }
    let mut span = tx.span;
    for &(s, e) in exons.iter().chain(&cds) {
        widen(&mut span, s, e);
    }
    let (start, end) = span?;
    if start > length {
        return None;
    }
    let end = end.min(length);
    if exons.is_empty() {
        exons = vec![(start, end)];
    }
    let id = tx.id.unwrap_or(key);
    let code = code_of(tx.table, mito);
    Some(Transcript {
        name: tx.name.unwrap_or_else(|| id.clone()),
        id,
        start,
        end,
        strand,
        exons,
        phase: if cds.is_empty() { None } else { phase },
        cds,
        biotype: tx.biotype,
        mane: tx.mane,
        canonical: tx.canonical,
        code,
    })
}

/// A gene on `contig` from what was read of it and its transcripts, with
/// its main transcript chosen.
fn gene_of(
    key: String,
    g: GeneB,
    parts: Vec<(String, TxB)>,
    contig: usize,
    length: u64,
    mito: bool,
) -> Option<Gene> {
    let strand = g.strand.unwrap_or(Strand::Unknown);
    // Keys made up for lines with no id start with a NUL.
    let generated = key.starts_with('\0');
    let mut transcripts: Vec<Transcript> = Vec::new();
    for (tx_key, mut tx) in parts {
        // Pieces under the gene itself: a transcript named like the gene.
        if tx_key == key && !tx.declared {
            tx.name = tx.name.or_else(|| g.name.clone());
        }
        let tx_key = match (tx_key.starts_with('\0'), &tx.name) {
            (true, Some(name)) if tx.id.is_none() => name.clone(),
            _ => tx_key,
        };
        transcripts.extend(transcript_of(tx_key, tx, strand, length, mito));
    }
    let mut span = g.span;
    for t in &transcripts {
        widen(&mut span, t.start, t.end);
    }
    let (start, end) = span?;
    if start > length {
        return None;
    }
    let end = end.min(length);
    let name = match &g.name {
        Some(name) => name.clone(),
        None if !generated => key.clone(),
        None => transcripts
            .first()
            .map_or_else(|| format!("{start}-{end}"), |t| t.name.clone()),
    };
    let id = if generated { name.clone() } else { key };
    if transcripts.is_empty() {
        transcripts.push(Transcript {
            id: id.clone(),
            name: name.clone(),
            start,
            end,
            strand,
            exons: vec![(start, end)],
            cds: Vec::new(),
            phase: None,
            biotype: g.biotype.clone(),
            mane: false,
            canonical: false,
            code: code_of(None, mito),
        });
    }
    // MANE Select, else Ensembl canonical, else the longest coding
    // sequence, else the longest exons; ties to the first.
    let rank = |t: &Transcript| (t.mane, t.canonical, t.cds_length(), t.exon_length());
    let mut main = 0;
    for (i, t) in transcripts.iter().enumerate() {
        if rank(t) > rank(&transcripts[main]) {
            main = i;
        }
    }
    Some(Gene {
        id,
        name,
        contig,
        start,
        end,
        strand,
        biotype: g.biotype,
        transcripts,
        main,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam::Contig;

    fn contigs(names: &[(&str, u64)]) -> Vec<Contig> {
        names
            .iter()
            .map(|&(name, length)| Contig {
                name: name.to_string(),
                length,
                mapped: None,
                unmapped: None,
            })
            .collect()
    }

    fn c1() -> Vec<Contig> {
        contigs(&[("c1", 100_000), ("c2", 100_000)])
    }

    fn gff(text: &str) -> Annotations {
        Annotations::from_text("a.gff3", text, Format::Gff3, &c1()).unwrap()
    }

    fn gene<'a>(a: &'a Annotations, name: &str) -> &'a Gene {
        a.genes().iter().find(|g| g.name == name).unwrap()
    }

    const TWO_GENES: &str = "\
##gff-version 3
c1\t.\tgene\t100\t900\t.\t+\t.\tID=G1;Name=ABC;biotype=protein_coding
c1\t.\tmRNA\t100\t900\t.\t+\t.\tID=T1;Parent=G1;Name=ABC-201
c1\t.\texon\t500\t900\t.\t+\t.\tParent=T1
c1\t.\texon\t100\t300\t.\t+\t.\tParent=T1
c1\t.\tCDS\t150\t300\t.\t+\t1\tParent=T1
c1\t.\tCDS\t500\t600\t.\t+\t0\tParent=T1
c1\t.\tmRNA\t200\t800\t.\t+\t.\tID=T2;Parent=G1;Name=ABC-202;tag=MANE_Select
c1\t.\texon\t200\t800\t.\t+\t.\tParent=T2
c1\t.\tCDS\t210\t300\t.\t+\t0\tParent=T2
c2\t.\tgene\t10\t90\t.\t-\t.\tID=G2;Name=XYZ
c2\t.\tmRNA\t10\t90\t.\t-\t.\tID=T3;Parent=G2;Name=XYZ-201
c2\t.\texon\t10\t90\t.\t-\t.\tParent=T3
c2\t.\tCDS\t10\t40\t.\t-\t0\tParent=T3
c2\t.\tCDS\t50\t80\t.\t-\t2\tParent=T3
";

    #[test]
    fn gff3_genes_with_transcripts() {
        let a = gff(TWO_GENES);
        assert_eq!(a.genes().len(), 2);
        let abc = gene(&a, "ABC");
        assert_eq!((abc.contig, abc.start, abc.end), (0, 100, 900));
        assert_eq!(abc.strand, Strand::Forward);
        assert_eq!(abc.biotype.as_deref(), Some("protein_coding"));
        assert_eq!(abc.transcripts.len(), 2);
        assert_eq!(abc.transcripts[abc.main].name, "ABC-202");
        let t1 = abc.transcripts.iter().find(|t| t.id == "T1").unwrap();
        assert_eq!(t1.exons, [(100, 300), (500, 900)]);
        assert_eq!(t1.cds, [(150, 300), (500, 600)]);
        assert_eq!(t1.phase, Some(1));
        let xyz = gene(&a, "XYZ");
        assert_eq!(xyz.contig, 1);
        // Reverse: the 5'-most piece is the highest.
        assert_eq!(xyz.transcripts[0].phase, Some(2));
    }

    #[test]
    fn main_falls_back() {
        let text = |tags: [&str; 3]| {
            format!(
                "c1\t.\tgene\t1\t900\t.\t+\t.\tID=G\n\
                 c1\t.\tmRNA\t1\t900\t.\t+\t.\tID=A;Parent=G{}\n\
                 c1\t.\texon\t1\t900\t.\t+\t.\tParent=A\n\
                 c1\t.\tCDS\t1\t30\t.\t+\t0\tParent=A\n\
                 c1\t.\tmRNA\t1\t300\t.\t+\t.\tID=B;Parent=G{}\n\
                 c1\t.\texon\t1\t300\t.\t+\t.\tParent=B\n\
                 c1\t.\tCDS\t1\t90\t.\t+\t0\tParent=B\n\
                 c1\t.\tmRNA\t1\t300\t.\t+\t.\tID=C;Parent=G{}\n\
                 c1\t.\texon\t1\t300\t.\t+\t.\tParent=C\n\
                 c1\t.\tCDS\t1\t90\t.\t+\t0\tParent=C\n",
                tags[0], tags[1], tags[2]
            )
        };
        let main = |t: &str| {
            let a = gff(t);
            let g = &a.genes()[0];
            g.transcripts[g.main].id.clone()
        };
        // Longest CDS, ties to the first.
        assert_eq!(main(&text(["", "", ""])), "B");
        assert_eq!(main(&text([";tag=Ensembl_canonical", "", ""])), "A");
        assert_eq!(
            main(&text([";tag=Ensembl_canonical", "", ";tag=MANE_Select"])),
            "C"
        );
        // No CDS anywhere: the longest exons.
        let plain = "c1\t.\tgene\t1\t900\t.\t+\t.\tID=G\n\
                     c1\t.\ttranscript\t1\t300\t.\t+\t.\tID=A;Parent=G\n\
                     c1\t.\texon\t1\t300\t.\t+\t.\tParent=A\n\
                     c1\t.\ttranscript\t1\t900\t.\t+\t.\tID=B;Parent=G\n\
                     c1\t.\texon\t1\t900\t.\t+\t.\tParent=B\n";
        assert_eq!(main(plain), "B");
    }

    #[test]
    fn children_before_parents() {
        let mut lines: Vec<&str> = TWO_GENES.lines().collect();
        lines.reverse();
        let reversed = lines.join("\n");
        let (a, b) = (gff(TWO_GENES), gff(&reversed));
        let shape = |a: &Annotations| {
            let mut genes: Vec<_> = a
                .genes()
                .iter()
                .map(|g| {
                    let mut ts: Vec<_> = g
                        .transcripts
                        .iter()
                        .map(|t| (t.id.clone(), t.exons.clone(), t.cds.clone(), t.phase))
                        .collect();
                    ts.sort();
                    (
                        g.name.clone(),
                        g.start,
                        g.end,
                        g.transcripts[g.main].id.clone(),
                        ts,
                    )
                })
                .collect();
            genes.sort();
            genes
        };
        assert_eq!(shape(&a), shape(&b));
    }

    #[test]
    fn ncbi_prokaryote_cds_under_gene() {
        let a = gff(
            "c1\tRefSeq\tgene\t100\t399\t.\t+\t.\tID=gene-x;Name=dnaA;gene_biotype=protein_coding\n\
             c1\tProtein Homology\tCDS\t100\t399\t.\t+\t0\tID=cds-x;Parent=gene-x;Name=WP_1\n",
        );
        let g = &a.genes()[0];
        assert_eq!(g.name, "dnaA");
        assert_eq!(g.transcripts.len(), 1);
        let t = &g.transcripts[0];
        assert_eq!(t.name, "dnaA");
        assert_eq!(t.cds, [(100, 399)]);
        assert_eq!(t.exons, [(100, 399)]);
        assert_eq!(t.phase, Some(0));
    }

    #[test]
    fn gtf_implied_genes_and_stop_codon() {
        let gtf = "\
c1\t.\texon\t100\t300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"ABC\"; transcript_name \"ABC-201\"; gene_type \"protein_coding\";
c1\t.\tCDS\t100\t198\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1\";
c1\t.\tstop_codon\t199\t201\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1\";
c1\t.\texon\t1000\t1300\t.\t-\t.\tgene_id \"G2\"; transcript_id \"T2\";
c1\t.\tCDS\t1103\t1200\t.\t-\t0\tgene_id \"G2\"; transcript_id \"T2\";
c1\t.\tstop_codon\t1100\t1102\t.\t-\t0\tgene_id \"G2\"; transcript_id \"T2\";
";
        let a = Annotations::from_text("a.gtf", gtf, Format::Gtf, &c1()).unwrap();
        let abc = gene(&a, "ABC");
        assert_eq!(abc.biotype.as_deref(), Some("protein_coding"));
        assert_eq!((abc.start, abc.end), (100, 300));
        let t = &abc.transcripts[0];
        assert_eq!(t.name, "ABC-201");
        assert_eq!(t.cds, [(100, 201)]);
        // Named by its id when it has no name.
        let g2 = gene(&a, "G2");
        assert_eq!(g2.transcripts[0].name, "T2");
        assert_eq!(g2.transcripts[0].cds, [(1100, 1200)]);
        assert_eq!(g2.strand, Strand::Reverse);
    }

    #[test]
    fn bed_one_gene_per_line() {
        let bed = "c1\t99\t500\tT1\t0\t+\t149\t450\t0\t2\t100,101,\t0,300,\n\
                   c1\t99\t500\tT1\t0\t+\t149\t450\t0\t2\t100,101,\t0,300,\n";
        let a = Annotations::from_text("a.bed", bed, Format::Bed, &c1()).unwrap();
        assert_eq!(a.genes().len(), 2);
        for g in a.genes() {
            assert_eq!(g.name, "T1");
            assert_eq!(g.transcripts.len(), 1);
            assert_eq!(g.main, 0);
            assert_eq!(g.transcripts[0].exons, [(100, 199), (400, 500)]);
        }
    }

    #[test]
    fn contig_names_match_with_or_without_chr() {
        let bam = contigs(&[("chr1", 1000), ("MT", 1000)]);
        let text = "1\t.\tgene\t1\t9\t.\t+\t.\tID=a\n\
                    chrM\t.\tgene\t1\t9\t.\t+\t.\tID=b\n\
                    scaffold_9\t.\tgene\t1\t9\t.\t+\t.\tID=c\n";
        let a = Annotations::from_text("a.gff3", text, Format::Gff3, &bam).unwrap();
        assert_eq!(a.genes().len(), 2);
        assert_eq!(gene(&a, "a").contig, 0);
        assert_eq!(gene(&a, "b").contig, 1);
        assert!(
            a.summary()
                .contains("1 gene on 1 contig the BAM lacks: scaffold_9"),
            "{}",
            a.summary()
        );
    }

    #[test]
    fn nothing_on_bam_contigs_is_an_error() {
        let text: String = (1..=5)
            .map(|i| format!("scaffold_{i}\t.\tgene\t1\t9\t.\t+\t.\tID=g{i}\n"))
            .collect();
        let error = Annotations::from_text("a.gff3", &text, Format::Gff3, &c1())
            .err()
            .unwrap()
            .to_string();
        assert!(error.contains("no gene"), "{error}");
        assert!(error.contains("scaffold_1"), "{error}");
    }

    #[test]
    fn bad_lines_are_skipped_and_counted() {
        let text = "c1\t.\tgene\t1\t9\t.\t+\t.\tID=a\n\
                    c1\t.\tgene\t1\t9\t.\t+\n\
                    c1\t.\tgene\t20\t10\t.\t+\t.\tID=b\n\
                    c1\t.\tgene\t30\t40\t.\t+\t.\tID=c\n";
        let a = gff(text);
        assert_eq!(a.genes().len(), 2);
        assert!(
            a.summary()
                .contains("skipped 2 lines; line 2: 9 columns expected, found 7"),
            "{}",
            a.summary()
        );
        let error = Annotations::from_text(
            "a.gff3",
            "c1\t.\tgene\t20\t10\t.\t+\t.\tID=b\n",
            Format::Gff3,
            &c1(),
        )
        .err()
        .unwrap()
        .to_string();
        assert!(error.contains("line 1: end before start"), "{error}");
    }

    #[test]
    fn overlapping_finds_long_genes() {
        let mut text = String::from("c1\t.\tgene\t10\t90000\t.\t+\t.\tID=long\n");
        for i in 0..100 {
            let s = 1000 + i * 500;
            text.push_str(&format!(
                "c1\t.\tgene\t{s}\t{}\t.\t+\t.\tID=s{i}\n",
                s + 100
            ));
        }
        text.push_str("c2\t.\tgene\t5000\t5100\t.\t+\t.\tID=other\n");
        let a = gff(&text);
        let names = |found: Vec<usize>| -> Vec<String> {
            found.iter().map(|&i| a.genes()[i].name.clone()).collect()
        };
        assert_eq!(names(a.overlapping(0, 5050, 5050)), ["long", "s8"]);
        assert_eq!(names(a.overlapping(0, 95000, 96000)), Vec::<String>::new());
        let starts: Vec<u64> = a
            .overlapping(0, 1, 100_000)
            .iter()
            .map(|&i| a.genes()[i].start)
            .collect();
        assert!(starts.is_sorted());
        assert_eq!(starts.len(), 101);
        assert_eq!(names(a.overlapping(1, 1, 100_000)), ["other"]);
    }

    #[test]
    fn find_and_complete_names() {
        let a = gff(TWO_GENES);
        let name = |found: Vec<usize>| -> Vec<String> {
            found.iter().map(|&i| a.genes()[i].name.clone()).collect()
        };
        assert_eq!(name(a.find("abc-201")), ["ABC"]);
        assert_eq!(name(a.find("G1")), ["ABC"]);
        assert_eq!(name(a.find("xyz")), ["XYZ"]);
        assert!(a.find("nope").is_empty());
        assert_eq!(a.names_starting("", 10), ["ABC", "XYZ"]);
        assert_eq!(a.names_starting("a", 10), ["ABC"]);
        assert_eq!(a.names_starting("x", 0), Vec::<&str>::new());
        // An Ensembl id is found without its `gene:` prefix.
        let ens = gff("c1\t.\tgene\t1\t9\t.\t+\t.\tID=gene:ENSG01;Name=Q\n");
        assert_eq!(ens.find("ensg01"), [0]);
    }

    #[test]
    fn ends_past_the_contig_are_cut() {
        let bam = contigs(&[("c1", 500)]);
        let text = "c1\t.\tgene\t400\t900\t.\t+\t.\tID=g\n\
                    c1\t.\tmRNA\t400\t900\t.\t+\t.\tID=t;Parent=g\n\
                    c1\t.\texon\t400\t900\t.\t+\t.\tParent=t\n\
                    c1\t.\tCDS\t400\t900\t.\t+\t0\tParent=t\n";
        let a = Annotations::from_text("a.gff3", text, Format::Gff3, &bam).unwrap();
        let g = &a.genes()[0];
        assert_eq!(g.end, 500);
        assert_eq!(g.transcripts[0].exons, [(400, 500)]);
        assert_eq!(g.transcripts[0].cds, [(400, 500)]);
    }

    #[test]
    fn summary_counts() {
        let a = gff(TWO_GENES);
        assert_eq!(a.summary(), "a.gff3: 2 genes, 3 transcripts on 2 contigs");
    }

    #[test]
    fn load_reads_gzip() {
        use std::io::Write as _;
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("a.gff3.gz");
        let mut gz = flate2::write::GzEncoder::new(
            std::fs::File::create(&path).unwrap(),
            flate2::Compression::default(),
        );
        gz.write_all(TWO_GENES.as_bytes()).unwrap();
        gz.finish().unwrap();
        let loaded = Annotations::load(&path, &c1(), &Progress::new()).unwrap();
        assert_eq!(loaded.genes(), gff(TWO_GENES).genes());
        assert_eq!(loaded.path(), path);
        // Plain, with the format told by the contents.
        let plain = dir.path().join("a.txt");
        std::fs::write(&plain, TWO_GENES).unwrap();
        let loaded = Annotations::load(&plain, &c1(), &Progress::new()).unwrap();
        assert_eq!(loaded.genes().len(), 2);
    }

    #[test]
    #[ignore = "timing; run with: cargo test --release -p seqpeeq-core -- --ignored annotations_load_fast"]
    fn annotations_load_fast() {
        use std::io::Write as _;
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("big.gtf.gz");
        let mut gz = flate2::write::GzEncoder::new(
            std::io::BufWriter::new(std::fs::File::create(&path).unwrap()),
            flate2::Compression::fast(),
        );
        let bam: Vec<(String, u64)> = (1..=25).map(|i| (format!("chr{i}"), 250_000_000)).collect();
        let names: Vec<(&str, u64)> = bam.iter().map(|(n, l)| (n.as_str(), *l)).collect();
        let mut lines = 0u64;
        for g in 0..60_000u64 {
            let contig = format!("chr{}", g % 25 + 1);
            let start = 1_000 + (g / 25) * 50_000;
            let gene = format!(
                "gene_id \"ENSG{g:011}\"; gene_type \"protein_coding\"; gene_name \"G{g}\";"
            );
            writeln!(
                gz,
                "{contig}\tHAVANA\tgene\t{start}\t{}\t.\t+\t.\t{gene}",
                start + 30_000
            )
            .unwrap();
            lines += 1;
            for t in 0..4u64 {
                let tx = format!(
                    "{gene} transcript_id \"ENST{g:09}{t:02}\"; transcript_name \"G{g}-20{t}\"; \
                     tag \"basic\";"
                );
                writeln!(
                    gz,
                    "{contig}\tHAVANA\ttranscript\t{start}\t{}\t.\t+\t.\t{tx}",
                    start + 30_000
                )
                .unwrap();
                lines += 1;
                for e in 0..6u64 {
                    let s = start + e * 5_000 + t * 10;
                    writeln!(
                        gz,
                        "{contig}\tHAVANA\texon\t{s}\t{}\t.\t+\t.\t{tx} exon_number {e};",
                        s + 300
                    )
                    .unwrap();
                    writeln!(
                        gz,
                        "{contig}\tHAVANA\tCDS\t{}\t{}\t.\t+\t0\t{tx} exon_number {e};",
                        s + 50,
                        s + 250
                    )
                    .unwrap();
                    lines += 2;
                }
            }
        }
        gz.finish().unwrap();
        let started = std::time::Instant::now();
        let a = Annotations::load(&path, &contigs(&names), &Progress::new()).unwrap();
        let took = started.elapsed();
        eprintln!("{lines} lines: {} in {took:?}", a.summary());
        assert_eq!(a.genes().len(), 60_000);
        assert!(took < std::time::Duration::from_secs(15), "{took:?}");
    }

    #[test]
    fn a_programmed_frameshift_keeps_both_frames() {
        // NC_045512.2: ORF1ab slips back a base at 13,468; ORF1a, another
        // CDS under the same gene, stops at 13,483.
        let text = "\
c\tRefSeq\tgene\t266\t21555\t.\t+\t.\tID=gene-GU280_gp01;Name=ORF1ab;gene_biotype=protein_coding
c\tRefSeq\tCDS\t266\t13468\t.\t+\t0\tID=cds-YP_009724389.1;Parent=gene-GU280_gp01;Name=YP_009724389.1
c\tRefSeq\tCDS\t13468\t21555\t.\t+\t0\tID=cds-YP_009724389.1;Parent=gene-GU280_gp01;Name=YP_009724389.1
c\tRefSeq\tCDS\t266\t13483\t.\t+\t0\tID=cds-YP_009725295.1;Parent=gene-GU280_gp01;Name=YP_009725295.1
";
        let bam = contigs(&[("c", 29_903)]);
        let a = Annotations::from_text("a.gff3", text, Format::Gff3, &bam).unwrap();
        let g = &a.genes()[0];
        assert_eq!(g.name, "ORF1ab");
        let names: Vec<&str> = g.transcripts.iter().map(|t| t.name.as_str()).collect();
        assert_eq!(names, ["YP_009724389.1", "YP_009725295.1"]);
        let ab = &g.transcripts[0];
        assert_eq!(ab.cds, [(266, 13_468), (13_468, 21_555)]);
        assert_eq!(g.main, 0);
        assert_eq!(g.transcripts[1].cds, [(266, 13_483)]);
        // Codon 4,402 starts on the slipped base, read again.
        let found = crate::annot::codons(ab, 13_460, 13_475, &mut |_| Some(b'A'));
        let slipped = found.iter().find(|c| c.number == 4_402).unwrap();
        assert_eq!(slipped.bases, [13_468, 13_469, 13_470]);
    }

    #[test]
    fn a_stop_codon_inside_the_cds_is_not_added_again() {
        let text = "c1\t.\tmRNA\t100\t300\t.\t+\t.\tID=t\n\
                   c1\t.\tCDS\t100\t201\t.\t+\t0\tParent=t\n\
                   c1\t.\tstop_codon\t199\t201\t.\t+\t0\tParent=t\n";
        let a = gff(text);
        assert_eq!(a.genes()[0].transcripts[0].cds, [(100, 201)]);
    }

    #[test]
    fn prokka_cds_without_parents_are_genes() {
        let text = "\
##gff-version 3
contig_1\tProdigal:002006\tCDS\t334\t1074\t.\t+\t0\tID=PROKKA_00001;gene=dnaA;locus_tag=PROKKA_00001;product=Chromosomal replication initiator
contig_1\tProdigal:002006\tCDS\t1200\t1500\t.\t-\t0\tID=PROKKA_00002;locus_tag=PROKKA_00002;product=hypothetical protein
contig_1\tAragorn:001002\ttRNA\t1600\t1680\t.\t+\t.\tID=PROKKA_00003;locus_tag=PROKKA_00003;product=tRNA-Leu(caa)
##FASTA
>contig_1
ACGT
";
        let bam = contigs(&[("contig_1", 5_000)]);
        let a = Annotations::from_text("a.gff3", text, Format::Gff3, &bam).unwrap();
        let names: Vec<&str> = a.genes().iter().map(|g| g.name.as_str()).collect();
        assert_eq!(names, ["dnaA", "PROKKA_00002", "PROKKA_00003"]);
        let dna_a = &a.genes()[0].transcripts[0];
        assert_eq!(dna_a.cds, [(334, 1_074)]);
        assert_eq!(dna_a.phase, Some(0));
        assert_eq!(a.genes()[1].strand, Strand::Reverse);
        assert_eq!(a.find("PROKKA_00001"), [0]);
    }

    #[test]
    fn ncbi_rnas_of_other_types_belong_to_their_genes() {
        let text = "\
c1\tBestRefSeq\tgene\t100\t200\t.\t+\t.\tID=gene-RNY1;Name=RNY1;gene_biotype=misc_RNA
c1\tBestRefSeq\tY_RNA\t100\t200\t.\t+\t.\tID=rna-NR_004391.1;Parent=gene-RNY1;gene=RNY1
c1\tBestRefSeq\texon\t100\t200\t.\t+\t.\tID=exon-1;Parent=rna-NR_004391.1
c1\tBestRefSeq\tgene\t1000\t1100\t.\t+\t.\tID=gene-MIR1;Name=MIR1
c1\tBestRefSeq\tprimary_transcript\t1000\t1100\t.\t+\t.\tID=rna-NR_1;Parent=gene-MIR1
c1\tBestRefSeq\texon\t1000\t1100\t.\t+\t.\tParent=rna-NR_1
c1\tBestRefSeq\tmiRNA\t1020\t1041\t.\t+\t.\tID=rna-MIR1-3p;Parent=rna-NR_1
c1\tBestRefSeq\texon\t1020\t1041\t.\t+\t.\tParent=rna-MIR1-3p
";
        let a = gff(text);
        let names: Vec<&str> = a.genes().iter().map(|g| g.name.as_str()).collect();
        assert_eq!(names, ["RNY1", "MIR1"]);
        assert_eq!(a.genes()[0].transcripts.len(), 1);
        assert_eq!(a.genes()[0].transcripts[0].id, "rna-NR_004391.1");
        assert_eq!(a.genes()[1].transcripts.len(), 2);
    }

    #[test]
    fn a_reverse_cds_cut_at_the_contig_end_has_no_known_phase() {
        let bam = contigs(&[("c1", 500)]);
        let text = |strand: char| {
            format!(
                "c1\t.\tmRNA\t400\t501\t.\t{strand}\t.\tID=t\n\
                 c1\t.\tCDS\t400\t501\t.\t{strand}\t0\tParent=t\n"
            )
        };
        let phase = |strand| {
            let a = Annotations::from_text("a.gff3", &text(strand), Format::Gff3, &bam).unwrap();
            a.genes()[0].transcripts[0].phase
        };
        // Its 5' end was cut off: the frame is not known.
        assert_eq!(phase('-'), None);
        // Only its 3' end was.
        assert_eq!(phase('+'), Some(0));
    }

    #[test]
    fn translation_tables_choose_the_code() {
        let bam = contigs(&[("c1", 10_000), ("chrM", 16_569)]);
        let one = |seqid: &str, table: &str| {
            let text = format!("{seqid}\t.\tCDS\t100\t399\t.\t+\t0\tID=cds-x;Name=X{table}\n");
            let a = Annotations::from_text("a.gff3", &text, Format::Gff3, &bam).unwrap();
            a.genes()[0].transcripts[0].code
        };
        assert_eq!(one("c1", ""), Some(GeneticCode::Standard));
        assert_eq!(one("c1", ";transl_table=11"), Some(GeneticCode::Standard));
        assert_eq!(one("c1", ";transl_table=1"), Some(GeneticCode::Standard));
        assert_eq!(
            one("chrM", ";transl_table=2"),
            Some(GeneticCode::VertebrateMitochondrial)
        );
        // A table seqpeeq lacks, or a mitochondrion with no table named:
        // no amino acids rather than wrong ones.
        assert_eq!(one("c1", ";transl_table=4"), None);
        assert_eq!(one("chrM", ""), None);
        assert_eq!(one("MT", ""), None);
    }

    #[test]
    fn a_cancelled_load_stops() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("a.gff3");
        std::fs::write(&path, TWO_GENES).unwrap();
        let progress = Progress::new();
        progress.cancel();
        assert!(matches!(
            Annotations::load(&path, &c1(), &progress),
            Err(crate::Error::Cancelled)
        ));
    }
}
