# Changelog

All notable changes to seqpeeq are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow
[Semantic Versioning](https://semver.org/).

## [Unreleased]

## [0.10.1] - 2026-12-31

### Fixed

- The citation file names one license, so that Zenodo can archive a release. seqpeeq itself is unchanged.

## [0.10.0] - 2026-12-31

### Added

- `c` in a BAM shows the whole genome: each contig's mean depth, share of positions covered and a strip of its coverage,
  and the totals for all of them (#9). Large contigs are estimated (`~`), so that this takes seconds even on a large
  BAM. `Tab` also sorts by depth and by share covered.
- `C` in a tree colors the clade under the cursor, or the picked clades. Sequence names in the linked alignment take the
  color of their tip (#7).

### Changed

- The contig list opens on the contig in view.

## [0.9.0] - 2026-12-22

### Added

- `bam annot FILE`, or `--annot FILE` at the start, attaches gene annotations to a BAM and its stack: GFF3, GTF or BED,
  plain or gzipped (#42).
- Genes are shown under the reference, one row each for the main transcript, with their exons, introns and direction. `n`
  hides them, `N` shows every transcript, and a click on a gene shows its details (#42).
- `t` in a BAM shows amino acids along the coding sequences, or the three forward reading frames without annotations
  (#42).
- With annotations, clicking the coverage row also shows what the most common alternate base does to each transcript
  shown, such as `alpha-201 c.20G>A p.W7*`, or the part of the gene it falls in (#42).
- `g` in a BAM goes to a gene or transcript by name or id, and Tab completes gene names (#42).
- `examples/genes.gff3` has three genes to try with the example BAMs (#42).

## [0.8.0] - 2026-12-15

### Added

- `t` in a tree shows every tip's distance from the one under the cursor and names the closest, with how many others are
  as close (#37).
- Picking two tips of a tree shows the distance between them (#37).
- `c` in a tree sets the longest branch to draw as none (#37).
- Reads clipped at the same position are counted: the allele readout shows `clip N`, and clip pile-ups color the
  coverage row teal. `C` sets the shortest clip counted, 10 bases by default (#38).

### Changed

- Tree branches of 0.000005 or less are drawn as none, and the clades on them as polytomies, so that near-zero branches no
  longer look like structure (#37). Only the drawing changes, not the tree.

## [0.7.0] - 2026-12-13

### Added

- `bam export-reads` takes `--out2` to write read pairs to two FASTA or FASTQ files in the same order, R1 to `--out` and
  R2 to `--out2`.
- `t` in an alignment compares every sequence to the one under the cursor: its differences are colored, at full size and
  zoomed out (#32). Zoomed out, cells with several kinds of difference are shaded by how much differs.
- `}` and `{` in an alignment go to the next and previous site that groups that sequence with the selected ones: a base,
  deletion or insertion that they share and the others lack (#32).
- `msa sort --by identity --to NAME` (or `--to-row ROW`) sorts by identity to one sequence. `s` does this while comparing
  to one (#32).

### Changed

- `bam export-reads --with-mates` is much faster on deep BAMs.
- The coverage track above the reads is four rows tall, so depths that differ by a quarter are easier to tell apart.

### Fixed

- Deep BAMs show their reads: a view with more than 100,000 reads draws an even sample of them instead of none (#31).
  Clicking the coverage row then gives estimates for every read, marked `~`.
- `bam export-reads --with-mates` no longer exports a secondary alignment to a BAM in place of a split part that starts
  at the same position.

## [0.6.0] - 2026-12-05

### Added

- `W` in an alignment wraps the grid into up to four stacked bands that carry on the columns of the band above, to see more
  of a long alignment at once (#26).

### Changed

- The `?` help is a table of one key and its effect per row, in two columns when the window is wide enough.
- Each pair of tips in a tree now joins on a row of its own between them, so one goes up and one goes down instead of
  one carrying straight on from the parent branch (#24). A tree takes a few more rows; fitting it to the screen
  counts them.

## [0.5.1] - 2026-11-29

### Changed

- Zoomed out in a BAM with MD tags and no reference, reads without an MD tag now count towards depth, deletions and
  insertions, and their bases are compared with the reference base other reads' MD tags give. The mismatch rate is
  taken only over positions whose reference base is known.
- The allele readout counts reads with an `N` or another ambiguity code apart, as `N`. Where the reference base is
  unknown or `N`, it lists each base with its share.
- Messages that list tips without a sequence name an unnamed tip `(unnamed)`.
- Zoomed-out BAM windows are ready sooner: each read is walked once, not twice, for the coverage colors and its ticks.

### Fixed

- An `N` in the reference no longer makes every read base there a mismatch, and an ambiguity code in a read (`R`,
  `Y`…) is no longer one either, so the coverage colors, read ticks and mismatch rate agree.
- The allele readout no longer counts reads with an `N` as showing the reference base.
- An insertion's share can no longer pass 100%: one just after a read's last aligned base or before a spliced gap was
  counted at a position the read does not cover.
- A deletion begun before the reads in view is no longer counted again as a new one, which raised indels per kb.
- The status line no longer says `no reference (bam ref FILE)` while no reads are loaded, for a BAM with MD tags.
- An unnamed tip no longer takes the sequence of a header that starts with a space, or of an empty header, when
  linking, extracting or pruning.
- `a` on a clade follows a replayed log's rule for matching tips to sequences, as the session's own link and prune
  commands do.
- `msa rename --tree` on a sequence matched by its ID logs its whole old name in its `# was:` note, not its ID, and
  a rename of the description alone no longer adds an empty step to the tree's undo history.

## [0.5.0] - 2026-11-26

### Added

- Variants in a BAM can be seen zoomed out (#16). With a reference (`bam ref FILE`) or MD tags, each column of the
  coverage row is colored by its highest-frequency non-reference variant: SNPs from yellow (15–35% of reads) to red
  (90% or more), insertions and deletions in light purple or purple. A position counts only when at least 3 reads
  and 15% of them carry the same change.
- Zoomed-out reads are ticked where they differ from the reference: tan to brown by the number of mismatches in the
  cell, purple for an insertion or deletion.
- The status line gives the mismatch rate and the insertions and deletions per kb over the reads in view. Without a
  reference or MD tags, it says so at every zoom.
- Clicking the coverage row reads out the allele counts at that column's highest-frequency variant (or the cursor's
  base, a base a column), e.g. `chr1:1,045  ref C   T 16 (53%) · C 14 · del 0 · ins 0 · depth 30`. `h` and `l` move
  it along; a click elsewhere, a move up or down the reads, or Esc ends it.
- The README and `docs/keys.md` show each color as a swatch, and a picture of zoomed-out variants.

### Changed

- The status line's zoom reads `column = N bp` instead of `N bp a column`.
- A tree links to an alignment whose headers carry a description after the ID: tip `seqA` matches the sequence
  `>seqA Homo sapiens COI` by its ID, the name up to the first space or tab (#17). A sequence whose whole name is
  the tip's still comes first, and tip names are never cut, so `Homo sapiens` still matches only `>Homo sapiens`.
  Linking, the rows' tree order, sorting, `tree prune --seqs`, `tree extract --seqs` and `a` on a clade all match
  this way.
- A linked rename of a sequence matched by its ID changes the ID and keeps the description, from either side:
  `tree rename --seqs` or `msa rename --tree`. A rename that would leave a tip matching two sequences by one ID is
  refused.
- A linked rename to a name with a space uses it whole: from the alignment, the tip takes its ID; from the tree, the
  sequence takes the tip's new name. A rename from the alignment of one of several sequences sharing an ID renames
  them all, as a rename from the tree does.
- Session logs now say `# tips match sequences by ID`. A log without that line, written by 0.4.0 or earlier, replays
  matching tips to sequences by whole name only, as it did when it was written, so its row numbers name the same
  sequences.

## [0.4.0] - 2026-11-22

### Added

- Example files in `examples/`: an alignment, its tree, a reference and two BAMs, made up to show each feature.
  `examples/README.md` says where each one is, and
  `cargo run -p seqpeeq-core --features testing --example make_examples -- examples` writes them again.
- The README shows the example files in the interface. The pictures are drawn by the tests, which fail when the
  interface no longer draws them that way.
- `msa sort --by identity`, and `s` on an alignment tab, reorder the sequences by identity to the consensus, to group
  similar sequences and find outliers. It runs in the background, and Esc cancels it. On an alignment linked to one
  tree, it reorders the tree's clades instead and the rows follow the tree.

### Changed

- A linked alignment's rows now follow its tree's order, as the docs said they did: on linking, and after
  ladderizing, re-rooting, pruning, renaming, undo and redo. Unlinking leaves the rows in the order they have.
  Opening a linked pair whose orders differ counts as an unsaved change.
- Session logs gain a `# rows follow linked trees` header line. Logs from 0.3.0 and earlier lack it and replay with a
  linked alignment's rows left in file order, so their row numbers still name the same sequences.

- The keys and commands moved from the README to [docs/keys.md](docs/keys.md) and
  [docs/commands.md](docs/commands.md). The README keeps installation, the quick start and the examples. The release
  archives include both, the README's pictures and `examples/`.
- CI uses actions/checkout v7, which runs on Node.js 24.

### Fixed

- A viewer whose terminal closes (a closed tab, a dropped SSH session) now ends, instead of running at full CPU until
  killed. A job writing a file is cancelled and cleans up first.

## [0.3.0] - 2026-11-20

### Added

- Tab in a BAM's `g` line finishes a contig name. If several contigs match, it opens the contig list, filtered by
  what was typed, and the contig picked goes back on the line.
- Scattered rows or columns of an alignment can be picked: `Space` or right-click on sequence names or column
  numbers picks or unpicks one, and a right-drag picks a run. `d` deletes them and `e` extracts them, as one
  command such as `msa delete-rows --rows 1,3`.
- Several tips or clades of a tree can be picked with `Space` or right-click. `a` then selects all their sequences
  in the linked alignment.
- `:COMMAND -h` (or `--help`) shows a command's help, as in the README: how to write it, what it does, and what its
  options and names mean. `:msa -h`, `:tree -h` and `:bam -h` list a file type's commands, and `:help` lists them
  all. `seqpeeq run "COMMAND -h"` prints the same help and runs nothing.
- `?` names every command for the file in view.

### Changed

- Soft-clipped bases are colored by base at base level, and zoomed-out reads show their clipped ends as gray
  tails. `S` hides clips at both zoom levels.
- A drag across a BAM's reads held past their edge keeps scrolling that way and selecting, so a selection can be
  larger than the screen.
- Right-click on an alignment's names or column numbers, and on a tree, picks or unpicks rather than extending
  the selection. Right-click on residues, and Shift-click, still extend.
- A tree's `a` now also selects the clade's sequences in the alignment, so `d` there deletes them rather than
  gapping the cell under the cursor.

## [0.2.0] - 2026-11-19

### Added

- `O` in a tree re-roots it at the midpoint of its longest path, like `:tree reroot --midpoint`.
- BAMs with the same contigs open as one stack under a shared ruler and reference, moving together (`Tab` moves
  between them; `bam stack`, `bam unstack`).

### Changed

- The help pages are reworded to match the README.
- The alignment and tree help pages show how to rename many names at once, and the README explains it with examples.

### Fixed

- A reference FASTA with blank lines between its sequences, as when genomes are pasted into one file, now opens
  (`--ref`, `bam ref`) and exports (`bam export-ref`). Spaces ending a line are no longer read as bases, a sequence
  with no bases is left out as `samtools faidx` leaves it out, and a file that still cannot be read says which line
  is wrong and how to rewrap it.

## [0.1.0] - 2026-11-18

The first release: one terminal program to view and edit alignments, trees and mapped reads, with every change
logged and replayable, and input files never modified.

### Alignments (aligned FASTA, plain or gzipped)

- Opens multi-GB alignments in seconds by mapping the file rather than copying it. Unaligned FASTA opens too.
- Select rows, columns or blocks with keys or the mouse. Delete, fill with a gap or `N`, overwrite, rename one name or
  many by regex, and extract to a new FASTA file.
- Insert and remove residues in one row, shifting the rest as far as the next gap (`i`, `R`).
- Colour by residue or by conservation. A zoomed-out overview of the whole alignment, with match scores.
- Search names, go to a column, undo and redo.

### Trees (Newick)

- Reads and draws trees of a million tips, collapsing clades to fit the screen. Zoom, open and close clades, branch
  lengths or equal lengths.
- Extract or prune a clade, re-root on a branch, by outgroup or at the midpoint, ladderize, and rename tips one at a
  time or by regex.
- Find tips by name.

### A tree linked to its alignment

- Linked when one file has a sequence for every tip of the other, on open, with `p`, or with `tree link`.
- The alignment's rows follow the tree's order. Pruning a clade deletes its sequences, renames reach both files, and
  one undo reverses both.
- `tree extract --seqs` writes a clade and its sequences together.

### BAMs (coordinate-sorted)

- Reads by region through the index, building a missing index on open. A coverage strip of the whole contig, the
  reference, depth, and reads with mismatches, clips, mates and split parts.
- Jump to the next covered or empty stretch, to a read's mate or other part.
- A read's own view: every place it aligns, laid along its bases. A list of reads that also align elsewhere.
- Export a region with its index, a stretch of the reference, or chosen reads to BAM, FASTA or FASTQ, with mates and
  clipping.

### Sessions

- Every command, opens included, is written to a session log. `seqpeeq replay` runs a log again to make the same
  files, and `seqpeeq run` runs commands with no interface.
- The same commands work after `:` in the interface, in `run`, in a log and in `replay`.
- Results always go to new files; seqpeeq refuses to overwrite an existing file.

### Install

- Builds with `cargo install` into a conda environment or anywhere with Rust.
- Prebuilt programs on each GitHub release: a static Linux x86_64 program and an Apple-silicon macOS program.

[Unreleased]: https://github.com/TheDBStern/seqpeeq/compare/v0.10.1...HEAD
[0.10.1]: https://github.com/TheDBStern/seqpeeq/compare/v0.10.0...v0.10.1
[0.10.0]: https://github.com/TheDBStern/seqpeeq/compare/v0.9.0...v0.10.0
[0.9.0]: https://github.com/TheDBStern/seqpeeq/compare/v0.8.0...v0.9.0
[0.8.0]: https://github.com/TheDBStern/seqpeeq/compare/v0.7.0...v0.8.0
[0.7.0]: https://github.com/TheDBStern/seqpeeq/compare/v0.6.0...v0.7.0
[0.6.0]: https://github.com/TheDBStern/seqpeeq/compare/v0.5.1...v0.6.0
[0.5.1]: https://github.com/TheDBStern/seqpeeq/compare/v0.5.0...v0.5.1
[0.5.0]: https://github.com/TheDBStern/seqpeeq/compare/v0.4.0...v0.5.0
[0.4.0]: https://github.com/TheDBStern/seqpeeq/compare/v0.3.0...v0.4.0
[0.3.0]: https://github.com/TheDBStern/seqpeeq/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/TheDBStern/seqpeeq/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/TheDBStern/seqpeeq/releases/tag/v0.1.0
