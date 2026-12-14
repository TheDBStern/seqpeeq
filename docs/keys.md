# Keys

`?` pulls up the help menu for the open file type

## Alignment

| Key | Effect |
|---|---|
| `arrows hjkl` | move |
| `Shift+arrows` | jump |
| `PgUp PgDn` | page up, down |
| `Home End` | first, last column |
| `g` | go to |
| `/` | search names |
| `n N` | next, previous match |
| `drag` | select |
| `right-click` | extend; pick name, col |
| `v` | select a block |
| `V C` | select rows, columns |
| `Space` | pick a name, number |
| `Esc` | clear, stop typing |
| `d` | delete / gap |
| `f` | fill |
| `e` | extract |
| `r` | rename |
| `i` | insert (shifts) |
| `R` | type over |
| `- +` | zoom out, in |
| `z` | view whole alignment |
| `W` | wrap |
| `u U` | undo, redo |
| `w` | save the alignment |
| `c` | cycle colors |
| `[ ]` | name width |
| `s` | sort |
| `t` | compare to this one |
| `} {` | next, prev group site |

Commands: `msa delete-rows delete-cols fill overwrite insert remove extract rename (bulk: --regex) sort`. `:CMD -h` gives command details.

`c` cycles through three color modes:

- **shade the majority base** (the default)
- **color each base** by its letter
- **no color**

While there is a target (`t`, below), a fourth mode colors only the **differences from the target**.

`s` sorts the rows by identity to the consensus (`msa sort --by identity`). On an alignment
linked to a tree, it reorders the clades and the rows match the tree.

**Comparing to one sequence.** `t` makes the sequence under the cursor the target. The bases that differ from it are
colored, and the rest are dimmed. `t` on the target again stops comparing. The target isn't logged, and it stays with its
sequence when rows move.

- **Find the closest relatives:** `s` now sorts by identity to the target (`msa sort --by identity --to NAME`) and names
  the closest sequence. On an alignment linked to a tree, the clade holding the target goes first.
- **Find what groups the target with others:** select their rows (`Space`, `V`, or `a` from the tree). `}` and `{` then
  go to the next and previous grouping site: a base, deletion or insertion that the target and the selected rows share
  and the others lack. `▼` marks these sites above the columns, and the status line says who has what.
- **See every difference:** with no rows selected, `}` and `{` go to each column where any sequence differs from the
  target.
- **Zoomed out,** a cell with one kind of difference is colored by its base. A cell with several kinds is purple, and
  lighter where more of it differs: ![purple](screens/swatches/share-1.svg) ![purple](screens/swatches/share-2.svg)
  ![purple](screens/swatches/share-3.svg) ![purple](screens/swatches/share-4.svg). The number beside each name is how many bases
  differ.
  - The steps between the purples are fitted to the alignment and the zoom level. The line above the status shows them if
    there is room: `■12■31■55%■` means under 12%, 12–31%, 31–55%, and 55% or more.
  - All such cells are ![purple](screens/swatches/share-2.svg) purple while the sequences are still being compared, and when
    there is little to grade: the cells are few or rare, as in near-identical genomes, or differ by much the same amount.

A column still counts as a grouping site when a few other sequences share the base: up to 1 in 10 of them, and always
one. The status line names them. `N`s, ambiguity codes and gaps at the ends of a sequence say nothing either way. Gaps
inside a sequence count only towards shared deletions and insertions, not as differences. When sorting, sequences that
cover less than half of the target go last. Proteins work the same way, by residue: `X` says nothing, and a stop (`*`)
counts like any other residue, colored ![red](screens/swatches/stop.svg) red where the target has none.

## Tree

| Key | Effect |
|---|---|
| `j k` | rows |
| `h` | parent |
| `l` | back |
| `Enter` | open, close |
| `+ - z` | zoom |
| `b` | branch lengths |
| `c` | collapse branches |
| `t` | distances to this tip |
| `/` | find |
| `n N` | next, previous |
| `v` | select |
| `Space` | pick clades |
| `right-click` | pick clades |
| `d` | prune |
| `r` | rename |
| `o` | re-root on branch |
| `O` | re-root at midpoint |
| `w` | save the tree |
| `e` | extract the clade |
| `s` | ladderize |
| `u U` | undo, redo |
| `a` | select tips in the MSA |
| `p` | link to an open MSA |
| `:tree link` | Tab completes MSA name |

Commands: `tree extract prune reroot ladderize rename (bulk: --regex) link unlink`. `:CMD -h` gives command details.

**Finding the closest tip.** `t` makes the tip under the cursor the target. The distance from it along the branches
follows every other tip's name, and the line above the status names the closest tip. `(+2 as close)` there means two more
tips are as close, to within the length that `c` sets. A closed clade shows the distance of its nearest tip. `t` on the
target again stops this. For the distance between any two tips, pick both with `Space`. `?` means a branch on the way has
no length.

**Short branches.** Programs write 0.000001 or so for a branch of no length, which can look like structure that isn't
there. Branches of 0.000005 or less are therefore drawn as none: a tip on one sits on the line of its clade (`├ seqA`),
and the clades on them are merged into one with many branches. The line above the tree says how many were collapsed. `c`
changes the longest branch to collapse: `0` collapses only branches of length 0, and an empty line draws every branch. In a
tree of whole bacterial genomes one SNP can be less than 0.000005, so set it lower there. A tree whose every branch is
that short is drawn in full, since collapsing it would leave one flat list. This changes only the drawing: edits, saved
files and distances use the tree as it is in the file.

**Linking:** a tree is linked to an alignment when all the tip names match the MSA names. This happens on its
own when you open the second file, or with `p` or `:tree link`. A tip matches a sequence of the same name, or one
whose ID is the tip name: the ID is the name up to the first space or tab, so tip `seqA` matches
`>seqA Homo sapiens COI`. A sequence of the same whole name comes first. Once linked:

- the alignment rows follow the tree order
- pruning a clade in the tree also deletes its sequences
- renaming a tip or a sequence renames it in both
- sorting the alignment (`s`) reorders the tree clades to match

`:tree unlink` undoes the link; the rows keep their order.

## BAM

| Key | Effect |
|---|---|
| `arrows hjkl` | move |
| `Shift+arrows` | move a screen |
| `PgUp PgDn` | page up, down |
| `Home End` | start, end |
| `g` | go to (Tab: contig) |
| `] [` | next, prev covered |
| `} {` | next, prev uncovered |
| `c` | list contigs |
| `m` | mate |
| `s` | other split part |
| `'` | back |
| `- + z` | zoom |
| `F` | toggle filtered |
| `S` | toggle clips |
| `click drag` | select reads |
| `Space` | select |
| `Esc` | clear |
| `Tab` | next BAM in a stack |
| `v v` | select a region |
| `coords drag` | select a region |
| `coverage` | click: allele counts |
| `e` | export reads |
| `E` | export reference |
| `a` | visualize a read |
| `A` | list its alignments |
| `S in lists` | search the BAM |
| `g in lists` | go |
| `/ in lists` | filter |

Commands: `bam stack unstack ref export-region export-reads export-ref`. `:CMD -h` gives command details.

`g` takes a position on this contig, a contig name, `contig:pos` or `contig:start-end`. If a contig has ':' in its name, put it in braces like: `{HLA:01}:100`. Tab-completion works when selecting a contig name.

**Read markings and colors:**

| Mark | Description |
|---|---|
| `.` `,` | a base that matches the reference, on the forward or reverse strand |
| `A` `c` … | a mismatch relative to the reference; upper case forward, lower case reverse, colored A ![green](screens/swatches/base-a.svg) green, C ![blue](screens/swatches/base-c.svg) blue, G ![yellow](screens/swatches/base-g.svg) yellow, T ![red](screens/swatches/base-t.svg) red |
| `*` | a deletion |
| `─` | a skipped stretch |
| ![purple](screens/swatches/insertion.svg) purple cell | insertion just before this position |
| faint lower case | soft-clipped bases, colored by base (hide with `S`) |
| `━━━▸` `◂━━━` | a zoomed-out read |
| gray `─━━━▸─` | the soft-clipped ends of a zoomed-out read (hide with `S`) |

Reads are colored as follows:

- ![magenta](screens/swatches/read-split.svg) **magenta:** split, with part aligned elsewhere;
- ![orange](screens/swatches/read-mate-elsewhere.svg) **orange:** mate is on another contig;
- ![blue](screens/swatches/read-improper.svg) **blue:** paired but not a proper pair;
- **no color:** none of these.

A **dimmed** read has mapping quality 0, or is secondary, a duplicate or QC-failed. Dimmed reads don't count towards
coverage. The ![blue](screens/swatches/coverage.svg) blue bars along the top show coverage, four rows tall (fewer when the terminal is short), scaled to the deepest
column in view, and selected reads have a ![gray](screens/swatches/selected.svg) gray
background.

**Where the reads differ from the reference.** With a reference attached (`bam ref FILE`) or MD tags in the reads,
each column of the coverage row is colored according to the highest-frequency non-reference variant in it:

| Coverage color | Share of the reads at that position |
|---|---|
| ![yellow](screens/swatches/snp-15.svg) yellow | 15–35% carry a SNP |
| ![amber](screens/swatches/snp-35.svg) amber | 35–65% carry a SNP |
| ![orange](screens/swatches/snp-65.svg) orange | 65–90% carry a SNP |
| ![red](screens/swatches/snp-90.svg) red | 90% or more carry a SNP |
| ![light purple](screens/swatches/indel-15.svg) light purple | 15–65% carry an insertion or deletion |
| ![purple](screens/swatches/indel-65.svg) purple | 65% or more carry an insertion or deletion |

A position counts only when at least 3 reads and 15% of them carry the same change, which keeps random sequencing
errors from coloring the row. Each alternative base is counted on its own.

Zoomed out, each read bar is ticked where that read differs from the reference:

| Tick | Meaning |
|---|---|
| ![tan](screens/swatches/tick-1.svg) tan | one mismatch in that cell |
| ![darker tan](screens/swatches/tick-2.svg) darker tan | 2–4 mismatches |
| ![brown](screens/swatches/tick-5.svg) brown | 5 or more mismatches |
| ![purple](screens/swatches/tick-indel.svg) purple | an insertion or deletion |

The status line gives the mismatch rate and the insertions and deletions per kb over the reads in view.

On deep BAMs, when the stretch read for a view holds more than 100,000 reads, an even sample of them is drawn and the
status line says `sampled N% of reads`. The coverage bars still count every read. The allele counts, variant colors and
mismatch rate are estimates for every read: each read kept counts for as many reads as it stands for in its own 50 bp
stretch. The allele counts are then marked as estimates: `C ~6,000 (30%) · A ~14,000 · … · depth ~20,000`. A variant
still needs at least 3 reads in the sample to be colored.

**Click the coverage row** to see the allele counts at the highest-frequency variant in that column (or at the cursor base,
a base a column), e.g. `chr1:1,045  ref C   T 16 (53%) · C 14 · del 0 · ins 0 · depth 30`. `h` and `l` move it
along; a click anywhere else, a move up or down the reads, or Esc ends it.

**Up to three BAMs can be stacked at once** if their headers share the same contig names.

- `:bam ref FILE` attaches the reference to every BAM in the stack.
- `:bam unstack` splits the stack back into tabs, and `:bam stack FILE` stacks the current BAM with another open one.

## Every file type

| Key | Effect |
|---|---|
| `Tab` | next file |
| `L` | log |
| `q` | quit |
| `:CMD -h` | command details |
| `:rescue FILE` | if the log failed |
| `coords wheel` | scroll left, right |
| `Shift+drag` | select terminal text |
| `Option+drag` | the same, on macOS |
| `in tmux` | set -g mouse on |

Commands: `open close use undo redo`. `:CMD -h` gives command details.
