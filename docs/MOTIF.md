# Technical sequence checks

Use `motif` to ask where known technical sequences occur in FASTQ reads.
For example, a read can start with the 10x template-switching oligo (TSO)
and continue with a potential insert. Another read can start with the
same oligo and continue directly into poly(A). Both contain the TSO. They
differ in how much sequence remains unaccounted for.

## Run the check

From the seqcheck repository root:

```bash
seqcheck motif -s examples/10xv3/spec.yaml -m rna -n 0 \
  --motifs examples/10xv3/motifs.tsv \
  --format json examples/10xv3/fastqs/R2.fastq.gz
```

Use `--motifs FILE` with `check` to add these counts to the usual QC
report. Use `inspect` to see individual hits. For example, to select
tuples with a hit wholly inside the declared cDNA region of an assay
with **known** boundaries:

```bash
seqcheck inspect -s spec.yaml -m rna --motifs motifs.tsv \
  --motif-unexpected-only -r cdna R1.fastq.gz R2.fastq.gz
```

Here `cdna` is a region ID, not a required region name. Drop `-r cdna`
to select any resolved random biological region. Drop both options to
inspect all reads, including those with uncertain boundaries. Use
`--summary summary.json` to record the panel, thresholds and sampling policy.

The standalone command needs no barcode lists. It reads the same samples
as the other QC commands. The default is the first 10,000 reads per file.
Use `-n 0` for all reads or `--sampling reservoir -n N --seed 17` to
sample throughout the file. Neither the motif list nor a motif hit changes
read agreement, inference, filtering or correction.

## Input

Supply a local tab-separated file with one technical sequence per line.
The [10x example](../examples/10xv3/motifs.tsv) contains one entry:

```tsv
name	sequence
10x_TSO	AAGCAGTGGTATCAACGCAGAGTACATGGG
```

The header is optional. Blank lines and lines beginning with `#` are
ignored. Sequences must contain 1 to 2,048 A/C/G/T bases. Case is
ignored. Names must be unique. Do not list both a sequence and its reverse
complement. Choose sequences and thresholds for the assay; short matches
can occur by chance.

## How matches are counted

- Search for the full sequence and its reverse complement anywhere in the read. No substitutions, indels or wildcard matches are allowed.
- At the start of a read, also look for a suffix of each oriented sequence. At the end, look for a prefix. Keep the longest overlap at each end in each orientation. A full hit at that end takes precedence.
- At a poly(A) junction, the last one or two bases of the listed motif can be absent. The retained bases must match exactly and run directly into qualifying poly(A). The other end of the motif can be clipped only at a read boundary. No other internal fragments count. If the motif ends in A, assign the matching A to the motif rather than inferring a truncation.
- Coordinates are zero-based FASTQ intervals; `stop` is excluded. Orientation is relative to the listed sequence. A match at the same coordinates in both orientations is counted once. Its following sequence is not interpreted.
- A read can contain several hits. `hit_read_count` counts it once. `full_read_count` and `partial_only_read_count` partition reads with hits. The latter excludes any read with a full match to any listed sequence.
- `by_motif`, `by_region`, and `contexts` give distinct read counts and occurrence counts. Read fractions use **all inspected reads from that FASTQ** as the denominator, not just matching or fully covered reads. Contexts can overlap; do not sum their read counts. `positions` reports occurrences. More than 10,000 hits on one read stops the check rather than truncating evidence.

| Option | Default | Meaning |
| --- | ---: | --- |
| `--motif-min-overlap` | 20 | Minimum exact bases retained in a clipped or truncated hit. Full matches always count. |
| `--motif-min-poly-a` | 10 | Minimum observed A bases immediately after the motif in its listed orientation, excluding any interruption. For a reverse hit these are T bases preceding it in the FASTQ. |
| `--motif-min-insert` | 12 | Minimum length of the unassigned canonical flank for a potential insert. |
| `--motif-strict` | off | Require an uninterrupted A run and disable motif truncation at poly(A). Exact overlaps at read ends still count. |

## Interpreting the following sequence

`partial` describes the motif, not the read. `missing_3p_bases` is 1 or 2
for a motif truncated at a poly(A) junction and 0 otherwise, including
ordinary read-end clipping. Each match has one following context:

| `following` | Observation |
| --- | --- |
| `poly_a` | A qualifying uninterrupted run starts at the first base after the match. There may be other bases beyond the run. |
| `interrupted_poly_a` | One C, G or T separates two runs of at least three A bases each. Together they meet the A threshold. This takes precedence even when the first run alone meets the threshold. The search does not bridge N or a second interruption. |
| `potential_insert` | The adjacent unassigned A/C/G/T stretch is long enough and contains more than one distinct base. Its first required bases lie in a random biological region or an unresolved interval. This is a candidate, not evidence of mapping. |
| `technical_motif` | Another listed hit or its qualifying A run covers the adjacent base. |
| `read_end` | No following base was observed. |
| `ambiguous_orientation` | Both orientations matched the same span. |
| `unclassified` | The evidence does not meet any of the above rules. |

`poly_a_junction_read_count` counts each read once, even if it has both
kinds of junction. `poly_a_read_count` and `interrupted_poly_a_read_count`
count reads with each kind. `truncated_poly_a_read_count` can overlap
either count.

For example, in a read consisting of a TSO, four As, a G and 55 As,
`inspect` reports `adjacent_a_bases: 4` and `poly_a_bases: 59`.
`poly_a_interruption` gives the observed base and its zero-based position
in the FASTQ, even on reverse hits. The G remains unassigned.

`technical_sequence_only` is a **whole-read** observation. It requires a
hit and zero bases outside the union of all listed matches and their
qualifying adjacent poly(A) runs. Overlapping hits do not cover a base
twice. A poly(A) run on its own does not qualify. A read consisting of
a TSO, poly(A), and three more unexplained bases is counted in `poly_a`
but not in `technical_sequence_only_count`. Each summary row also gives
its subset of fully covered reads as `technical_only_read_count`.

`technical_sequence_with_interruption` requires at least one unassigned
base and every such base must be an observed interruption. The read in
the example above qualifies. It does not count as fully covered.

These rules describe sequence content, not the origin of the bases.
An A run can be biological. An apparent insert can include unlisted
technical sequence. A hit is not a QC failure or a recommendation to trim.

## Assigning hits to regions

A hit is assigned to a region only if its entire interval is inside
that region's exact projection. `random_biological` requires both a
random sequence and a transcript, genome, accessibility or feature role
in the seqspec. Random UMIs and cell barcodes do not qualify.
`unexpected_read_count` counts reads with at least one such hit. It does
not assert that the assay failed.

`other_random` and `constrained` are also resolved placements.
`boundary_spanning`, `unresolved` and `outside` are reported separately,
not attributed to a single region. The bundled 10x R2 spec allows cDNA
lengths from 1 to 98. The read-level counts are measurable, but the
exact cDNA boundary is not known. Use `unresolved_read_count` and
`contexts`; a zero count of resolved unexpected hits is not evidence
that the TSO is absent.

## Bundled 10x example

The command above inspects all 1,000,000 R2 reads. At the defaults,
74,196 reads (7.42%) contain a TSO match: 37,652 have a full match and
36,544 have only partial matches. All have unresolved region placement.

| Reads out of 1,000,000 | Default (10 As) | Strict (10 As) | 25 As | Strict (25 As) |
| --- | ---: | ---: | ---: | ---: |
| TSO next to poly(A), any junction | 449 | 333 | 311 | 305 |
| Interrupted poly(A) detected | 167 | 0 | 56 | 0 |
| Truncated TSO at poly(A) detected | 41 | 0 | 3 | 0 |
| Fully covered read, with or without poly(A) | 70 | 69 | 70 | 69 |
| Only interruptions unassigned | 13 | 0 | 13 | 0 |

Use `--motif-min-poly-a 25` for the last two columns and add
`--motif-strict` for the strict columns. The minimum overlap is 20 bases
in all four runs. At 25 As, 53 of the 56 interrupted runs already had
25 As before the interruption. Only six junction reads were new: three
with a truncated TSO and three with an early interruption. Three reads
contained two consecutive TSOs followed by poly(A). Each counts once.

### Earlier strict counts

With `--motif-strict` and the default thresholds, 74,155 reads have a TSO
match: 37,652 full and 36,503 partial only.

| Observation | Reads | Of these, fully covered by listed sequences and adjacent poly(A) |
| --- | ---: | ---: |
| Full TSO followed immediately by poly(A) | 261 | 56 |
| Partial TSO followed immediately by poly(A) | 72 | 9 |
| Full or partial TSO followed by a potential insert | 73,813 | 0 |

Of the 333 reads with a TSO next to poly(A), 65 were fully covered.
The other 268 had additional bases. Across the entire file, 69 reads
were fully covered, including four without a qualifying A run. These
counts describe this file and the supplied motif list, not all 10x
libraries.
