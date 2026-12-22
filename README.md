# seqcheck

`seqcheck` validates sequencing reads against a `seqspec`.

The paper scope is assay-aware QC, controlled error simulations, sampling,
ontology-based design comparison, and read-structure inference. The separate
`filter` command now supports bounded, opt-in read correction; this does not
change the frozen paper analyses or the exact QC measurements.
See [the release review](docs/paper/RELEASE_REVIEW.md) for the frozen scope,
validation records, and remaining publication steps.

This matters because a `seqspec` can be internally valid and still encode the wrong read geometry. A barcode, UMI, primer anchor, or feature can be placed in the wrong read, shifted to the wrong coordinates, or backed by the wrong whitelist. `seqcheck` reads the FASTQs directly and reports those mismatches.

## What `seqcheck` checks

`seqspec check` validates the `seqspec` file itself.

`seqcheck` validates the reads that the `seqspec` claims to describe.

In a 0.6.0 spec, `offset` is the number of bases skipped after the primer
in sequencing order. Positions in QC and filtering still start at zero in
the FASTQ. For example, skipping two bases of an eight-base barcode and
retaining four compares bases 3 through 6 of each oriented onlist entry.
An exact match to those four bases does not identify a unique full barcode.
Filtering does not add the skipped bases back. An absent offset means zero.

The QC commands keep sequence checks exact:

- no fuzzy barcode matching
- no approximate fixed-sequence matching
- no whole-read composition, duplication, or adapter-content modules

Optional `--distance hamming[:N]` or `--distance levenshtein[:N]` adds
nearest-onlist diagnostics to `onlist` and `check`. It does not change these
exact QC measurements or the filtering rules. `N` defaults to 1 and may be 1 or 2.

`filter` is separate from QC: by default, it keeps canonical exact matches unchanged and
attempts correction only on nonmatching reads. Corrections require one complete
design-compatible sequence under the permitted rules, not proof of the original
molecule. See [filtering and correction](docs/FILTER.md) for the typed rules,
ambiguity handling, quality policy, and limitations.

```bash
seqcheck filter -s spec.yaml -m rna -t perfect,substitution \
  --output-dir filtered reads.fastq.gz
```

Optional `--paired-recovery read-through` trims a supported short-insert
read-through suffix and repairs technical-mate `N` calls only from unambiguous
observed mate bases. The technical mate stays unchanged when already matching;
the trimmed insert may be shorter than the unchanged spec. Use
`--paired-min-length` to reject supported inserts too short for downstream use.
See [paired recovery requirements](docs/FILTER.md#optional-paired-read-through-recovery).

Optional `-t fixed-missing` fills fixed-region Ns from the seqspec only when
the original surrounding constraints have one supported location and
orientation. Filled bases are labeled as inferred and assigned Q0; unknown
barcode and UMI bases are not filled. See [fixed missing calls](docs/FILTER.md#filling-missing-fixed-calls).

Unlike measurement commands, `filter` streams all supplied records by default.
It groups files by their positions in the seqspec read file lists, requires all
mates in each selected group, and writes them in seqspec read order. A tuple is
retained only if every mate is eligible; record order stays synchronized. It does not replace
the source FASTQs and writes a decision log and hashed completion manifest.
Add `--write-rejected` (alias `--not-matching`) to also save rejected original
tuples in the output directory's `rejected/` subdirectory. Rejection can mean
an ambiguous correction or a failed mate, not just a nominal mismatch.

Base quality is summarized separately for every projected region. By default,
`quality` warns when more than 10% of bases in a region, or at any one position
within that region, are below Q20. Both
values are configurable.

Quality summaries include every observed base within a region, including bases
from truncated reads. Each position uses its own observed-base count. Exact
sequence matching still requires the whole projected region; its match fraction
is conditional on coverage, which is reported separately.

`coverage` and `check` distinguish a complete read from a complete region.
For example, a 95-base read can end four bases into a 16-base barcode. A
95-base FASTQ record covers the expected window but only part of the barcode.
The design alone does not imply a read error.

For a partial onlist region, `onlist` and `check` split `exact_onlist_count`
into `unique_onlist_count` and `ambiguous_onlist_count`. These count reads
matching one or several distinct full sequences at the projected coordinates.
`ambiguous_onlist_entry_count` counts full sequences that share their observed
bases with another entry, not reads. Offlist and short reads are counted
separately. These diagnostics do not fill missing bases or change filtering.

`composition` reports A/C/G/T and non-ACGT counts at every position in each
projected region. It is also included in `check`. Counts are case-insensitive
and use FASTQ orientation, including negative-strand reads. Truncated reads
contribute wherever they have a base; each position has its own `base_count`
denominator. Unobserved positions have zero counts, not a defined fraction.
Non-ACGT includes N and other ambiguous symbols. These are measurements, not
tests of uniform base composition. Memory grows with projected sequence length,
not the number of reads.

```bash
seqcheck composition -s spec.yaml -m rna -n 10000 --format json reads.fastq.gz
```

Read overlap has two separate checks. `seqspec check` reports the nominal fact
that declared reads cover the same region. `seqcheck overlap` then compares the
bases that both reads actually observe in each shared region segment. The bases
are compared in library orientation, so negative-strand reads are reverse
complemented before comparison.

Each run works on one modality and one or more explicit FASTQ paths.

### Measurement limits

Region measurements require exact read coordinates. A variable-length region can
make its own end and later boundaries uncertain. `seqcheck` reports these omitted
regions in `input_check` as `region_geometry_indeterminate`; it does not use maximum
lengths as observed boundaries. Exact intervals before that uncertainty remain
measurable. `cut` and `hist` refuse a requested region with uncertain coordinates.
Zero-width regions have no bases to measure and are omitted.

Offsets and orientation matches describe sequence evidence, not the biological
cause of an error. Shared barcode lists and repeated sequences can make a match
ambiguous. Random-region entropy is a sample statistic, not proof of a uniform
molecular population or a unique UMI location. `entropy_window_counts` gives the
covered and canonical counts for each tested offset; undefined entropy is `null`,
not zero. Exact sequence histograms can grow with the number of distinct reads.

Nominal schema and structure validation remains in the seqspec library. seqcheck
calls that validator before measuring reads; it does not maintain a second spec
validator.

### Input contract

FASTQ input uses Phred+33 scores and supports wrapped sequence/quality lines and
CRLF line endings. Malformed record boundaries, missing names, and unequal
sequence/quality lengths are errors. Tuple matching ignores header comments and
terminal `/1` or `/2` for compatibility with common FASTQ naming, but still
requires matching record IDs. A tuple can contain any number of declared read
objects, not just two. By default, `-n` inspects a prefix and does not validate
unread records. `--sampling reservoir --seed 17` instead streams the full input
and retains N synchronized tuples for measurement. `-n 0` streams all records.

Gzip is detected by content for both FASTQs and onlists, including concatenated
members, regardless of the filename or URL query string. SeqCheck uses SeqSpec
to verify each loaded onlist before counting matches. A declared MD5 must match
the uncompressed bytes or, for older gzip lists, the stored bytes. A mismatch
is a reference error, not an offlist read. Onlists must contain
concrete A/C/G/T sequences within the region's declared length range. Tables must
identify one unambiguous sequence column. Invalid entries, tied candidate columns,
and quoted delimiters are errors, not silently dropped rows or merged lists.
For alternate i5 workflow columns, supply the intended column as a separate list.

## Formal read model

`formal/` contains a small Lean 4 model of segmented molecules, strand-aware
read projections, sequence and region edits, clipping, and additive QC metrics.
It checks the mathematical consequences used by the simulated-error analysis;
it does not verify that a seqspec is biologically correct or prove that the Rust
implementation conforms to the model.

`registry/mechanical_errors.json` defines the mechanical operator set relative
to the model's declared states and the observable read-spec discrepancies
reported by seqcheck. See
`docs/MECHANICAL_ERROR_REGISTRY.md` for the interpretation rules.

```bash
formal/check.sh
```

## Installation

Install the development version:

```bash
cargo install --git https://github.com/sbooeshaghi/seqcheck --branch devel --locked
```

Or install from a local clone. Cargo fetches the pinned seqspec revision; a sibling
seqspec checkout is not needed to build or install the tool.

```bash
cargo install --path . --locked
```

For the full Rust test suite, check out that same seqspec revision beside this
repository: three compatibility tests use its existing FASTQ fixtures. CI sets
up this layout before running `cargo test --locked`. Generated analyses and
manuscript drafts are not part of the tool distribution.

## Quick start

Aggregate and focused measurement commands use the same core interface:

```bash
seqcheck <command> -s SPEC -m MODALITY [-n N] [--format text|json] FASTQ...
```

Arguments:

- `-s, --spec`: path to the `seqspec` YAML file
- `-m, --modality`: modality to inspect
- `-n, --n-reads`: number of reads to inspect per FASTQ. `0` means all reads
- `--format text|json`: human-readable text or structured JSON output
- `--auth-profile`: optional auth profile for remote resources declared in the seqspec
- `FASTQ...`: one or more FASTQ files to inspect

Auth profiles require HTTPS when sending credentials. Use an auth profile
instead of credentials embedded in a URL. The original URL is used for
retrieval. Reports omit remote query parameters and fragments.

`check` and `quality` also accept:

- `--minimum-phred`: score below which a base is low quality; default `20`
- `--maximum-low-quality-fraction`: largest allowed low-quality fraction in a region; default `0.1`

`check` and `overlap` also accept:

- `--maximum-overlap-mismatch-fraction`: largest allowed mismatch fraction across a shared region or at one region position; default `0.01`
- `--minimum-overlap-comparable-fraction`: smallest required comparable fraction across a shared region and at each position; default `0.9`

FASTQ paths are resolved against the spec in this order:

1. `file_id`
2. `filename`
3. `url` basename
4. `read_id`

Run the core checks in one report:

```bash
seqcheck check \
  --format json \
  -o report.json \
  -s tests/fixtures/synthetic/spec.yaml \
  -m rna \
  -n 0 \
  tests/fixtures/synthetic/fastqs/synthetic_R1.fastq
```

Render that JSON as a self-contained HTML report:

```bash
seqcheck report -i report.json -o report.html
```

## Inspect and Extract Reads

`check` now includes per-FASTQ joint sequence agreement: expected length,
coverage of projected regions, and exact fixed/onlist matching in the same
record. Matching, mismatching, and unresolved counts partition the inspected
records. Unresolved geometry is not a match; a known violation establishes a
mismatch even if other regions cannot be checked. This is not a quality or UMI
uniqueness test. Add `--require-canonical` to also require A/C/G/T-only reads,
as in the Parse joint-agreement analysis.

For example, an `N` in an otherwise unconstrained UMI can match the read
structure. It fails `--require-canonical` and is not eligible for
`filter -t perfect`. Structural agreement alone is not a filtering decision.

### Read Structure Patterns

`check` also counts which regional observations occur together within each
FASTQ record. The `read_structure` result reports every observed coarse pattern,
its count and fraction of inspected reads, and one representative read name and
original record index. Text and HTML show the ten most frequent patterns; JSON
retains all counted patterns. The `top_10_fraction` metric reports their combined
coverage. These are per-read-object counts, not cross-FASTQ tuple-pattern counts.

Each fixed/onlist region records agreement at its declared interval separately
from localization. Exactly one full exact hit across both orientations gives a
position offset and orientation. No hits means **no exact match**, not deletion.
Multiple candidates mean **ambiguous**, not a forced assignment. A barcode may
match its declared position and still have ambiguous hits elsewhere. Random
regions are not independently localized. Different ambiguous candidate sets
can share one coarse pattern; `inspect` exposes the complete candidates.

`joint_placement` resolves candidates using the read structure. It finds
non-overlapping chains in declared region order, testing both whole-read
orientations. It first maximizes the number of placed regions, then the number
of gaps that retain their declared length. Gaps can span missing regions.
There is no preference for an offset of zero and no approximate sequence matching.
The output reports both counts (`matched_regions` and `preserved_gaps`).

A region is `resolved` only when the same position and orientation occur in
every best chain. Ties in position, orientation, or whether a region is placed
remain `ambiguous`. `not_placed` means exact hits exist but none belongs to a
best chain; `missing` means no exact hits. For example, two barcode regions
using the same list can resolve to different positions when both fit around a
linker. An incidental barcode-list hit inside that linker cannot occupy both
regions in the same chain. Random regions provide nominal spacing, not hits.

Resolution is conditional on this order-and-spacing model, not proof of the
original molecule or of an error's cause. Rearranged regions or mixed orientations
need not fit a single chain; their independent evidence remains available.
Joint placement does not change declared-position QC or the agreement outcome.
Existing findings such as `multiple_hits` still describe independent evidence,
not ambiguity after joint resolution. Select a particular joint arrangement
using its structure-pattern ID.

`mechanical_patterns` separately counts conservative fixed-anchor observations:
common offsets, reflected reverse complements, changed order, mixed orientations,
and changed spacing. A read can contribute to several kinds. `inspect` returns
the supporting coordinates and non-exhaustive compatible operator IDs;
`extract --pattern mixed_orientation` selects the original records. These
observations do not establish a unique edit history or a recoverable read.
See [read recovery and interpretation](docs/READ_RECOVERY.md) for the limits.

Patterns include observed length, joint agreement, unresolved geometry, and
declared fixed/onlist intervals, but not sequence identities or quality values.
Their frequencies describe measured disagreements, not uniquely identified
experimental errors or chimeras. Empty inputs have no patterns and a null
`top_10_fraction`. Sampling method and scope remain in `input_check`.

Pattern schema `0.2.0` includes joint placement, so IDs differ from the earlier
`0.1.0` independent-hit patterns. Regenerate reports before selecting these new
patterns; old JSON reports remain readable.

Each pattern has a versioned `structure:<sha256>` ID. `inspect` returns the same
definition as `structure_pattern` and its ID as `structure_pattern_id`. Set
`PATTERN_ID` to an ID from the report to inspect or extract its members:

```bash
seqcheck inspect -s spec.yaml -m rna -n 0 \
  --structure-pattern "$PATTERN_ID" reads.fastq
seqcheck extract -s spec.yaml -m rna -n 0 \
  --structure-pattern "$PATTERN_ID" -o selected.fastq reads.fastq
```

Use the same spec and `--require-canonical` policy as the original check. IDs
describe the versioned read-pattern definition, not a fingerprint of the full
spec or a globally unique error class. Repeated `--structure-pattern` values
select alternatives. With multiple FASTQs, a matching read selects its entire
supplied tuple by default; use `--output-dir` for extraction or `--independent`
to opt out of tuple retention. `--summary` records the chosen IDs and counts.

Counting defaults to at most 10,000 distinct patterns **per input**. Increase
`check --max-structure-patterns N` if needed. Exceeding the limit fails without
publishing a partial report; rare patterns are never silently dropped. The
counter is memory-resident, not disk-backed. No new alignment pass is added:
pattern counts reuse the fixed/onlist evidence already computed by `check`.

`inspect` streams JSONL with per-read findings and exact sequence-hit positions.
Positions are zero-based in the original FASTQ orientation; region intervals
are half-open. Subtract the declared region start to obtain a hit's offset.
Each JSONL object contains the supplied read tuple, including input identities,
record ordinals, and a flag indicating whether the declared tuple is complete.
Names alone are not unique record identifiers.

```bash
seqcheck inspect -s spec.yaml -m rna -n 0 reads.fastq > observations.jsonl
seqcheck inspect -s spec.yaml -m rna -r linker-2 --finding displaced reads.fastq
seqcheck extract -s spec.yaml -m rna -n 0 --require-canonical \
  --agreement match -o matching.fastq reads.fastq
```

For multiple read objects, a finding in **any** supplied read selects the whole
supplied tuple. `--agreement match` instead requires **all** supplied reads to
match. Known violations make the supplied tuple a mismatch; otherwise unresolved
reads make it unresolved. Supplying a subset does not establish agreement for
missing read objects. Use `--independent` explicitly to select each input on its
own. Tuple streams must have matching normalized record names and equal record
counts within the inspected prefix. No sorting or inferred pairing is performed.
For declared files, synchronized inputs must also have the same position
in each read's file list. `complete_declared_tuple` refers to the selected
position; `all_declared_files_supplied` refers to the whole modality.

```bash
seqcheck extract -s spec.yaml -m rna -n 0 --finding offlist \
  --output-dir selected read1.fastq index.fastq read2.fastq
```

Multiple inputs require `--output-dir`; each input keeps its original filename
inside a numbered subdirectory, for example `selected/01/read1.fastq.gz`.
These files can be passed directly to `check` with the original spec. Outputs
ending in `.gz` are gzip-compressed; other outputs and stdout are plain FASTQ.
Extraction retains headers, sequence case, and quality scores,
normalizing wrapping and separators to four-line FASTQ. File outputs are staged
until scanning succeeds and never replace existing files. Stdout is streaming;
consumers must check the exit status because a later input error can follow
earlier output. QC findings do not themselves make execution fail.

Finding codes are `length_mismatch`, `uncovered`, `fixed_mismatch`, `offlist`,
`displaced`, `reverse_complement_hit`, `multiple_hits`, `non_acgt`, `low_quality`,
and `geometry_unresolved`. Repeated `--finding` values select alternatives;
`--region-id` restricts them to the same region. `low_quality` uses the fraction
of observed bases in that individual region instance, not the aggregate
worst-position statistic. Both use the documented Phred threshold. Opposite-
orientation or multiple hits are evidence, not unique reversal or duplication
calls; palindromic and repeated sequences can satisfy these findings while still
matching at the declared position.

### Technical sequences

To look for known technical sequences, supply a two-column file of names
and sequences. For example, to count the 10x template-switching oligo (TSO)
in the bundled R2 reads:

```bash
seqcheck motif -s examples/10xv3/spec.yaml -m rna -n 0 \
  --motifs examples/10xv3/motifs.tsv examples/10xv3/fastqs/R2.fastq.gz
```

The report distinguishes a motif followed by a possible insert from a
motif followed immediately by poly(A). It also detects motifs missing
one or two terminal bases next to poly(A) and reports a single base
interrupting an A run. Use `--motif-strict` to disable both rules.
Reads with an unexplained interruption are counted separately from
fully covered reads. Neither observation changes filtering.

Use the same `--motifs` option with `check` or `inspect`. To see only reads
with a hit inside a resolved random biological region, use
`inspect --motifs motifs.tsv --motif-unexpected-only`. See
[motif checks](docs/MOTIF.md) for thresholds, coordinates, and limitations.

### Sampling and Output Contracts

Opt-in `check --library-search` and `inspect --library-search` search full fixed
sequences and onlist entries from the shared library across each read. They
report unexpected positions, regions outside the declared read span, and
uniquely localized adjacent-region evidence. Isolated barcode-list hits are not
treated as errors. Exact agreement and filtering remain unchanged. See
[library-wide sequence checks](docs/LIBRARY_SEARCH.md) for evidence rules and
inspection selection.

`--sampling reservoir -n N --seed 17` selects whole supplied tuples once, then
reuses them for QC, inspection, extraction, and overlap. Memory is bounded by N
retained tuples; the full stream is parsed, including discarded records. Original
record ordinals are retained and outputs remain in source order. Files belonging
to the same read object cannot be zipped as different tuple members; process them
independently. Filters run after sampling and never top up the sample.

`inspect` and `extract` accept `--summary selection.json` to record input counts,
selection options, and sampling provenance even when no reads are selected.
Multi-file extraction requires a new or empty output directory and publishes
`complete.json` last. Use its explicit output list, not a glob of unrelated files.
A failed publish may leave individual files but never a completion marker. All
file outputs, including metric JSON and HTML, refuse to overwrite existing paths.

`--pattern` selects exact fixed-anchor patterns: `common_offset`,
`reflected_reverse_complement`, or `anchor_order_change`. At least two fixed
anchors must each have a unique position and orientation. Repeated, absent, or
palindromic anchors leave these patterns unresolved. These are observed patterns,
not proof of a unique generating error or biological cause.

Metric commands accept `--fail-on warning|error`. The report is written first;
status 3 means the chosen QC threshold was reached. Status 1 denotes execution
failure, or an error assessment under the legacy default policy; status 2 denotes
invalid CLI arguments. Warning assessments do not fail by default. Streaming
consumers must always check the process exit status.

```bash
seqcheck check -s spec.yaml -m rna --sampling reservoir -n 10000 \
  --seed 17 --format json reads.fastq.gz | seqcheck report -i - -o qc.html
seqcheck infer -m rna --catalog sequences.json -o candidate.yaml reads.fastq.gz
```

`infer` is native Rust and exports a provisional seqspec, supporting evidence,
and oriented barcode lists. It leaves biological roles and unsequenced structure
unknown. See [Read-Structure Inference](docs/INFERENCE.md) for the catalog format,
model, output meaning, and validation boundary.

## IGVF Audit Runner

The repo includes a standalone audit helper for IGVF seqspec-backed FASTQ datasets:

The study scripts are experimental. The older calibration, ontology evaluation,
and IGVF cache/review workflows still have known evidence and provenance problems;
see `docs/SEQCHECK_CLEANUP_AUDIT_2026_09_04.md` before using their outputs in the paper.

```bash
python scripts/igvf_audit.py --output-root tmp/igvf_audit --limit 10 --public-only
```

The runner expects:

- a usable `seqcheck` binary, typically `target/debug/seqcheck` during local development
- a usable `seqspec` command, or a sibling `../seqspec` checkout that the script can call directly

Optional overrides:

```bash
export SEQCHECK_BIN=/path/to/seqcheck
export SEQSPEC_BIN=/path/to/seqspec
```

The runner:

- enumerates released, validated IGVF seqspec configuration files through the portal API
- queries `seqspec` directly on the remote seqspec URL to get the file version, modalities, and expected FASTQ contracts
- runs `seqcheck` directly on the remote seqspec URL and remote FASTQ URLs
- runs `seqcheck check` per modality and stores one JSON report per run
- writes flat `runs`, `diagnostics`, `metrics`, `failures`, and `lab_summary` catalogs
- records seqcheck, seqspec, and FastQC identities in a study manifest
- keys cached reports by tool, input, sampling, and report-schema identity
- validates that reports and flat catalogs reconcile before returning success

Portal seqspec YAMLs are often old tagged `v0.3.x` files. The current remote audit path relies on the toolchain itself to handle those:

- `seqspec version`, `seqspec info`, and `seqspec file` work on remote seqspec URLs
- `seqcheck` upgrades old seqspecs internally before validating reads

The runner no longer downloads or stages local spec or FASTQ inputs.

For controlled-access FASTQs, define a matching `igvf` auth profile in both `seqspec` and `seqcheck`, then export the required credential env vars for those profiles.

If the credentials are not ready, the runner will still audit public data, but controlled-access FASTQs will be skipped.

Example:

```bash
export IGVF_ACCESS_KEY_ID=...
export IGVF_ACCESS_KEY_SECRET=...
```

The runner passes `--auth-profile igvf` to `seqspec` and `seqcheck` only when the local profile exists and its configured env vars are set.

## Study FASTQ Sampler

The study sampler creates bounded prefix or seeded reservoir samples without
changing FASTQ records. Reservoir sampling reads the complete source stream but
retains only the requested records in memory.

```bash
python scripts/sample_fastq.py \
  --input R1.fastq.gz \
  --input R2.fastq.gz \
  --output-root tmp/sample-seed-17 \
  --method reservoir \
  --n-reads 10000 \
  --seed 17 \
  --synchronize-mates
```

`--synchronize-mates` checks normalized read names in lockstep and uses one
shared reservoir for every input. The output manifest records source metadata,
sampling settings, sampler identity, record counts, and output checksums.

## Commands

Use `seqcheck --help` for the command inventory and `seqcheck COMMAND --help`
for its arguments. `check` summarizes measurements, `inspect` exposes read-level
evidence, `extract` selects original reads, and `infer` proposes a read structure.
Focused commands measure one property; `cut` and `hist` examine region sequences.

`seqcheck check` runs:

- `input_check`
- `length`
- `coverage`
- `quality`
- `composition`
- `overlap`
- `primer`
- `fixed`
- `onlist`
- `random`

Add `--motifs TSV` for `motif`, or `--library-search` for sequences
declared in the library. Neither diagnostic changes agreement or filtering.

It does not run `cut` or `hist`. Those remain drill-down tools.

## HTML Report

`seqcheck report` takes an existing JSON report and writes one offline HTML file:

```bash
seqcheck report -i report.json -o report.html
```

Arguments:

- `-i, --input`: path to a `seqcheck` JSON report
- `-o, --output`: path to the output HTML report
- `--spec`: explicit seqspec YAML path for the library diagram; an unreadable override is an error. Otherwise the renderer uses an absolute local `meta.spec` path when available. Old reports with relative paths require this override; the renderer does not guess a directory.

The HTML report is built from the same atomic result objects used in the JSON output. It includes:

- a header with report metadata
- a run section with clearly labeled partial/example commands, not a complete record of the original flags
- the seqspec library structure diagram when the spec is available
- severity counts
- a flat result list sorted by severity, with expandable expected and observed detail

New CLI reports record an absolute local spec path. This is not a content hash;
retain the original spec with the report. Library diagrams use maximum declared
lengths for their nominal layout. The header reports the requested sampling limit,
not an observed count. A result without assessments is shown as `unassessed`, not
as a pass. Unsupported report schema versions and malformed metric shapes are
rejected before rendering.

## Objects and Check Scope

`seqcheck` works on a small set of objects. Each check attaches to the narrowest object that makes sense. These scopes also appear in the JSON report through the `files`, `reads`, and `regions` id lists on each result.

| Object | Meaning in `seqcheck` | Checks on that object |
| --- | --- | --- |
| input set | The supplied FASTQs resolved against the seqspec for one modality | `input_check`, `library_coverage` |
| resolved read | One matched seqspec file/read pair and its read geometry | `length`, file-level `coverage`, `primer` |
| projected region | One seqspec region projected onto one resolved read | region-level `coverage`, `quality`, `composition`, `cut`, `hist` |
| shared region segment | The part of one seqspec leaf region covered by two declared reads and observed in paired FASTQs | `overlap` |
| fixed region | A projected region with `sequence_type=fixed` | `fixed` |
| onlist region | A projected region with `sequence_type=onlist` | `onlist` |
| random region | A projected region with `sequence_type=random` | `random` |
| concrete primer anchor | A fixed A/C/G/T region referenced by `primer_id` for a resolved read | `primer` |

## Check Catalog

The table below summarizes the read-based checks.

| Command | Inputs | Check | Reports |
| --- | --- | --- | --- |
| `length` | `spec`, `modality`, one or more FASTQs, optional `n_reads` | Compare each observed read length to the matched read's `min_len` and `max_len` in the seqspec. | Sampled count, expected min/max length, observed min/max length, out-of-range count, out-of-range fraction |
| `coverage` | `spec`, `modality`, one or more FASTQs, optional `n_reads` | Compare the supplied read windows with each library region, then check record lengths against their windows. | Library coverage, expected coordinates, full/partial/absent/indeterminate counts, projected-window and full-read coverage |
| `quality` | `spec`, `modality`, one or more FASTQs, optional `n_reads`, optional quality policy | Decode Phred+33 scores within each projected region and compare the region-wide and per-position low-quality fractions with the policy. | Covered count/fraction, base count, mean/minimum/maximum Phred, low-quality count/fraction, and mean Phred and low-quality fraction by region position |
| `composition` | `spec`, `modality`, one or more FASTQs, optional `n_reads` | Count bases at each projected region position, including partial reads, without assuming uniform composition. | One-based region/read positions; observed-base denominator and A/C/G/T/non-ACGT counts at every position, including unobserved positions |
| `overlap` | `spec`, `modality`, paired FASTQs, optional `n_reads`, optional overlap policy | Partition each declared read overlap at seqspec leaf-region boundaries, orient both observations to the library, and compare canonical base pairs within each shared segment. | Declared region and read coordinates, paired and fully observed record counts, matching, mismatching, and unresolved base counts, comparable, agreement, and mismatch fractions, fully matching record fraction, and mismatch fraction by region position |
| `fixed` | `spec`, `modality`, one or more FASTQs, optional `n_reads` | Extract each `sequence_type=fixed` slice and compare it exactly to the sequence stored in seqspec. Regions on a negative-strand read are reverse-complemented into read orientation; a partial negative-strand projection uses the region suffix before reverse complementation. The command also scans the full read for shifted exact hits. | Sampled count, covered count/fraction, short-read count, exact-match count/fraction, orientation counts, all-hit and closest-hit-per-read offset histograms, aligned/displaced/absent counts and fractions, multi-hit count, top non-matching sequences |
| `onlist` | `spec`, `modality`, one or more FASTQs, optional `n_reads` | Extract each `sequence_type=onlist` slice and test exact membership in the loaded whitelist. A partial positive-strand projection uses the onlist prefix. A partial negative-strand projection uses the suffix and reverse-complements it into read orientation. The command also scans the full read for shifted onlist windows. | Sampled count, covered count/fraction, short-read count, exact-onlist count/fraction, offlist count, all-hit and closest-hit-per-read offset histograms, aligned/displaced/absent counts and fractions, multi-hit count/fraction, top offlist sequences, onlist source, source and projected onlist sizes |
| `primer` | `spec`, `modality`, one or more FASTQs, optional `n_reads` | For a concrete fixed `primer_id` anchor, scan the full read for exact primer-sequence and reverse-complement hits. Zero-length or non-concrete anchors are not read checks and are omitted. | Primer sequence/length, start-hit and internal-hit counts/fractions for forward and reverse-complement matches, absent count/fraction, top hit positions |
| `random` | `spec`, `modality`, one or more FASTQs, optional `n_reads` | Extract each `sequence_type=random` slice, group exact observed sequences, and compute Shannon entropy over canonical A/C/G/T sequences. Sequences containing ambiguous bases are reported separately and excluded from entropy. | Sampled count, covered count/fraction, short-read count, unique and ambiguous sequence counts/fractions, entropy in bits, theoretical and finite-sample upper bounds, expected plug-in entropy under uniform sampling, entropy ratios, candidate-window entropy by offset, top observed sequences |
| `cut` | `spec`, `modality`, one or more FASTQs, required `region_id`, optional `n_reads` | Extract the exact sequence slice for one named region from each covered read. | Sampled count, covered count, short-read count, extracted sequence per covered read |
| `hist` | `spec`, `modality`, one or more FASTQs, required `region_id`, optional `n_reads` | Extract the exact sequence slice for one named region and count exact sequence occurrences across reads. | Sampled count, covered count, short-read count, exact histogram of observed region sequences |

`fixed` and `onlist` also search the reverse complement of the expected
read-oriented sequence or barcode list. These observations are included in
`check`; no additional command is needed. `orientation_match_counts` assigns
each sampled read to `expected_only`, `reverse_complement_only`, `both`, or
`neither`, based on exact hits anywhere in that read. `both` is ambiguous
orientation evidence, not a unique assignment. Palindromic sequences and lists
containing reverse-complement pairs can produce this result.

`reverse_complement_offset_histogram` counts all opposite-orientation hits;
`reverse_complement_read_offset_histogram` counts the closest hit per read.
Offsets always use the original FASTQ coordinates minus the declared region
start, including for reverse-complement hits. Equal-distance ties use the earlier
hit. `reverse_complement_multi_hit_count` reports reads with multiple such hits.
Shared barcode lists can match more than one region, so a closest hit is not
proof of a unique region location. Existing match fractions and QC assessments
still test the declared coordinates and orientation. The fixed check's older
`orientation_counts` metric remains a comparison of four library-sequence
transforms at those declared coordinates, not a whole-read orientation call.

`hist` and `random` count uppercase sequences; `cut` and `extract` preserve
the original case. `random` and `check` limit the number of distinct
sequence entries across all random regions and their offset windows to
5,000,000 per input. If the limit is reached, adding a new entry fails
instead of reporting approximate results. Use a smaller sample or raise
`--max-random-sequences` when memory permits.

The random-region entropy fraction is descriptive. It compares the observed
canonical sequence distribution with the maximum entropy possible for the
sample size and region length. It is not a bias-corrected estimate of the full
UMI distribution; for example, an all-unique finite sample has a value of 1.

`overlap` compares FASTQ records in order after removing a terminal `/1` or
`/2` from each record name. Different normalized names stop the command rather
than producing false mismatch evidence. When a read declares multiple files,
files at the same position in each read's `files` list are treated as pairs.
Only A, C, G, and T pairs contribute to agreement; a pair containing an
ambiguous base is reported as unresolved. Region and read coordinates use the
same `max_len` projection model used by seqspec. If a variable-length region
lies between a read anchor and the shared segment, exact equivalent bases cannot
be located from the declaration alone. seqcheck reports the region as
`overlap_geometry_indeterminate` and does not make an agreement claim. The same
interpretation is reported when allowed region contraction can create an
overlap that is absent from the maximum-length projection. Agreement requires
the configured comparable fraction across the region and at every position, so
a well-observed cycle cannot hide a poorly observed cycle.

`version` is a utility command, not a read check. It reports the `seqcheck` version, the seqspec file version, and the assay id.

## Seqspec-Aware Scope

The current check model covers the parts of seqspec that make a testable claim
about observed reads. `sequence_type` determines how a region sequence is
checked. `region_type` is retained in the result so the same check can be
grouped across assays; an ontology term does not change the check or threshold.

| Declared information | Owner | Read-based result |
| --- | --- | --- |
| Schema, region tree, nominal coordinates, declared resources, and nominal read overlap | `seqspec check` | None; these do not require reads |
| File and read association | `input_check` | Whether supplied FASTQs match declared files and reads |
| Read `min_len` and `max_len` | `length` | Observed read-length agreement |
| Read-to-region projection | `coverage`, `quality` | Region coverage and region-specific Phred scores |
| Fixed sequence | `fixed` | Exact sequence agreement and shifted motif positions |
| Onlist sequence | `onlist` | Exact membership in the declared list |
| Random sequence | `random` | Finite-sample sequence diversity |
| Concrete primer anchor | `primer` | Primer carryover or internal primer hits |
| Shared region projection | `overlap` | Agreement between paired observations of the same region bases |
| Region ontology terms | Report aggregation | Comparable region-level results across assays |

## Check Outcomes

Not every check uses all four outcomes. The table below gives the usual meaning of each outcome for each check.

| Check | What it checks | `Pass` means | `Warning` means | `Error` means | `Interpretation` means |
| --- | --- | --- | --- | --- | --- |
| `input_check` | Matches the supplied FASTQs to seqspec file ids and read ids. | The expected files matched uniquely. | Expected files were not supplied. | The supplied FASTQs cannot be matched uniquely to the seqspec. | Usually not emitted here. |
| `length` | Compares observed read lengths to the seqspec `min_len` and `max_len`. | The sampled reads stay within the declared range. | Some reads fall outside the declared range. | Usually not emitted here. | Usually not emitted here. |
| `coverage` | Compares read windows and observed lengths with library regions. | Reads cover the projected geometry or an entire region. | Some records fall short of the projected window. | Usually not emitted here. | A window covers only part of a region or its extent is uncertain. |
| `quality` | Checks Phred+33 scores separately within every projected region. | The region-wide and per-position low-quality fractions are within the configured policy. | Either low-quality fraction exceeds the policy, no reads were observed, or the region was not covered. | Usually not emitted here. | Usually not emitted here. |
| `overlap` | Checks whether paired reads agree on bases observed within the same declared region segment. | Enough declared base pairs are comparable, and mismatch fractions across the region and at every position are within the configured policy. | Evidence is incomplete, a mismatch fraction exceeds the policy, no mutually observed or comparable bases were available, or paired files have different record counts. | Record-name mismatches stop the command because the reads cannot be paired safely. | Variable-length geometry or the absence of an applicable overlap is reported without an agreement claim. |
| `primer` | Checks whether a concrete fixed primer motif occurs in the reads. | The primer is absent, consistent with sequencing starting after it. | No reads were observed. | Usually not emitted here. | A primer motif occurs in the read. |
| `fixed` | Checks fixed regions such as linkers or adapters. | The fixed region matches exactly in covered reads. | The exact match fraction is low or absent. | Usually not emitted here. | The region matches only part of the time, often in one dominant orientation. |
| `onlist` | Checks barcodes, indices, or other onlist-backed regions against their whitelist. | The covered sequences match the projected list. | Some covered sequences are offlist. | Resource failures stop the command and should be diagnosed with `seqspec check`. | Matches to partial regions may identify one or several full entries. |
| `random` | Summarizes the sequence distribution of random regions such as UMI, barcode, cDNA, or scaffold sequence. | Usually not the main output of this check. | Usually not emitted here. | Usually not emitted here. | Reports entropy and the most frequent observed sequences. |

## Report Format

`check` and focused measurement commands emit this object with `--format json`:

- `report_schema_version`
- `meta`
- `results`

`meta` contains:

- `seqcheck_version`: the producing tool version (absent in older reports)
- `command`
- `spec`
- `modality`
- `requested_reads`

`results` is a flat list of atomic result objects. A single command can emit many results. Each result has:

- `check`
- `files`
- `reads`
- `regions`
- `expected`
- `observed`
- `assessment`

`files`, `reads`, and `regions` are seqspec ids only. They point back to entities already defined in the spec.

`expected` and `observed` use the same metric-item shape:

- `id`
- `name`
- `description`
- `data`

`data` is shallow and typed:

- `kind`: `scalar`, `series`, or `records`
- `value`
- `unit` when it matters

`assessment` carries the interpretation:

- `type`: `pass`, `warning`, `error`, or `interpretation`
- `code`
- `description`
- `expected_ids`
- `observed_ids`

This makes the JSON the source of truth. Stdout is rendered from the same result objects, so the human-readable report and the machine-readable report describe the same checks.

`inspect` instead emits one JSONL object per selected supplied tuple. `extract`
emits FASTQ, with optional JSON summaries and a completion marker for directory
outputs. `infer` emits seqspec YAML and a separate evidence JSON. These JSON
envelopes contain `schema_version` and `seqcheck_version`: schema versions identify
the output contract, while tool versions identify the producer. Older reports
without a producer version remain readable; their version is not guessed.

Each successful report emits an `input_check` result first. It records:

- the expected FASTQ inventory from the seqspec for that modality
- the supplied inputs
- the resolved matches
- any expected files that were not supplied

Missing expected files are warnings, not hard failures, so subset runs remain valid.

`coverage` emits four kinds of results:

- one `input_check` result per invocation
- one file-level `coverage` result per matched file/read
- one region-level `coverage` result per matched file/read/region
- one `library_coverage` result across the supplied inputs

`library_coverage` lists each leaf in `library_regions`. It counts shared
positions once, even on opposite strands. A region outside all supplied
windows is `absent`, including when a mate was not supplied. Uncertain
boundaries are `indeterminate`, not absent. This result describes the design,
not the number of bases observed in the FASTQ.

In each region-level result, `covered_count` and `covered_fraction` still refer
to the projected window. The four counts `full_region_count`,
`partial_region_count`, `absent_region_count` and `indeterminate_region_count`
partition the sampled records by how much of the declared region they cover.

`overlap` emits one result per matched file pair, read pair, and shared leaf
region. If an overlap crosses a region boundary, each region receives its own
result and assessment. If no operational comparison applies, it emits one
interpretation result rather than silently omitting the check.

Abbreviated JSON example:

```json
{
  "report_schema_version": "0.1.0",
  "meta": {
    "command": "coverage",
    "spec": "../seqspec/tests/fixtures/spec.yaml",
    "modality": "rna",
    "requested_reads": 100
  },
  "results": [
    {
      "check": "input_check",
      "files": ["rna_R1_SRR18677638.fastq.gz", "rna_R2_SRR18677638.fastq.gz"],
      "reads": ["rna_R1", "rna_R2"],
      "regions": [],
      "expected": [...],
      "observed": [...],
      "assessment": [...]
    },
    {
      "check": "coverage",
      "files": ["rna_R1_SRR18677638.fastq.gz"],
      "reads": ["rna_R1"],
      "regions": ["rna_umi"],
      "expected": [...],
      "observed": [...],
      "assessment": [...]
    }
  ]
}
```

Abbreviated stdout for the same schema:

```text
seqcheck coverage
spec: ../seqspec/tests/fixtures/spec.yaml
modality: rna
requested_reads: 100

check: input_check
files: rna_R1_SRR18677638.fastq.gz, rna_R2_SRR18677638.fastq.gz
reads: rna_R1, rna_R2
regions: (none)
assessment:
  - [pass] all_expected_files_matched: All expected modality files were supplied and matched uniquely.

check: coverage
files: rna_R1_SRR18677638.fastq.gz
reads: rna_R1
regions: rna_umi
assessment:
  - [pass] region_coverage_complete: All sampled reads cover region 'rna_umi'.
expected:
  - expected_region:
    - name=UMI region_id=rna_umi region_type=umi sequence_type=random start=16 stop=28
observed:
  - sampled_count: 100 count
  - covered_count: 100 count
  - covered_fraction: 1 fraction
```

## Remote Auth

Some seqspec files point at remote whitelist or reference resources that require HTTP auth. `seqcheck` resolves remote auth by host and applies it through one shared fetch path.

Auth profiles live in `auth.toml` and point to env vars, not raw secrets on the command line. `seqcheck` looks for the config in this order:

1. `SEQCHECK_AUTH_CONFIG`
2. `$XDG_CONFIG_HOME/seqcheck/auth.toml`
3. `$HOME/.config/seqcheck/auth.toml`

Example config:

```toml
[profiles.igvf]
hosts = ["api.data.igvf.org", "data.igvf.org"]
kind = "basic"
username_env = "IGVF_ACCESS_KEY_ID"
password_env = "IGVF_ACCESS_KEY_SECRET"
```

You can also initialize the same profile directly:

```bash
seqcheck auth init \
  --profile igvf \
  --host api.data.igvf.org \
  --host data.igvf.org \
  --kind basic \
  --username-env IGVF_ACCESS_KEY_ID \
  --password-env IGVF_ACCESS_KEY_SECRET
```

Example usage:

```bash
export IGVF_ACCESS_KEY_ID=...
export IGVF_ACCESS_KEY_SECRET=...

seqcheck onlist \
  --auth-profile igvf \
  -s spec.yaml \
  -m crispr \
  sample_R1.fastq.gz
```

If `--auth-profile` is omitted, `seqcheck` matches profiles by URL host. If a named profile is supplied, the host must still match that profile.

Hidden auth helpers for local debugging:

```bash
seqcheck auth path
seqcheck auth list
seqcheck auth resolve https://api.data.igvf.org/reference-files/...
```

`onlist` reads remote whitelist files directly from their URL. It does not require a local staged copy. If a whitelist cannot be loaded, the command stops and points the user to `seqspec check`, which owns validation of declared resources.

### Optional Onlist Distance Diagnostics

```bash
seqcheck onlist -s spec.yaml -m rna --distance hamming:2 reads.fastq.gz
seqcheck check -s spec.yaml -m rna --distance levenshtein reads.fastq.gz
```

Use `hamming` for substitutions only, or `levenshtein` for substitutions,
insertions and deletions. The optional `:N` sets a maximum of one or two edits;
without it, the limit is one. A single `METRIC[:N]` value avoids confusing an
optional number with a FASTQ filename. Without `--distance`, reports and
assessments are unchanged, and no distance search is performed.

The diagnostic compares the extracted **declared slice** with the same projected,
read-oriented onlist used for exact QC. It does not change orientation or move
the slice boundary. In particular, Levenshtein distance is not a search for
longer or shorter barcode windows in the read. Existing localization metrics
report displaced exact hits separately.

`distance_counts` partitions covered canonical slices into exact matches, unique
nearest candidates, and equally near candidates by distance. Separate metrics
count slices with no nearby candidate and slices containing non-ACGT bases.
Unknown bases are not guessed. Exact matches take precedence; additional
candidates around an exact match are not searched.

`distance_edit_profile` reports observed versus candidate bases, edit type,
one-based region and read positions, mean reported quality, Q30 counts, and
Phred histograms. Only unique nearest candidates with one optimal edit alignment
contribute. Ambiguous Levenshtein alignments are counted, not given arbitrary
positions. A deletion has no observed-base quality and uses the boundary before
the named position; position `width + 1` is after the extracted slice. Counts are
edit events, so a read can contribute at more than one position.

`distance_unique_nearest_with_competing_count` reports unique nearest candidates
that also have farther alternatives within the requested radius. These may be
assignable under a nearest-first policy but are not unique across the whole
radius. This diagnostic never declares a read recoverable or changes `filter`,
which tests complete reconstructions under its own explicit rules. Candidate
agreement is not proof of the original barcode or of a sequencing-error mechanism.

## Examples

Check read lengths with the DOGMA fixture in the sibling `seqspec` repo:

```bash
seqcheck length \
  --format json \
  -s ../seqspec/tests/fixtures/spec.yaml \
  -m rna \
  -n 100 \
  ../seqspec/tests/fixtures/fastqs/rna_R1_SRR18677638.fastq.gz \
  ../seqspec/tests/fixtures/fastqs/rna_R2_SRR18677638.fastq.gz
```

Run the core checks in one pass:

```bash
seqcheck check \
  --format json \
  -s tests/fixtures/synthetic/spec.yaml \
  -m rna \
  -n 0 \
  tests/fixtures/synthetic/fastqs/synthetic_R1.fastq
```

Check exact onlist membership for the local index read in the upgraded `10xv3` example:

```bash
seqcheck onlist \
  --format json \
  -s examples/10xv3/spec.yaml \
  -m rna \
  -n 100 \
  examples/10xv3/fastqs/I1.fastq.gz
```

Inspect a synthetic barcode slice and its histogram:

```bash
seqcheck cut \
  -s tests/fixtures/synthetic/spec.yaml \
  -m rna \
  -r barcode \
  -n 0 \
  tests/fixtures/synthetic/fastqs/synthetic_R1.fastq

seqcheck hist \
  -s tests/fixtures/synthetic/spec.yaml \
  -m rna \
  -r barcode \
  -n 0 \
  tests/fixtures/synthetic/fastqs/synthetic_R1.fastq

seqcheck random \
  --format json \
  -s tests/fixtures/synthetic/spec.yaml \
  -m rna \
  -n 0 \
  tests/fixtures/synthetic/fastqs/synthetic_R1.fastq

seqcheck quality \
  --format json \
  --minimum-phred 20 \
  --maximum-low-quality-fraction 0.1 \
  -s tests/fixtures/synthetic/spec.yaml \
  -m rna \
  -n 0 \
  tests/fixtures/synthetic/fastqs/synthetic_R1.fastq

seqcheck overlap \
  --format json \
  --maximum-overlap-mismatch-fraction 0.01 \
  --minimum-overlap-comparable-fraction 0.9 \
  -s tests/fixtures/overlap/spec.yaml \
  -m rna \
  -n 0 \
  tests/fixtures/overlap/fastqs/overlap_R1.fastq \
  tests/fixtures/overlap/fastqs/overlap_R2.fastq
```

## Fixtures

- `examples/10xv3/spec.yaml` is a current-format local example used to test index-read behavior
- `tests/fixtures/synthetic/` contains a small local assay used for golden CLI tests
- `tests/fixtures/primer_cases/` verifies that concrete fixed primers are scanned while zero-length and non-concrete anchors are omitted
- `tests/fixtures/neg_fixed/` verifies fixed-sequence matching in negative-strand read orientation
- `tests/fixtures/neg_onlist/` verifies partial onlist projection in negative-strand read orientation
- `tests/fixtures/partial_fixed/` verifies a read that ends inside a fixed region
- `tests/fixtures/partial_onlist/` verifies a read that ends inside an onlist region
- `tests/fixtures/quality/` covers region-specific quality metrics and policy assessments
- `tests/fixtures/overlap/` covers region boundaries, negative-strand orientation, and localized paired-read mismatches
- `examples/dogmaseq-lll/spec.yaml` is legacy prototype material and is not the source-of-truth fixture for the current Rust implementation

## Notes

The presentation in [docs/Example of seqspec Failing in the CRISPR-pipeline.pptx](docs/Example%20of%20seqspec%20Failing%20in%20the%20CRISPR-pipeline.pptx) shows the motivating failure mode for this tool: a spec can be internally valid and still miss the effective read geometry that the data reveals.

Checks that need only the declared design belong to `seqspec check`. For example, `seqspec check` reports overlapping read projections and primer anchors that are neither concrete fixed sequences nor valid zero-length anchors. `seqcheck overlap` uses that declared geometry only to locate observed bases; its agreement assessment requires paired FASTQ records.

The `primer` command checks one read-dependent case. Sequencing usually starts at the primer, so the primer sequence itself should usually not appear inside the read. Frequent primer hits can indicate shifted geometry, readthrough, or primer sequence carried into the read.

## Forward error inventory

The mechanical error registry separates changes to reads from the discrepancies
that seqcheck measures. The internal forward enumerator applies that registry to
one seqspec and reports the finite read, region, boundary, and read-pair targets
that can be tested:

```bash
python3 scripts/enumerate_forward_errors.py \
  --spec tests/fixtures/synthetic/spec_0_5.yaml \
  --seqspec-bin ../seqspec/target/debug/seqspec \
  --output /tmp/forward-errors.json \
  --table /tmp/forward-errors.csv
```

The inventory is an experiment-design artifact, not a required seqcheck command.
It distinguishes applicability, possible seqcheck evidence, detectability, and
simulation implementation status. It does not infer an experimental cause.

The Parse validation runner materializes the 15 errors illustrated in Figure 2
and measures their primary seqcheck responses while holding the seqspec fixed:

```bash
python3 scripts/run_parse_forward_validation.py \
  --spec /path/to/corrected-parse-spec.json \
  --fastq /path/to/parse-read2.fastq.gz \
  --seqcheck-bin target/release/seqcheck \
  --output-root /tmp/parse-forward-validation
```

The output table separates a detectable disagreement from a unique diagnosis.
For example, a start shift and alternate-primer selection can produce the same
observed coordinates. A valid region-boundary chimera can preserve every
single-region metric and therefore requires a declared read relation to detect.

The companion extractor writes one control read and one known altered read for
each Figure 2 operator. Its JSON and Markdown outputs show the declared region
slices, changed coordinates, and fixed/onlist agreement for direct inspection:

```bash
python3 scripts/extract_forward_error_examples.py \
  --spec /path/to/corrected-parse-spec.json \
  --fastq /path/to/parse-read2.fastq.gz \
  --output-root /tmp/parse-forward-read-inspection
```

The individual error labels in this artifact are simulator ground truth.
seqcheck measures region-level disagreement across reads; it does not assign a
mechanical cause to each read.

## Development Note

Codex was used to help build out parts of the Rust `seqspec` library and the `seqcheck` CLI, including implementation, testing, and documentation.

## Optional construction checks

Run `seqcheck check --relations plan.json --config NAME --spec library.yaml --modality dna --format json R1.fastq R2.fastq`
with JSON from `seqmake relations` v0.2.0. Omit `--config` for a single plan.
Supply one synchronized set of reads. SeqCheck validates the design digest and
file pairing, then scores the cycle comparisons in the ordinary collector scan.
No ProtoSeq installation is required.

If the selected plan has no within-tuple checks, SeqCheck still validates the
plan and runs ordinary QC. It reports a `relation_plan` result with
`applicable_check_count: 0` rather than a passing `relations` measurement.

The `relations` result lists checks and counts in the same order. Equalities
compare aligned offsets with the declared complement. A junction compares up to
eight fixed bases per side in FASTQ order. A canonical difference contradicts
the check. A match requires all its comparisons and, for junctions, two known
flanks. Otherwise the tuple is unresolved. One-sided mismatch counts require
the other side to match. The first four discordant tuple numbers are one-based.
No thresholds, correction or cross-library record pairing are inferred.
Use `seqmake explain` on the JSON report to verify the predictions against
the construction. A discrepancy describes a measured sequence difference.
