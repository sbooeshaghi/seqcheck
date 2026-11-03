# seqcheck CLI Design

Status: implemented; native inference parity and CLI regression validation are
recorded separately below. Paper benchmarking and figures remain analysis code.

seqcheck compares observed reads with a declared design and proposes read
structures when that design is unknown. Users should be able to reproduce the
paper's measurements, inspect the underlying reads, and use the outputs in other
tools without running the paper's analysis scripts.

## Responsibilities

- `seqspec` owns declarations: schema validation, nominal coordinates, ontology
  terms, and comparisons between declared structures.
- `seqcheck` owns observations: sequence agreement, quality, coverage, positions,
  diversity, and operational overlap between reads.
- Inference proposes a declaration from observed reads and known sequences. It
  does not certify that declaration or invent unsequenced molecule structure.
- Paper scripts select datasets, introduce known edits, compare outputs, and
  make figures. They must not be the only implementation of a release claim.

The forward and inverse problems share coordinates, sequence resources, and
measurement definitions. They need not share every algorithm: inference can
use approximate evidence to propose candidates without changing the meaning of
an exact match in QC.

## Commands

Keep flat commands, as in seqspec. Group related commands in help and documentation,
not behind another required command level.

| Command | Question | Main output | Current status |
|---|---|---|---|
| `check` | How do these reads agree with the design? | Aggregate QC report | Includes joint agreement per supplied FASTQ |
| `inspect` | What was observed in each read and region? | Streaming per-read findings | Implemented as tuple JSONL |
| `extract` | Which original reads have the requested findings? | Original reads in four-line FASTQ | Implemented with tuple selection |
| `infer` | What candidate read structure explains these reads? | Candidate seqspec | Native sequence-anchor model with explicit evidence |
| `report` | How can I view a saved QC report? | HTML | Exists |

Retain the focused measurement commands: `length`, `coverage`, `fixed`, `onlist`,
`quality`, `random`, `primer`, and `overlap`. Their names match the existing
interface and seqspec vocabulary. Give each a descriptive help sentence; for
example, `random` measures sequence diversity in random regions, rather than
testing whether a particular read is random.

Retain `cut` for declared region sequences and `hist` for their sequence counts.
Neither is an alias for `extract`: cutting a region and selecting an intact read
are different operations. Do not add a second `metrics` hierarchy or one command
for every simulated error.

## Shared Evaluation

Command handlers parse arguments and select operations. They do not implement
another version of a QC calculation.

```text
seqspec resolution + sequence resources
                  |
             FASTQ reader
                  |
       per-read region measurements
            /         |         \
     aggregate     findings    selected original records
       check        inspect            extract
```

Keep existing collectors where they already work. Refactor the calculations
needed by multiple commands into small functions and typed records, one check
at a time. Aggregate-only properties such as entropy remain in collectors;
operational overlap compares read objects within a tuple rather than pretending it is a
single-read check. Do not build a plugin framework or a general rule engine.

The FASTQ reader must expose original identifiers and qualities for inspection
and extraction. Findings need input identity and record ordinal as well as the
read name, since names need not be unique. Inspection streams records rather
than retaining all findings in memory.

For a fixed input selection, aggregate per-read sequence findings must reproduce
the corresponding `check` counts. Focused commands and `check` must use the same
calculations and denominators.

## Findings and Interpretations

Report observations first: a region is uncovered, its sequence mismatches, its
sequence is outside a list, or an exact match occurs at a stated offset and
orientation. Keep ambiguous matches explicit. A read can have several findings.

Structural interpretations can combine these observations within a read, but
must retain their supporting evidence and alternatives. A displacement alone
does not uniquely identify an insertion. Multiple barcode hits do not uniquely
identify duplication. A chimera can satisfy every regional constraint.

Use stable finding codes, region IDs, coordinates, observed values, and applicable
expectations. Keep these distinct from simulated operator IDs and biological
causes. Do not make users interpret an opaque combined error score.

Joint sequence agreement counts reads that satisfy all applicable declared
sequence and length constraints. Report missing coverage or unresolved geometry
explicitly; an unchecked region is not a passing region. Define the treatment of
non-ACGT bases separately, and keep quality thresholds and population diversity
out of this sequence-agreement count. The Parse paper count additionally requires
an A/C/G/T-only UMI; the released output must make that condition reproducible.

## Input and Output Contract

- Preserve `-s/--spec`, `-m/--modality`, `-n/--n-reads`, and `-o/--output`.
  Use consistent region selectors across commands where relevant.
- Write the requested data to stdout or `-o`. Send progress, warnings, and errors
  to stderr. Never mix FASTQ, JSON, and explanatory prose in one output stream.
- Keep human-readable summaries and versioned JSON for aggregates. Use JSONL for
  streaming inspection; one object describes a supplied read tuple and its regional
  findings. Record the producing tool version separately from the output schema.
- `report` renders saved measurements; it does not rerun QC. Support stdin where
  meaningful, with explicit read mapping when filenames cannot identify inputs.
- Preserve the current prefix-sampling default until a deliberate migration.
  State it in help and reports. Use explicit reservoir sampling and a seed for
  the paper's sampling workflow; report inspected and streamed record counts.
  Reservoir sampling reads the full stream even when it retains few records.
- The unit of synchronized input is a tuple with one record per supplied read
  object, including index or other assay-specific reads. It is not a mate pair.
  Extract original filenames into numbered input directories so the results can
  be checked against the same spec without renaming. Gzip filenames produce gzip
  FASTQ; other destinations produce plain FASTQ.
  Select whole supplied tuples by default, with `--independent` as an explicit
  alternative. Preserve separate outputs and label incomplete declared tuples.
  A finding in any supplied read selects the tuple; agreement requires all of
  its supplied reads to match. Reservoir sampling preserves these tuples.
- Distinguish execution errors from QC findings. A successful measurement can
  find poor data. An optional failure policy can provide a distinct nonzero exit
  status for automation; invalid input must always fail execution. Document the
  exact status codes before adding this policy.
- Add new outputs without silently changing existing metric names, denominators,
  command meanings, or output formats. Unknown measurements are null or explicitly
  unavailable, never zero or pass.

## Inference Contract

The intended interface is `seqcheck infer -o candidate.yaml FASTQ...`, with
explicit options for sequence catalogs and sampling. The result describes
sequenced regions and the ghost primers needed to project them. It must not
claim that read boundaries establish biological roles or unobserved structure.

Catalog identities, inference settings, supporting measurements, ambiguity, and
unresolved boundaries belong in a separate evidence output, not new ad hoc
seqspec fields. Referenced barcode lists must remain resolvable after export.
Do not silently repair missing evidence by assigning invented region identities.

Successful export must pass `seqspec check` and preserve the inferred projected
region order, lengths, and identities when loaded by seqcheck. Insufficient
evidence must be reported explicitly rather than presented as a confident spec.

## Release Gates

1. Document commands, metric meanings, denominators, and sampling behavior.
   Add help descriptions and executable CLI examples without changing results.
2. Add shared per-read findings, joint agreement, inspection, and extraction.
   Verify exact reconciliation with existing aggregate measurements.
3. Add only structural interpretations supported by identifiable evidence.
   Test both successful recognition and cases that must remain ambiguous.
4. Promote the validated inference method to the released interface. Reproduce
   frozen train/test outputs without retuning and validate exported seqspecs.
5. Reproduce paper measurements through release commands. Retain study-specific
   simulation, benchmarking, annotation review, and plotting outside the core.

CLI tests must exercise real fixtures and actual outputs, not only parser
acceptance. Include negative strands, shared barcode lists, palindromic anchors,
truncated reads, uncertain geometry, malformed inputs, duplicate read names,
multiple FASTQs, and arbitrary-size tuple selection. Verify that exported reads preserve their
identifiers, sequences, and qualities, and that inspection and aggregate counts
agree on exactly the same records. A controlled simulation's operator label is
ground truth for evaluation, not an input to the detector.

## Implementation Record

The first slice adds shared input arguments, descriptive command help, exact
per-read sequence evidence, joint agreement in `check`, and tuple-aware
`inspect`/`extract`. Fixed/onlist collectors and inspection call the same exact
matching functions. The existing QC command names, denominators, and prefix
sampling default are retained. `--require-canonical` explicitly adds an
A/C/G/T-only requirement to joint agreement. `check` reports joint agreement
per FASTQ; `inspect` also combines agreement across the supplied tuple.

Inspection and extraction support any number of read objects. Finding filters
retain a supplied tuple when any read satisfies the filter; matching agreement
requires every supplied read to match. Three-read tests cover this distinction,
incomplete supplied tuples, unequal stream lengths, and mismatched record names.
Independent selection requires `--independent`. Extraction normalizes FASTQ
wrapping while retaining original headers, sequence case, and quality scores.

On the first 1,000 records of the real Parse FASTQ, native joint agreement and
inspection both reported 159 matches, exactly matching the independent sequence
counter. All five region counts and both exact-hit orientation histograms
reconciled between inspection and `check`. The first 1,000 records of the
sequence-matching simulation baseline all matched. These are prefix checks,
not a rerun of the complete-file 43.42% result.

The full Rust suite passed 146 tests, with one existing browser-dependent test
ignored. Clippy passed with warnings denied. Tests cover preserved records,
duplicate names, output protection, malformed input, negative strands,
palindromes, unresolved coordinates, canonical-base policy, and regional
quality. The local HTTP tests require permission to bind localhost.

## Native CLI Completion

The remaining tool interfaces are implemented: native inference, conservative
fixed-anchor patterns, tuple-preserving reservoir sampling, report stdin, safe
outputs, extraction completion manifests, and explicit QC failure policies.
See `INFERENCE.md` and the README for the exact contracts.

The native inference library receives disjoint sequence subsets and sequence-only
priors. It does not receive target specs, train/test labels, scoring references,
or figure configuration. The paper's split, simulation, scoring, and plotting
stay outside the tool. Native and Python prediction parity is tested on identical
partitions; native CLI partitioning is versioned separately.

No command claims to identify every generating edit uniquely. `inspect` reports
exact observations and a small set of identifiable patterns. Ambiguous evidence
stays ambiguous. UMI diversity remains a collection-level measurement, not a
per-read diagnosis.

### Validation Outcome

The native method matched Python on all 205 fixed-partition cases, including
support counts and template decisions. The final CLI recovered exact ordered
region lengths in 21/22 test FASTQs using its own PCG64 partition. These are
read-geometry results, not biological-role or full-molecule inference.

Regression validation covers 173 passing Rust tests. Clippy passed with warnings
denied. The optional browser test was attempted separately but Chrome produced no DOM before
timeout; it is not counted as passed. See
`analysis/native_cli_validation/README.md` for artifact paths and scope.
