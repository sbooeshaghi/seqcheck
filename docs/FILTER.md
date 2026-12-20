# Filtering and bounded correction

`seqcheck filter` selects reads that satisfy a seqspec or can be changed into one
complete design-compatible sequence under explicitly permitted error rules.
It writes new FASTQs, not changes to the inputs. `check`, `inspect`, and `extract`
keep their existing exact measurements and original-record behavior.
By default, exact matches keep their original sequence and quality. Correction
is attempted only when a read does not already match. The optional paired
read-through mode below can trim an otherwise matching insert read when its
mate independently supports the technical sequence at its end.

```sh
seqcheck filter -s spec.yaml -m rna -t perfect,substitution \
  --output-dir filtered reads.fastq.gz

seqcheck filter -s spec.yaml -m rna \
  -t perfect,substitution,prefix-insertion,reverse-complement,fixed-insertion,fixed-deletion \
  --output-dir filtered-all read1.fastq.gz read2.fastq.gz
```

## What recoverable means

The assumption is that the supplied design is correct and the original read
differs only by the enabled rules. A unique output under those rules is a
**candidate reconstruction**, not proof of the original molecule. For example,
an error changing one valid barcode to another can pass unchanged. A canonical
UMI substitution is also invisible. No single-read design check can recover
these unknown bases. A different preparation or an incorrect spec can produce
the same observations as a read error; filtering does not resolve that question.

The first version requires a fixed positive read length and complete,
nonoverlapping, determinate coverage by fixed, onlist, or random regions.
Unsupported geometry is a command error, not silent read rejection. Declared
negative-strand projections use the same orientation as exact QC. Truncated
library regions constrain only their sequenced portion, not unobserved identity.
Onlist identity here means a distinct projected sequence, not a cell annotation.

## Optional paired read-through recovery

```sh
seqcheck filter -s spec.yaml -m rna \
  --paired-recovery read-through --paired-min-length 30 \
  --write-rejected --output-dir paired-filtered R1.fastq.gz R2.fastq.gz
```

This adds a separate paired step to the existing `-t` single-read rules. Without
the flag, behavior is unchanged. With the flag, a supported read-through pair
can retain a shorter insert read and replace an `N` in the technical mate with
an observed base from the insert read. There is no padding or reconstruction of
unsequenced insert bases. A shortened insert is intentionally **not** an exact
nominal-length match to the unchanged spec.

The initial supported layout has exactly two declared mates: a positive-strand
read covering one full random insert region, and a negative-strand mate
covering the consecutive full library regions immediately after that insert.
The technical block must contain exactly two full fixed anchors of at least
12 bases, and at least two onlist regions before the second anchor. Region
names, sequences, widths, file associations, and barcode lists come from the
existing seqspec projection and onlist APIs; none are hardcoded to Parse.
Unsupported layouts fail before output creation. Incomplete tuples are not
allowed with this mode.

For each pair, recovery requires:

1. Both long anchors occur uniquely in each mate, in the expected opposite
   orientations and with the spacing specified by the library. The technical
   mate must have nominal length and anchor coordinates. Repeated anchors,
   shifted technical reads, and clipped input reads do not qualify.
2. The first two onlist regions before the second anchor are fully observed,
   exactly equal between mates, and onlist at their anchored positions. An
   isolated barcode hit elsewhere in a read is not identity evidence.
3. No shared technical position has conflicting A/C/G/T calls. Missing bases
   are not inferred from a fixed sequence, barcode list, or preferred UMI.
4. Every technical-mate `N` has a canonical base observed at the corresponding
   position in the original insert mate, with at least Q20 by default. The
   observed base is complemented into the recipient orientation, and its
   donor quality is copied. `--paired-min-phred` changes this donor threshold.
   Other ambiguity codes are not repaired.
5. The completed technical mate satisfies the existing exact length, fixed,
   onlist, and canonical-base checks. The retained insert prefix is nonempty
   and canonical. Its original sequence case and qualities are preserved.

Only original reads supply evidence, never a separately corrected mate. An
already matching technical mate stays byte-for-byte unchanged. The paired
step does not rewrite conflicting canonical bases, swap mates, correct an
annotation, or infer an unobserved UMI. A candidate reconstruction is still
conditional on the declared layout, not proof of molecule identity.

`--paired-min-length` defaults to 1 to separate sequence recovery from
downstream usefulness. Set an appropriate minimum for the next analysis; a
supported insert shorter than that minimum rejects the entire pair. Short or
low-complexity recovered inserts may not map usefully. This option is not a
general length filter for other reads.

If paired evidence is insufficient, no paired edits are applied and ordinary
single-read filtering decides the tuple. Such pairs are not automatically
rejected, nor does their retention mean that read-through was excluded. The
decision log reports the reason. This mode is conservative recovery, not an
exhaustive short-insert detector.

Accepted mates and rejected original mates retain source order through the
existing tuple scanner and writer. `--write-rejected` writes both original
mates when either fails. The decision log adds `paired_recovery` with anchor
and barcode region IDs, the retained interval, donor/recipient tuple indices,
and every copied base's original-read coordinates and Phred score. Coordinates
are zero-based in the original FASTQ orientation. Applied read types are
`read-through-trim` and `mate-supported-n`; these are output labels, not `-t`
single-read options. The summary records the paired policy and failure counts.

## Types

Types name permitted discrepancies in the input; the output reverses them.
Only `perfect` is enabled by default, so no correction is attempted. `-t` accepts
commas or repeated flags. Exact matches are retained even when `perfect` is not
listed: `-t substitution` keeps exact mates unchanged and attempts substitution
correction only on nonmatching reads.
By default, single-read rules require A/C/G/T, case-insensitively, even in
random regions and trimmed sequence. `fixed-missing` is the explicit exception
for spec-inferred fixed-region Ns. The separate paired mode has the
observed-mate `N` exception described above. Neither exception infers unknown
barcode or UMI identities from the spec.

| Type | Required evidence | Output |
|---|---|---|
| `perfect` | Nominal length and every fixed/onlist constraint agrees | Original sequence and quality |
| `substitution` | Nominal coordinates; each constrained region has exactly one allowed sequence within the entire Hamming radius | Replace mismatched constrained bases; preserve observed random regions |
| `prefix-insertion` | Extra leading bases followed by the complete exact nominal read; at least two constrained regions including a fixed region | Trim only the extra prefix; no padding or missing-base completion |
| `reverse-complement` | Whole-read reverse complement exactly satisfies all constraints; at least two constrained regions including a fixed region | Reverse-complement sequence and reverse quality order |
| `fixed-insertion` | Exactly one extra internal base in a fully sequenced fixed region, directly flanked by constrained regions; all other regions exact and complete | Remove that base and its quality |
| `fixed-deletion` | Exactly one missing internal base in a fully sequenced fixed region, directly flanked by constrained regions; all other regions exact and complete | Restore the specified base; trim one terminal extra base if sequencing continued to nominal length |
| `fixed-missing` | Ns only in fully sequenced fixed regions; exact remaining bases; uniquely placed and oriented constrained neighboring blocks | Replace only fixed-region Ns with declared bases at Q0; label them as inferred, not observed |

### Filling missing fixed calls

```sh
seqcheck filter -s spec.yaml -m atac -t perfect,fixed-missing \
  --write-rejected --output-dir fixed-filled reads.fastq.gz
```

An N in a fixed linker differs from an N in a barcode or UMI: the spec supplies
the linker sequence, but not the unknown identity. `fixed-missing` imputes
those declared constant bases when the original read independently supports
the layout. It is off by default and does not recover lost observations.

The read must have nominal length. Every N must lie within a fully sequenced
fixed region; all other fixed/onlist constraints must match exactly and all
random bases must be canonical. Known A/C/G/T calls are never overwritten by
this rule. Partial fixed regions, clipped reads, and other ambiguity codes
are not filled. Even when substitution is enabled, filling Ns is not composed
with barcode correction or a structural edit.

Each contiguous block of affected fixed regions needs support on both
sequenced sides. Support is the contiguous run of full, unaffected fixed or
onlist regions beside it, stopping at a random, partial, or affected region.
Each side must contain at least eight observed bases, with at least sixteen
in total. A read boundary may replace one side, in which case the other side
must supply at least sixteen bases. Thus eight missing linker bases at a read
edge can be supported by an exact 16-base barcode, but not by arbitrary random
sequence or a lone short barcode.

When that neighbor-only test fails, the rule can instead use observed portions
of masked linkers together. At least two different full fixed regions must each
supply an uninterrupted A/C/G/T segment of at least 12 bases. All qualifying
segments must have one joint position and orientation in the original read at
their declared spacing. An individual segment may repeat if the joint pattern
does not. Inferred bases never supply evidence.

This joint test stays within one contiguous block of full fixed/onlist regions;
it never crosses a random or partial region. Missing positions must lie between
the observed supporting segments, or extend toward an actual read boundary
through that same constrained block. Repeated or reverse-compatible joint
patterns remain rejected. This is a bounded structure check, not an exhaustive
search over alternative assay designs or multiple indels. The summary records
`support_policy_version: 2` and both permitted support paths.

In the neighbor-only test, each supporting block must have exactly one compatible location and
orientation in the original read, at the nominal coordinates. The search
includes all exact onlist identities and both orientations; a repeated block,
palindrome, or reverse-compatible alternative makes support ambiguous.
Inferred bases are never used as supporting evidence. These are conservative
operational criteria, not a statistical guarantee that the declared assay is
correct or that an observed barcode has the original biological identity.

Each filled N gets Q0 (`!`), including when its original quality was higher.
All other sequence characters and qualities remain unchanged. The decision
log records per-base `fixed-missing` edits, the original sequence and quality,
and `inference_source: declared_fixed_sequence_not_observed_base_call`.
The summary records the support policy. Ns in barcode, UMI, or other random
regions remain unresolved and reject the read under this rule; no partially
filled read is emitted. Incomplete structural support is reported as
`insufficient_fixed_support`; competing support is `ambiguous`.

The substitution radius defaults to one per constrained region. Set
`--max-substitutions 0`, `1`, or `2` explicitly. Higher radii are not implemented.
Every candidate within the radius counts, including an exact entry and a farther
entry. A unique nearest entry is insufficient. If any region has multiple
identities and every region has at least one, the read is ambiguous. Increasing
the radius may therefore reject nonmatching reads accepted at a smaller radius.
This search never runs on an already matching read.

`--max-prefix` defaults to 12 bases and bounds `prefix-insertion`. A length-L
read shifted by one base is not automatically recoverable: it may have lost a
UMI, insert, or barcode base. The prefix rule requires length L+k and all L
nominal bases still observed. The fixed-deletion rule accepts length L-1 or L
with one terminal extra base. Fixed insertion requires L+1; it never completes
a clipped terminal barcode from its list. Region-edge indels are not searched.

Structural rules are alternatives, not composable operations. For example,
substitution plus a prefix shift is not searched. Substitutions can occur in
multiple constrained regions under the per-region radius. For nonmatching reads,
all enabled correction rules are evaluated: different complete sequences cause
rejection. There is no best-score or first-correction tie break. Exact matches
bypass this search, even if an indel rule could produce a different valid read.
Equivalent edit histories yielding the same output sequence are retained in the
decision log. Type counts can overlap and must not be added together.

## Cases not established by this version

| Error or observation | Recovery limit |
|---|---|
| Incorrect barcode or short Hamming mismatch | Only a unique sequence in the entire configured radius; valid-to-valid changes can be invisible |
| Single-base insertion/deletion | Only the bracketed fixed-region rules above; not arbitrary indels in barcodes, UMIs, or inserts |
| Multi-base insertion/deletion | Extra prefix only; internal multi-base edits are not searched |
| Start shift or truncation | No recovery if required unknown bases have been lost; a fully observed extra-prefix case can qualify |
| Region swap, regional reverse complement, duplication | Not searched; a plausible anchor pattern alone does not establish an unambiguous full reconstruction |
| Whole-read reverse complement | Supported as an exact whole-read transformation, not mixed orientations |
| Alternate primer | Not changed into the declared design without an independently specified mapping and complete required sequence |
| Chimera or foreign read | Not identifiable by design alone; a design-compatible chimera can pass |
| Noncanonical bases or conflicting reconstructions | Rejected, except explicit supported `fixed-missing` imputation or observed-mate N repair; conflicting canonical calls are not resolved by either rule |

These are limits of this policy, not claims that all other reads are impossible
to recover with additional evidence. The tool neither relabels diagnostic match
rates as proven error rates nor chooses an annotation repair from read agreement.

## Output and provenance

`--output-dir` is required and must be new or empty. Output FASTQs keep their
source basenames in `01/`, `02/`, etc.; `.gz` outputs are compressed. Headers are
preserved. Wrapped FASTQs are emitted in four-line form, so byte layout is not
preserved. Existing files are never overwritten.

Add `--write-rejected` (alias `--not-matching`) to also write the rejected
**original** tuples under `rejected/01/`, `rejected/02/`, etc. Accepted FASTQs
stay in `01/`, `02/`, etc. Rejected records retain their original sequence,
quality, and header, including eligible mates withheld because another mate
failed. No proposed correction is applied in the rejected stream. Both output
sets preserve input order and compression naming, and both are hashed in
`complete.json`. Empty output streams are still valid FASTQs or gzip files.

"Rejected" means not accepted by the selected filter policy, not necessarily
a nominal mismatch. For example, an exact mate is withheld if the other read
cannot be corrected unambiguously. The alias does not select only nominal
mismatches and does not change the tuple policy. Without the flag,
rejected FASTQs are not written; decisions are still logged for every tuple.

```sh
seqcheck filter -s spec.yaml -m rna -t perfect,substitution,fixed-deletion \
  --write-rejected --output-dir filtered reads.fastq.gz
```

Files at the same position in each read's seqspec `files` list form a file tuple.
The command groups supplied files by that position, then orders them by the
seqspec read order, not argument order. Multiple lanes can be supplied together;
each file tuple is scanned separately. Every supplied FASTQ must resolve to an
explicit declared file, not just a read name. Unequal file-list lengths are an
error rather than silently truncated pairs.

Every selected file tuple must include all reads with associated files in the
chosen modality. Other lanes need not be supplied. Within each tuple, names and
record counts must agree. A record tuple is written only if every read matches
or has one accepted correction. Accepted and rejected outputs preserve record
order in every mate. An exact mate is written unchanged even when another mate
needs correction. Overlapping mates are not used to infer or validate a correction.

For a saved single-read sample only, `--allow-incomplete-tuple` permits missing
mates and marks the output as a diagnostic subset, not complete declared tuples.
It does not fetch missing files or claim paired-read recovery.

Filtering streams all records by default (`-n 0`). A positive `-n` processes only
a prefix per file tuple, explicitly recorded in the summary. Filtering does not perform
reservoir sampling, and acceptance of a saved sample is not a whole-file rate.

- `decisions.jsonl`: one row for every supplied tuple, including rejected tuples;
  per-read eligibility, typed explanations, rejection reasons, source record
  index/header, and sequence/quality SHA256s. Modified candidates retain the
  original sequence and quality, including candidates withheld because a mate
  failed. Their output hashes describe the candidate, not an emitted read.
  `written` refers to the accepted stream; `written_rejected` records whether
  the original tuple was written to the optional rejected stream.
  `file_tuple_index` identifies the 1-based position in the spec's file lists;
  each read records its file ID and output index.
- `summary.json`: policy, normalized spec hash, sorted projected design hashes
  (including onlist sequences), input resolution, denominators, eligible and
  written counts, and output paths. Per-input eligibility counts include reads
  withheld because another mate failed.
  `rejected_outputs` lists those optional FASTQs, and
  `written_rejected_tuples` counts tuples actually written there. With the flag,
  accepted and rejected tuple counts sum to the inspected count.
  Schema `0.2.0` also records the exact-match-first policy, ordered output mapping,
  per-file-tuple counts, and any missing mates allowed by the diagnostic override.
- `complete.json`: hashes of the finished FASTQs and sidecars. Treat a directory
  without this marker as incomplete. On an input error, unfinished files are not
  published. An interrupted run is not silently resumed or overwritten.

Substituted or restored bases receive Q0 (`!`); the tool has no calibrated
posterior quality for inferred bases. Trimmed bases lose their quality entries;
reverse complementation reverses quality order. If equivalent histories map
different qualities to the same output base, use the minimum mapped quality.
Unedited qualities are otherwise preserved. An accepted read can still have poor
quality. Acceptance is not a FastQC pass or a guarantee of downstream utility.

## Parse motivation

The earlier Parse pilot required the entire 86-base read: UMI, three barcodes,
and two linkers. It found barcode ties, fixed-linker deletion candidates, and
insertions with clipped terminal barcodes. It also showed that increasing a
nearest-barcode radius can produce incorrect reconstructions in known-original
controls. That motivates the full-radius uniqueness test, complete-read
requirement, and explicit exclusions above. The historical pilot's nearest-entry
rates must not be substituted for this command's results.

Run tests with `cargo test --locked --lib recovery` and
`cargo test --locked --test filter_cli`. Tests include exhaustive small-list
radius comparisons, tied and non-nearest alternatives, clipping, unknown-base
loss, fixed indels, orientation, conflicting rule outputs, quality propagation,
native exact rechecking, tuple retention, and failure-safe outputs.
