# Mechanical error registry

`registry/mechanical_errors.json` gives stable machine-readable names to transformations of a declared assay, molecule, read, or FASTQ dataset. `registry/forward_rules.json` maps each transformation to seqspec-derived targets and seqcheck evidence.

## What the registry adds

Without the registry, simulations and figures can use different names for the same edit or the same name for different edits. The registry provides four concrete properties:

1. Each mechanical operation has one stable ID and definition.
2. Primitive operations are separated from named compositions.
3. Observable discrepancies are separated from possible experimental causes.
4. A seqspec can be used to enumerate which operations are applicable and which seqcheck metrics could detect them.

The registry does not diagnose laboratory causes. It records transformations and compatible evidence.

## Contract

Version `0.2.0` uses namespace `ERR` and contains 44 operator families:

- 27 primitive state edits;
- 17 derived, named compositions;
- 12 observable discrepancy classes.

Every derived operator names only registered primitive operators in its `basis`. Every operator is referenced by at least one discrepancy. The Rust tests and `formal/check.sh` enforce these constraints.

## State layers

| Layer | State | Key distinction |
| --- | --- | --- |
| Declaration | seqspec tree | Nominal assay design, checked by `seqspec check` |
| Assignment | input-to-read bindings | Which supplied FASTQ represents each declared read |
| Nucleotide | realized molecule or called sequence | Edit domain is explicit |
| Region | oriented region word | Region order, identity, and orientation are separate |
| Projection | `(start, strand, length)` | Primer identity constrains geometry but is not geometry |
| Base call | valid `(sequence, quality)` record | Insertions and deletions act on paired values |
| Source | record intervals and molecule multiplicities | Represents chimeras, foreign reads, and diversity shifts |
| Dataset | FASTQ record multiset | Record presence is independent of record contents |
| Relation | links between records | Pairing metadata can fail without changing bytes |

Record relations remain an operational state even though correct mate relations are normally induced by source identity. This lets the model represent sorting, filtering, and identifier failures without inventing a source change.

## Primitive and derived

The registry basis is irreducible at the level of a useful QC contrast. It is not the shortest algebraic generating set.

- `sequence_substitution` is retained because it changes base identity without changing length.
- `region_permutation` is retained because it changes order without changing region identity or molecule length.
- `declaration_child_permutation` is retained because it isolates region-order errors in the declaration.
- Relation edits are retained because record metadata can change independently of sequence or source.

Named derived operators make common data problems easy to discuss. For example:

- `projection_anchor_selection` is a start shift restricted to another declared primer coordinate.
- `orientation_reversal` is a strand flip of the same molecule window.
- `opposite_strand_priming` combines a start shift and strand flip around one primer.
- `chimera` is a partial source-segment reassignment.
- `foreign_source_read` is a complete source-segment reassignment.
- `diversity_collapse` is a benchmark macro over molecule copy-number changes, not an inferred cause.

## Edit domains

Nucleotide operations state whether they act on the realized molecule or the observed read call.

A molecule insertion in the sequenced interval retains the same primer and cycle count and clips terminal read bases. The primer's molecule coordinates move if the insertion precedes it. A read-call insertion instead requires paired quality values and lengthens the FASTQ record. The registry represents the latter with `record_pair_insertion`; it does not allow quality-only insertion or deletion.

## Orientation

Three operations that were previously conflated are now separate:

- `region_orientation_flip` reverse-complements one region in place.
- `orientation_reversal` reverse-complements one fixed molecule window.
- `opposite_strand_priming` selects the other side of the same primer and therefore changes both window and strand.

FASTQ strings are always displayed 5' to 3' from left to right.

## Forward enumeration

Run:

```bash
python3 scripts/enumerate_forward_errors.py \
  --spec assay.yaml \
  --seqspec-bin /path/to/seqspec \
  --output forward-errors.json \
  --table forward-errors.csv
```

The enumerator compiles the seqspec into reads, projected regions, constraints, files, and shared-region relations. It then emits bounded operator-target cases.

A case is marked observable only when the selected target has a relevant seqcheck metric. The result does not claim that the metric uniquely identifies the operator.

Adjacent region swaps are selected by observable sequence constraints: sequence type, sequence or pattern, length, projected span, and onlist identity. Region ontology terms are not used for this decision because ontology describes biological role, not whether two sequences can be distinguished.

## Offset convention

`ReadStart(d)` moves the read start `d` bases in sequencing direction and produces constrained-sequence offset `-d`. Its molecule-window translation is `+d` on a positive strand and `-d` on a negative strand. A prefix insertion of `t` bases with the same primer and cycles has the same regional offset as `ReadStart(-t)`, namely `+t`. Matching offsets do not by themselves establish sequence equivalence.

The convention is stored in `registry/forward_rules.json` and validated by tests.

## Limits

The registry is complete only relative to its declared states and operator families. It does not enumerate laboratory causes, infer a unique cause, or prove that every biological failure is represented. New state should be added only when an observed data object cannot be represented by composition of the existing states.
