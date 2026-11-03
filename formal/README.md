# seqcheck read model

This Lean 4 project checks mathematical properties of the read and error model
used by the seqcheck manuscript. It does not formalize biology, parse seqspec
files, or prove that the Rust implementation conforms to the model.

The project has no dependency outside the Lean standard library. Run it with:

```bash
./check.sh
```

This command compiles every definition and proof, runs the executable examples,
compares their output with `test-vectors.tsv`, verifies that Lean and
`../registry/mechanical_errors.json` contain the same operator IDs, and checks
that every derived registry entry refers only to registered primitive entries.

## Checked claims

The model proves:

- a segmented molecule linearizes to the ordered concatenation of its regions,
  and its length is the sum of the region lengths;
- reverse complement is an involution and preserves sequence length;
- `n` primer anchors generate exactly `2n` primer/strand choices before
  chemistry and molecule-boundary filters are applied;
- realized read geometry is a start coordinate, strand, and length, while a
  primer choice is declaration metadata that implies one such geometry;
- positive and negative projections have the requested length when their
  intervals lie within the molecule;
- reverse-complementing a negative FASTQ projection restores molecule
  orientation;
- flipping the strand of one fixed molecule window reverse-complements the
  emitted FASTQ sequence;
- same-primer positive and negative projections use different molecule windows;
- downstream and upstream start shifts produce the stated signed offsets;
- insertion, deletion, and region duplication produce their stated downstream
  coordinate shifts;
- region permutation preserves total molecule length;
- region orientation flip reverse-complements one region in place;
- region deletion and duplication linearize to the corresponding base deletion
  and insertion;
- substitution preserves read length, while insertion, deletion, truncation,
  replacement, orientation reversal, and chimera operators have explicit
  sequence semantics;
- insertion followed by fixed-length clipping removes an equal number of bases
  from the original suffix;
- paired base-quality insertion and deletion retain equal FASTQ sequence and
  quality lengths;
- observational equivalence is reflexive, symmetric, and transitive;
- an additive QC metric changes linearly with the number of altered reads.

The last result is proved for integer metric totals. Dividing both sides by a
positive sample size gives the fraction form used in the manuscript.

## Proof map

| Statement | Lean theorem |
| --- | --- |
| Region partition and total length | `linearize_partition`, `linearize_length` |
| Reverse-complement orientation | `reverseComplement_involutive`, `negativeProjection_to_moleculeOrientation` |
| Primer-strand candidate count | `primerStrandChoices_length` |
| Projection length | `positiveProjection_length`, `negativeProjection_length` |
| Fixed-window strand flip | `project_flipReadWindow` |
| Same-primer windows | `samePrimer_windows` |
| Start-shift offset signs | `downstreamStartShift_offset`, `upstreamStartShift_offset` |
| Base-edit lengths | `substituteBase_preserves_length`, `insertBases_length`, `deleteBases_length`, `truncateRead_length` |
| Valid FASTQ pair edits | `insertBaseQualityPairs_valid`, `deleteBaseQualityPairs_valid` |
| Downstream coordinate shifts | `insertion_shifts_downstream`, `deletion_shifts_downstream`, `duplication_shifts_downstream` |
| Region reordering | `permutation_preserves_totalLength` |
| Region orientation | `Region.orientedSequence_flip` |
| Region/base edit equivalence | `linearize_regionDeletion`, `linearize_regionDuplication` |
| Insertion with terminal clipping | `fixedLengthInsert_eq`, `fixedLengthInsert_removedSuffixLength` |
| Error equivalence | `observationallyEquivalent_reflexive`, `observationallyEquivalent_symmetric`, `observationallyEquivalent_transitive` |
| Altered-read response | `additive_mixture_response`, `passToFail_increases_failures` |
| Closed operator enumeration | `allPrimitiveOperators_complete`, `allDerivedOperators_complete` |

## Trust boundary

Lean checks consequences of the definitions in this directory. It does not
show that a seqspec is biologically correct, identify the physical cause of an
observed error, justify empirical thresholds, or establish that these error
operators cover every laboratory failure.

`test-vectors.tsv` is an executable bridge, not an implementation proof. Rust
tests can consume the same cases to check that seqspec and seqcheck follow the
formal model. Full implementation verification would require a verified parser
or a proof-producing connection to the Rust code.
