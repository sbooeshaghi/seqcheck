# Mechanical error classification

seqcheck observes disagreements between reads and a fixed seqspec. The registry names mechanical changes that can produce those disagreements. Possible experimental origins are hypotheses, not registry definitions.

## Figure 2 scope

Figure 2 tests whether known changes in reads produce the expected region-level QC response. It does not test whether seqcheck can identify the physical cause of an error.

The [Figure 2 readout plan](FIGURE2_READOUTS.md) assigns each illustrated edit its
expected disagreement and measurement, and records the independent count audit.

- **A: What changed?** Illustrate nucleotide, region, read-projection, and source changes beside a correct read. Primitive edits and named combinations can both be useful examples, but they are not all independent basis operations.
- **B: How much changed?** Vary the fraction of altered reads and compare the measured QC response with its expected value. A change in an aggregate metric is not a per-read classification.
- **C: Where did it change?** Show the fraction of reads matching fixed/onlist regions at each offset after prefix or internal insertions.

Quality-only changes, record counts, file assignments, mate relations, and declaration errors remain in the broader registry. They are outside this single-read Figure 2 experiment. Declaration-only checks belong in seqspec, and the forward simulations leave the seqspec unchanged.

## Forward read and data basis

| Basis | Registry operator | Mechanical change | Possible origin (inference) |
| --- | --- | --- | --- |
| Nucleotide | `sequence_substitution` | Replace one base | Base-calling error, synthesis error, damage, or mutation |
| Nucleotide | `sequence_insertion` | Insert molecule bases | Synthesis or assembly insertion |
| Nucleotide | `sequence_deletion` | Delete molecule bases | Synthesis or assembly deletion |
| Region | `region_insertion` | Insert one region | Extra ligation product or construct assembly error |
| Region | `region_deletion` | Remove one region | Missing ligation product or incomplete construct |
| Region | `region_permutation` | Reorder regions | Incorrect assembly order |
| Region | `region_orientation_flip` | Reverse-complement one region in place | Region ligated in the opposite orientation |
| Projection | `projection_strand_selection` | Flip strand for one fixed molecule window | Computational or sequencing-orientation change |
| Projection | `projection_start_shift` | Shift the molecule window | Unexpected read start or prefixed sequence |
| Projection | `projection_length_change` | Change cycle count | Early termination or different sequencing recipe |
| Base call | `quality_score_substitution` | Change one quality score | Base-caller calibration or encoding change |
| Base call | `record_pair_insertion` | Insert paired bases and scores | Read-string processing or malformed conversion |
| Base call | `record_pair_deletion` | Delete paired bases and scores | Trimming or read-string processing |
| Source | `source_segment_reassignment` | Change the source of one record interval | Template switching, chimera, or sample contamination |
| Source | `molecule_copy_number_change` | Change source multiplicity | Amplification bias or uneven molecule recovery |
| Dataset | `dataset_record_insertion` | Add a FASTQ record | File merge, duplicate export, or contamination |
| Dataset | `dataset_record_deletion` | Remove a FASTQ record | Filtering, truncation, or incomplete transfer |
| Record relation | `relation_link_insertion` | Add a record link | Incorrect join or pairing metadata |
| Record relation | `relation_link_deletion` | Remove a record link | Filtering or missing mate |
| Record relation | `relation_link_substitution` | Change a record-link endpoint or type | Desynchronized mates or identifier corruption |
| Assignment | `assignment_binding_insertion` | Add an input binding | Extra command input or broad file matching |
| Assignment | `assignment_binding_deletion` | Remove an input binding | Missing file or command omission |
| Assignment | `assignment_binding_substitution` | Bind an input to another declared read | Misnamed file or incorrect command mapping |

## Named compositions

| Registry operator | Mechanical definition | Common description |
| --- | --- | --- |
| `sequence_replacement` | Substitute every changed base in one same-length interval | Incorrect barcode or replaced linker |
| `sequence_reversal` | Reverse one interval without complement | Reversed sequence string |
| `sequence_reverse_complement` | Reverse-complement one interval | Local reverse-complemented sequence |
| `fixed_length_insertion` | Insert molecule bases, retaining the same primer and cycle count | Internal or prefix insertion with terminal clipping |
| `region_replacement` | Delete and insert one region | Wrong region content |
| `region_duplication` | Insert a copy of an existing region | Duplicated segment |
| `projection_anchor_selection` | Start shift restricted to another primer | Alternate primer |
| `read_truncation` | Negative projection-length change | Truncated read |
| `orientation_reversal` | Strand flip of one fixed window | Whole-read reverse complement |
| `opposite_strand_priming` | Start shift plus strand flip around one primer | Sequencing from the other side of a primer |
| `chimera` | Partial source-segment reassignment | Chimeric read |
| `foreign_source_read` | Complete source-segment reassignment | Unrecognized or contaminating read |
| `file_swap` | Two assignment substitutions | Swapped R1/R2 or index files |
| `dataset_record_replacement` | Record deletion plus insertion | Replaced record |
| `dataset_record_duplication` | Insert a copy of a record | Duplicate FASTQ record |
| `diversity_collapse` | Change source copy numbers to reduce effective support | Reduced UMI or barcode diversity |
| `relation_reassignment` | Substitute one linked partner | Wrong mate assignment |

## Declaration basis

Declaration errors are checked by `seqspec check` or a separate declaration-sensitivity analysis. They are not part of the forward read-perturbation benchmark.

| Registry operator | Mechanical change | Possible origin (inference) |
| --- | --- | --- |
| `declaration_node_insertion` | Add a region, read, file, modality, or resource node | Incorrect template or merged protocol description |
| `declaration_node_deletion` | Remove a declared node | Incomplete annotation or migration loss |
| `declaration_value_substitution` | Replace one declared field value | Wrong boundary, sequence, onlist, strand, primer, or length |
| `declaration_child_permutation` | Reorder children of an ordered node | Incorrect region order in the assay description |

## Figure 2A crosswalk

This is an inventory of intended transformations, not a claim that every row has been simulated. Every FASTQ row is displayed 5' to 3'. Molecule edits and read-call edits remain distinct. Molecule edits retain the same physical primer and cycle count; the primer's coordinates move if an edit precedes it on the molecule. Independent projection checks cover both strands. Any bases exposed beyond the observed read require explicit source context; repeated synthetic A bases are not recovered molecule sequence.

| Order | Figure label | Registry operator | Basis or combination | Candidate seqcheck evidence |
| --- | --- | --- | --- | --- |
| 0 | Correct read | Identity | Control | Baseline region metrics |
| 1 | Base substitution | `sequence_substitution` | Nucleotide primitive | Fixed mismatch or loss of onlist membership; a change within allowed support need not fail |
| 2 | Incorrect barcode | `sequence_replacement` | Multiple nucleotide substitutions | Loss of onlist membership, verified against the read-oriented allowed set |
| 3 | Molecule insertion | `sequence_insertion` and `fixed_length_insertion` | Nucleotide insertion under a fixed-cycle projection | Changed regional offsets and terminal coverage; compute the signed shift from the chosen strand/anchor convention |
| 4 | Molecule deletion | `sequence_deletion` | Nucleotide primitive | Changed regional offsets and exposed flanking context |
| 5 | Region insertion | `region_insertion` | Region primitive | Displacement of affected constrained regions; may resemble nucleotide insertion |
| 6 | Region deletion | `region_deletion` | Region primitive | Loss of target agreement and displacement of later constrained regions, even if the deleted region is random |
| 7 | Adjacent region swap | `region_permutation` | Region primitive | Changed agreement at exchanged coordinates when the regions have distinguishable constraints |
| 8 | Region reverse complement | `region_orientation_flip` | Region primitive | Reverse-complement agreement within one region; palindromes or symmetric allowed sets may be indistinguishable |
| 9 | Region duplication | `region_duplication` | Insert a copy of an existing region | Displacement or extra matches; not a unique diagnosis of duplication |
| 10 | Alternate primer | `projection_anchor_selection` | Start shift restricted to another declared primer | Not simulated in the current read-only pilot: it requires another declared primer's interval and source molecule window, not an arbitrary shift |
| 11 | Whole-read reverse complement | `orientation_reversal` | Same-window strand flip | Agreement after reverse-complementing the observed read; not the same as sequencing from the other side of its primer |
| 12 | Shifted read start | `projection_start_shift` | Projection primitive | Common signed offset across constrained regions; flanking context must be explicit |
| 13 | Truncated read | `read_truncation` | Shorter projection length | Read length and terminal coverage |
| 14 | Chimeric read | `chimera` | Partial source reassignment | Changed regional or declared relational agreement, if any; a source change can preserve the selected regional marginals |
| 15 | Unrecognized read | `foreign_source_read` | Complete source reassignment | Failures of the chosen replacement against declared constraints; source identity itself is not inferred |

Region reversal without complement is already representable by the nucleotide operations. It is not an additional region-orientation primitive: changing a DNA segment's orientation uses its reverse complement. Similarly, duplicated regions, incorrect barcodes, alternate primers, and chimeras are named combinations or special cases, not new independent basis edits.

## Operational validation

`scripts/forward_error_runtime.py` implements 14 of the 15 Figure 2 transformations.
Alternate-primer selection is explicitly skipped in this read-only pilot. The
earlier arbitrary 18-base shift did not establish an alternate-primer example.
`scripts/run_parse_forward_validation.py` applies each transformation to a fixed
fraction of Parse reads while keeping the seqspec unchanged, then compares the
resulting seqcheck report with the control report.

The corrected September 4 pilot applied each retained transformation to 10% of
100,000 observed Parse reads. Each altered sequence was checked against an
independent molecule-coordinate projection before running seqcheck. Thirteen
conditions changed their selected primary metrics; the chimera condition did not.
This measures aggregate QC response, not detection sensitivity or per-read
classification accuracy. Input-path provenance is excluded from metric changes.

The run and its input, code, and binary hashes are recorded in
[`parse-result2-forward-validation-20260904-v3`](../experiments/paper/runs/parse-result2-forward-validation-20260904-v3/manifest.json).
The response table is `forward_error_response.csv`; each condition also records
all changed QC metrics in `changes.json`, separately from the selected primary
metrics. Earlier results with 15 simulated transformations are superseded, but
the existing Figure 2 dose-response and localization panels have not yet been
regenerated from this corrected validation workflow.

The chimera condition recombines noisy observed reads, not verified compliant
molecules. Cyclic donor reassignment preserves selected regional marginals, but
other metrics change. It illustrates why selected single-region summaries can
miss a source change; it does not prove that every chimera is undetectable or
that none of the reported metrics changed.
In this run, 10,000 reads were selected for chimera construction. Of these, 9,987
changed sequence, 12 changed only quality scores, and one stayed identical. The
validation report's `records_changed` counts sequence or quality changes; the
independent audit's `sequence_changes` counts only nucleotide changes.

`scripts/extract_forward_error_examples.py` reconstructs one known altered read
for each retained operator. The
[inspection report](../experiments/paper/runs/parse-result2-forward-read-inspection-20260904-v5/forward_error_read_examples.md)
records the source and altered sequences, declared region slices, direct
fixed/onlist agreement, and independent molecule-projection evidence. The model
uses a local realized molecule with explicitly supplied continuation, not a
reconstruction of the full biological molecule. Literal expected-sequence tests
cover both strands, unequal region lengths, and primer movement. The inspection
FASTQ now uses a `.fastq.gz` suffix and has a reader round-trip test.

Molecule insertion and region insertion, or alternate-primer selection and a
start shift to the same coordinate, can remain observationally equivalent.
Report the measured disagreement before listing compatible mechanical changes.

## Validation status and next simulation pass

1. **Sequence validation is complete for the 14 retained examples.** Each
   transformation agrees with independent molecule projection. Alternate-primer
   simulation still needs a realized molecule for another declared primer window.
2. **The six-dose count audit is complete.** All 504 perturbed comparisons match
   independent expectations across 14 changes and six doses from 0.01% to 20%.
   The six unmodified control counts also agree at every dose. An event fraction
   of 10% means 10% of reads are selected, not that ten bases are inserted or that
   every selected event creates a new disagreement. See
   [Figure 2 readouts](FIGURE2_READOUTS.md) for definitions and frozen artifacts.
3. **Update B and validate C.** B can use the corrected dose series, keeping
   selected-read fraction separate from expected QC change. C still needs an
   independent offset audit for the 1/2-base prefix/internal boundary insertions.
   These boundary insertions differ from the broad inventory's insertion inside
   Linker 2. Do not label an untested row as detected.
4. **Update the figure and text together.** Preserve the current palette, layout,
   and regional coordinate alignment. Replace provisional numerical claims only
   from the corrected run. Keep the whole-read FastQC comparison separate from
   claims about identifying a particular mechanical cause.

See [the simulation review](reviews/2026-09-04/simulation_formal.md) for the
counterexamples that motivate these checks. Unrelated release fixes are tracked
in [the full review](ASTRA_REVIEW_2026_09_04.md), not in this Figure 2 checklist.

## Interpretation

A discrepancy narrows the compatible mechanical changes but does not identify a physical cause. For example, a displaced linker can be generated by a molecule insertion, region insertion, read-start shift, source change, or incorrect declaration. The report should state the observed disagreement first, then list possible explanations only when the data support them.
