# Read-Structure Inference

`seqcheck infer` proposes sequenced region boundaries from FASTQs. Known fixed
sequences and barcode lists provide anchors; conservation and supported template
boundaries divide the remaining intervals. It does not infer biological roles,
unsequenced regions, physical primer sequences, or the relative placement of
separate reads on a molecule.

```bash
seqcheck infer -m rna --catalog sequences.json -n 4000 \
  -o candidate.yaml read1.fastq.gz index.fastq.gz read2.fastq.gz
seqcheck check -m rna -s candidate.yaml --format json \
  read1.fastq.gz index.fastq.gz read2.fastq.gz
```

Inputs are local FASTQs, plain or gzip. Each structure is inferred independently.
The caller supplies the modality. Omitting `--catalog` uses conservation alone;
it does not discover membership in a barcode list that was never supplied.

## Outputs

- `candidate.yaml`: schema-validated seqspec 0.5.0, with synthetic zero-length
  origins and positive read coordinates. Separate read intervals are concatenated
  only as a coordinate scaffold, not a claim about physical molecule order.
- `candidate.evidence.json`: input paths, exact partition ordinals, model and
  sampling identities, catalog checksum, selected components, region evidence,
  template alternatives, and measurements on withheld reads. `--evidence` changes
  this destination.
- `candidate.onlists/`: complete oriented lists referenced by the spec, with
  valid file checksums. These lists must travel with the spec; exported URLs are
  relative to the spec, so moving the bundle does not break resource lookup.

All non-primer region roles remain `RGN:unknown:unclassified`. Unresolved spans
use `sequence_type: random` as an unconstrained placeholder, not a finding that
the sequence is uniformly random or a UMI. Their names and evidence retain this
uncertainty. Template-added boundaries are marked `template_prior` in evidence.

Read IDs match FASTQ basenames. FASTQ descriptors are left empty rather than
inventing full-file checksums or scanning whole files to compute them. This lets
seqcheck resolve the original FASTQs by read ID. Basenames must be unique.

Outputs never replace existing files. The spec is published after its evidence
and lists; an interrupted export can leave unreferenced evidence or lists, but
not a published spec pointing to unfinished outputs.

## Sequence Catalog

The JSON manifest accepts sequence priors, not target assay labels or references:

```json
{
  "schema_version": "0.1.0",
  "catalogs": [
    {"path": "barcodes.txt.gz", "sha256": "SHA256_OF_SOURCE_FILE_BYTES"}
  ],
  "motifs": ["GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG"],
  "templates": []
}
```

Paths are relative to the manifest unless absolute. Lists contain one canonical
ACGT sequence per line, all of equal length in 1..32. Duplicate sequences are
collapsed; empty, mixed-length, or noncanonical lists fail. Resource bytes are
checked against the manifest hash before use. Motifs contain 1..2048 canonical
bases and are deduplicated across reverse complements.

An optional template has an `id` and ordered `regions`. Each region specifies
`min_len`, `max_len`, and `sequence_type` (`fixed`, `onlist`, or `random`). Fixed
regions may include `sequence`. Onlist regions may include `catalogs`, a list
of unique catalog SHA256 values, and `orientation` (`forward` or
`reverse_complement`). Unknown fields and missing catalog references fail.
Templates are priors: they never supply target dataset identity to prediction.

`scripts/export_inference_catalog.py` converts the research registry and a JSON
array of motif strings into this manifest. Dataset selection, template exclusions,
reference comparisons, accuracy calculations, and plotting remain analysis code.

## Model and Sampling

The native `supported_anchors_v1` model implements the selected research method:

- Catalog anchors require support in both subsets, with sequence diversity and
  random-match controls. Small, strongly supported lists at read ends have an
  explicit constant-index exception.
- Fixed anchors require at least 25% support in each subset. A complete motif of
  at least 13 bases may contain one noncanonical call, but no substituted base.
  Missing read coverage never counts as a missing call.
- Conservation uses all called bases (Q0), a composition-aware two-state model,
  and runs of at least four bases. Reproducible homopolymer onsets may supply a
  boundary; their ends remain unresolved.
- Templates must pass every informative constraint and joint within-read support.
  Near-tied templates remain alternatives. Only boundaries shared by all retained
  alternatives can split unresolved intervals; supported anchors are never split.

The default is a 4,000-record prefix per FASTQ, requiring at least 40 records.
A pinned PCG64 shuffle divides it into half discovery, quarter confirmation,
and quarter withheld. The withheld records never choose the candidate. The
same native seed and input produce the same partitions. **This shuffle is not
NumPy's seeded permutation.** The paper's frozen split is tested separately
through the library API on explicit identical partitions; the native CLI needs
its own accuracy validation rather than inheriting a paper number by assumption.

Compatible inference support and exact QC agreement are different quantities.
The evidence reports withheld exact counts separately. Use `seqcheck check` to
measure whole-sample or reservoir-sampled agreement with an exported candidate.

## Validation and Limits

The native implementation matches Python on all 205 fixed-partition port checks.
The CLI, using its own partition, recovers exact ordered region lengths in 21/22
frozen test FASTQs (18/19 multi-region files). The remaining case is `[10]` versus
reference `[8, 2]`. See `analysis/native_cli_validation/README.md` for evidence.

A selected catalog is a supported hypothesis, not proof that no other list fits.
When other catalogs or orientations have the same selection weight at the same
interval, `catalog_alternatives` records their hashes, orientations, and
`support_counts` (discovery, confirmation). The selected hypothesis retains the
existing first-in-manifest tie rule. This field covers local catalog ties, not
every alternative segmentation or a probability of correctness.

The exporter uses a fixed nominal read length: the lower median length in the
discovery subset. Each read's evidence includes `observed_length_counts` across
the sampled prefix and `read_length_assumption`. Mixed-length inputs are allowed;
shorter reads may be truncated, and observed length variation alone does not
establish variable molecule structure. The producing `seqcheck_version` is
recorded separately from the evidence schema version.

Likewise, the exported coordinate scaffold cannot establish physical overlap or
relative placement between read objects. Use a declared full assay design for
cross-read physical-overlap checks.
