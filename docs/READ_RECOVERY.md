# Read recovery

seqcheck measures agreement with a declared design. Recovering the original
sequence is a different task. A sequence can satisfy the design without being
the sequence that was originally present, particularly in random regions or when
an error changes one valid barcode into another.

Status: joint-pattern classification and a separate bounded `filter` command are
implemented. See [FILTER.md](FILTER.md) for its explicit correction rules and
quality policy. The Parse prototype below remains a historical analysis; its
nearest-entry rule and rates are not the production filtering policy.

## Observations and compatible edits

`check` reports `mechanical_patterns` alongside the existing exact structure
counts. `inspect` returns the same observations and their supporting anchors;
`extract --pattern` selects original records while preserving supplied read
tuples. These labels do not change agreement or structure IDs.

| Pattern | Observation | Example compatible operation |
|---|---|---|
| `common_offset` | All fixed anchors share one nonzero offset | Read-start shift or upstream indel |
| `reflected_reverse_complement` | All fixed anchors match at their reflected positions and orientations | Whole-read reverse complementation |
| `anchor_order_change` | Non-overlapping fixed anchors occur out of nominal order | Region permutation |
| `mixed_orientation` | Non-overlapping fixed anchors include both orientations | Regional reverse complementation |
| `anchor_spacing_change` | Fixed anchors remain in nominal order but their spacing differs | Nucleotide or region insertion/deletion |

All declared fixed anchors must have unique exact hits across both orientations;
at least two are required. Repeated, palindromic, or missing anchors remain
unclassified by these rules. Onlist-only hits do not establish these patterns.
The rules intentionally do not enumerate all possible edit histories.

Patterns can overlap. For example, a forward Linker 2 at its expected position
and a reverse Linker 1 two bases late produce both `mixed_orientation` and
`anchor_spacing_change`. Counts use all inspected reads as the denominator but
must not be added across kinds. `compatible_operators` lists non-exhaustive
alternatives or components of an explanation. Source changes and incorrect
declarations can also produce these observations.

Independent evidence is used here, not the selected joint chain. The chain is
conditional on nominal order and one whole-read orientation, so it can exclude
real reverse-oriented or reordered hits. Exclusion is not absence. Likewise,
a barcode-list sequence inside a linker is not evidence that the barcode region
moved there. No new mechanical primitive is needed for these cases.

## What would count as recovered?

A recovery policy must state the required regions and permitted edits. There
should not be a global assumption that linkers are dispensable, or that only
barcodes matter. Their use depends on the assay and downstream analysis.

The first Parse prototype requires all six sequenced regions: the UMI, three
barcodes, and two linkers. It attempts a complete 86-base reconstruction, not the
unsequenced part of the molecule. It also reports evidence for each constrained
region separately, so partial agreement is not mistaken for complete recovery.

Distinguish three outcomes:

- **Already agrees:** observed length, coverage, canonical bases, and every
  declared sequence constraint pass. This does not prove original identity.
- **Candidate reconstruction:** the tested edit rules yield exactly one complete
  sequence satisfying the design. This is conditional on those rules.
- **Not established:** no complete candidate or multiple different candidates.
  This does not mean that no future method or additional read could recover it.

Never equate a unique nearest barcode with a proven original barcode. A missing
random-region base cannot be reconstructed from its support alone. A canonical
substitution in a UMI can be entirely invisible to a per-read design check.
Additional observations of the same molecule or overlapping reads could help,
but such evidence is outside this prototype.

## Bounded prototype

`analysis/prototype_read_recovery.py` tests two rules, retaining all six regions:

1. At the nominal boundaries, retain the observed canonical UMI and select each
   constrained region's unique nearest allowed sequence. Allow at most K
   substitutions **per constrained region**, with K reported separately as
   0, 1, 2, or 3. Noncanonical or incomplete windows are not corrected; tied
   nearest barcode identities remain unresolved.
2. Restore one inserted/deleted base in or beside Linker 2 only when exact BC3,
   BC2, and Linker 1 bracket it. Require a complete exact BC1 at its displaced
   position. Retain ambiguous edit sites when they reconstruct the same string.
   Do not fill a clipped barcode from its list or infer a missing UMI base.

Distinct complete sequences from the two rules remain unresolved. The nominal
rule assumes unchanged boundaries and UMI; the indel rule assumes unchanged UMI
and the bracketed arrangement. Other orientations, positions, edit combinations,
and barcode completions are not searched. A unique candidate here is not unique
over the entire mechanical error model. Quality scores are not rewritten or
used to claim recovery.

The analysis uses three saved 100,000-read full-file reservoirs, reported
separately because they may overlap. Paired simulations compare the entire
reconstructed sequence with its known original, including the UMI. This directly
tests the difference between design agreement and original-sequence recovery.
See `analysis/read_recovery/README.md` for counts and limitations.
