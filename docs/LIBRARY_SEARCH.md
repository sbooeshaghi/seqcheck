# Library-wide sequence checks

`check --library-search` and `inspect --library-search` look for full fixed
sequences and onlist entries from the selected modality anywhere in each read.
This can locate a linker in a mate where the seqspec expects only transcript
sequence. It does not change exact agreement, read-structure IDs, or filtering.

```sh
seqcheck check -s spec.yaml -m rna -n 0 --library-search --format json R1.fastq.gz R2.fastq.gz
seqcheck inspect -s spec.yaml -m rna -n 0 --library-search \
  --library-unexpected-only --summary selection.json R1.fastq.gz R2.fastq.gz
```

The existing input resolution, tuple synchronization, sampling, `--region-id`,
and output contracts apply. `--library-unexpected-only` keeps an entire supplied
tuple when any member has an unexpected hit; existing selectors are intersected
with that selection. With `--region-id`, the unexpected hit must be in that
region. A library region need not be projected onto a supplied read to select
its observed hits. `filter` and `extract` do not accept these new options.

## Hits

The catalog uses seqspec leaf regions and the existing onlist loader. Fixed
sequences and full onlist entries are searched exactly, in both library-forward
and reverse-complement orientations. Each hit records a zero-based half-open
interval, the library-oriented sequence, minimum base quality, and placement:

- `expected`: the hit agrees with that region's projected interval and strand.
- `unexpected_position`: the region is projected onto this read, but the hit
  is elsewhere or in the other orientation.
- `outside_declared_span`: this region is not projected onto this read.
- `unresolved`: the region's read coordinates are indeterminate.

An unexpected position is not necessarily an error: an expected occurrence and
an incidental extra occurrence can coexist. A short barcode-list match in
transcript sequence is not evidence of a misplaced barcode by itself. These
diagnostics do not add pass/fail assessments or alter the read's agreement call.

Palindromes are reported once with orientation `both`. Sequences shared by
multiple library regions retain all region assignments and are marked as
nonunique. A shared barcode list can therefore produce both expected and
unexpected candidate assignments for one physical occurrence; these are not
separate observed barcode defects. Random regions and noncanonical fixed sequences are explicitly listed
as unsearched in the catalog. Only full sequences are searched: partial anchors,
partial barcode entries, substitutions, and indels are not searched. Region
sequences that do not fit in the observed read cannot produce a hit.

## Ordered evidence

`ordered_pairs` identifies two immediately adjacent library leaves that have:

- One exact hit each, with unambiguous region identities and orientations.
- The declared order and zero gap between their full sequences, accounting for
  reverse complementation.
- At least one fixed sequence of length 12 or greater by default; configure this
  explicitly with `--library-min-anchor-length`.

Repeated hits, shared sequence identities, palindromes, and unresolved positions
do not qualify. A random or skipped leaf between hits prevents this adjacency
claim. This is stronger evidence than an isolated short onlist hit, but is not
a complete reconstructed read, a swap diagnosis, or proof that correction is
possible. Filtering must not use this diagnostic as a recovery rule.

`fixed_anchor_pairs` provides a separate check that does not require a unique
barcode identity. Two full fixed sequences must each occur once, have unique
region assignments and resolved orientations, and preserve library order and
the exact declared intervening length. Both must meet the minimum anchor length.
Variable intervening lengths are excluded. This can support linker order and
spacing when a barcode list is shared by several regions, but it does not
establish which barcode was observed or whether the whole read can be recovered.

For inspection tuples, `library_shared_onlist_hits` compares the library-oriented
identities when a region has exactly one uniquely attributed, orientation-resolved
onlist hit in each of two supplied reads. Agreement is reported, not assumed;
two coincidental hits can still share an identity. Ambiguous hits are omitted
from this comparison but remain in each read's full hit list.

## Reports and implementation

The `library_search` QC result has one denominator per input (`sampled_count`),
read and occurrence counts per region/placement, and read counts for unexpected
fixed hits, onlist hits, and ordered pairs. Categories overlap and must not be
summed as separate errors. Sparse region rows omit zero-hit categories; catalog
rows list searched regions even with no hits. Empty inputs report zero counts.
`unexpected_fixed_anchor_pair_reads` counts reads with at least one unexpected
two-fixed-anchor placement; `fixed_anchor_pairs` lists the region pairs and gaps.
Inspection adds `library_search` to each existing read observation without
changing its other fields. Both commands use the same matcher.

`--library-max-hits` defaults to 10,000 per read. Exceeding it fails rather than
dropping hits. Reports must be complete and command exit status checked before
using results. Full library search is opt-in because it can load lists outside
the supplied read spans and produces more evidence than the normal checks.

`src/library_search.rs` owns the catalog, matcher, evidence types, and aggregate
collector. It reuses `LoadedInputs`, `ResolvedInput`, seqspec leaf traversal,
onlist loading, sequence orientation helpers, `FastqRecord`, and `ResultBuilder`.
The existing `check` collector and `inspect` tuple traversal call the shared
matcher; no additional FASTQ scanner or correction implementation is introduced.
