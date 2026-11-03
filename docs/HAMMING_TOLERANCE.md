# Hamming tolerance

Exact agreement asks whether a read contains the sequence declared by the assay.
Hamming tolerance asks whether an equal-length observed sequence is within a
chosen number of substitutions of an allowed sequence. These measurements should
remain separate. Neither identifies an experimental cause or corrects the FASTQ.

Status: design recommendation backed by analysis-only prototypes. The proposed
production options below are not implemented.

## Defaults and scope

Keep exact matching as the default. Do not automatically choose a nonzero radius
from the assay name or silently relax a failing check.

| Measurement | Default | Role of an optional tolerance |
|---|---|---|
| Fixed sequence at its declared coordinates | Exact, radius 0 | Additional count within `--fixed-hamming K` |
| Barcode-list membership at declared coordinates | Exact, radius 0 | Additional count within `--onlist-hamming K` |
| Original barcode identity | No automatic correction | Report unique nearest identity or a tie; neither is proof of original identity |
| Independent positional/orientation hits | Exact | Approximate candidates remain experimental |
| Joint read-structure placement and pattern IDs | Exact | Do not apply the tested distance-first rule; it fails compound-error controls |
| Inference from catalog anchors | Existing exact-list evidence and conservation checks | Do not change inference thresholds without revalidating the held-out configurations |
| Read overlap | Existing base-by-base regional agreement | Keep its mismatch-fraction policy separate; it compares observed sequences, not sequence-list membership |
| Length, coverage, base quality, UMI diversity | Existing measurements | Hamming tolerance does not apply |

For example, allowing one substitution in a fixed linker can reveal agreement
obscured by a base error without changing the reported exact-match fraction.
Allowing one substitution in a barcode may instead produce multiple equally near
list entries. The user needs both results, not a silently chosen barcode.

## A small shared interface

The proposed `--fixed-hamming` and `--onlist-hamming` options are nonnegative
integer substitution limits, both defaulting to zero. Use the same declared-window
matching function and policy in `check`, relevant metric commands, `inspect`,
and `extract`. Do not add subtly different tolerance rules to each command.

Keep existing exact findings and agreement selections exact. Additional tolerant
evidence must say which threshold was used and distinguish:

- Exact agreement.
- A sequence within the selected radius, with a unique nearest allowed identity.
- A sequence within the radius, tied between nearest allowed identities.
- No allowed sequence within the radius.
- A region not fully observed or otherwise not assessable.

An exact match can remain a unique nearest identity even when other entries lie
inside a broad radius. Do not confuse the number of entries within the radius
with the number tied at the smallest distance. Non-ACGT bases must not act as
wildcards, and shortened windows must not be compared as complete regions.

Reports and selection summaries should record thresholds and measurement
definitions. If approximate placement is introduced later, its matching policy
must also be part of its pattern definition so IDs cannot be confused with exact
patterns. FASTQ extraction must preserve records and supplied read tuples.

## What the pilots establish

The saved Parse BC2/BC3 list has minimum pairwise Hamming distance 4; BC1's is 2.
With one substitution per region at known source coordinates, nearest-identity
recovery was 100% for BC2/BC3 and 81.2% for BC1, with ties for the remaining BC1
records. At radius three, 93.1% of composition-preserving shuffled windows at the
nominal BC1 position were within that list's radius. Wider acceptance is not
evidence of correct barcode recovery.

For placement, prioritizing sequence distance over spacing fixes the insertion-only
control but assigns a nonexistent full BC1 position in 65.0% of compound-error
reads. In a verified example it replaces a nearly matching 22-base linker with
an incidental exact 8-base barcode inside that linker. Counting regions and then
minimizing mismatches is not enough to compare these alternatives.

Do not choose a universal nonzero default or integrate approximate localization
from these pilots. The next production step can be limited to explicit tolerance
at declared coordinates, retaining exact QC. Approximate localization should be
evaluated separately for both correct recovery and wrong unique assignments,
including missing/truncated regions, incidental hits, and conflicting anchors.

Evidence: `analysis/hamming_recovery_pilot/README.md` and
`analysis/hamming_placement_pilot/README.md`. These are two repeated samples from
one assay, not full-FASTQ or cross-assay validation. No production options have
been added and no published measurement has been replaced.
