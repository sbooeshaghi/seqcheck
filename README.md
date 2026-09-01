# seqcheck

`seqcheck` validates sequencing reads against a `seqspec`.

This matters because a `seqspec` can be internally valid and still encode the wrong read geometry. A barcode, UMI, primer anchor, or feature can be placed in the wrong read, shifted to the wrong coordinates, or backed by the wrong whitelist. `seqcheck` reads the FASTQs directly and reports those mismatches.

## What `seqcheck` checks

`seqspec check` validates the `seqspec` file itself.

`seqcheck` validates the reads that the `seqspec` claims to describe.

The current Rust implementation keeps sequence checks exact:

- no fuzzy barcode matching
- no approximate fixed-sequence matching
- no whole-read composition, duplication, or adapter-content modules

Base quality is summarized separately for every projected region. By default,
`quality` warns when more than 10% of bases in a region, or at any one position
within that region, are below Q20. Both
values are configurable.

Read overlap has two separate checks. `seqspec check` reports the nominal fact
that declared reads cover the same region. `seqcheck overlap` then compares the
bases that both reads actually observe in each shared region segment. The bases
are compared in library orientation, so negative-strand reads are reverse
complemented before comparison.

Each run works on one modality and one or more explicit FASTQ paths.

## Installation

For local development:

```bash
cargo test
```

For a standalone install:

```bash
cargo install --path .
```

## Quick start

All read-check commands use the same core interface:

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

## IGVF Audit Runner

The repo includes a standalone audit helper for IGVF seqspec-backed FASTQ datasets:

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

`seqcheck` has these subcommands:

- `check`: run the core checks in one report
- `length`: compare observed read lengths to the read length range in the spec
- `coverage`: report how often each expected region is fully covered by the read
- `quality`: summarize Phred+33 scores and apply a quality threshold to each projected region
- `overlap`: compare paired bases observed by multiple reads within each shared region
- `fixed`: check exact matches for fixed-sequence regions
- `onlist`: check exact onlist membership for onlist regions
- `primer`: scan reads for exact primer or reverse-complement hits
- `random`: compute whole-sequence entropy for `sequence_type=random` regions
- `cut`: extract an exact region slice from each covered read
- `hist`: count exact region slices across reads
- `report`: render a self-contained HTML QC report from `seqcheck` JSON
- `version`: print the `seqcheck` version and the seqspec file version

`seqcheck check` runs:

- `input_check`
- `length`
- `coverage`
- `quality`
- `overlap`
- `primer`
- `fixed`
- `onlist`
- `random`

It does not run `cut` or `hist`. Those remain drill-down tools.

## HTML Report

`seqcheck report` takes an existing JSON report and writes one offline HTML file:

```bash
seqcheck report -i report.json -o report.html
```

Arguments:

- `-i, --input`: path to a `seqcheck` JSON report
- `-o, --output`: path to the output HTML report
- `--spec`: optional seqspec YAML path to use for the library diagram. By default `seqcheck report` uses `meta.spec` from the JSON report

The HTML report is built from the same atomic result objects used in the JSON output. It includes:

- a header with report metadata
- a run section with the `seqcheck check` and `seqcheck report` commands
- the seqspec library structure diagram when the spec is available
- severity counts
- a flat result list sorted by severity, with expandable expected and observed detail

## Objects and Check Scope

`seqcheck` works on a small set of objects. Each check attaches to the narrowest object that makes sense. These scopes also appear in the JSON report through the `files`, `reads`, and `regions` id lists on each result.

| Object | Meaning in `seqcheck` | Checks on that object |
| --- | --- | --- |
| input set | The supplied FASTQs resolved against the seqspec for one modality | `input_check` |
| resolved read | One matched seqspec file/read pair and its read geometry | `length`, file-level `coverage`, `primer` |
| projected region | One seqspec region projected onto one resolved read | region-level `coverage`, `quality`, `cut`, `hist` |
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
| `coverage` | `spec`, `modality`, one or more FASTQs, optional `n_reads` | Project expected regions onto each read and ask whether the observed read is long enough to cover each region. | Expected region coordinates, per-region covered count/fraction, full-read coverage count/fraction |
| `quality` | `spec`, `modality`, one or more FASTQs, optional `n_reads`, optional quality policy | Decode Phred+33 scores within each projected region and compare the region-wide and per-position low-quality fractions with the policy. | Covered count/fraction, base count, mean/minimum/maximum Phred, low-quality count/fraction, and mean Phred and low-quality fraction by region position |
| `overlap` | `spec`, `modality`, paired FASTQs, optional `n_reads`, optional overlap policy | Partition each declared read overlap at seqspec leaf-region boundaries, orient both observations to the library, and compare canonical base pairs within each shared segment. | Declared region and read coordinates, paired and fully observed record counts, matching, mismatching, and unresolved base counts, comparable, agreement, and mismatch fractions, fully matching record fraction, and mismatch fraction by region position |
| `fixed` | `spec`, `modality`, one or more FASTQs, optional `n_reads` | Extract each `sequence_type=fixed` slice and compare it exactly to the sequence stored in seqspec. Regions on a negative-strand read are reverse-complemented into read orientation; a partial negative-strand projection uses the region suffix before reverse complementation. The command also scans the full read for shifted exact hits. | Sampled count, covered count/fraction, short-read count, exact-match count/fraction, orientation counts, offset histogram, absent count, multi-hit count, top non-matching sequences |
| `onlist` | `spec`, `modality`, one or more FASTQs, optional `n_reads` | Extract each `sequence_type=onlist` slice and test exact membership in the loaded whitelist. A partial positive-strand projection uses the onlist prefix. A partial negative-strand projection uses the suffix and reverse-complements it into read orientation. | Sampled count, covered count/fraction, short-read count, exact-onlist count/fraction, offlist count, top offlist sequences, onlist source, source and projected onlist sizes |
| `primer` | `spec`, `modality`, one or more FASTQs, optional `n_reads` | For a concrete fixed `primer_id` anchor, scan the full read for exact primer-sequence and reverse-complement hits. Zero-length or non-concrete anchors are not read checks and are omitted. | Primer sequence/length, start-hit and internal-hit counts/fractions for forward and reverse-complement matches, absent count/fraction, top hit positions |
| `random` | `spec`, `modality`, one or more FASTQs, optional `n_reads` | Extract each `sequence_type=random` slice, group exact observed sequences, and compute Shannon entropy over canonical A/C/G/T sequences. Sequences containing ambiguous bases are reported separately and excluded from entropy. | Sampled count, covered count/fraction, short-read count, unique and ambiguous sequence counts/fractions, entropy in bits, theoretical and finite-sample maxima, finite-sample entropy fraction, top observed sequences |
| `cut` | `spec`, `modality`, one or more FASTQs, required `region_id`, optional `n_reads` | Extract the exact sequence slice for one named region from each covered read. | Sampled count, covered count, short-read count, extracted sequence per covered read |
| `hist` | `spec`, `modality`, one or more FASTQs, required `region_id`, optional `n_reads` | Extract the exact sequence slice for one named region and count exact sequence occurrences across reads. | Sampled count, covered count, short-read count, exact histogram of observed region sequences |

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
| `coverage` | Checks whether the reads cover the projected read geometry and named regions. | The read covers the full geometry or named region. | Coverage is incomplete. | Usually not emitted here. | Usually not emitted here. |
| `quality` | Checks Phred+33 scores separately within every projected region. | The region-wide and per-position low-quality fractions are within the configured policy. | Either low-quality fraction exceeds the policy, no reads were observed, or the region was not covered. | Usually not emitted here. | Usually not emitted here. |
| `overlap` | Checks whether paired reads agree on bases observed within the same declared region segment. | Enough declared base pairs are comparable, and mismatch fractions across the region and at every position are within the configured policy. | Evidence is incomplete, a mismatch fraction exceeds the policy, no mutually observed or comparable bases were available, or paired files have different record counts. | Record-name mismatches stop the command because the reads cannot be paired safely. | Variable-length geometry or the absence of an applicable overlap is reported without an agreement claim. |
| `primer` | Checks whether a concrete fixed primer motif occurs in the reads. | The primer is absent, consistent with sequencing starting after it. | No reads were observed. | Usually not emitted here. | A primer motif occurs in the read. |
| `fixed` | Checks fixed regions such as linkers or adapters. | The fixed region matches exactly in covered reads. | The exact match fraction is low or absent. | Usually not emitted here. | The region matches only part of the time, often in one dominant orientation. |
| `onlist` | Checks barcodes, indices, or other onlist-backed regions against their whitelist. | The covered sequences are onlist. | Some covered sequences are offlist. | Usually not emitted here. Resource failures stop the command and should be diagnosed with `seqspec check`. | Usually not emitted here. |
| `random` | Summarizes the sequence distribution of random regions such as UMI, barcode, cDNA, or scaffold sequence. | Usually not the main output of this check. | Usually not emitted here. | Usually not emitted here. | Reports entropy and the most frequent observed sequences. |

## Report Format

Every read-check command emits the same top-level JSON object:

- `report_schema_version`
- `meta`
- `results`

`meta` contains:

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

Each successful report emits an `input_check` result first. It records:

- the expected FASTQ inventory from the seqspec for that modality
- the supplied inputs
- the resolved matches
- any expected files that were not supplied

Missing expected files are warnings, not hard failures, so subset runs remain valid.

`coverage` emits three kinds of results:

- one `input_check` result per invocation
- one file-level `coverage` result per matched file/read
- one region-level `coverage` result per matched file/read/region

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

## Development Note

Codex was used to help build out parts of the Rust `seqspec` library and the `seqcheck` CLI, including implementation, testing, and documentation.
