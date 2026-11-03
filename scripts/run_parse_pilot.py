#!/usr/bin/env python3
"""Run the Parse assay-aware QC pilot for the seqcheck paper."""

from __future__ import annotations

import argparse
import copy
import gzip
import hashlib
import math
import sys
import urllib.request
from pathlib import Path
from typing import Any

try:
    import complementarity_runtime as complement
    import fastqc_runtime
    import paper_runtime as runtime
    import perturbation_runtime as perturb
except ModuleNotFoundError:
    from scripts import complementarity_runtime as complement
    from scripts import fastqc_runtime
    from scripts import paper_runtime as runtime
    from scripts import perturbation_runtime as perturb


SCHEMA_VERSION = "0.2.0"
RUNNER_VERSION = "0.5.0"
READ_ID = "IGVFFI7151YPCC"
MODALITY = "rna"
SEED = 401
EVENT_FRACTIONS = (0.0001, 0.001, 0.01, 0.05, 0.1, 0.2)
BOUNDARY_SHIFTS = (1, 2, 3, 4)
INSERTION_LENGTH_FRACTIONS = (0.1, 0.2)
READ_SPANS = {
    "umi": (0, 10),
    "barcode-3": (10, 18),
    "linker-2": (18, 48),
    "barcode-2": (48, 56),
    "linker-1": (56, 78),
    "barcode-1": (78, 86),
}
REGION_QUALITY_PHRED = {
    "umi": 35,
    "barcode-3": 30,
    "linker-2": 10,
    "barcode-2": 25,
    "linker-1": 15,
    "barcode-1": 20,
}
FIXED_REGION_IDS = ("linker-2", "linker-1")
ONLIST_REGION_IDS = ("barcode-3", "barcode-2", "barcode-1")
DESIGN_METRICS = (
    ("length", None, "out_of_range_fraction"),
    ("coverage", None, "full_read_coverage_fraction"),
    ("random", "umi", "unique_sequence_fraction"),
    ("random", "umi", "sequence_entropy_fraction"),
    ("onlist", "barcode-3", "exact_onlist_fraction"),
    ("fixed", "linker-2", "exact_match_fraction"),
    ("onlist", "barcode-2", "exact_onlist_fraction"),
    ("fixed", "linker-1", "exact_match_fraction"),
    ("onlist", "barcode-1", "exact_onlist_fraction"),
) + tuple(
    ("quality", region_id, metric_name)
    for region_id in READ_SPANS
    for metric_name in (
        "mean_phred",
        "low_quality_base_fraction",
        "maximum_position_low_quality_fraction",
    )
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run a single-assay Parse pilot with seqcheck and FastQC."
    )
    parser.add_argument("--spec", required=True, type=Path)
    parser.add_argument("--fastq", required=True, type=Path)
    parser.add_argument("--seqspec-bin", required=True, type=Path)
    parser.add_argument("--seqcheck-bin", required=True, type=Path)
    parser.add_argument("--fastqc-bin", required=True, type=Path)
    parser.add_argument("--yq-bin", required=True, type=Path)
    parser.add_argument("--output-root", required=True, type=Path)
    parser.add_argument("--timeout-seconds", type=int, default=300)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    try:
        manifest = run_parse_pilot(
            spec_path=args.spec.resolve(),
            fastq_path=args.fastq.resolve(),
            seqspec_bin=args.seqspec_bin.resolve(),
            seqcheck_bin=args.seqcheck_bin.resolve(),
            fastqc_bin=args.fastqc_bin.resolve(),
            yq_bin=args.yq_bin.resolve(),
            output_root=args.output_root.resolve(),
            timeout_seconds=args.timeout_seconds,
        )
    except (OSError, ValueError) as error:
        print(f"run_parse_pilot: {error}", file=sys.stderr)
        return 1
    print(manifest["manifest_path"])
    return 0


def run_parse_pilot(
    *,
    spec_path: Path,
    fastq_path: Path,
    seqspec_bin: Path,
    seqcheck_bin: Path,
    fastqc_bin: Path,
    yq_bin: Path,
    output_root: Path,
    timeout_seconds: int,
) -> dict[str, Any]:
    if timeout_seconds <= 0:
        raise ValueError("timeout must be positive")
    if output_root.exists():
        raise ValueError(f"refusing to overwrite existing output root: {output_root}")
    for path, label in (
        (spec_path, "seqspec"),
        (fastq_path, "FASTQ"),
        (seqspec_bin, "seqspec executable"),
        (seqcheck_bin, "seqcheck executable"),
        (fastqc_bin, "FastQC executable"),
        (yq_bin, "yq executable"),
    ):
        if not path.is_file():
            raise ValueError(f"{label} does not exist: {path}")

    spec = perturb.load_seqspec_json(
        spec_path, yq_bin=yq_bin, timeout_seconds=timeout_seconds
    )
    records = perturb.read_fastq(fastq_path)
    validate_parse_inputs(spec, records, fastq_path)
    tools = {
        "seqspec": runtime.executable_identity(seqspec_bin),
        "seqcheck": runtime.executable_identity(seqcheck_bin),
        "fastqc": runtime.executable_identity(fastqc_bin),
        "yq": runtime.executable_identity(yq_bin),
        "runner": runtime.script_identity(Path(__file__), version=RUNNER_VERSION),
        "paper_runtime": runtime.script_identity(
            Path(runtime.__file__), version=runtime.RUNTIME_SCHEMA_VERSION
        ),
        "perturbation_runtime": runtime.script_identity(
            Path(perturb.__file__), version=perturb.RUNTIME_VERSION
        ),
        "complementarity_runtime": runtime.script_identity(
            Path(complement.__file__), version=complement.RUNTIME_VERSION
        ),
        "fastqc_runtime": runtime.script_identity(
            Path(fastqc_runtime.__file__), version=fastqc_runtime.RUNTIME_VERSION
        ),
    }

    output_root.mkdir(parents=True)
    resources = bundle_onlists(
        spec, source_spec_path=spec_path, output_root=output_root
    )
    declared_spec = copy.deepcopy(spec)
    barcode_region = perturb.find_region(spec, "barcode-3")
    barcode_start, barcode_stop = READ_SPANS["barcode-3"]
    onlist = barcode_region.get("onlist", {})
    onlist_source = str(onlist.get("url", ""))
    if not onlist_source:
        raise ValueError("barcode-3 has no declared onlist URL")
    onlist_entries = perturb.read_onlist_entries(
        onlist_source, barcode_stop - barcode_start
    )
    if not onlist_entries:
        raise ValueError("barcode-3 onlist contains no usable sequences")

    corrected_spec, orientation_correction = correct_parse_orientation(
        spec, output_root=output_root
    )

    conditions = materialize_conditions(
        spec=corrected_spec,
        records=records,
        onlist_entries=onlist_entries,
    )
    conditions.insert(
        1,
        base_condition(
            condition_id="declared_orientation",
            kind="spec_correction",
            operator_id="C01",
            event_fraction=None,
            spec=declared_spec,
            records=records,
            records_changed=0,
            mutation={
                "description": (
                    "Original negative-strand seqspec stores linker sequences and "
                    "barcode lists in FASTQ orientation"
                ),
                "correction_id": orientation_correction["correction_id"],
            },
            targets=[
                metric_target("fixed", region_id, "exact_match_fraction")
                for region_id in FIXED_REGION_IDS
            ]
            + [
                metric_target("onlist", region_id, "exact_onlist_fraction")
                for region_id in ONLIST_REGION_IDS
            ],
        ),
    )
    reports: dict[str, dict[str, Any]] = {}
    fastqc_reports: dict[str, dict[str, Any]] = {}
    performance_rows = []
    artifact_rows = []
    seqspec_check_rows = []
    for condition in conditions:
        condition_root = output_root / "conditions" / condition["condition_id"]
        spec_out = condition_root / "spec.json"
        fastq_out = condition_root / fastq_path.name
        perturb.write_spec(spec_out, condition.pop("spec"))
        perturb.write_fastq(fastq_out, condition.pop("records"))
        condition["spec"] = runtime.file_identity(spec_out)
        condition["fastq"] = runtime.file_identity(fastq_out)
        artifact_rows.append(artifact_row(condition))
        seqspec_check_rows.append(
            run_seqspec_check(
                condition=condition,
                seqspec_bin=seqspec_bin,
                output_root=output_root,
                timeout_seconds=timeout_seconds,
            )
        )

        seqcheck_result = run_seqcheck(
            condition=condition,
            seqcheck_bin=seqcheck_bin,
            output_root=output_root,
            timeout_seconds=timeout_seconds,
        )
        reports[condition["condition_id"]] = seqcheck_result["report"]
        performance_rows.append(seqcheck_result["performance"])

        fastqc_result = run_fastqc(
            condition=condition,
            fastqc_bin=fastqc_bin,
            output_root=output_root,
            timeout_seconds=timeout_seconds,
        )
        fastqc_reports[condition["condition_id"]] = fastqc_result["report"]
        performance_rows.append(fastqc_result["performance"])

    analysis = analyze_conditions(
        conditions, reports, fastqc_reports, clean_spec=corrected_spec
    )
    tables = output_root / "tables"
    condition_path = tables / "condition_summary.csv"
    metric_path = tables / "metric_deltas.csv"
    fastqc_path = tables / "fastqc_modules.csv"
    design_path = tables / "clean_design_metrics.csv"
    performance_path = tables / "performance.csv"
    artifact_path = tables / "artifacts.csv"
    seqspec_check_path = tables / "seqspec_checks.csv"
    runtime.write_csv(
        condition_path,
        analysis["condition_rows"],
        list(analysis["condition_rows"][0]),
    )
    runtime.write_csv(
        metric_path,
        analysis["metric_rows"],
        list(analysis["metric_rows"][0]),
    )
    runtime.write_csv(
        fastqc_path,
        analysis["fastqc_rows"],
        list(analysis["fastqc_rows"][0]),
    )
    runtime.write_csv(
        design_path,
        analysis["design_rows"],
        list(analysis["design_rows"][0]),
    )
    runtime.write_csv(performance_path, performance_rows, list(performance_rows[0]))
    runtime.write_csv(artifact_path, artifact_rows, list(artifact_rows[0]))
    runtime.write_csv(
        seqspec_check_path,
        seqspec_check_rows,
        list(seqspec_check_rows[0]),
    )
    summary_path = output_root / "analysis" / "summary.json"
    runtime.write_json(summary_path, analysis["summary"])

    manifest_path = output_root / "manifest.json"
    manifest = {
        "schema_version": SCHEMA_VERSION,
        "analysis_status": "pilot",
        "analysis_note": (
            "This single-assay pilot establishes the analysis method. It is not "
            "a final frozen-cohort estimate."
        ),
        "configuration_accession": "IGVFFI0774ACID",
        "read_id": READ_ID,
        "modality": MODALITY,
        "seed": SEED,
        "record_count": len(records),
        "inputs": {
            "seqspec": runtime.file_identity(spec_path),
            "fastq": runtime.file_identity(fastq_path),
            "barcode_3_onlist": {
                "source": next(
                    value["original_source"]
                    for value in resources
                    if value["file_id"] == onlist.get("file_id")
                ),
                "declared_md5": str(onlist.get("md5", "")),
                "entry_count": len(onlist_entries),
            },
            "bundled_onlists": resources,
            "orientation_correction": orientation_correction,
        },
        "tools": tools,
        "conditions": [condition_manifest(value) for value in conditions],
        "outputs": {
            "condition_summary": runtime.file_identity(condition_path),
            "metric_deltas": runtime.file_identity(metric_path),
            "fastqc_modules": runtime.file_identity(fastqc_path),
            "clean_design_metrics": runtime.file_identity(design_path),
            "performance": runtime.file_identity(performance_path),
            "artifacts": runtime.file_identity(artifact_path),
            "seqspec_checks": runtime.file_identity(seqspec_check_path),
            "summary": runtime.file_identity(summary_path),
        },
        "manifest_path": str(manifest_path),
    }
    runtime.write_json(manifest_path, manifest)
    return manifest


def correct_parse_orientation(
    spec: dict[str, Any], *, output_root: Path
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Express negative-strand motifs and onlists in library orientation."""
    corrected = copy.deepcopy(spec)
    fixed_changes = []
    for region_id in FIXED_REGION_IDS:
        region = perturb.find_region(corrected, region_id)
        before = perturb.concrete_dna(region.get("sequence"), region_id)
        after = perturb.reverse_complement(before)
        region["sequence"] = after
        fixed_changes.append({"region_id": region_id, "before": before, "after": after})

    corrected_root = output_root / "resources" / "orientation-corrected"
    onlist_changes = []
    handled_file_ids = set()
    for region_id in ONLIST_REGION_IDS:
        region = perturb.find_region(corrected, region_id)
        onlist = region.get("onlist")
        if not isinstance(onlist, dict):
            raise ValueError(f"{region_id} has no onlist object")
        file_id = str(onlist.get("file_id") or "").strip()
        if not file_id or file_id in handled_file_ids:
            continue
        handled_file_ids.add(file_id)
        source = str(onlist.get("url") or "").strip()
        entries = perturb.read_onlist_entries(
            source, READ_SPANS[region_id][1] - READ_SPANS[region_id][0]
        )
        transformed = sorted(perturb.reverse_complement(entry) for entry in entries)
        destination = corrected_root / f"{file_id}.txt"
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text("\n".join(transformed) + "\n", encoding="ascii")
        identity = runtime.file_identity(destination)
        for candidate in perturb.iter_regions(corrected):
            candidate_onlist = candidate.get("onlist")
            if (
                not isinstance(candidate_onlist, dict)
                or candidate_onlist.get("file_id") != file_id
            ):
                continue
            candidate_onlist.update(
                {
                    "filename": destination.name,
                    "filetype": "txt",
                    "filesize": destination.stat().st_size,
                    "url": str(destination),
                    "urltype": "local",
                    "md5": perturb.md5_file(destination),
                }
            )
        onlist_changes.append(
            {
                "file_id": file_id,
                "source": source,
                "source_entry_count": len(entries),
                "transformation": "reverse_complement_each_entry",
                "corrected": identity,
            }
        )

    perturb.recompute_joined_regions(corrected)
    correction = {
        "correction_id": "parse_negative_strand_library_orientation_v1",
        "reason": (
            "The read is declared on the negative strand, but fixed motifs and "
            "onlists were stored in FASTQ orientation. seqspec region sequences "
            "and onlists are expressed in library orientation."
        ),
        "fixed_regions": fixed_changes,
        "onlists": onlist_changes,
    }
    return corrected, correction


def bundle_onlists(
    spec: dict[str, Any], *, source_spec_path: Path, output_root: Path
) -> list[dict[str, Any]]:
    bundled: dict[str, dict[str, Any]] = {}
    for region in perturb.iter_regions(spec):
        onlist = region.get("onlist")
        if not isinstance(onlist, dict):
            continue
        source = str(onlist.get("url", "")).strip()
        if not source:
            raise ValueError(f"region {region.get('region_id')} has no onlist URL")
        identity = bundled.get(source)
        if identity is None:
            filename = Path(str(onlist.get("filename") or "onlist.txt")).name
            file_id = str(onlist.get("file_id") or "onlist")
            destination = output_root / "resources" / f"{file_id}-{filename}"
            destination.parent.mkdir(parents=True, exist_ok=True)
            if source.startswith(("http://", "https://", "ftp://")):
                with urllib.request.urlopen(source) as response:
                    destination.write_bytes(response.read())
            else:
                source_path = Path(source)
                if not source_path.is_absolute():
                    source_path = (source_spec_path.parent / source_path).resolve()
                destination.write_bytes(source_path.read_bytes())
            declared_md5 = str(onlist.get("md5", "")).lower()
            data = destination.read_bytes()
            file_md5 = hashlib.md5(data, usedforsecurity=False).hexdigest()
            content = gzip.decompress(data) if data.startswith(b"\x1f\x8b") else data
            content_md5 = hashlib.md5(content, usedforsecurity=False).hexdigest()
            if declared_md5 == file_md5:
                md5_scope = "file"
            elif declared_md5 == content_md5:
                md5_scope = "decompressed_content"
            elif declared_md5:
                raise ValueError(
                    f"onlist MD5 differs for {file_id}: "
                    f"expected {declared_md5}, observed file {file_md5} and "
                    f"content {content_md5}"
                )
            else:
                md5_scope = "undeclared"
            identity = {
                "file_id": file_id,
                "original_source": source,
                "declared_md5": declared_md5,
                "md5_scope": md5_scope,
                "observed_file_md5": file_md5,
                "observed_content_md5": content_md5,
                **runtime.file_identity(destination),
            }
            bundled[source] = identity
        local_path = Path(identity["path"])
        onlist["urltype"] = "local"
        onlist["url"] = str(local_path)
        onlist["filename"] = local_path.name
        onlist["filesize"] = local_path.stat().st_size
        onlist["md5"] = identity["declared_md5"] or identity["observed_file_md5"]
    if not bundled:
        raise ValueError("Parse seqspec contains no onlist resources")
    return sorted(bundled.values(), key=lambda value: value["file_id"])


def validate_parse_inputs(
    spec: dict[str, Any], records: list[perturb.FastqRecord], fastq_path: Path
) -> None:
    if not records:
        raise ValueError("Parse pilot FASTQ is empty")
    if fastq_path.name != f"{READ_ID}.fastq.gz":
        raise ValueError(f"Parse pilot FASTQ must be named {READ_ID}.fastq.gz")
    read = perturb.find_read(spec, READ_ID)
    expected = {
        "modality": MODALITY,
        "strand": "neg",
        "min_len": 86,
        "max_len": 86,
    }
    for field, value in expected.items():
        if read.get(field) != value:
            raise ValueError(f"Parse read {field} differs: {read.get(field)!r}")
    if any(len(record[1].rstrip(b"\r\n")) != 86 for record in records):
        raise ValueError("Parse pilot expects 86-base clean reads")
    for region_id, (start, stop) in READ_SPANS.items():
        region = perturb.find_region(spec, region_id)
        if (
            region.get("min_len") != stop - start
            or region.get("max_len") != stop - start
        ):
            raise ValueError(f"Parse region length differs for {region_id}")


def materialize_conditions(
    *,
    spec: dict[str, Any],
    records: list[perturb.FastqRecord],
    onlist_entries: set[str],
) -> list[dict[str, Any]]:
    conditions = [
        base_condition(
            condition_id="clean",
            kind="control",
            operator_id="clean",
            event_fraction=None,
            spec=spec,
            records=records,
            records_changed=0,
            mutation={"description": "unchanged reads and seqspec"},
            targets=[],
        )
    ]
    fixed_start, fixed_stop = READ_SPANS["linker-1"]
    fixed_sequence = perturb.concrete_dna(
        perturb.find_region(spec, "linker-1").get("sequence"),
        "linker-1",
    )
    indel_start, indel_stop = READ_SPANS["linker-2"]
    indel_sequence = perturb.concrete_dna(
        perturb.find_region(spec, "linker-2").get("sequence"),
        "linker-2",
    )
    if perturb.find_read(spec, READ_ID).get("strand") == "neg":
        fixed_sequence = perturb.reverse_complement(fixed_sequence)
        indel_sequence = perturb.reverse_complement(indel_sequence)
    fixed_sequence = fixed_sequence.encode()
    indel_sequence = indel_sequence.encode()
    fixed_eligible = {
        index
        for index, record in enumerate(records)
        if record[1].rstrip(b"\r\n")[fixed_start:fixed_stop] == fixed_sequence
    }
    indel_eligible = {
        index
        for index, record in enumerate(records)
        if record[1].rstrip(b"\r\n")[indel_start:indel_stop] == indel_sequence
    }
    barcode_start, barcode_stop = READ_SPANS["barcode-3"]
    barcode_eligible = {
        index
        for index, record in enumerate(records)
        if record[1].rstrip(b"\r\n")[barcode_start:barcode_stop].decode()
        in onlist_entries
    }
    for fraction in EVENT_FRACTIONS:
        suffix = fraction_label(fraction)
        conditions.append(
            read_mutation_condition(
                condition_id=f"truncate_{suffix}",
                operator_id="D01",
                event_fraction=fraction,
                spec=spec,
                records=records,
                target={
                    "regions": [],
                    "details": {"truncate_to_bases": READ_SPANS["barcode-1"][0]},
                },
                variant="truncate_before_expected_end",
                eligible=None,
                targets=[
                    metric_target("length", None, "out_of_range_fraction"),
                    metric_target("coverage", "barcode-1", "covered_fraction"),
                ],
            )
        )
        conditions.append(
            read_mutation_condition(
                condition_id=f"linker_1_substitution_{suffix}",
                operator_id="D02",
                event_fraction=fraction,
                spec=spec,
                records=records,
                target={
                    "regions": [
                        {
                            "region_id": "linker-1",
                            "start": fixed_start,
                            "stop": fixed_stop,
                        }
                    ],
                    "details": {
                        "target_position": fixed_start + (fixed_stop - fixed_start) // 2
                    },
                },
                variant="single_base_substitution",
                eligible=fixed_eligible,
                targets=[metric_target("fixed", "linker-1", "exact_match_fraction")],
            )
        )
        conditions.append(
            read_mutation_condition(
                condition_id=f"barcode_3_offlist_{suffix}",
                operator_id="D03",
                event_fraction=fraction,
                spec=spec,
                records=records,
                target={
                    "regions": [
                        {
                            "region_id": "barcode-3",
                            "start": barcode_start,
                            "stop": barcode_stop,
                        }
                    ],
                    "details": {},
                },
                variant="deterministic_offlist_substitution",
                eligible=barcode_eligible,
                targets=[metric_target("onlist", "barcode-3", "exact_onlist_fraction")],
                onlist_entries=onlist_entries,
            )
        )
        conditions.append(
            insertion_condition(
                spec=spec,
                records=records,
                eligible=indel_eligible,
                event_fraction=fraction,
                inserted_bases=1,
                insertion_site="internal",
            )
        )

    for fraction in INSERTION_LENGTH_FRACTIONS:
        conditions.append(
            insertion_condition(
                spec=spec,
                records=records,
                eligible=indel_eligible,
                event_fraction=fraction,
                inserted_bases=2,
                insertion_site="internal",
            )
        )
        conditions.append(
            insertion_condition(
                spec=spec,
                records=records,
                eligible=indel_eligible,
                event_fraction=fraction,
                inserted_bases=1,
                insertion_site="prefix",
            )
        )
        conditions.append(
            insertion_condition(
                spec=spec,
                records=records,
                eligible=indel_eligible,
                event_fraction=fraction,
                inserted_bases=2,
                insertion_site="prefix",
            )
        )

    for delta in BOUNDARY_SHIFTS:
        shifted = copy.deepcopy(spec)
        perturb.shift_region_boundary(
            perturb.find_region(shifted, "linker-2"),
            perturb.find_region(shifted, "barcode-3"),
            direction="left_to_right",
            delta=delta,
        )
        perturb.recompute_joined_regions(shifted)
        conditions.append(
            base_condition(
                condition_id=f"boundary_shift_{delta}bp",
                kind="assay_error",
                operator_id="S05",
                event_fraction=None,
                spec=shifted,
                records=records,
                records_changed=0,
                mutation={
                    "description": (
                        f"move {delta} declared bases from linker-2 to barcode-3"
                    ),
                    "direction": "left_to_right",
                    "delta_bases": delta,
                },
                targets=[
                    metric_target("fixed", "linker-2", "exact_match_fraction"),
                    metric_target("onlist", "barcode-3", "exact_onlist_fraction"),
                ],
            )
        )
    quality_records, quality_details = complement.mutate_quality_records(
        records, operator_id="Q01", severity={"phred": 10}, seed=SEED
    )
    conditions.append(
        base_condition(
            condition_id="quality_phred10",
            kind="quality_control",
            operator_id="Q01",
            event_fraction=1.0,
            spec=spec,
            records=quality_records,
            records_changed=quality_details["records_changed"],
            mutation=quality_details,
            targets=[
                metric_target("quality", region_id, "low_quality_base_fraction")
                for region_id in READ_SPANS
            ],
        )
    )
    profile_records = replace_region_quality(records, REGION_QUALITY_PHRED)
    conditions.append(
        base_condition(
            condition_id="quality_by_region",
            kind="quality_control",
            operator_id="Q05",
            event_fraction=1.0,
            spec=spec,
            records=profile_records,
            records_changed=len(records),
            mutation={
                "description": "assign a distinct Phred score to each declared region",
                "region_phred": REGION_QUALITY_PHRED,
            },
            targets=[
                metric_target("quality", region_id, metric_name)
                for region_id in READ_SPANS
                for metric_name in ("mean_phred", "low_quality_base_fraction")
            ],
        )
    )
    return conditions


def insertion_condition(
    *,
    spec: dict[str, Any],
    records: list[perturb.FastqRecord],
    eligible: set[int] | None,
    event_fraction: float,
    inserted_bases: int,
    insertion_site: str,
) -> dict[str, Any]:
    variants = {1: "single_base_insertion", 2: "two_base_insertion"}
    variant = variants.get(inserted_bases)
    if variant is None:
        raise ValueError(f"unsupported insertion length: {inserted_bases}")
    if insertion_site not in {"internal", "prefix"}:
        raise ValueError(f"unsupported insertion site: {insertion_site}")
    suffix = fraction_label(event_fraction)
    length_prefix = "" if inserted_bases == 1 else f"{inserted_bases}nt_"
    condition_prefix = (
        "boundary_insertion" if insertion_site == "internal" else "prefix_insertion"
    )
    target_position = READ_SPANS["linker-2"][0] if insertion_site == "internal" else 0
    target_metrics = {
        "umi": ("random", "sequence_entropy_fraction"),
        "barcode-3": ("onlist", "exact_onlist_fraction"),
        "linker-2": ("fixed", "exact_match_fraction"),
        "barcode-2": ("onlist", "exact_onlist_fraction"),
        "linker-1": ("fixed", "exact_match_fraction"),
        "barcode-1": ("onlist", "exact_onlist_fraction"),
    }
    details: dict[str, Any] = {
        "target_position": target_position,
        "inserted_bases": inserted_bases,
        "insertion_site": insertion_site,
        "boundary_region_ids": (
            ["barcode-3", "linker-2"] if insertion_site == "internal" else []
        ),
    }
    if insertion_site == "prefix":
        details["inserted_sequence"] = "A" * inserted_bases
    return read_mutation_condition(
        condition_id=f"{condition_prefix}_{length_prefix}{suffix}",
        operator_id="D05",
        event_fraction=event_fraction,
        spec=spec,
        records=records,
        target={
            "regions": [
                {"region_id": region_id, "start": start, "stop": stop}
                for region_id, (start, stop) in READ_SPANS.items()
                if start >= target_position
            ],
            "details": details,
        },
        variant=variant,
        eligible=eligible,
        targets=[
            metric_target(check, region_id, metric_name)
            for region_id, (check, metric_name) in target_metrics.items()
            if READ_SPANS[region_id][0] >= target_position
        ],
    )


def replace_region_quality(
    records: list[perturb.FastqRecord], region_phred: dict[str, int]
) -> list[perturb.FastqRecord]:
    if set(region_phred) != set(READ_SPANS):
        raise ValueError("region quality profile must cover every projected region")
    result = []
    for record in records:
        quality = bytearray(record[3].rstrip(b"\r\n"))
        if len(quality) < max(stop for _, stop in READ_SPANS.values()):
            raise ValueError("FASTQ record is too short for the region quality profile")
        for region_id, (start, stop) in READ_SPANS.items():
            phred = region_phred[region_id]
            if not 0 <= phred <= 93:
                raise ValueError(f"invalid Phred score for {region_id}: {phred}")
            quality[start:stop] = bytes([phred + 33]) * (stop - start)
        newline = b"\r\n" if record[3].endswith(b"\r\n") else b"\n"
        result.append((record[0], record[1], record[2], bytes(quality) + newline))
    return result


def read_mutation_condition(
    *,
    condition_id: str,
    operator_id: str,
    event_fraction: float,
    spec: dict[str, Any],
    records: list[perturb.FastqRecord],
    target: dict[str, Any],
    variant: str,
    eligible: set[int] | None,
    targets: list[dict[str, Any]],
    onlist_entries: set[str] | None = None,
) -> dict[str, Any]:
    mutation, default_eligibility = perturb.mutation_for_read_operator(
        operator_id,
        variant,
        target,
        onlist_entries=onlist_entries,
    )
    allowed = eligible
    if allowed is None:
        allowed = {
            index
            for index, record in enumerate(records)
            if default_eligibility(record[1].rstrip(b"\r\n"))
        }
    selected = perturb.select_record_indices(
        records, event_fraction=event_fraction, seed=SEED, eligible=allowed
    )
    if not selected:
        raise ValueError(f"{condition_id} selected no records")
    changed = perturb.mutate_fastq_records(records, selected, mutation)
    selected_ids = [perturb.fastq_record_id(records[index]) for index in selected]
    return base_condition(
        condition_id=condition_id,
        kind="assay_error",
        operator_id=operator_id,
        event_fraction=event_fraction,
        spec=spec,
        records=changed,
        records_changed=len(selected),
        mutation={
            "variant": variant,
            "seed": SEED,
            "eligible_record_count": len(allowed),
            "selected_record_ids_sha256": runtime.sha256_json(selected_ids),
            "target": target,
        },
        targets=targets,
    )


def base_condition(
    *,
    condition_id: str,
    kind: str,
    operator_id: str,
    event_fraction: float | None,
    spec: dict[str, Any],
    records: list[perturb.FastqRecord],
    records_changed: int,
    mutation: dict[str, Any],
    targets: list[dict[str, Any]],
) -> dict[str, Any]:
    return {
        "condition_id": condition_id,
        "condition_kind": kind,
        "operator_id": operator_id,
        "event_fraction": event_fraction,
        "records_changed": records_changed,
        "total_records": len(records),
        "mutation": mutation,
        "targets": targets,
        "spec": copy.deepcopy(spec),
        "records": records,
    }


def metric_target(
    check: str, region_id: str | None, metric_name: str
) -> dict[str, Any]:
    return {"check": check, "region_id": region_id, "metric_name": metric_name}


def run_seqcheck(
    *,
    condition: dict[str, Any],
    seqcheck_bin: Path,
    output_root: Path,
    timeout_seconds: int,
) -> dict[str, Any]:
    condition_id = condition["condition_id"]
    report_path = output_root / "reports" / "seqcheck" / f"{condition_id}.json"
    report_path.parent.mkdir(parents=True, exist_ok=True)
    argv = [
        str(seqcheck_bin),
        "check",
        "--modality",
        MODALITY,
        "--spec",
        condition["spec"]["path"],
        "--n-reads",
        "0",
        "--format",
        "json",
        "--output",
        str(report_path),
        condition["fastq"]["path"],
    ]
    measurement = runtime.run_measured_command(
        argv,
        stdout_path=output_root / "logs" / "seqcheck" / condition_id / "stdout.txt",
        stderr_path=output_root / "logs" / "seqcheck" / condition_id / "stderr.txt",
        timeout_seconds=timeout_seconds,
    )
    runtime.require_success(measurement)
    report = runtime.load_json(report_path)
    return {
        "report": report,
        "performance": performance_row(
            condition, "seqcheck", measurement, len(report.get("results", []))
        ),
    }


def run_seqspec_check(
    *,
    condition: dict[str, Any],
    seqspec_bin: Path,
    output_root: Path,
    timeout_seconds: int,
) -> dict[str, Any]:
    condition_id = condition["condition_id"]
    argv = [
        str(seqspec_bin),
        "check",
        "--skip",
        "external",
        condition["spec"]["path"],
    ]
    measurement = runtime.run_measured_command(
        argv,
        stdout_path=output_root / "logs" / "seqspec" / condition_id / "stdout.txt",
        stderr_path=output_root / "logs" / "seqspec" / condition_id / "stderr.txt",
        timeout_seconds=timeout_seconds,
    )
    runtime.require_success(measurement)
    return {
        "condition_id": condition_id,
        "exit_code": measurement["exit_code"],
        "wall_time_seconds": measurement["wall_time_seconds"],
        "command_json": runtime.canonical_json(measurement["argv"]),
        "stdout_path": measurement["stdout"]["path"],
        "stdout_sha256": measurement["stdout"]["sha256"],
        "stderr_path": measurement["stderr"]["path"],
        "stderr_sha256": measurement["stderr"]["sha256"],
    }


def run_fastqc(
    *,
    condition: dict[str, Any],
    fastqc_bin: Path,
    output_root: Path,
    timeout_seconds: int,
) -> dict[str, Any]:
    condition_id = condition["condition_id"]
    report_root = output_root / "reports" / "fastqc" / condition_id
    report_root.mkdir(parents=True, exist_ok=True)
    argv = [
        str(fastqc_bin),
        "--extract",
        "--threads",
        "1",
        "--outdir",
        str(report_root),
        condition["fastq"]["path"],
    ]
    measurement = runtime.run_measured_command(
        argv,
        stdout_path=output_root / "logs" / "fastqc" / condition_id / "stdout.txt",
        stderr_path=output_root / "logs" / "fastqc" / condition_id / "stderr.txt",
        timeout_seconds=timeout_seconds,
    )
    runtime.require_success(measurement)
    report = fastqc_runtime.parse_fastqc_output(
        report_root / fastqc_runtime.output_stem(Path(condition["fastq"]["path"]))
    )
    return {
        "report": report,
        "performance": performance_row(
            condition, "fastqc", measurement, len(report["modules"])
        ),
    }


def performance_row(
    condition: dict[str, Any],
    tool: str,
    measurement: dict[str, Any],
    result_count: int,
) -> dict[str, Any]:
    return {
        "condition_id": condition["condition_id"],
        "condition_kind": condition["condition_kind"],
        "operator_id": condition["operator_id"],
        "tool": tool,
        "records": condition["total_records"],
        "input_size_bytes": condition["fastq"]["size_bytes"],
        "result_count": result_count,
        "wall_time_seconds": measurement["wall_time_seconds"],
        "user_cpu_seconds": measurement["user_cpu_seconds"],
        "system_cpu_seconds": measurement["system_cpu_seconds"],
        "peak_resident_memory_bytes": measurement["peak_resident_memory_bytes"],
        "exit_code": measurement["exit_code"],
        "command_json": runtime.canonical_json(measurement["argv"]),
        "stdout_path": measurement["stdout"]["path"],
        "stderr_path": measurement["stderr"]["path"],
    }


def analyze_conditions(
    conditions: list[dict[str, Any]],
    reports: dict[str, dict[str, Any]],
    fastqc_reports: dict[str, dict[str, Any]],
    *,
    clean_spec: dict[str, Any],
) -> dict[str, Any]:
    clean = reports["clean"]
    clean_fastqc = module_statuses(fastqc_reports["clean"])
    clean_metrics = metric_signature(clean)
    clean_assessments = assessment_signature(clean)
    condition_rows = []
    metric_rows = []
    fastqc_rows = []
    for condition in conditions:
        condition_id = condition["condition_id"]
        report = reports[condition_id]
        statuses = module_statuses(fastqc_reports[condition_id])
        worsened = sorted(
            name
            for name, status in statuses.items()
            if fastqc_runtime.status_worsened(clean_fastqc[name], status)
        )
        deltas = []
        localized = []
        for target in condition["targets"]:
            clean_value, _ = metric_value(clean, **target)
            value, result = metric_value(report, **target)
            if not isinstance(clean_value, (int, float)) or not isinstance(
                value, (int, float)
            ):
                raise ValueError(f"target metric is not numeric: {condition_id}")
            delta = float(value) - float(clean_value)
            deltas.append(delta)
            location_ok = (
                result.get("files") == [READ_ID]
                and result.get("reads") == [READ_ID]
                and result.get("regions")
                == ([] if target["region_id"] is None else [target["region_id"]])
            )
            localized.append(location_ok)
            metric_rows.append(
                {
                    "condition_id": condition_id,
                    "condition_kind": condition["condition_kind"],
                    "operator_id": condition["operator_id"],
                    "event_fraction": nullable(condition["event_fraction"]),
                    "check": target["check"],
                    "region_id": target["region_id"] or "",
                    "metric_name": target["metric_name"],
                    "clean_value": clean_value,
                    "condition_value": value,
                    "delta": delta,
                    "absolute_delta": abs(delta),
                    "localized": location_ok,
                }
            )
        report_invariant = (
            metric_signature(report) == clean_metrics
            and assessment_signature(report) == clean_assessments
        )
        is_quality = condition["condition_kind"] == "quality_control"
        seqcheck_detected = any(
            not math.isclose(value, 0.0, abs_tol=1e-12) for value in deltas
        )
        if is_quality:
            seqcheck_detected = not report_invariant
        condition_rows.append(
            {
                "condition_id": condition_id,
                "condition_kind": condition["condition_kind"],
                "operator_id": condition["operator_id"],
                "event_fraction": nullable(condition["event_fraction"]),
                "records_changed": condition["records_changed"],
                "total_records": condition["total_records"],
                "seqcheck_detected": seqcheck_detected,
                "seqcheck_localized": bool(localized) and all(localized),
                "seqcheck_report_invariant": report_invariant,
                "target_metric_count": len(condition["targets"]),
                "max_absolute_metric_delta": max(map(abs, deltas), default=0.0),
                "fastqc_detected": bool(worsened),
                "fastqc_worsened_modules": ";".join(worsened),
            }
        )
        for name, status in statuses.items():
            fastqc_rows.append(
                {
                    "condition_id": condition_id,
                    "condition_kind": condition["condition_kind"],
                    "operator_id": condition["operator_id"],
                    "module_name": name,
                    "clean_status": clean_fastqc[name],
                    "condition_status": status,
                    "status_worsened": fastqc_runtime.status_worsened(
                        clean_fastqc[name], status
                    ),
                }
            )

    design_rows = []
    for check, region_id, metric_name in DESIGN_METRICS:
        value, result = metric_value(
            clean, check=check, region_id=region_id, metric_name=metric_name
        )
        row = {
            "check": check,
            "region_id": region_id or "",
            "metric_name": metric_name,
            "value": value,
            "files": ";".join(result.get("files", [])),
            "reads": ";".join(result.get("reads", [])),
            "regions": ";".join(result.get("regions", [])),
            "assessment_codes": ";".join(
                assessment.get("code", "")
                for assessment in result.get("assessment", [])
            ),
            "sequence_type": "",
            "region_type": "",
            "start": "",
            "stop": "",
            "length": "",
        }
        if region_id is not None:
            region = perturb.find_region(clean_spec, region_id)
            start, stop = READ_SPANS[region_id]
            region_types = region.get("region_type", [])
            if isinstance(region_types, str):
                region_types = [region_types]
            row.update(
                {
                    "sequence_type": region.get("sequence_type", ""),
                    "region_type": ";".join(region_types),
                    "start": start,
                    "stop": stop,
                    "length": stop - start,
                }
            )
        design_rows.append(row)

    assay_errors = [
        row for row in condition_rows if row["condition_kind"] == "assay_error"
    ]
    quality = next(
        row for row in condition_rows if row["condition_id"] == "quality_phred10"
    )
    summary = {
        "analysis_status": "pilot",
        "assay_error_condition_count": len(assay_errors),
        "seqcheck_assay_error_detection_count": sum(
            bool(row["seqcheck_detected"]) for row in assay_errors
        ),
        "seqcheck_assay_error_detection_fraction": mean_bool(
            row["seqcheck_detected"] for row in assay_errors
        ),
        "seqcheck_correct_location_count": sum(
            bool(row["seqcheck_localized"]) for row in assay_errors
        ),
        "seqcheck_correct_location_fraction": mean_bool(
            row["seqcheck_localized"] for row in assay_errors
        ),
        "fastqc_assay_error_detection_count": sum(
            bool(row["fastqc_detected"]) for row in assay_errors
        ),
        "fastqc_assay_error_detection_fraction": mean_bool(
            row["fastqc_detected"] for row in assay_errors
        ),
        "quality_control_fastqc_detected": quality["fastqc_detected"],
        "quality_control_seqcheck_detected": quality["seqcheck_detected"],
        "quality_control_seqcheck_localized": quality["seqcheck_localized"],
        "quality_control_seqcheck_report_invariant": quality[
            "seqcheck_report_invariant"
        ],
        "clean_fastqc_statuses": clean_fastqc,
    }
    return {
        "condition_rows": condition_rows,
        "metric_rows": metric_rows,
        "fastqc_rows": fastqc_rows,
        "design_rows": design_rows,
        "summary": summary,
    }


def metric_value(
    report: dict[str, Any],
    *,
    check: str,
    region_id: str | None,
    metric_name: str,
) -> tuple[Any, dict[str, Any]]:
    expected_regions = [] if region_id is None else [region_id]
    matches = [
        result
        for result in report.get("results", [])
        if result.get("check") == check and result.get("regions") == expected_regions
    ]
    if len(matches) != 1:
        raise ValueError(
            f"expected one {check}/{region_id or '-'} result, observed {len(matches)}"
        )
    metrics = [
        metric
        for metric in matches[0].get("observed", [])
        if metric.get("name") == metric_name
    ]
    if len(metrics) != 1:
        raise ValueError(
            f"expected one {check}/{region_id or '-'}/{metric_name} metric, "
            f"observed {len(metrics)}"
        )
    return metrics[0].get("data", {}).get("value"), matches[0]


def metric_signature(report: dict[str, Any]) -> str:
    values = []
    for result in report.get("results", []):
        if result.get("check") == "input_check":
            continue
        for side in ("expected", "observed"):
            for metric in result.get(side, []):
                values.append(
                    {
                        "check": result.get("check"),
                        "files": result.get("files"),
                        "reads": result.get("reads"),
                        "regions": result.get("regions"),
                        "side": side,
                        "name": metric.get("name"),
                        "data": metric.get("data"),
                    }
                )
    return runtime.sha256_json(values)


def assessment_signature(report: dict[str, Any]) -> str:
    values = [
        {
            "check": result.get("check"),
            "files": result.get("files"),
            "reads": result.get("reads"),
            "regions": result.get("regions"),
            "assessment": result.get("assessment"),
        }
        for result in report.get("results", [])
        if result.get("check") != "input_check"
    ]
    return runtime.sha256_json(values)


def module_statuses(report: dict[str, Any]) -> dict[str, str]:
    values = {module["name"]: module["status"] for module in report["modules"]}
    if len(values) != len(report["modules"]):
        raise ValueError("FastQC module names are duplicated")
    return values


def artifact_row(condition: dict[str, Any]) -> dict[str, Any]:
    return {
        "condition_id": condition["condition_id"],
        "spec_path": condition["spec"]["path"],
        "spec_sha256": condition["spec"]["sha256"],
        "fastq_path": condition["fastq"]["path"],
        "fastq_sha256": condition["fastq"]["sha256"],
        "fastq_size_bytes": condition["fastq"]["size_bytes"],
    }


def condition_manifest(condition: dict[str, Any]) -> dict[str, Any]:
    return {
        key: condition[key]
        for key in (
            "condition_id",
            "condition_kind",
            "operator_id",
            "event_fraction",
            "records_changed",
            "total_records",
            "mutation",
            "targets",
            "spec",
            "fastq",
        )
    }


def fraction_label(value: float) -> str:
    percent = f"{value * 100:.2f}".rstrip("0").rstrip(".").replace(".", "p")
    return f"{percent}pct"


def nullable(value: Any) -> Any:
    return "" if value is None else value


def mean_bool(values: Any) -> float:
    observed = [bool(value) for value in values]
    if not observed:
        raise ValueError("cannot average an empty collection")
    return sum(observed) / len(observed)


if __name__ == "__main__":
    raise SystemExit(main())
