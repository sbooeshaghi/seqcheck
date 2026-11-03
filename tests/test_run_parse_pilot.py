import importlib.util
import copy
import gzip
import hashlib
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT_PATH = Path(__file__).resolve().parents[1] / "scripts" / "run_parse_pilot.py"
SPEC = importlib.util.spec_from_file_location("run_parse_pilot", SCRIPT_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)


def parse_spec() -> dict:
    regions = [
        region("barcode-1", "onlist", "NNNNNNNN"),
        region("linker-1", "fixed", "ATCCACGTGCTTGAGACTGTGG"),
        region("barcode-2", "onlist", "NNNNNNNN"),
        region("linker-2", "fixed", "GTGGCCGATGTTTCGCATCGGCGTACGACT"),
        region("barcode-3", "onlist", "NNNNNNNN"),
        region("umi", "random", "XXXXXXXXXX"),
    ]
    return {
        "library_spec": [
            {
                "region_id": "rna",
                "sequence_type": "joined",
                "sequence": "".join(value["sequence"] for value in regions),
                "min_len": 86,
                "max_len": 86,
                "regions": regions,
            }
        ],
        "sequence_spec": [
            {
                "read_id": MODULE.READ_ID,
                "modality": MODULE.MODALITY,
                "strand": "neg",
                "min_len": 86,
                "max_len": 86,
            }
        ],
    }


def region(region_id: str, sequence_type: str, sequence: str) -> dict:
    return {
        "region_id": region_id,
        "sequence_type": sequence_type,
        "sequence": sequence,
        "min_len": len(sequence),
        "max_len": len(sequence),
        "regions": [],
    }


def records(count: int = 100) -> list[MODULE.perturb.FastqRecord]:
    sequence = (
        "ACGTACGTAC"
        "ACGTACGT"
        "GTGGCCGATGTTTCGCATCGGCGTACGACT"
        "ACGTACGT"
        "ATCCACGTGCTTGAGACTGTGG"
        "ACGTACGT"
    )
    return [
        (
            f"@record-{index}\n".encode(),
            f"{sequence}\n".encode(),
            b"+\n",
            f"{'I' * len(sequence)}\n".encode(),
        )
        for index in range(count)
    ]


def report_with_metric(value: float, input_path: str) -> dict:
    return {
        "results": [
            {
                "check": "input_check",
                "files": [MODULE.READ_ID],
                "reads": [MODULE.READ_ID],
                "regions": [],
                "expected": [],
                "observed": [
                    {
                        "name": "supplied_input_paths",
                        "data": {"value": [{"input_path": input_path}]},
                    }
                ],
                "assessment": [],
            },
            {
                "check": "fixed",
                "files": [MODULE.READ_ID],
                "reads": [MODULE.READ_ID],
                "regions": ["linker-1"],
                "expected": [],
                "observed": [
                    {
                        "name": "exact_match_fraction",
                        "data": {"kind": "scalar", "value": value},
                    }
                ],
                "assessment": [{"type": "pass", "code": "example"}],
            },
        ]
    }


class ParsePilotTests(unittest.TestCase):
    def test_bundles_and_verifies_local_onlist(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            source = root / "barcodes.txt"
            source.write_text("ACGTACGT\n", encoding="ascii")
            spec = {
                "library_spec": [
                    {
                        "region_id": "barcode",
                        "regions": [],
                        "onlist": {
                            "file_id": "barcodes",
                            "filename": source.name,
                            "urltype": "local",
                            "url": source.name,
                            "md5": MODULE.perturb.md5_file(source),
                        },
                    }
                ]
            }

            resources = MODULE.bundle_onlists(
                spec,
                source_spec_path=root / "spec.yaml",
                output_root=root / "output",
            )

        self.assertEqual(len(resources), 1)
        self.assertEqual(
            resources[0]["declared_md5"], resources[0]["observed_file_md5"]
        )
        self.assertEqual(resources[0]["md5_scope"], "file")
        onlist = spec["library_spec"][0]["onlist"]
        self.assertEqual(onlist["urltype"], "local")
        self.assertTrue(Path(onlist["url"]).is_absolute())

    def test_accepts_declared_md5_for_decompressed_onlist_content(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            content = b"ACGTACGT\n"
            source = root / "barcodes.txt.gz"
            source.write_bytes(gzip.compress(content, mtime=0))
            content_md5 = hashlib.md5(content, usedforsecurity=False).hexdigest()
            spec = {
                "library_spec": [
                    {
                        "region_id": "barcode",
                        "regions": [],
                        "onlist": {
                            "file_id": "barcodes",
                            "filename": source.name,
                            "urltype": "local",
                            "url": source.name,
                            "md5": content_md5,
                        },
                    }
                ]
            }

            resources = MODULE.bundle_onlists(
                spec,
                source_spec_path=root / "spec.yaml",
                output_root=root / "output",
            )

        self.assertEqual(resources[0]["md5_scope"], "decompressed_content")
        self.assertEqual(resources[0]["observed_content_md5"], content_md5)

    def test_materializes_declared_errors_at_exact_fractions(self) -> None:
        clean = records(10_000)
        spec = parse_spec()
        for region_id in MODULE.FIXED_REGION_IDS:
            region = MODULE.perturb.find_region(spec, region_id)
            region["sequence"] = MODULE.perturb.reverse_complement(region["sequence"])
        MODULE.perturb.recompute_joined_regions(spec)
        conditions = MODULE.materialize_conditions(
            spec=spec,
            records=clean,
            onlist_entries={"ACGTACGT"},
        )
        indexed = {value["condition_id"]: value for value in conditions}

        self.assertEqual(len(conditions), 37)
        self.assertEqual(indexed["truncate_0p01pct"]["records_changed"], 1)
        self.assertEqual(indexed["truncate_0p1pct"]["records_changed"], 10)
        self.assertEqual(indexed["truncate_1pct"]["records_changed"], 100)
        self.assertEqual(indexed["truncate_10pct"]["records_changed"], 1_000)
        self.assertEqual(indexed["linker_1_substitution_1pct"]["records_changed"], 100)
        self.assertEqual(indexed["barcode_3_offlist_10pct"]["records_changed"], 1_000)
        self.assertEqual(indexed["boundary_insertion_10pct"]["records_changed"], 1_000)
        self.assertEqual(indexed["boundary_insertion_20pct"]["records_changed"], 2_000)
        self.assertEqual(
            indexed["boundary_insertion_2nt_10pct"]["records_changed"], 1_000
        )
        self.assertEqual(
            indexed["boundary_insertion_2nt_20pct"]["records_changed"], 2_000
        )
        self.assertEqual(indexed["prefix_insertion_10pct"]["records_changed"], 1_000)
        self.assertEqual(indexed["prefix_insertion_20pct"]["records_changed"], 2_000)
        self.assertEqual(
            indexed["prefix_insertion_2nt_10pct"]["records_changed"], 1_000
        )
        self.assertEqual(
            indexed["prefix_insertion_2nt_20pct"]["records_changed"], 2_000
        )

        truncated = indexed["truncate_1pct"]["records"]
        self.assertEqual(sum(len(value[1].strip()) == 78 for value in truncated), 100)
        offlist = indexed["barcode_3_offlist_10pct"]["records"]
        self.assertEqual(
            sum(value[1].strip()[10:18] != b"ACGTACGT" for value in offlist), 1_000
        )
        fixed = indexed["linker_1_substitution_10pct"]["records"]
        expected_linker = b"ATCCACGTGCTTGAGACTGTGG"
        self.assertEqual(
            sum(value[1].strip()[56:78] != expected_linker for value in fixed), 1_000
        )
        self.assertEqual(
            indexed["linker_1_substitution_10pct"]["mutation"]["target"]["details"][
                "target_position"
            ],
            67,
        )
        inserted = indexed["boundary_insertion_10pct"]["records"]
        original_sequence = clean[0][1].strip()
        changed_sequences = [
            value[1].strip()
            for value in inserted
            if value[1].strip() != original_sequence
        ]
        self.assertEqual(len(changed_sequences), 1_000)
        self.assertTrue(
            all(len(value) == len(original_sequence) for value in changed_sequences)
        )
        self.assertTrue(
            all(value[:18] == original_sequence[:18] for value in changed_sequences)
        )
        self.assertTrue(
            all(value[19:49] == original_sequence[18:48] for value in changed_sequences)
        )
        inserted_two = indexed["boundary_insertion_2nt_10pct"]["records"]
        changed_two_sequences = [
            value[1].strip()
            for value in inserted_two
            if value[1].strip() != original_sequence
        ]
        self.assertEqual(len(changed_two_sequences), 1_000)
        self.assertTrue(
            all(len(value) == len(original_sequence) for value in changed_two_sequences)
        )
        self.assertTrue(
            all(value[:18] == original_sequence[:18] for value in changed_two_sequences)
        )
        self.assertTrue(
            all(
                value[20:50] == original_sequence[18:48]
                for value in changed_two_sequences
            )
        )
        self.assertEqual(
            indexed["boundary_insertion_2nt_10pct"]["mutation"]["target"]["details"][
                "inserted_bases"
            ],
            2,
        )
        prefixed = indexed["prefix_insertion_10pct"]["records"]
        changed_prefixed = [
            value[1].strip()
            for value in prefixed
            if value[1].strip() != original_sequence
        ]
        self.assertEqual(len(changed_prefixed), 1_000)
        self.assertTrue(all(value[0:1] == b"A" for value in changed_prefixed))
        self.assertTrue(
            all(value[1:11] == original_sequence[0:10] for value in changed_prefixed)
        )
        prefixed_two = indexed["prefix_insertion_2nt_10pct"]["records"]
        changed_prefixed_two = [
            value[1].strip()
            for value in prefixed_two
            if value[1].strip() != original_sequence
        ]
        self.assertEqual(len(changed_prefixed_two), 1_000)
        self.assertTrue(all(value[0:2] == b"AA" for value in changed_prefixed_two))
        self.assertTrue(
            all(
                value[2:12] == original_sequence[0:10] for value in changed_prefixed_two
            )
        )
        prefix_details = indexed["prefix_insertion_2nt_10pct"]["mutation"]["target"][
            "details"
        ]
        self.assertEqual(prefix_details["insertion_site"], "prefix")
        self.assertEqual(prefix_details["target_position"], 0)
        self.assertEqual(prefix_details["inserted_sequence"], "AA")
        self.assertEqual(
            indexed["prefix_insertion_2nt_10pct"]["targets"][0],
            MODULE.metric_target("random", "umi", "sequence_entropy_fraction"),
        )
        self.assertEqual(
            indexed["prefix_insertion_10pct"]["mutation"][
                "selected_record_ids_sha256"
            ],
            indexed["boundary_insertion_10pct"]["mutation"][
                "selected_record_ids_sha256"
            ],
        )
        self.assertEqual(
            indexed["prefix_insertion_2nt_10pct"]["mutation"][
                "selected_record_ids_sha256"
            ],
            indexed["boundary_insertion_2nt_10pct"]["mutation"][
                "selected_record_ids_sha256"
            ],
        )

        shifted = indexed["boundary_shift_1bp"]["spec"]
        self.assertEqual(MODULE.perturb.find_region(shifted, "linker-2")["max_len"], 29)
        self.assertEqual(MODULE.perturb.find_region(shifted, "barcode-3")["max_len"], 9)
        shifted = indexed["boundary_shift_4bp"]["spec"]
        self.assertEqual(MODULE.perturb.find_region(shifted, "linker-2")["max_len"], 26)
        self.assertEqual(
            MODULE.perturb.find_region(shifted, "barcode-3")["max_len"], 12
        )
        quality = indexed["quality_phred10"]["records"]
        self.assertEqual([value[1] for value in clean], [value[1] for value in quality])
        self.assertNotEqual(
            [value[3] for value in clean], [value[3] for value in quality]
        )
        self.assertEqual(
            indexed["quality_phred10"]["targets"],
            [
                MODULE.metric_target("quality", region_id, "low_quality_base_fraction")
                for region_id in MODULE.READ_SPANS
            ],
        )
        profile = indexed["quality_by_region"]["records"][0][3].strip()
        for region_id, (start, stop) in MODULE.READ_SPANS.items():
            self.assertEqual(
                profile[start:stop],
                bytes([MODULE.REGION_QUALITY_PHRED[region_id] + 33]) * (stop - start),
            )

    def test_fraction_labels_preserve_subpercent_severity(self) -> None:
        self.assertEqual(MODULE.fraction_label(0.0001), "0p01pct")
        self.assertEqual(MODULE.fraction_label(0.001), "0p1pct")
        self.assertEqual(MODULE.fraction_label(0.01), "1pct")

    def test_corrects_parse_negative_strand_resources_without_mutating_source(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            first = root / "first.txt"
            shared = root / "shared.txt"
            first.write_text("AACCGGTT\n", encoding="ascii")
            shared.write_text("AAAACCCC\n", encoding="ascii")
            spec = parse_spec()
            for region_id, file_id, source in (
                ("barcode-1", "first", first),
                ("barcode-2", "shared", shared),
                ("barcode-3", "shared", shared),
            ):
                MODULE.perturb.find_region(spec, region_id)["onlist"] = {
                    "file_id": file_id,
                    "filename": source.name,
                    "filetype": "txt",
                    "filesize": source.stat().st_size,
                    "url": str(source),
                    "urltype": "local",
                    "md5": MODULE.perturb.md5_file(source),
                }
            source_spec = copy.deepcopy(spec)

            corrected, correction = MODULE.correct_parse_orientation(
                spec, output_root=root / "output"
            )

            self.assertEqual(spec, source_spec)
            linker = MODULE.perturb.find_region(corrected, "linker-1")
            self.assertEqual(
                linker["sequence"],
                MODULE.perturb.reverse_complement("ATCCACGTGCTTGAGACTGTGG"),
            )
            barcode = MODULE.perturb.find_region(corrected, "barcode-2")
            corrected_entries = MODULE.perturb.read_onlist_entries(
                barcode["onlist"]["url"], 8
            )
            self.assertEqual(corrected_entries, {"GGGGTTTT"})
            self.assertEqual(
                correction["correction_id"],
                "parse_negative_strand_library_orientation_v1",
            )
            self.assertEqual(len(correction["fixed_regions"]), 2)
            self.assertEqual(len(correction["onlists"]), 2)

    def test_metric_and_assessment_signatures_ignore_input_path_only(self) -> None:
        first = report_with_metric(0.8, "/first.fastq.gz")
        second = report_with_metric(0.8, "/second.fastq.gz")
        changed = report_with_metric(0.7, "/second.fastq.gz")

        self.assertEqual(
            MODULE.metric_signature(first), MODULE.metric_signature(second)
        )
        self.assertEqual(
            MODULE.assessment_signature(first), MODULE.assessment_signature(second)
        )
        self.assertNotEqual(
            MODULE.metric_signature(first), MODULE.metric_signature(changed)
        )
        value, result = MODULE.metric_value(
            first,
            check="fixed",
            region_id="linker-1",
            metric_name="exact_match_fraction",
        )
        self.assertEqual(value, 0.8)
        self.assertEqual(result["regions"], ["linker-1"])


if __name__ == "__main__":
    unittest.main()
