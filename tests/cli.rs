use flate2::write::GzEncoder;
use flate2::Compression;
use serde_json::Value;
use std::fs;
use std::io::Write;
use std::path::Path;
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{SystemTime, UNIX_EPOCH};

static TEMP_PATH_COUNTER: AtomicU64 = AtomicU64::new(0);

// The same asymmetric four-base sequence is tested as a fixed motif and a
// one-entry barcode list. N flanks prevent accidental matches in these fixtures.
fn localization_report(command: &str, strand: &str, motif: &str, reads: &[&str]) -> Value {
    let root = std::path::PathBuf::from(temp_path("localization"));
    fs::create_dir_all(&root).unwrap();
    let onlist = root.join("barcodes.txt");
    fs::write(&onlist, format!("{motif}\n")).unwrap();
    let leaf = |id: &str, kind: &str, sequence: &str| {
        let role = match (id.ends_with("primer"), kind) {
            (true, _) => "RGN:technical:primer",
            (_, "fixed") => "RGN:technical:linker",
            (_, "onlist") => "RGN:partition:cell",
            _ => "RGN:unknown:unclassified",
        };
        serde_json::json!({
            "region_id": id, "region_type": [role],
            "name": id, "sequence_type": kind, "sequence": sequence,
            "min_len": sequence.len(), "max_len": sequence.len(), "regions": []
        })
    };
    let mut barcode = leaf("barcode", "onlist", "NNNN");
    barcode["onlist"] = serde_json::json!({
        "file_id": "barcodes.txt", "filename": "barcodes.txt", "filetype": "txt",
        "filesize": 0, "url": onlist, "urltype": "local", "md5": "0".repeat(32)
    });
    let spec = serde_json::json!({
        "seqspec_version": "0.5.0", "assay_id": "localization", "name": "Localization",
        "doi": "", "date": "04 September 2026", "description": "Exact-hit localization fixture",
        "modalities": ["rna"], "lib_struct": "",
        "sequence_kit": "Custom", "sequence_protocol": "Custom", "library_kit": "Custom", "library_protocol": "Custom",
        "sequence_spec": [{
            "read_id": "read", "name": "read", "modality": "rna", "strand": strand,
            "primer_id": if strand == "pos" { "left_primer" } else { "right_primer" },
            "min_len": 12, "max_len": 12,
            "files": [{"file_id": "reads.fastq", "filename": "reads.fastq", "filetype": "fastq",
                "filesize": 0, "url": "reads.fastq", "urltype": "local", "md5": "0".repeat(32)}]
        }],
        "library_spec": [{
            "region_id": "rna", "region_type": ["RGN:unknown:unclassified"], "name": "rna",
            "sequence_type": "joined", "sequence": format!("GGGGXX{motif}NNNNXXCCCC"), "min_len": 20, "max_len": 20,
            "regions": [leaf("left_primer", "fixed", "GGGG"), leaf("left_flank", "random", "XX"),
                leaf("target", "fixed", motif), barcode, leaf("right_flank", "random", "XX"),
                leaf("right_primer", "fixed", "CCCC")]
        }]
    });
    let spec_path = root.join("spec.json");
    fs::write(&spec_path, serde_json::to_vec(&spec).unwrap()).unwrap();
    let fastq = root.join("reads.fastq");
    let content = reads
        .iter()
        .enumerate()
        .map(|(index, sequence)| {
            format!(
                "@read{index}\n{sequence}\n+\n{}\n",
                "I".repeat(sequence.len())
            )
        })
        .collect::<String>();
    fs::write(&fastq, content).unwrap();
    let result = parse_json(&[
        command,
        "-s",
        spec_path.to_str().unwrap(),
        "-m",
        "rna",
        "-n",
        "0",
        "--format",
        "json",
        fastq.to_str().unwrap(),
    ]);
    fs::remove_dir_all(root).unwrap();
    result
}

fn localization_offsets(result: &Value, metric: &str) -> std::collections::BTreeMap<String, u64> {
    metric_value(result, "observed", metric)
        .as_array()
        .unwrap()
        .iter()
        .map(|item| {
            (
                item["key"].as_str().unwrap().to_owned(),
                item["value"].as_u64().unwrap(),
            )
        })
        .collect()
}

#[test]
fn test_localization_reports_both_orientations_in_original_fastq_coordinates() {
    // AAGC -> GCTT. A whole-read RC moves each motif as well as changing its bases.
    for (strand, read, fixed_offset, barcode_offset) in [
        ("pos", "NNGCTTGCTTNN", 4, -4),
        ("neg", "NNAAGCAAGCNN", -4, 4),
    ] {
        for command in ["fixed", "onlist", "check"] {
            let report = localization_report(command, strand, "AAGC", &[read]);
            for (check, region, offset) in [
                ("fixed", "target", fixed_offset),
                ("onlist", "barcode", barcode_offset),
            ] {
                if command != "check" && command != check {
                    continue;
                }
                let result = find_result(&report, |r| {
                    r["check"] == check && r["regions"][0] == region
                });
                let observed = |name| metric_value(result, "observed", name);
                // Both locations match the same list/motif, so nearest is actually
                // at zero; the all-hit histogram preserves the reflected location.
                let opposite = localization_offsets(result, "reverse_complement_offset_histogram");
                assert_eq!(opposite["+0"], 1);
                assert_eq!(opposite[&format!("{offset:+}")], 1);
                assert_eq!(
                    localization_offsets(result, "reverse_complement_read_offset_histogram")["+0"],
                    1
                );
                assert_eq!(observed("reverse_complement_multi_hit_count"), 1);
                assert_eq!(observed("orientation_match_counts")[1]["count"], 1);
                assert_eq!(observed("absent_count"), 1);
            }
        }
    }
}

#[test]
fn test_localization_distinguishes_shift_local_flip_no_hit_and_multiple_hits() {
    let reads = [
        "NNNAAGCNNNNN", // +1
        "NAAGCNNNNNNN", // -1
        "NNGCTTNNNNNN", // local reverse complement, zero offset
        "NNNNNNNNNNNN", // neither
        "AAGCAAGCNNNN", // equal distance: earlier wins
        "NNAA",         // truncated motif, not an exact hit
        "NNAAGCGCTTNN", // both orientations at different positions
    ];
    let report = localization_report("check", "pos", "AAGC", &reads);
    let fixed = find_result(&report, |r| {
        r["check"] == "fixed" && r["regions"][0] == "target"
    });
    let observed = |name| metric_value(fixed, "observed", name);
    assert_eq!(
        observed("read_offset_histogram"),
        &serde_json::json!([{"key": "-2", "value": 1}, {"key": "-1", "value": 1}, {"key": "+0", "value": 1}, {"key": "+1", "value": 1}])
    );
    assert_eq!(
        observed("reverse_complement_read_offset_histogram"),
        &serde_json::json!([{"key": "+0", "value": 1}, {"key": "+4", "value": 1}])
    );
    assert_eq!(observed("multi_hit_count"), 1);
    assert_eq!(observed("short_read_count"), 1);
    let counts = observed("orientation_match_counts")
        .as_array()
        .unwrap()
        .iter()
        .map(|item| item["count"].as_u64().unwrap())
        .collect::<Vec<_>>();
    assert_eq!(counts, vec![3, 1, 1, 2]);
}

#[test]
fn test_palindromic_fixed_and_onlist_hits_are_not_assigned_one_orientation() {
    for strand in ["pos", "neg"] {
        let report = localization_report("check", strand, "ATAT", &["NNATATATATNN"]);
        for (check, region) in [("fixed", "target"), ("onlist", "barcode")] {
            let result = find_result(&report, |r| {
                r["check"] == check && r["regions"][0] == region
            });
            assert_eq!(
                metric_value(result, "observed", "orientation_match_counts")[2]["count"],
                1
            );
            assert_eq!(
                metric_value(result, "observed", "read_offset_histogram"),
                metric_value(
                    result,
                    "observed",
                    "reverse_complement_read_offset_histogram"
                )
            );
        }
    }
}

#[test]
fn test_localization_maps_single_reverse_hits_back_from_both_read_strands() {
    for (strand, read, fixed_offset, barcode_offset) in [
        ("pos", "NNNNNNGCTTNN", 4, 0),
        ("pos", "NNGCTTNNNNNN", 0, -4),
        ("neg", "NNNNNNAAGCNN", 0, 4),
        ("neg", "NNAAGCNNNNNN", -4, 0),
    ] {
        let report = localization_report("check", strand, "AAGC", &[read]);
        for (check, region, offset) in [
            ("fixed", "target", fixed_offset),
            ("onlist", "barcode", barcode_offset),
        ] {
            let result = find_result(&report, |r| {
                r["check"] == check && r["regions"][0] == region
            });
            assert_eq!(
                localization_offsets(result, "reverse_complement_read_offset_histogram"),
                std::collections::BTreeMap::from([(format!("{offset:+}"), 1)])
            );
            assert_eq!(
                metric_value(result, "observed", "reverse_complement_multi_hit_count"),
                0
            );
        }
    }
}

fn manifest_dir() -> &'static str {
    env!("CARGO_MANIFEST_DIR")
}

fn run_success(args: &[&str]) -> String {
    let output = Command::new(env!("CARGO_BIN_EXE_seqcheck"))
        .current_dir(manifest_dir())
        .args(args)
        .output()
        .unwrap();

    assert!(
        output.status.success(),
        "command failed\nstdout:\n{}\nstderr:\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr),
    );

    String::from_utf8(output.stdout).unwrap()
}

fn run_failure(args: &[&str]) -> String {
    let output = Command::new(env!("CARGO_BIN_EXE_seqcheck"))
        .current_dir(manifest_dir())
        .args(args)
        .output()
        .unwrap();

    assert!(
        !output.status.success(),
        "command unexpectedly succeeded\nstdout:\n{}\nstderr:\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr),
    );

    String::from_utf8(output.stderr).unwrap()
}

fn parse_json(args: &[&str]) -> Value {
    serde_json::from_str(&run_success(args)).unwrap()
}

fn find_result<F>(report: &Value, predicate: F) -> &Value
where
    F: Fn(&Value) -> bool,
{
    report["results"]
        .as_array()
        .unwrap()
        .iter()
        .find(|result| predicate(result))
        .unwrap()
}

fn find_metric<'a>(result: &'a Value, section: &str, name: &str) -> &'a Value {
    result[section]
        .as_array()
        .unwrap()
        .iter()
        .find(|item| item["name"] == name)
        .unwrap()
}

fn metric_value<'a>(result: &'a Value, section: &str, name: &str) -> &'a Value {
    &find_metric(result, section, name)["data"]["value"]
}

fn has_assessment(result: &Value, code: &str) -> bool {
    result["assessment"]
        .as_array()
        .unwrap_or(&Vec::new())
        .iter()
        .any(|assessment| assessment["code"] == code)
}

fn temp_path(extension: &str) -> String {
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let counter = TEMP_PATH_COUNTER.fetch_add(1, Ordering::Relaxed);
    std::env::temp_dir()
        .join(format!(
            "seqcheck-cli-{}-{}-{}.{}",
            std::process::id(),
            nanos,
            counter,
            extension
        ))
        .display()
        .to_string()
}

#[test]
fn test_length_json_uses_atomic_schema() {
    let parsed = parse_json(&[
        "length",
        "--format",
        "json",
        "-s",
        "tests/fixtures/synthetic/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/synthetic/fastqs/synthetic_R1.fastq",
    ]);

    assert_eq!(parsed["report_schema_version"], "0.1.0");
    assert_eq!(parsed["meta"]["command"], "length");
    assert_eq!(parsed["meta"]["modality"], "rna");

    let input_check = find_result(&parsed, |result| result["check"] == "input_check");
    assert_eq!(input_check["files"][0], "synthetic_R1.fastq");
    assert!(has_assessment(input_check, "all_expected_files_matched"));

    let length = find_result(&parsed, |result| {
        result["check"] == "length"
            && result["files"] == serde_json::json!(["synthetic_R1.fastq"])
            && result["regions"].as_array().unwrap().is_empty()
    });
    assert_eq!(metric_value(length, "expected", "expected_min_len"), 12);
    assert_eq!(metric_value(length, "expected", "expected_max_len"), 12);
    assert_eq!(metric_value(length, "observed", "sampled_count"), 5);
    assert_eq!(metric_value(length, "observed", "observed_min_len"), 2);
    assert_eq!(metric_value(length, "observed", "observed_max_len"), 12);
    assert_eq!(metric_value(length, "observed", "out_of_range_count"), 1);
    assert_eq!(
        metric_value(length, "observed", "out_of_range_fraction"),
        0.2
    );
    assert!(has_assessment(length, "length_out_of_range"));
}

#[test]
fn test_check_json_aggregates_core_checks() {
    let parsed = parse_json(&[
        "check",
        "--format",
        "json",
        "-s",
        "tests/fixtures/synthetic/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/synthetic/fastqs/synthetic_R1.fastq",
    ]);

    assert_eq!(parsed["report_schema_version"], "0.1.0");
    assert_eq!(parsed["meta"]["command"], "check");
    assert_eq!(parsed["results"][0]["check"], "input_check");

    let checks = parsed["results"]
        .as_array()
        .unwrap()
        .iter()
        .map(|result| result["check"].as_str().unwrap())
        .collect::<Vec<_>>();

    assert!(checks.contains(&"input_check"));
    assert!(checks.contains(&"length"));
    assert!(checks.contains(&"coverage"));
    assert!(checks.contains(&"quality"));
    assert!(checks.contains(&"composition"));
    assert!(checks.contains(&"overlap"));
    assert!(checks.contains(&"primer"));
    assert!(checks.contains(&"fixed"));
    assert!(checks.contains(&"onlist"));
    assert!(checks.contains(&"random"));
    assert!(!checks.contains(&"cut"));
    assert!(!checks.contains(&"hist"));
}

#[test]
fn test_sequence_checks_accept_lowercase_fastq_bases() {
    let root = Path::new(&temp_path("dir")).with_extension("");
    fs::create_dir_all(&root).unwrap();
    let fastq = root.join("synthetic_R1.fastq");
    let source = fs::read_to_string("tests/fixtures/synthetic/fastqs/synthetic_R1.fastq")
        .unwrap()
        .to_ascii_lowercase();
    fs::write(&fastq, source).unwrap();

    let parsed = parse_json(&[
        "check",
        "--format",
        "json",
        "-s",
        "tests/fixtures/synthetic/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        fastq.to_str().unwrap(),
    ]);

    let linker = find_result(&parsed, |result| {
        result["check"] == "fixed" && result["regions"] == serde_json::json!(["linker"])
    });
    let barcode = find_result(&parsed, |result| {
        result["check"] == "onlist" && result["regions"] == serde_json::json!(["barcode"])
    });
    let primer = find_result(&parsed, |result| result["check"] == "primer");

    assert_eq!(metric_value(linker, "observed", "exact_match_count"), 3);
    assert_eq!(metric_value(barcode, "observed", "exact_onlist_count"), 3);
    assert_eq!(metric_value(primer, "observed", "absent_count"), 5);

    fs::remove_dir_all(root).unwrap();
}

#[test]
fn test_check_json_does_not_pass_without_reads() {
    let root = Path::new(&temp_path("dir")).with_extension("");
    fs::create_dir_all(&root).unwrap();
    let fastq = root.join("synthetic_R1.fastq");
    fs::write(&fastq, b"").unwrap();

    let parsed = parse_json(&[
        "check",
        "--format",
        "json",
        "-s",
        "tests/fixtures/synthetic/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        fastq.to_str().unwrap(),
    ]);

    let evidence_checks = [
        "length", "coverage", "quality", "primer", "fixed", "onlist", "random",
    ];
    let results = parsed["results"].as_array().unwrap();
    for check in evidence_checks {
        let matching = results
            .iter()
            .filter(|result| {
                result["check"] == check
                    && result["files"] == serde_json::json!(["synthetic_R1.fastq"])
            })
            .collect::<Vec<_>>();
        assert!(!matching.is_empty(), "missing {check} result");
        for result in matching {
            assert!(has_assessment(result, "no_reads_observed"), "{check}");
            assert!(
                !result["assessment"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .any(|assessment| assessment["type"] == "pass"),
                "{check} passed without reads"
            );
        }
    }

    let length = find_result(&parsed, |result| result["check"] == "length");
    assert!(metric_value(length, "observed", "observed_min_len").is_null());
    assert!(metric_value(length, "observed", "observed_max_len").is_null());
    assert!(metric_value(length, "observed", "out_of_range_fraction").is_null());

    let onlist = find_result(&parsed, |result| result["check"] == "onlist");
    assert!(metric_value(onlist, "observed", "exact_onlist_fraction").is_null());

    let random = find_result(&parsed, |result| result["check"] == "random");
    assert!(metric_value(random, "observed", "sequence_entropy_bits").is_null());
    assert!(metric_value(random, "observed", "sequence_entropy_fraction").is_null());
    assert!(metric_value(random, "observed", "uniform_expected_entropy_bits").is_null());
    assert!(metric_value(random, "observed", "sequence_entropy_uniform_ratio").is_null());

    fs::remove_dir_all(root).unwrap();
}

#[test]
fn test_check_json_reports_uncovered_regions() {
    let root = Path::new(&temp_path("dir")).with_extension("");
    fs::create_dir_all(&root).unwrap();
    let fastq = root.join("synthetic_R1.fastq");
    fs::write(&fastq, b"@short\nAC\n+\nFF\n").unwrap();

    let parsed = parse_json(&[
        "check",
        "--format",
        "json",
        "-s",
        "tests/fixtures/synthetic/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        fastq.to_str().unwrap(),
    ]);

    for check in ["coverage", "quality", "fixed", "onlist", "random"] {
        assert!(
            parsed["results"].as_array().unwrap().iter().any(|result| {
                result["check"] == check && has_assessment(result, "region_not_covered")
            }),
            "missing uncovered-region assessment for {check}"
        );
    }

    fs::remove_dir_all(root).unwrap();
}

#[test]
fn test_check_json_resolves_sampled_gzip_suffix() {
    let root = Path::new(&temp_path("dir")).with_extension("");
    fs::create_dir_all(&root).unwrap();
    let fastq = root.join("synthetic_R1.fastq.gz");
    let source = fs::read("tests/fixtures/synthetic/fastqs/synthetic_R1.fastq").unwrap();
    let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
    encoder.write_all(&source).unwrap();
    fs::write(&fastq, encoder.finish().unwrap()).unwrap();

    let parsed = parse_json(&[
        "check",
        "--format",
        "json",
        "-s",
        "tests/fixtures/synthetic/spec_0_5.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        fastq.to_str().unwrap(),
    ]);
    let input_check = find_result(&parsed, |result| result["check"] == "input_check");
    assert!(has_assessment(input_check, "all_expected_files_matched"));
    assert_eq!(
        metric_value(input_check, "observed", "matched_inputs")[0]["matched_by"],
        "normalized_fastq_name"
    );

    fs::remove_dir_all(root).unwrap();
}

#[test]
fn test_check_json_accepts_ontology_region_type_lists() {
    let parsed = parse_json(&[
        "check",
        "--format",
        "json",
        "-s",
        "tests/fixtures/synthetic/spec_0_5.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/synthetic/fastqs/synthetic_R1.fastq",
    ]);

    let barcode = find_result(&parsed, |result| {
        result["check"] == "coverage" && result["regions"] == serde_json::json!(["barcode"])
    });
    assert_eq!(
        metric_value(barcode, "expected", "expected_region")[0]["region_type"],
        serde_json::json!(["RGN:partition:cell"])
    );

    let primer = find_result(&parsed, |result| {
        result["check"] == "primer" && result["regions"] == serde_json::json!(["primer"])
    });
    assert_eq!(
        metric_value(primer, "expected", "primer_region_type"),
        &serde_json::json!(["RGN:technical:primer"])
    );

    let onlist = find_result(&parsed, |result| {
        result["check"] == "onlist" && result["regions"] == serde_json::json!(["barcode"])
    });
    assert_eq!(metric_value(onlist, "observed", "covered_count"), 4);
}

#[test]
fn test_check_legacy_and_ontology_specs_have_result_parity() {
    let fastq = "tests/fixtures/synthetic/fastqs/synthetic_R1.fastq";
    let legacy = parse_json(&[
        "check",
        "--format",
        "json",
        "-s",
        "tests/fixtures/synthetic/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        fastq,
    ]);
    let ontology = parse_json(&[
        "check",
        "--format",
        "json",
        "-s",
        "tests/fixtures/synthetic/spec_0_5.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        fastq,
    ]);

    assert_eq!(legacy["results"], ontology["results"]);
}

#[test]
fn test_fixed_text_synthetic_golden() {
    let observed = run_success(&[
        "fixed",
        "-s",
        "tests/fixtures/synthetic/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/synthetic/fastqs/synthetic_R1.fastq",
    ]);

    let expected = r#"seqcheck fixed
spec: tests/fixtures/synthetic/spec.yaml
modality: rna
requested_reads: 0

check: input_check
files: synthetic_R1.fastq
reads: synthetic_R1
regions: (none)
assessment:
  - [pass] all_expected_files_matched: All expected modality files were supplied and matched uniquely.
expected:
  - expected_file_mappings:
    - file_id=synthetic_R1.fastq filename=synthetic_R1.fastq read_id=synthetic_R1 url_basename=synthetic_R1.fastq
observed:
  - supplied_input_paths:
    - input_path=tests/fixtures/synthetic/fastqs/synthetic_R1.fastq
  - matched_inputs:
    - file_id=synthetic_R1.fastq input_path=tests/fixtures/synthetic/fastqs/synthetic_R1.fastq matched_by=file_id read_id=synthetic_R1
  - missing_expected_file_ids:
    (none)

check: fixed
files: synthetic_R1.fastq
reads: synthetic_R1
regions: linker
assessment:
  - [interpretation] fixed_exact_match_partial: Some covered reads exactly match fixed region 'linker' in the expected 'forward' orientation.
expected:
  - expected_sequence: TT bases
  - expected_coordinates:
    - name=Linker region_type=["RGN:technical:linker"] start=4 stop=6
  - primary_orientation: forward
observed:
  - sampled_count: 5 count
  - covered_count: 4 count
  - covered_fraction: 0.8 fraction
  - short_read_count: 1 count
  - exact_match_count: 3 count
  - exact_match_fraction: 0.75 fraction
  - orientation_counts:
    - count=3 orientation=forward
    - count=3 orientation=reverse
    - count=0 orientation=complement
    - count=0 orientation=reverse_complement
  - offset_histogram:
    -1 1 count
    +0 3 count
    +2 1 count
  - read_offset_histogram:
    +0 3 count
    +2 1 count
  - aligned_fraction: 0.6 fraction
  - displaced_count: 1 count
  - displaced_fraction: 0.2 fraction
  - absent_count: 1 count
  - absent_fraction: 0.2 fraction
  - multi_hit_count: 1 count
  - top_nonmatching_sequences:
    - count=1 sequence=AC
  - orientation_match_counts:
    - count=2 orientation=expected_only
    - count=0 orientation=reverse_complement_only
    - count=2 orientation=both
    - count=1 orientation=neither
  - reverse_complement_offset_histogram:
    +2 2 count
  - reverse_complement_read_offset_histogram:
    +2 2 count
  - reverse_complement_multi_hit_count: 0 count
"#;

    let expected = expected.replace(
        "spec: tests/fixtures/synthetic/spec.yaml",
        &format!(
            "spec: {}/tests/fixtures/synthetic/spec.yaml",
            env!("CARGO_MANIFEST_DIR")
        ),
    );
    assert_eq!(observed, expected);
}

#[test]
fn test_onlist_json_synthetic_reports_offlist_sequences() {
    let parsed = parse_json(&[
        "onlist",
        "--format",
        "json",
        "-s",
        "tests/fixtures/synthetic/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/synthetic/fastqs/synthetic_R1.fastq",
    ]);

    let onlist = find_result(&parsed, |result| {
        result["check"] == "onlist" && result["regions"] == serde_json::json!(["barcode"])
    });
    assert_eq!(
        metric_value(onlist, "expected", "onlist_source"),
        "tests/fixtures/synthetic/onlists/synthetic_barcodes.txt"
    );
    assert_eq!(metric_value(onlist, "observed", "covered_count"), 4);
    assert_eq!(metric_value(onlist, "observed", "short_read_count"), 1);
    assert_eq!(metric_value(onlist, "observed", "exact_onlist_count"), 3);
    assert_eq!(metric_value(onlist, "observed", "offlist_count"), 1);
    let offsets = metric_value(onlist, "observed", "offset_histogram")
        .as_array()
        .unwrap();
    assert_eq!(offsets.len(), 1);
    assert_eq!(offsets[0]["key"], "+0");
    assert_eq!(offsets[0]["value"], 3);
    let read_offsets = metric_value(onlist, "observed", "read_offset_histogram")
        .as_array()
        .unwrap();
    assert_eq!(read_offsets.len(), 1);
    assert_eq!(read_offsets[0]["key"], "+0");
    assert_eq!(read_offsets[0]["value"], 3);
    assert_eq!(metric_value(onlist, "observed", "aligned_fraction"), 0.6);
    assert_eq!(metric_value(onlist, "observed", "displaced_count"), 0);
    assert_eq!(metric_value(onlist, "observed", "displaced_fraction"), 0.0);
    assert_eq!(metric_value(onlist, "observed", "absent_count"), 2);
    assert_eq!(metric_value(onlist, "observed", "absent_fraction"), 0.4);
    assert_eq!(metric_value(onlist, "observed", "multi_hit_count"), 0);
    assert_eq!(metric_value(onlist, "observed", "multi_hit_fraction"), 0.0);
    assert!(has_assessment(onlist, "offlist_sequences_detected"));
}

#[test]
fn test_onlist_json_matches_projected_prefixes_of_partial_region() {
    let parsed = parse_json(&[
        "onlist",
        "--format",
        "json",
        "-s",
        "tests/fixtures/partial_onlist/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/partial_onlist/fastqs/partial.fastq",
    ]);
    let barcode = find_result(&parsed, |result| {
        result["check"] == "onlist" && result["regions"] == serde_json::json!(["barcode"])
    });

    assert_eq!(metric_value(barcode, "observed", "onlist_entry_count"), 3);
    assert_eq!(
        metric_value(barcode, "observed", "projected_onlist_entry_count"),
        2
    );
    assert_eq!(metric_value(barcode, "observed", "exact_onlist_count"), 3);
    // A can be AA or AC, T identifies TG, and G is offlist.
    assert_eq!(metric_value(barcode, "observed", "unique_onlist_count"), 1);
    assert_eq!(
        metric_value(barcode, "observed", "ambiguous_onlist_count"),
        2
    );
    assert_eq!(
        metric_value(barcode, "observed", "ambiguous_onlist_entry_count"),
        2
    );
    assert!(has_assessment(barcode, "ambiguous_onlist_projection"));
    assert_eq!(metric_value(barcode, "observed", "offlist_count"), 1);
    assert_eq!(
        metric_value(barcode, "observed", "exact_onlist_fraction"),
        0.75
    );
    assert!(has_assessment(barcode, "offlist_sequences_detected"));
}

#[test]
fn test_onlist_json_reverse_complements_partial_negative_region() {
    let parsed = parse_json(&[
        "onlist",
        "--format",
        "json",
        "-s",
        "tests/fixtures/neg_onlist/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/neg_onlist/fastqs/neg.fastq",
    ]);
    let barcode = find_result(&parsed, |result| {
        result["check"] == "onlist" && result["regions"] == serde_json::json!(["barcode"])
    });

    assert_eq!(
        metric_value(barcode, "expected", "expected_region")[0]["start"],
        2
    );
    assert_eq!(
        metric_value(barcode, "expected", "expected_region")[0]["stop"],
        3
    );
    assert_eq!(metric_value(barcode, "observed", "onlist_entry_count"), 2);
    assert_eq!(
        metric_value(barcode, "observed", "projected_onlist_entry_count"),
        2
    );
    assert_eq!(metric_value(barcode, "observed", "exact_onlist_count"), 2);
    assert_eq!(metric_value(barcode, "observed", "unique_onlist_count"), 2);
    assert_eq!(
        metric_value(barcode, "observed", "ambiguous_onlist_count"),
        0
    );
    assert!(has_assessment(barcode, "unique_onlist_projection"));
    assert_eq!(metric_value(barcode, "observed", "offlist_count"), 0);
    assert!(has_assessment(barcode, "all_sequences_onlist"));
}

#[test]
fn test_cut_and_hist_json_report_atomic_results() {
    let cut = parse_json(&[
        "cut",
        "--format",
        "json",
        "-s",
        "tests/fixtures/synthetic/spec.yaml",
        "-m",
        "rna",
        "-r",
        "barcode",
        "-n",
        "0",
        "tests/fixtures/synthetic/fastqs/synthetic_R1.fastq",
    ]);
    let cut_result = find_result(&cut, |result| {
        result["check"] == "cut" && result["regions"] == serde_json::json!(["barcode"])
    });
    assert_eq!(metric_value(cut_result, "observed", "covered_count"), 4);
    assert_eq!(metric_value(cut_result, "observed", "short_read_count"), 1);
    assert_eq!(
        metric_value(cut_result, "observed", "extracted_sequences")[0]["sequence"],
        "ACGT"
    );

    let hist = parse_json(&[
        "hist",
        "--format",
        "json",
        "-s",
        "tests/fixtures/synthetic/spec.yaml",
        "-m",
        "rna",
        "-r",
        "barcode",
        "-n",
        "0",
        "tests/fixtures/synthetic/fastqs/synthetic_R1.fastq",
    ]);
    let hist_result = find_result(&hist, |result| {
        result["check"] == "hist" && result["regions"] == serde_json::json!(["barcode"])
    });
    assert_eq!(metric_value(hist_result, "observed", "covered_count"), 4);
    assert_eq!(
        metric_value(hist_result, "observed", "sequence_histogram")[0]["sequence"],
        "ACGT"
    );
    assert_eq!(
        metric_value(hist_result, "observed", "sequence_histogram")[0]["count"],
        2
    );
}

#[test]
fn test_cut_and_hist_warn_when_region_has_no_evidence() {
    let root = Path::new(&temp_path("dir")).with_extension("");
    fs::create_dir_all(&root).unwrap();
    let fastq = root.join("synthetic_R1.fastq");
    fs::write(&fastq, b"@short\nAC\n+\nII\n").unwrap();

    for command in ["cut", "hist"] {
        let parsed = parse_json(&[
            command,
            "--format",
            "json",
            "-s",
            "tests/fixtures/synthetic/spec.yaml",
            "-m",
            "rna",
            "-r",
            "cdna",
            "-n",
            "0",
            fastq.to_str().unwrap(),
        ]);
        let result = find_result(&parsed, |result| {
            result["check"] == command && result["regions"] == serde_json::json!(["cdna"])
        });

        assert_eq!(metric_value(result, "observed", "sampled_count"), 1);
        assert_eq!(metric_value(result, "observed", "covered_count"), 0);
        assert!(has_assessment(result, "region_not_covered"));
    }

    fs::write(&fastq, b"").unwrap();
    for command in ["cut", "hist"] {
        let parsed = parse_json(&[
            command,
            "--format",
            "json",
            "-s",
            "tests/fixtures/synthetic/spec.yaml",
            "-m",
            "rna",
            "-r",
            "cdna",
            "-n",
            "0",
            fastq.to_str().unwrap(),
        ]);
        let result = find_result(&parsed, |result| {
            result["check"] == command && result["regions"] == serde_json::json!(["cdna"])
        });

        assert_eq!(metric_value(result, "observed", "sampled_count"), 0);
        assert!(has_assessment(result, "no_reads_observed"));
    }

    fs::remove_dir_all(root).unwrap();
}

#[test]
fn partial_design_is_not_a_short_fastq_record() {
    for command in ["coverage", "check"] {
        let report = parse_json(&[
            command,
            "--format",
            "json",
            "-s",
            "tests/fixtures/partial_onlist/spec.yaml",
            "-m",
            "rna",
            "-n",
            "0",
            "tests/fixtures/partial_onlist/fastqs/partial.fastq",
        ]);
        let barcode = find_result(&report, |r| {
            r["check"] == "coverage" && r["regions"] == serde_json::json!(["barcode"])
        });
        let expected = &metric_value(barcode, "expected", "expected_region")[0];
        assert_eq!(expected["projection"], "partial");
        assert_eq!(expected["projected_bases"], 1);
        assert_eq!(expected["max_len"], 2);
        assert_eq!(metric_value(barcode, "observed", "covered_count"), 4);
        assert_eq!(metric_value(barcode, "observed", "full_region_count"), 0);
        assert_eq!(metric_value(barcode, "observed", "partial_region_count"), 4);
        assert_eq!(metric_value(barcode, "observed", "absent_region_count"), 0);
        assert!(has_assessment(barcode, "region_projection_partial"));
        assert!(!has_assessment(barcode, "region_coverage_complete"));
        let file = find_result(&report, |r| {
            r["check"] == "coverage" && r["regions"] == serde_json::json!([])
        });
        assert!(has_assessment(file, "full_read_coverage_complete"));
    }
}

#[test]
fn test_coverage_json_uses_current_seqspec_fixture() {
    let parsed = parse_json(&[
        "coverage",
        "--format",
        "json",
        "-s",
        "../seqspec/tests/fixtures/spec.yaml",
        "-m",
        "rna",
        "-n",
        "100",
        "../seqspec/tests/fixtures/fastqs/rna_R1_SRR18677638.fastq.gz",
        "../seqspec/tests/fixtures/fastqs/rna_R2_SRR18677638.fastq.gz",
    ]);

    assert_eq!(parsed["meta"]["modality"], "rna");
    assert_eq!(parsed["meta"]["command"], "coverage");

    let input_check = find_result(&parsed, |result| result["check"] == "input_check");
    assert!(has_assessment(input_check, "all_expected_files_matched"));

    let r1_file = find_result(&parsed, |result| {
        result["check"] == "coverage"
            && result["files"] == serde_json::json!(["rna_R1_SRR18677638.fastq.gz"])
            && result["regions"].as_array().unwrap().is_empty()
    });
    assert_eq!(
        metric_value(r1_file, "observed", "full_read_coverage_count"),
        100
    );
    assert_eq!(
        metric_value(r1_file, "expected", "expected_regions")
            .as_array()
            .unwrap()
            .len(),
        2
    );

    let cdna_region = find_result(&parsed, |result| {
        result["check"] == "coverage"
            && result["reads"] == serde_json::json!(["rna_R2"])
            && result["regions"] == serde_json::json!(["cdna"])
    });
    assert_eq!(metric_value(cdna_region, "observed", "covered_count"), 100);
}

#[test]
fn test_coverage_does_not_duplicate_seqspec_overlap_diagnostics() {
    let parsed = parse_json(&[
        "coverage",
        "--format",
        "json",
        "-s",
        "tests/fixtures/bad_geometry/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/bad_geometry/fastqs/bad_R1.fastq",
        "tests/fixtures/bad_geometry/fastqs/bad_R2.fastq",
    ]);

    let assessment_codes = parsed["results"]
        .as_array()
        .unwrap()
        .iter()
        .flat_map(|result| result["assessment"].as_array().into_iter().flatten())
        .filter_map(|assessment| assessment["code"].as_str())
        .collect::<Vec<_>>();

    assert!(!assessment_codes.contains(&"shared_region_id_visible_in_multiple_reads"));
    assert!(!assessment_codes.contains(&"shared_region_type_visible_in_multiple_reads"));
}

#[test]
fn test_overlap_reports_agreement_per_shared_region_in_library_orientation() {
    let parsed = parse_json(&[
        "overlap",
        "--format",
        "json",
        "-s",
        "tests/fixtures/overlap/spec.yaml",
        "-m",
        "rna",
        "-n",
        "2",
        "tests/fixtures/overlap/fastqs/overlap_R1.fastq",
        "tests/fixtures/overlap/fastqs/overlap_R2.fastq",
    ]);

    assert_eq!(parsed["meta"]["command"], "overlap");
    let overlaps = parsed["results"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|result| result["check"] == "overlap")
        .collect::<Vec<_>>();
    assert_eq!(overlaps.len(), 2);

    for region_id in ["shared_umi", "shared_insert"] {
        let result = overlaps
            .iter()
            .find(|result| result["regions"] == serde_json::json!([region_id]))
            .unwrap();
        assert_eq!(metric_value(result, "observed", "paired_record_count"), 2);
        assert_eq!(metric_value(result, "observed", "compared_base_count"), 6);
        assert_eq!(metric_value(result, "observed", "mismatch_base_count"), 0);
        assert_eq!(metric_value(result, "observed", "agreement_fraction"), 1.0);
        assert_eq!(
            metric_value(result, "observed", "record_count_consistent"),
            &Value::Null
        );
        assert!(has_assessment(result, "overlap_sequences_agree"));
    }

    let shared_insert = overlaps
        .iter()
        .find(|result| result["regions"] == serde_json::json!(["shared_insert"]))
        .unwrap();
    assert_eq!(
        metric_value(shared_insert, "expected", "shared_region")[0]["shared_start"],
        7
    );
    assert_eq!(
        metric_value(shared_insert, "expected", "shared_region")[0]["coordinate_basis"],
        "seqspec_max_len"
    );
    assert_eq!(
        metric_value(shared_insert, "expected", "read_projections")[1]["strand"],
        "neg"
    );

    let reversed = parse_json(&[
        "overlap",
        "--format",
        "json",
        "-s",
        "tests/fixtures/overlap/spec.yaml",
        "-m",
        "rna",
        "-n",
        "2",
        "tests/fixtures/overlap/fastqs/overlap_R2.fastq",
        "tests/fixtures/overlap/fastqs/overlap_R1.fastq",
    ]);
    let reversed_insert = find_result(&reversed, |result| {
        result["check"] == "overlap" && result["regions"] == serde_json::json!(["shared_insert"])
    });
    assert_eq!(
        metric_value(reversed_insert, "observed", "mismatch_base_count"),
        0
    );
}

#[test]
fn test_overlap_reads_synchronized_gzip_fastqs() {
    let root = Path::new(&temp_path("dir")).with_extension("");
    fs::create_dir_all(&root).unwrap();
    let r1 = root.join("overlap_R1.fastq.gz");
    let r2 = root.join("overlap_R2.fastq.gz");
    for (path, contents) in [
        (&r1, "@pair1/1\nACGTAA\n+\nFFFFFF\n"),
        (&r2, "@pair1/2\nTTACGT\n+\nFFFFFF\n"),
    ] {
        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(contents.as_bytes()).unwrap();
        fs::write(path, encoder.finish().unwrap()).unwrap();
    }

    let parsed = parse_json(&[
        "overlap",
        "--format",
        "json",
        "-s",
        "tests/fixtures/overlap/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        r1.to_str().unwrap(),
        r2.to_str().unwrap(),
    ]);
    let shared_umi = find_result(&parsed, |result| {
        result["check"] == "overlap" && result["regions"] == serde_json::json!(["shared_umi"])
    });
    assert_eq!(
        metric_value(shared_umi, "observed", "paired_record_count"),
        1
    );
    assert_eq!(
        metric_value(shared_umi, "observed", "mismatch_base_count"),
        0
    );
    assert!(has_assessment(shared_umi, "overlap_sequences_agree"));

    fs::remove_dir_all(root).unwrap();
}

#[test]
fn test_overlap_localizes_mismatch_within_its_region() {
    let parsed = parse_json(&[
        "overlap",
        "--format",
        "json",
        "-s",
        "tests/fixtures/overlap/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/overlap/fastqs/overlap_R1.fastq",
        "tests/fixtures/overlap/fastqs/overlap_R2.fastq",
    ]);

    let shared_umi = find_result(&parsed, |result| {
        result["check"] == "overlap" && result["regions"] == serde_json::json!(["shared_umi"])
    });
    assert_eq!(
        metric_value(shared_umi, "observed", "compared_base_count"),
        9
    );
    assert_eq!(
        metric_value(shared_umi, "observed", "mismatch_base_count"),
        0
    );
    assert!(has_assessment(shared_umi, "overlap_sequences_agree"));

    let shared_insert = find_result(&parsed, |result| {
        result["check"] == "overlap" && result["regions"] == serde_json::json!(["shared_insert"])
    });
    assert_eq!(
        metric_value(shared_insert, "observed", "compared_base_count"),
        9
    );
    assert_eq!(
        metric_value(shared_insert, "observed", "mismatch_base_count"),
        1
    );
    assert_eq!(
        metric_value(shared_insert, "observed", "fully_matching_record_count"),
        2
    );
    let positions = metric_value(shared_insert, "observed", "position_agreement")
        .as_array()
        .unwrap();
    assert_eq!(positions.len(), 3);
    assert_eq!(positions[2]["region_position"], 3);
    assert_eq!(positions[2]["mismatch_base_count"], 1);
    assert!(has_assessment(shared_insert, "overlap_sequence_mismatch"));
}

#[test]
fn test_overlap_threshold_is_configurable_and_check_includes_overlap() {
    let parsed = parse_json(&[
        "check",
        "--format",
        "json",
        "--maximum-overlap-mismatch-fraction",
        "0.4",
        "-s",
        "tests/fixtures/overlap/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/overlap/fastqs/overlap_R1.fastq",
        "tests/fixtures/overlap/fastqs/overlap_R2.fastq",
    ]);

    let overlaps = parsed["results"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|result| result["check"] == "overlap")
        .collect::<Vec<_>>();
    assert_eq!(overlaps.len(), 2);
    let shared_insert = overlaps
        .iter()
        .find(|result| result["regions"] == serde_json::json!(["shared_insert"]))
        .unwrap();
    assert_eq!(
        metric_value(
            shared_insert,
            "expected",
            "maximum_overlap_mismatch_fraction"
        ),
        0.4
    );
    assert!(has_assessment(shared_insert, "overlap_sequences_agree"));

    let parsed = parse_json(&[
        "overlap",
        "--format",
        "json",
        "--maximum-overlap-mismatch-fraction",
        "0.2",
        "-s",
        "tests/fixtures/overlap/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/overlap/fastqs/overlap_R1.fastq",
        "tests/fixtures/overlap/fastqs/overlap_R2.fastq",
    ]);
    let shared_insert = find_result(&parsed, |result| {
        result["check"] == "overlap" && result["regions"] == serde_json::json!(["shared_insert"])
    });
    assert!(
        metric_value(shared_insert, "observed", "mismatch_fraction")
            .as_f64()
            .unwrap()
            < 0.2
    );
    assert!(
        metric_value(
            shared_insert,
            "observed",
            "maximum_position_mismatch_fraction"
        )
        .as_f64()
        .unwrap()
            > 0.2
    );
    assert!(has_assessment(shared_insert, "overlap_sequence_mismatch"));

    let parsed = parse_json(&[
        "overlap",
        "--format",
        "json",
        "--maximum-overlap-mismatch-fraction",
        "0.3333333333333333",
        "-s",
        "tests/fixtures/overlap/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/overlap/fastqs/overlap_R1.fastq",
        "tests/fixtures/overlap/fastqs/overlap_R2.fastq",
    ]);
    let shared_insert = find_result(&parsed, |result| {
        result["check"] == "overlap" && result["regions"] == serde_json::json!(["shared_insert"])
    });
    assert!(has_assessment(shared_insert, "overlap_sequences_agree"));
}

#[test]
fn test_overlap_reports_partial_and_ambiguous_evidence_without_false_matches() {
    let root = Path::new(&temp_path("dir")).with_extension("");
    fs::create_dir_all(&root).unwrap();
    let r1 = root.join("overlap_R1.fastq");
    let r2 = root.join("overlap_R2.fastq");
    fs::write(&r1, "@partial/1\nACGT\n+\nFFFF\n").unwrap();
    fs::write(&r2, "@partial/2\nTTACGT\n+\nFFFFFF\n").unwrap();

    let parsed = parse_json(&[
        "overlap",
        "--format",
        "json",
        "-s",
        "tests/fixtures/overlap/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        r1.to_str().unwrap(),
        r2.to_str().unwrap(),
    ]);
    let shared_insert = find_result(&parsed, |result| {
        result["check"] == "overlap" && result["regions"] == serde_json::json!(["shared_insert"])
    });
    assert_eq!(
        metric_value(shared_insert, "observed", "partially_observed_record_count"),
        1
    );
    assert_eq!(
        metric_value(shared_insert, "observed", "compared_base_count"),
        1
    );
    assert!(has_assessment(shared_insert, "overlap_evidence_incomplete"));

    fs::write(&r1, "@negative-partial/1\nACGTAA\n+\nFFFFFF\n").unwrap();
    fs::write(&r2, "@negative-partial/2\nTT\n+\nFF\n").unwrap();
    let parsed = parse_json(&[
        "overlap",
        "--format",
        "json",
        "-s",
        "tests/fixtures/overlap/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        r1.to_str().unwrap(),
        r2.to_str().unwrap(),
    ]);
    let shared_insert = find_result(&parsed, |result| {
        result["check"] == "overlap" && result["regions"] == serde_json::json!(["shared_insert"])
    });
    assert_eq!(
        metric_value(shared_insert, "observed", "partially_observed_record_count"),
        1
    );
    assert_eq!(
        metric_value(shared_insert, "observed", "compared_base_count"),
        2
    );
    assert_eq!(
        metric_value(shared_insert, "observed", "mismatch_base_count"),
        0
    );
    assert!(has_assessment(shared_insert, "overlap_evidence_incomplete"));

    fs::write(&r1, "@short/1\nACG\n+\nFFF\n").unwrap();
    fs::write(&r2, "@short/2\nTTACGT\n+\nFFFFFF\n").unwrap();
    let parsed = parse_json(&[
        "overlap",
        "--format",
        "json",
        "-s",
        "tests/fixtures/overlap/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        r1.to_str().unwrap(),
        r2.to_str().unwrap(),
    ]);
    let shared_insert = find_result(&parsed, |result| {
        result["check"] == "overlap" && result["regions"] == serde_json::json!(["shared_insert"])
    });
    assert_eq!(
        metric_value(shared_insert, "observed", "unobserved_record_count"),
        1
    );
    assert_eq!(
        metric_value(shared_insert, "observed", "observed_base_pair_count"),
        0
    );
    assert!(has_assessment(shared_insert, "overlap_not_observed"));

    fs::write(&r1, "@ambiguous/1\nNNNNNN\n+\nFFFFFF\n").unwrap();
    fs::write(&r2, "@ambiguous/2\nNNNNNN\n+\nFFFFFF\n").unwrap();
    let parsed = parse_json(&[
        "overlap",
        "--format",
        "json",
        "-s",
        "tests/fixtures/overlap/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        r1.to_str().unwrap(),
        r2.to_str().unwrap(),
    ]);
    let shared_umi = find_result(&parsed, |result| {
        result["check"] == "overlap" && result["regions"] == serde_json::json!(["shared_umi"])
    });
    assert_eq!(
        metric_value(shared_umi, "observed", "compared_base_count"),
        0
    );
    assert_eq!(
        metric_value(shared_umi, "observed", "unresolved_base_count"),
        3
    );
    assert!(has_assessment(shared_umi, "overlap_not_comparable"));

    fs::write(&r1, "@sparse/1\nANNTTT\n+\nFFFFFF\n").unwrap();
    fs::write(&r2, "@sparse/2\nAAANNT\n+\nFFFFFF\n").unwrap();
    let parsed = parse_json(&[
        "overlap",
        "--format",
        "json",
        "-s",
        "tests/fixtures/overlap/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        r1.to_str().unwrap(),
        r2.to_str().unwrap(),
    ]);
    let shared_umi = find_result(&parsed, |result| {
        result["check"] == "overlap" && result["regions"] == serde_json::json!(["shared_umi"])
    });
    assert_eq!(
        metric_value(shared_umi, "observed", "compared_base_count"),
        1
    );
    assert_eq!(
        metric_value(shared_umi, "observed", "unresolved_base_count"),
        2
    );
    assert!(has_assessment(shared_umi, "overlap_evidence_incomplete"));

    fs::write(&r1, "@sparse-mismatch/1\nANNTTT\n+\nFFFFFF\n").unwrap();
    fs::write(&r2, "@sparse-mismatch/2\nAAANNG\n+\nFFFFFF\n").unwrap();
    let parsed = parse_json(&[
        "overlap",
        "--format",
        "json",
        "-s",
        "tests/fixtures/overlap/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        r1.to_str().unwrap(),
        r2.to_str().unwrap(),
    ]);
    let shared_umi = find_result(&parsed, |result| {
        result["check"] == "overlap" && result["regions"] == serde_json::json!(["shared_umi"])
    });
    assert_eq!(
        metric_value(shared_umi, "observed", "mismatch_base_count"),
        1
    );
    assert!(has_assessment(shared_umi, "overlap_sequence_mismatch"));
    assert!(has_assessment(shared_umi, "overlap_evidence_incomplete"));
    assert!(!has_assessment(shared_umi, "overlap_sequences_agree"));

    let mut position_r1 = String::new();
    let mut position_r2 = String::new();
    for index in 0..10 {
        let (r1_sequence, r2_sequence) = if index < 7 {
            ("AAATTT", "AAATTT")
        } else {
            ("AANTTT", "AAANTT")
        };
        position_r1.push_str(&format!("@position-{index}/1\n{r1_sequence}\n+\nFFFFFF\n"));
        position_r2.push_str(&format!("@position-{index}/2\n{r2_sequence}\n+\nFFFFFF\n"));
    }
    fs::write(&r1, position_r1).unwrap();
    fs::write(&r2, position_r2).unwrap();
    let parsed = parse_json(&[
        "overlap",
        "--format",
        "json",
        "-s",
        "tests/fixtures/overlap/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        r1.to_str().unwrap(),
        r2.to_str().unwrap(),
    ]);
    let shared_umi = find_result(&parsed, |result| {
        result["check"] == "overlap" && result["regions"] == serde_json::json!(["shared_umi"])
    });
    assert_eq!(
        metric_value(shared_umi, "observed", "comparable_fraction"),
        0.9
    );
    assert_eq!(
        metric_value(
            shared_umi,
            "observed",
            "minimum_position_comparable_fraction"
        ),
        0.7
    );
    assert!(has_assessment(shared_umi, "overlap_evidence_incomplete"));
    assert!(!has_assessment(shared_umi, "overlap_sequences_agree"));

    fs::remove_dir_all(root).unwrap();
}

#[test]
fn test_overlap_reports_no_evidence_and_rejects_unpaired_record_names() {
    let root = Path::new(&temp_path("dir")).with_extension("");
    fs::create_dir_all(&root).unwrap();
    let r1 = root.join("overlap_R1.fastq");
    let r2 = root.join("overlap_R2.fastq");
    fs::write(&r1, "").unwrap();
    fs::write(&r2, "").unwrap();

    let parsed = parse_json(&[
        "overlap",
        "--format",
        "json",
        "-s",
        "tests/fixtures/overlap/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        r1.to_str().unwrap(),
        r2.to_str().unwrap(),
    ]);
    let shared_umi = find_result(&parsed, |result| {
        result["check"] == "overlap" && result["regions"] == serde_json::json!(["shared_umi"])
    });
    assert_eq!(
        metric_value(shared_umi, "observed", "paired_record_count"),
        0
    );
    assert!(has_assessment(shared_umi, "no_paired_reads_observed"));

    fs::write(&r1, "@left/1\nACGTAA\n+\nFFFFFF\n").unwrap();
    fs::write(&r2, "@right/2\nTTACGT\n+\nFFFFFF\n").unwrap();
    let stderr = run_failure(&[
        "overlap",
        "--format",
        "json",
        "-s",
        "tests/fixtures/overlap/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        r1.to_str().unwrap(),
        r2.to_str().unwrap(),
    ]);
    assert!(stderr.contains("FASTQ records are not paired at record 1"));

    fs::remove_dir_all(root).unwrap();
}

#[test]
fn test_overlap_reports_different_paired_fastq_record_counts() {
    let root = Path::new(&temp_path("dir")).with_extension("");
    fs::create_dir_all(&root).unwrap();
    let r1 = root.join("overlap_R1.fastq");
    let r2 = root.join("overlap_R2.fastq");
    fs::write(
        &r1,
        "@pair1/1\nACGTAA\n+\nFFFFFF\n@pair2/1\nCCCCGG\n+\nFFFFFF\n",
    )
    .unwrap();
    fs::write(&r2, "@pair1/2\nTTACGT\n+\nFFFFFF\n").unwrap();

    let parsed = parse_json(&[
        "overlap",
        "--format",
        "json",
        "-s",
        "tests/fixtures/overlap/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        r1.to_str().unwrap(),
        r2.to_str().unwrap(),
    ]);
    let shared_umi = find_result(&parsed, |result| {
        result["check"] == "overlap" && result["regions"] == serde_json::json!(["shared_umi"])
    });
    assert_eq!(
        metric_value(shared_umi, "observed", "paired_record_count"),
        1
    );
    assert_eq!(
        metric_value(shared_umi, "observed", "record_count_consistent"),
        false
    );
    assert!(has_assessment(shared_umi, "overlap_record_count_mismatch"));

    let bounded = parse_json(&[
        "overlap",
        "--format",
        "json",
        "-s",
        "tests/fixtures/overlap/spec.yaml",
        "-m",
        "rna",
        "-n",
        "1",
        r1.to_str().unwrap(),
        r2.to_str().unwrap(),
    ]);
    let bounded_umi = find_result(&bounded, |result| {
        result["check"] == "overlap" && result["regions"] == serde_json::json!(["shared_umi"])
    });
    assert!(metric_value(bounded_umi, "observed", "record_count_consistent").is_null());

    fs::remove_dir_all(root).unwrap();
}

#[test]
fn test_overlap_does_not_compare_indeterminate_variable_length_geometry() {
    let root = Path::new(&temp_path("dir")).with_extension("");
    fs::create_dir_all(&root).unwrap();
    let spec_path = root.join("spec.yaml");
    let spec = fs::read_to_string("tests/fixtures/overlap/spec.yaml")
        .unwrap()
        .replace("    min_len: 14\n    max_len: 14", "    min_len: 13\n    max_len: 14")
        .replace(
            "        name: Shared UMI\n        sequence_type: random\n        sequence: XXX\n        min_len: 3\n        max_len: 3",
            "        name: Shared UMI\n        sequence_type: random\n        sequence: XXX\n        min_len: 2\n        max_len: 3",
        );
    fs::write(&spec_path, spec).unwrap();

    let parsed = parse_json(&[
        "overlap",
        "--format",
        "json",
        "-s",
        spec_path.to_str().unwrap(),
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/overlap/fastqs/overlap_R1.fastq",
        "tests/fixtures/overlap/fastqs/overlap_R2.fastq",
    ]);
    for region_id in ["shared_umi", "shared_insert"] {
        let result = find_result(&parsed, |result| {
            result["check"] == "overlap" && result["regions"] == serde_json::json!([region_id])
        });
        assert_eq!(
            metric_value(result, "expected", "shared_region")[0]["comparison_supported"],
            false
        );
        assert_eq!(metric_value(result, "observed", "compared_base_count"), 0);
        assert!(has_assessment(result, "overlap_geometry_indeterminate"));
        assert!(!has_assessment(result, "overlap_sequences_agree"));
    }

    fs::remove_dir_all(root).unwrap();
}

#[test]
fn test_overlap_reports_when_no_operational_comparison_applies() {
    let parsed = parse_json(&[
        "overlap",
        "--format",
        "json",
        "-s",
        "tests/fixtures/synthetic/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/synthetic/fastqs/synthetic_R1.fastq",
    ]);
    let overlap = find_result(&parsed, |result| {
        result["check"] == "overlap" && result["regions"].as_array().unwrap().is_empty()
    });
    assert!(has_assessment(overlap, "no_paired_overlap_inputs"));
    assert_eq!(
        metric_value(overlap, "observed", "shared_region_segment_count"),
        0
    );

    let spec_path = temp_path("yaml");
    let spec = fs::read_to_string("tests/fixtures/overlap/spec.yaml")
        .unwrap()
        .replacen(
            "    min_len: 6\n    max_len: 6",
            "    min_len: 1\n    max_len: 1",
            1,
        )
        .replacen(
            "    min_len: 6\n    max_len: 6",
            "    min_len: 1\n    max_len: 1",
            1,
        );
    fs::write(&spec_path, spec).unwrap();
    let parsed = parse_json(&[
        "overlap",
        "--format",
        "json",
        "-s",
        &spec_path,
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/overlap/fastqs/overlap_R1.fastq",
        "tests/fixtures/overlap/fastqs/overlap_R2.fastq",
    ]);
    let overlap = find_result(&parsed, |result| {
        result["check"] == "overlap" && result["regions"].as_array().unwrap().is_empty()
    });
    assert!(has_assessment(overlap, "no_shared_region_segments"));

    fs::remove_file(spec_path).unwrap();
}

#[test]
fn test_overlap_reports_possible_overlap_from_variable_region_contraction() {
    let root = Path::new(&temp_path("dir")).with_extension("");
    fs::create_dir_all(&root).unwrap();
    let spec_path = root.join("spec.yaml");
    let spec = fs::read_to_string("tests/fixtures/overlap/spec.yaml")
        .unwrap()
        .replace("    min_len: 14\n    max_len: 14", "    min_len: 11\n    max_len: 14")
        .replace(
            "        name: Shared UMI\n        sequence_type: random\n        sequence: XXX\n        min_len: 3\n        max_len: 3",
            "        name: Shared UMI\n        sequence_type: random\n        sequence: XXX\n        min_len: 0\n        max_len: 3",
        )
        .replace("    min_len: 6\n    max_len: 6", "    min_len: 2\n    max_len: 2");
    fs::write(&spec_path, spec).unwrap();

    let parsed = parse_json(&[
        "overlap",
        "--format",
        "json",
        "-s",
        spec_path.to_str().unwrap(),
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/overlap/fastqs/overlap_R1.fastq",
        "tests/fixtures/overlap/fastqs/overlap_R2.fastq",
    ]);
    let overlap = find_result(&parsed, |result| {
        result["check"] == "overlap" && result["regions"] == serde_json::json!(["shared_umi"])
    });
    let geometry = &metric_value(overlap, "expected", "overlap_geometry")[0];
    assert_eq!(geometry["maximum_coordinate_gap"], 2);
    assert_eq!(geometry["maximum_length_contraction"], 3);
    assert_eq!(geometry["comparison_supported"], false);
    assert!(overlap.get("observed").is_none());
    assert!(has_assessment(overlap, "overlap_geometry_indeterminate"));
    assert!(!has_assessment(overlap, "no_shared_region_segments"));

    fs::remove_dir_all(root).unwrap();
}

#[test]
fn test_coverage_preserves_multiple_region_roles() {
    let parsed = parse_json(&[
        "coverage",
        "--format",
        "json",
        "-s",
        "tests/fixtures/bad_geometry/spec_0_5.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/bad_geometry/fastqs/bad_R1.fastq",
        "tests/fixtures/bad_geometry/fastqs/bad_R2.fastq",
    ]);

    let guide = find_result(&parsed, |result| {
        result["check"] == "coverage" && result["regions"] == serde_json::json!(["feature"])
    });
    assert_eq!(
        metric_value(guide, "expected", "expected_region")[0]["region_type"],
        serde_json::json!(["RGN:measure:guide", "RGN:classify:perturbation"])
    );
}

#[test]
fn test_subset_input_check_warns_and_succeeds() {
    let parsed = parse_json(&[
        "length",
        "--format",
        "json",
        "-s",
        "../seqspec/tests/fixtures/spec.yaml",
        "-m",
        "rna",
        "-n",
        "10",
        "../seqspec/tests/fixtures/fastqs/rna_R1_SRR18677638.fastq.gz",
    ]);

    let input_check = find_result(&parsed, |result| result["check"] == "input_check");
    assert_eq!(
        metric_value(input_check, "observed", "matched_inputs")
            .as_array()
            .unwrap()
            .len(),
        1
    );
    assert_eq!(
        metric_value(input_check, "observed", "missing_expected_file_ids")
            .as_array()
            .unwrap()
            .len(),
        1
    );
    assert_eq!(
        metric_value(input_check, "observed", "missing_expected_file_ids")[0]["read_id"],
        "rna_R2"
    );
    assert!(has_assessment(input_check, "missing_expected_files"));
}

#[test]
fn test_duplicate_resolved_input_fails_before_scanning() {
    let stderr = run_failure(&[
        "length",
        "-s",
        "tests/fixtures/synthetic/spec.yaml",
        "-m",
        "rna",
        "tests/fixtures/synthetic/fastqs/synthetic_R1.fastq",
        "tests/fixtures/synthetic/fastqs/synthetic_R1.fastq",
    ]);

    assert!(stderr.contains("both resolved to read 'synthetic_R1'"));
}

#[test]
fn test_unmatched_input_fails_before_scanning() {
    let stderr = run_failure(&[
        "length",
        "-s",
        "tests/fixtures/synthetic/spec.yaml",
        "-m",
        "rna",
        "tests/fixtures/synthetic/fastqs/unmatched.fastq",
    ]);

    assert!(stderr.contains("could not match 'unmatched.fastq'"));
}

#[test]
fn test_read_commands_reject_future_and_structurally_invalid_specs() {
    let source = fs::read_to_string("tests/fixtures/synthetic/spec.yaml").unwrap();

    let future_path = temp_path("yaml");
    fs::write(
        &future_path,
        source.replacen("seqspec_version: 0.4.0", "seqspec_version: 9.0.0", 1),
    )
    .unwrap();
    let future_stderr = run_failure(&[
        "length",
        "-s",
        &future_path,
        "-m",
        "rna",
        "tests/fixtures/synthetic/fastqs/synthetic_R1.fastq",
    ]);
    assert!(future_stderr.contains("unsupported seqspec_version '9.0.0'"));

    let invalid_path = temp_path("yaml");
    fs::write(
        &invalid_path,
        source.replacen(
            "    max_len: 12\n    strand: pos",
            "    max_len: 100\n    strand: pos",
            1,
        ),
    )
    .unwrap();
    let invalid_stderr = run_failure(&[
        "length",
        "-s",
        &invalid_path,
        "-m",
        "rna",
        "tests/fixtures/synthetic/fastqs/synthetic_R1.fastq",
    ]);
    assert!(invalid_stderr.contains("seqspec schema or structural validation failed"));
    assert!(invalid_stderr.contains("check_read_length_against_library"));

    let current_source = fs::read_to_string("tests/fixtures/overlap/spec.yaml").unwrap();
    let schema_invalid_path = temp_path("yaml");
    fs::write(
        &schema_invalid_path,
        current_source.replacen("    strand: pos", "    strand: sideways", 1),
    )
    .unwrap();
    let schema_stderr = run_failure(&[
        "length",
        "-s",
        &schema_invalid_path,
        "-m",
        "rna",
        "tests/fixtures/overlap/fastqs/overlap_R1.fastq",
    ]);
    assert!(schema_stderr.contains("seqspec schema or structural validation failed"));
    assert!(schema_stderr.contains("check_schema"));

    fs::remove_file(future_path).unwrap();
    fs::remove_file(invalid_path).unwrap();
    fs::remove_file(schema_invalid_path).unwrap();
}

#[test]
fn test_random_json_reports_finite_sample_sequence_entropy() {
    let parsed = parse_json(&[
        "random",
        "--format",
        "json",
        "-s",
        "tests/fixtures/synthetic/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/synthetic/fastqs/synthetic_R1.fastq",
    ]);

    let umi = find_result(&parsed, |result| {
        result["check"] == "random" && result["regions"] == serde_json::json!(["umi"])
    });
    let cdna = find_result(&parsed, |result| {
        result["check"] == "random" && result["regions"] == serde_json::json!(["cdna"])
    });

    assert_eq!(metric_value(umi, "observed", "covered_count"), 4);
    assert_eq!(metric_value(umi, "observed", "short_read_count"), 1);
    assert_eq!(metric_value(umi, "observed", "unique_sequence_count"), 3);
    assert!(
        (metric_value(umi, "observed", "sequence_entropy_bits")
            .as_f64()
            .unwrap()
            - 1.5)
            .abs()
            < 1e-9
    );
    assert_eq!(
        metric_value(umi, "expected", "max_entropy_bits")
            .as_f64()
            .unwrap(),
        4.0
    );
    assert_eq!(
        metric_value(umi, "observed", "max_observable_entropy_bits")
            .as_f64()
            .unwrap(),
        2.0
    );
    assert_eq!(
        metric_value(umi, "observed", "unique_sequence_fraction")
            .as_f64()
            .unwrap(),
        0.75
    );
    assert!(
        (metric_value(umi, "observed", "sequence_entropy_fraction")
            .as_f64()
            .unwrap()
            - 0.75)
            .abs()
            < 1e-9
    );
    let uniform_expected = metric_value(umi, "observed", "uniform_expected_entropy_bits")
        .as_f64()
        .unwrap();
    assert!(uniform_expected > 1.5);
    assert!(uniform_expected < 2.0);
    assert!(
        (metric_value(umi, "observed", "sequence_entropy_uniform_ratio")
            .as_f64()
            .unwrap()
            - 1.5 / uniform_expected)
            .abs()
            < 1e-9
    );
    let entropy_by_offset = metric_value(umi, "observed", "sequence_entropy_fraction_by_offset")
        .as_array()
        .unwrap();
    let nominal_entropy = entropy_by_offset
        .iter()
        .find(|value| value["key"] == "+0")
        .unwrap()["value"]
        .as_f64()
        .unwrap();
    assert!((nominal_entropy - 0.75).abs() < 1e-9);
    assert_eq!(
        metric_value(umi, "observed", "top_sequences")[0]["sequence"],
        "AA"
    );

    assert_eq!(metric_value(cdna, "observed", "covered_count"), 4);
    assert_eq!(metric_value(cdna, "observed", "unique_sequence_count"), 2);
    assert_eq!(
        metric_value(cdna, "observed", "top_sequences")[0]["sequence"],
        "CCCC"
    );
    assert!(
        (metric_value(cdna, "observed", "sequence_entropy_bits")
            .as_f64()
            .unwrap()
            - 0.8112781244591328)
            .abs()
            < 1e-12
    );
}

#[test]
fn test_random_entropy_excludes_ambiguous_sequences() {
    let root = Path::new(&temp_path("dir")).with_extension("");
    fs::create_dir_all(&root).unwrap();
    let fastq = root.join("synthetic_R1.fastq");
    let source = fs::read_to_string("tests/fixtures/synthetic/fastqs/synthetic_R1.fastq")
        .unwrap()
        .replace("ACGTTTGGCCCC", "ACGTTTNNCCCC");
    fs::write(&fastq, source).unwrap();

    let parsed = parse_json(&[
        "random",
        "--format",
        "json",
        "-s",
        "tests/fixtures/synthetic/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        fastq.to_str().unwrap(),
    ]);
    let umi = find_result(&parsed, |result| {
        result["check"] == "random" && result["regions"] == serde_json::json!(["umi"])
    });

    assert_eq!(metric_value(umi, "observed", "canonical_sequence_count"), 3);
    assert_eq!(metric_value(umi, "observed", "ambiguous_sequence_count"), 1);
    assert_eq!(
        metric_value(umi, "observed", "ambiguous_sequence_fraction"),
        0.25
    );
    assert!(
        metric_value(umi, "observed", "sequence_entropy_fraction")
            .as_f64()
            .unwrap()
            <= 1.0
    );

    fs::remove_dir_all(root).unwrap();
}

#[test]
fn test_quality_json_reports_region_specific_phred_metrics() {
    let parsed = parse_json(&[
        "quality",
        "--format",
        "json",
        "-s",
        "tests/fixtures/synthetic/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/quality/fastqs/synthetic_R1.fastq",
    ]);

    let barcode = find_result(&parsed, |result| {
        result["check"] == "quality" && result["regions"] == serde_json::json!(["barcode"])
    });
    assert_eq!(metric_value(barcode, "observed", "sampled_count"), 5);
    assert_eq!(metric_value(barcode, "observed", "covered_count"), 4);
    assert_eq!(metric_value(barcode, "observed", "short_read_count"), 1);
    // Four full regions contribute 520 Phred points; the short read adds two Q0 bases.
    assert_eq!(metric_value(barcode, "observed", "base_count"), 18);
    assert_eq!(
        metric_value(barcode, "observed", "mean_phred"),
        520.0 / 18.0
    );
    assert_eq!(
        metric_value(barcode, "observed", "observed_minimum_phred"),
        0
    );
    assert_eq!(
        metric_value(barcode, "observed", "observed_maximum_phred"),
        40
    );
    assert_eq!(
        metric_value(barcode, "observed", "low_quality_base_count"),
        6
    );
    assert_eq!(
        metric_value(barcode, "observed", "low_quality_base_fraction"),
        6.0 / 18.0
    );
    assert_eq!(
        metric_value(barcode, "observed", "position_quality")[0]["region_position"],
        1
    );
    assert_eq!(
        metric_value(barcode, "observed", "position_quality")[0]["read_position"],
        1
    );
    assert_eq!(
        metric_value(barcode, "observed", "position_quality")[0]["mean_phred"],
        26.0
    );
    assert!(has_assessment(barcode, "region_quality_below_threshold"));

    let linker = find_result(&parsed, |result| {
        result["check"] == "quality" && result["regions"] == serde_json::json!(["linker"])
    });
    assert_eq!(metric_value(linker, "observed", "mean_phred"), 40.0);
    assert_eq!(
        metric_value(linker, "observed", "low_quality_base_fraction"),
        0.0
    );
    assert!(has_assessment(linker, "region_quality_within_threshold"));
}

#[test]
fn test_quality_policy_is_configurable_in_check() {
    let parsed = parse_json(&[
        "check",
        "--format",
        "json",
        "--maximum-low-quality-fraction",
        "0.4",
        "-s",
        "tests/fixtures/synthetic/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/quality/fastqs/synthetic_R1.fastq",
    ]);

    let barcode = find_result(&parsed, |result| {
        result["check"] == "quality" && result["regions"] == serde_json::json!(["barcode"])
    });
    assert_eq!(
        metric_value(barcode, "expected", "maximum_low_quality_fraction"),
        0.4
    );
    assert!(has_assessment(barcode, "region_quality_within_threshold"));
}

#[test]
fn test_quality_warns_when_one_cycle_fails_but_region_average_passes() {
    let parsed = parse_json(&[
        "quality",
        "--format",
        "json",
        "--maximum-low-quality-fraction",
        "0.3",
        "-s",
        "tests/fixtures/synthetic/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/quality_cycle/fastqs/synthetic_R1.fastq",
    ]);
    let barcode = find_result(&parsed, |result| {
        result["check"] == "quality" && result["regions"] == serde_json::json!(["barcode"])
    });

    assert_eq!(
        metric_value(barcode, "observed", "low_quality_base_fraction"),
        0.25
    );
    assert_eq!(
        metric_value(barcode, "observed", "maximum_position_low_quality_fraction"),
        1.0
    );
    assert_eq!(
        metric_value(barcode, "observed", "position_quality")[0]["low_quality_base_fraction"],
        1.0
    );
    assert!(has_assessment(barcode, "region_quality_below_threshold"));
}

#[test]
fn test_scanner_rejects_records_without_fastq_scores_for_all_commands() {
    let root = Path::new(&temp_path("dir")).with_extension("");
    fs::create_dir_all(&root).unwrap();
    let fasta = root.join("synthetic_R1.fastq");
    fs::write(&fasta, b">read1\nACGTTTGGCCCC\n").unwrap();

    let quality_stderr = run_failure(&[
        "quality",
        "-s",
        "tests/fixtures/synthetic/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        fasta.to_str().unwrap(),
    ]);
    let length_stderr = run_failure(&[
        "length",
        "-s",
        "tests/fixtures/synthetic/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        fasta.to_str().unwrap(),
    ]);

    assert!(quality_stderr.contains("expected FASTQ @ header"));
    assert!(length_stderr.contains("expected FASTQ @ header"));
    fs::remove_dir_all(root).unwrap();
}

#[test]
fn test_fixed_json_reverse_complements_sequence_on_negative_strand() {
    let parsed = parse_json(&[
        "fixed",
        "--format",
        "json",
        "-s",
        "tests/fixtures/neg_fixed/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/neg_fixed/fastqs/neg.fastq",
    ]);
    let target = find_result(&parsed, |result| {
        result["check"] == "fixed" && result["regions"] == serde_json::json!(["target"])
    });

    assert_eq!(
        metric_value(target, "expected", "expected_sequence"),
        "GCAT"
    );
    assert_eq!(
        metric_value(target, "expected", "primary_orientation"),
        "reverse_complement"
    );
    assert_eq!(metric_value(target, "observed", "exact_match_count"), 3);
    assert_eq!(
        metric_value(target, "observed", "top_nonmatching_sequences")
            .as_array()
            .unwrap()
            .len(),
        0
    );
    assert_eq!(
        metric_value(target, "observed", "orientation_counts")[0]["count"],
        0
    );
    assert_eq!(
        metric_value(target, "observed", "orientation_counts")[3]["count"],
        3
    );
    let offset_histogram = metric_value(target, "observed", "offset_histogram")
        .as_array()
        .unwrap();
    assert_eq!(offset_histogram.len(), 1);
    assert_eq!(offset_histogram[0]["key"], "+0");
    assert_eq!(offset_histogram[0]["value"], 3);
    let read_offset_histogram = metric_value(target, "observed", "read_offset_histogram")
        .as_array()
        .unwrap();
    assert_eq!(read_offset_histogram.len(), 1);
    assert_eq!(read_offset_histogram[0]["key"], "+0");
    assert_eq!(read_offset_histogram[0]["value"], 3);
    assert_eq!(metric_value(target, "observed", "aligned_fraction"), 1.0);
    assert_eq!(metric_value(target, "observed", "displaced_count"), 0);
    assert_eq!(metric_value(target, "observed", "displaced_fraction"), 0.0);
    assert_eq!(metric_value(target, "observed", "absent_count"), 0);
    assert_eq!(metric_value(target, "observed", "absent_fraction"), 0.0);
    assert_eq!(metric_value(target, "observed", "multi_hit_count"), 0);
}

#[test]
fn test_fixed_json_matches_projected_prefix_of_partial_region() {
    let parsed = parse_json(&[
        "fixed",
        "--format",
        "json",
        "-s",
        "tests/fixtures/partial_fixed/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/partial_fixed/fastqs/partial.fastq",
    ]);
    let linker = find_result(&parsed, |result| {
        result["check"] == "fixed" && result["regions"] == serde_json::json!(["linker"])
    });

    assert_eq!(metric_value(linker, "expected", "expected_sequence"), "T");
    assert_eq!(metric_value(linker, "observed", "covered_count"), 2);
    assert_eq!(metric_value(linker, "observed", "exact_match_count"), 2);
    assert!(has_assessment(linker, "fixed_exact_match_complete"));
}

#[test]
fn test_primer_json_reports_observed_hits() {
    let parsed = parse_json(&[
        "primer",
        "--format",
        "json",
        "-s",
        "tests/fixtures/primer_cases/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/primer_cases/fastqs/fixed.fastq",
    ]);
    let result = find_result(&parsed, |result| {
        result["check"] == "primer" && result["files"] == serde_json::json!(["fixed.fastq"])
    });

    assert_eq!(
        metric_value(result, "observed", "forward_start_hit_count"),
        1
    );
    assert_eq!(
        metric_value(result, "observed", "forward_start_hit_fraction"),
        0.2
    );
    assert_eq!(
        metric_value(result, "observed", "forward_internal_hit_count"),
        1
    );
    assert_eq!(
        metric_value(result, "observed", "reverse_complement_start_hit_count"),
        1
    );
    assert_eq!(
        metric_value(result, "observed", "reverse_complement_internal_hit_count"),
        1
    );
    assert_eq!(metric_value(result, "observed", "absent_count"), 1);
    assert_eq!(metric_value(result, "observed", "absent_fraction"), 0.2);
    assert_eq!(
        metric_value(result, "observed", "forward_hit_positions")[0]["position"],
        0
    );
    assert_eq!(
        metric_value(result, "observed", "forward_hit_positions")[1]["position"],
        2
    );

    let input_check = find_result(&parsed, |result| result["check"] == "input_check");
    assert_eq!(
        metric_value(input_check, "observed", "missing_expected_file_ids")
            .as_array()
            .unwrap()
            .len(),
        2
    );
}

#[test]
fn test_primer_json_skips_zero_length_anchor() {
    let parsed = parse_json(&[
        "primer",
        "--format",
        "json",
        "-s",
        "tests/fixtures/primer_cases/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/primer_cases/fastqs/ghost.fastq",
    ]);
    assert!(parsed["results"]
        .as_array()
        .unwrap()
        .iter()
        .all(|result| result["check"] != "primer"));

    let input_check = find_result(&parsed, |result| result["check"] == "input_check");
    assert!(!has_assessment(input_check, "non_scannable_primer"));
}

#[test]
fn test_primer_json_skips_non_concrete_anchor() {
    let parsed = parse_json(&[
        "primer",
        "--format",
        "json",
        "-s",
        "tests/fixtures/primer_cases/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/primer_cases/fastqs/bad.fastq",
    ]);
    assert!(parsed["results"]
        .as_array()
        .unwrap()
        .iter()
        .all(|result| result["check"] != "primer"));

    let input_check = find_result(&parsed, |result| result["check"] == "input_check");
    assert!(!has_assessment(input_check, "non_scannable_primer"));
}

#[test]
fn test_non_rna_length_json_uses_seqspec_fixture() {
    let parsed = parse_json(&[
        "length",
        "--format",
        "json",
        "-s",
        "../seqspec/tests/fixtures/spec.yaml",
        "-m",
        "protein",
        "-n",
        "100",
        "../seqspec/tests/fixtures/fastqs/protein_R2_SRR18677644.fastq.gz",
    ]);

    let result = find_result(&parsed, |result| {
        result["check"] == "length"
            && result["files"] == serde_json::json!(["protein_R2_SRR18677644.fastq.gz"])
    });
    assert_eq!(result["reads"][0], "protein_R2");
    assert_eq!(metric_value(result, "expected", "expected_min_len"), 15);
    assert_eq!(metric_value(result, "observed", "observed_max_len"), 15);
    assert_eq!(metric_value(result, "observed", "out_of_range_count"), 0);
}

#[test]
fn test_onlist_json_uses_upgraded_10x_index_fixture() {
    assert!(Path::new(manifest_dir())
        .join("examples/10xv3/spec.yaml")
        .exists());

    let parsed = parse_json(&[
        "onlist",
        "--format",
        "json",
        "-s",
        "examples/10xv3/spec.yaml",
        "-m",
        "rna",
        "-n",
        "100",
        "examples/10xv3/fastqs/I1.fastq.gz",
    ]);

    let result = find_result(&parsed, |result| {
        result["check"] == "onlist" && result["regions"] == serde_json::json!(["index7"])
    });
    assert_eq!(result["reads"][0], "I1.fastq.gz");
    assert_eq!(
        metric_value(result, "expected", "onlist_source"),
        "examples/10xv3/index7_onlist.txt"
    );
    assert_eq!(metric_value(result, "observed", "covered_count"), 100);
}

#[test]
fn test_onlist_missing_resource_is_an_operational_error() {
    let output = Command::new(env!("CARGO_BIN_EXE_seqcheck"))
        .current_dir(manifest_dir())
        .args([
            "onlist",
            "--format",
            "json",
            "-s",
            "tests/fixtures/broken_onlist/spec.yaml",
            "-m",
            "rna",
            "-n",
            "0",
            "tests/fixtures/synthetic/fastqs/synthetic_R1.fastq",
        ])
        .output()
        .unwrap();
    assert!(!output.status.success());
    assert!(output.stdout.is_empty());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("cannot load onlist for region 'barcode'"));
    assert!(stderr.contains("validate the resource with `seqspec check`"));
}

#[test]
fn test_version_json_reports_seqspec_version() {
    let observed = run_success(&[
        "version",
        "--format",
        "json",
        "-s",
        "tests/fixtures/synthetic/spec.yaml",
    ]);
    let parsed: Value = serde_json::from_str(&observed).unwrap();

    assert_eq!(parsed["seqcheck_version"], env!("CARGO_PKG_VERSION"));
    assert_eq!(parsed["seqspec_file_version"], "0.4.0");
    assert_eq!(parsed["assay_id"], "synthetic");
}

#[test]
fn test_report_command_writes_html_with_embedded_payloads() {
    let report_json = temp_path("json");
    let report_html = temp_path("html");

    run_success(&[
        "check",
        "--format",
        "json",
        "-o",
        &report_json,
        "-s",
        "tests/fixtures/synthetic/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/synthetic/fastqs/synthetic_R1.fastq",
    ]);

    run_success(&["report", "-i", &report_json, "-o", &report_html]);

    let html = fs::read_to_string(&report_html).unwrap();
    assert!(html.contains("seqcheck report"));
    assert!(html.contains("id=\"seqcheck-report-data\""));
    assert!(html.contains("id=\"seqspec-lib-data\""));
    assert!(html.contains("\"assay_name\": \"Synthetic Seqcheck Fixture\""));
    assert!(html.contains("\"modality\": \"rna\""));

    let _ = fs::remove_file(report_json);
    let _ = fs::remove_file(report_html);
}

#[test]
fn test_report_command_displays_multiple_ontology_terms() {
    let report_json = temp_path("json");
    let report_html = temp_path("html");

    run_success(&[
        "coverage",
        "--format",
        "json",
        "-o",
        &report_json,
        "-s",
        "tests/fixtures/bad_geometry/spec_0_5.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/bad_geometry/fastqs/bad_R1.fastq",
        "tests/fixtures/bad_geometry/fastqs/bad_R2.fastq",
    ]);
    run_success(&["report", "-i", &report_json, "-o", &report_html]);

    let html = fs::read_to_string(&report_html).unwrap();
    assert!(html.contains("\"region_type\": \"RGN:measure:guide+RGN:classify:perturbation\""));

    let _ = fs::remove_file(report_json);
    let _ = fs::remove_file(report_html);
}

#[test]
fn test_report_command_generates_html_without_library_payload_when_spec_missing() {
    let report_json = temp_path("json");
    let report_html = temp_path("html");

    let mut parsed = parse_json(&[
        "check",
        "--format",
        "json",
        "-s",
        "tests/fixtures/synthetic/spec.yaml",
        "-m",
        "rna",
        "-n",
        "0",
        "tests/fixtures/synthetic/fastqs/synthetic_R1.fastq",
    ]);
    parsed["meta"]["spec"] = Value::String("tests/fixtures/does_not_exist.yaml".to_string());
    fs::write(&report_json, serde_json::to_string_pretty(&parsed).unwrap()).unwrap();

    run_success(&["report", "-i", &report_json, "-o", &report_html]);

    let html = fs::read_to_string(&report_html).unwrap();
    assert!(html.contains("id=\"seqspec-lib-data\""));
    assert!(html.contains(">null</script>") || html.contains(">\nnull\n</script>"));

    let _ = fs::remove_file(report_json);
    let _ = fs::remove_file(report_html);
}

#[test]
fn test_report_command_rejects_invalid_report_json() {
    let report_json = temp_path("json");
    let report_html = temp_path("html");

    fs::write(&report_json, "{ not valid json").unwrap();

    let stderr = run_failure(&["report", "-i", &report_json, "-o", &report_html]);
    assert!(stderr.contains("failed to parse JSON report"));

    let _ = fs::remove_file(report_json);
    let _ = fs::remove_file(report_html);
}

#[test]
fn version_refuses_to_overwrite_its_spec_or_an_existing_output() {
    let dir = tempfile::tempdir().unwrap();
    let spec = dir.path().join("spec.yaml");
    let original = fs::read("tests/fixtures/synthetic/spec.yaml").unwrap();
    fs::write(&spec, &original).unwrap();
    for destination in [&spec, &dir.path().join("version.json")] {
        if destination != &spec {
            fs::write(destination, b"existing output").unwrap();
        }
        let before = fs::read(destination).unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_seqcheck"))
            .args(["version", "--format", "json", "-s"])
            .arg(&spec)
            .arg("-o")
            .arg(destination)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(1));
        assert!(String::from_utf8_lossy(&out.stderr).contains("refusing to overwrite"));
        assert_eq!(fs::read(destination).unwrap(), before);
    }
    assert_eq!(fs::read(spec).unwrap(), original);
}

#[test]
fn invalid_numeric_policies_are_cli_errors_before_opening_inputs() {
    for (command, option, values) in [
        ("inspect", "--minimum-phred", vec!["94", "256", "-1"]),
        (
            "quality",
            "--maximum-low-quality-fraction",
            vec!["NaN", "inf", "1.01", "-0.1"],
        ),
        (
            "overlap",
            "--maximum-overlap-mismatch-fraction",
            vec!["NaN", "2"],
        ),
        (
            "check",
            "--minimum-overlap-comparable-fraction",
            vec!["inf", "-0.1"],
        ),
    ] {
        for value in values {
            let out = Command::new(env!("CARGO_BIN_EXE_seqcheck"))
                .args([command, "-s", "missing.yaml", "-m", "rna"])
                .arg(format!("{option}={value}"))
                .arg("missing.fastq")
                .output()
                .unwrap();
            assert_eq!(out.status.code(), Some(2), "{command} {option} {value}");
            assert!(out.stdout.is_empty());
            assert!(String::from_utf8_lossy(&out.stderr).contains(option));
        }
    }
}
