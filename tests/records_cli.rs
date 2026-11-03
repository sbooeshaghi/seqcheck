use serde_json::{json, Value};
use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};
use std::sync::atomic::{AtomicU64, Ordering};

static NEXT: AtomicU64 = AtomicU64::new(0);
struct Fixture {
    root: PathBuf,
    spec: Value,
}
impl Fixture {
    fn new() -> Self {
        let root = std::env::temp_dir().join(format!(
            "seqcheck-records-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir_all(&root).unwrap();
        let spec = seqspec::utils::load_spec_path(std::path::Path::new(
            "tests/fixtures/synthetic/spec_0_5.yaml",
        ))
        .unwrap();
        let mut spec = serde_json::to_value(spec).unwrap();
        spec["library_spec"][0]["regions"][1]["onlist"]["url"] = json!(fs::canonicalize(
            "tests/fixtures/synthetic/onlists/synthetic_barcodes.txt"
        )
        .unwrap());
        Self { root, spec }
    }
    fn write(&self, data: &str) {
        fs::write(
            self.root.join("spec.json"),
            serde_json::to_vec(&self.spec).unwrap(),
        )
        .unwrap();
        fs::write(self.root.join("synthetic_R1.fastq"), data).unwrap();
    }
    fn run(&self, command: &str, extra: &[&str], files: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_seqcheck"))
            .args([command, "-s"])
            .arg(self.root.join("spec.json"))
            .args(["-m", "rna", "-n", "0"])
            .args(extra)
            .args(files.iter().map(|f| self.root.join(f)))
            .output()
            .unwrap()
    }
    fn inspect(&self, extra: &[&str]) -> Vec<Value> {
        let output = self.run("inspect", extra, &["synthetic_R1.fastq"]);
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        String::from_utf8(output.stdout)
            .unwrap()
            .lines()
            .map(|line| serde_json::from_str(line).unwrap())
            .collect()
    }
}
impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.root);
    }
}

fn reads(sequences: &[&str]) -> String {
    sequences
        .iter()
        .map(|s| format!("@same comment\n{s}\n+\n{}\n", "I".repeat(s.len())))
        .collect()
}
fn metric(report: &Value, check: &str, name: &str) -> Value {
    report["results"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["check"] == check)
        .unwrap()["observed"]
        .as_array()
        .unwrap()
        .iter()
        .find(|m| m["name"] == name)
        .unwrap()["data"]["value"]
        .clone()
}

#[test]
fn inspection_and_joint_counts_agree_and_canonical_is_explicit() {
    let f = Fixture::new();
    f.write(&reads(&[
        "ACGTTTGGCCCC",
        "ACGTTTGNCCCC",
        "GGGGTTGGCCCC",
        "ACGTCTGGCCCC",
        "AC",
    ]));
    for (flags, expected) in [(vec![], 2), (vec!["--require-canonical"], 1)] {
        let rows = f.inspect(&flags);
        assert_eq!(rows.len(), 5);
        assert_eq!(
            rows.iter()
                .filter(|r| r["reads"][0]["agreement"] == "match")
                .count(),
            expected
        );
        assert_eq!(rows[0]["reads"][0]["name"], "same");
        assert_eq!(rows[1]["reads"][0]["record_index"], 2);
        assert_eq!(rows[4]["reads"][0]["agreement"], "mismatch");
        let mut args = flags.clone();
        args.extend(["--format", "json"]);
        let out = f.run("check", &args, &["synthetic_R1.fastq"]);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let report: Value = serde_json::from_slice(&out.stdout).unwrap();
        assert_eq!(metric(&report, "agreement", "matching_count"), expected);
        assert_eq!(metric(&report, "agreement", "unresolved_count"), 0);
    }
    let rows = f.inspect(&["--region-id", "barcode", "--finding", "offlist"]);
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0]["reads"][0]["record_index"], 3);
}

#[test]
fn extraction_preserves_header_sequence_and_quality_and_refuses_overwrite() {
    let f = Fixture::new();
    f.write("@same keep this header\r\nGGGGTT\r\nGGCCCC\r\n+\r\n!!!!!!\r\nIIIIII\r\n@same other\nACGTTTGGCCCC\n+\nIIIIIIIIIIII\n");
    let out = f.run(
        "extract",
        &["--finding", "offlist"],
        &["synthetic_R1.fastq"],
    );
    assert!(out.status.success());
    assert_eq!(
        String::from_utf8(out.stdout).unwrap(),
        "@same keep this header\nGGGGTTGGCCCC\n+\n!!!!!!IIIIII\n"
    );
    let rows = f.inspect(&["--finding", "low_quality"]);
    assert_eq!(rows.len(), 1);
    let observed = &rows[0]["reads"][0];
    assert_eq!(
        observed["regions"]
            .as_array()
            .unwrap()
            .iter()
            .map(|r| r["low_quality_bases"].as_u64().unwrap())
            .sum::<u64>(),
        6
    );
    let path = f.root.join("selected.fastq");
    let flags = ["--finding", "offlist", "-o", path.to_str().unwrap()];
    assert!(f
        .run("extract", &flags, &["synthetic_R1.fastq"])
        .status
        .success());
    let saved = fs::read(&path).unwrap();
    assert!(!f
        .run("extract", &flags, &["synthetic_R1.fastq"])
        .status
        .success());
    assert_eq!(fs::read(&path).unwrap(), saved);
}

#[test]
fn malformed_input_does_not_publish_output() {
    let f = Fixture::new();
    f.write(&(reads(&["ACGTTTGGCCCC"]) + "@broken\nACGT\n+\nI\n"));
    for command in ["inspect", "extract"] {
        let path = f.root.join(command);
        let out = f.run(
            command,
            &["-o", path.to_str().unwrap()],
            &["synthetic_R1.fastq"],
        );
        assert!(!out.status.success());
        assert!(!path.exists());
    }
    assert!(!fs::read_dir(&f.root).unwrap().any(|e| e
        .unwrap()
        .file_name()
        .to_string_lossy()
        .starts_with(".seqcheck-")));
}

#[test]
fn three_read_objects_are_selected_as_a_tuple_not_as_a_pair() {
    let mut f = Fixture::new();
    let reference = f.spec["sequence_spec"][0].clone();
    for (id, file) in [("index_read", "index.fastq"), ("other_read", "other.fastq")] {
        let mut read = reference.clone();
        read["read_id"] = json!(id);
        let primer_id = format!("{id}_primer");
        read["primer_id"] = json!(primer_id);
        let mut primer = f.spec["library_spec"][0]["regions"][0].clone();
        primer["region_id"] = json!(primer_id);
        primer["sequence"] = json!("");
        primer["min_len"] = json!(0);
        primer["max_len"] = json!(0);
        f.spec["library_spec"][0]["regions"]
            .as_array_mut()
            .unwrap()
            .insert(1, primer);
        read["files"][0]["file_id"] = json!(file);
        read["files"][0]["filename"] = json!(file);
        read["files"][0]["url"] = json!(file);
        f.spec["sequence_spec"].as_array_mut().unwrap().push(read);
    }
    f.write(&reads(&["ACGTTTGGCCCC", "ACGTTTGGCCCC"]));
    fs::write(
        f.root.join("index.fastq"),
        reads(&["GGGGTTGGCCCC", "ACGTTTGGCCCC"]),
    )
    .unwrap();
    fs::write(
        f.root.join("other.fastq"),
        reads(&["ACGTTTGGCCCC", "ACGTTTGGCCCC"]),
    )
    .unwrap();
    let files = ["synthetic_R1.fastq", "index.fastq", "other.fastq"];
    let out = f.run("inspect", &["--finding", "offlist"], &files);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let rows = String::from_utf8(out.stdout).unwrap();
    assert_eq!(rows.lines().count(), 1);
    let row: Value = serde_json::from_str(rows.trim()).unwrap();
    assert_eq!(row["reads"].as_array().unwrap().len(), 3);
    assert_eq!(row["complete_declared_tuple"], true);
    assert_eq!(row["supplied_tuple_agreement"], "mismatch");
    let id = row["reads"]
        .as_array()
        .unwrap()
        .iter()
        .find(|read| read["read_id"] == "index_read")
        .unwrap()["structure_pattern_id"]
        .as_str()
        .unwrap();
    let selected = f.run("inspect", &["--structure-pattern", id], &files);
    assert!(selected.status.success());
    assert_eq!(String::from_utf8(selected.stdout).unwrap(), rows);
    let structure_dir = f.root.join("structure-selected");
    let selected = f.run(
        "extract",
        &[
            "--structure-pattern",
            id,
            "--output-dir",
            structure_dir.to_str().unwrap(),
        ],
        &files,
    );
    assert!(selected.status.success());
    for (index, file) in files.iter().enumerate() {
        let text =
            fs::read_to_string(structure_dir.join(format!("{:02}", index + 1)).join(file)).unwrap();
        assert_eq!(text.lines().count(), 4);
    }
    let out = f.run("inspect", &["--agreement", "match"], &files);
    assert!(out.status.success());
    let rows = String::from_utf8(out.stdout).unwrap();
    assert_eq!(rows.lines().count(), 1);
    let row: Value = serde_json::from_str(rows.trim()).unwrap();
    assert_eq!(row["reads"][0]["record_index"], 2);
    assert_eq!(f.inspect(&[])[0]["complete_declared_tuple"], false);
    let dir = f.root.join("selected");
    let flags = [
        "--finding",
        "offlist",
        "--output-dir",
        dir.to_str().unwrap(),
    ];
    let out = f.run("extract", &flags, &files);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let marker: Value =
        serde_json::from_slice(&fs::read(dir.join("complete.json")).unwrap()).unwrap();
    assert_eq!(marker["seqcheck_version"], env!("CARGO_PKG_VERSION"));
    for file in marker["outputs"].as_array().unwrap() {
        assert_eq!(
            fs::read_to_string(file.as_str().unwrap())
                .unwrap()
                .lines()
                .count(),
            4
        );
    }
    let exported: Vec<_> = marker["outputs"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| p.as_str().unwrap())
        .collect();
    let out = f.run("check", &["--format", "json"], &exported);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let rechecked: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(
        rechecked["meta"]["seqcheck_version"],
        env!("CARGO_PKG_VERSION")
    );
    let mismatches: u64 = rechecked["results"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|r| r["check"] == "agreement")
        .map(|r| {
            r["observed"]
                .as_array()
                .unwrap()
                .iter()
                .find(|m| m["name"] == "mismatching_count")
                .unwrap()["data"]["value"]
                .as_u64()
                .unwrap()
        })
        .sum();
    assert_eq!(mismatches, 1);
    fs::write(f.root.join("other.fastq"), reads(&["ACGTTTGGCCCC"])).unwrap();
    assert!(!f.run("inspect", &[], &files).status.success());
    fs::write(
        f.root.join("other.fastq"),
        reads(&["ACGTTTGGCCCC", "ACGTTTGGCCCC"]).replace("@same", "@different"),
    )
    .unwrap();
    assert!(!f.run("inspect", &[], &files).status.success());
    assert!(f
        .run("inspect", &["--independent"], &files)
        .status
        .success());
}

#[test]
fn findings_are_evidence_not_unique_error_labels() {
    let f = Fixture::new();
    f.write(&reads(&["ACGTATTGCCCC", "ACGTAAGGCCCC"]));
    let rows = f.inspect(&["--region-id", "linker", "--finding", "displaced"]);
    assert_eq!(rows.len(), 1);
    let region = rows[0]["reads"][0]["regions"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["region_id"] == "linker")
        .unwrap();
    assert_eq!(region["sequence"]["expected_hits"], json!([5]));
    let rows = f.inspect(&[
        "--region-id",
        "linker",
        "--finding",
        "reverse_complement_hit",
    ]);
    assert_eq!(rows.len(), 1);
    assert!(!f
        .run(
            "inspect",
            &["--region-id", "not_a_region"],
            &["synthetic_R1.fastq"]
        )
        .status
        .success());
}

#[test]
fn unresolved_geometry_is_not_a_match_on_either_strand() {
    for strand in ["pos", "neg"] {
        let mut f = Fixture::new();
        let regions = f.spec["library_spec"][0]["regions"].as_array_mut().unwrap();
        regions.remove(3);
        regions[1]["sequence_type"] = json!("random");
        regions[1]["sequence"] = json!("XXXX");
        regions[1]["onlist"] = Value::Null;
        regions[1]["min_len"] = json!(2);
        if strand == "neg" {
            regions.reverse();
        }
        f.spec["library_spec"][0]["min_len"] = json!(12);
        f.spec["library_spec"][0]["max_len"] = json!(14);
        f.spec["library_spec"][0]["sequence"] = json!(if strand == "pos" {
            "AAAAXXXXTTXXXX"
        } else {
            "XXXXTTXXXXAAAA"
        });
        f.spec["sequence_spec"][0]["min_len"] = json!(8);
        f.spec["sequence_spec"][0]["max_len"] = json!(10);
        f.spec["sequence_spec"][0]["strand"] = json!(strand);
        f.write(&reads(&[if strand == "pos" {
            "ACTTGGGG"
        } else {
            "GTAACCCC"
        }]));
        let rows = f.inspect(&[]);
        assert_eq!(rows[0]["reads"][0]["agreement"], "unresolved");
        assert_eq!(rows[0]["supplied_tuple_agreement"], "unresolved");
        let out = f.run("check", &["--format", "json"], &["synthetic_R1.fastq"]);
        assert!(out.status.success());
        let report: Value = serde_json::from_slice(&out.stdout).unwrap();
        assert_eq!(metric(&report, "agreement", "matching_count"), 0);
        assert_eq!(metric(&report, "agreement", "unresolved_count"), 1);
    }
}

#[test]
fn negative_strand_evidence_uses_read_coordinates_and_palindromes_stay_ambiguous() {
    let mut f = Fixture::new();
    let mut primer = f.spec["library_spec"][0]["regions"][0].clone();
    primer["region_id"] = json!("end_primer");
    primer["sequence"] = json!("");
    primer["min_len"] = json!(0);
    primer["max_len"] = json!(0);
    f.spec["library_spec"][0]["regions"]
        .as_array_mut()
        .unwrap()
        .push(primer);
    f.spec["sequence_spec"][0]["primer_id"] = json!("end_primer");
    f.spec["sequence_spec"][0]["strand"] = json!("neg");
    f.write(&reads(&["ggggccaaacgt"]));
    let rows = f.inspect(&["--require-canonical"]);
    assert_eq!(rows[0]["reads"][0]["agreement"], "match");
    let linker = rows[0]["reads"][0]["regions"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["region_id"] == "linker")
        .unwrap();
    assert_eq!(linker["start"], 6);
    assert_eq!(linker["observed"], "AA");
    assert_eq!(linker["sequence"]["expected_hits"], json!([6, 7]));
    assert_eq!(linker["sequence"]["matches"], true);
    let checked = f.run(
        "check",
        &["--format", "json", "--require-canonical"],
        &["synthetic_R1.fastq"],
    );
    assert!(checked.status.success());
    let report: Value = serde_json::from_slice(&checked.stdout).unwrap();
    assert_eq!(
        metric(&report, "read_structure", "structure_patterns")[0]["pattern"],
        rows[0]["reads"][0]["structure_pattern"]
    );
    let mut f = Fixture::new();
    f.spec["library_spec"][0]["regions"][2]["sequence"] = json!("AT");
    f.spec["library_spec"][0]["sequence"] = json!("AAAANNNNATXXXXXX");
    f.write(&reads(&["ACGTATGGCCCC"]));
    let rows = f.inspect(&[]);
    let linker = rows[0]["reads"][0]["regions"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["region_id"] == "linker")
        .unwrap();
    assert_eq!(linker["sequence"]["matches"], true);
    assert_eq!(linker["sequence"]["expected_hits"], json!([4]));
    assert_eq!(linker["sequence"]["reverse_complement_hits"], json!([4]));
    assert_eq!(rows[0]["reads"][0]["agreement"], "match");
}

fn run_budget(f: &Fixture, command: &str, n: usize, extra: &[&str], files: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_seqcheck"))
        .args([command, "-s"])
        .arg(f.root.join("spec.json"))
        .args(["-m", "rna", "-n", &n.to_string(), "--sampling", "reservoir"])
        .args(extra)
        .args(files.iter().map(|name| f.root.join(name)))
        .output()
        .unwrap()
}
fn json_rows(out: Output) -> Vec<Value> {
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout)
        .unwrap()
        .lines()
        .map(|s| serde_json::from_str(s).unwrap())
        .collect()
}
#[test]
fn reservoir_replays_the_same_records_and_keeps_source_ordinals() {
    let f = Fixture::new();
    let data = (0..30)
        .map(|i| {
            format!(
                "@same original={i}\n{}\n+\nIIIIIIIIIIII\n",
                if i % 3 == 0 {
                    "GGGGTTGGCCCC"
                } else {
                    "ACGTTTGGCCCC"
                }
            )
        })
        .collect::<String>();
    f.write(&data);
    for n in [1, 7, 30, 40, 0] {
        let rows = json_rows(run_budget(&f, "inspect", n, &[], &["synthetic_R1.fastq"]));
        assert_eq!(rows.len(), if n == 0 { 30 } else { n.min(30) });
        let indices: Vec<_> = rows
            .iter()
            .map(|r| r["reads"][0]["record_index"].as_u64().unwrap())
            .collect();
        assert!(indices.windows(2).all(|w| w[0] < w[1]));
        if n == 7 {
            assert!(indices.iter().any(|i| *i > 7));
        }
        assert_eq!(
            rows,
            json_rows(run_budget(&f, "inspect", n, &[], &["synthetic_R1.fastq"]))
        );
        let output = run_budget(
            &f,
            "check",
            n,
            &["--format", "json"],
            &["synthetic_R1.fastq"],
        );
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let report: Value = serde_json::from_slice(&output.stdout).unwrap();
        assert_eq!(
            metric(&report, "agreement", "matching_count"),
            rows.iter()
                .filter(|r| r["supplied_tuple_agreement"] == "match")
                .count()
        );
        let output = run_budget(&f, "extract", n, &[], &["synthetic_R1.fastq"]);
        assert!(output.status.success());
        let extracted = String::from_utf8(output.stdout).unwrap();
        let expected = indices
            .iter()
            .map(|i| {
                data.lines()
                    .skip((*i as usize - 1) * 4)
                    .take(4)
                    .collect::<Vec<_>>()
                    .join("\n")
                    + "\n"
            })
            .collect::<String>();
        assert_eq!(extracted, expected);
    }
}
#[test]
fn reservoir_validates_discarded_records_and_reports_empty_selections() {
    let f = Fixture::new();
    f.write(&(reads(&vec!["ACGTTTGGCCCC"; 50]) + "@late\nACGT\n+\nII\n"));
    let out = f.root.join("out.jsonl");
    let result = run_budget(
        &f,
        "inspect",
        1,
        &["-o", out.to_str().unwrap()],
        &["synthetic_R1.fastq"],
    );
    assert!(!result.status.success());
    assert!(!out.exists());
    f.write(&reads(&["ACGTTTGGCCCC"; 5]));
    let summary = f.root.join("summary.json");
    let rows = json_rows(run_budget(
        &f,
        "inspect",
        2,
        &[
            "--finding",
            "offlist",
            "--summary",
            summary.to_str().unwrap(),
        ],
        &["synthetic_R1.fastq"],
    ));
    assert!(rows.is_empty());
    let value: Value = serde_json::from_slice(&fs::read(summary).unwrap()).unwrap();
    assert_eq!(value["inputs"][0]["selected_records"], 0);
    assert_eq!(value["inputs"][0]["inspected_records"], 2);
    assert_eq!(value["sampling"][0]["streamed_records_per_input"], 5);
}
#[test]
fn reservoir_does_not_zip_two_files_of_one_read_object() {
    let mut f = Fixture::new();
    let mut file = f.spec["sequence_spec"][0]["files"][0].clone();
    file["file_id"] = json!("lane2.fastq");
    file["filename"] = json!("lane2.fastq");
    file["url"] = json!("lane2.fastq");
    f.spec["sequence_spec"][0]["files"]
        .as_array_mut()
        .unwrap()
        .push(file);
    f.write(&reads(&["ACGTTTGGCCCC"; 5]));
    fs::write(f.root.join("lane2.fastq"), reads(&["GGGGTTGGCCCC"; 3])).unwrap();
    let files = ["synthetic_R1.fastq", "lane2.fastq"];
    let out = run_budget(&f, "inspect", 2, &[], &files);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("distinct read objects"));
    let rows = json_rows(run_budget(&f, "inspect", 2, &["--independent"], &files));
    assert_eq!(rows.len(), 4);
}
#[test]
fn metric_outputs_cannot_replace_sources_and_reports_accept_stdin() {
    use std::io::Write;
    use std::process::Stdio;
    let f = Fixture::new();
    f.write(&reads(&["ACGTTTGGCCCC"]));
    let path = f.root.join("synthetic_R1.fastq");
    let original = fs::read(&path).unwrap();
    let out = f.run(
        "check",
        &["-o", path.to_str().unwrap()],
        &["synthetic_R1.fastq"],
    );
    assert!(!out.status.success());
    assert_eq!(fs::read(path).unwrap(), original);
    let out = f.run("check", &["--format", "json"], &["synthetic_R1.fastq"]);
    assert!(out.status.success());
    let html = f.root.join("report.html");
    let mut child = Command::new(env!("CARGO_BIN_EXE_seqcheck"))
        .args(["report", "-i", "-", "-o"])
        .arg(&html)
        .stdin(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(&out.stdout).unwrap();
    let result = child.wait_with_output().unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert!(fs::read_to_string(html)
        .unwrap()
        .contains("<!DOCTYPE html>"));
}

#[test]
fn fixed_anchor_patterns_are_selectable_but_repeats_are_not_diagnosed() {
    let mut f = Fixture::new();
    let barcode = &mut f.spec["library_spec"][0]["regions"][1];
    barcode["sequence_type"] = json!("fixed");
    barcode["sequence"] = json!("ACGA");
    barcode["onlist"] = Value::Null;
    f.spec["library_spec"][0]["sequence"] = json!("AAAAACGATTXXXXXX");
    f.write(&reads(&[
        "GACGATTGGCCC",
        "TTACGAGGCCCC",
        "GGGGCCAATCGT",
        "ACGAACGATTCC",
    ]));
    for (kind, index) in [
        ("common_offset", 1),
        ("anchor_order_change", 2),
        ("reflected_reverse_complement", 3),
    ] {
        let rows = f.inspect(&["--pattern", kind]);
        assert_eq!(rows.len(), 1, "{kind}: {rows:?}");
        assert_eq!(rows[0]["reads"][0]["record_index"], index);
        assert_eq!(
            rows[0]["reads"][0]["patterns"][0]["anchors"]
                .as_array()
                .unwrap()
                .len(),
            2
        );
        let out = f.run("extract", &["--pattern", kind], &["synthetic_R1.fastq"]);
        assert!(out.status.success());
        assert_eq!(String::from_utf8(out.stdout).unwrap().lines().count(), 4);
    }
    assert!(f.inspect(&[])[3]["reads"][0]["patterns"]
        .as_array()
        .unwrap()
        .is_empty());
}

#[test]
fn qc_exit_policy_is_distinct_from_execution_errors() {
    let f = Fixture::new();
    f.write(&reads(&["ACGTTTGGCCCC"]).replace("IIIIIIIIIIII", "!!!!!!!!!!!!"));
    let files = ["synthetic_R1.fastq"];
    let out = f.run("quality", &["--format", "json"], &files);
    assert!(out.status.success());
    let out = f.run(
        "quality",
        &["--fail-on", "warning", "--format", "json"],
        &files,
    );
    assert_eq!(out.status.code(), Some(3));
    assert!(serde_json::from_slice::<Value>(&out.stdout).is_ok());
    assert!(f
        .run("quality", &["--fail-on", "error"], &files)
        .status
        .success());
    f.write("@r\nACGT\n+\nII\n");
    assert_eq!(
        f.run("quality", &["--fail-on", "warning"], &files)
            .status
            .code(),
        Some(1)
    );
    assert_eq!(
        f.run("quality", &["--invalid-option"], &files)
            .status
            .code(),
        Some(2)
    );
}
#[test]
fn reservoir_keeps_five_read_objects_synchronized_even_when_arguments_are_reordered() {
    let mut f = Fixture::new();
    let reference = f.spec["sequence_spec"][0].clone();
    let mut names = vec!["synthetic_R1.fastq".to_owned()];
    for j in 1..5 {
        let id = format!("index{j}");
        let name = format!("index{j}.fastq");
        let mut read = reference.clone();
        read["read_id"] = json!(id);
        let mut primer = f.spec["library_spec"][0]["regions"][0].clone();
        let primer_id = format!("origin{j}");
        primer["region_id"] = json!(primer_id);
        primer["sequence"] = json!("");
        primer["min_len"] = json!(0);
        primer["max_len"] = json!(0);
        f.spec["library_spec"][0]["regions"]
            .as_array_mut()
            .unwrap()
            .insert(1, primer);
        read["primer_id"] = json!(primer_id);
        read["files"][0]["file_id"] = json!(name);
        read["files"][0]["filename"] = json!(name);
        read["files"][0]["url"] = json!(name);
        f.spec["sequence_spec"].as_array_mut().unwrap().push(read);
        names.push(name);
    }
    let data = (0..30)
        .map(|i| format!("@observation{i} extra\nACGTTTGGCCCC\n+\nIIIIIIIIIIII\n"))
        .collect::<String>();
    f.write(&data);
    for file in &names[1..] {
        fs::write(f.root.join(file), &data).unwrap();
    }
    let files: Vec<_> = names.iter().map(String::as_str).collect();
    let first = json_rows(run_budget(&f, "inspect", 7, &[], &files));
    let reordered: Vec<_> = files.iter().rev().copied().collect();
    let second = json_rows(run_budget(&f, "inspect", 7, &[], &reordered));
    for (a, b) in first.iter().zip(second) {
        assert_eq!(a["complete_declared_tuple"], true);
        let ordinal = &a["reads"][0]["record_index"];
        assert!(a["reads"]
            .as_array()
            .unwrap()
            .iter()
            .chain(b["reads"].as_array().unwrap())
            .all(|r| &r["record_index"] == ordinal));
    }
    let report = run_budget(&f, "overlap", 7, &["--format", "json"], &files);
    assert!(
        report.status.success(),
        "{}",
        String::from_utf8_lossy(&report.stderr)
    );
    let report: Value = serde_json::from_slice(&report.stdout).unwrap();
    let overlapping: Vec<_> = report["results"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|r| r["check"] == "overlap")
        .collect();
    assert!(!overlapping.is_empty());
    for result in overlapping {
        for value in result["observed"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|v| v["name"] == "record_count_consistent")
        {
            assert_eq!(value["data"]["value"], true);
        }
    }
    // A malformed discarded tuple still invalidates reservoir selection.
    fs::write(
        f.root.join(&names[4]),
        data.replace("@observation29 ", "@wrong29 "),
    )
    .unwrap();
    let out = run_budget(&f, "inspect", 1, &[], &files);
    assert!(!out.status.success());
    assert!(out.stdout.is_empty());
}

#[test]
fn output_preflight_rejects_stale_directories_and_summary_aliases() {
    let f = Fixture::new();
    f.write(&reads(&["ACGTTTGGCCCC"]));
    let output = f.root.join("inspection.jsonl");
    let summary = f.root.join("summary.json");
    fs::write(&summary, "user data").unwrap();
    let out = f.run(
        "inspect",
        &[
            "-o",
            output.to_str().unwrap(),
            "--summary",
            summary.to_str().unwrap(),
        ],
        &["synthetic_R1.fastq"],
    );
    assert!(!out.status.success());
    assert!(!output.exists());
    assert_eq!(fs::read_to_string(&summary).unwrap(), "user data");
    let directory = f.root.join("selected");
    fs::create_dir(&directory).unwrap();
    fs::write(directory.join("stale.fastq"), "old").unwrap();
    assert!(!f
        .run(
            "extract",
            &["--output-dir", directory.to_str().unwrap()],
            &["synthetic_R1.fastq"]
        )
        .status
        .success());
    assert!(!directory.join("complete.json").exists());
    let empty = f.root.join("empty");
    fs::create_dir(&empty).unwrap();
    let marker = empty.join("complete.json");
    assert!(!f
        .run(
            "extract",
            &[
                "--output-dir",
                empty.to_str().unwrap(),
                "--summary",
                marker.to_str().unwrap()
            ],
            &["synthetic_R1.fastq"]
        )
        .status
        .success());
    assert_eq!(fs::read_dir(empty).unwrap().count(), 0);
}

#[test]
fn output_aliases_follow_case_insensitive_filesystem_names() {
    let f = Fixture::new();
    f.write(&reads(&["ACGTTTGGCCCC"]));
    fs::write(f.root.join("CaseProbe"), "").unwrap();
    if !f.root.join("caseprobe").exists() {
        return;
    }
    let lower = f.root.join("inspection.jsonl");
    let upper = f.root.join("INSPECTION.JSONL");
    let out = f.run(
        "inspect",
        &[
            "-o",
            lower.to_str().unwrap(),
            "--summary",
            upper.to_str().unwrap(),
        ],
        &["synthetic_R1.fastq"],
    );
    assert!(!out.status.success());
    assert!(!lower.exists());
    let dir = f.root.join("selected");
    fs::create_dir(&dir).unwrap();
    let marker = dir.join("COMPLETE.JSON");
    let out = f.run(
        "extract",
        &[
            "--output-dir",
            dir.to_str().unwrap(),
            "--summary",
            marker.to_str().unwrap(),
        ],
        &["synthetic_R1.fastq"],
    );
    assert!(!out.status.success());
    assert_eq!(fs::read_dir(&dir).unwrap().count(), 0);
    let first = dir.join("report.json");
    let second = f.root.join("SELECTED").join("report.json");
    let out = f.run(
        "inspect",
        &[
            "-o",
            first.to_str().unwrap(),
            "--summary",
            second.to_str().unwrap(),
        ],
        &["synthetic_R1.fastq"],
    );
    assert!(!out.status.success());
    assert!(!first.exists());
}

#[test]
fn unresolved_region_selection_includes_observations_and_extracted_reads() {
    let mut f = Fixture::new();
    f.spec["library_spec"][0]["regions"][3]["min_len"] = json!(1);
    f.spec["library_spec"][0]["min_len"] = json!(15);
    f.write(&reads(&["ACGTTTGGCCCC"]));
    let broad = f.inspect(&["-r", "cdna"]);
    let narrow = f.inspect(&["-r", "cdna", "--finding", "geometry_unresolved"]);
    assert_eq!(broad.len(), 1);
    assert_eq!(broad, narrow);
    assert_eq!(broad[0]["seqcheck_version"], env!("CARGO_PKG_VERSION"));
    let out = f.run("extract", &["-r", "cdna"], &["synthetic_R1.fastq"]);
    assert!(out.status.success());
    assert_eq!(
        String::from_utf8(out.stdout).unwrap(),
        reads(&["ACGTTTGGCCCC"])
    );
}

#[test]
fn extraction_preserves_gzip_names_and_writes_reusable_gzip() {
    let mut f = Fixture::new();
    let name = "synthetic_R1.fastq.gz";
    for field in ["file_id", "filename", "url"] {
        f.spec["sequence_spec"][0]["files"][0][field] = json!(name);
    }
    let data = reads(&["ACGTTTGGCCCC", "GGGGTTGGCCCC"]);
    f.write(&data);
    fs::write(f.root.join(name), data).unwrap();
    let dir = f.root.join("exported");
    let out = f.run(
        "extract",
        &[
            "--output-dir",
            dir.to_str().unwrap(),
            "--finding",
            "offlist",
        ],
        &[name],
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let output = dir.join("01").join(name);
    assert_eq!(&fs::read(&output).unwrap()[..2], &[0x1f, 0x8b]);
    let out = f.run("check", &["--format", "json"], &[output.to_str().unwrap()]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let report: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(metric(&report, "agreement", "mismatching_count"), 1);
    assert_eq!(metric(&report, "onlist", "offlist_count"), 1);
}

#[test]
fn structure_patterns_agree_across_check_inspect_and_extract() {
    let f = Fixture::new();
    // Both barcode identities have the same coarse linker ambiguity state.
    f.write(&reads(&[
        "ACGTTTTTCCCC",
        "TGCATTTTCCCC",
        "ACGTCTGGCCCC",
        "AC",
    ]));
    for flags in [vec![], vec!["--require-canonical"]] {
        let rows = f.inspect(&flags);
        assert_eq!(
            rows[0]["reads"][0]["structure_pattern_id"],
            rows[1]["reads"][0]["structure_pattern_id"]
        );
        let mut args = flags.clone();
        args.extend(["--format", "json"]);
        let out = f.run("check", &args, &["synthetic_R1.fastq"]);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let report: Value = serde_json::from_slice(&out.stdout).unwrap();
        let counts = metric(&report, "read_structure", "structure_patterns");
        assert_eq!(metric(&report, "read_structure", "sampled_count"), 4);
        assert_eq!(
            metric(&report, "read_structure", "distinct_pattern_count"),
            3
        );
        assert_eq!(
            counts
                .as_array()
                .unwrap()
                .iter()
                .map(|p| p["count"].as_u64().unwrap())
                .sum::<u64>(),
            4
        );
        for entry in counts.as_array().unwrap() {
            let expected: Vec<_> = rows
                .iter()
                .filter(|row| row["reads"][0]["structure_pattern_id"] == entry["id"])
                .collect();
            assert_eq!(expected.len() as u64, entry["count"].as_u64().unwrap());
            assert_eq!(
                expected[0]["reads"][0]["structure_pattern"],
                entry["pattern"]
            );
            assert_eq!(
                entry["fraction"].as_f64().unwrap(),
                expected.len() as f64 / 4.0
            );
            let mut selected = flags.clone();
            selected.extend(["--structure-pattern", entry["id"].as_str().unwrap()]);
            let inspected = f.inspect(&selected);
            assert_eq!(inspected, expected.into_iter().cloned().collect::<Vec<_>>());
            let extracted = f.run("extract", &selected, &["synthetic_R1.fastq"]);
            assert!(extracted.status.success());
            assert_eq!(
                String::from_utf8(extracted.stdout).unwrap().lines().count() / 4,
                inspected.len()
            );
        }
        let text = f.run("check", &flags, &["synthetic_R1.fastq"]);
        assert!(String::from_utf8(text.stdout)
            .unwrap()
            .contains("Read structure patterns: showing 3 of 3"));
    }
}

#[test]
fn shared_barcode_lists_resolve_jointly_in_check_inspect_and_extract() {
    let mut f = Fixture::new();
    let onlist = f.root.join("shared.txt");
    fs::write(&onlist, "ACGA\nCGTC\n").unwrap();
    let original = f.spec["library_spec"][0]["regions"].clone();
    let mut a = original[1].clone();
    a["region_id"] = json!("bc3");
    a["onlist"]["url"] = json!(onlist);
    let mut b = a.clone();
    b["region_id"] = json!("bc2");
    let mut linker = original[2].clone();
    linker["sequence"] = json!("TTAACC");
    linker["min_len"] = json!(6);
    linker["max_len"] = json!(6);
    f.spec["library_spec"][0]["regions"] = json!([original[0], a, linker, b]);
    f.spec["library_spec"][0]["sequence"] = json!("AAAANNNNTTAACCNNNN");
    f.spec["library_spec"][0]["min_len"] = json!(18);
    f.spec["library_spec"][0]["max_len"] = json!(18);
    f.spec["sequence_spec"][0]["min_len"] = json!(14);
    f.spec["sequence_spec"][0]["max_len"] = json!(14);
    let sequence = "ACGATTAACCCGTC";
    let reverse = seqcheck::sequence::reverse_complement_sequence(sequence);
    let input = reads(&[sequence, &format!("G{sequence}"), &reverse]);
    f.write(&input);
    let rows = f.inspect(&[]);
    for (index, row) in rows.iter().enumerate() {
        let read = &row["reads"][0];
        let structure = &read["structure_pattern"];
        assert_eq!(structure["schema_version"], "0.2.0");
        let joint = &structure["joint_placement"];
        assert_eq!(joint["matched_regions"], 3);
        assert_eq!(joint["preserved_gaps"], 2);
        for r in 0..3 {
            assert_eq!(joint["regions"][r]["localization"]["status"], "resolved");
            assert_eq!(
                joint["regions"][r]["localization"]["orientation"],
                if index == 2 {
                    "reverse_complement"
                } else {
                    "expected"
                }
            );
            if index < 2 {
                assert_eq!(joint["regions"][r]["localization"]["offset"], index);
            }
        }
        for r in [0, 2] {
            assert_eq!(
                structure["regions"][r]["localization"]["status"],
                "ambiguous"
            );
        }
        assert_eq!(
            read["agreement"],
            if index == 0 { "match" } else { "mismatch" }
        );
    }
    let out = f.run("check", &["--format", "json"], &["synthetic_R1.fastq"]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let report: Value = serde_json::from_slice(&out.stdout).unwrap();
    let counts = metric(&report, "read_structure", "structure_patterns");
    for row in &rows {
        let read = &row["reads"][0];
        let id = read["structure_pattern_id"].as_str().unwrap();
        let entry = counts
            .as_array()
            .unwrap()
            .iter()
            .find(|p| p["id"] == id)
            .unwrap();
        assert_eq!(entry["count"], 1);
        assert_eq!(entry["pattern"], read["structure_pattern"]);
        let out = f.run(
            "extract",
            &["--structure-pattern", id],
            &["synthetic_R1.fastq"],
        );
        assert!(out.status.success());
        let index = read["record_index"].as_u64().unwrap() as usize - 1;
        let expected: String = input
            .lines()
            .skip(index * 4)
            .take(4)
            .map(|line| format!("{line}\n"))
            .collect();
        assert_eq!(String::from_utf8(out.stdout).unwrap(), expected);
    }
}

#[test]
fn structure_limit_is_explicit_and_never_publishes_partial_reports() {
    let f = Fixture::new();
    f.write(&reads(&["ACGTTTGGCCCC", "ACGTCTGGCCCC"]));
    let output = f.root.join("counts.json");
    let out = f.run(
        "check",
        &[
            "--format",
            "json",
            "--max-structure-patterns",
            "1",
            "-o",
            output.to_str().unwrap(),
        ],
        &["synthetic_R1.fastq"],
    );
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("no counts were dropped"));
    assert!(!output.exists());
    let out = f.run(
        "check",
        &["--max-structure-patterns", "0"],
        &["synthetic_R1.fastq"],
    );
    assert_eq!(out.status.code(), Some(2));
    let out = f.run(
        "inspect",
        &["--structure-pattern", "bad"],
        &["synthetic_R1.fastq"],
    );
    assert_eq!(out.status.code(), Some(2));
    f.write("");
    let out = f.run("check", &["--format", "json"], &["synthetic_R1.fastq"]);
    assert!(out.status.success());
    let report: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(
        metric(&report, "read_structure", "structure_patterns"),
        json!([])
    );
    assert_eq!(
        metric(&report, "read_structure", "top_10_fraction"),
        Value::Null
    );
}

#[test]
fn compound_anchor_patterns_agree_in_check_inspect_and_extract() {
    let mut f = Fixture::new();
    let barcode = &mut f.spec["library_spec"][0]["regions"][1];
    barcode["sequence_type"] = json!("fixed");
    barcode["sequence"] = json!("ACGA");
    barcode["onlist"] = Value::Null;
    f.spec["library_spec"][0]["sequence"] = json!("AAAAACGATTXXXXXX");
    // The first anchor is reversed; the second is two bases late. No base is corrected.
    f.write(&reads(&["ACGATTGGCCCC", "TCGTGGTTCCCC", "TCGTGGTTCCCC"]));
    let all = f.inspect(&[]);
    let compound = &all[1]["reads"][0];
    assert_eq!(compound["patterns"][0]["kind"], "mixed_orientation");
    assert_eq!(compound["patterns"][1]["kind"], "anchor_spacing_change");
    assert_eq!(
        compound["patterns"][0]["anchors"][0]["orientation"],
        "reverse_complement"
    );
    let output = f.run("check", &["--format", "json"], &["synthetic_R1.fastq"]);
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let report: Value = serde_json::from_slice(&output.stdout).unwrap();
    let counts = metric(&report, "read_structure", "mechanical_patterns");
    assert_eq!(counts.as_array().unwrap().len(), 2);
    for entry in counts.as_array().unwrap() {
        assert_eq!(entry["count"], 2);
        assert_eq!(entry["fraction"], json!(2.0 / 3.0));
        let kind = entry["kind"].as_str().unwrap();
        assert_eq!(f.inspect(&["--pattern", kind]).len(), 2);
        let selected = f.run("extract", &["--pattern", kind], &["synthetic_R1.fastq"]);
        assert!(selected.status.success());
        assert_eq!(
            String::from_utf8(selected.stdout).unwrap(),
            reads(&["TCGTGGTTCCCC", "TCGTGGTTCCCC"])
        );
    }
    for entry in metric(&report, "read_structure", "structure_patterns")
        .as_array()
        .unwrap()
    {
        let inspected = all
            .iter()
            .find(|row| row["reads"][0]["structure_pattern_id"] == entry["id"])
            .unwrap();
        assert_eq!(entry["pattern"], inspected["reads"][0]["structure_pattern"]);
        assert_eq!(
            entry["mechanical_patterns"],
            inspected["reads"][0]["patterns"]
        );
    }
}
