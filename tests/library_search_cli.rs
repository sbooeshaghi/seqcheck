use serde_json::{json, Value};
use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};

struct Fixture {
    dir: tempfile::TempDir,
    spec: Value,
}

impl Fixture {
    fn new() -> Self {
        let dir = tempfile::tempdir().unwrap();
        let assay = seqspec::utils::load_spec_path(std::path::Path::new(
            "tests/fixtures/synthetic/spec_0_5.yaml",
        ))
        .unwrap();
        let mut spec = serde_json::to_value(assay).unwrap();
        let template = spec["library_spec"][0]["regions"][0].clone();
        let leaf = |id: &str, kind: &str, sequence: &str| {
            let mut r = template.clone();
            r["region_id"] = json!(id);
            r["sequence_type"] = json!(kind);
            r["sequence"] = json!(sequence);
            r["min_len"] = json!(sequence.len());
            r["max_len"] = json!(sequence.len());
            r
        };
        let mut barcode = leaf("foreign_barcode", "onlist", "NNNN");
        let mut list = spec["library_spec"][0]["regions"][1]["onlist"].clone();
        fs::write(dir.path().join("barcodes.txt"), "AAGC\nGTTC\n").unwrap();
        list["url"] = json!(dir.path().join("barcodes.txt"));
        barcode["onlist"] = list;
        let regions = vec![
            leaf("primer", "fixed", "ATGCCGTA"),
            leaf("insert", "random", &"X".repeat(40)),
            leaf("foreign_linker", "fixed", "GACTTAGCCTGA"),
            barcode,
            leaf("primer2", "fixed", "CCGGAATTCGGA"),
        ];
        spec["library_spec"][0]["sequence"] = json!(regions
            .iter()
            .map(|r| r["sequence"].as_str().unwrap())
            .collect::<String>());
        spec["library_spec"][0]["min_len"] = json!(76);
        spec["library_spec"][0]["max_len"] = json!(76);
        spec["library_spec"][0]["regions"] = json!(regions);
        spec["sequence_spec"][0]["min_len"] = json!(40);
        spec["sequence_spec"][0]["max_len"] = json!(40);
        let mut mate = spec["sequence_spec"][0].clone();
        mate["read_id"] = json!("synthetic_R2");
        mate["primer_id"] = json!("primer2");
        mate["strand"] = json!("neg");
        mate["min_len"] = json!(16);
        mate["max_len"] = json!(16);
        for field in ["file_id", "filename", "url"] {
            mate["files"][0][field] = json!("synthetic_R2.fastq");
        }
        spec["sequence_spec"].as_array_mut().unwrap().push(mate);
        Self { dir, spec }
    }
    fn path(&self, p: &str) -> PathBuf {
        self.dir.path().join(p)
    }
    fn write(&self, r1: &[String]) {
        fs::write(
            self.path("spec.json"),
            serde_json::to_vec(&self.spec).unwrap(),
        )
        .unwrap();
        for (mate, sequences) in [
            (1, r1.to_vec()),
            (2, vec!["GCTTTCAGGCTAAGTC".to_string(); r1.len()]),
        ] {
            let text = sequences
                .iter()
                .enumerate()
                .map(|(i, s)| format!("@r{i}/{mate}\n{s}\n+\n{}\n", "I".repeat(s.len())))
                .collect::<String>();
            fs::write(self.path(&format!("synthetic_R{mate}.fastq")), text).unwrap();
        }
    }
    fn run(&self, command: &str, flags: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_seqcheck"))
            .args([command, "-s"])
            .arg(self.path("spec.json"))
            .args(["-m", "rna", "-n", "0"])
            .args(flags)
            .arg(self.path("synthetic_R1.fastq"))
            .arg(self.path("synthetic_R2.fastq"))
            .output()
            .unwrap()
    }
}

fn ok(out: &Output) {
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
}
fn metric<'a>(r: &'a Value, name: &str) -> &'a Value {
    &r["observed"]
        .as_array()
        .unwrap()
        .iter()
        .find(|m| m["name"] == name)
        .unwrap()["data"]["value"]
}
fn rows(out: &Output) -> Vec<Value> {
    ok(out);
    String::from_utf8(out.stdout.clone())
        .unwrap()
        .lines()
        .map(|s| serde_json::from_str(s).unwrap())
        .collect()
}

#[test]
fn shared_search_preserves_agreement_and_distinguishes_ordered_evidence() {
    let f = Fixture::new();
    f.write(&[
        format!("GACTTAGCCTGAAAGC{}", "G".repeat(24)),
        "G".repeat(40),
        format!("AAGCGACTTAGCCTGA{}", "G".repeat(24)),
        format!("GCTTTCAGGCTAAGTC{}", "G".repeat(24)),
        format!("GACTTAGCCTGAAAGCGACTTAGCCTGAAAGC{}", "G".repeat(8)),
    ]);
    let baseline = rows(&f.run("inspect", &[]));
    let annotated = rows(&f.run("inspect", &["--library-search"]));
    for (a, b) in baseline.iter().zip(&annotated) {
        assert_eq!(a["supplied_tuple_agreement"], b["supplied_tuple_agreement"]);
        assert_eq!(b["supplied_tuple_agreement"], "match");
        for i in 0..2 {
            let mut updated = b["reads"][i].clone();
            updated.as_object_mut().unwrap().remove("library_search");
            assert_eq!(a["reads"][i], updated);
        }
    }
    assert_eq!(
        annotated
            .iter()
            .map(|r| r["reads"][0]["library_search"]["ordered_pairs"]
                .as_array()
                .unwrap()
                .len())
            .collect::<Vec<_>>(),
        vec![1, 0, 0, 1, 0]
    );
    assert_eq!(
        annotated[0]["library_shared_onlist_hits"][0]["same_library_sequence"],
        true
    );
    assert_eq!(
        annotated[0]["reads"][0]["library_search"]["hits"][0]["placement"],
        "outside_declared_span"
    );
    for hit in annotated[0]["reads"][1]["library_search"]["hits"]
        .as_array()
        .unwrap()
    {
        assert_eq!(hit["placement"], "expected");
    }
    let output = f.run("check", &["--library-search", "--format", "json"]);
    ok(&output);
    let report: Value = serde_json::from_slice(&output.stdout).unwrap();
    let baseline_check = f.run("check", &["--format", "json"]);
    ok(&baseline_check);
    let baseline_report: Value = serde_json::from_slice(&baseline_check.stdout).unwrap();
    assert_eq!(
        report["results"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|r| r["check"] != "library_search")
            .cloned()
            .collect::<Vec<_>>(),
        *baseline_report["results"].as_array().unwrap()
    );
    let results = report["results"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|r| r["check"] == "library_search")
        .collect::<Vec<_>>();
    assert_eq!(results.len(), 2);
    assert_eq!(metric(results[0], "sampled_count"), 5);
    assert_eq!(metric(results[0], "unexpected_fixed_reads"), 4);
    assert_eq!(metric(results[0], "unexpected_ordered_pair_reads"), 2);
    assert_eq!(metric(results[1], "unexpected_ordered_pair_reads"), 0);
    let selected = rows(&f.run(
        "inspect",
        &[
            "--library-search",
            "--library-unexpected-only",
            "--region-id",
            "foreign_linker",
        ],
    ));
    assert_eq!(selected.len(), 4);
    assert!(selected
        .iter()
        .all(|r| r["reads"].as_array().unwrap().len() == 2));
}

#[test]
fn limit_fails_without_publishing_truncated_inspection_and_filter_rejects_option() {
    let f = Fixture::new();
    f.write(&[format!("GACTTAGCCTGAAAGC{}", "G".repeat(24))]);
    let path = f.path("observations.jsonl");
    let out = f.run(
        "inspect",
        &[
            "--library-search",
            "--library-max-hits",
            "1",
            "-o",
            path.to_str().unwrap(),
        ],
    );
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("library search exceeds"));
    assert!(!path.exists());
    let out = f.run(
        "filter",
        &[
            "--library-search",
            "--output-dir",
            f.path("filtered").to_str().unwrap(),
        ],
    );
    assert!(!out.status.success());
    assert!(!f.path("filtered").exists());
}

#[test]
fn truncated_regions_do_not_use_shorter_barcode_matches_and_empty_counts_are_explicit() {
    let mut f = Fixture::new();
    f.spec["sequence_spec"][0]["max_len"] = json!(2);
    f.spec["sequence_spec"][0]["min_len"] = json!(2);
    f.spec["sequence_spec"][1]["max_len"] = json!(2);
    f.spec["sequence_spec"][1]["min_len"] = json!(2);
    f.write(&["AA".to_string()]);
    fs::write(f.path("synthetic_R2.fastq"), "@r0/2\nGC\n+\nII\n").unwrap();
    let observations = rows(&f.run("inspect", &["--library-search"]));
    assert!(observations[0]["reads"][0]["library_search"]["hits"]
        .as_array()
        .unwrap()
        .is_empty());
    assert!(observations[0]["reads"][1]["library_search"]["hits"]
        .as_array()
        .unwrap()
        .is_empty());
    f.write(&[]);
    let out = f.run("check", &["--library-search", "--format", "json"]);
    ok(&out);
    let report: Value = serde_json::from_slice(&out.stdout).unwrap();
    for r in report["results"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|r| r["check"] == "library_search")
    {
        assert_eq!(metric(r, "sampled_count"), 0);
    }
}

#[test]
fn uncertain_geometry_and_isolated_barcodes_are_not_structural_evidence() {
    let f = Fixture::new();
    f.write(&[format!("AAGC{}", "G".repeat(36))]);
    let observations = rows(&f.run("inspect", &["--library-search"]));
    let search = &observations[0]["reads"][0]["library_search"];
    assert!(!search["hits"].as_array().unwrap().is_empty());
    assert!(search["ordered_pairs"].as_array().unwrap().is_empty());
    assert_eq!(observations[0]["supplied_tuple_agreement"], "match");
    let mut f = Fixture::new();
    f.spec["library_spec"][0]["regions"][1]["min_len"] = json!(20);
    f.spec["library_spec"][0]["min_len"] = json!(56);
    f.write(&[format!("GACTTAGCCTGAAAGC{}", "G".repeat(24))]);
    let observations = rows(&f.run("inspect", &["--library-search"]));
    let search = &observations[0]["reads"][0]["library_search"];
    let linker = search["hits"]
        .as_array()
        .unwrap()
        .iter()
        .find(|h| h["region_id"] == "foreign_linker")
        .unwrap();
    assert_eq!(linker["placement"], "unresolved");
    assert!(search["ordered_pairs"].as_array().unwrap().is_empty());
}

#[test]
fn two_long_anchors_test_spacing_without_assuming_barcode_identity() {
    let f = Fixture::new();
    f.write(&[format!("GACTTAGCCTGAAAAACCGGAATTCGGA{}", "G".repeat(12))]);
    let observations = rows(&f.run("inspect", &["--library-search"]));
    let search = &observations[0]["reads"][0]["library_search"];
    let pairs = search["fixed_anchor_pairs"].as_array().unwrap();
    assert_eq!(pairs.len(), 1);
    assert_eq!(pairs[0]["gap"], 4);
    assert_eq!(pairs[0]["region_ids"], json!(["foreign_linker", "primer2"]));
    assert_eq!(pairs[0]["unexpected"], true);
    assert!(search["ordered_pairs"].as_array().unwrap().is_empty());
    f.write(&[format!("GACTTAGCCTGAAAAAACCGGAATTCGGA{}", "G".repeat(11))]);
    let observations = rows(&f.run("inspect", &["--library-search"]));
    assert!(
        observations[0]["reads"][0]["library_search"]["fixed_anchor_pairs"]
            .as_array()
            .unwrap()
            .is_empty()
    );
    let mut f = Fixture::new();
    f.spec["library_spec"][0]["regions"][3]["min_len"] = json!(3);
    f.spec["library_spec"][0]["min_len"] = json!(75);
    f.write(&[format!("GACTTAGCCTGAAAAACCGGAATTCGGA{}", "G".repeat(12))]);
    let observations = rows(&f.run("inspect", &["--library-search"]));
    assert!(
        observations[0]["reads"][0]["library_search"]["fixed_anchor_pairs"]
            .as_array()
            .unwrap()
            .is_empty()
    );
}
