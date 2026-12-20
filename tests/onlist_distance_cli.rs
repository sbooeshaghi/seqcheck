use serde_json::{json, Value};
use std::fs;
use std::process::{Command, Output};

struct Fixture {
    dir: tempfile::TempDir,
}

impl Fixture {
    fn new(entries: &[&str], reads: &[&str]) -> Self {
        let dir = tempfile::tempdir().unwrap();
        let mut spec = serde_json::to_value(
            seqspec::utils::load_spec_path(std::path::Path::new(
                "tests/fixtures/synthetic/spec_0_5.yaml",
            ))
            .unwrap(),
        )
        .unwrap();
        let path = dir.path().join("barcodes.txt");
        fs::write(&path, entries.join("\n") + "\n").unwrap();
        spec["library_spec"][0]["regions"][1]["onlist"]["url"] = json!(path);
        fs::write(
            dir.path().join("spec.json"),
            serde_json::to_vec(&spec).unwrap(),
        )
        .unwrap();
        let content = reads
            .iter()
            .enumerate()
            .map(|(i, sequence)| {
                format!("@read{i}\n{sequence}\n+\n{}\n", "I".repeat(sequence.len()))
            })
            .collect::<String>();
        fs::write(dir.path().join("synthetic_R1.fastq"), content).unwrap();
        Self { dir }
    }

    fn run(&self, command: &str, extra: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_seqcheck"))
            .args([command, "-s"])
            .arg(self.dir.path().join("spec.json"))
            .args(["-m", "rna", "-n", "0", "--format", "json"])
            .args(extra)
            .arg(self.dir.path().join("synthetic_R1.fastq"))
            .output()
            .unwrap()
    }

    fn report(&self, command: &str, extra: &[&str]) -> Value {
        let output = self.run(command, extra);
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        serde_json::from_slice(&output.stdout).unwrap()
    }
}

fn onlist(report: &Value) -> &Value {
    report["results"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["check"] == "onlist")
        .unwrap()
}

fn metric<'a>(report: &'a Value, name: &str) -> &'a Value {
    &onlist(report)["observed"]
        .as_array()
        .unwrap()
        .iter()
        .find(|m| m["name"] == name)
        .unwrap()["data"]["value"]
}

fn without_diagnostics(mut report: Value) -> Value {
    for result in report["results"].as_array_mut().unwrap() {
        for source in ["expected", "observed"] {
            if let Some(metrics) = result.get_mut(source).and_then(Value::as_array_mut) {
                metrics.retain(|m| !m["name"].as_str().unwrap().starts_with("distance_"));
            }
        }
    }
    report
}

#[test]
fn exact_qc_and_joint_agreement_are_unchanged() {
    let f = Fixture::new(
        &["CAAA", "CCAA"],
        &[
            "CAAATTAAAAAA",
            "AAAATTAAAAAA",
            "AAANTTAAAAAA",
            "GGGGTTAAAAAA",
            "AC",
        ],
    );
    for command in ["onlist", "check"] {
        let baseline = f.report(command, &[]);
        let diagnostic = f.report(command, &["--distance", "hamming:2"]);
        assert_eq!(without_diagnostics(diagnostic.clone()), baseline);
        assert_eq!(metric(&diagnostic, "exact_onlist_count"), 1);
        assert_eq!(metric(&diagnostic, "covered_count"), 4);
        assert_eq!(metric(&diagnostic, "short_read_count"), 1);
        assert_eq!(
            metric(&diagnostic, "distance_counts")[1]["unique_nearest_count"],
            1
        );
        assert_eq!(
            metric(&diagnostic, "distance_unique_nearest_with_competing_count"),
            1
        );
        assert_eq!(metric(&diagnostic, "distance_noncanonical_count"), 1);
        assert_eq!(metric(&diagnostic, "distance_no_candidate_count"), 1);
        let profile = &metric(&diagnostic, "distance_edit_profile")[0];
        assert_eq!(profile["region_position"], 1);
        assert_eq!(profile["read_position"], 1);
        assert_eq!(profile["observed_base"], "A");
        assert_eq!(profile["candidate_base"], "C");
        assert_eq!(profile["q30_count"], 1);
        assert_eq!(profile["mean_phred"], 40.0);
        assert_eq!(
            f.run(command, &["--fail-on", "warning"]).status.code(),
            f.run(
                command,
                &["--distance", "hamming:2", "--fail-on", "warning"]
            )
            .status
            .code()
        );
    }
}

#[test]
fn default_radius_is_one_and_ties_are_not_profiled() {
    let f = Fixture::new(&["CAAA", "GAAA"], &["AAAATTAAAAAA"]);
    let short = f.report("onlist", &["--distance", "hamming"]);
    let explicit = f.report("onlist", &["--distance", "hamming:1"]);
    assert_eq!(short, explicit);
    assert_eq!(
        metric(&short, "distance_counts")[1]["ambiguous_nearest_count"],
        1
    );
    assert_eq!(metric(&short, "distance_profiled_read_count"), 0);
    assert!(metric(&short, "distance_edit_profile")
        .as_array()
        .unwrap()
        .is_empty());
}

#[test]
fn levenshtein_can_detect_paired_indels_without_moving_the_slice() {
    let f = Fixture::new(&["ACGT"], &["CGTATTAAAAAA"]);
    let hamming = f.report("onlist", &["--distance", "hamming:2"]);
    let edit = f.report("onlist", &["--distance", "levenshtein:2"]);
    assert_eq!(metric(&hamming, "distance_no_candidate_count"), 1);
    assert_eq!(
        metric(&edit, "distance_counts")[2]["unique_nearest_count"],
        1
    );
    assert_eq!(metric(&edit, "distance_profiled_read_count"), 1);
    let profile = metric(&edit, "distance_edit_profile").as_array().unwrap();
    assert!(profile
        .iter()
        .any(|r| r["kind"] == "deletion_in_observed" && r["mean_phred"].is_null()));
    assert!(profile
        .iter()
        .any(|r| r["kind"] == "insertion_in_observed" && r["q30_count"] == 1));
}

#[test]
fn bad_distance_arguments_fail_before_reading_inputs() {
    for value in ["hamming:0", "hamming:3", "hamming:", "levenshtein:2:1", "2"] {
        let output = Command::new(env!("CARGO_BIN_EXE_seqcheck"))
            .args(["onlist", "--distance", value])
            .output()
            .unwrap();
        assert_eq!(output.status.code(), Some(2));
    }
}

#[test]
fn filter_does_not_accept_diagnostic_flags() {
    let output = Command::new(env!("CARGO_BIN_EXE_seqcheck"))
        .args(["filter", "--distance", "hamming:2"])
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&output.stderr).contains("unexpected argument '--distance'"));
}

#[test]
fn negative_partial_projection_uses_read_coordinates_and_qualities() {
    let dir = tempfile::tempdir().unwrap();
    let mut spec = serde_json::to_value(
        seqspec::utils::load_spec_path(std::path::Path::new("tests/fixtures/neg_onlist/spec.yaml"))
            .unwrap(),
    )
    .unwrap();
    spec["sequence_spec"][0]["min_len"] = json!(4);
    spec["sequence_spec"][0]["max_len"] = json!(4);
    spec["library_spec"][0]["regions"][0]["onlist"]["url"] =
        json!(fs::canonicalize("tests/fixtures/neg_onlist/onlists/barcodes.txt").unwrap());
    let path = dir.path().join("spec.json");
    fs::write(&path, serde_json::to_vec(&spec).unwrap()).unwrap();
    let fastq = dir.path().join("neg.fastq");
    fs::write(&fastq, "@negative\nGGAT\n+\n!!I?\n").unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_seqcheck"))
        .args(["onlist", "-s"])
        .arg(path)
        .args(["-m", "rna", "--format", "json", "--distance", "hamming:2"])
        .arg(fastq)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let report: Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(metric(&report, "projected_onlist_entry_count"), 2);
    assert_eq!(
        metric(&report, "distance_counts")[1]["unique_nearest_count"],
        1
    );
    let row = &metric(&report, "distance_edit_profile")[0];
    assert_eq!(row["region_position"], 2);
    assert_eq!(row["read_position"], 4);
    assert_eq!(row["observed_base"], "T");
    assert_eq!(row["candidate_base"], "C");
    assert_eq!(row["mean_phred"], 30.0);
}
