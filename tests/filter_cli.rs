use serde_json::{json, Value};
use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};

struct Fixture {
    dir: tempfile::TempDir,
    spec: Value,
}
impl Fixture {
    fn new() -> Self {
        let dir = tempfile::tempdir().unwrap();
        let spec = seqspec::utils::load_spec_path(std::path::Path::new(
            "tests/fixtures/synthetic/spec_0_5.yaml",
        ))
        .unwrap();
        let mut spec = serde_json::to_value(spec).unwrap();
        spec["library_spec"][0]["regions"][1]["onlist"]["url"] = json!(fs::canonicalize(
            "tests/fixtures/synthetic/onlists/synthetic_barcodes.txt"
        )
        .unwrap());
        Self { dir, spec }
    }
    fn path(&self, name: &str) -> PathBuf {
        self.dir.path().join(name)
    }
    fn write(&self, sequences: &[&str]) {
        fs::write(
            self.path("spec.json"),
            serde_json::to_vec(&self.spec).unwrap(),
        )
        .unwrap();
        let reads: String = sequences
            .iter()
            .enumerate()
            .map(|(i, s)| format!("@read{i}/1 comment\n{s}\n+\n{}\n", "I".repeat(s.len())))
            .collect();
        fs::write(self.path("synthetic_R1.fastq"), reads).unwrap();
    }
    fn run(&self, extra: &[&str], files: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_seqcheck"))
            .args(["filter", "-s"])
            .arg(self.path("spec.json"))
            .args(["-m", "rna", "--output-dir"])
            .arg(self.path("filtered"))
            .args(extra)
            .args(files.iter().map(|f| self.path(f)))
            .output()
            .unwrap()
    }
    fn summary(&self) -> Value {
        serde_json::from_slice(&fs::read(self.path("filtered/summary.json")).unwrap()).unwrap()
    }
}

fn success(out: &Output) {
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
}

fn paired_fixture(file_tuples: usize) -> Fixture {
    let mut f = Fixture::new();
    let mut mate = f.spec["sequence_spec"][0].clone();
    mate["read_id"] = json!("synthetic_R2");
    mate["strand"] = json!("neg");
    mate["primer_id"] = json!("primer2");
    let mut primer = f.spec["library_spec"][0]["regions"][0].clone();
    primer["region_id"] = json!("primer2");
    f.spec["library_spec"][0]["regions"]
        .as_array_mut()
        .unwrap()
        .push(primer);
    f.spec["library_spec"][0]["sequence"] = json!("AAAANNNNTTXXXXXXAAAA");
    f.spec["library_spec"][0]["min_len"] = json!(20);
    f.spec["library_spec"][0]["max_len"] = json!(20);
    f.spec["sequence_spec"].as_array_mut().unwrap().push(mate);
    for read in 0..2 {
        let template = f.spec["sequence_spec"][read]["files"][0].clone();
        f.spec["sequence_spec"][read]["files"] = json!((0..file_tuples)
            .map(|row| {
                let mut file = template.clone();
                let name = format!("lane{}_R{}.fastq", row + 1, read + 1);
                file["file_id"] = json!(name);
                file["filename"] = json!(name);
                file["url"] = json!(name);
                file
            })
            .collect::<Vec<_>>());
    }
    f.write(&[]);
    f
}

fn write_pair_lane(f: &Fixture, lane: usize, records: usize) {
    for (read, seq) in [(1, "ACGTTTGGCCCC"), (2, "GGGGCCAAACGT")] {
        let data = (0..records)
            .map(|i| format!("@lane{lane}_read{i}/{read} comment\n{seq}\n+\nIIIIIIIIIIII\n"))
            .collect::<String>();
        fs::write(f.path(&format!("lane{lane}_R{read}.fastq")), data).unwrap();
    }
}

#[test]
fn synchronized_commands_respect_file_positions_even_for_identical_record_names() {
    let f = paired_fixture(2);
    write_pair_lane(&f, 1, 1);
    fs::copy(f.path("lane1_R2.fastq"), f.path("lane2_R2.fastq")).unwrap();
    let run = |command: &str, flags: &[&str], mate: &str| {
        Command::new(env!("CARGO_BIN_EXE_seqcheck"))
            .current_dir(f.dir.path())
            .args([command, "-m", "rna", "-s", "spec.json"])
            .args(flags)
            .args(["lane1_R1.fastq", mate])
            .output()
            .unwrap()
    };
    for (command, options) in [
        ("inspect", &[][..]),
        ("extract", &["--output-dir", "wrong"][..]),
        ("check", &["--sampling", "reservoir", "-n", "1"][..]),
    ] {
        let out = run(command, options, "lane2_R2.fastq");
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr).contains("same declared file tuple"));
    }
    assert!(!f.path("wrong").exists());
    let out = run("inspect", &[], "lane1_R2.fastq");
    success(&out);
    let row: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(row["complete_declared_tuple"], true);
    assert_eq!(row["all_declared_files_supplied"], false);
    success(&run("inspect", &["--independent"], "lane2_R2.fastq"));
}

#[test]
fn complete_file_tuples_are_grouped_and_ordered_by_seqspec_not_arguments() {
    let f = paired_fixture(2);
    write_pair_lane(&f, 1, 2);
    write_pair_lane(&f, 2, 3);
    // A mismatch rejects both lane-1 mates, not records from the other lane.
    fs::write(f.path("lane1_R2.fastq"),"@lane1_read0/2 comment\nGGGGCCACACGT\n+\nIIIIIIIIIIII\n@lane1_read1/2 comment\nGGGGCCAAACGT\n+\nIIIIIIIIIIII\n").unwrap();
    success(&f.run(
        &["--write-rejected"],
        &[
            "lane2_R2.fastq",
            "lane1_R2.fastq",
            "lane2_R1.fastq",
            "lane1_R1.fastq",
        ],
    ));
    let summary = f.summary();
    assert_eq!(summary["complete_declared_tuples"], true);
    assert_eq!(summary["inspected_tuples"], 5);
    assert_eq!(summary["written_tuples"], 4);
    assert_eq!(summary["written_rejected_tuples"], 1);
    assert_eq!(summary["inspected_reads_by_input"], json!([2, 2, 3, 3]));
    assert_eq!(summary["file_tuples"][0]["output_indices"], json!([1, 2]));
    assert_eq!(summary["file_tuples"][1]["output_indices"], json!([3, 4]));
    for (index, lane, read, count) in [(1, 1, 1, 1), (2, 1, 2, 1), (3, 2, 1, 3), (4, 2, 2, 3)] {
        let text =
            fs::read_to_string(f.path(&format!("filtered/{index:02}/lane{lane}_R{read}.fastq")))
                .unwrap();
        assert_eq!(text.lines().count(), count * 4);
        assert_eq!(
            summary["output_mapping"][index - 1]["read_id"],
            format!("synthetic_R{read}")
        );
    }
    let first = fs::read_to_string(f.path("filtered/01/lane1_R1.fastq")).unwrap();
    assert!(first.starts_with("@lane1_read1/1"));
}

#[test]
fn tuples_include_every_declared_read_not_only_two_mates() {
    let mut f = paired_fixture(1);
    write_pair_lane(&f, 1, 2);
    let mut third = f.spec["sequence_spec"][0].clone();
    third["read_id"] = json!("synthetic_I1");
    third["primer_id"] = f.spec["library_spec"][0]["regions"][1]["region_id"].clone();
    for key in ["file_id", "filename", "url"] {
        third["files"][0][key] = json!("lane1_I1.fastq");
    }
    f.spec["sequence_spec"].as_array_mut().unwrap().push(third);
    f.write(&[]);
    fs::write(f.path("lane1_I1.fastq"), "@lane1_read0/3 comment\nTTGGCCCCAAAA\n+\nIIIIIIIIIIII\n@lane1_read1/3 comment\nCTGGCCCCAAAA\n+\nIIIIIIIIIIII\n").unwrap();
    // Names without mate suffixes also represent the same ordered record tuple.
    for name in ["lane1_R1.fastq", "lane1_R2.fastq", "lane1_I1.fastq"] {
        let text = fs::read_to_string(f.path(name)).unwrap();
        fs::write(
            f.path(name),
            text.replace("/1 comment", " comment")
                .replace("/2 comment", " comment")
                .replace("/3 comment", " comment"),
        )
        .unwrap();
    }
    success(&f.run(
        &["--write-rejected"],
        &["lane1_I1.fastq", "lane1_R2.fastq", "lane1_R1.fastq"],
    ));
    let summary = f.summary();
    assert_eq!(summary["written_tuples"], 1);
    assert_eq!(summary["written_rejected_tuples"], 1);
    assert_eq!(
        summary["file_tuples"][0]["output_indices"],
        json!([1, 2, 3])
    );
    for (index, name) in [
        (1, "lane1_R1.fastq"),
        (2, "lane1_R2.fastq"),
        (3, "lane1_I1.fastq"),
    ] {
        let kept = fs::read_to_string(f.path(&format!("filtered/{index:02}/{name}"))).unwrap();
        let rejected =
            fs::read_to_string(f.path(&format!("filtered/rejected/{index:02}/{name}"))).unwrap();
        assert!(kept.starts_with("@lane1_read0 "));
        assert!(rejected.starts_with("@lane1_read1 "));
        assert_eq!(kept.lines().count(), 4);
        assert_eq!(rejected.lines().count(), 4);
    }
}

#[test]
fn missing_mates_require_explicit_diagnostic_override() {
    let f = paired_fixture(2);
    write_pair_lane(&f, 1, 2);
    write_pair_lane(&f, 2, 2);
    let out = f.run(&[], &["lane1_R1.fastq", "lane2_R2.fastq"]);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("incomplete declared file tuple"));
    assert!(!f.path("filtered").exists());
    success(&f.run(&["--allow-incomplete-tuple"], &["lane1_R1.fastq"]));
    assert_eq!(f.summary()["complete_declared_tuples"], false);
    assert_eq!(
        f.summary()["file_tuples"][0]["missing_read_ids"],
        json!(["synthetic_R2"])
    );
    let row: Value = serde_json::from_str(
        fs::read_to_string(f.path("filtered/decisions.jsonl"))
            .unwrap()
            .lines()
            .next()
            .unwrap(),
    )
    .unwrap();
    assert_eq!(row["complete_declared_tuple"], false);
}

#[test]
fn selecting_one_complete_lane_does_not_require_other_lanes() {
    let f = paired_fixture(2);
    write_pair_lane(&f, 2, 1);
    success(&f.run(&[], &["lane2_R2.fastq", "lane2_R1.fastq"]));
    assert_eq!(f.summary()["file_tuples"][0]["file_tuple_index"], 2);
    assert_eq!(f.summary()["complete_declared_tuples"], true);
}

#[test]
fn unequal_file_lists_and_read_only_aliases_are_not_guessed() {
    let mut f = paired_fixture(2);
    write_pair_lane(&f, 1, 1);
    f.spec["sequence_spec"][1]["files"]
        .as_array_mut()
        .unwrap()
        .pop();
    f.write(&[]);
    let out = f.run(&[], &["lane1_R1.fastq", "lane1_R2.fastq"]);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("same number of files"));
    assert!(!f.path("filtered").exists());
    let f = paired_fixture(1);
    write_pair_lane(&f, 1, 1);
    fs::write(
        f.path("synthetic_R1"),
        "@r\nACGTTTGGCCCC\n+\nIIIIIIIIIIII\n",
    )
    .unwrap();
    let out = f.run(&["--allow-incomplete-tuple"], &["synthetic_R1"]);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("declared file match"));
    assert!(!f.path("filtered").exists());
}

#[test]
fn offsets_select_the_retained_barcode_and_linker_without_repairing_hidden_bases() {
    for (negative, offset, matching, wrong) in
        [(false, 1, "CGTAT", "ACGAT"), (true, 7, "TACG", "AACG")]
    {
        let mut f = paired_fixture(1);
        f.spec["seqspec_version"] = json!("0.6.0");
        let library = &mut f.spec["library_spec"][0];
        library["regions"][2]["sequence"] = json!("AT");
        library["sequence"] = json!("AAAANNNNATXXXXXXAAAA");
        let mut read = f.spec["sequence_spec"][usize::from(negative)].clone();
        read["files"][0]["filename"] = json!("synthetic_R1.fastq");
        read["files"][0]["file_id"] = json!("synthetic_R1.fastq");
        read["offset"] = json!(offset);
        read["min_len"] = json!(matching.len());
        read["max_len"] = json!(matching.len());
        f.spec["sequence_spec"] = json!([read]);
        f.write(&[matching, wrong]);
        success(&f.run(&["--write-rejected"], &["synthetic_R1.fastq"]));
        assert_eq!(f.summary()["written_tuples"], 1);
        assert_eq!(f.summary()["written_rejected_tuples"], 1);
        assert_eq!(f.summary()["written_modified_reads_by_input"], json!([0]));
        let kept = fs::read_to_string(f.path("filtered/01/synthetic_R1.fastq")).unwrap();
        assert_eq!(kept.lines().nth(1), Some(matching));
    }
}

#[test]
fn correction_keeps_the_already_matching_mate_byte_for_byte_and_in_order() {
    let f = paired_fixture(1);
    write_pair_lane(&f, 1, 2);
    let original = fs::read(f.path("lane1_R1.fastq")).unwrap();
    fs::write(f.path("lane1_R2.fastq"),"@lane1_read0/2 comment\nGGGGCCACACGT\n+\nIIIIIIIIIIII\n@lane1_read1/2 comment\nGGGGCCAAACGT\n+\nIIIIIIIIIIII\n").unwrap();
    success(&f.run(
        &["-t", "substitution", "--write-rejected"],
        &["lane1_R2.fastq", "lane1_R1.fastq"],
    ));
    assert_eq!(
        fs::read(f.path("filtered/01/lane1_R1.fastq")).unwrap(),
        original
    );
    assert_eq!(f.summary()["written_tuples"], 2);
    assert_eq!(
        f.summary()["written_modified_reads_by_input"],
        json!([0, 1])
    );
    let read2 = fs::read_to_string(f.path("filtered/02/lane1_R2.fastq")).unwrap();
    assert_eq!(read2.lines().nth(1), Some("GGGGCCAAACGT"));
    assert_eq!(read2.lines().nth(3), Some("IIIIIII!IIII"));
}

#[test]
fn defaults_stream_every_record_and_preserve_original_fastq() {
    let f = Fixture::new();
    f.write(&["ACGTTTGGCCCC", "ACGTCTGGCCCC", "ACGTTTGNCCCC"]);
    let original = fs::read(f.path("synthetic_R1.fastq")).unwrap();
    let out = f.run(&[], &["synthetic_R1.fastq"]);
    success(&out);
    assert!(out.stdout.is_empty());
    let summary = f.summary();
    assert_eq!(summary["inspected_tuples"], 3);
    assert_eq!(summary["written_tuples"], 1);
    assert_eq!(summary["scope"], "all_supplied_tuples");
    assert_eq!(summary["policy"]["types"], json!(["perfect"]));
    assert_eq!(summary["written_rejected_tuples"], 0);
    assert_eq!(summary["rejected_outputs"], json!([]));
    assert!(!f.path("filtered/rejected").exists());
    assert_eq!(fs::read(f.path("synthetic_R1.fastq")).unwrap(), original);
    assert_eq!(
        fs::read_to_string(f.path("filtered/01/synthetic_R1.fastq")).unwrap(),
        "@read0/1 comment\nACGTTTGGCCCC\n+\nIIIIIIIIIIII\n"
    );
    let complete: Value =
        serde_json::from_slice(&fs::read(f.path("filtered/complete.json")).unwrap()).unwrap();
    for artifact in complete["artifacts"].as_array().unwrap() {
        let content =
            fs::read(f.path("filtered").join(artifact["path"].as_str().unwrap())).unwrap();
        let hash: String = ring::digest::digest(&ring::digest::SHA256, &content)
            .as_ref()
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect();
        assert_eq!(artifact["sha256"], hash);
    }
    assert!(!f.run(&[], &["synthetic_R1.fastq"]).status.success());
}

#[test]
fn corrected_records_have_auditable_originals_q0_and_exact_native_agreement() {
    let f = Fixture::new();
    f.write(&["ACGTCTGGCCCC", "ACGTTTGGCCCC"]);
    success(&f.run(&["-t", "perfect,substitution"], &["synthetic_R1.fastq"]));
    let content = fs::read_to_string(f.path("filtered/01/synthetic_R1.fastq")).unwrap();
    assert!(content.contains("ACGTTTGGCCCC\n+\nIIII!IIIIIII"));
    let rows: Vec<Value> = fs::read_to_string(f.path("filtered/decisions.jsonl"))
        .unwrap()
        .lines()
        .map(|s| serde_json::from_str(s).unwrap())
        .collect();
    assert_eq!(rows[0]["reads"][0]["original_sequence"], "ACGTCTGGCCCC");
    assert_eq!(rows[0]["reads"][0]["types"], json!(["substitution"]));
    let checked = Command::new(env!("CARGO_BIN_EXE_seqcheck"))
        .args(["inspect", "-s"])
        .arg(f.path("spec.json"))
        .args(["-m", "rna", "-n", "0", "--require-canonical"])
        .arg(f.path("filtered/01/synthetic_R1.fastq"))
        .output()
        .unwrap();
    success(&checked);
    for row in String::from_utf8(checked.stdout).unwrap().lines() {
        let value: Value = serde_json::from_str(row).unwrap();
        assert_eq!(value["reads"][0]["agreement"], "match");
    }
}

#[test]
fn tuples_are_all_or_none_and_headers_and_counts_are_validated() {
    for scenario in ["valid", "names", "counts", "correctable-mate"] {
        let mismatch = matches!(scenario, "names" | "counts");
        let mut f = Fixture::new();
        let mut mate = f.spec["sequence_spec"][0].clone();
        mate["read_id"] = json!("synthetic_R2");
        mate["strand"] = json!("neg");
        mate["primer_id"] = json!("primer2");
        let mut primer = f.spec["library_spec"][0]["regions"][0].clone();
        primer["region_id"] = json!("primer2");
        f.spec["library_spec"][0]["regions"]
            .as_array_mut()
            .unwrap()
            .push(primer);
        f.spec["library_spec"][0]["sequence"] = json!("AAAANNNNTTXXXXXXAAAA");
        f.spec["library_spec"][0]["min_len"] = json!(20);
        f.spec["library_spec"][0]["max_len"] = json!(20);
        mate["files"][0]["file_id"] = json!("synthetic_R2.fastq");
        mate["files"][0]["filename"] = json!("synthetic_R2.fastq");
        mate["files"][0]["url"] = json!("synthetic_R2.fastq");
        f.spec["sequence_spec"].as_array_mut().unwrap().push(mate);
        let first = if scenario == "correctable-mate" {
            "ACGTCTGGCCCC"
        } else {
            "ACGTTTGGCCCC"
        };
        f.write(&[first, "ACGTTTGGCCCC"]);
        let name = if scenario == "names" {
            "wrong"
        } else {
            "read0"
        };
        fs::write(f.path("synthetic_R2.fastq"), format!("@{name}/2\nGGGGCCACACGT\n+\nIIIIIIIIIIII\n@read1/2\nGGGGCCAAACGT\n+\nIIIIIIIIIIII\n")).unwrap();
        if scenario == "counts" {
            fs::write(
                f.path("synthetic_R2.fastq"),
                "@read0/2\nGGGGCCAAACGT\n+\nIIIIIIIIIIII\n",
            )
            .unwrap();
        }
        if scenario == "correctable-mate" {
            fs::write(f.path("synthetic_R2.fastq"), "@read0/2\nGGGGNCAAACGT\n+\nIIIIIIIIIIII\n@read1/2\nGGGGCCAAACGT\n+\nIIIIIIIIIIII\n").unwrap();
        }
        let flags = if scenario == "correctable-mate" {
            vec!["--write-rejected", "-t", "perfect,substitution"]
        } else {
            vec!["--write-rejected"]
        };
        let result = f.run(&flags, &["synthetic_R1.fastq", "synthetic_R2.fastq"]);
        if mismatch {
            assert!(!result.status.success());
            assert!(!f.path("filtered/complete.json").exists());
            assert!(!f.path("filtered/01/synthetic_R1.fastq").exists());
            assert!(!f.path("filtered/rejected/01/synthetic_R1.fastq").exists());
        } else {
            success(&result);
            assert_eq!(f.summary()["written_tuples"], 1);
            assert_eq!(f.summary()["eligible_reads_by_input"], json!([2, 1]));
            assert_eq!(f.summary()["written_rejected_tuples"], 1);
            for name in ["01/synthetic_R1.fastq", "02/synthetic_R2.fastq"] {
                let data = fs::read_to_string(f.path(&format!("filtered/{name}"))).unwrap();
                assert_eq!(data.lines().count(), 4);
                assert!(data.starts_with("@read1/"));
                let rejected =
                    fs::read_to_string(f.path(&format!("filtered/rejected/{name}"))).unwrap();
                assert_eq!(rejected.lines().count(), 4);
                assert!(rejected.starts_with("@read0/"));
                if name == "01/synthetic_R1.fastq" {
                    assert_eq!(rejected.lines().nth(1), Some(first));
                }
            }
        }
    }
}

#[test]
fn gzip_members_and_wrapped_records_roundtrip_through_compressed_outputs() {
    use std::io::{Read, Write};
    let mut f = Fixture::new();
    f.spec["sequence_spec"][0]["files"][0]["filename"] = json!("synthetic_R1.fastq.gz");
    f.write(&[]);
    let mut compressed = Vec::new();
    for index in 0..2 {
        let mut gzip = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        write!(
            gzip,
            "@read{index}\r\nACGTTT\r\nGGCCCC\r\n+\r\nIIIIII\r\nIIIIII\r\n"
        )
        .unwrap();
        compressed.extend(gzip.finish().unwrap());
    }
    fs::write(f.path("synthetic_R1.fastq.gz"), compressed).unwrap();
    success(&f.run(&[], &["synthetic_R1.fastq.gz"]));
    let mut decoded = String::new();
    flate2::read::MultiGzDecoder::new(
        fs::File::open(f.path("filtered/01/synthetic_R1.fastq.gz")).unwrap(),
    )
    .read_to_string(&mut decoded)
    .unwrap();
    assert_eq!(decoded.lines().count(), 8);
    assert_eq!(f.summary()["written_tuples"], 2);
}

#[test]
fn malformed_fastq_does_not_publish_partial_outputs() {
    let f = Fixture::new();
    f.write(&["ACGTTTGGCCCC"]);
    use std::io::Write;
    let mut input = fs::OpenOptions::new()
        .append(true)
        .open(f.path("synthetic_R1.fastq"))
        .unwrap();
    writeln!(input, "@broken\nACGT\n+\n!!").unwrap();
    assert!(!f
        .run(&["--write-rejected"], &["synthetic_R1.fastq"])
        .status
        .success());
    for name in [
        "complete.json",
        "summary.json",
        "decisions.jsonl",
        "01/synthetic_R1.fastq",
        "rejected/01/synthetic_R1.fastq",
    ] {
        assert!(!f.path(&format!("filtered/{name}")).exists());
    }
}

#[test]
fn rejected_output_alias_keeps_original_records_and_is_hashed() {
    let f = Fixture::new();
    f.write(&["ACGTTTGGCCCC", "ACGTTTGNCCCC", "ACGTCTGGCCCC"]);
    success(&f.run(
        &["--not-matching", "-t", "perfect,substitution"],
        &["synthetic_R1.fastq"],
    ));
    assert_eq!(
        fs::read_to_string(f.path("filtered/rejected/01/synthetic_R1.fastq")).unwrap(),
        "@read1/1 comment\nACGTTTGNCCCC\n+\nIIIIIIIIIIII\n"
    );
    let summary = f.summary();
    assert_eq!(summary["written_tuples"], 2);
    assert_eq!(summary["written_rejected_tuples"], 1);
    assert_eq!(
        summary["written_tuples"].as_u64().unwrap()
            + summary["written_rejected_tuples"].as_u64().unwrap(),
        summary["inspected_tuples"].as_u64().unwrap()
    );
    let rows: Vec<Value> = fs::read_to_string(f.path("filtered/decisions.jsonl"))
        .unwrap()
        .lines()
        .map(|line| serde_json::from_str(line).unwrap())
        .collect();
    assert_eq!(
        rows.iter()
            .map(|r| r["written_rejected"].clone())
            .collect::<Vec<_>>(),
        vec![json!(false), json!(true), json!(false)]
    );
    assert_eq!(rows[1]["reads"][0]["rejection"], "non_canonical");
    let complete: Value =
        serde_json::from_slice(&fs::read(f.path("filtered/complete.json")).unwrap()).unwrap();
    let artifact = complete["artifacts"]
        .as_array()
        .unwrap()
        .iter()
        .find(|a| a["path"] == "rejected/01/synthetic_R1.fastq")
        .unwrap();
    let bytes = fs::read(f.path("filtered/rejected/01/synthetic_R1.fastq")).unwrap();
    let hash: String = ring::digest::digest(&ring::digest::SHA256, &bytes)
        .as_ref()
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    assert_eq!(artifact["sha256"], hash);
}

#[test]
fn empty_and_nonempty_rejected_gzip_outputs_are_readable() {
    use std::io::{Read, Write};
    for sequence in ["ACGTTTGGCCCC", "ACGTTTGNCCCC"] {
        let mut f = Fixture::new();
        f.spec["sequence_spec"][0]["files"][0]["filename"] = json!("synthetic_R1.fastq.gz");
        f.write(&[]);
        let data = format!(
            "@read0 keep\n{sequence}\n+\n{}\n",
            "!".repeat(sequence.len())
        );
        let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        encoder.write_all(data.as_bytes()).unwrap();
        fs::write(f.path("synthetic_R1.fastq.gz"), encoder.finish().unwrap()).unwrap();
        success(&f.run(&["--write-rejected"], &["synthetic_R1.fastq.gz"]));
        for (prefix, rejected) in [("", false), ("rejected/", true)] {
            let mut decoded = String::new();
            flate2::read::MultiGzDecoder::new(
                fs::File::open(f.path(&format!("filtered/{prefix}01/synthetic_R1.fastq.gz")))
                    .unwrap(),
            )
            .read_to_string(&mut decoded)
            .unwrap();
            let selected = sequence.contains('N') == rejected;
            assert_eq!(
                decoded,
                if selected {
                    data.clone()
                } else {
                    String::new()
                }
            );
        }
    }
}

#[test]
fn unsupported_geometry_and_invalid_type_are_errors_not_silent_filtering() {
    let mut f = Fixture::new();
    f.spec["sequence_spec"][0]["min_len"] = json!(11);
    f.write(&["ACGTTTGGCCCC"]);
    let result = f.run(&[], &["synthetic_R1.fastq"]);
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("fixed positive read length"));
    assert!(!f.path("filtered").exists());
    assert!(!f
        .run(&["-t", "guess"], &["synthetic_R1.fastq"])
        .status
        .success());
}

#[test]
fn positive_limit_is_reported_as_prefix_not_complete_input_scan() {
    let f = Fixture::new();
    f.write(&["ACGTTTGGCCCC", "ACGTTTGGCCCC"]);
    success(&f.run(&["-n", "1"], &["synthetic_R1.fastq"]));
    assert_eq!(f.summary()["inspected_tuples"], 1);
    assert_eq!(f.summary()["scope"], "prefix_of_supplied_tuples");
}

fn fixed_missing_fixture() -> Fixture {
    let mut f = Fixture::new();
    let library = &mut f.spec["library_spec"][0];
    let template = library["regions"][0].clone();
    let onlist = library["regions"][1]["onlist"].clone();
    let mut regions = vec![];
    let mut joined = String::new();
    for (id, kind, seq) in [
        ("primer", "fixed", "AAAA"),
        ("linker", "fixed", "CAGACGCG"),
        ("barcode", "onlist", "NNNNNNNNNNNNNNNN"),
        ("umi", "random", "XXXX"),
        ("primer2", "fixed", "TTTT"),
    ] {
        let mut r = template.clone();
        r["region_id"] = json!(id);
        r["sequence_type"] = json!(kind);
        r["sequence"] = json!(seq);
        r["min_len"] = json!(seq.len());
        r["max_len"] = json!(seq.len());
        if kind == "onlist" {
            r["onlist"] = onlist.clone();
            r["onlist"]["url"] = json!(f.dir.path().join("barcodes.txt"));
        }
        regions.push(r);
        joined.push_str(seq);
    }
    library["regions"] = json!(regions);
    library["min_len"] = json!(joined.len());
    library["max_len"] = json!(joined.len());
    library["sequence"] = json!(joined);
    fs::write(f.path("barcodes.txt"), "GGCCTCACTTGGTCCA\n").unwrap();
    f.spec["sequence_spec"][0]["min_len"] = json!(28);
    f.spec["sequence_spec"][0]["max_len"] = json!(28);
    let mut mate = f.spec["sequence_spec"][0].clone();
    mate["read_id"] = json!("synthetic_R2");
    mate["strand"] = json!("neg");
    mate["primer_id"] = json!("primer2");
    for key in ["file_id", "filename", "url"] {
        mate["files"][0][key] = json!("synthetic_R2.fastq");
    }
    f.spec["sequence_spec"].as_array_mut().unwrap().push(mate);
    f
}

#[test]
fn fixed_missing_fills_only_fixed_ns_and_preserves_ordered_mates() {
    let f = fixed_missing_fixture();
    let clean = "CAGACGCGGGCCTCACTTGGTCCAAAGT";
    f.write(&[
        clean,
        "NNNNNNNNGGCCTCACTTGGTCCAAAGT",
        "NNNNNNNNGGCCTCACTTGGTCCAAANT",
        "NNNNNNNNNGCCTCACTTGGTCCAAAGT",
        "ANNNNNNNGGCCTCACTTGGTCCAAAGT",
    ]);
    let mate = seqcheck::sequence::reverse_complement_sequence(clean);
    let mate_text: String = (0..5)
        .map(|i| format!("@read{i}/2 comment\n{mate}\n+\n{}\n", "H".repeat(28)))
        .collect();
    fs::write(f.path("synthetic_R2.fastq"), &mate_text).unwrap();
    success(&f.run(
        &["-t", "fixed-missing,substitution", "--write-rejected"],
        &["synthetic_R2.fastq", "synthetic_R1.fastq"],
    ));
    let summary = f.summary();
    assert_eq!(summary["written_tuples"], 2);
    assert_eq!(summary["rejected_tuples"], 3);
    let rows: Vec<Value> = fs::read_to_string(f.path("filtered/decisions.jsonl"))
        .unwrap()
        .lines()
        .map(|l| serde_json::from_str(l).unwrap())
        .collect();
    assert_eq!(rows[0]["reads"][0]["modified"], false);
    assert_eq!(
        rows[1]["reads"][0]["inference_source"],
        "declared_fixed_sequence_not_observed_base_call"
    );
    assert_eq!(rows[1]["reads"][0]["types"], json!(["fixed-missing"]));
    assert_eq!(rows[2]["reads"][0]["rejection"], "non_canonical");
    assert_eq!(rows[3]["reads"][0]["rejection"], "non_canonical");
    assert_eq!(rows[4]["reads"][0]["rejection"], "no_candidate");
    let r1 = fs::read_to_string(f.path("filtered/01/synthetic_R1.fastq")).unwrap();
    let lines = r1.lines().collect::<Vec<_>>();
    assert_eq!(lines[5], clean);
    assert_eq!(lines[7], format!("!!!!!!!!{}", "I".repeat(20)));
    let r2 = fs::read_to_string(f.path("filtered/02/synthetic_R2.fastq")).unwrap();
    assert_eq!(
        r2,
        mate_text.lines().take(8).collect::<Vec<_>>().join("\n") + "\n"
    );
    let rejected = fs::read_to_string(f.path("filtered/rejected/02/synthetic_R2.fastq")).unwrap();
    assert_eq!(
        rejected,
        mate_text.lines().skip(8).collect::<Vec<_>>().join("\n") + "\n"
    );
}

#[test]
fn fixed_missing_uses_negative_strand_projection_not_literal_library_string() {
    let f = fixed_missing_fixture();
    f.write(&[]);
    let clean = seqcheck::sequence::reverse_complement_sequence("CAGACGCGGGCCTCACTTGGTCCAAAGT");
    let missing = format!("{}NNNNNNNN", &clean[..20]);
    fs::write(
        f.path("synthetic_R2.fastq"),
        format!("@r/2\n{missing}\n+\n{}\n", "I".repeat(28)),
    )
    .unwrap();
    success(&f.run(
        &["-t", "fixed-missing", "--allow-incomplete-tuple"],
        &["synthetic_R2.fastq"],
    ));
    let output = fs::read_to_string(f.path("filtered/01/synthetic_R2.fastq")).unwrap();
    assert_eq!(output.lines().nth(1), Some(clean.as_str()));
    assert_eq!(
        output.lines().nth(3),
        Some(format!("{}!!!!!!!!", "I".repeat(20)).as_str())
    );
}

#[test]
fn joint_fixed_support_preserves_matching_mates_and_rejected_pair_order() {
    let mut f = fixed_missing_fixture();
    let template = f.spec["library_spec"][0]["regions"][0].clone();
    let onlist = f.spec["library_spec"][0]["regions"][2]["onlist"].clone();
    let mut regions = vec![];
    let mut joined = String::new();
    for (id, kind, seq) in [
        ("primer", "fixed", "AAAA"),
        ("l1", "fixed", "TCGGACGATCATGGG"),
        ("b1", "onlist", "NNNNNNNN"),
        ("l2", "fixed", "CAAGTATGCAGCGCGCTCAAGCACGTGGAT"),
        ("b2", "onlist", "NNNNNNNN"),
        ("l3", "fixed", "AGTCGTACGCCGATGCGAAACATCGGCCAC"),
        ("b3", "onlist", "NNNNNNNN"),
        ("primer2", "fixed", "TTTT"),
    ] {
        let mut r = template.clone();
        r["region_id"] = json!(id);
        r["sequence_type"] = json!(kind);
        r["sequence"] = json!(seq);
        r["min_len"] = json!(seq.len());
        r["max_len"] = json!(seq.len());
        if kind == "onlist" {
            r["onlist"] = onlist.clone();
        }
        regions.push(r);
        joined.push_str(seq);
    }
    f.spec["library_spec"][0]["regions"] = json!(regions);
    f.spec["library_spec"][0]["sequence"] = json!(joined);
    for key in ["min_len", "max_len"] {
        f.spec["library_spec"][0][key] = json!(joined.len());
        for read in f.spec["sequence_spec"].as_array_mut().unwrap() {
            read[key] = json!(99);
        }
    }
    fs::write(f.path("barcodes.txt"), "GGATTAGG\nTAGACGGA\nTGATACGT\n").unwrap();
    let clean = "TCGGACGATCATGGGGGATTAGGCAAGTATGCAGCGCGCTCAAGCACGTGGATTAGACGGAAGTCGTACGCCGATGCGAAACATCGGCCACTGATACGT";
    let missing = "TCNNNCNATCATGGGGGATTAGGCANGTATGCAGCGCGCTCAAGCACGTGGATTAGACGGAAGTCGTACGCCGATGCGAAACATCGGCCACTGATACGT";
    let mut third = clean.as_bytes().to_vec();
    third[75] = b'N';
    let third = String::from_utf8(third).unwrap();
    let mut bad = missing.as_bytes().to_vec();
    bad[15] = b'N';
    let bad = String::from_utf8(bad).unwrap();
    f.write(&[clean, missing, &third, &bad, clean]);
    let mate = seqcheck::sequence::reverse_complement_sequence(clean);
    let missing_mate = seqcheck::sequence::reverse_complement_sequence(missing);
    let mate_text = (0..5)
        .map(|i| {
            format!(
                "@read{i}/2 comment\n{}\n+\n{}\n",
                if i == 4 { &missing_mate } else { &mate },
                "H".repeat(99)
            )
        })
        .collect::<String>();
    fs::write(f.path("synthetic_R2.fastq"), &mate_text).unwrap();
    success(&f.run(
        &["-t", "fixed-missing", "--write-rejected"],
        &["synthetic_R2.fastq", "synthetic_R1.fastq"],
    ));
    assert_eq!(f.summary()["written_tuples"], 4);
    assert_eq!(
        f.summary()["fixed_missing_policy"]["support_policy_version"],
        2
    );
    let output = fs::read_to_string(f.path("filtered/01/synthetic_R1.fastq")).unwrap();
    let lines = output.lines().collect::<Vec<_>>();
    for i in 0..4 {
        assert_eq!(lines[i * 4 + 1], clean);
    }
    let output_mate = fs::read_to_string(f.path("filtered/02/synthetic_R2.fastq")).unwrap();
    assert_eq!(
        output_mate.lines().take(12).collect::<Vec<_>>(),
        mate_text.lines().take(12).collect::<Vec<_>>()
    );
    let mate_lines = output_mate.lines().collect::<Vec<_>>();
    assert_eq!(mate_lines[13], mate);
    let expected_quality = missing_mate
        .bytes()
        .map(|b| if b == b'N' { '!' } else { 'H' })
        .collect::<String>();
    assert_eq!(mate_lines[15], expected_quality);
    let rejected = fs::read_to_string(f.path("filtered/rejected/02/synthetic_R2.fastq")).unwrap();
    assert_eq!(
        rejected,
        mate_text
            .lines()
            .skip(12)
            .take(4)
            .collect::<Vec<_>>()
            .join("\n")
            + "\n"
    );
}
