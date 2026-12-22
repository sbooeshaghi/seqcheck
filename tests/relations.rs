#[path = "../src/relation_plan.rs"]
mod wire;
use serde_json::{json, Value};
use std::{fs, path::Path, process::Command};
use wire::{Basis, Check, Plan};

fn bind(spec: &Path, path: &Path, checks: Vec<Check>) {
    let assay = seqspec::utils::load_spec_path(spec).unwrap();
    let mut plan = Plan {
        spec_sha256: wire::spec_digest(&assay),
        plan_sha256: String::new(),
        checks,
    };
    let (t, s, c) = ("a".repeat(64), "b".repeat(64), "c".repeat(64));
    plan.plan_sha256 = plan.digest("test", &t, &s, &c);
    let report = json!({"schema_version":"0.2.0","trace_sha256":t,"configurations":{"test":{"state_sha256":s,"config_sha256":c,"plan":plan}}});
    fs::write(path, report.to_string()).unwrap();
    assert_eq!(wire::load(path, None, &assay).unwrap().plan, plan);
}

#[test]
fn empty_plan_reports_zero_checks_and_preserves_ordinary_qc() {
    let tmp = tempfile::tempdir().unwrap();
    let path = tmp.path().join("relations.json");
    let root = Path::new("tests/fixtures/overlap");
    let spec = root.join("spec.yaml");
    bind(&spec, &path, vec![]);
    let run = |with_plan: bool| {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_seqcheck"));
        cmd.args(["check", "-m", "rna", "--format", "json", "-s"])
            .arg(&spec);
        if with_plan {
            cmd.arg("--relations").arg(&path).args(["--config", "test"]);
        }
        cmd.arg(root.join("fastqs/overlap_R1.fastq"))
            .arg(root.join("fastqs/overlap_R2.fastq"))
            .output()
            .unwrap()
    };
    let report = |with_plan| {
        let out = run(with_plan);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        serde_json::from_slice::<Value>(&out.stdout).unwrap()
    };
    let mut checked = report(true);
    let rows = checked["results"].as_array_mut().unwrap();
    let i = rows
        .iter()
        .position(|r| r["check"] == "relation_plan")
        .unwrap();
    let row = rows.remove(i);
    assert_eq!(checked, report(false));
    assert_eq!(row["assessment"][0]["type"], "interpretation");
    assert_eq!(
        row["assessment"][0]["code"],
        "no_applicable_relation_checks"
    );
    let metric = |kind: &str, name: &str| {
        row[kind]
            .as_array()
            .unwrap()
            .iter()
            .find(|m| m["name"] == name)
            .unwrap()["data"]["value"]
            .clone()
    };
    assert_eq!(metric("expected", "configuration"), "test");
    assert_eq!(metric("expected", "checks"), json!([]));
    assert_eq!(metric("observed", "sampled_count"), 3);
    assert_eq!(metric("observed", "applicable_check_count"), 0);

    let mut doc: Value = serde_json::from_slice(&fs::read(&path).unwrap()).unwrap();
    doc["configurations"]["test"]["plan"]["plan_sha256"] = json!("0".repeat(64));
    fs::write(&path, doc.to_string()).unwrap();
    let out = run(true);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("invalid relations plan digest"));
}

#[test]
fn compare_opposite_mates_missing_data_and_wrong_plan() {
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("relations.json");
    let root = Path::new("tests/fixtures/overlap");
    let spec = root.join("spec.yaml");
    bind(
        &spec,
        &path,
        vec![
            Check::Equal {
                basis: Basis::SamePosition,
                reads: ["overlap_R1".into(), "overlap_R2".into()],
                cycles: (1..=6).map(|i| [i, 7 - i]).collect(),
                complement: true,
            },
            Check::Junction {
                operation: "ligate".into(),
                step: "join".into(),
                read: "overlap_R1".into(),
                after: 3,
                before_bases: "G".into(),
                after_bases: "T".into(),
            },
            Check::Junction {
                operation: "tail".into(),
                step: "unresolved".into(),
                read: "overlap_R1".into(),
                after: 3,
                before_bases: String::new(),
                after_bases: String::new(),
            },
        ],
    );
    let run = |both: bool| {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_seqcheck"));
        cmd.args(["check", "--format", "json", "--modality", "rna", "--spec"])
            .arg(&spec)
            .arg("--relations")
            .arg(&path)
            .arg(root.join("fastqs/overlap_R1.fastq"));
        if both {
            cmd.arg(root.join("fastqs/overlap_R2.fastq"));
        }
        cmd.output().unwrap()
    };
    let counts = |both| {
        let out = run(both);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let doc: Value = serde_json::from_slice(&out.stdout).unwrap();
        let result = doc["results"]
            .as_array()
            .unwrap()
            .iter()
            .find(|r| r["check"] == "relations")
            .unwrap();
        result["observed"][1]["data"]["value"].clone()
    };
    let c = counts(true);
    assert_eq!(c[0]["matching"], 2);
    assert_eq!(c[0]["examples"], json!([3]));
    assert_eq!(c[1]["both"], 1);
    assert_eq!(c[1]["before_only"], 1);
    assert_eq!(c[2]["unresolved"], 3);
    assert_eq!(counts(false)[0]["unresolved"], 3);
    let mut doc: Value = serde_json::from_slice(&fs::read(&path).unwrap()).unwrap();
    doc["configurations"]["test"]["plan"]["checks"][0]["complement"] = json!(false);
    fs::write(&path, doc.to_string()).unwrap();
    assert!(!run(true).status.success());
}

#[test]
fn independent_eligibility_and_control_for_opposite_reads() {
    use wire::{Anchor, Conditions, Test};
    let tmp = tempfile::tempdir().unwrap();
    let spec = tmp.path().join("spec.yaml");
    let pairs = [
        ("AAAGGG", "CCCTTT"),
        ("AAAGGG", "CCCCGT"),
        ("ACGGGG", "CCCCGT"),
        ("CCCGGG", "CCCGGG"), // equal, offlist
        ("NAAGGG", "CCCTTT"), // no-call in the word
        ("AAATGG", "CCCTTT"), // contradictory layout
        ("AAANGG", "CCCTTT"), // unknown layout
        ("AAAGGG", "CCCTT"),  // truncated second word
    ];
    let list = "AAA\nACG\n";
    fs::write(tmp.path().join("words.txt"), list).unwrap();
    let root = Path::new("tests/fixtures/overlap");
    let mut assay = seqspec::utils::load_spec_path(&root.join("spec.yaml")).unwrap();
    let mut ob = serde_json::to_value(&assay).unwrap();
    let lib = &mut ob["library_spec"][0];
    lib["sequence"] = json!("AAAANNNGGGTTTT");
    let words = &mut lib["regions"][1];
    words["sequence"] = json!("NNN");
    words["sequence_type"] = json!("onlist");
    words["onlist"] = json!({"file_id":"words.txt","filename":"words.txt","url":"words.txt","urltype":"local","filetype":"txt","filesize":list.len(),"md5":format!("{:x}",md5::compute(list))});
    lib["regions"][2]["sequence_type"] = json!("fixed");
    lib["regions"][2]["sequence"] = json!("GGG");
    assay = serde_json::from_value(ob).unwrap();
    for read in &mut assay.sequence_spec {
        read.files.clear()
    }
    fs::write(&spec, serde_yaml::to_string(&assay).unwrap()).unwrap();
    let fastqs = ["overlap_R1", "overlap_R2"].map(|name| {
        let path = tmp.path().join(format!("{name}.fastq"));
        let mut text = String::new();
        for (i, (left, right)) in pairs.iter().enumerate() {
            let s = if name.ends_with('1') { *left } else { *right };
            text += &format!("@pair{i}\n{s}\n+\n{}\n", "I".repeat(s.len()));
        }
        fs::write(&path, text).unwrap();
        path
    });
    let file = tmp.path().join("relations.json");
    bind(
        &spec,
        &file,
        vec![Check::Equal {
            basis: Basis::SameSymbol,
            reads: ["overlap_R1".into(), "overlap_R2".into()],
            cycles: vec![[1, 6], [2, 5], [3, 4]],
            complement: true,
        }],
    );
    let mut doc: Value = serde_json::from_slice(&fs::read(&file).unwrap()).unwrap();
    let plan: Plan = serde_json::from_value(doc["configurations"]["test"]["plan"].clone()).unwrap();
    let group = |start| {
        let tests = vec![Test {
            check: 1,
            when: vec![Anchor::Fixed {
                read: "overlap_R1".into(),
                start,
                bases: "GG".into(),
            }],
        }];
        json!(Conditions {
            sha256: Conditions::digest(&plan, &tests),
            tests
        })
    };
    let run = |doc: &Value| {
        fs::write(&file, doc.to_string()).unwrap();
        Command::new(env!("CARGO_BIN_EXE_seqcheck"))
            .args(["check", "-m", "rna", "--format", "json", "-s"])
            .arg(&spec)
            .arg("--relations")
            .arg(&file)
            .args(&fastqs)
            .output()
            .unwrap()
    };
    doc["configurations"]["test"]["conditions"] = group(4);
    let output = run(&doc);
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let report: Value = serde_json::from_slice(&output.stdout).unwrap();
    let row = &report["results"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["check"] == "relations")
        .unwrap()["observed"][2]["data"]["value"][0];
    assert_eq!(row["layout_matches"], 6);
    assert_eq!(row["layout_unresolved"], 1);
    assert_eq!(row["layout_mismatches"], 1);
    assert_eq!(row["offlist"], 1);
    assert_eq!(row["uncalled"], 2);
    assert_eq!(row["eligible"], 3);
    assert_eq!(row["matching"], 2);
    assert_eq!(row["mismatching"], 1);
    assert_eq!(row["examples"], json!([2]));
    assert_eq!(row["mean_wrong_mate"], 1.0);
    assert_eq!(row["plus_one_matches"], 0);
    doc["configurations"]["test"]["conditions"]["tests"][0]["when"][0]["start"] = json!(5);
    assert!(String::from_utf8_lossy(&run(&doc).stderr).contains("conditions digest"));
    doc["configurations"]["test"]["conditions"] = group(2);
    assert!(String::from_utf8_lossy(&run(&doc).stderr).contains("touches the tested word"));
}

#[test]
fn equality_needs_one_contiguous_word_per_side_for_onlist_conditions() {
    let pairs = [[1, 9], [2, 8], [3, 7]];
    assert_eq!(wire::word_start(&pairs, 0), Some(1));
    assert_eq!(wire::word_start(&pairs, 1), Some(7));
    assert_eq!(wire::word_start(&[[1, 9], [3, 8]], 0), None);
    assert_eq!(wire::word_start(&[[1, 9], [2, 9]], 1), None);
}
