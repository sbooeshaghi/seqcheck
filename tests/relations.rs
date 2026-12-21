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
