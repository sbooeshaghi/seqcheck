use serde_json::{json, Value};
use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};

const L1: &str = "CCACAGTCTCAA";
const L2: &str = "AGTCGTACGCCG";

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
        let template = spec["library_spec"][0]["regions"][0].clone();
        let onlist = spec["library_spec"][0]["regions"][1]["onlist"].clone();
        fs::write(dir.path().join("onlist.txt"), "CCTA\nGCAG\nTCCT\nTCCA\n").unwrap();
        let definitions = [
            ("p1", "fixed", "ATCGATCCGTTA".to_string()),
            ("insert", "random", "X".repeat(80)),
            ("bc1", "onlist", "NNNN".into()),
            ("l1", "fixed", L1.into()),
            ("bc2", "onlist", "NNNN".into()),
            ("l2", "fixed", L2.into()),
            ("bc3", "onlist", "NNNN".into()),
            ("umi", "random", "XXXXXX".into()),
            ("p2", "fixed", "TACCGATCGATT".into()),
        ];
        let mut regions = vec![];
        let mut joined = String::new();
        for (id, kind, seq) in definitions {
            let mut r = template.clone();
            r["region_id"] = json!(id);
            r["name"] = json!(id);
            r["sequence_type"] = json!(kind);
            r["sequence"] = json!(seq);
            r["min_len"] = json!(seq.len());
            r["max_len"] = json!(seq.len());
            if kind == "onlist" {
                r["onlist"] = onlist.clone();
                r["onlist"]["url"] = json!(dir.path().join("onlist.txt"));
            }
            joined.push_str(&seq);
            regions.push(r);
        }
        spec["library_spec"][0]["regions"] = json!(regions);
        spec["library_spec"][0]["sequence"] = json!(joined);
        spec["library_spec"][0]["min_len"] = json!(joined.len());
        spec["library_spec"][0]["max_len"] = json!(joined.len());
        let read = spec["sequence_spec"][0].clone();
        spec["sequence_spec"] = json!([read.clone(), read]);
        for (i, name, primer, strand, len) in
            [(0, "R1", "p1", "pos", 80), (1, "R2", "p2", "neg", 42)]
        {
            let r = &mut spec["sequence_spec"][i];
            r["read_id"] = json!(name);
            r["primer_id"] = json!(primer);
            r["strand"] = json!(strand);
            r["min_len"] = json!(len);
            r["max_len"] = json!(len);
            for key in ["file_id", "filename", "url"] {
                r["files"][0][key] = json!(format!("{name}.fastq"));
            }
        }
        Self { dir, spec }
    }
    fn path(&self, p: &str) -> PathBuf {
        self.dir.path().join(p)
    }
    fn write(&self, pairs: &[(String, String)]) {
        fs::write(
            self.path("spec.json"),
            serde_json::to_vec(&self.spec).unwrap(),
        )
        .unwrap();
        for mate in 0..2 {
            let mut text = String::new();
            for (i, pair) in pairs.iter().enumerate() {
                let seq = if mate == 0 { &pair.0 } else { &pair.1 };
                text.push_str(&format!(
                    "@pair{i}/{} retained-comment\n{seq}\n+\n{}\n",
                    mate + 1,
                    "I".repeat(seq.len())
                ));
            }
            fs::write(self.path(&format!("R{}.fastq", mate + 1)), text).unwrap();
        }
    }
    fn run(&self, name: &str, flags: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_seqcheck"))
            .args(["filter", "-s"])
            .arg(self.path("spec.json"))
            .args(["-m", "rna", "--output-dir"])
            .arg(self.path(name))
            .args(flags)
            .arg(self.path("R2.fastq"))
            .arg(self.path("R1.fastq"))
            .output()
            .unwrap()
    }
    fn summary(&self, name: &str) -> Value {
        serde_json::from_slice(&fs::read(self.path(&format!("{name}/summary.json"))).unwrap())
            .unwrap()
    }
    fn decisions(&self, name: &str) -> Vec<Value> {
        fs::read_to_string(self.path(&format!("{name}/decisions.jsonl")))
            .unwrap()
            .lines()
            .map(|s| serde_json::from_str(s).unwrap())
            .collect()
    }
}
fn rc(s: &str) -> String {
    seqcheck::sequence::reverse_complement_sequence(s)
}
fn block() -> String {
    format!("CCTA{L1}TCCT{L2}TCCAAATCAA")
}
fn pair(prefix: &str) -> (String, String) {
    let block = block();
    let r1 = format!(
        "{prefix}{block}{}",
        "C".repeat(80 - prefix.len() - block.len())
    );
    (r1, rc(&block))
}
fn success(o: Output) {
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
}

#[test]
fn only_literal_n_can_be_repaired_from_a_mate() {
    let f = Fixture::new();
    let pairs = ["U", "Z", "R", "X", "n"].map(|base| {
        let mut p = pair("GATTACAA");
        p.1.replace_range(0..1, base);
        p
    });
    f.write(&pairs);
    success(f.run("paired", &["--paired-recovery", "read-through"]));
    let rows = f.decisions("paired");
    for row in &rows[..4] {
        assert_eq!(row["written"], false);
        assert_eq!(row["paired_recovery"]["status"], "not_applied");
    }
    assert_eq!(rows[4]["written"], true);
    assert_eq!(
        rows[4]["paired_recovery"]["copied_bases"][0]["original"],
        "n"
    );
}

#[test]
fn optional_trim_and_n_repair_preserve_pair_order_and_rejected_originals() {
    let f = Fixture::new();
    let clean = pair("GATTACAA");
    let mut rescue = clean.clone();
    rescue.1.replace_range(0..1, "N");
    let mut missing = pair(&"A".repeat(38));
    missing.1.replace_range(0..1, "N"); // full block still observed here
    missing.0.replace_range(79..80, "N");
    let ordinary = ("G".repeat(80), clean.1.clone());
    let pairs = vec![
        clean.clone(),
        rescue.clone(),
        missing.clone(),
        ordinary.clone(),
    ];
    f.write(&pairs);
    success(f.run("default", &["--write-rejected"]));
    let baseline = f.decisions("default");
    assert!(!baseline[1]["written"].as_bool().unwrap());
    assert!(baseline[0].get("paired_recovery").is_none());
    success(f.run(
        "paired",
        &["--paired-recovery", "read-through", "--write-rejected"],
    ));
    let rows = f.decisions("paired");
    assert_eq!(f.summary("paired")["written_tuples"], 3);
    assert_eq!(rows[0]["paired_recovery"]["status"], "applied");
    assert_eq!(
        rows[1]["paired_recovery"]["copied_bases"][0]["recipient_position"],
        0
    );
    assert!(!rows[2]["written"].as_bool().unwrap());
    assert_eq!(rows[3]["paired_recovery"]["status"], "not_applied");
    for (mate, expected) in [
        (
            1,
            vec!["GATTACAA".to_string(), "GATTACAA".to_string(), ordinary.0],
        ),
        (2, vec![clean.1.clone(), clean.1, ordinary.1]),
    ] {
        let out = fs::read_to_string(f.path(&format!("paired/{mate:02}/R{mate}.fastq"))).unwrap();
        let lines = out.lines().collect::<Vec<_>>();
        for (j, original_i) in [0, 1, 3].into_iter().enumerate() {
            assert_eq!(
                lines[j * 4],
                format!("@pair{original_i}/{mate} retained-comment")
            );
            assert_eq!(lines[j * 4 + 1], expected[j]);
            assert_eq!(lines[j * 4 + 3], "I".repeat(expected[j].len()));
        }
        let rejected =
            fs::read_to_string(f.path(&format!("paired/rejected/{mate:02}/R{mate}.fastq")))
                .unwrap();
        assert_eq!(
            rejected.lines().nth(1).unwrap(),
            if mate == 1 { &missing.0 } else { &missing.1 }
        );
    }
}

#[test]
fn minimum_length_rejects_supported_pair_without_changing_rejected_mates() {
    let f = Fixture::new();
    f.write(&[pair("GATTACAA")]);
    success(f.run(
        "out",
        &[
            "--paired-recovery",
            "read-through",
            "--paired-min-length",
            "9",
            "--write-rejected",
        ],
    ));
    let r = f.decisions("out");
    assert_eq!(r[0]["reads"][0]["rejection"], "paired_too_short");
    assert_eq!(f.summary("out")["written_tuples"], 0);
}

#[test]
fn canonical_conflicts_and_low_quality_donors_are_never_used() {
    let f = Fixture::new();
    let mut conflict = pair("GATTACAA");
    conflict.0.replace_range(8 + 41..8 + 42, "C");
    let mut rescue = pair("GATTACAA");
    rescue.1.replace_range(0..1, "N");
    f.write(&[conflict, rescue]);
    let p = f.path("R1.fastq");
    let text = fs::read_to_string(&p).unwrap();
    let mut lines = text.lines().map(String::from).collect::<Vec<_>>();
    lines[7].replace_range(49..50, "!");
    fs::write(p, lines.join("\n") + "\n").unwrap();
    success(f.run("out", &["--paired-recovery", "read-through"]));
    let r = f.decisions("out");
    assert_eq!(
        r[0]["paired_recovery"]["reason"],
        "conflicting_canonical_mate_bases"
    );
    assert_eq!(r[0]["reads"][0]["modified"], false); // ordinary filtering remains unchanged
    assert_eq!(r[1]["paired_recovery"]["reason"], "low_quality_donor");
    assert_eq!(r[1]["written"], false);
}

#[test]
fn incomplete_and_unsupported_layouts_fail_before_outputs() {
    let mut f = Fixture::new();
    f.write(&[pair("GATTACAA")]);
    assert!(!f
        .run(
            "incomplete",
            &[
                "--paired-recovery",
                "read-through",
                "--allow-incomplete-tuple"
            ]
        )
        .status
        .success());
    f.spec["sequence_spec"][0]["strand"] = json!("neg");
    f.write(&[pair("GATTACAA")]);
    assert!(!f
        .run("bad", &["--paired-recovery", "read-through"])
        .status
        .success());
    assert!(!f.path("bad").exists());
}

#[test]
fn repeated_reversed_shifted_and_uncovered_layouts_are_not_repaired() {
    let f = Fixture::new();
    let mut repeated = pair("GATTACAA");
    repeated.0.replace_range(68..80, L1);
    let mut reversed = pair("GATTACAA");
    reversed.0 = rc(&reversed.0);
    let mut shifted = pair("GATTACAA");
    shifted.1 = format!("A{}", &shifted.1[..41]);
    let mut uncovered = (
        format!("{}{}", "A".repeat(42), &block()[..38]),
        rc(&block()),
    );
    uncovered.1.replace_range(0..1, "N");
    f.write(&[repeated, reversed, shifted, uncovered]);
    success(f.run("out", &["--paired-recovery", "read-through"]));
    let r = f.decisions("out");
    assert!(r
        .iter()
        .all(|r| r["paired_recovery"]["status"] == "not_applied"));
    assert_eq!(
        r[3]["paired_recovery"]["reason"],
        "N_without_observed_mate_base"
    );
    assert_eq!(r[3]["written"], false);
}

#[test]
fn unchanged_mate_and_trimmed_prefix_preserve_case_and_nonuniform_qualities() {
    let f = Fixture::new();
    let mut p = pair("GATTACAA");
    p.0 = p.0.to_ascii_lowercase();
    p.1 = p.1.to_ascii_lowercase();
    f.write(&[p.clone()]);
    for mate in 1..=2 {
        let path = f.path(&format!("R{mate}.fastq"));
        let content = fs::read_to_string(&path).unwrap();
        let mut lines = content.lines().map(String::from).collect::<Vec<_>>();
        lines[3].replace_range(0..8, "!#5IABCD");
        fs::write(path, lines.join("\n") + "\n").unwrap();
    }
    success(f.run("out", &["--paired-recovery", "read-through"]));
    let a = fs::read_to_string(f.path("out/01/R1.fastq")).unwrap();
    assert_eq!(a.lines().nth(1), Some("gattacaa"));
    assert_eq!(a.lines().nth(3), Some("!#5IABCD"));
    assert_eq!(
        fs::read(f.path("out/02/R2.fastq")).unwrap(),
        fs::read(f.path("R2.fastq")).unwrap()
    );
}
