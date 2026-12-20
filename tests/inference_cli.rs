use serde_json::{json, Value};
use std::sync::atomic::{AtomicU64, Ordering};
use std::{fs, path::PathBuf, process::Command};
static NEXT: AtomicU64 = AtomicU64::new(0);
struct Fixture(PathBuf);
impl Fixture {
    fn new() -> Self {
        let path = std::env::temp_dir().join(format!(
            "seqcheck-infer-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir_all(&path).unwrap();
        Self(path)
    }
    fn catalog(&self) -> PathBuf {
        let path = self.0.join("words.txt");
        fs::write(&path, "ACGTACGA\nCGTACGAC\nGTACGACG\nTACGACGT\n").unwrap();
        let hash = seqcheck::inference::resources::sha256(&path).unwrap();
        let pack = json!({"schema_version":"0.1.0","catalogs":[{"path":"words.txt","sha256":hash}],"motifs":["GATCTACG"],"templates":[{"id":"example","regions":[{"min_len":8,"max_len":8,"sequence_type":"onlist","catalogs":[hash],"orientation":"forward"},{"min_len":8,"max_len":8,"sequence_type":"fixed","sequence":"GATCTACG"},{"min_len":3,"max_len":3,"sequence_type":"random"},{"min_len":5,"max_len":5,"sequence_type":"random"}]}]});
        let dest = self.0.join("catalog.json");
        fs::write(&dest, serde_json::to_vec(&pack).unwrap()).unwrap();
        dest
    }
    fn fastq(&self, name: &str) -> PathBuf {
        let words = ["ACGTACGA", "CGTACGAC", "GTACGACG", "TACGACGT"];
        let data = (0..160)
            .map(|i| {
                let tail: String = (0..8).map(|j| b"ACGT"[(i + j) % 4] as char).collect();
                format!(
                    "@r{i} full header\n{}GATCTACG{tail}\n+\n{}\n",
                    words[i % 4],
                    "I".repeat(24)
                )
            })
            .collect::<String>();
        let p = self.0.join(name);
        fs::write(&p, data).unwrap();
        p
    }
}
impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
#[test]
fn infer_exports_valid_seqspec_with_ghost_origins_and_resolvable_lists() {
    let f = Fixture::new();
    let pack = f.catalog();
    let fastq = f.fastq("r1.fastq");
    let second = f.fastq("index.fastq");
    let output = f.0.join("candidate.yaml");
    let out = Command::new(env!("CARGO_BIN_EXE_seqcheck"))
        .args(["infer", "-m", "rna", "--catalog"])
        .arg(pack)
        .arg("-o")
        .arg(&output)
        .arg(&fastq)
        .arg(&second)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let spec = seqspec::utils::load_spec_path(&output).unwrap();
    let errors = seqspec::seqspec_check::seqspec_check(&spec, None, &output);
    assert!(!errors.iter().any(|e| e.severity == "error"), "{errors:?}");
    let evidence: Value =
        serde_json::from_slice(&fs::read(f.0.join("candidate.evidence.json")).unwrap()).unwrap();
    let candidate = &evidence["reads"][0]["candidate"];
    let spans: Vec<_> = candidate["regions"]
        .as_array()
        .unwrap()
        .iter()
        .map(|r| {
            (
                r["start"].as_u64().unwrap(),
                r["end"].as_u64().unwrap(),
                r["class"].as_str().unwrap(),
            )
        })
        .collect();
    assert_eq!(
        spans,
        vec![
            (0, 8, "catalog"),
            (8, 16, "conserved"),
            (16, 19, "unresolved"),
            (19, 24, "unresolved")
        ]
    );
    assert_eq!(
        candidate["template_completion"]["added_boundaries"],
        json!([19])
    );
    let value = serde_json::to_value(&spec).unwrap();
    for r in value["library_spec"][0]["regions"].as_array().unwrap() {
        if r["min_len"] == 0 {
            assert_eq!(r["sequence"], "");
        } else {
            assert_eq!(r["region_type"], json!(["RGN:unknown:unclassified"]));
        }
    }
    let out = Command::new(env!("CARGO_BIN_EXE_seqcheck"))
        .args(["check", "-m", "rna", "-s"])
        .arg(output)
        .args(["-n", "0", "--format", "json"])
        .arg(fastq)
        .arg(second)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let report: Value = serde_json::from_slice(&out.stdout).unwrap();
    for r in report["results"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|r| r["check"] == "agreement")
    {
        let matched = r["observed"]
            .as_array()
            .unwrap()
            .iter()
            .find(|m| m["name"] == "matching_count")
            .unwrap();
        assert_eq!(matched["data"]["value"], 160);
    }
}
#[test]
fn bad_catalog_checksum_and_short_inputs_do_not_publish_specs() {
    let f = Fixture::new();
    let pack = f.catalog();
    let fastq = f.fastq("r.fastq");
    fs::write(f.0.join("words.txt"), "AAAAAAAA\n").unwrap();
    let output = f.0.join("bad.yaml");
    let out = Command::new(env!("CARGO_BIN_EXE_seqcheck"))
        .args(["infer", "-m", "rna", "--catalog"])
        .arg(pack)
        .arg("-o")
        .arg(&output)
        .arg(&fastq)
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(!output.exists());
    assert!(String::from_utf8_lossy(&out.stderr).contains("checksum mismatch"));
    fs::write(&fastq, "@r\nACGT\n+\nIIII\n").unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_seqcheck"))
        .args(["infer", "-m", "rna", "-o"])
        .arg(&output)
        .arg(fastq)
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(!output.exists());
}

#[test]
fn template_cannot_ignore_an_incompatible_catalog_width() {
    let f = Fixture::new();
    let path = f.catalog();
    let mut pack: Value = serde_json::from_slice(&fs::read(&path).unwrap()).unwrap();
    let region = &mut pack["templates"][0]["regions"][0];
    region["min_len"] = json!(7);
    region["max_len"] = json!(7);
    fs::write(&path, serde_json::to_vec(&pack).unwrap()).unwrap();
    let error = seqcheck::inference::resources::Knowledge::load(&path).unwrap_err();
    assert!(error.to_string().contains("catalog width 8"));
}

#[test]
fn repeated_template_catalog_references_are_rejected() {
    let f = Fixture::new();
    let path = f.catalog();
    let mut pack: Value = serde_json::from_slice(&fs::read(&path).unwrap()).unwrap();
    let key = pack["templates"][0]["regions"][0]["catalogs"][0].clone();
    pack["templates"][0]["regions"][0]["catalogs"]
        .as_array_mut()
        .unwrap()
        .push(key);
    fs::write(&path, serde_json::to_vec(&pack).unwrap()).unwrap();
    let error = seqcheck::inference::resources::Knowledge::load(&path).unwrap_err();
    assert!(error
        .to_string()
        .contains("duplicate template catalog reference"));
}

#[test]
fn inferred_bundle_remains_valid_after_moving_its_onlists() {
    let f = Fixture::new();
    let pack = f.catalog();
    let fastq = f.fastq("r1.fastq");
    let original = f.0.join("original");
    fs::create_dir(&original).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_seqcheck"))
        .args(["infer", "-m", "rna", "--catalog"])
        .arg(pack)
        .arg("-o")
        .arg(original.join("candidate.yaml"))
        .arg(&fastq)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let moved = f.0.join("moved");
    fs::rename(original, &moved).unwrap();
    let spec = moved.join("candidate.yaml");
    let assay = seqspec::utils::load_spec_path(&spec).unwrap();
    let errors = seqspec::seqspec_check::seqspec_check(&assay, None, &spec);
    assert!(!errors.iter().any(|e| e.severity == "error"), "{errors:?}");
    let evidence: Value =
        serde_json::from_slice(&fs::read(moved.join("candidate.evidence.json")).unwrap()).unwrap();
    assert_eq!(evidence["seqcheck_version"], env!("CARGO_PKG_VERSION"));
    let value = serde_json::to_value(assay).unwrap();
    let url = value["library_spec"][0]["regions"][1]["onlist"]["url"]
        .as_str()
        .unwrap();
    assert!(!std::path::Path::new(url).is_absolute());
    let out = Command::new(env!("CARGO_BIN_EXE_seqcheck"))
        .args(["check", "-m", "rna", "--format", "json", "-n", "0", "-s"])
        .arg(spec)
        .arg(fastq)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let report: Value = serde_json::from_slice(&out.stdout).unwrap();
    let agreement = report["results"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["check"] == "agreement")
        .unwrap();
    let matched = agreement["observed"]
        .as_array()
        .unwrap()
        .iter()
        .find(|m| m["name"] == "matching_count")
        .unwrap();
    assert_eq!(matched["data"]["value"], 160);
}

#[test]
fn tied_catalogs_remain_visible_when_manifest_order_changes() {
    let f = Fixture::new();
    f.catalog();
    let fastq = f.fastq("r1.fastq");
    let common = fs::read_to_string(f.0.join("words.txt")).unwrap();
    let mut sources = Vec::new();
    for (name, extra) in [("a.txt", "AAAACCCC"), ("b.txt", "CCCCAAAA")] {
        let path = f.0.join(name);
        fs::write(&path, format!("{common}{extra}\n")).unwrap();
        sources.push(
            json!({"path":name,"sha256":seqcheck::inference::resources::sha256(&path).unwrap()}),
        );
    }
    for order in 0..2 {
        let manifest = f.0.join(format!("ties-{order}.json"));
        fs::write(
            &manifest,
            serde_json::to_vec(&json!({"schema_version":"0.1.0","catalogs":sources})).unwrap(),
        )
        .unwrap();
        let output = f.0.join(format!("ties-{order}.yaml"));
        let out = Command::new(env!("CARGO_BIN_EXE_seqcheck"))
            .args(["infer", "-m", "rna", "--catalog"])
            .arg(manifest)
            .arg("-o")
            .arg(&output)
            .arg(&fastq)
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let evidence: Value =
            serde_json::from_slice(&fs::read(output.with_extension("evidence.json")).unwrap())
                .unwrap();
        let region = &evidence["reads"][0]["candidate"]["regions"][0];
        assert_eq!(region["catalog_sha256"], sources[0]["sha256"]);
        let alternatives = region["catalog_alternatives"].as_array().unwrap();
        assert!(alternatives
            .iter()
            .any(|a| a["catalog_sha256"] == sources[1]["sha256"]
                && a["orientation"] == region["orientation"]
                && a["support_counts"] == region["support_counts"]));
        sources.reverse();
    }
}

#[test]
fn mixed_lengths_report_observations_and_the_nominal_length_assumption() {
    let f = Fixture::new();
    let fastq = f.fastq("r1.fastq");
    let data = fs::read_to_string(&fastq).unwrap();
    let lines: Vec<_> = data.lines().collect();
    let modified: String = lines
        .chunks(4)
        .enumerate()
        .map(|(i, r)| {
            let n = if i < 80 { 20 } else { 24 };
            format!("{}\n{}\n+\n{}\n", r[0], &r[1][..n], &r[3][..n])
        })
        .collect();
    fs::write(&fastq, modified).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_seqcheck"))
        .args(["infer", "-m", "rna", "-o"])
        .arg(f.0.join("mixed.yaml"))
        .arg(fastq)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let evidence: Value =
        serde_json::from_slice(&fs::read(f.0.join("mixed.evidence.json")).unwrap()).unwrap();
    let read = &evidence["reads"][0];
    assert_eq!(
        read["observed_length_counts"],
        json!([{"length":20,"count":80},{"length":24,"count":80}])
    );
    assert!(read["read_length_assumption"]
        .as_str()
        .unwrap()
        .contains("lower median"));
    let mut lengths: Vec<_> = read["discovery_record_indices"]
        .as_array()
        .unwrap()
        .iter()
        .map(|i| if i.as_u64().unwrap() <= 80 { 20 } else { 24 })
        .collect();
    lengths.sort_unstable();
    assert_eq!(
        read["candidate"]["observed_extent"],
        lengths[(lengths.len() - 1) / 2]
    );
}
