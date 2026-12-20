use serde_json::{json, Value};
use std::fs;
use std::process::{Command, Output};

const SPEC: &str = "tests/fixtures/synthetic/spec_0_5.yaml";
const TENX: &str = "examples/10xv3/spec.yaml";
const PANEL: &str = "examples/10xv3/motifs.tsv";
const TSO: &str = "AAGCAGTGGTATCAACGCAGAGTACATGGG";

struct Fixture(tempfile::TempDir);

impl Fixture {
    fn new(reads: &[&str]) -> Self {
        let dir = tempfile::tempdir().unwrap();
        let mut data = String::new();
        for (i, s) in reads.iter().enumerate() {
            data.push_str(&format!("@read{i}\n{s}\n+\n{}\n", "I".repeat(s.len())));
        }
        for file in ["synthetic_R1.fastq", "R2.fastq"] {
            fs::write(dir.path().join(file), &data).unwrap();
        }
        Self(dir)
    }

    fn panel(&self, data: &str) -> String {
        let path = self.0.path().join("motifs.tsv");
        fs::write(&path, data).unwrap();
        path.to_str().unwrap().into()
    }

    fn run(&self, command: &str, spec: &str, flags: &[&str]) -> Output {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_seqcheck"));
        cmd.args([command, "-s", spec, "-m", "rna"]);
        if command != "inspect" {
            cmd.args(["--format", "json"]);
        }
        cmd.args(flags)
            .arg(self.0.path().join(if spec == SPEC {
                "synthetic_R1.fastq"
            } else {
                "R2.fastq"
            }))
            .output()
            .unwrap()
    }
}

fn ok(out: Output) -> String {
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

fn rows(out: Output) -> Vec<Value> {
    ok(out)
        .lines()
        .map(|s| serde_json::from_str(s).unwrap())
        .collect()
}

fn results(out: Output) -> Vec<Value> {
    serde_json::from_str::<Value>(&ok(out)).unwrap()["results"]
        .as_array()
        .unwrap()
        .clone()
}

fn metric<'a>(r: &'a Value, name: &str) -> &'a Value {
    &r["observed"]
        .as_array()
        .unwrap()
        .iter()
        .find(|m| m["name"] == name)
        .unwrap()["data"]["value"]
}

#[test]
fn kidney_junctions_in_a_90_base_cdna_region() {
    use seqcheck::sequence::reverse_complement_sequence;
    let examples = [
        format!("{TSO}{}", "A".repeat(60)),
        format!("{}{}", &TSO[..29], "A".repeat(61)),
        format!("{}{}", &TSO[..28], "A".repeat(62)),
        format!("{TSO}AAAAAAAG{}", "A".repeat(52)),
        format!("{TSO}AAAAG{}", "A".repeat(55)),
    ];
    let reads: Vec<_> = examples
        .iter()
        .flat_map(|s| [s.clone(), reverse_complement_sequence(s)])
        .collect();
    let f = Fixture::new(&reads.iter().map(String::as_str).collect::<Vec<_>>());
    let mut spec =
        serde_json::to_value(seqspec::utils::load_spec_path(std::path::Path::new(SPEC)).unwrap())
            .unwrap();
    let read = &mut spec["sequence_spec"][0];
    read["read_id"] = json!("R2");
    for key in ["file_id", "filename", "url"] {
        read["files"][0][key] = json!("R2.fastq");
    }
    read["min_len"] = json!(90);
    read["max_len"] = json!(90);
    let lib = &mut spec["library_spec"][0];
    let mut cdna = lib["regions"][4].clone();
    cdna["min_len"] = json!(90);
    cdna["max_len"] = json!(90);
    cdna["sequence"] = json!("X".repeat(90));
    lib["regions"] = json!([lib["regions"][0], cdna]);
    lib["sequence"] = json!(format!("AAAA{}", "X".repeat(90)));
    lib["min_len"] = json!(94);
    lib["max_len"] = json!(94);
    let path = f.0.path().join("cdna.json");
    fs::write(&path, serde_json::to_vec(&spec).unwrap()).unwrap();
    let spec = path.to_str().unwrap();
    let flags = ["--motifs", PANEL, "--motif-min-poly-a", "25"];
    let observed = rows(f.run("inspect", spec, &flags));
    assert_eq!(observed.len(), 10);
    for (i, row) in observed.iter().enumerate() {
        let example = i / 2;
        let reverse = i % 2 == 1;
        let missing = [0, 1, 2, 0, 0][example];
        let interrupted = example >= 3;
        assert_eq!(row["supplied_tuple_agreement"], "match");
        let obs = &row["reads"][0]["motif"];
        assert_eq!(obs["hits"].as_array().unwrap().len(), 1);
        let hit = &obs["hits"][0];
        assert_eq!(hit["location"], "random_biological");
        assert_eq!(
            hit["orientation"],
            if reverse {
                "reverse_complement"
            } else {
                "forward"
            }
        );
        assert_eq!(hit["missing_3p_bases"], missing);
        assert_eq!(hit["partial"], missing != 0);
        assert_eq!(
            hit["following"],
            if interrupted {
                "interrupted_poly_a"
            } else {
                "poly_a"
            }
        );
        assert_eq!(hit["poly_a_bases"], [60, 61, 62, 59, 59][example]);
        assert_eq!(obs["technical_sequence_only"], !interrupted);
        assert_eq!(obs["technical_sequence_with_interruption"], interrupted);
        assert_eq!(obs["unassigned_bases"], usize::from(interrupted));
        if interrupted {
            let p = if example == 3 { 37 } else { 34 };
            assert_eq!(
                hit["poly_a_interruption"]["position"],
                if reverse { 89 - p } else { p }
            );
            assert_eq!(
                hit["poly_a_interruption"]["base"],
                if reverse { "C" } else { "G" }
            );
        }
    }
    let r = &results(f.run("motif", spec, &flags))[1];
    assert_eq!(metric(r, "poly_a_junction_read_count"), 10);
    assert_eq!(metric(r, "truncated_poly_a_read_count"), 4);
    assert_eq!(metric(r, "interrupted_poly_a_read_count"), 4);
    assert_eq!(metric(r, "poly_a_read_count"), 6);
    assert_eq!(metric(r, "potential_insert_read_count"), 0);
    assert_eq!(metric(r, "technical_sequence_only_count"), 6);
    assert_eq!(metric(r, "technical_sequence_with_interruption_count"), 4);
    let mut extended = results(f.run("check", spec, &flags));
    assert_eq!(&extended.remove(1), r);
    assert_eq!(extended, results(f.run("check", spec, &[])));
    let strict = &results(f.run(
        "motif",
        spec,
        &[
            "--motifs",
            PANEL,
            "--motif-min-poly-a",
            "25",
            "--motif-strict",
        ],
    ))[1];
    assert_eq!(metric(strict, "hit_read_count"), 6);
    assert_eq!(metric(strict, "poly_a_junction_read_count"), 2);
    assert_eq!(metric(strict, "potential_insert_read_count"), 4);
    assert_eq!(metric(strict, "technical_sequence_only_count"), 2);
}

#[test]
fn junction_read_total_counts_a_read_with_both_contexts_once() {
    let read = format!("{TSO}{}{TSO}AAAAG{}", "A".repeat(10), "A".repeat(10));
    let f = Fixture::new(&[&read]);
    let r = &results(f.run("motif", TENX, &["--motifs", PANEL]))[1];
    assert_eq!(metric(r, "by_motif")[0]["hit_count"], 2);
    assert_eq!(metric(r, "poly_a_read_count"), 1);
    assert_eq!(metric(r, "interrupted_poly_a_read_count"), 1);
    assert_eq!(metric(r, "poly_a_junction_read_count"), 1);
    assert_eq!(metric(r, "technical_sequence_with_interruption_count"), 1);
}

#[test]
fn terminal_motif_a_is_not_counted_as_a_truncation() {
    let f = Fixture::new(&["ACGCTAAAAAAAAAAA"]);
    let path = f.panel("adapter\tACGCTA\n");
    let r = &results(f.run(
        "motif",
        TENX,
        &["--motifs", &path, "--motif-min-overlap", "5"],
    ))[1];
    assert_eq!(metric(r, "by_motif")[0]["hit_count"], 1);
    assert_eq!(metric(r, "truncated_poly_a_read_count"), 0);
    assert_eq!(metric(r, "poly_a_junction_read_count"), 1);
}

#[test]
fn junctions_require_exact_anchors_and_enough_observed_as() {
    let reads = [
        format!("{}{}", &TSO[14..29], "A".repeat(25)),
        format!("{}{}", &TSO[15..29], "A".repeat(25)),
        format!("{}{}", &TSO[..27], "A".repeat(25)),
        format!("{}{}", &TSO[..29], "A".repeat(24)),
        format!("{}C{}", &TSO[..29], "A".repeat(30)),
        format!("{}AAAAC{}GC", &TSO[..28], "A".repeat(21)),
        format!("{}AAAAC{}", &TSO[..28], "A".repeat(20)),
        format!("{TSO}AAAAN{}", "A".repeat(40)),
        format!("{TSO}AAAAGG{}", "A".repeat(40)),
        format!("{TSO}AAG{}", "A".repeat(40)),
        format!("CC{}{}CG", &TSO[..29], "A".repeat(25)),
        format!("{TSO}{}GC", "A".repeat(25)),
    ];
    let f = Fixture::new(&reads.iter().map(String::as_str).collect::<Vec<_>>());
    let data = rows(f.run(
        "inspect",
        TENX,
        &[
            "--motifs",
            PANEL,
            "--motif-min-poly-a",
            "25",
            "--motif-min-overlap",
            "15",
        ],
    ));
    let obs = |i: usize| &data[i]["reads"][0]["motif"];
    assert_eq!(obs(0)["hits"][0]["missing_3p_bases"], 1);
    assert_eq!(obs(0)["hits"][0]["stop"], 15);
    for i in [1, 2, 3, 4, 6] {
        assert_eq!(obs(i)["hits"], json!([]), "read {i}");
    }
    assert_eq!(obs(5)["hits"][0]["following"], "interrupted_poly_a");
    assert_eq!(obs(5)["unassigned_bases"], 3);
    assert_eq!(obs(5)["technical_sequence_with_interruption"], false);
    for i in [7, 8, 9] {
        assert_eq!(obs(i)["hits"][0]["poly_a_bases"], 0);
        assert_eq!(obs(i)["technical_sequence_with_interruption"], false);
    }
    assert_eq!(obs(10)["hits"][0]["start"], 2);
    assert_eq!(obs(10)["unassigned_bases"], 4);
    assert_eq!(obs(11)["hits"][0]["following"], "poly_a");
    assert_eq!(obs(11)["unassigned_bases"], 2);
}

#[test]
fn separates_end_clipping_adjacent_poly_a_and_whole_read_coverage() {
    let reverse = seqcheck::sequence::reverse_complement_sequence(TSO);
    let reads = [
        format!("{TSO}CGTACGTACGTC"),
        format!("{TSO}AAAAAAAAAA"),
        format!("{}AAAAAAAAAAA", &TSO[10..]),
        format!("{TSO}AAAAAAAAAAGTC"),
        format!("TTTTTTTTTT{reverse}"),
        format!("{}AAAAAAAAAA", &TSO[11..]),
        format!("G{}AAAAAAAAAA", &TSO[10..]),
        TSO[..22].to_string(),
        format!("{TSO}NACGACGACGACG"),
        format!("{TSO}{TSO}"),
        format!("{TSO}AAAAAAAAA"),
        "AAAAAAAAAAAAAAAAAAAA".into(),
    ];
    let f = Fixture::new(&reads.iter().map(String::as_str).collect::<Vec<_>>());
    let flags = ["--motifs", PANEL];
    let data = rows(f.run("inspect", TENX, &flags));
    let obs = |i: usize| &data[i]["reads"][0]["motif"];
    let hit = |i: usize| &obs(i)["hits"][0];
    assert_eq!(hit(0)["following"], "potential_insert");
    assert_eq!(hit(0)["location"], "unresolved");
    assert_eq!(hit(0)["unassigned_flank_bases"], 12);
    for i in [1, 2, 3, 4] {
        assert_eq!(hit(i)["following"], "poly_a");
        assert_eq!(hit(i)["partial"], i == 2);
        assert_eq!(obs(i)["technical_sequence_only"], i != 3);
    }
    assert_eq!(obs(3)["unassigned_bases"], 3);
    assert_eq!(hit(4)["orientation"], "reverse_complement");
    assert_eq!(hit(4)["start"], 10);
    for i in [5, 6, 11] {
        assert!(obs(i)["hits"].as_array().unwrap().is_empty());
        assert_eq!(obs(i)["technical_sequence_only"], false);
    }
    assert_eq!(hit(7)["following"], "read_end");
    assert_eq!(hit(7)["partial"], true);
    assert_eq!(hit(8)["following"], "unclassified");
    assert_eq!(hit(9)["following"], "technical_motif");
    assert_eq!(obs(9)["technical_sequence_only"], true);
    assert_eq!(hit(10)["following"], "unclassified");
    let report = results(f.run("motif", TENX, &flags));
    let r = &report[1];
    assert_eq!(metric(r, "sampled_count"), 12);
    assert_eq!(metric(r, "full_read_count"), 7);
    assert_eq!(metric(r, "partial_only_read_count"), 2);
    assert_eq!(metric(r, "technical_sequence_only_count"), 5);
    assert_eq!(metric(r, "unresolved_read_count"), 9);
    assert_eq!(metric(r, "poly_a_read_count"), 4);
    assert_eq!(metric(r, "potential_insert_read_count"), 1);
    let full_poly = metric(r, "contexts")
        .as_array()
        .unwrap()
        .iter()
        .find(|row| {
            row["following"] == "poly_a"
                && row["partial"] == false
                && row["orientation"] == "forward"
        })
        .unwrap();
    assert_eq!(full_poly["read_count"], 2);
    assert_eq!(full_poly["technical_only_read_count"], 1);
    assert_eq!(metric(r, "by_motif")[0]["read_count"], 9);
    assert_eq!(metric(r, "by_motif")[0]["hit_count"], 10);
    assert!(rows(f.run(
        "inspect",
        TENX,
        &["--motifs", PANEL, "--motif-unexpected-only"]
    ))
    .is_empty());
}

#[test]
fn places_motifs_without_calling_a_umi_biological_or_changing_qc() {
    let f = Fixture::new(&[
        "ACGTTTGGtagc",
        "ACGTTTTAGCCC",
        "ACGTTTGGGCTA",
        "ACGTTTGGATAT",
    ]);
    let path = f.panel("# test\nname\tsequence\nadapter\tTAGC\n");
    let flags = ["--motifs", &path];
    let data = rows(f.run("inspect", SPEC, &flags));
    let hit = |i: usize| &data[i]["reads"][0]["motif"]["hits"][0];
    assert_eq!(hit(0)["location"], "random_biological");
    assert_eq!(hit(0)["region_id"], "cdna");
    assert_eq!(hit(1)["location"], "boundary_spanning");
    assert_eq!(hit(2)["orientation"], "reverse_complement");
    let selected = rows(f.run(
        "inspect",
        SPEC,
        &["--motifs", &path, "--motif-unexpected-only", "-r", "cdna"],
    ));
    assert_eq!(selected.len(), 2);
    let plain = results(f.run("check", SPEC, &[]));
    let mut extended = results(f.run("check", SPEC, &flags));
    let motif = extended.remove(1);
    assert_eq!(plain, extended);
    assert_eq!(metric(&motif, "unexpected_read_count"), 2);
    assert_eq!(motif, results(f.run("motif", SPEC, &flags))[1]);
    let path = f.panel("two\tGG\n");
    let rows = rows(f.run("inspect", SPEC, &["--motifs", &path]));
    assert_eq!(
        rows[3]["reads"][0]["motif"]["hits"][0]["location"],
        "other_random"
    );
    assert_eq!(rows[3]["reads"][0]["motif"]["hits"][0]["region_id"], "umi");
}

#[test]
fn settings_sampling_and_palindromes_are_reproducible() {
    let f = Fixture::new(&["ACGTTTGGATAT", "ACGTTTGGATAT", "ACGTTTGGATAT"]);
    let path = f.panel("palindrome\tatat\n");
    let flags = [
        "--motifs",
        &path,
        "--sampling",
        "reservoir",
        "--seed",
        "9",
        "-n",
        "2",
    ];
    let data = rows(f.run("inspect", SPEC, &flags));
    assert_eq!(data.len(), 2);
    let hits = &data[0]["reads"][0]["motif"]["hits"];
    assert_eq!(hits.as_array().unwrap().len(), 1);
    assert_eq!(hits[0]["orientation"], "both");
    assert_eq!(hits[0]["following"], "ambiguous_orientation");
    let r = results(f.run("motif", SPEC, &flags));
    assert_eq!(metric(&r[1], "sampled_count"), 2);
    assert_eq!(metric(&r[1], "by_motif")[0]["hit_count"], 2);
    assert_eq!(r[1], results(f.run("check", SPEC, &flags))[1]);
    assert!(rows(f.run("inspect", SPEC, &[]))[0]["reads"][0]
        .get("motif")
        .is_none());
}

#[test]
fn thresholds_apply_in_motif_orientation_and_do_not_promote_umis() {
    let clipped = format!("{}AAAAAAAA", &TSO[11..]);
    let reverse = seqcheck::sequence::reverse_complement_sequence(&clipped);
    let short_insert = format!("{TSO}AACGTAGT");
    let f = Fixture::new(&[&reverse, &short_insert]);
    let data = rows(f.run(
        "inspect",
        TENX,
        &[
            "--motifs",
            PANEL,
            "--motif-min-overlap",
            "19",
            "--motif-min-poly-a",
            "8",
            "--motif-min-insert",
            "8",
        ],
    ));
    let hit = &data[0]["reads"][0]["motif"]["hits"][0];
    assert_eq!(hit["orientation"], "reverse_complement");
    assert_eq!(hit["partial"], true);
    assert_eq!(hit["following"], "poly_a");
    assert_eq!(
        data[1]["reads"][0]["motif"]["hits"][0]["following"],
        "potential_insert"
    );
    let f = Fixture::new(&["ACGTTTGCATAT"]);
    let path = f.panel("linker\tGTTT\n");
    let data = rows(f.run(
        "inspect",
        SPEC,
        &["--motifs", &path, "--motif-min-insert", "2"],
    ));
    assert_eq!(
        data[0]["reads"][0]["motif"]["hits"][0]["following"],
        "unclassified"
    );
}

#[test]
fn invalid_panels_and_missing_options_fail_before_scanning() {
    let f = Fixture::new(&["ACGTTTGGATAT"]);
    for panel in [
        "",
        "missing",
        "a\tNNNN",
        "a\tACGT\na\tAATT",
        "a\tGGTA\nb\tTACC",
        "a\tAAA\tTTT",
    ] {
        let path = f.panel(panel);
        assert!(!f.run("motif", SPEC, &["--motifs", &path]).status.success());
    }
    assert!(!f.run("motif", SPEC, &[]).status.success());
    assert!(!f.run("check", SPEC, &["--motif-strict"]).status.success());
    assert!(!f
        .run("check", SPEC, &["--motif-min-overlap", "5"])
        .status
        .success());
    assert!(!f
        .run("inspect", SPEC, &["--motif-unexpected-only"])
        .status
        .success());
}

#[test]
fn histograms_ignore_case_and_exact_diversity_does_not_silently_truncate() {
    let f = Fixture::new(&["ACGTTTggATAT", "ACGTTTGGATAT"]);
    let report = results(f.run("hist", SPEC, &["-r", "umi"]));
    assert_eq!(
        metric(&report[1], "sequence_histogram"),
        &json!([{"sequence":"GG","count":2}])
    );
    for command in ["random", "check"] {
        let out = f.run(command, SPEC, &["--max-random-sequences", "1"]);
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr).contains("--max-random-sequences"));
        assert!(out.stdout.is_empty());
    }
}
