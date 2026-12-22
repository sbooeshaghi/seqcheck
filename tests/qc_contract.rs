//! Small independently counted cases for the empirical QC contract.
mod common;

use flate2::{write::GzEncoder, Compression};
use serde_json::{json, Value};
use std::fs;
use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Output};
use std::sync::atomic::{AtomicU64, Ordering};

static NEXT_FIXTURE: AtomicU64 = AtomicU64::new(0);

struct Fixture {
    root: PathBuf,
    spec: Value,
}

impl Fixture {
    fn new() -> Self {
        let root = std::env::temp_dir().join(format!(
            "seqcheck-contract-{}-{}",
            std::process::id(),
            NEXT_FIXTURE.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir_all(&root).unwrap();
        let assay = seqspec::utils::load_spec_path(std::path::Path::new(
            "tests/fixtures/synthetic/spec_0_5.yaml",
        ))
        .unwrap();
        let mut spec = serde_json::to_value(assay).unwrap();
        spec["library_spec"][0]["regions"][1]["onlist"]["url"] = json!(fs::canonicalize(
            "tests/fixtures/synthetic/onlists/synthetic_barcodes.txt"
        )
        .unwrap());
        Self { root, spec }
    }

    fn write(&self, records: &[(&str, &str)]) {
        fs::write(
            self.root.join("spec.json"),
            serde_json::to_vec(&self.spec).unwrap(),
        )
        .unwrap();
        fs::write(
            self.root.join("synthetic_R1.fastq"),
            records
                .iter()
                .enumerate()
                .map(|(index, (sequence, quality))| {
                    format!("@r{index}\n{sequence}\n+\n{quality}\n")
                })
                .collect::<String>(),
        )
        .unwrap();
    }

    fn run(&self, command: &str, extra: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_seqcheck"))
            .args([command, "-s"])
            .arg(self.root.join("spec.json"))
            .args(["-m", "rna", "-n", "0", "--format", "json"])
            .args(extra)
            .arg(self.root.join("synthetic_R1.fastq"))
            .output()
            .unwrap()
    }

    fn report(&self, command: &str) -> Value {
        let output = self.run(command, &[]);
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        serde_json::from_slice(&output.stdout).unwrap()
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.root).unwrap();
    }
}

fn metric<'a>(result: &'a Value, name: &str) -> &'a Value {
    &result["observed"]
        .as_array()
        .unwrap()
        .iter()
        .find(|item| item["name"] == name)
        .unwrap()["data"]["value"]
}

#[test]
#[ignore = "requires SEQCHECK_TEST_BROWSER pointing to Chrome or Chromium"]
fn html_report_is_safe_and_truthful_in_a_browser() {
    use seqcheck::html_report::{build_seqspec_lib_data, render_report_html};
    let browser = std::env::var("SEQCHECK_TEST_BROWSER").unwrap();
    let fixture = Fixture::new();
    fixture.write(&[("ACGTTTGGCCCC", "IIIIIIIIIIII")]);
    let mut report: seqcheck::report::Report =
        serde_json::from_value(fixture.report("quality")).unwrap();
    report.meta.spec = "__SEQCHECK_VERSION__<!--<script></script>".into();
    report.meta.requested_reads = 0;
    for result in &mut report.results {
        result.assessment.clear();
    }
    let assay = seqspec::utils::load_spec_path(&fixture.root.join("spec.json")).unwrap();
    let mut lib = build_seqspec_lib_data(&assay, "rna").unwrap();
    let payload = "barcode\" onmouseover=\"this.dataset.auditProbe=1\" data-tail=\"";
    let template = lib.regions[0].clone();
    lib.regions = (0..51)
        .map(|i| {
            let mut region = template.clone();
            region.region_id = if i == 0 {
                payload.into()
            } else {
                format!("region{i}")
            };
            region.name = region.region_id.clone();
            region.len = if i < 50 { 1 } else { 1000 };
            region.min_len = region.len;
            region.max_len = region.len;
            region.bp_start = i;
            region.bp_end = i + region.len;
            region.is_leaf = true;
            region
        })
        .collect();
    lib.region_nodes = lib.regions.clone();
    lib.total_bp = 1050;
    let read_template = lib.reads[0].clone();
    lib.reads = (0..4)
        .map(|i| {
            let mut read = read_template.clone();
            read.read_id = format!("read{i}");
            read.label = read.read_id.clone();
            read.start = 0;
            read.end = 100;
            read.strand = "pos".into();
            read
        })
        .collect();
    let path = fixture.root.join("browser.html");
    let html = render_report_html(
        &report,
        Some(&lib),
        "now",
        &fixture.root.join("report.json"),
        &path,
    )
    .unwrap();
    let assertions = r#"<script>
    try {
      function check(condition, message) { if (!condition) throw Error(message); }
      const data = JSON.parse(document.getElementById('seqcheck-report-data').textContent);
      check(data.meta.spec === '__SEQCHECK_VERSION__' + '<' + '!--<' + 'script></scr' + 'ipt>', 'literal metadata');
      check(document.querySelectorAll('.ri-badge.unassessed').length === data.results.length, 'unassessed is not pass');
      check(!document.querySelector('.ri-badge.pass'), 'no false pass');
      check(document.body.textContent.includes('requested reads per file'), 'sampling label');
      check(!document.querySelector('[onmouseover], [data-tail]'), 'metadata attribute injection');
      const payload = 'barcode" onmouseover="this.dataset.auditProbe=1" data-tail="';
      const ids = [...document.querySelectorAll('[data-id]')].map(e => e.dataset.id);
      check(ids.filter(id => id === payload).length >= 2, 'preserve exact selector and SVG identifiers');
      const svg = document.querySelector('.mol-svg');
      const bounds = svg.viewBox.baseVal;
      const boxes = [...svg.querySelectorAll('.region-rect')];
      check(boxes.length === 51 && boxes.every(r => r.width.baseVal.value > 0), 'positive region widths');
      check(Math.abs(boxes[50].width.baseVal.value / boxes[0].width.baseVal.value - 1000) < 1e-3, 'proportional lengths');
      for (const read of svg.querySelectorAll('.read-group')) {
        const box = read.getBBox();
        check(box.y >= bounds.y && box.y + box.height <= bounds.y + bounds.height, 'read track inside viewBox');
      }
      const query = 'x" onfocus="this.dataset.auditProbe=1" data-tail="';
      let q = document.getElementById('q');
      q.value = query;
      q.dispatchEvent(new Event('input'));
      q = document.getElementById('q');
      check(q.value === query && !q.hasAttribute('onfocus') && !q.hasAttribute('data-tail') && !q.hasAttribute('data-audit-probe'), 'search attribute injection');
      document.body.dataset.auditResult = 'passed';
    } catch (error) { document.body.dataset.auditFailure = error.message; }
    </script>"#;
    fs::write(
        &path,
        html.replace("</body>", &format!("{assertions}</body>")),
    )
    .unwrap();
    let dom_path = fixture.root.join("dom.html");
    let stderr_path = fixture.root.join("chrome.stderr");
    let mut child = Command::new(browser)
        .env_remove("DYLD_FALLBACK_LIBRARY_PATH")
        .env_remove("LD_LIBRARY_PATH")
        .args([
            "--headless",
            "--disable-gpu",
            "--no-first-run",
            "--disable-background-networking",
            "--timeout=10000",
            "--dump-dom",
        ])
        .arg(format!(
            "--user-data-dir={}",
            fixture.root.join("chrome").display()
        ))
        .arg(format!("file://{}", path.display()))
        .stdout(fs::File::create(&dom_path).unwrap())
        .stderr(fs::File::create(&stderr_path).unwrap())
        .spawn()
        .unwrap();
    // Chrome can linger after dumping the DOM. Bound the test by its assertions,
    // not by background browser shutdown, and always reap the child we created.
    let deadline = std::time::Instant::now() + std::time::Duration::from_secs(30);
    while child.try_wait().unwrap().is_none() {
        let dom = fs::read_to_string(&dom_path).unwrap_or_default();
        if dom.contains("data-audit-result=\"passed\"")
            || dom.contains("data-audit-failure=\"")
            || std::time::Instant::now() >= deadline
        {
            child.kill().unwrap();
            child.wait().unwrap();
            break;
        }
        std::thread::sleep(std::time::Duration::from_millis(100));
    }
    let dom = fs::read_to_string(dom_path).unwrap();
    assert!(
        dom.contains("data-audit-result=\"passed\""),
        "browser contract failed: {}\n{}",
        dom.lines()
            .find(|line| line.contains("<body"))
            .unwrap_or("no DOM"),
        fs::read_to_string(stderr_path).unwrap()
    );
}

#[test]
fn variable_boundaries_are_not_reported_as_read_errors_on_either_strand() {
    for strand in ["pos", "neg"] {
        let mut fixture = Fixture::new();
        let regions = fixture.spec["library_spec"][0]["regions"]
            .as_array_mut()
            .unwrap();
        regions.remove(3); // remove the two-base UMI, leaving spacer, linker, tail
        regions[1]["sequence_type"] = json!("random");
        regions[1]["sequence"] = json!("XXXX");
        regions[1]["onlist"] = Value::Null;
        regions[1]["min_len"] = json!(2);
        if strand == "neg" {
            regions.reverse();
        }
        fixture.spec["library_spec"][0]["min_len"] = json!(12);
        fixture.spec["library_spec"][0]["max_len"] = json!(14);
        fixture.spec["library_spec"][0]["sequence"] = json!(if strand == "pos" {
            "AAAAXXXXTTXXXX"
        } else {
            "XXXXTTXXXXAAAA"
        });
        fixture.spec["sequence_spec"][0]["min_len"] = json!(8);
        fixture.spec["sequence_spec"][0]["max_len"] = json!(10);
        fixture.spec["sequence_spec"][0]["strand"] = json!(strand);
        fixture.write(&[(
            if strand == "pos" {
                "ACTTGGGG"
            } else {
                "GTAACCCC"
            },
            "IIIIIIII",
        )]);
        for command in [
            "check",
            "fixed",
            "onlist",
            "random",
            "quality",
            "coverage",
            "composition",
        ] {
            let report = fixture.report(command);
            let results = report["results"].as_array().unwrap();
            if matches!(command, "coverage" | "check") {
                let library = results
                    .iter()
                    .find(|r| r["check"] == "library_coverage")
                    .unwrap();
                let rows = library["expected"][0]["data"]["value"].as_array().unwrap();
                let linker = rows
                    .iter()
                    .find(|row| row["region_id"] == "linker")
                    .unwrap();
                assert_eq!(linker["projection"], "indeterminate");
                assert!(linker["projected_bases"].is_null());
            }
            assert!(results[0]["assessment"]
                .as_array()
                .unwrap()
                .iter()
                .any(|a| a["code"] == "region_geometry_indeterminate"));
            assert!(!results.iter().any(|r| matches!(
                r["check"].as_str(),
                Some("fixed" | "onlist" | "random" | "quality" | "coverage" | "composition")
            )));
        }
        for command in ["cut", "hist"] {
            let output = fixture.run(command, &["-r", "linker"]);
            assert!(!output.status.success());
            assert!(String::from_utf8_lossy(&output.stderr).contains("indeterminate coordinates"));
        }
    }
}

#[test]
fn coverage_separates_short_records_from_unsequenced_regions() {
    let mut fixture = Fixture::new();
    fixture.spec["sequence_spec"][0]["min_len"] = json!(6);
    fixture.spec["sequence_spec"][0]["max_len"] = json!(6);
    fixture.write(&[("ACGTTT", "IIIIII"), ("ACGTT", "IIIII"), ("ACGT", "IIII")]);
    for command in ["coverage", "check"] {
        let report = fixture.report(command);
        let results = report["results"].as_array().unwrap();
        let linker = results
            .iter()
            .find(|r| r["check"] == "coverage" && r["regions"] == json!(["linker"]))
            .unwrap();
        assert_eq!(metric(linker, "full_region_count"), 1);
        assert_eq!(metric(linker, "partial_region_count"), 1);
        assert_eq!(metric(linker, "absent_region_count"), 1);
        assert_eq!(metric(linker, "covered_count"), 1);
        let library = results
            .iter()
            .find(|r| r["check"] == "library_coverage")
            .unwrap();
        let rows = library["expected"][0]["data"]["value"].as_array().unwrap();
        let find = |id: &str| rows.iter().find(|row| row["region_id"] == id).unwrap();
        assert_eq!(find("linker")["projection"], "full");
        assert_eq!(find("umi")["projection"], "absent");
        assert_eq!(find("umi")["projected_bases"], 0);
        assert_eq!(library["assessment"][0]["type"], "interpretation");
    }
}

#[test]
fn offset_onlist_identity_uses_distinct_sequences_in_read_orientation() {
    for strand in ["pos", "neg"] {
        let mut fixture = Fixture::new();
        fixture.spec["seqspec_version"] = json!("0.6.0");
        fixture.spec["library_spec"][0]["regions"][1]["onlist"] = common::write_onlist(
            fixture.root.join("barcodes.txt"),
            "ACAT\nACAT\nTCAA\nAAGT\n",
        );
        if strand == "neg" {
            fixture.spec["library_spec"][0]["regions"]
                .as_array_mut()
                .unwrap()
                .reverse();
            fixture.spec["library_spec"][0]["sequence"] = json!("XXXXXXTTNNNNAAAA");
        }
        let read = &mut fixture.spec["sequence_spec"][0];
        read["strand"] = json!(strand);
        read["offset"] = json!(1);
        read["min_len"] = json!(2);
        read["max_len"] = json!(2);
        let (shared, unique) = if strand == "pos" {
            ("CA", "AG")
        } else {
            ("TG", "CT")
        };
        fixture.write(&[(shared, "II"), (unique, "II"), ("A", "I")]);
        let report = fixture.report("check");
        let results = report["results"].as_array().unwrap();
        let r = results.iter().find(|r| r["check"] == "onlist").unwrap();
        assert_eq!(metric(r, "onlist_entry_count"), 3);
        assert_eq!(metric(r, "unique_onlist_count"), 1);
        assert_eq!(metric(r, "ambiguous_onlist_count"), 1);
        assert_eq!(metric(r, "ambiguous_onlist_entry_count"), 2);
        assert_eq!(metric(r, "offlist_count"), 0);
        assert_eq!(metric(r, "short_read_count"), 1);
        let barcode = results
            .iter()
            .find(|r| r["check"] == "coverage" && r["regions"] == json!(["barcode"]))
            .unwrap();
        assert_eq!(metric(barcode, "covered_count"), 2);
        assert_eq!(metric(barcode, "partial_region_count"), 3);
    }
}

#[test]
fn quality_counts_partial_reads_instead_of_only_the_complete_survivor() {
    let fixture = Fixture::new();
    let mut records = vec![("ACGTTTGGCCCC", "IIIIIIIIIIII")];
    records.extend(vec![("AC", "!!"); 9]);
    fixture.write(&records);
    for command in ["quality", "check"] {
        let report = fixture.report(command);
        let result = report["results"]
            .as_array()
            .unwrap()
            .iter()
            .find(|r| r["check"] == "quality" && r["regions"] == json!(["barcode"]))
            .unwrap();
        assert_eq!(metric(result, "covered_count"), 1);
        assert_eq!(metric(result, "short_read_count"), 9);
        assert_eq!(metric(result, "base_count"), 22);
        assert_eq!(metric(result, "low_quality_base_count"), 18);
        assert!(
            (metric(result, "low_quality_base_fraction")
                .as_f64()
                .unwrap()
                - 18.0 / 22.0)
                .abs()
                < 1e-12
        );
        let positions = metric(result, "position_quality").as_array().unwrap();
        assert_eq!(
            positions
                .iter()
                .map(|p| p["base_count"].as_u64().unwrap())
                .collect::<Vec<_>>(),
            vec![10, 10, 1, 1]
        );
        assert_eq!(positions[0]["low_quality_base_fraction"], 0.9);
        assert_eq!(positions[2]["low_quality_base_fraction"], 0.0);
        assert!(result["assessment"]
            .as_array()
            .unwrap()
            .iter()
            .any(|a| a["code"] == "region_quality_below_threshold"));
    }
    fixture.write(&[("AC", "!!")]);
    let report = fixture.report("quality");
    let result = report["results"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["regions"] == json!(["barcode"]))
        .unwrap();
    assert_eq!(metric(result, "covered_count"), 0);
    assert_eq!(metric(result, "low_quality_base_fraction"), 1.0);
}

#[test]
fn composition_counts_partial_reads_case_and_ambiguous_bases_on_both_strands() {
    for strand in ["pos", "neg"] {
        let mut fixture = Fixture::new();
        if strand == "neg" {
            fixture.spec["library_spec"][0]["regions"]
                .as_array_mut()
                .unwrap()
                .reverse();
            fixture.spec["library_spec"][0]["sequence"] = json!("XXXXXXTTNNNNAAAA");
            fixture.spec["sequence_spec"][0]["strand"] = json!("neg");
        }
        fixture.write(&[
            ("acgtTTgNCCCC", "IIIIIIIIIIII"),
            ("CrYtTTNN", "IIIIIIII"),
            ("Gn", "II"),
        ]);
        let standalone = fixture.report("composition");
        let bundled = fixture.report("check");
        let select = |report: &Value| -> Vec<Value> {
            report["results"]
                .as_array()
                .unwrap()
                .iter()
                .filter(|r| r["check"] == "composition")
                .cloned()
                .collect()
        };
        let results = select(&standalone);
        assert_eq!(results, select(&bundled));
        assert_eq!(results.len(), 4);
        let barcode = results
            .iter()
            .find(|r| r["regions"] == json!(["barcode"]))
            .unwrap();
        assert_eq!(metric(barcode, "sampled_count"), 3);
        let positions = metric(barcode, "position_base_counts");
        assert_eq!(
            positions,
            &json!([
                {"region_position":1,"read_position":1,"base_count":3,"a_count":1,"c_count":1,"g_count":1,"t_count":0,"non_acgt_count":0},
                {"region_position":2,"read_position":2,"base_count":3,"a_count":0,"c_count":1,"g_count":0,"t_count":0,"non_acgt_count":2},
                {"region_position":3,"read_position":3,"base_count":2,"a_count":0,"c_count":0,"g_count":1,"t_count":0,"non_acgt_count":1},
                {"region_position":4,"read_position":4,"base_count":2,"a_count":0,"c_count":0,"g_count":0,"t_count":2,"non_acgt_count":0}
            ])
        );
        let umi = results
            .iter()
            .find(|r| r["regions"] == json!(["umi"]))
            .unwrap();
        assert_eq!(metric(umi, "position_base_counts")[0]["read_position"], 7);
        assert_eq!(metric(umi, "position_base_counts")[0]["g_count"], 1);
        assert_eq!(metric(umi, "position_base_counts")[1]["non_acgt_count"], 2);
        for result in results {
            assert!(result.get("assessment").is_none());
            for position in metric(&result, "position_base_counts").as_array().unwrap() {
                let sum: u64 = ["a_count", "c_count", "g_count", "t_count", "non_acgt_count"]
                    .iter()
                    .map(|key| position[key].as_u64().unwrap())
                    .sum();
                assert_eq!(position["base_count"], sum);
            }
        }
    }
}

#[test]
fn composition_keeps_zero_denominators_and_honors_sampling_limit() {
    let fixture = Fixture::new();
    fixture.write(&[]);
    let report = fixture.report("composition");
    for result in report["results"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|r| r["check"] == "composition")
    {
        assert_eq!(metric(result, "sampled_count"), 0);
        for position in metric(result, "position_base_counts").as_array().unwrap() {
            assert_eq!(position["base_count"], 0);
            assert_eq!(position["non_acgt_count"], 0);
        }
    }
    fixture.write(&[("A", "I"), ("CCCC", "IIII")]);
    // Fixture::run already supplies -n; invoke explicitly to avoid duplicate flags.
    let output = Command::new(env!("CARGO_BIN_EXE_seqcheck"))
        .args(["composition", "-s"])
        .arg(fixture.root.join("spec.json"))
        .args(["-m", "rna", "-n", "1", "--format", "json"])
        .arg(fixture.root.join("synthetic_R1.fastq"))
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let report: Value = serde_json::from_slice(&output.stdout).unwrap();
    let barcode = report["results"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["check"] == "composition" && r["regions"] == json!(["barcode"]))
        .unwrap();
    assert_eq!(metric(barcode, "sampled_count"), 1);
    let positions = metric(barcode, "position_base_counts");
    assert_eq!(positions[0]["a_count"], 1);
    assert_eq!(positions[1]["base_count"], 0);
}

#[test]
fn fastq_boundaries_are_checked_before_the_sample_limit() {
    let fixture = Fixture::new();
    fixture.write(&[]);
    for malformed in [
        b"@r\nACGT+\nIIII\n".as_slice(),
        b"@r\nACGT\n+\nIIIII\n",
        b"@r\nACGT\n+\nIIII@next\nACGT\n+\nIIII\n",
        b"@\nACGT\n+\nIIII\n",
        b"@r\n\xff\n+\nI\n",
        b"@r\nACGT\n+\nII\n",
        b"tests/fixtures/synthetic/fastqs/synthetic_R1.fastq\n",
    ] {
        fs::write(fixture.root.join("synthetic_R1.fastq"), malformed).unwrap();
        for command in ["length", "check", "quality"] {
            let output = Command::new(env!("CARGO_BIN_EXE_seqcheck"))
                .args([command, "-s"])
                .arg(fixture.root.join("spec.json"))
                .args(["-m", "rna", "-n", "1", "--format", "json"])
                .arg(fixture.root.join("synthetic_R1.fastq"))
                .output()
                .unwrap();
            assert_eq!(output.status.code(), Some(1), "{command}: {malformed:?}");
            assert!(output.stdout.is_empty());
        }
    }
}

fn gzip(data: &[u8]) -> Vec<u8> {
    let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
    encoder.write_all(data).unwrap();
    encoder.finish().unwrap()
}

#[test]
fn wrapped_crlf_fastq_and_all_gzip_members_are_read() {
    let fixture = Fixture::new();
    fixture.write(&[]);
    let record = b"@r\r\nACGTTT\r\nGGCCCC\r\n+\r\nI@I+II\r\nIIIIII\r\n";
    for bytes in [
        record.to_vec(),
        [gzip(b""), gzip(record), gzip(record)].concat(),
    ] {
        fs::write(fixture.root.join("synthetic_R1.fastq"), &bytes).unwrap();
        let report = fixture.report("length");
        let result = report["results"]
            .as_array()
            .unwrap()
            .iter()
            .find(|r| r["check"] == "length")
            .unwrap();
        assert_eq!(
            metric(result, "sampled_count"),
            if bytes == record { 1 } else { 2 }
        );
    }
    let mut truncated = [gzip(record), gzip(record)].concat();
    truncated.truncate(truncated.len() - 4);
    fs::write(fixture.root.join("synthetic_R1.fastq"), truncated).unwrap();
    assert!(!fixture.run("length", &[]).status.success());
}

#[test]
fn onlist_members_are_not_dropped_or_invalid_sequences_truncated_to_fit() {
    let mut fixture = Fixture::new();
    let onlist = fixture.root.join("barcodes.bin");
    fixture.spec["library_spec"][0]["regions"][1]["onlist"] = common::write_onlist(
        &onlist,
        [gzip(b""), gzip(b"TGCA\n"), gzip(b"ACGT\n")].concat(),
    );
    fixture.write(&[("ACGTTTGGCCCC", "IIIIIIIIIIII")]);
    let report = fixture.report("onlist");
    let result = report["results"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["check"] == "onlist")
        .unwrap();
    assert_eq!(metric(result, "exact_onlist_count"), 1);
    for (bad, expected) in [
        ("ACGTA\n", "invalid onlist sequence"),
        ("ACGT\nACGTA\n", "invalid onlist sequence"),
        ("ACGT\tTGCA\n", "multiple candidate sequence columns"),
    ] {
        fixture.spec["library_spec"][0]["regions"][1]["onlist"] =
            common::write_onlist(&onlist, bad);
        fixture.write(&[("ACGTTTGGCCCC", "IIIIIIIIIIII")]);
        let output = fixture.run("onlist", &[]);
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            !output.status.success() && stderr.contains(expected),
            "{bad}: {stderr}"
        );
    }
}

#[test]
fn changed_reference_fails_before_scoring_reads() {
    let mut fixture = Fixture::new();
    let path = fixture.root.join("barcodes.txt");
    fixture.spec["library_spec"][0]["regions"][1]["onlist"] = common::write_onlist(&path, "ACGT\n");
    fixture.write(&[("ACGTTTGGCCCC", "IIIIIIIIIIII")]);
    fs::write(path, "TCGT\n").unwrap();
    for command in ["onlist", "check"] {
        let output = fixture.run(command, &[]);
        assert!(!output.status.success());
        assert!(String::from_utf8_lossy(&output.stderr).contains("onlist MD5 mismatch"));
        assert!(output.stdout.is_empty());
    }
}

#[test]
fn zero_width_regions_are_not_empirical_sequence_observations() {
    let mut fixture = Fixture::new();
    let mut empty = fixture.spec["library_spec"][0]["regions"][2].clone();
    empty["region_id"] = json!("empty");
    empty["sequence"] = json!("");
    empty["min_len"] = json!(0);
    empty["max_len"] = json!(0);
    fixture.spec["library_spec"][0]["regions"]
        .as_array_mut()
        .unwrap()
        .insert(2, empty);
    fixture.write(&[("ACGTTTGGCCCC", "IIIIIIIIIIII")]);
    let report = fixture.report("check");
    assert!(!report["results"]
        .as_array()
        .unwrap()
        .iter()
        .any(|r| r["regions"] == json!(["empty"])));
}

#[test]
fn variable_region_is_measurable_when_the_read_ends_before_its_minimum_end() {
    let mut fixture = Fixture::new();
    fixture.spec["library_spec"][0]["regions"][3]["max_len"] = json!(8);
    fixture.spec["library_spec"][0]["regions"][3]["sequence"] = json!("XXXXXXXX");
    fixture.spec["library_spec"][0]["max_len"] = json!(22);
    fixture.spec["library_spec"][0]["sequence"] = json!("AAAANNNNTTXXXXXXXXXXXX");
    fixture.spec["sequence_spec"][0]["min_len"] = json!(8);
    fixture.spec["sequence_spec"][0]["max_len"] = json!(8);
    fixture.write(&[("ACGTTTGG", "IIIIIIII")]);
    let report = fixture.report("check");
    let umi = report["results"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["check"] == "random" && r["regions"] == json!(["umi"]))
        .unwrap();
    assert_eq!(metric(umi, "covered_count"), 1);
    assert!(!report["results"][0]["assessment"]
        .as_array()
        .unwrap()
        .iter()
        .any(|a| a["code"] == "region_geometry_indeterminate"));
}

#[test]
fn offset_entropy_reports_eligibility_and_nulls_instead_of_hiding_them() {
    let fixture = Fixture::new();
    let mut records = vec![("NNNNNNAANN", "IIIIIIIIII"); 8];
    records.extend([("NNNNNNAAAN", "IIIIIIIIII"), ("NNNNNNAACN", "IIIIIIIIII")]);
    fixture.write(&records);
    let report = fixture.report("random");
    let umi = report["results"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["check"] == "random" && r["regions"] == json!(["umi"]))
        .unwrap();
    let entropy = metric(umi, "sequence_entropy_fraction_by_offset");
    assert_eq!(entropy.as_array().unwrap().len(), 5);
    assert_eq!(entropy[0]["value"], Value::Null);
    assert_eq!(entropy[2]["value"], 0.0);
    assert_eq!(entropy[3]["value"], 1.0);
    let counts = metric(umi, "entropy_window_counts");
    assert_eq!(counts[2]["canonical_count"], 10);
    assert_eq!(counts[3]["canonical_count"], 2);
    assert_eq!(counts[3]["covered_count"], 10);
}

#[test]
fn overlap_measurements_do_not_change_with_the_assessment_policy() {
    let fixture = Fixture::new();
    let r1 = fixture.root.join("overlap_R1.fastq");
    let r2 = fixture.root.join("overlap_R2.fastq");
    fs::write(
        &r1,
        (0..10)
            .map(|i| {
                format!(
                    "@r{i}{} 1:N:0:ACGT\r\nACGTAA\r\n+\r\nIIIIII\r\n",
                    if i % 2 == 0 { "/1" } else { "" }
                )
            })
            .collect::<String>(),
    )
    .unwrap();
    fs::write(
        &r2,
        (0..10)
            .map(|i| {
                format!(
                    "@r{i}{} 2:N:0:ACGT\r\n{}\r\n+\r\nIIIIII\r\n",
                    if i % 2 == 0 { "/2" } else { "" },
                    if i == 0 { "CTACGT" } else { "NTACGT" }
                )
            })
            .collect::<String>(),
    )
    .unwrap();
    let mut observations = Vec::new();
    for minimum in ["0.9", "0.1"] {
        let output = Command::new(env!("CARGO_BIN_EXE_seqcheck"))
            .args([
                "overlap",
                "-s",
                "tests/fixtures/overlap/spec.yaml",
                "-m",
                "rna",
                "-n",
                "0",
                "--format",
                "json",
                "--minimum-overlap-comparable-fraction",
                minimum,
                "--maximum-overlap-mismatch-fraction",
                "0.5",
            ])
            .arg(&r1)
            .arg(&r2)
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let report: Value = serde_json::from_slice(&output.stdout).unwrap();
        let result = report["results"]
            .as_array()
            .unwrap()
            .iter()
            .find(|r| r["regions"] == json!(["shared_insert"]))
            .unwrap();
        assert_eq!(metric(result, "maximum_position_mismatch_fraction"), 1.0);
        observations.push(result["observed"].clone());
    }
    assert_eq!(observations[0], observations[1]);
    fs::write(&r2, b"@r0/2\nCTACGT\n+\nIIIIIII\n").unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_seqcheck"))
        .args([
            "overlap",
            "-s",
            "tests/fixtures/overlap/spec.yaml",
            "-m",
            "rna",
            "-n",
            "1",
        ])
        .arg(r1)
        .arg(r2)
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(1));
}

#[test]
fn report_rejects_bad_metric_shapes_future_schema_and_missing_explicit_spec() {
    let fixture = Fixture::new();
    fixture.write(&[("ACGTTTGGCCCC", "IIIIIIIIIIII")]);
    let original = fixture.report("length");
    for mutation in ["records", "series", "schema", "spec"] {
        let mut report = original.clone();
        if mutation == "schema" {
            report["report_schema_version"] = json!("99.0.0");
        }
        if mutation == "records" || mutation == "series" {
            report["results"][1]["observed"][0]["data"] =
                json!({"kind": mutation, "value": "not an array"});
        }
        let input = fixture.root.join("report.json");
        fs::write(&input, serde_json::to_vec(&report).unwrap()).unwrap();
        let mut command = Command::new(env!("CARGO_BIN_EXE_seqcheck"));
        command
            .args(["report", "-i"])
            .arg(input)
            .arg("-o")
            .arg(fixture.root.join("report.html"));
        if mutation == "spec" {
            command.arg("--spec").arg(fixture.root.join("missing.yaml"));
        }
        let output = command.output().unwrap();
        assert_eq!(output.status.code(), Some(1), "{mutation}");
        assert!(!fixture.root.join("report.html").exists());
    }
}
