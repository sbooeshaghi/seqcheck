use crate::inference::{infer, resources::Knowledge, Candidate};
use crate::record_output::RecordOutput;
use anyhow::{ensure, Context, Result};
use clap::Args;
use rand::{seq::SliceRandom, SeedableRng};
use rand_pcg::Pcg64;
use serde_json::{json, Value};
use std::collections::{BTreeMap, HashSet};
use std::io::Write;
use std::path::{Path, PathBuf};

#[derive(Debug, Args)]
pub struct InferArgs {
    #[arg(
        short,
        long,
        help = "Output candidate seqspec YAML; existing files are never replaced"
    )]
    pub output: PathBuf,
    #[arg(short, long, value_parser = ["rna", "dna", "atac", "tag", "protein", "crispr"], help = "Caller-supplied modality, not inferred from sequences")]
    pub modality: String,
    #[arg(
        long,
        help = "Versioned JSON sequence catalog and optional template priors"
    )]
    pub catalog: Option<PathBuf>,
    #[arg(short='n', long, default_value_t=4000, value_parser=clap::value_parser!(u32).range(40..), help="Bounded prefix per FASTQ; half discovery, quarter confirmation, quarter withheld")]
    pub n_reads: u32,
    #[arg(
        long,
        default_value_t = 17,
        help = "Seed for the versioned PCG64 read partition"
    )]
    pub seed: u64,
    #[arg(
        long,
        help = "Evidence JSON (default: output with .evidence.json extension)"
    )]
    pub evidence: Option<PathBuf>,
    #[arg(
        required = true,
        value_name = "FASTQ",
        help = "Local FASTQs; each read structure is inferred independently"
    )]
    pub fastqs: Vec<PathBuf>,
}

fn file_descriptor(path: &Path, bytes: &[u8]) -> Result<Value> {
    let name = path
        .file_name()
        .context("output has no filename")?
        .to_str()
        .context("non-UTF8 filename")?;
    Ok(json!({
        "file_id": name,
        "filename": name,
        "filetype": "txt",
        "filesize": bytes.len(),
        "url": Path::new(path.parent().and_then(Path::file_name).context("onlist directory has no name")?).join(name),
        "urltype": "local",
        "md5": format!("{:x}",md5::compute(bytes))
    }))
}
fn onlist(region: &crate::inference::Region, knowledge: &Knowledge, dir: &Path) -> Result<Value> {
    let catalog = knowledge
        .catalogs
        .iter()
        .find(|c| Some(&c.sha256) == region.catalog_sha256.as_ref())
        .context("missing inferred catalog")?;
    let reverse = region.orientation.as_deref() == Some("reverse_complement");
    let mut codes: Vec<_> = catalog.codes.iter().copied().collect();
    codes.sort_unstable();
    let mut bytes = Vec::new();
    for mut code in codes {
        let mut word = vec![b'A'; catalog.width];
        for b in word.iter_mut().rev() {
            *b = b"ACGT"[(code & 3) as usize];
            code >>= 2;
        }
        if reverse {
            word.reverse();
            for b in &mut word {
                *b = match *b {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    _ => b'A',
                };
            }
        }
        bytes.extend(word);
        bytes.push(b'\n');
    }
    std::fs::create_dir_all(dir)?;
    let path = dir.join(format!(
        "{}-{}.txt",
        catalog.sha256,
        if reverse { "rc" } else { "forward" }
    ));
    if path.exists() {
        ensure!(
            std::fs::read(&path)? == bytes,
            "existing exported onlist differs from catalog"
        );
    } else {
        let mut output = RecordOutput::new(Some(&path))?;
        output.writer.write_all(&bytes)?;
        output.finish()?;
    }
    file_descriptor(&path, &bytes)
}

pub fn run(args: &InferArgs) -> Result<()> {
    let evidence_path = args
        .evidence
        .clone()
        .unwrap_or_else(|| args.output.with_extension("evidence.json"));
    ensure!(
        evidence_path != args.output,
        "spec and evidence need different output paths"
    );
    crate::record_output::ensure_distinct(&[args.output.as_path(), evidence_path.as_path()])?;
    let mut spec_output = RecordOutput::new(Some(&args.output))?;
    let mut evidence_output = RecordOutput::new(Some(&evidence_path))?;
    let knowledge = args
        .catalog
        .as_ref()
        .map(|p| Knowledge::load(p))
        .transpose()?
        .unwrap_or_default();
    if args.catalog.is_none() {
        eprintln!("warning: no sequence catalog supplied; inference uses conservation only, not barcode-list anchors or templates");
    }
    let mut ids = HashSet::new();
    let mut children = Vec::new();
    let mut read_specs = Vec::new();
    let mut evidence = Vec::new();
    let asset_dir = args.output.with_extension("onlists");
    for (input_index, path) in args.fastqs.iter().enumerate() {
        let id = path
            .file_name()
            .and_then(|n| n.to_str())
            .context("FASTQ requires a UTF-8 filename")?;
        ensure!(ids.insert(id.to_owned()), "FASTQ basenames must be unique");
        let reads = crate::scan::read_sequence_prefix(path, args.n_reads as usize)?;
        ensure!(
            reads.len() >= 40,
            "inference needs at least 40 reads per FASTQ"
        );
        let mut length_counts = std::collections::BTreeMap::<usize, usize>::new();
        for read in &reads {
            *length_counts.entry(read.len()).or_default() += 1;
        }
        let mut prefix_digest = ring::digest::Context::new(&ring::digest::SHA256);
        for read in &reads {
            prefix_digest.update(&(read.len() as u64).to_le_bytes());
            prefix_digest.update(read);
        }
        let prefix_sha256: String = prefix_digest
            .finish()
            .as_ref()
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect();
        let mut order: Vec<_> = (0..reads.len()).collect();
        order.shuffle(&mut Pcg64::seed_from_u64(args.seed));
        let n = order.len();
        let (half, three_quarters) = (n / 2, 3 * n / 4);
        let discovery: Vec<_> = order[..half].iter().map(|i| reads[*i].clone()).collect();
        let confirmation: Vec<_> = order[half..three_quarters]
            .iter()
            .map(|i| reads[*i].clone())
            .collect();
        let candidate = infer(&discovery, &confirmation, &knowledge)?;
        let heldout = heldout_counts(
            &candidate,
            &order[three_quarters..]
                .iter()
                .map(|i| reads[*i].as_slice())
                .collect::<Vec<_>>(),
            &knowledge,
        );
        let prefix = format!("read_{}", input_index + 1);
        let origin = format!("{prefix}_origin");
        children.push(json!({
            "region_id": origin,
            "name": "Synthetic read origin, not an inferred primer",
            "region_type": ["RGN:technical:primer"],
            "sequence_type": "fixed",
            "sequence": "",
            "min_len": 0,
            "max_len": 0,
            "onlist": null,
            "regions": []
        }));
        for (i, r) in candidate.regions.iter().enumerate() {
            let width = r.end - r.start;
            let (kind, sequence, list) = match r.class.as_str() {
                "catalog" => (
                    "onlist",
                    "N".repeat(width),
                    onlist(r, &knowledge, &asset_dir)?,
                ),
                "conserved" => (
                    "fixed",
                    r.consensus.clone().context("missing fixed consensus")?,
                    Value::Null,
                ),
                _ => ("random", "X".repeat(width), Value::Null),
            };
            children.push(json!({
                "region_id": format!("{prefix}_region_{}",i+1),
                "name": format!("Candidate {} region",r.class),
                "region_type": ["RGN:unknown:unclassified"],
                "sequence_type": kind,
                "sequence": sequence,
                "min_len": width,
                "max_len": width,
                "onlist": list,
                "regions": []
            }));
        }
        read_specs.push(json!({
            "read_id": id,
            "name": "Candidate observed read",
            "modality": args.modality,
            "primer_id": origin,
            "min_len": candidate.observed_extent,
            "max_len": candidate.observed_extent,
            "strand": "pos",
            "files": []
        }));
        evidence.push(json!({
            "input": std::fs::canonicalize(path)?,
            "read_id": id,
            "prefix_records": reads.len(),
            "observed_length_counts": length_counts.iter().map(|(length, count)| json!({"length": length, "count": count})).collect::<Vec<_>>(),
            "read_length_assumption": "Fixed nominal length from the lower median of discovery reads; shorter reads may be truncated and length variation is not inferred as variable molecule structure.",
            "prefix_sequence_sha256": prefix_sha256,
            "discovery_record_indices": order[..half].iter().map(|i|i+1).collect::<Vec<_>>(),
            "confirmation_record_indices": order[half..three_quarters].iter().map(|i|i+1).collect::<Vec<_>>(),
            "withheld_record_indices": order[three_quarters..].iter().map(|i|i+1).collect::<Vec<_>>(),
            "candidate": candidate,
            "withheld_counts": heldout
        }));
    }
    let length: usize = children
        .iter()
        .map(|r| r["min_len"].as_u64().unwrap() as usize)
        .sum();
    let sequence: String = children
        .iter()
        .map(|r| r["sequence"].as_str().unwrap())
        .collect();
    let spec = json!({
        "seqspec_version": "0.5.0",
        "assay_id": "candidate-observed-reads",
        "name": "Candidate observed read structures",
        "doi": "",
        "date": crate::timestamp::seqspec_date(),
        "description": "Provisional read-coordinate hypotheses, not a complete physical molecule. Read intervals are concatenated only to encode independent projections. Synthetic origins and positive strands do not infer primers, relative orientation, unsequenced regions, or biological roles. Unresolved intervals use unconstrained random placeholders; template-added boundaries are priors. Some candidates may describe only the nonhomopolymer component. See the evidence JSON. FASTQ file descriptors are omitted to avoid claiming uncomputed full-file checksums; read IDs match input basenames.",
        "modalities": [args.modality],
        "lib_struct": "",
        "sequence_protocol": "Unknown",
        "sequence_kit": "Unknown",
        "library_protocol": "Unknown",
        "library_kit": "Unknown",
        "sequence_spec": read_specs,
        "library_spec": [{"region_id": args.modality,"name": "Independent observed intervals, not a physical molecule","region_type": ["RGN:unknown:unclassified"],"sequence_type": "joined","sequence": sequence,"min_len": length,"max_len": length,"onlist": null,"regions": children}]
    });
    let assay = seqspec::utils::load_spec_bytes(&serde_json::to_vec(&spec)?)?;
    let errors = seqspec::seqspec_check::seqspec_check_without_external(&assay);
    ensure!(
        !errors.iter().any(|e| e.severity == "error"),
        "candidate failed seqspec validation: {:?}",
        errors
    );
    serde_yaml::to_writer(&mut spec_output.writer, &spec)?;
    serde_json::to_writer_pretty(
        &mut evidence_output.writer,
        &json!({
            "schema_version": "0.1.0",
            "seqcheck_version": env!("CARGO_PKG_VERSION"),
            "model": "supported_anchors_v1",
            "sampling": "prefix_then_pcg64_shuffle_v1",
            "seed": args.seed,
            "catalog_sha256": knowledge.manifest_sha256,
            "coordinate_system": "FASTQ orientation; zero-based half-open",
            "reads": evidence
        }),
    )?;
    // The spec is published last: its presence means referenced evidence and lists exist.
    evidence_output.finish()?;
    spec_output.finish()
}
fn heldout_counts(candidate: &Candidate, reads: &[&[u8]], knowledge: &Knowledge) -> Vec<Value> {
    candidate
        .regions
        .iter()
        .map(|r| {
            let counts: BTreeMap<_, _> = if r.class == "conserved" {
                let word = r.consensus.as_ref().unwrap().as_bytes();
                BTreeMap::from([
                    (
                        "exact_matches",
                        reads
                            .iter()
                            .filter(|s| s.get(r.start..r.end) == Some(word))
                            .count(),
                    ),
                    (
                        "compatible_matches",
                        reads
                            .iter()
                            .filter(|s| crate::inference::fixed_match(s, r.start, word))
                            .count(),
                    ),
                ])
            } else if r.class == "catalog" {
                let c = knowledge
                    .catalogs
                    .iter()
                    .find(|c| Some(&c.sha256) == r.catalog_sha256.as_ref())
                    .unwrap();
                BTreeMap::from([(
                    "exact_matches",
                    reads
                        .iter()
                        .filter(|s| {
                            crate::inference::catalog_match(
                                s,
                                r.start,
                                c,
                                r.orientation.as_deref() == Some("reverse_complement"),
                            )
                            .is_some()
                        })
                        .count(),
                )])
            } else {
                BTreeMap::new()
            };
            json!({
                "start": r.start,
                "end": r.end,
                "class": r.class,
                "records": reads.len(),
                "covered_records": reads.iter().filter(|s|s.len()>=r.end).count(),
                "sequence_counts": counts
            })
        })
        .collect()
}
