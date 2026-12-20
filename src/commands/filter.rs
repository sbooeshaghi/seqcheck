use crate::commands::records::FastqWriter;
use crate::record_output::RecordOutput;
use crate::recovery::paired::{PairedDesign, PairedPolicy, PairedRecoveryMode};
use crate::recovery::{RecoveryDesign, RecoveryPolicy, RecoveryType};
use crate::scan::{scan_read_tuples, FastqRecord};
use anyhow::{ensure, Result};
use clap::Args;
use ring::digest::{Context, SHA256};
use serde_json::json;
use std::collections::{BTreeMap, BTreeSet};
use std::io::Read;
use std::path::PathBuf;

#[derive(Debug, Args)]
pub struct FilterArgs {
    #[arg(
        short = 's',
        long,
        visible_alias = "yaml",
        help = "Path or URL to seqspec"
    )]
    pub spec: String,
    #[arg(short = 'm', long, help = "Modality to filter")]
    pub modality: String,
    #[arg(
        short = 't',
        long = "types",
        value_enum,
        value_delimiter = ',',
        default_value = "perfect",
        help = "Corrections on nonmatching reads, comma-separated or repeated; perfect requires canonical A/C/G/T and nominal design agreement, without correction"
    )]
    pub types: Vec<RecoveryType>,
    #[arg(long, default_value_t = 1, value_parser = clap::value_parser!(u8).range(0..=2),
        help = "Maximum substitutions per fixed/onlist region; require exactly one identity in the entire radius")]
    pub max_substitutions: u8,
    #[arg(long, default_value_t = 12, value_parser = clap::value_parser!(u16).range(1..=1024),
        help = "Maximum extra leading bases for prefix-insertion; never fills clipped bases")]
    pub max_prefix: u16,
    #[arg(
        long,
        help = "New or empty directory for FASTQs, decisions.jsonl, summary.json, and complete.json"
    )]
    pub output_dir: PathBuf,
    #[arg(
        long,
        visible_alias = "not-matching",
        help = "Write original rejected tuples under output-dir/rejected, including matching mates withheld by tuple filtering"
    )]
    pub write_rejected: bool,
    #[arg(
        long,
        help = "Allow missing mates for diagnostic subset filtering; outputs are NOT complete declared tuples"
    )]
    pub allow_incomplete_tuple: bool,
    #[arg(
        long,
        value_enum,
        conflicts_with = "allow_incomplete_tuple",
        help = "Optional mate-supported read-through trimming and N repair; trimmed reads are not nominal-length reconstructions"
    )]
    pub paired_recovery: Option<PairedRecoveryMode>,
    #[arg(long, default_value_t = 1, value_parser = clap::value_parser!(u32).range(1..),
        requires = "paired_recovery", help = "Minimum retained insert length for a supported read-through pair; shorter pairs are rejected")]
    pub paired_min_length: u32,
    #[arg(long, default_value_t = 20, value_parser = clap::value_parser!(u8).range(0..=93),
        requires = "paired_recovery", help = "Minimum observed donor Phred for replacing a mate N")]
    pub paired_min_phred: u8,
    #[arg(
        short = 'n',
        long = "n-reads",
        default_value_t = 0,
        help = "Maximum record tuples per declared file tuple (default 0 streams all); a positive limit processes only a prefix"
    )]
    pub n_reads: usize,
    #[arg(long, env = "SEQCHECK_AUTH_PROFILE")]
    pub auth_profile: Option<String>,
    #[arg(
        required = true,
        value_name = "FASTQ",
        help = "FASTQs mapped to declared files; file-list positions define tuples, seqspec read order defines output order, and every mate must be eligible"
    )]
    pub fastqs: Vec<String>,
}

pub fn run(args: &FilterArgs) -> Result<()> {
    let mut loaded = crate::context::load_resolved_inputs(
        &args.spec,
        &args.modality,
        &args.fastqs,
        args.n_reads,
        args.auth_profile.as_deref(),
    )?;
    let tuples = prepare_tuples(&mut loaded, &args.modality, args.allow_incomplete_tuple)?;
    let designs = loaded
        .inputs
        .iter()
        .map(RecoveryDesign::new)
        .collect::<Result<Vec<_>>>()?;
    let policy = RecoveryPolicy {
        types: args.types.iter().copied().collect::<BTreeSet<_>>(),
        max_substitutions: args.max_substitutions as usize,
        max_prefix: args.max_prefix as usize,
    };
    let paired_policy = args.paired_recovery.map(|mode| PairedPolicy {
        mode,
        minimum_retained_length: args.paired_min_length as usize,
        minimum_donor_phred: args.paired_min_phred,
    });
    let mut catalog = None;
    let paired_designs = tuples
        .iter()
        .map(|tuple| {
            paired_policy
                .as_ref()
                .map(|policy| {
                    PairedDesign::with_catalog(
                        &loaded,
                        &args.modality,
                        &tuple.input_indices,
                        &designs,
                        policy.clone(),
                        &mut catalog,
                    )
                })
                .transpose()
        })
        .collect::<Result<Vec<_>>>()?;
    ensure!(
        !policy.types.is_empty(),
        "at least one filter type is required"
    );
    if tuples.iter().any(|t| !t.missing_read_ids.is_empty()) {
        eprintln!(
            "warning: --allow-incomplete-tuple filters a diagnostic subset, not complete declared tuples"
        );
    }
    let dir = &args.output_dir;
    ensure!(
        !dir.exists() || std::fs::read_dir(dir)?.next().is_none(),
        "filter requires a new or empty output directory"
    );
    std::fs::create_dir_all(dir)?;
    let paths = loaded
        .inputs
        .iter()
        .enumerate()
        .map(|(i, input)| {
            let basename = crate::context::input_source_basename(&input.input_source)?;
            ensure!(
                std::path::Path::new(&basename)
                    .file_name()
                    .and_then(|n| n.to_str())
                    == Some(basename.as_str()),
                "invalid FASTQ basename"
            );
            let parent = dir.join(format!("{:02}", i + 1));
            std::fs::create_dir(&parent)?;
            Ok(parent.join(basename))
        })
        .collect::<Result<Vec<_>>>()?;
    let rejected_paths = if args.write_rejected {
        paths
            .iter()
            .map(|path| {
                let destination = dir.join("rejected").join(path.strip_prefix(dir)?);
                std::fs::create_dir_all(destination.parent().expect("output parent"))?;
                Ok(destination)
            })
            .collect::<Result<Vec<_>>>()?
    } else {
        Vec::new()
    };
    let decisions_path = dir.join("decisions.jsonl");
    let summary_path = dir.join("summary.json");
    let completion_path = dir.join("complete.json");
    let mut decisions = RecordOutput::new(Some(&decisions_path))?;
    let mut summary_output = RecordOutput::new(Some(&summary_path))?;
    let mut completion = RecordOutput::new(Some(&completion_path))?;
    let mut outputs = paths
        .iter()
        .map(|p| RecordOutput::new(Some(p)))
        .collect::<Result<Vec<_>>>()?;
    let mut rejected_outputs = rejected_paths
        .iter()
        .map(|p| RecordOutput::new(Some(p)))
        .collect::<Result<Vec<_>>>()?;
    let mut writers = outputs
        .iter_mut()
        .zip(&paths)
        .map(|(out, path)| fastq_writer(out, path))
        .collect::<Vec<_>>();
    let mut rejected_writers = rejected_outputs
        .iter_mut()
        .zip(&rejected_paths)
        .map(|(out, path)| fastq_writer(out, path))
        .collect::<Vec<_>>();
    let mut eligible = vec![0usize; designs.len()];
    let mut types = vec![BTreeMap::<RecoveryType, usize>::new(); designs.len()];
    let mut rejections = vec![BTreeMap::new(); designs.len()];
    let mut written = 0usize;
    let mut changed = vec![0usize; designs.len()];
    let mut inspected_by_input = vec![0usize; designs.len()];
    let mut inspected = 0usize;
    let mut tuple_counts = Vec::new();
    let mut paired_counts = BTreeMap::<String, usize>::new();
    for (tuple, paired_design) in tuples.iter().zip(&paired_designs) {
        let before_written = written;
        let inputs = tuple
            .input_indices
            .iter()
            .map(|i| loaded.inputs[*i].clone())
            .collect::<Vec<_>>();
        let tuple_inspected = scan_read_tuples(&inputs, args.n_reads, |records| {
            let mut results = records
                .iter()
                .zip(&tuple.input_indices)
                .map(|(record, i)| designs[*i].recover(record.sequence, record.quality, &policy))
                .collect::<Result<Vec<_>>>()?;
            let paired_evidence = paired_design
                .as_ref()
                .map(|design| design.apply(records, &mut results))
                .transpose()?;
            if let Some(evidence) = &paired_evidence {
                *paired_counts
                    .entry(format!("{}:{}", evidence.status, evidence.reason))
                    .or_default() += 1;
            }
            let keep = results.iter().all(|r| r.reconstruction.is_some());
            let mut evidence = Vec::new();
            for (&i, (record, result)) in
                tuple.input_indices.iter().zip(records.iter().zip(&results))
            {
                inspected_by_input[i] += 1;
                let mut row = json!({
                    "read_id": loaded.inputs[i].read.read_id,
                    "file_id": loaded.inputs[i].file_id(),
                    "output_index": i+1,
                    "record_index": record.index,
                    "header": record.header,
                    "input_sequence_sha256": sha256(record.sequence.as_bytes()),
                    "input_quality_sha256": sha256(record.quality.as_bytes()),
                    "rejection": result.rejection,
                    "eligible": result.reconstruction.is_some(),
                });
                if let Some(r) = &result.reconstruction {
                    eligible[i] += 1;
                    for kind in &r.types {
                        *types[i].entry(*kind).or_default() += 1;
                    }
                    row["types"] = json!(r.types);
                    if r.types.contains(&RecoveryType::FixedMissing) {
                        row["inference_source"] =
                            json!("declared_fixed_sequence_not_observed_base_call");
                    }
                    row["explanations"] = json!(r.explanations);
                    row["output_sequence_sha256"] = json!(sha256(r.sequence.as_bytes()));
                    row["output_quality_sha256"] = json!(sha256(r.quality.as_bytes()));
                    let modified = r.sequence != record.sequence || r.quality != record.quality;
                    row["modified"] = json!(modified);
                    if modified {
                        row["original_sequence"] = json!(record.sequence);
                        row["original_quality"] = json!(record.quality);
                    }
                    if keep {
                        changed[i] += usize::from(modified);
                        writers[i].write_record(&FastqRecord {
                            sequence: &r.sequence,
                            quality: &r.quality,
                            ..*record
                        })?;
                    }
                } else if let Some(reason) = result.rejection {
                    *rejections[i].entry(reason).or_insert(0usize) += 1;
                }
                evidence.push(row);
                if !keep && args.write_rejected {
                    rejected_writers[i].write_record(record)?;
                }
            }
            written += usize::from(keep);
            let mut decision = json!({
                "schema_version": "0.2.0", "record_index": records[0].index,
                "file_tuple_index": tuple.file_tuple_index,
                "complete_declared_tuple": tuple.missing_read_ids.is_empty(),
                "written": keep, "written_rejected": !keep && args.write_rejected,
                "reads": evidence,
            });
            if let Some(evidence) = paired_evidence {
                decision["paired_recovery"] = json!(evidence);
            }
            serde_json::to_writer(&mut decisions.writer, &decision)?;
            writeln!(decisions.writer)?;
            Ok(())
        })?;
        inspected += tuple_inspected;
        tuple_counts.push(json!({
            "file_tuple_index": tuple.file_tuple_index,
            "complete_declared_tuple": tuple.missing_read_ids.is_empty(),
            "missing_read_ids": tuple.missing_read_ids,
            "output_indices": tuple.input_indices.iter().map(|i| i+1).collect::<Vec<_>>(),
            "inspected_tuples": tuple_inspected,
            "written_tuples": written-before_written,
            "rejected_tuples": tuple_inspected-(written-before_written),
        }));
    }
    for writer in &mut writers {
        writer.finish()?;
    }
    for writer in &mut rejected_writers {
        writer.finish()?;
    }
    drop(writers);
    drop(rejected_writers);
    let mut summary = json!({
        "schema_version": "0.2.0", "seqcheck_version": env!("CARGO_PKG_VERSION"),
        "command": "filter", "spec": loaded.spec_source, "modality": args.modality,
        "normalized_spec_sha256": sha256(&serde_json::to_vec(&loaded.spec)?),
        "projected_design_sha256": designs.iter().map(RecoveryDesign::fingerprint).collect::<Vec<_>>(),
        "policy": policy, "input_check": loaded.input_check,
        "exact_match_policy": "keep_unchanged_before_correction",
        "require_canonical": true,
        "tuple_policy": "file-list position across reads with files in the selected modality; outputs in sequence_spec read order",
        "allow_incomplete_tuple": args.allow_incomplete_tuple,
        "complete_declared_tuples": tuples.iter().all(|t| t.missing_read_ids.is_empty()),
        "file_tuples": tuple_counts,
        "inspected_reads_by_input": inspected_by_input,
        "output_mapping": loaded.inputs.iter().enumerate().map(|(i,input)| json!({
            "output_index": i+1, "read_id": input.read.read_id, "file_id": input.file_id(),
            "input": input.input_source, "accepted": paths[i], "rejected": rejected_paths.get(i),
        })).collect::<Vec<_>>(),
        "scope": if args.n_reads == 0 { "all_supplied_tuples" } else { "prefix_of_supplied_tuples" },
        "requested_tuples": args.n_reads, "inspected_tuples": inspected,
        "written_tuples": written, "rejected_tuples": inspected-written,
        "write_rejected": args.write_rejected,
        "written_rejected_tuples": if args.write_rejected { inspected-written } else { 0 },
        "eligible_reads_by_input": eligible, "written_modified_reads_by_input": changed,
        "eligible_types_by_input": types, "rejections_by_input": rejections,
        "outputs": paths, "rejected_outputs": rejected_paths,
        "rejected_output_policy": "Original records, including unmodified eligible mates of rejected tuples; not necessarily nominal mismatches",
        "quality_policy": "Q0 for changed/restored bases; minimum mapped quality across equivalent histories",
        "interpretation": "Exact matches pass unchanged; only nonmatches undergo bounded correction, rejecting competing sequences. Not proof of original molecule identity. Correction type counts may overlap. No correction of unknown sequence or joint overlap inference.",
    });
    if let Some(policy) = paired_policy {
        summary["paired_recovery_policy"] = json!(policy);
        summary["paired_recovery_counts"] = json!(paired_counts);
        summary["exact_match_policy"] = json!("single-read exact matches unchanged except explicitly enabled paired read-through trimming");
        summary["quality_policy"] = json!("Single-read corrections: Q0 for changed/restored bases. Paired N repair: copy observed donor quality; all retained unchanged bases keep original quality.");
        summary["interpretation"] = json!("Paired recovery uses original mates only, two unique exact long anchors and two shared onlist identities. No canonical conflicts, inferred bases, or shifted technical reads are repaired. Supported read-through inserts may be shorter than the unchanged spec; not nominal-length reconstruction or proof of mapping usefulness. Unestablished paired evidence falls back to ordinary filtering. A supported insert below paired-min-length rejects the tuple.");
    }
    if policy.types.contains(&RecoveryType::FixedMissing) {
        summary["fixed_missing_policy"] = json!({
            "source": "declared_fixed_sequence_not_observed_base_call",
            "scope": "N calls in full fixed regions at nominal coordinates; all other bases exact; no composition with substitutions or structural edits",
            "support": "Contiguous full, unmasked fixed/onlist neighbors on each sequenced side; at least 8 bases per side and 16 total; each block has one exact position and orientation in the original read. A read boundary may replace one side.",
            "joint_observed_support": "Alternatively, at least two full fixed regions each supply an observed canonical run of at least 12 bases in one contiguous full constrained block. All such runs must have one joint position/orientation at declared spacing in the original read. Missing positions outside their span require extension to a read boundary through that block; never bridge random/partial regions.",
            "support_policy_version": 2,
            "quality": "Q0 at inferred bases; original sequence case and qualities elsewhere",
            "unknown_identity": "Never fills onlist or random region bases"
        });
    }
    serde_json::to_writer_pretty(&mut summary_output.writer, &summary)?;
    writeln!(summary_output.writer)?;
    for output in outputs {
        output.finish()?;
    }
    for output in rejected_outputs {
        output.finish()?;
    }
    decisions.finish()?;
    summary_output.finish()?;
    let artifacts = paths
        .iter()
        .chain(&rejected_paths)
        .chain([&decisions_path, &summary_path])
        .map(|path| Ok(json!({ "path": path.strip_prefix(dir)?, "sha256": file_sha256(path)? })))
        .collect::<Result<Vec<_>>>()?;
    serde_json::to_writer_pretty(
        &mut completion.writer,
        &json!({
            "schema_version": "0.2.0", "status": "complete", "artifacts": artifacts,
        }),
    )?;
    writeln!(completion.writer)?;
    completion.finish()?;
    eprintln!(
        "filter: wrote {written}/{inspected} supplied tuples; see {}",
        summary_path.display()
    );
    Ok(())
}

struct FilterTuple {
    file_tuple_index: usize,
    input_indices: Vec<usize>,
    missing_read_ids: Vec<String>,
}

fn prepare_tuples(
    loaded: &mut crate::context::LoadedInputs,
    modality: &str,
    allow_incomplete: bool,
) -> Result<Vec<FilterTuple>> {
    let reads = loaded
        .spec
        .get_seqspec(modality)
        .into_iter()
        .filter(|r| !r.files.is_empty())
        .collect::<Vec<_>>();
    ensure!(
        !reads.is_empty(),
        "filter requires declared read/file associations"
    );
    let file_count = reads[0].files.len();
    ensure!(
        reads.iter().all(|r| r.files.len() == file_count),
        "read file lists have unequal lengths; filter cannot infer complete ordered file tuples"
    );
    let mut ordered = Vec::new();
    for input in &loaded.inputs {
        let file_index = crate::tuples::file_ordinal(input).ok_or_else(|| anyhow::anyhow!(
            "filter requires a declared file match for '{}'; use its file_id or filename, not a read-only alias", input.input_source))?;
        let read_index = reads
            .iter()
            .position(|r| r.read_id == input.read.read_id)
            .ok_or_else(|| anyhow::anyhow!("read has no declared files"))?;
        ordered.push((file_index, read_index, input.clone()));
    }
    ordered.sort_by_key(|(file_index, read_index, _)| (*file_index, *read_index));
    let mut grouped = BTreeMap::<usize, Vec<usize>>::new();
    for (i, (file_index, _, _)) in ordered.iter().enumerate() {
        grouped.entry(*file_index).or_default().push(i);
    }
    let mut tuples = Vec::new();
    for (file_index, indices) in grouped {
        let missing = reads
            .iter()
            .filter(|r| {
                !indices
                    .iter()
                    .any(|i| ordered[*i].2.read.read_id == r.read_id)
            })
            .map(|r| r.read_id.clone())
            .collect::<Vec<_>>();
        ensure!(missing.is_empty() || allow_incomplete,
            "incomplete declared file tuple {}: missing reads {}; supply their files or use --allow-incomplete-tuple for diagnostic subset filtering", file_index+1, missing.join(", "));
        tuples.push(FilterTuple {
            file_tuple_index: file_index + 1,
            input_indices: indices,
            missing_read_ids: missing,
        });
    }
    loaded.inputs = ordered.into_iter().map(|(_, _, input)| input).collect();
    Ok(tuples)
}

fn fastq_writer<'a>(output: &'a mut RecordOutput, path: &std::path::Path) -> FastqWriter<'a> {
    if path
        .extension()
        .is_some_and(|s| s.eq_ignore_ascii_case("gz"))
    {
        FastqWriter::Gzip(flate2::write::GzEncoder::new(
            output.writer.as_mut(),
            flate2::Compression::default(),
        ))
    } else {
        FastqWriter::Plain(output.writer.as_mut())
    }
}

fn sha256(bytes: &[u8]) -> String {
    ring::digest::digest(&SHA256, bytes)
        .as_ref()
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

fn file_sha256(path: &std::path::Path) -> Result<String> {
    let mut file = std::fs::File::open(path)?;
    let mut digest = Context::new(&SHA256);
    let mut buffer = [0; 65536];
    loop {
        let count = file.read(&mut buffer)?;
        if count == 0 {
            break;
        }
        digest.update(&buffer[..count]);
    }
    Ok(digest
        .finish()
        .as_ref()
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect())
}
