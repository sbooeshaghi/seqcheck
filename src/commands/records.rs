use crate::commands::quality::QualityPolicyArgs;
use crate::context::LoadedInputs;
use crate::measure::{tuple_agreement, Agreement, Finding, ReadEvaluator, ReadObservation};
use crate::record_output::RecordOutput;
use crate::scan::{scan_read_tuples, FastqRecord};
use crate::ReadInputArgs;
use anyhow::{bail, Result};
use clap::Args;
use std::path::PathBuf;

enum FastqWriter<'a> {
    Plain(&'a mut dyn std::io::Write),
    Gzip(flate2::write::GzEncoder<&'a mut dyn std::io::Write>),
}

impl FastqWriter<'_> {
    fn write_record(&mut self, record: &FastqRecord<'_>) -> Result<()> {
        let writer: &mut dyn std::io::Write = match self {
            Self::Plain(writer) => writer,
            Self::Gzip(writer) => writer,
        };
        writeln!(
            writer,
            "@{}\n{}\n+\n{}",
            record.header, record.sequence, record.quality
        )?;
        Ok(())
    }

    fn finish(&mut self) -> Result<()> {
        if let Self::Gzip(writer) = self {
            writer.try_finish()?;
        }
        Ok(())
    }
}

#[derive(Debug, Args)]
pub struct RecordArgs {
    #[arg(long, value_parser = crate::structure::parse_structure_id,
        conflicts_with_all = ["region_id", "finding", "pattern", "agreement"],
        help = "Select a read-structure ID from check/inspect; keep supplied tuples when any read matches (repeat for alternatives)")]
    pub structure_pattern: Vec<String>,
    #[arg(
        long,
        value_enum,
        conflicts_with = "finding",
        help = "Select an exact fixed-anchor observation; patterns may overlap and do not identify a cause or establish recovery"
    )]
    pub pattern: Vec<crate::patterns::PatternKind>,
    #[arg(
        long,
        help = "Write selection counts and sampling provenance as JSON, including empty selections"
    )]
    pub summary: Option<PathBuf>,
    #[command(flatten)]
    pub input: ReadInputArgs,
    #[arg(short = 'r', long, help = "Restrict findings to this region ID")]
    pub region_id: Option<String>,
    #[arg(
        long,
        value_enum,
        help = "Select a finding; repeated values are alternatives within the selected region"
    )]
    pub finding: Vec<Finding>,
    #[arg(long, value_enum, conflicts_with_all = ["region_id", "finding", "pattern"], help = "Select supplied-tuple agreement (match requires every supplied read to match)")]
    pub agreement: Option<Agreement>,
    #[arg(
        long,
        help = "Require A/C/G/T-only reads for joint agreement; no quality or UMI uniqueness requirement"
    )]
    pub require_canonical: bool,
    #[arg(
        long,
        help = "Inspect/select each FASTQ independently instead of retaining supplied read tuples"
    )]
    pub independent: bool,
    #[command(flatten)]
    pub quality: QualityPolicyArgs,
}

#[derive(Debug, Args)]
pub struct InspectArgs {
    #[command(flatten)]
    pub records: RecordArgs,
    #[arg(
        short,
        long,
        help = "JSONL output (default: stdout); one object per selected supplied tuple"
    )]
    pub output: Option<PathBuf>,
}

#[derive(Debug, Args)]
pub struct ExtractArgs {
    #[command(flatten)]
    pub records: RecordArgs,
    #[arg(
        short,
        long,
        conflicts_with = "output_dir",
        help = "FASTQ output for one input (default: stdout); existing files are never replaced"
    )]
    pub output: Option<PathBuf>,
    #[arg(
        long,
        conflicts_with = "output",
        help = "Directory for separate FASTQ outputs; required with multiple inputs"
    )]
    pub output_dir: Option<PathBuf>,
}

impl RecordArgs {
    fn selected(&self, observation: &ReadObservation) -> bool {
        if !self.structure_pattern.is_empty() {
            return self
                .structure_pattern
                .contains(&observation.structure_pattern_id);
        }
        if !self.pattern.is_empty() {
            return observation.patterns.iter().any(|p| {
                self.pattern.contains(&p.kind)
                    && self
                        .region_id
                        .as_ref()
                        .is_none_or(|id| p.anchors.iter().any(|a| &a.region_id == id))
            });
        }
        let regions = observation
            .regions
            .iter()
            .filter(|r| self.region_id.as_ref().is_none_or(|id| id == &r.region_id));
        if self.finding.is_empty() {
            return self.region_id.is_none()
                || regions.count() > 0
                || self
                    .region_id
                    .as_ref()
                    .is_some_and(|id| observation.unresolved_regions.contains(id));
        }
        (self.region_id.is_none()
            && observation
                .findings
                .iter()
                .any(|f| self.finding.contains(f)))
            || regions
                .into_iter()
                .any(|r| r.findings.iter().any(|f| self.finding.contains(f)))
            || (self.finding.contains(&Finding::GeometryUnresolved)
                && self
                    .region_id
                    .as_ref()
                    .is_some_and(|id| observation.unresolved_regions.contains(id)))
    }
}

struct PreparedRecords {
    loaded: LoadedInputs,
    evaluators: Vec<ReadEvaluator>,
}

impl PreparedRecords {
    fn new(args: &RecordArgs) -> Result<Self> {
        let input = &args.input;
        let loaded = input.resolve()?;
        if let Some(id) = &args.region_id {
            if !loaded.inputs.iter().any(|i| {
                i.coordinates.iter().any(|r| &r.region.region_id == id)
                    || i.indeterminate_regions.iter().any(|r| &r.region_id == id)
            }) {
                bail!("region '{id}' is not projected onto any supplied read");
            }
        }
        let evaluators = loaded
            .inputs
            .iter()
            .map(|i| {
                ReadEvaluator::new(
                    i,
                    args.require_canonical,
                    args.quality.minimum_phred,
                    args.quality.maximum_low_quality_fraction,
                )
            })
            .collect::<Result<Vec<_>>>()?;
        if !loaded.input_check.missing_expected_files.is_empty() {
            eprintln!("warning: supplied reads are a subset of the declared modality; {} expected files are missing", loaded.input_check.missing_expected_files.len());
        }
        Ok(Self { loaded, evaluators })
    }

    fn sample(&mut self, args: &RecordArgs) -> Result<()> {
        if args.input.sampling == crate::sampling::Sampling::Reservoir {
            crate::sampling::reservoir(
                &mut self.loaded,
                args.input.n_reads,
                args.input.seed,
                args.independent,
            )?;
        }
        Ok(())
    }

    fn visit<F>(&self, args: &RecordArgs, mut write: F) -> Result<serde_json::Value>
    where
        F: FnMut(&[usize], &[FastqRecord<'_>], &[ReadObservation]) -> Result<()>,
    {
        let groups = if args.independent {
            (0..self.loaded.inputs.len())
                .map(|i| vec![i])
                .collect::<Vec<_>>()
        } else {
            vec![(0..self.loaded.inputs.len()).collect()]
        };
        let mut inspected = vec![0usize; self.loaded.inputs.len()];
        let mut selected_counts = inspected.clone();
        for indices in groups {
            let inputs = indices
                .iter()
                .map(|i| self.loaded.inputs[*i].clone())
                .collect::<Vec<_>>();
            scan_read_tuples(&inputs, args.input.n_reads, |records| {
                for i in &indices {
                    inspected[*i] += 1;
                }
                let observations = indices
                    .iter()
                    .zip(records)
                    .map(|(i, r)| self.evaluators[*i].observe(*r))
                    .collect::<Vec<_>>();
                let selected = args.agreement.map_or_else(
                    || observations.iter().any(|r| args.selected(r)),
                    |state| tuple_agreement(&observations) == state,
                );
                if selected {
                    for i in &indices {
                        selected_counts[*i] += 1;
                    }
                    write(&indices, records, &observations)?;
                }
                Ok(())
            })?;
        }
        let complete = self.loaded.input_check.missing_expected_files.is_empty()
            && (!args.independent || self.loaded.inputs.len() == 1)
            && self
                .loaded
                .spec
                .get_seqspec(&args.input.modality)
                .iter()
                .all(|r| {
                    self.loaded
                        .inputs
                        .iter()
                        .any(|i| i.read.read_id == r.read_id)
                });
        Ok(serde_json::json!({
            "schema_version": "0.1.0",
            "seqcheck_version": env!("CARGO_PKG_VERSION"),
            "spec": self.loaded.spec_source,
            "modality": args.input.modality,
            "independent": args.independent,
            "complete_declared_tuple": complete,
            "sampling_method": if args.input.n_reads == 0 {
                "all"
            } else if args.input.sampling == crate::sampling::Sampling::Reservoir {
                "reservoir"
            } else {
                "prefix"
            },
            "sampling": self.loaded.input_check.sampling,
            "requested_records": args.input.n_reads,
            "selection": {
                "region_id": args.region_id,
                "finding": args.finding,
                "pattern": args.pattern,
                "structure_pattern": args.structure_pattern,
                "agreement": args.agreement,
                "require_canonical": args.require_canonical,
                "minimum_phred": args.quality.minimum_phred,
                "maximum_low_quality_fraction": args.quality.maximum_low_quality_fraction
            },
            "inputs": self.loaded.inputs.iter().enumerate().map(|(i, input)| serde_json::json!({
                "source": input.input_source,
                "read_id": input.read.read_id,
                "inspected_records": inspected[i],
                "selected_records": selected_counts[i]
            })).collect::<Vec<_>>()
        }))
    }
}

fn write_summary(output: Option<RecordOutput>, value: &serde_json::Value) -> Result<()> {
    if let Some(mut output) = output {
        serde_json::to_writer_pretty(&mut output.writer, value)?;
        output.finish()?;
    }
    Ok(())
}

pub fn inspect(args: &InspectArgs) -> Result<()> {
    let mut prepared = PreparedRecords::new(&args.records)?;
    crate::record_output::ensure_distinct(
        &args
            .output
            .iter()
            .chain(args.records.summary.iter())
            .map(PathBuf::as_path)
            .collect::<Vec<_>>(),
    )?;
    let summary_output = args
        .records
        .summary
        .as_deref()
        .map(|p| RecordOutput::new(Some(p)))
        .transpose()?;
    let mut output = RecordOutput::new(args.output.as_deref())?;
    prepared.sample(&args.records)?;
    let summary = prepared.visit(&args.records, |indices, _, observations| {
        let complete = prepared
            .loaded
            .input_check
            .missing_expected_files
            .is_empty()
            && indices.len() == prepared.loaded.inputs.len()
            && prepared
                .loaded
                .spec
                .get_seqspec(&args.records.input.modality)
                .iter()
                .all(|read| {
                    indices
                        .iter()
                        .any(|i| prepared.loaded.inputs[*i].read.read_id == read.read_id)
                });
        let value = serde_json::json!({
            "schema_version": "0.1.0",
            "seqcheck_version": env!("CARGO_PKG_VERSION"),
            "complete_declared_tuple": complete,
            "supplied_tuple_agreement": tuple_agreement(observations),
            "spec": prepared.loaded.spec_source,
            "modality": args.records.input.modality,
            "sampling": if args.records.input.n_reads == 0 {
                "all"
            } else if args.records.input.sampling == crate::sampling::Sampling::Reservoir {
                "reservoir"
            } else {
                "prefix"
            },
            "sampling_details": prepared.loaded.input_check.sampling,
            "requested_records": args.records.input.n_reads,
            "reads": observations
        });
        serde_json::to_writer(&mut output.writer, &value)?;
        writeln!(&mut output.writer)?;
        Ok(())
    })?;
    output.finish()?;
    write_summary(summary_output, &summary)
}

pub fn extract(args: &ExtractArgs) -> Result<()> {
    let mut prepared = PreparedRecords::new(&args.records)?;
    if prepared.loaded.inputs.len() > 1 && args.output_dir.is_none() {
        bail!("multiple read objects require --output-dir; FASTQs are never interleaved");
    }
    if let Some(dir) = &args.output_dir {
        if dir.exists() && std::fs::read_dir(dir)?.next().is_some() {
            bail!("extraction requires a new or empty output directory");
        }
        std::fs::create_dir_all(dir)?;
    }
    let completion_path = args.output_dir.as_ref().map(|d| d.join("complete.json"));
    crate::record_output::ensure_distinct(
        &args
            .records
            .summary
            .iter()
            .chain(completion_path.iter())
            .map(PathBuf::as_path)
            .collect::<Vec<_>>(),
    )?;
    let paths = prepared
        .loaded
        .inputs
        .iter()
        .enumerate()
        .map(|(index, input)| {
            if let Some(dir) = &args.output_dir {
                let name = crate::context::input_source_basename(&input.input_source)?;
                anyhow::ensure!(
                    std::path::Path::new(&name)
                        .file_name()
                        .and_then(|n| n.to_str())
                        == Some(name.as_str()),
                    "FASTQ source must have a regular filename"
                );
                // Keep the resolvable filename; directories distinguish inputs and lanes.
                let parent = dir.join(format!("{:02}", index + 1));
                std::fs::create_dir(&parent)?;
                Ok(Some(parent.join(name)))
            } else {
                Ok(args.output.clone())
            }
        })
        .collect::<Result<Vec<_>>>()?;
    crate::record_output::ensure_distinct(
        &paths
            .iter()
            .flatten()
            .chain(args.records.summary.iter())
            .chain(completion_path.iter())
            .map(PathBuf::as_path)
            .collect::<Vec<_>>(),
    )?;
    let summary_output = args
        .records
        .summary
        .as_deref()
        .map(|p| RecordOutput::new(Some(p)))
        .transpose()?;
    let completion_output = completion_path
        .as_deref()
        .map(|p| RecordOutput::new(Some(p)))
        .transpose()?;
    let mut outputs = paths
        .iter()
        .map(|p| RecordOutput::new(p.as_deref()))
        .collect::<Result<Vec<_>>>()?;
    let mut writers: Vec<_> = outputs
        .iter_mut()
        .zip(&paths)
        .map(|(output, path)| {
            if path
                .as_ref()
                .and_then(|p| p.extension())
                .is_some_and(|s| s.eq_ignore_ascii_case("gz"))
            {
                FastqWriter::Gzip(flate2::write::GzEncoder::new(
                    output.writer.as_mut(),
                    flate2::Compression::default(),
                ))
            } else {
                FastqWriter::Plain(output.writer.as_mut())
            }
        })
        .collect();
    prepared.sample(&args.records)?;
    let mut summary = prepared.visit(&args.records, |indices, records, _| {
        for (i, record) in indices.iter().zip(records) {
            writers[*i].write_record(record)?;
        }
        Ok(())
    })?;
    for writer in &mut writers {
        writer.finish()?;
    }
    drop(writers);
    summary["outputs"] = serde_json::to_value(&paths)?;
    for output in outputs {
        output.finish()?;
    }
    write_summary(summary_output, &summary)?;
    write_summary(completion_output, &summary)?;
    Ok(())
}
