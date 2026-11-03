use crate::context::LoadedInputs;
use crate::report::{input_check_result, AtomicResult, Report, ResultBuilder};
use crate::scan::{region_start, region_stop, run_collector, FastqCollector, FastqRecord};
use crate::CommonMetricArgs;
use anyhow::Result;

#[derive(Debug, clap::Args)]
pub struct CompositionArgs {
    #[command(flatten)]
    pub common: CommonMetricArgs,
}

#[derive(Debug, Clone, Default, serde::Serialize)]
struct PositionComposition {
    region_position: usize,
    read_position: usize,
    base_count: usize,
    a_count: usize,
    c_count: usize,
    g_count: usize,
    t_count: usize,
    non_acgt_count: usize,
}

pub(crate) struct CompositionCollector {
    file_id: String,
    read_id: String,
    regions: Vec<seqspec::region::RegionCoordinate>,
    positions: Vec<Vec<PositionComposition>>,
}

pub fn run(args: &CompositionArgs) -> Result<()> {
    let loaded = args.common.input.load()?;
    let mut report = Report::new(
        "composition",
        loaded.spec_source.clone(),
        &args.common.input.modality,
        args.common.input.n_reads,
    );
    report.results.push(input_check_result(&loaded.input_check));
    report
        .results
        .extend(collect_results(&loaded, args.common.input.n_reads)?);
    args.common.write_report(&report)
}

pub fn collect_results(loaded: &LoadedInputs, n_reads: usize) -> Result<Vec<AtomicResult>> {
    let mut results = Vec::new();
    for input in &loaded.inputs {
        results.extend(run_collector(
            input,
            n_reads,
            CompositionCollector::new(input),
        )?);
    }
    Ok(results)
}

impl CompositionCollector {
    pub(crate) fn new(input: &crate::context::ResolvedInput) -> Self {
        let regions = input.coordinates.clone();
        let positions = regions
            .iter()
            .map(|region| {
                (region_start(region)..region_stop(region))
                    .enumerate()
                    .map(|(offset, position)| PositionComposition {
                        region_position: offset + 1,
                        read_position: position + 1,
                        ..PositionComposition::default()
                    })
                    .collect()
            })
            .collect();
        Self {
            file_id: input.file_id(),
            read_id: input.read.read_id.clone(),
            regions,
            positions,
        }
    }
}

impl FastqCollector for CompositionCollector {
    type Output = Vec<AtomicResult>;

    fn observe(&mut self, record: FastqRecord<'_>) -> Result<()> {
        for (region, positions) in self.regions.iter().zip(&mut self.positions) {
            let Some(sequence) = record
                .sequence
                .as_bytes()
                .get(region_start(region)..region_stop(region).min(record.len()))
            else {
                continue;
            };
            for (base, counts) in sequence.iter().zip(positions) {
                counts.base_count += 1;
                match base.to_ascii_uppercase() {
                    b'A' => counts.a_count += 1,
                    b'C' => counts.c_count += 1,
                    b'G' => counts.g_count += 1,
                    b'T' => counts.t_count += 1,
                    _ => counts.non_acgt_count += 1,
                }
            }
        }
        Ok(())
    }

    fn finish(self, sampled_count: usize) -> Vec<AtomicResult> {
        self.regions.iter().zip(self.positions).map(|(region, positions)| {
            let mut result = ResultBuilder::new(
                "composition", vec![self.file_id.clone()], vec![self.read_id.clone()],
                vec![region.region.region_id.clone()],
            );
            result.expected_records(
                "expected_region", "Projected zero-based, half-open coordinates and annotations for this region.",
                vec![serde_json::json!({
                    "start": region_start(region), "stop": region_stop(region),
                    "region_type": region.region.region_type,
                    "sequence_type": region.region.sequence_type, "name": region.region.name
                })],
            );
            result.observed_scalar("sampled_count", "Number of FASTQ records inspected.", sampled_count, Some("count"));
            result.observed_records(
                "position_base_counts",
                "Case-insensitive A/C/G/T and non-ACGT counts at each one-based region/read position in FASTQ orientation. Includes bases from truncated reads. base_count is the denominator at that position; zero means unobserved, not a zero fraction. Categories sum to base_count. Non-ACGT includes N and all other symbols. No uniform-composition assumption or pass/fail threshold is applied.",
                positions,
            );
            result.build()
        }).collect()
    }
}
