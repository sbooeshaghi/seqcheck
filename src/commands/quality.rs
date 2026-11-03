use crate::context::LoadedInputs;
use crate::report::{input_check_result, AssessmentType, AtomicResult, Report, ResultBuilder};
use crate::scan::{region_start, region_stop, run_collector, FastqCollector, FastqRecord};
use crate::CommonMetricArgs;
use anyhow::{bail, Result};

const PHRED_OFFSET: u8 = 33;
const MAXIMUM_PHRED: u8 = 93;

#[derive(Debug, clap::Args)]
pub struct QualityArgs {
    #[command(flatten)]
    pub common: CommonMetricArgs,

    #[command(flatten)]
    pub policy: QualityPolicyArgs,
}

#[derive(Debug, Clone, clap::Args)]
pub struct QualityPolicyArgs {
    #[arg(
        long,
        default_value_t = 20,
        value_parser = clap::value_parser!(u8).range(0..=93),
        help = "Phred score below which a base is counted as low quality",
        value_name = "PHRED"
    )]
    pub minimum_phred: u8,

    #[arg(
        long,
        default_value_t = 0.1,
        value_parser = crate::parse_fraction,
        help = "Maximum low-quality fraction; check/quality also test each region position",
        value_name = "FRACTION"
    )]
    pub maximum_low_quality_fraction: f64,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct QualityPolicy {
    minimum_phred: u8,
    maximum_low_quality_fraction: f64,
}

#[derive(Debug, Clone, Default)]
struct QualityRegionState {
    covered_count: usize,
    short_read_count: usize,
    base_count: usize,
    score_sum: u64,
    minimum_phred: Option<u8>,
    maximum_phred: Option<u8>,
    low_quality_base_count: usize,
    position_score_sums: Vec<u64>,
    position_base_counts: Vec<usize>,
    position_low_quality_counts: Vec<usize>,
}

#[derive(Debug, Clone, serde::Serialize)]
struct PositionQuality {
    region_position: usize,
    read_position: usize,
    base_count: usize,
    mean_phred: f64,
    low_quality_base_count: usize,
    low_quality_base_fraction: f64,
}

pub(crate) struct QualityCollector {
    file_id: String,
    read_id: String,
    regions: Vec<seqspec::region::RegionCoordinate>,
    policy: QualityPolicy,
    state: Vec<QualityRegionState>,
}

pub fn run(args: &QualityArgs) -> Result<()> {
    let policy = QualityPolicy::new(
        args.policy.minimum_phred,
        args.policy.maximum_low_quality_fraction,
    )?;
    let loaded = args.common.input.load()?;
    let mut report = Report::new(
        "quality",
        loaded.spec_source.clone(),
        &args.common.input.modality,
        args.common.input.n_reads,
    );
    report.results.push(input_check_result(&loaded.input_check));
    report
        .results
        .extend(collect_results(&loaded, args.common.input.n_reads, policy)?);

    args.common.write_report(&report)
}

pub(crate) fn collect_results(
    loaded: &LoadedInputs,
    n_reads: usize,
    policy: QualityPolicy,
) -> Result<Vec<AtomicResult>> {
    let mut results = Vec::new();

    for input in &loaded.inputs {
        results.extend(run_collector(
            input,
            n_reads,
            QualityCollector::new(input, policy),
        )?);
    }

    Ok(results)
}

impl QualityPolicy {
    pub(crate) fn new(minimum_phred: u8, maximum_low_quality_fraction: f64) -> Result<Self> {
        if minimum_phred > MAXIMUM_PHRED {
            bail!("--minimum-phred must be between 0 and {MAXIMUM_PHRED}, got {minimum_phred}");
        }
        if !maximum_low_quality_fraction.is_finite()
            || !(0.0..=1.0).contains(&maximum_low_quality_fraction)
        {
            bail!(
                "--maximum-low-quality-fraction must be between 0 and 1, got {maximum_low_quality_fraction}"
            );
        }

        Ok(Self {
            minimum_phred,
            maximum_low_quality_fraction,
        })
    }
}

impl QualityCollector {
    pub(crate) fn new(input: &crate::context::ResolvedInput, policy: QualityPolicy) -> Self {
        let regions = input.coordinates.clone();
        let state = regions
            .iter()
            .map(|region| QualityRegionState {
                position_score_sums: vec![0; region_length(region)],
                position_base_counts: vec![0; region_length(region)],
                position_low_quality_counts: vec![0; region_length(region)],
                ..QualityRegionState::default()
            })
            .collect();

        Self {
            file_id: input.file_id(),
            read_id: input.read.read_id.clone(),
            regions,
            policy,
            state,
        }
    }
}

impl FastqCollector for QualityCollector {
    type Output = Vec<AtomicResult>;

    fn observe(&mut self, record: FastqRecord<'_>) -> Result<()> {
        for (idx, region) in self.regions.iter().enumerate() {
            if record.len() < region_stop(region) {
                self.state[idx].short_read_count += 1;
            } else {
                self.state[idx].covered_count += 1;
            }
            let Some(observed) = record
                .quality
                .get(region_start(region)..region_stop(region).min(record.len()))
            else {
                continue;
            };
            for (position, encoded) in observed.bytes().enumerate() {
                let score = encoded - PHRED_OFFSET;
                self.state[idx].base_count += 1;
                self.state[idx].score_sum += u64::from(score);
                self.state[idx].minimum_phred = Some(
                    self.state[idx]
                        .minimum_phred
                        .map_or(score, |current| current.min(score)),
                );
                self.state[idx].maximum_phred = Some(
                    self.state[idx]
                        .maximum_phred
                        .map_or(score, |current| current.max(score)),
                );
                if score < self.policy.minimum_phred {
                    self.state[idx].low_quality_base_count += 1;
                    self.state[idx].position_low_quality_counts[position] += 1;
                }
                self.state[idx].position_score_sums[position] += u64::from(score);
                self.state[idx].position_base_counts[position] += 1;
            }
        }

        Ok(())
    }

    fn finish(self, sampled_count: usize) -> Vec<AtomicResult> {
        self.regions
            .iter()
            .zip(self.state.iter())
            .map(|(region, state)| {
                build_quality_result(
                    &self.file_id,
                    &self.read_id,
                    sampled_count,
                    region,
                    self.policy,
                    state,
                )
            })
            .collect()
    }
}

fn build_quality_result(
    file_id: &str,
    read_id: &str,
    sampled_count: usize,
    region: &seqspec::region::RegionCoordinate,
    policy: QualityPolicy,
    state: &QualityRegionState,
) -> AtomicResult {
    let mean_phred = mean(state.score_sum, state.base_count);
    let low_quality_fraction =
        crate::report::fraction_or_none(state.low_quality_base_count, state.base_count);
    let read_start = usize::try_from(region.start).unwrap_or_default();
    let position_quality = state
        .position_score_sums
        .iter()
        .zip(state.position_low_quality_counts.iter())
        .enumerate()
        .filter_map(|(position, (score_sum, low_quality_count))| {
            let base_count = state.position_base_counts[position];
            mean(*score_sum, base_count).map(|mean_phred| PositionQuality {
                region_position: position + 1,
                read_position: read_start + position + 1,
                base_count,
                mean_phred,
                low_quality_base_count: *low_quality_count,
                low_quality_base_fraction: *low_quality_count as f64 / base_count as f64,
            })
        })
        .collect::<Vec<_>>();
    let maximum_position_low_quality_fraction = position_quality
        .iter()
        .map(|position| position.low_quality_base_fraction)
        .reduce(f64::max);

    let mut result = ResultBuilder::new(
        "quality",
        vec![file_id.to_string()],
        vec![read_id.to_string()],
        vec![region.region.region_id.clone()],
    );
    let region_id = result.expected_records(
        "expected_region",
        "Expected projected coordinates and annotations for this region.",
        vec![serde_json::json!({
            "start": read_start,
            "stop": usize::try_from(region.stop).unwrap_or_default(),
            "region_type": region.region.region_type,
            "sequence_type": region.region.sequence_type,
            "name": region.region.name
        })],
    );
    let encoding_id = result.expected_scalar(
        "quality_encoding",
        "FASTQ quality-score encoding used by this check.",
        "Phred+33",
        None,
    );
    let threshold_id = result.expected_scalar(
        "minimum_phred",
        "Bases below this Phred score are counted as low quality.",
        policy.minimum_phred,
        Some("Phred"),
    );
    let allowed_fraction_id = result.expected_scalar(
        "maximum_low_quality_fraction",
        "Largest low-quality base fraction allowed across the region or at any one region position before this region receives a warning.",
        policy.maximum_low_quality_fraction,
        Some("fraction"),
    );
    let sampled_id = result.observed_scalar(
        "sampled_count",
        "Number of reads sampled from the FASTQ file.",
        sampled_count,
        Some("count"),
    );
    let covered_id = result.observed_scalar(
        "covered_count",
        "Number of sampled reads that fully cover the expected region coordinates.",
        state.covered_count,
        Some("count"),
    );
    let covered_fraction_id = result.observed_scalar(
        "covered_fraction",
        "Fraction of sampled reads that fully cover the expected region coordinates.",
        crate::report::fraction_or_none(state.covered_count, sampled_count),
        Some("fraction"),
    );
    let short_id = result.observed_scalar(
        "short_read_count",
        "Number of sampled reads that do not extend far enough to cover the expected region coordinates.",
        state.short_read_count,
        Some("count"),
    );
    let base_count_id = result.observed_scalar(
        "base_count",
        "Number of base quality scores observed within this region.",
        state.base_count,
        Some("count"),
    );
    let mean_id = result.observed_scalar(
        "mean_phred",
        "Mean Phred score across observed bases in this region.",
        mean_phred,
        Some("Phred"),
    );
    let minimum_id = result.observed_scalar(
        "observed_minimum_phred",
        "Lowest Phred score observed in this region.",
        state.minimum_phred,
        Some("Phred"),
    );
    let maximum_id = result.observed_scalar(
        "observed_maximum_phred",
        "Highest Phred score observed in this region.",
        state.maximum_phred,
        Some("Phred"),
    );
    let low_count_id = result.observed_scalar(
        "low_quality_base_count",
        "Number of observed bases below the minimum Phred threshold.",
        state.low_quality_base_count,
        Some("count"),
    );
    let low_fraction_id = result.observed_scalar(
        "low_quality_base_fraction",
        "Fraction of observed bases below the minimum Phred threshold.",
        low_quality_fraction,
        Some("fraction"),
    );
    let positions_id = result.observed_records(
        "position_quality",
        "Mean Phred score and low-quality fraction at each one-based position within this region in read orientation.",
        position_quality,
    );
    let maximum_position_fraction_id = result.observed_scalar(
        "maximum_position_low_quality_fraction",
        "Largest fraction of bases below the minimum Phred threshold at any one region position.",
        maximum_position_low_quality_fraction,
        Some("fraction"),
    );

    let expected_ids = vec![region_id, encoding_id, threshold_id, allowed_fraction_id];
    let observed_ids = vec![
        sampled_id,
        covered_id,
        covered_fraction_id,
        short_id,
        base_count_id,
        mean_id,
        minimum_id,
        maximum_id,
        low_count_id,
        low_fraction_id,
        positions_id,
        maximum_position_fraction_id,
    ];
    if sampled_count == 0 {
        result.assessment(
            AssessmentType::Warning,
            "no_reads_observed",
            "No FASTQ records were observed; region quality could not be checked.",
            expected_ids,
            observed_ids,
        );
    } else if state.base_count == 0 {
        result.assessment(
            AssessmentType::Warning,
            "region_not_covered",
            "No sampled read contains bases in this region; region quality could not be checked.",
            expected_ids,
            observed_ids,
        );
    } else if low_quality_fraction
        .is_some_and(|fraction| fraction > policy.maximum_low_quality_fraction)
        || maximum_position_low_quality_fraction
            .is_some_and(|fraction| fraction > policy.maximum_low_quality_fraction)
    {
        result.assessment(
            AssessmentType::Warning,
            "region_quality_below_threshold",
            format!(
                "Region '{}' has more than {:.4} of bases below Phred {} across the region or at one position.",
                region.region.region_id, policy.maximum_low_quality_fraction, policy.minimum_phred
            ),
            expected_ids,
            observed_ids,
        );
    } else {
        result.assessment(
            AssessmentType::Pass,
            "region_quality_within_threshold",
            format!(
                "Region '{}' has at most {:.4} of bases below Phred {} across the region and at every position.",
                region.region.region_id, policy.maximum_low_quality_fraction, policy.minimum_phred
            ),
            expected_ids,
            observed_ids,
        );
    }

    result.build()
}

fn region_length(region: &seqspec::region::RegionCoordinate) -> usize {
    usize::try_from(region.stop - region.start).unwrap_or_default()
}

fn mean(sum: u64, count: usize) -> Option<f64> {
    (count > 0).then(|| sum as f64 / count as f64)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_quality_policy_rejects_invalid_values() {
        assert!(QualityPolicy::new(94, 0.1).is_err());
        assert!(QualityPolicy::new(20, -0.1).is_err());
        assert!(QualityPolicy::new(20, 1.1).is_err());
        assert!(QualityPolicy::new(20, f64::NAN).is_err());
    }

    #[test]
    fn test_mean_is_absent_without_observations() {
        assert_eq!(mean(0, 0), None);
        assert_eq!(mean(30, 2), Some(15.0));
    }
}
