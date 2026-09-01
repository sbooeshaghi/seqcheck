use crate::context::{load_resolved_inputs, ExpectedRegion, LoadedInputs};
use crate::report::{
    input_check_result, write_report, AssessmentType, AtomicResult, Report, ResultBuilder,
};
use crate::scan::{is_region_covered, run_collector, FastqCollector, FastqRecord};
use crate::CommonMetricArgs;
use anyhow::Result;
use seqspec::models::region_type::RegionTypeValue;

#[derive(Debug, clap::Args)]
pub struct CoverageArgs {
    #[command(flatten)]
    pub common: CommonMetricArgs,
}
#[derive(Debug, Clone)]
struct CoverageRegionSummary {
    region_id: String,
    name: String,
    region_type: RegionTypeValue,
    sequence_type: String,
    start: usize,
    stop: usize,
    covered_count: usize,
    covered_fraction: Option<f64>,
}

#[derive(Debug, Clone)]
struct CoverageFileSummary {
    file_id: String,
    read_id: String,
    expected_regions: Vec<ExpectedRegion>,
    sampled_count: usize,
    full_read_coverage_count: usize,
    full_read_coverage_fraction: Option<f64>,
    regions: Vec<CoverageRegionSummary>,
}

#[derive(Debug)]
struct CoverageState {
    full_read_coverage_count: usize,
    region_counts: Vec<usize>,
}

pub(crate) struct CoverageCollector {
    file_id: String,
    read_id: String,
    expected_regions: Vec<ExpectedRegion>,
    expected_stop: usize,
    coordinates: Vec<seqspec::region::RegionCoordinate>,
    state: CoverageState,
}

pub fn run(args: &CoverageArgs) -> Result<()> {
    let loaded = load_resolved_inputs(
        &args.common.spec,
        &args.common.modality,
        &args.common.fastqs,
        args.common.n_reads,
        args.common.auth_profile.as_deref(),
    )?;
    let mut report = Report::new(
        "coverage",
        args.common.spec.clone(),
        &args.common.modality,
        args.common.n_reads,
    );
    report.results.push(input_check_result(&loaded.input_check));
    report
        .results
        .extend(collect_results(&loaded, args.common.n_reads)?);

    write_report(&args.common.output, args.common.format, &report)
}

pub fn collect_results(loaded: &LoadedInputs, n_reads: usize) -> Result<Vec<AtomicResult>> {
    let mut results = Vec::new();

    for input in &loaded.inputs {
        results.extend(run_collector(
            input,
            n_reads,
            CoverageCollector::new(input),
        )?);
    }

    Ok(results)
}

impl CoverageCollector {
    pub(crate) fn new(input: &crate::context::ResolvedInput) -> Self {
        Self {
            file_id: input.file_id(),
            read_id: input.read.read_id.clone(),
            expected_regions: input.expected_regions(),
            expected_stop: input.expected_stop(),
            coordinates: input.coordinates.clone(),
            state: CoverageState {
                full_read_coverage_count: 0,
                region_counts: vec![0; input.coordinates.len()],
            },
        }
    }
}

impl FastqCollector for CoverageCollector {
    type Output = Vec<AtomicResult>;

    fn observe(&mut self, record: FastqRecord<'_>) -> Result<()> {
        let len = record.len();
        if len >= self.expected_stop {
            self.state.full_read_coverage_count += 1;
        }

        for (idx, region) in self.coordinates.iter().enumerate() {
            if is_region_covered(len, region) {
                self.state.region_counts[idx] += 1;
            }
        }

        Ok(())
    }

    fn finish(self, sampled_count: usize) -> Vec<AtomicResult> {
        let regions = self
            .coordinates
            .iter()
            .enumerate()
            .map(|(idx, region)| CoverageRegionSummary {
                region_id: region.region.region_id.clone(),
                name: region.region.name.clone(),
                region_type: region.region.region_type.clone(),
                sequence_type: region.region.sequence_type.clone(),
                start: usize::try_from(region.start).unwrap_or_default(),
                stop: usize::try_from(region.stop).unwrap_or_default(),
                covered_count: self.state.region_counts[idx],
                covered_fraction: crate::report::fraction_or_none(
                    self.state.region_counts[idx],
                    sampled_count,
                ),
            })
            .collect::<Vec<_>>();

        let summary = CoverageFileSummary {
            file_id: self.file_id,
            read_id: self.read_id,
            expected_regions: self.expected_regions,
            sampled_count,
            full_read_coverage_count: self.state.full_read_coverage_count,
            full_read_coverage_fraction: crate::report::fraction_or_none(
                self.state.full_read_coverage_count,
                sampled_count,
            ),
            regions,
        };

        let mut results = vec![build_file_coverage_result(&summary)];
        for region in &summary.regions {
            results.push(build_region_coverage_result(&summary, region));
        }

        results
    }
}

fn build_file_coverage_result(summary: &CoverageFileSummary) -> crate::report::AtomicResult {
    let mut result = ResultBuilder::new(
        "coverage",
        vec![summary.file_id.clone()],
        vec![summary.read_id.clone()],
        Vec::new(),
    );

    let expected_regions_id = result.expected_records(
        "expected_regions",
        "Expected projected regions for this resolved read.",
        summary
            .expected_regions
            .iter()
            .map(|region| {
                serde_json::json!({
                    "region_id": region.region_id,
                    "name": region.name,
                    "region_type": region.region_type,
                    "sequence_type": region.sequence_type,
                    "start": region.start,
                    "stop": region.stop
                })
            })
            .collect::<Vec<_>>(),
    );
    let sampled_id = result.observed_scalar(
        "sampled_count",
        "Number of reads sampled from the FASTQ file.",
        summary.sampled_count,
        Some("count"),
    );
    let covered_count_id = result.observed_scalar(
        "full_read_coverage_count",
        "Number of sampled reads that are long enough to cover the full projected read geometry.",
        summary.full_read_coverage_count,
        Some("count"),
    );
    let covered_fraction_id = result.observed_scalar(
        "full_read_coverage_fraction",
        "Fraction of sampled reads that are long enough to cover the full projected read geometry.",
        summary.full_read_coverage_fraction,
        Some("fraction"),
    );

    let (assessment_type, assessment_code, description) = if summary.sampled_count == 0 {
        (
            AssessmentType::Warning,
            "no_reads_observed",
            "No FASTQ records were observed; full-read coverage could not be checked.",
        )
    } else if summary.full_read_coverage_count == summary.sampled_count {
        (
            AssessmentType::Pass,
            "full_read_coverage_complete",
            "All sampled reads fully cover the projected read geometry.",
        )
    } else if summary.full_read_coverage_count == 0 {
        (
            AssessmentType::Warning,
            "full_read_not_covered",
            "No sampled read fully covers the projected read geometry.",
        )
    } else {
        (
            AssessmentType::Warning,
            "full_read_coverage_partial",
            "Some sampled reads are shorter than the projected read geometry.",
        )
    };
    result.assessment(
        assessment_type,
        assessment_code,
        description,
        vec![expected_regions_id],
        vec![sampled_id, covered_count_id, covered_fraction_id],
    );

    result.build()
}

fn build_region_coverage_result(
    summary: &CoverageFileSummary,
    region: &CoverageRegionSummary,
) -> crate::report::AtomicResult {
    let mut result = ResultBuilder::new(
        "coverage",
        vec![summary.file_id.clone()],
        vec![summary.read_id.clone()],
        vec![region.region_id.clone()],
    );

    let expected_region_id = result.expected_records(
        "expected_region",
        "Expected coordinates and seqspec annotations for this projected region.",
        vec![serde_json::json!({
            "region_id": region.region_id,
            "name": region.name,
            "region_type": region.region_type,
            "sequence_type": region.sequence_type,
            "start": region.start,
            "stop": region.stop
        })],
    );
    let sampled_id = result.observed_scalar(
        "sampled_count",
        "Number of reads sampled from the FASTQ file.",
        summary.sampled_count,
        Some("count"),
    );
    let covered_count_id = result.observed_scalar(
        "covered_count",
        "Number of sampled reads that fully cover this projected region.",
        region.covered_count,
        Some("count"),
    );
    let covered_fraction_id = result.observed_scalar(
        "covered_fraction",
        "Fraction of sampled reads that fully cover this projected region.",
        region.covered_fraction,
        Some("fraction"),
    );

    let (assessment_type, assessment_code, description) = if summary.sampled_count == 0 {
        (
            AssessmentType::Warning,
            "no_reads_observed",
            format!(
                "No FASTQ records were observed; coverage of region '{}' could not be checked.",
                region.region_id
            ),
        )
    } else if region.covered_count == summary.sampled_count {
        (
            AssessmentType::Pass,
            "region_coverage_complete",
            format!("All sampled reads cover region '{}'.", region.region_id),
        )
    } else if region.covered_count == 0 {
        (
            AssessmentType::Warning,
            "region_not_covered",
            format!("No sampled read covers region '{}'.", region.region_id),
        )
    } else {
        (
            AssessmentType::Warning,
            "region_coverage_partial",
            format!(
                "Some sampled reads do not extend far enough to cover region '{}'.",
                region.region_id
            ),
        )
    };
    result.assessment(
        assessment_type,
        assessment_code,
        description,
        vec![expected_region_id],
        vec![sampled_id, covered_count_id, covered_fraction_id],
    );

    result.build()
}
