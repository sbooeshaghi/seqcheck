use crate::context::{ExpectedRegion, LoadedInputs};
use crate::report::{input_check_result, AssessmentType, AtomicResult, Report, ResultBuilder};
use crate::scan::{is_region_covered, region_start, run_collector, FastqCollector, FastqRecord};
use crate::CommonMetricArgs;
use anyhow::{Context, Result};
use seqspec::region::{Region, RegionCoordinate};
use serde::Serialize;

#[derive(Debug, clap::Args)]
pub struct CoverageArgs {
    #[command(flatten)]
    pub common: CommonMetricArgs,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
enum Projection {
    Full,
    Partial,
    Absent,
    Indeterminate,
}

impl Projection {
    fn from_bases(region: &Region, bases: Option<i64>) -> Self {
        match bases {
            Some(0) => Self::Absent,
            Some(n) if n == region.max_len => Self::Full,
            Some(n) if n < region.min_len => Self::Partial,
            // Reaching a variable region's minimum length does not prove it ended.
            _ => Self::Indeterminate,
        }
    }
}

fn union_width(mut spans: Vec<(i64, i64)>) -> i64 {
    spans.sort_unstable();
    let mut end = 0;
    let mut bases = 0;
    for (start, stop) in spans {
        bases += (stop - start.max(end)).max(0);
        end = end.max(stop);
    }
    bases
}

/// Design coverage of the supplied reads, independent of FASTQ record lengths.
pub(crate) fn library_coverage(loaded: &LoadedInputs) -> Result<AtomicResult> {
    let inputs = &loaded.inputs;
    let modality = &inputs.first().context("no matched reads")?.read.modality;
    let library = loaded
        .spec
        .get_libspec(modality)
        .context("no matching library")?;
    let mut result = ResultBuilder::new(
        "library_coverage",
        inputs.iter().map(|input| input.file_id()).collect(),
        inputs
            .iter()
            .map(|input| input.read.read_id.clone())
            .collect(),
        Vec::new(),
    );
    let mut rows = Vec::new();
    for region in library.get_leaves() {
        let mut spans = Vec::new();
        let mut uncertain = false;
        for input in inputs {
            uncertain |= input
                .indeterminate_regions
                .iter()
                .any(|r| r.region_id == region.region_id);
            for cut in input
                .coordinates
                .iter()
                .filter(|r| r.region.region_id == region.region_id)
            {
                match cut.source_interval(&input.read.strand) {
                    Some(span) => spans.push(span),
                    None => uncertain = true,
                }
            }
        }
        let known = union_width(spans);
        let bases = (!uncertain || known == region.max_len).then_some(known);
        rows.push(serde_json::json!({
            "region_id": region.region_id,
            "region_type": region.region_type,
            "min_len": region.min_len,
            "max_len": region.max_len,
            "projected_bases": bases,
            "projection": Projection::from_bases(&region, bases),
        }));
    }
    let id = result.expected_records(
        "library_regions",
        "Distinct library bases within the supplied read windows, counting shared bases once.",
        rows,
    );
    result.assessment(
        AssessmentType::Interpretation,
        "library_region_projection",
        "Partial or absent regions describe the supplied read design, not a sequencing error.",
        vec![id],
        Vec::new(),
    );
    Ok(result.build())
}

#[derive(Debug, Clone)]
struct CoverageFileSummary {
    file_id: String,
    read_id: String,
    expected_regions: Vec<ExpectedRegion>,
    sampled_count: usize,
    full_read_coverage_count: usize,
    full_read_coverage_fraction: Option<f64>,
}

#[derive(Debug, Clone, Default)]
struct RegionCounts {
    covered: usize,
    absent: usize,
}

#[derive(Debug)]
struct CoverageState {
    full_read_coverage_count: usize,
    region_counts: Vec<RegionCounts>,
}

pub(crate) struct CoverageCollector {
    file_id: String,
    read_id: String,
    expected_regions: Vec<ExpectedRegion>,
    expected_stop: usize,
    full_geometry_known: bool,
    coordinates: Vec<RegionCoordinate>,
    state: CoverageState,
}

pub fn run(args: &CoverageArgs) -> Result<()> {
    let loaded = args.common.input.load()?;
    let mut report = Report::new(
        "coverage",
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
            CoverageCollector::new(input),
        )?);
    }
    results.push(library_coverage(loaded)?);

    Ok(results)
}

impl CoverageCollector {
    pub(crate) fn new(input: &crate::context::ResolvedInput) -> Self {
        Self {
            file_id: input.file_id(),
            read_id: input.read.read_id.clone(),
            expected_regions: input.expected_regions(),
            expected_stop: input.expected_stop(),
            full_geometry_known: input.indeterminate_regions.is_empty(),
            coordinates: input.coordinates.clone(),
            state: CoverageState {
                full_read_coverage_count: 0,
                region_counts: vec![RegionCounts::default(); input.coordinates.len()],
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

        for (region, counts) in self.coordinates.iter().zip(&mut self.state.region_counts) {
            if is_region_covered(len, region) {
                counts.covered += 1;
            } else if len <= region_start(region) {
                counts.absent += 1;
            }
        }

        Ok(())
    }

    fn finish(self, sampled_count: usize) -> Vec<AtomicResult> {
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
        };

        let mut results = Vec::new();
        if self.full_geometry_known {
            results.push(build_file_coverage_result(&summary));
        }
        for (region, counts) in self.coordinates.iter().zip(&self.state.region_counts) {
            results.push(build_region_coverage_result(&summary, region, counts));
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
    cut: &RegionCoordinate,
    counts: &RegionCounts,
) -> crate::report::AtomicResult {
    let region = &cut.region;
    let width = cut.stop - cut.start;
    let projection = if cut.region_offset > 0 {
        Projection::Partial
    } else {
        Projection::from_bases(region, Some(width))
    };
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
            "start": cut.start,
            "stop": cut.stop,
            "region_offset": cut.region_offset,
            "min_len": region.min_len,
            "max_len": region.max_len,
            "projected_bases": width,
            "projection": projection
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
        counts.covered,
        Some("count"),
    );
    let covered_fraction_id = result.observed_scalar(
        "covered_fraction",
        "Fraction of sampled reads that fully cover this projected region.",
        crate::report::fraction_or_none(counts.covered, summary.sampled_count),
        Some("fraction"),
    );
    let (full, unknown) = match projection {
        Projection::Full => (counts.covered, 0),
        Projection::Indeterminate => (0, counts.covered),
        _ => (0, 0),
    };
    let partial = summary.sampled_count - full - unknown - counts.absent;
    let mut observed = vec![sampled_id, covered_count_id, covered_fraction_id];
    for (name, description, count) in [
        (
            "full_region_count",
            "Reads covering the entire declared region.",
            full,
        ),
        (
            "partial_region_count",
            "Reads covering some but not all bases of the declared region.",
            partial,
        ),
        (
            "absent_region_count",
            "Reads covering no bases of the declared region.",
            counts.absent,
        ),
        (
            "indeterminate_region_count",
            "Reads for which the region end is uncertain.",
            unknown,
        ),
    ] {
        observed.push(result.observed_scalar(name, description, count, Some("count")));
    }

    let (assessment_type, assessment_code, description) = if summary.sampled_count == 0 {
        (
            AssessmentType::Warning,
            "no_reads_observed",
            format!(
                "No FASTQ records were observed; coverage of region '{}' could not be checked.",
                region.region_id
            ),
        )
    } else if full == summary.sampled_count {
        (
            AssessmentType::Pass,
            "region_coverage_complete",
            format!("All sampled reads cover region '{}'.", region.region_id),
        )
    } else if counts.covered == summary.sampled_count {
        if projection == Projection::Partial {
            let length = if region.min_len == region.max_len {
                region.max_len.to_string()
            } else {
                format!("{}-{}", region.min_len, region.max_len)
            };
            (
                AssessmentType::Interpretation,
                "region_projection_partial",
                format!("The read design covers {width} of {length} bases in '{}'. All sampled reads cover that slice.", region.region_id),
            )
        } else {
            (
                AssessmentType::Interpretation,
                "region_projection_indeterminate",
                format!("All sampled reads cover the projected bases of '{}', but the full length varies.", region.region_id),
            )
        }
    } else if counts.absent == summary.sampled_count {
        (
            AssessmentType::Warning,
            "region_not_covered",
            format!("No sampled read reaches region '{}'.", region.region_id),
        )
    } else {
        (
            AssessmentType::Warning,
            "region_coverage_partial",
            format!(
                "{} of {} reads cover the projected {width} bases of '{}'.",
                counts.covered, summary.sampled_count, region.region_id
            ),
        )
    };
    result.assessment(
        assessment_type,
        assessment_code,
        description,
        vec![expected_region_id],
        observed,
    );

    result.build()
}

#[cfg(test)]
mod tests {
    use super::union_width;

    #[test]
    fn library_coverage_counts_overlapping_bases_once_and_excludes_gaps() {
        assert_eq!(union_width(vec![]), 0);
        assert_eq!(union_width(vec![(5, 8), (0, 3)]), 6);
        assert_eq!(union_width(vec![(2, 8), (0, 4), (2, 3), (0, 4)]), 8);
        assert_eq!(union_width(vec![(4, 8), (0, 4)]), 8);
    }
}
