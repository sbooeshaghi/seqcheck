use super::localization::LocalizationCounts;
use crate::context::{filter_regions_by_sequence_type, LoadedInputs};
use crate::report::{
    input_check_result, top_sequences, AssessmentType, AtomicResult, Report, ResultBuilder,
};
use crate::scan::{run_collector, FastqCollector, FastqRecord};
use crate::sequence::{
    complement_sequence, format_signed_offset, project_library_slice, reverse_complement_sequence,
    reverse_sequence,
};
use crate::CommonMetricArgs;
use anyhow::{anyhow, Result};
use std::collections::HashMap;

const TOP_SEQUENCE_LIMIT: usize = 10;

#[derive(Debug, clap::Args)]
pub struct FixedArgs {
    #[command(flatten)]
    pub common: CommonMetricArgs,
}

#[derive(Debug, Clone, Default)]
pub struct OrientationCounts {
    pub forward: usize,
    pub reverse: usize,
    pub complement: usize,
    pub reverse_complement: usize,
}

#[derive(Debug, Clone, Default)]
struct FixedRegionState {
    covered_count: usize,
    short_read_count: usize,
    exact_match_count: usize,
    orientation_counts: OrientationCounts,
    localization: LocalizationCounts,
    mismatches: HashMap<String, usize>,
}

pub(crate) struct FixedCollector {
    file_id: String,
    read_id: String,
    fixed_regions: Vec<seqspec::region::RegionCoordinate>,
    expected_sequences: Vec<ExpectedSequences>,
    negative_strand: bool,
    state: Vec<FixedRegionState>,
}

pub fn run(args: &FixedArgs) -> Result<()> {
    let loaded = args.common.input.load()?;
    let mut report = Report::new(
        "fixed",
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
        results.extend(run_collector(input, n_reads, FixedCollector::new(input)?)?);
    }

    Ok(results)
}

impl FixedCollector {
    pub(crate) fn new(input: &crate::context::ResolvedInput) -> Result<Self> {
        let negative_strand = input.read.strand == "neg";
        let fixed_regions = filter_regions_by_sequence_type(input, "fixed");
        let expected_sequences = fixed_regions
            .iter()
            .map(|region| {
                projected_fixed_sequence(region, negative_strand)
                    .map(|sequence| expected_sequences(&sequence))
                    .ok_or_else(|| {
                        anyhow!(
                            "fixed region '{}' has a declared sequence shorter than its projected span",
                            region.region.region_id
                        )
                    })
            })
            .collect::<Result<Vec<_>>>()?;
        let state_len = expected_sequences.len();

        Ok(Self {
            file_id: input.file_id(),
            read_id: input.read.read_id.clone(),
            fixed_regions,
            expected_sequences,
            negative_strand,
            state: vec![FixedRegionState::default(); state_len],
        })
    }
}

impl FixedCollector {
    pub(crate) fn observe_agreement(&mut self, record: FastqRecord<'_>) -> Result<bool> {
        self.observe_with_evidence(record, |_, _| {})
    }

    pub(crate) fn observe_with_evidence(
        &mut self,
        record: FastqRecord<'_>,
        mut visit: impl FnMut(&seqspec::region::RegionCoordinate, &crate::measure::SequenceEvidence),
    ) -> Result<bool> {
        let mut all_match = true;
        let sequence = record.sequence.to_ascii_uppercase();
        for (idx, region) in self.fixed_regions.iter().enumerate() {
            let expected = &self.expected_sequences[idx];
            let primary_expected = expected.primary(self.negative_strand);
            let evidence = crate::measure::fixed_evidence(&sequence, region, primary_expected);
            visit(region, &evidence);
            all_match &= evidence.matches == Some(true);
            self.state[idx].localization.observe(
                &evidence.expected_hits,
                &evidence.reverse_complement_hits,
                region.start,
            );
            match evidence.observed {
                Some(observed) => {
                    self.state[idx].covered_count += 1;
                    update_orientation_counts(
                        &mut self.state[idx].orientation_counts,
                        &observed,
                        expected,
                    );

                    if evidence.matches == Some(true) {
                        self.state[idx].exact_match_count += 1;
                    } else {
                        *self.state[idx].mismatches.entry(observed).or_insert(0) += 1;
                    }
                }
                None => {
                    self.state[idx].short_read_count += 1;
                }
            }
        }
        Ok(all_match)
    }
}

impl FastqCollector for FixedCollector {
    type Output = Vec<AtomicResult>;
    fn observe(&mut self, record: FastqRecord<'_>) -> Result<()> {
        self.observe_agreement(record).map(|_| ())
    }

    fn finish(self, sampled_count: usize) -> Vec<AtomicResult> {
        let mut results = Vec::new();
        for (idx, region) in self.fixed_regions.iter().enumerate() {
            results.push(build_fixed_region_result(
                &self.file_id,
                &self.read_id,
                sampled_count,
                region,
                &self.expected_sequences[idx],
                self.negative_strand,
                &self.state[idx],
            ));
        }
        results
    }
}

fn build_fixed_region_result(
    file_id: &str,
    read_id: &str,
    sampled_count: usize,
    region: &seqspec::region::RegionCoordinate,
    expected: &ExpectedSequences,
    negative_strand: bool,
    state: &FixedRegionState,
) -> crate::report::AtomicResult {
    let mut result = ResultBuilder::new(
        "fixed",
        vec![file_id.to_string()],
        vec![read_id.to_string()],
        vec![region.region.region_id.clone()],
    );

    let expected_sequence_id = result.expected_scalar(
        "expected_sequence",
        "Expected fixed sequence within the projected region coordinates.",
        expected.primary(negative_strand),
        Some("bases"),
    );
    let expected_coordinates_id = result.expected_records(
        "expected_coordinates",
        "Expected projected start and stop coordinates for this fixed region.",
        vec![serde_json::json!({
            "start": usize::try_from(region.start).unwrap_or_default(),
            "stop": usize::try_from(region.stop).unwrap_or_default(),
            "region_type": region.region.region_type,
            "name": region.region.name
        })],
    );
    let primary_orientation_label = if negative_strand {
        "reverse_complement"
    } else {
        "forward"
    };
    let primary_orientation_id = result.expected_scalar(
        "primary_orientation",
        "Orientation of the seqspec sequence expected in the FASTQ read.",
        primary_orientation_label,
        None,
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
    let exact_count_id = result.observed_scalar(
        "exact_match_count",
        "Number of covered reads whose extracted sequence exactly matches the expected motif in the primary orientation.",
        state.exact_match_count,
        Some("count"),
    );
    let exact_fraction_id = result.observed_scalar(
        "exact_match_fraction",
        "Fraction of covered reads whose extracted sequence exactly matches the expected motif in the primary orientation.",
        crate::report::fraction_or_none(state.exact_match_count, state.covered_count),
        Some("fraction"),
    );
    let orientation_id = result.observed_records(
        "orientation_counts",
        "Counts of exact motif matches at the declared coordinates under each library-sequence transform. Transforms may coincide and counts are not mutually exclusive.",
        vec![
            serde_json::json!({ "orientation": "forward", "count": state.orientation_counts.forward }),
            serde_json::json!({ "orientation": "reverse", "count": state.orientation_counts.reverse }),
            serde_json::json!({ "orientation": "complement", "count": state.orientation_counts.complement }),
            serde_json::json!({ "orientation": "reverse_complement", "count": state.orientation_counts.reverse_complement }),
        ],
    );
    let offset_id = result.observed_series(
        "offset_histogram",
        "Distribution of exact-hit offsets relative to the expected region start.",
        state
            .localization
            .expected
            .offset_histogram
            .iter()
            .map(|(offset, count)| (format_signed_offset(*offset), *count)),
        Some("count"),
    );
    let read_offset_id = result.observed_series(
        "read_offset_histogram",
        "Distribution of each read's closest exact-hit offset relative to the expected region start. Each read contributes at most once; equal-distance ties use the earlier hit.",
        state
            .localization.expected.read_offset_histogram
            .iter()
            .map(|(offset, count)| (format_signed_offset(*offset), *count)),
        Some("count"),
    );
    let aligned_count = state
        .localization
        .expected
        .read_offset_histogram
        .get(&0)
        .copied()
        .unwrap_or_default();
    debug_assert_eq!(aligned_count, state.exact_match_count);
    let aligned_fraction_id = result.observed_scalar(
        "aligned_fraction",
        "Fraction of sampled reads with an exact primary-orientation motif hit at the expected region start.",
        crate::report::fraction_or_none(aligned_count, sampled_count),
        Some("fraction"),
    );
    let displaced_count = state
        .localization
        .expected
        .read_offset_histogram
        .iter()
        .filter(|(offset, _)| **offset != 0)
        .map(|(_, count)| count)
        .sum::<usize>();
    let displaced_count_id = result.observed_scalar(
        "displaced_count",
        "Number of sampled reads with an exact primary-orientation motif hit away from the expected region start and no hit at the expected start.",
        displaced_count,
        Some("count"),
    );
    let displaced_fraction_id = result.observed_scalar(
        "displaced_fraction",
        "Fraction of sampled reads with an exact primary-orientation motif hit away from the expected region start and no hit at the expected start.",
        crate::report::fraction_or_none(displaced_count, sampled_count),
        Some("fraction"),
    );
    let absent_id = result.observed_scalar(
        "absent_count",
        "Number of sampled reads with no exact primary-orientation motif hit anywhere in the read.",
        state.localization.expected.absent_count,
        Some("count"),
    );
    let absent_fraction_id = result.observed_scalar(
        "absent_fraction",
        "Fraction of sampled reads with no exact primary-orientation motif hit anywhere in the read.",
        crate::report::fraction_or_none(state.localization.expected.absent_count, sampled_count),
        Some("fraction"),
    );
    let multi_hit_id = result.observed_scalar(
        "multi_hit_count",
        "Number of sampled reads with more than one exact motif hit in the read.",
        state.localization.expected.multi_hit_count,
        Some("count"),
    );
    let top_mismatches_id = result.observed_records(
        "top_nonmatching_sequences",
        "Most frequent nonmatching extracted sequences observed at the expected coordinates.",
        top_sequences(&state.mismatches, TOP_SEQUENCE_LIMIT),
    );

    let (assessment_type, assessment_code, description) = if sampled_count == 0 {
        (
            AssessmentType::Warning,
            "no_reads_observed",
            format!(
                "No FASTQ records were observed; fixed region '{}' could not be checked.",
                region.region.region_id
            ),
        )
    } else if state.covered_count == 0 {
        (
            AssessmentType::Warning,
            "region_not_covered",
            format!(
                "No sampled read covers fixed region '{}'.",
                region.region.region_id
            ),
        )
    } else if state.exact_match_count == state.covered_count {
        (
            AssessmentType::Pass,
            "fixed_exact_match_complete",
            format!(
                "All covered reads exactly match fixed region '{}' in {} orientation.",
                region.region.region_id, primary_orientation_label
            ),
        )
    } else if state.exact_match_count > 0 {
        (
            AssessmentType::Interpretation,
            "fixed_exact_match_partial",
            format!(
                "Some covered reads exactly match fixed region '{}' in the expected '{}' orientation.",
                region.region.region_id, primary_orientation_label
            ),
        )
    } else {
        (
            AssessmentType::Warning,
            "fixed_exact_match_absent",
            format!(
                "Fixed region '{}' does not exactly match at the expected coordinates in the primary orientation.",
                region.region.region_id
            ),
        )
    };
    result.assessment(
        assessment_type,
        assessment_code,
        description,
        vec![
            expected_sequence_id,
            expected_coordinates_id,
            primary_orientation_id,
        ],
        vec![
            sampled_id,
            covered_id,
            covered_fraction_id,
            short_id,
            exact_count_id,
            exact_fraction_id,
            orientation_id,
            offset_id,
            read_offset_id,
            aligned_fraction_id,
            displaced_count_id,
            displaced_fraction_id,
            absent_id,
            absent_fraction_id,
            multi_hit_id,
            top_mismatches_id,
        ],
    );

    state.localization.append_orientation_metrics(&mut result);
    result.build()
}

#[derive(Debug, Clone)]
struct ExpectedSequences {
    forward: String,
    reverse: String,
    complement: String,
    reverse_complement: String,
}

fn expected_sequences(sequence: &str) -> ExpectedSequences {
    ExpectedSequences {
        forward: sequence.to_string(),
        reverse: reverse_sequence(sequence),
        complement: complement_sequence(sequence),
        reverse_complement: reverse_complement_sequence(sequence),
    }
}

impl ExpectedSequences {
    fn primary(&self, negative_strand: bool) -> &str {
        if negative_strand {
            &self.reverse_complement
        } else {
            &self.forward
        }
    }
}

fn projected_fixed_sequence(
    region: &seqspec::region::RegionCoordinate,
    negative_strand: bool,
) -> Option<String> {
    let projected_len = usize::try_from(region.stop - region.start).ok()?;
    project_library_slice(
        &region.region.sequence,
        region.region_offset as usize,
        projected_len,
        negative_strand,
    )
}

fn update_orientation_counts(
    counts: &mut OrientationCounts,
    observed: &str,
    expected: &ExpectedSequences,
) {
    if observed == expected.forward {
        counts.forward += 1;
    }
    if observed == expected.reverse {
        counts.reverse += 1;
    }
    if observed == expected.complement {
        counts.complement += 1;
    }
    if observed == expected.reverse_complement {
        counts.reverse_complement += 1;
    }
}
