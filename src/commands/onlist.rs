use super::localization::LocalizationCounts;
use crate::context::{filter_regions_by_sequence_type, LoadedInputs, OnlistProjection};
#[cfg(test)]
use crate::measure::find_all_onlist_hits;
use crate::onlist_distance::{Distance, DistanceArgs, DistanceDiagnostics};
use crate::report::{
    input_check_result, top_sequences, AssessmentType, AtomicResult, Report, ResultBuilder,
};
use crate::scan::{run_collector, FastqCollector, FastqRecord};
use crate::sequence::{format_signed_offset, reverse_complement_sequence};
use crate::CommonMetricArgs;
use anyhow::{Context, Result};
use std::collections::HashMap;

const TOP_SEQUENCE_LIMIT: usize = 10;

#[derive(Debug, clap::Args)]
pub struct OnlistArgs {
    #[command(flatten)]
    pub diagnostic: DistanceArgs,
    #[command(flatten)]
    pub common: CommonMetricArgs,
}

#[derive(Debug, Clone, Default)]
struct OnlistRegionState {
    distance: Option<DistanceDiagnostics>,
    covered_count: usize,
    short_read_count: usize,
    exact_onlist_count: usize,
    ambiguous_onlist_count: usize,
    offlist_count: usize,
    offlist_sequences: HashMap<String, usize>,
    localization: LocalizationCounts,
}

pub(crate) struct OnlistCollector {
    file_id: String,
    read_id: String,
    regions: Vec<seqspec::region::RegionCoordinate>,
    loads: Vec<OnlistProjection>,
    state: Vec<OnlistRegionState>,
}

pub fn run(args: &OnlistArgs) -> Result<()> {
    let loaded = args.common.input.load()?;
    let mut report = Report::new(
        "onlist",
        loaded.spec_source.clone(),
        &args.common.input.modality,
        args.common.input.n_reads,
    );
    report.results.push(input_check_result(&loaded.input_check));
    report.results.extend(collect_results_with_distance(
        &loaded,
        args.common.input.n_reads,
        args.diagnostic.distance,
    )?);

    args.common.write_report(&report)
}

pub fn collect_results(loaded: &LoadedInputs, n_reads: usize) -> Result<Vec<AtomicResult>> {
    collect_results_with_distance(loaded, n_reads, None)
}

fn collect_results_with_distance(
    loaded: &LoadedInputs,
    n_reads: usize,
    distance: Option<Distance>,
) -> Result<Vec<AtomicResult>> {
    let mut results = Vec::new();

    for input in &loaded.inputs {
        results.extend(run_collector(
            input,
            n_reads,
            OnlistCollector::new(input, distance)?,
        )?);
    }

    Ok(results)
}

impl OnlistCollector {
    pub(crate) fn new(
        input: &crate::context::ResolvedInput,
        distance: Option<Distance>,
    ) -> Result<Self> {
        let regions = filter_regions_by_sequence_type(input, "onlist");
        let loads = regions
            .iter()
            .map(|region| {
                input.onlist_projection(region).with_context(|| {
                    format!(
                        "cannot load onlist for region '{}'; validate the resource with `seqspec check`",
                        region.region.region_id
                    )
                })
            })
            .collect::<Result<Vec<_>>>()?;

        Ok(Self {
            file_id: input.file_id(),
            read_id: input.read.read_id.clone(),
            state: regions
                .iter()
                .map(|region| OnlistRegionState {
                    distance: distance
                        .map(|settings| DistanceDiagnostics::new(settings, region.start as usize)),
                    ..Default::default()
                })
                .collect(),
            regions,
            loads,
        })
    }
}

impl OnlistCollector {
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
        let reverse_complement = reverse_complement_sequence(&sequence);
        for (idx, region) in self.regions.iter().enumerate() {
            let evidence = crate::measure::onlist_evidence(
                &sequence,
                &reverse_complement,
                region,
                &self.loads[idx].loaded_onlist.entries,
            );
            all_match &= evidence.matches == Some(true);
            visit(region, &evidence);
            self.state[idx].localization.observe(
                &evidence.expected_hits,
                &evidence.reverse_complement_hits,
                region.start,
            );
            match evidence.observed {
                Some(observed) => {
                    if let Some(diagnostic) = &mut self.state[idx].distance {
                        diagnostic.observe(
                            &observed,
                            &record.quality[region.start as usize..region.stop as usize],
                            &self.loads[idx].loaded_onlist.entries,
                        );
                    }
                    self.state[idx].covered_count += 1;
                    if evidence.matches == Some(true) {
                        self.state[idx].exact_onlist_count += 1;
                        if self.loads[idx].collisions.contains_key(&observed) {
                            self.state[idx].ambiguous_onlist_count += 1;
                        }
                    } else {
                        self.state[idx].offlist_count += 1;
                        *self.state[idx]
                            .offlist_sequences
                            .entry(observed)
                            .or_insert(0) += 1;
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

impl FastqCollector for OnlistCollector {
    type Output = Vec<AtomicResult>;
    fn observe(&mut self, record: FastqRecord<'_>) -> Result<()> {
        self.observe_agreement(record).map(|_| ())
    }

    fn finish(self, sampled_count: usize) -> Vec<AtomicResult> {
        let mut results = Vec::new();
        for (idx, region) in self.regions.iter().enumerate() {
            results.push(build_onlist_result(
                &self.file_id,
                &self.read_id,
                sampled_count,
                region,
                &self.loads[idx],
                &self.state[idx],
            ));
        }
        results
    }
}

fn build_onlist_result(
    file_id: &str,
    read_id: &str,
    sampled_count: usize,
    region: &seqspec::region::RegionCoordinate,
    load: &OnlistProjection,
    state: &OnlistRegionState,
) -> crate::report::AtomicResult {
    let mut result = ResultBuilder::new(
        "onlist",
        vec![file_id.to_string()],
        vec![read_id.to_string()],
        vec![region.region.region_id.clone()],
    );

    let source_id = result.expected_scalar(
        "onlist_source",
        "Remote or local source declared for this whitelist.",
        load.loaded_onlist.source.clone(),
        None,
    );
    let region_id = result.expected_records(
        "expected_region",
        "Expected projected coordinates and annotations for this onlist region.",
        vec![serde_json::json!({
            "start": usize::try_from(region.start).unwrap_or_default(),
            "stop": usize::try_from(region.stop).unwrap_or_default(),
            "region_offset": region.region_offset,
            "min_len": region.region.min_len,
            "max_len": region.region.max_len,
            "region_type": region.region.region_type,
            "name": region.region.name
        })],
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
    let onlist_size_id = result.observed_scalar(
        "onlist_entry_count",
        "Number of entries available in the loaded whitelist.",
        load.source_entry_count,
        Some("count"),
    );
    let projected_onlist_size_id = result.observed_scalar(
        "projected_onlist_entry_count",
        "Number of distinct whitelist sequences after projection to the observed region length.",
        load.loaded_onlist.entries.len(),
        Some("count"),
    );
    let onlist_count_id = result.observed_scalar(
        "exact_onlist_count",
        "Number of covered reads matching at least one projected onlist sequence.",
        state.exact_onlist_count,
        Some("count"),
    );
    let onlist_fraction_id = result.observed_scalar(
        "exact_onlist_fraction",
        "Fraction of covered reads matching at least one projected onlist sequence.",
        crate::report::fraction_or_none(state.exact_onlist_count, state.covered_count),
        Some("fraction"),
    );
    let offlist_count_id = result.observed_scalar(
        "offlist_count",
        "Number of covered reads whose extracted sequence is absent from the whitelist.",
        state.offlist_count,
        Some("count"),
    );
    let offset_id = result.observed_series(
        "offset_histogram",
        "Number of sampled reads with an onlist window at each offset relative to the expected region start; a read may contribute at multiple offsets.",
        state
            .localization.expected.offset_histogram
            .iter()
            .map(|(offset, count)| (format_signed_offset(*offset), *count)),
        Some("count"),
    );
    let read_offset_id = result.observed_series(
        "read_offset_histogram",
        "Distribution of each read's closest onlist-window offset relative to the expected region start. Each read contributes at most once; equal-distance ties use the earlier hit.",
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
    debug_assert_eq!(aligned_count, state.exact_onlist_count);
    let aligned_fraction_id = result.observed_scalar(
        "aligned_fraction",
        "Fraction of sampled reads with an onlist window at the expected region start.",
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
        "Number of sampled reads with an onlist window away from the expected region start and no onlist window at the expected start.",
        displaced_count,
        Some("count"),
    );
    let displaced_fraction_id = result.observed_scalar(
        "displaced_fraction",
        "Fraction of sampled reads with an onlist window away from the expected region start and no onlist window at the expected start.",
        crate::report::fraction_or_none(displaced_count, sampled_count),
        Some("fraction"),
    );
    let absent_count_id = result.observed_scalar(
        "absent_count",
        "Number of sampled reads with no onlist sequence anywhere in the read.",
        state.localization.expected.absent_count,
        Some("count"),
    );
    let absent_fraction_id = result.observed_scalar(
        "absent_fraction",
        "Fraction of sampled reads with no onlist sequence anywhere in the read.",
        crate::report::fraction_or_none(state.localization.expected.absent_count, sampled_count),
        Some("fraction"),
    );
    let multi_hit_count_id = result.observed_scalar(
        "multi_hit_count",
        "Number of sampled reads with onlist windows at more than one read position.",
        state.localization.expected.multi_hit_count,
        Some("count"),
    );
    let multi_hit_fraction_id = result.observed_scalar(
        "multi_hit_fraction",
        "Fraction of sampled reads with onlist windows at more than one read position.",
        crate::report::fraction_or_none(state.localization.expected.multi_hit_count, sampled_count),
        Some("fraction"),
    );
    let offlist_sequences_id = result.observed_records(
        "top_offlist_sequences",
        "Most frequent offlist sequences observed for this region.",
        top_sequences(&state.offlist_sequences, TOP_SEQUENCE_LIMIT),
    );

    let expected_ids = vec![source_id, region_id.clone()];
    let observed_ids = vec![
        sampled_id,
        covered_id,
        covered_fraction_id,
        short_id,
        onlist_size_id,
        projected_onlist_size_id,
        onlist_count_id,
        onlist_fraction_id,
        offlist_count_id,
        offset_id,
        read_offset_id,
        aligned_fraction_id,
        displaced_count_id,
        displaced_fraction_id,
        absent_count_id,
        absent_fraction_id,
        multi_hit_count_id,
        multi_hit_fraction_id,
        offlist_sequences_id,
    ];

    if sampled_count == 0 {
        result.assessment(
            AssessmentType::Warning,
            "no_reads_observed",
            "No FASTQ records were observed; whitelist membership could not be checked.",
            expected_ids,
            observed_ids,
        );
    } else if state.covered_count == 0 {
        result.assessment(
            AssessmentType::Warning,
            "region_not_covered",
            "No sampled read covers this onlist region; whitelist membership could not be checked.",
            expected_ids,
            observed_ids,
        );
    } else if state.offlist_count == 0 {
        result.assessment(
            AssessmentType::Pass,
            "all_sequences_onlist",
            "All covered sequences match the onlist at the projected coordinates.",
            expected_ids,
            observed_ids,
        );
    } else {
        result.assessment(
            AssessmentType::Warning,
            "offlist_sequences_detected",
            "Some covered sequences are absent from the whitelist.",
            expected_ids,
            observed_ids,
        );
    }

    if region.region_offset > 0 || region.stop - region.start < region.region.max_len {
        let unique = state.exact_onlist_count - state.ambiguous_onlist_count;
        let unique_id = result.observed_scalar(
            "unique_onlist_count",
            "Exact matches to a single distinct full onlist sequence.",
            unique,
            Some("count"),
        );
        let ambiguous_id = result.observed_scalar(
            "ambiguous_onlist_count",
            "Exact matches compatible with multiple distinct full onlist sequences.",
            state.ambiguous_onlist_count,
            Some("count"),
        );
        let entries_id = result.observed_scalar(
            "ambiguous_onlist_entry_count",
            "Distinct full onlist sequences sharing their projected bases with another entry.",
            load.collisions.values().sum::<usize>(),
            Some("count"),
        );
        if state.exact_onlist_count > 0 {
            result.assessment(
                AssessmentType::Interpretation,
                if state.ambiguous_onlist_count > 0 {
                    "ambiguous_onlist_projection"
                } else {
                    "unique_onlist_projection"
                },
                format!("Of {} exact matches to the sequenced part of '{}', {unique} identify one full onlist sequence and {} match several.",
                    state.exact_onlist_count, region.region.region_id, state.ambiguous_onlist_count),
                vec![region_id],
                vec![unique_id, ambiguous_id, entries_id],
            );
        }
    }

    state.localization.append_orientation_metrics(&mut result);
    if let Some(diagnostic) = &state.distance {
        diagnostic.append(&mut result);
    }
    result.build()
}

#[cfg(test)]
mod tests {
    use super::find_all_onlist_hits;
    use crate::context::LoadedOnlist;
    use crate::measure::project_onlist_to_region;
    use seqspec::region::{Region, RegionCoordinate};
    use std::collections::HashSet;

    #[test]
    fn test_find_all_onlist_hits_returns_each_matching_window() {
        let entries = HashSet::from(["ACGT".to_string(), "TGCA".to_string()]);

        assert_eq!(find_all_onlist_hits("AACGTACGT", &entries, 4), vec![1, 5]);
        assert!(find_all_onlist_hits("AC", &entries, 4).is_empty());
        assert!(find_all_onlist_hits("ACGT", &entries, 0).is_empty());
    }

    #[test]
    fn test_project_onlist_uses_prefix_for_partial_region() {
        let region = Region::new(
            "barcode".to_string(),
            "barcode".to_string(),
            "Barcode".to_string(),
            "onlist".to_string(),
            "NN".to_string(),
            2,
            2,
            None,
            vec![],
        );
        let coordinate = RegionCoordinate::new(region, 0, 1);
        let loaded = LoadedOnlist {
            source: "barcodes.txt".to_string(),
            entries: HashSet::from(["AA".to_string(), "AC".to_string(), "TG".to_string()]).into(),
        };

        let projected = project_onlist_to_region(loaded, &coordinate, false);

        assert_eq!(
            *projected.entries,
            HashSet::from(["A".to_string(), "T".to_string()])
        );
    }

    #[test]
    fn test_project_onlist_reverse_complements_suffix_on_negative_strand() {
        let region = Region::new(
            "barcode".to_string(),
            "barcode".to_string(),
            "Barcode".to_string(),
            "onlist".to_string(),
            "NNNN".to_string(),
            4,
            4,
            None,
            vec![],
        );
        let coordinate = RegionCoordinate::new(region, 0, 2);
        let loaded = LoadedOnlist {
            source: "barcodes.txt".to_string(),
            entries: HashSet::from(["AAGT".to_string(), "CCCC".to_string()]).into(),
        };

        let projected = project_onlist_to_region(loaded, &coordinate, true);

        assert_eq!(
            *projected.entries,
            HashSet::from(["AC".to_string(), "GG".to_string()])
        );
    }
}
