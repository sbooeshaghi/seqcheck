use crate::context::{
    filter_regions_by_sequence_type, load_onlist, load_resolved_inputs, LoadedInputs, LoadedOnlist,
};
use crate::report::{
    input_check_result, top_sequences, write_report, AssessmentType, AtomicResult, Report,
    ResultBuilder,
};
use crate::scan::{extract_region, run_collector, FastqCollector, FastqRecord};
use crate::sequence::project_sequence_to_read;
use crate::CommonMetricArgs;
use anyhow::{Context, Result};
use std::collections::HashMap;

const TOP_SEQUENCE_LIMIT: usize = 10;

#[derive(Debug, clap::Args)]
pub struct OnlistArgs {
    #[command(flatten)]
    pub common: CommonMetricArgs,
}

#[derive(Debug, Clone, Default)]
struct OnlistRegionState {
    covered_count: usize,
    short_read_count: usize,
    exact_onlist_count: usize,
    offlist_count: usize,
    offlist_sequences: HashMap<String, usize>,
}

#[derive(Debug, Clone)]
struct OnlistRegionLoad {
    source: String,
    source_entry_count: usize,
    loaded_onlist: LoadedOnlist,
}

pub(crate) struct OnlistCollector {
    file_id: String,
    read_id: String,
    regions: Vec<seqspec::region::RegionCoordinate>,
    loads: Vec<OnlistRegionLoad>,
    state: Vec<OnlistRegionState>,
}

pub fn run(args: &OnlistArgs) -> Result<()> {
    let loaded = load_resolved_inputs(
        &args.common.spec,
        &args.common.modality,
        &args.common.fastqs,
        args.common.n_reads,
        args.common.auth_profile.as_deref(),
    )?;
    let mut report = Report::new(
        "onlist",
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
            OnlistCollector::new(input, &loaded.remote_access)?,
        )?);
    }

    Ok(results)
}

impl OnlistCollector {
    pub(crate) fn new(
        input: &crate::context::ResolvedInput,
        remote_access: &crate::auth::RemoteAccess,
    ) -> Result<Self> {
        let negative_strand = input.read.strand == "neg";
        let regions = filter_regions_by_sequence_type(input, "onlist");
        let loads = regions
            .iter()
            .map(|region| {
                let loaded_onlist = load_onlist(
                    input.spec_base.as_deref(),
                    &region.region,
                    remote_access,
                )
                .with_context(|| {
                    format!(
                        "cannot load onlist for region '{}'; validate the resource with `seqspec check`",
                        region.region.region_id
                    )
                })?;
                let source_entry_count = loaded_onlist.entries.len();
                Ok(OnlistRegionLoad {
                    source: loaded_onlist.source.clone(),
                    source_entry_count,
                    loaded_onlist: project_onlist_to_region(
                        loaded_onlist,
                        region,
                        negative_strand,
                    ),
                })
            })
            .collect::<Result<Vec<_>>>()?;

        Ok(Self {
            file_id: input.file_id(),
            read_id: input.read.read_id.clone(),
            state: vec![OnlistRegionState::default(); regions.len()],
            regions,
            loads,
        })
    }
}

impl FastqCollector for OnlistCollector {
    type Output = Vec<AtomicResult>;

    fn observe(&mut self, record: FastqRecord<'_>) -> Result<()> {
        let sequence = record.sequence;
        for (idx, region) in self.regions.iter().enumerate() {
            match extract_region(sequence, region) {
                Some(observed) => {
                    let observed = observed.to_ascii_uppercase();
                    self.state[idx].covered_count += 1;
                    if self.loads[idx].loaded_onlist.entries.contains(&observed) {
                        self.state[idx].exact_onlist_count += 1;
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
        Ok(())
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
    load: &OnlistRegionLoad,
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
        load.source.clone(),
        None,
    );
    let region_id = result.expected_records(
        "expected_region",
        "Expected projected coordinates and annotations for this onlist region.",
        vec![serde_json::json!({
            "start": usize::try_from(region.start).unwrap_or_default(),
            "stop": usize::try_from(region.stop).unwrap_or_default(),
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
        "Number of covered reads whose extracted sequence is present in the whitelist.",
        state.exact_onlist_count,
        Some("count"),
    );
    let onlist_fraction_id = result.observed_scalar(
        "exact_onlist_fraction",
        "Fraction of covered reads whose extracted sequence is present in the whitelist.",
        crate::report::fraction_or_none(state.exact_onlist_count, state.covered_count),
        Some("fraction"),
    );
    let offlist_count_id = result.observed_scalar(
        "offlist_count",
        "Number of covered reads whose extracted sequence is absent from the whitelist.",
        state.offlist_count,
        Some("count"),
    );
    let offlist_sequences_id = result.observed_records(
        "top_offlist_sequences",
        "Most frequent offlist sequences observed for this region.",
        top_sequences(&state.offlist_sequences, TOP_SEQUENCE_LIMIT),
    );

    let expected_ids = vec![source_id, region_id];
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
            "All covered sequences are present in the whitelist.",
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

    result.build()
}

fn project_onlist_to_region(
    mut loaded_onlist: LoadedOnlist,
    region: &seqspec::region::RegionCoordinate,
    negative_strand: bool,
) -> LoadedOnlist {
    let projected_len = usize::try_from(region.stop - region.start).unwrap_or_default();
    loaded_onlist.entries = loaded_onlist
        .entries
        .into_iter()
        .filter_map(|entry| project_sequence_to_read(&entry, projected_len, negative_strand))
        .collect();
    loaded_onlist
}

#[cfg(test)]
mod tests {
    use super::project_onlist_to_region;
    use crate::context::LoadedOnlist;
    use seqspec::region::{Region, RegionCoordinate};
    use std::collections::HashSet;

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
            entries: HashSet::from(["AA".to_string(), "AC".to_string(), "TG".to_string()]),
        };

        let projected = project_onlist_to_region(loaded, &coordinate, false);

        assert_eq!(
            projected.entries,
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
            entries: HashSet::from(["AAGT".to_string(), "CCCC".to_string()]),
        };

        let projected = project_onlist_to_region(loaded, &coordinate, true);

        assert_eq!(
            projected.entries,
            HashSet::from(["AC".to_string(), "GG".to_string()])
        );
    }
}
