use crate::context::{filter_regions_by_sequence_type, load_resolved_inputs, LoadedInputs};
use crate::report::{
    input_check_result, top_sequences, write_report, AssessmentType, AtomicResult, Report,
    ResultBuilder,
};
use crate::scan::{extract_region, run_collector, FastqCollector, FastqRecord};
use crate::sequence::is_concrete_dna;
use crate::CommonMetricArgs;
use anyhow::Result;
use std::collections::HashMap;

const DNA_BITS_PER_BASE: f64 = 2.0;
const TOP_SEQUENCE_LIMIT: usize = 10;

#[derive(Debug, clap::Args)]
pub struct RandomArgs {
    #[command(flatten)]
    pub common: CommonMetricArgs,
}

#[derive(Debug, Clone, Default)]
struct RandomRegionState {
    covered_count: usize,
    short_read_count: usize,
    sequences: HashMap<String, usize>,
    canonical_sequences: HashMap<String, usize>,
    ambiguous_sequence_count: usize,
}

pub(crate) struct RandomCollector {
    file_id: String,
    read_id: String,
    regions: Vec<seqspec::region::RegionCoordinate>,
    state: Vec<RandomRegionState>,
}

pub fn run(args: &RandomArgs) -> Result<()> {
    let loaded = load_resolved_inputs(
        &args.common.spec,
        &args.common.modality,
        &args.common.fastqs,
        args.common.n_reads,
        args.common.auth_profile.as_deref(),
    )?;
    let mut report = Report::new(
        "random",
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
        results.extend(run_collector(input, n_reads, RandomCollector::new(input))?);
    }

    Ok(results)
}

impl RandomCollector {
    pub(crate) fn new(input: &crate::context::ResolvedInput) -> Self {
        let regions = filter_regions_by_sequence_type(input, "random");
        Self {
            file_id: input.file_id(),
            read_id: input.read.read_id.clone(),
            state: vec![RandomRegionState::default(); regions.len()],
            regions,
        }
    }
}

impl FastqCollector for RandomCollector {
    type Output = Vec<AtomicResult>;

    fn observe(&mut self, record: FastqRecord<'_>) -> Result<()> {
        let sequence = record.sequence.to_ascii_uppercase();
        for (idx, region) in self.regions.iter().enumerate() {
            match extract_region(&sequence, region) {
                Some(observed) => {
                    self.state[idx].covered_count += 1;
                    *self.state[idx]
                        .sequences
                        .entry(observed.clone())
                        .or_insert(0) += 1;
                    if is_concrete_dna(&observed) {
                        *self.state[idx]
                            .canonical_sequences
                            .entry(observed)
                            .or_insert(0) += 1;
                    } else {
                        self.state[idx].ambiguous_sequence_count += 1;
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
            results.push(build_random_result(
                &self.file_id,
                &self.read_id,
                sampled_count,
                region,
                &self.state[idx],
            ));
        }
        results
    }
}

fn build_random_result(
    file_id: &str,
    read_id: &str,
    sampled_count: usize,
    region: &seqspec::region::RegionCoordinate,
    state: &RandomRegionState,
) -> crate::report::AtomicResult {
    let region_len = usize::try_from(region.stop - region.start).unwrap_or_default();
    let max_entropy_bits = region_len as f64 * DNA_BITS_PER_BASE;
    let canonical_sequence_count = state.canonical_sequences.values().copied().sum::<usize>();
    let sequence_entropy_bits =
        (canonical_sequence_count > 0).then(|| sequence_entropy_bits(&state.canonical_sequences));
    let max_observable_entropy_bits =
        maximum_observable_entropy_bits(region_len, canonical_sequence_count);
    let sequence_entropy_fraction = sequence_entropy_bits
        .zip(max_observable_entropy_bits)
        .and_then(|(entropy, maximum)| (maximum > 0.0).then(|| entropy / maximum));
    let unique_sequence_fraction =
        crate::report::fraction_or_none(state.sequences.len(), state.covered_count);
    let ambiguous_sequence_fraction =
        crate::report::fraction_or_none(state.ambiguous_sequence_count, state.covered_count);

    let mut result = ResultBuilder::new(
        "random",
        vec![file_id.to_string()],
        vec![read_id.to_string()],
        vec![region.region.region_id.clone()],
    );

    let region_id = result.expected_records(
        "expected_region",
        "Expected projected coordinates and annotations for this random region.",
        vec![serde_json::json!({
            "start": usize::try_from(region.start).unwrap_or_default(),
            "stop": usize::try_from(region.stop).unwrap_or_default(),
            "region_type": region.region.region_type,
            "name": region.region.name
        })],
    );
    let max_entropy_id = result.expected_scalar(
        "max_entropy_bits",
        "Theoretical maximum Shannon entropy for a random DNA sequence of this length.",
        max_entropy_bits,
        Some("bits"),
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
    let unique_id = result.observed_scalar(
        "unique_sequence_count",
        "Number of unique extracted sequences observed for this region.",
        state.sequences.len(),
        Some("count"),
    );
    let unique_fraction_id = result.observed_scalar(
        "unique_sequence_fraction",
        "Fraction of covered reads with a distinct extracted sequence.",
        unique_sequence_fraction,
        Some("fraction"),
    );
    let canonical_count_id = result.observed_scalar(
        "canonical_sequence_count",
        "Number of covered sequences containing only A, C, G, and T and used for entropy.",
        canonical_sequence_count,
        Some("count"),
    );
    let ambiguous_count_id = result.observed_scalar(
        "ambiguous_sequence_count",
        "Number of covered sequences containing at least one non-ACGT base and excluded from entropy.",
        state.ambiguous_sequence_count,
        Some("count"),
    );
    let ambiguous_fraction_id = result.observed_scalar(
        "ambiguous_sequence_fraction",
        "Fraction of covered sequences containing at least one non-ACGT base.",
        ambiguous_sequence_fraction,
        Some("fraction"),
    );
    let max_observable_entropy_id = result.observed_scalar(
        "max_observable_entropy_bits",
        "Maximum Shannon entropy observable with this number of canonical sequences, capped by the region length.",
        max_observable_entropy_bits,
        Some("bits"),
    );
    let entropy_id = result.observed_scalar(
        "sequence_entropy_bits",
        "Observed Shannon entropy of the canonical ACGT sequence distribution.",
        sequence_entropy_bits,
        Some("bits"),
    );
    let entropy_fraction_id = result.observed_scalar(
        "sequence_entropy_fraction",
        "Observed Shannon entropy divided by the maximum observable with this number of canonical sequences.",
        sequence_entropy_fraction,
        Some("fraction"),
    );
    let top_sequences_id = result.observed_records(
        "top_sequences",
        "Most frequent exact sequences observed for this region.",
        top_sequences(&state.sequences, TOP_SEQUENCE_LIMIT),
    );

    let observed_ids = vec![
        sampled_id,
        covered_id,
        covered_fraction_id,
        short_id,
        unique_id,
        unique_fraction_id,
        canonical_count_id,
        ambiguous_count_id,
        ambiguous_fraction_id,
        max_observable_entropy_id,
        entropy_id,
        entropy_fraction_id,
        top_sequences_id,
    ];
    if sampled_count == 0 {
        result.assessment(
            AssessmentType::Warning,
            "no_reads_observed",
            "No FASTQ records were observed; random-region diversity could not be checked.",
            vec![region_id, max_entropy_id],
            observed_ids,
        );
    } else if state.covered_count == 0 {
        result.assessment(
            AssessmentType::Warning,
            "region_not_covered",
            "No sampled read covers this random region; sequence diversity could not be checked.",
            vec![region_id, max_entropy_id],
            observed_ids,
        );
    } else if canonical_sequence_count == 0 {
        result.assessment(
            AssessmentType::Warning,
            "no_canonical_sequences_observed",
            "No covered sequence contains only A, C, G, and T; random-region entropy could not be computed.",
            vec![region_id, max_entropy_id],
            observed_ids,
        );
    } else {
        let entropy_description = sequence_entropy_fraction.map_or_else(
            || "undefined with fewer than two canonical observations".to_string(),
            |value| format!("{value:.4} of the finite-sample maximum"),
        );
        result.assessment(
            AssessmentType::Interpretation,
            "random_sequence_diversity",
            format!(
                "Region '{}' has {} distinct sequences among {} covered reads, including {} canonical sequences used for entropy; its entropy is {}.",
                region.region.region_id,
                state.sequences.len(),
                state.covered_count,
                canonical_sequence_count,
                entropy_description
            ),
            vec![region_id, max_entropy_id],
            observed_ids,
        );
    }

    result.build()
}

fn sequence_entropy_bits(sequences: &HashMap<String, usize>) -> f64 {
    let total = sequences.values().sum::<usize>() as f64;
    if total == 0.0 {
        return 0.0;
    }

    let mut counts = sequences
        .values()
        .copied()
        .filter(|count| *count > 0)
        .collect::<Vec<_>>();
    counts.sort_unstable();

    counts
        .into_iter()
        .map(|count| {
            let probability = count as f64 / total;
            -(probability * probability.log2())
        })
        .sum()
}

fn maximum_observable_entropy_bits(region_len: usize, covered_count: usize) -> Option<f64> {
    if covered_count == 0 {
        return None;
    }

    let sequence_space = u32::try_from(region_len)
        .ok()
        .and_then(|length| 4usize.checked_pow(length))
        .unwrap_or(usize::MAX);
    let observable_sequences = sequence_space.min(covered_count);
    let smaller_count = covered_count / observable_sequences;
    let larger_sequence_count = covered_count % observable_sequences;
    let smaller_sequence_count = observable_sequences - larger_sequence_count;

    Some(
        entropy_term(smaller_count, covered_count, smaller_sequence_count)
            + entropy_term(smaller_count + 1, covered_count, larger_sequence_count),
    )
}

fn entropy_term(count: usize, total: usize, category_count: usize) -> f64 {
    if count == 0 || category_count == 0 {
        return 0.0;
    }

    let probability = count as f64 / total as f64;
    -(category_count as f64 * probability * probability.log2())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_sequence_entropy_bits_uses_exact_sequence_distribution() {
        let mut sequences = HashMap::new();
        sequences.insert("AAA".to_string(), 2);
        sequences.insert("AAT".to_string(), 1);

        let entropy = sequence_entropy_bits(&sequences);

        assert!((entropy - 0.9182958340544896).abs() < 1e-12);
    }

    #[test]
    fn test_sequence_entropy_bits_is_zero_for_empty_distribution() {
        let entropy = sequence_entropy_bits(&HashMap::new());
        assert_eq!(entropy, 0.0);
    }

    #[test]
    fn test_maximum_observable_entropy_accounts_for_sample_size() {
        assert_eq!(
            maximum_observable_entropy_bits(16, 10_000),
            Some(10_000_f64.log2())
        );
        assert_eq!(maximum_observable_entropy_bits(2, 10_000), Some(4.0));
        assert_eq!(maximum_observable_entropy_bits(16, 0), None);

        let five_reads_one_base = maximum_observable_entropy_bits(1, 5).unwrap();
        assert!((five_reads_one_base - 1.9219280948873623).abs() < 1e-12);
    }
}
