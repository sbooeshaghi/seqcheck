use crate::context::{filter_regions_by_sequence_type, LoadedInputs};
use crate::report::{
    input_check_result, top_sequences, AssessmentType, AtomicResult, Report, ResultBuilder,
};
use crate::scan::{extract_region, run_collector, FastqCollector, FastqRecord};
use crate::sequence::{format_signed_offset, is_concrete_dna};
use crate::CommonMetricArgs;
use anyhow::{ensure, Result};
use std::collections::{BTreeMap, HashMap};

const DNA_BITS_PER_BASE: f64 = 2.0;
const TOP_SEQUENCE_LIMIT: usize = 10;
const DEFAULT_RANDOM_LIMIT: u32 = 5_000_000;
const LOCALIZATION_OFFSETS: [i64; 5] = [-2, -1, 0, 1, 2];

#[derive(Debug, clap::Args)]
pub struct RandomArgs {
    #[command(flatten)]
    pub limits: RandomLimits,
    #[command(flatten)]
    pub common: CommonMetricArgs,
}

#[derive(Debug, clap::Args)]
pub struct RandomLimits {
    #[arg(long, default_value_t = DEFAULT_RANDOM_LIMIT, value_parser = clap::value_parser!(u32).range(1..),
        help = "Limit distinct sequences across random regions and offset windows per input; fail rather than approximate diversity")]
    pub max_random_sequences: u32,
}

#[derive(Debug, Clone, Default)]
struct RandomRegionState {
    covered_count: usize,
    short_read_count: usize,
    sequences: HashMap<String, usize>,
    offset_canonical_sequences: BTreeMap<i64, HashMap<String, usize>>,
    offset_covered_counts: [usize; 5],
    ambiguous_sequence_count: usize,
}

pub(crate) struct RandomCollector {
    remaining: usize,
    file_id: String,
    read_id: String,
    regions: Vec<seqspec::region::RegionCoordinate>,
    state: Vec<RandomRegionState>,
}

pub fn run(args: &RandomArgs) -> Result<()> {
    let loaded = args.common.input.load()?;
    let mut report = Report::new(
        "random",
        loaded.spec_source.clone(),
        &args.common.input.modality,
        args.common.input.n_reads,
    );
    report.results.push(input_check_result(&loaded.input_check));
    report.results.extend(collect_with_limit(
        &loaded,
        args.common.input.n_reads,
        args.limits.max_random_sequences,
    )?);

    args.common.write_report(&report)
}

pub fn collect_results(loaded: &LoadedInputs, n_reads: usize) -> Result<Vec<AtomicResult>> {
    collect_with_limit(loaded, n_reads, DEFAULT_RANDOM_LIMIT)
}

fn collect_with_limit(
    loaded: &LoadedInputs,
    n_reads: usize,
    limit: u32,
) -> Result<Vec<AtomicResult>> {
    let mut results = Vec::new();

    for input in &loaded.inputs {
        results.extend(run_collector(
            input,
            n_reads,
            RandomCollector::new(input, limit),
        )?);
    }

    Ok(results)
}

impl RandomCollector {
    pub(crate) fn new(input: &crate::context::ResolvedInput, limit: u32) -> Self {
        let regions = filter_regions_by_sequence_type(input, "random");
        Self {
            remaining: limit as usize,
            file_id: input.file_id(),
            read_id: input.read.read_id.clone(),
            state: vec![RandomRegionState::default(); regions.len()],
            regions,
        }
    }
}

fn count_sequence(
    counts: &mut HashMap<String, usize>,
    sequence: &str,
    remaining: &mut usize,
) -> Result<()> {
    if let Some(count) = counts.get_mut(sequence) {
        *count += 1;
    } else {
        ensure!(*remaining > 0, "exceeded --max-random-sequences for this input; reduce -n, use reservoir sampling, or raise the limit");
        *remaining -= 1;
        counts.insert(sequence.to_owned(), 1);
    }
    Ok(())
}

impl FastqCollector for RandomCollector {
    type Output = Vec<AtomicResult>;

    fn observe(&mut self, record: FastqRecord<'_>) -> Result<()> {
        let sequence = record.sequence.to_ascii_uppercase();
        for (idx, region) in self.regions.iter().enumerate() {
            for (offset_index, offset) in LOCALIZATION_OFFSETS.into_iter().enumerate() {
                let start = region.start + offset;
                let stop = region.stop + offset;
                let (Ok(start), Ok(stop)) = (usize::try_from(start), usize::try_from(stop)) else {
                    continue;
                };
                let Some(observed) = sequence.get(start..stop) else {
                    continue;
                };
                self.state[idx].offset_covered_counts[offset_index] += 1;
                if offset != 0 && is_concrete_dna(observed) {
                    count_sequence(
                        self.state[idx]
                            .offset_canonical_sequences
                            .entry(offset)
                            .or_default(),
                        observed,
                        &mut self.remaining,
                    )?;
                }
            }
            match extract_region(&sequence, region) {
                Some(observed) => {
                    self.state[idx].covered_count += 1;
                    count_sequence(
                        &mut self.state[idx].sequences,
                        &observed,
                        &mut self.remaining,
                    )?;
                    if !is_concrete_dna(&observed) {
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
    let canonical_sequences = state
        .sequences
        .iter()
        .filter(|(sequence, _)| is_concrete_dna(sequence))
        .map(|(sequence, count)| (sequence, *count))
        .collect::<HashMap<_, _>>();
    let canonical_sequence_count = canonical_sequences.values().copied().sum::<usize>();
    let sequence_entropy_bits =
        (canonical_sequence_count > 0).then(|| sequence_entropy_bits(&canonical_sequences));
    let max_observable_entropy_bits =
        maximum_observable_entropy_bits(region_len, canonical_sequence_count);
    let uniform_expected_entropy_bits =
        uniform_expected_plugin_entropy_bits(region_len, canonical_sequence_count);
    let sequence_entropy_fraction = sequence_entropy_bits
        .zip(max_observable_entropy_bits)
        .and_then(|(entropy, maximum)| (maximum > 0.0).then(|| entropy / maximum));
    let sequence_entropy_uniform_ratio = sequence_entropy_bits
        .zip(uniform_expected_entropy_bits)
        .and_then(|(entropy, expected)| (expected > 0.0).then(|| entropy / expected));
    let sequence_entropy_fraction_by_offset = LOCALIZATION_OFFSETS
        .into_iter()
        .map(|offset| {
            let value = if offset == 0 {
                sequence_entropy_fraction
            } else {
                state
                    .offset_canonical_sequences
                    .get(&offset)
                    .and_then(|sequences| {
                        normalized_sequence_entropy_fraction(region_len, sequences)
                    })
            };
            (format_signed_offset(offset), value)
        })
        .collect::<Vec<_>>();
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
        "Largest plug-in Shannon entropy possible for any count allocation at this sample size, capped by the sequence space.",
        max_observable_entropy_bits,
        Some("bits"),
    );
    let uniform_expected_entropy_id = result.observed_scalar(
        "uniform_expected_entropy_bits",
        "Expected plug-in Shannon entropy under an explicit uniform independent-sampling reference, using a first-order finite-sample approximation in densely sampled spaces; random seqspec regions do not themselves declare this distribution.",
        uniform_expected_entropy_bits,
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
        "Observed plug-in Shannon entropy divided by its finite-sample upper bound; one means the observed counts are as even as possible, not that uniform sampling was expected.",
        sequence_entropy_fraction,
        Some("fraction"),
    );
    let entropy_uniform_ratio_id = result.observed_scalar(
        "sequence_entropy_uniform_ratio",
        "Observed plug-in Shannon entropy divided by its expected value under the explicit uniform independent-sampling reference.",
        sequence_entropy_uniform_ratio,
        Some("ratio"),
    );
    let entropy_offset_id = result.observed_series(
        "sequence_entropy_fraction_by_offset",
        "Plug-in sequence entropy divided by its finite-sample upper bound for candidate windows at offsets from the declared random-region coordinates.",
        sequence_entropy_fraction_by_offset,
        Some("fraction"),
    );
    let offset_counts_id = result.observed_records(
        "entropy_window_counts",
        "Covered and canonical observation counts for each entropy offset. Undefined fractions are null, not zero, and different offsets may use different reads.",
        LOCALIZATION_OFFSETS.into_iter().enumerate().map(|(index, offset)| {
            let canonical_count = if offset == 0 { canonical_sequence_count } else {
                state.offset_canonical_sequences.get(&offset).map(|sequences| sequences.values().sum()).unwrap_or(0)
            };
            serde_json::json!({"offset": offset, "covered_count": state.offset_covered_counts[index], "canonical_count": canonical_count})
        }).collect::<Vec<_>>(),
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
        uniform_expected_entropy_id,
        entropy_id,
        entropy_fraction_id,
        entropy_uniform_ratio_id,
        entropy_offset_id,
        offset_counts_id,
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
            |value| format!("{value:.4} of the finite-sample upper bound"),
        );
        let uniform_description = sequence_entropy_uniform_ratio.map_or_else(
            || "undefined".to_string(),
            |value| format!("{value:.4} of the uniform-sampling reference"),
        );
        result.assessment(
            AssessmentType::Interpretation,
            "random_sequence_diversity",
            format!(
                "Region '{}' has {} distinct sequences among {} covered reads, including {} canonical sequences used for entropy; its entropy is {} and {}.",
                region.region.region_id,
                state.sequences.len(),
                state.covered_count,
                canonical_sequence_count,
                entropy_description,
                uniform_description
            ),
            vec![region_id, max_entropy_id],
            observed_ids,
        );
    }

    result.build()
}

fn sequence_entropy_bits<K>(sequences: &HashMap<K, usize>) -> f64 {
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

fn normalized_sequence_entropy_fraction(
    region_len: usize,
    sequences: &HashMap<String, usize>,
) -> Option<f64> {
    let sequence_count = sequences.values().copied().sum::<usize>();
    let maximum = maximum_observable_entropy_bits(region_len, sequence_count)?;
    (maximum > 0.0).then(|| sequence_entropy_bits(sequences) / maximum)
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

/// Expected plug-in entropy for independent uniform draws from `4^region_len` strings.
///
/// Sparse sequence spaces use the exact expected occupancy counts. Dense spaces use
/// the first-order finite-sample bias, which is accurate once there are at least 20
/// observations per possible sequence.
fn uniform_expected_plugin_entropy_bits(region_len: usize, covered_count: usize) -> Option<f64> {
    if covered_count == 0 {
        return None;
    }
    if region_len == 0 || covered_count == 1 {
        return Some(0.0);
    }

    let log2_space = region_len as f64 * DNA_BITS_PER_BASE;
    let sequence_space = log2_space.exp2();
    if sequence_space.is_finite() && covered_count as f64 / sequence_space >= 20.0 {
        let bias = (sequence_space - 1.0) / (2.0 * covered_count as f64 * std::f64::consts::LN_2);
        return Some((log2_space - bias).max(0.0));
    }

    let probability = if sequence_space.is_finite() {
        1.0 / sequence_space
    } else {
        0.0
    };
    let mut expected_categories =
        covered_count as f64 * (1.0 - probability).powf((covered_count - 1) as f64);
    let mut expected_entropy = 0.0;
    let limit = covered_count.min(512);
    for count in 1..=limit {
        let frequency = count as f64 / covered_count as f64;
        expected_entropy -= expected_categories * frequency * frequency.log2();
        if count == limit {
            break;
        }
        expected_categories *=
            (covered_count - count) as f64 / (count + 1) as f64 * probability / (1.0 - probability);
    }
    Some(expected_entropy.min(log2_space))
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
        let entropy = sequence_entropy_bits(&HashMap::<String, usize>::new());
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

    #[test]
    fn test_uniform_expected_entropy_accounts_for_collisions() {
        let expected = uniform_expected_plugin_entropy_bits(1, 5).unwrap();
        let upper = maximum_observable_entropy_bits(1, 5).unwrap();
        assert!(expected > 1.0);
        assert!(expected < upper);

        let dense = uniform_expected_plugin_entropy_bits(1, 10_000).unwrap();
        let first_order = 2.0 - 3.0 / (20_000.0 * std::f64::consts::LN_2);
        assert!((dense - first_order).abs() < 1e-12);

        assert_eq!(uniform_expected_plugin_entropy_bits(16, 1), Some(0.0));
        assert_eq!(uniform_expected_plugin_entropy_bits(16, 0), None);
    }
}
