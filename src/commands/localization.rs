use crate::report::ResultBuilder;
use crate::sequence::{closest_offset, format_signed_offset};
use std::collections::BTreeMap;

#[derive(Debug, Clone, Default)]
pub(super) struct HitCounts {
    pub offset_histogram: BTreeMap<i64, usize>,
    pub read_offset_histogram: BTreeMap<i64, usize>,
    pub absent_count: usize,
    pub multi_hit_count: usize,
}

impl HitCounts {
    fn observe(&mut self, hits: &[usize], expected_start: i64) {
        if hits.is_empty() {
            self.absent_count += 1;
            return;
        }
        self.multi_hit_count += usize::from(hits.len() > 1);
        let offsets = hits
            .iter()
            .map(|&hit| {
                i64::try_from(hit).expect("FASTQ position must fit in i64") - expected_start
            })
            .collect::<Vec<_>>();
        let nearest = closest_offset(&offsets).expect("nonempty hit collection");
        *self.read_offset_histogram.entry(nearest).or_default() += 1;
        for offset in offsets {
            *self.offset_histogram.entry(offset).or_default() += 1;
        }
    }
}

#[derive(Debug, Clone, Default)]
pub(super) struct LocalizationCounts {
    pub expected: HitCounts,
    reverse_complement: HitCounts,
    // Expected only, reverse complement only, both, neither. One state per read.
    orientation_counts: [usize; 4],
}

impl LocalizationCounts {
    pub fn observe(&mut self, expected: &[usize], opposite: &[usize], start: i64) {
        self.expected.observe(expected, start);
        self.reverse_complement.observe(opposite, start);
        let state = match (expected.is_empty(), opposite.is_empty()) {
            (false, true) => 0,
            (true, false) => 1,
            (false, false) => 2,
            (true, true) => 3,
        };
        self.orientation_counts[state] += 1;
    }

    pub fn append_orientation_metrics(&self, result: &mut ResultBuilder) {
        result.observed_records(
            "orientation_match_counts",
            "Read counts by exact-hit presence anywhere in the read, relative to the seqspec read orientation. Each read contributes once. Both means sequence evidence supports both orientations, not a unique orientation assignment.",
            ["expected_only", "reverse_complement_only", "both", "neither"]
                .iter()
                .zip(self.orientation_counts)
                .map(|(orientation, count)| serde_json::json!({"orientation": orientation, "count": count}))
                .collect::<Vec<_>>(),
        );
        result.observed_series(
            "reverse_complement_offset_histogram",
            "All exact-hit offsets for the reverse complement of the expected read-oriented sequence or barcode list. Offsets use original FASTQ coordinates minus the expected region start; a read may contribute at multiple offsets and in both orientations.",
            self.reverse_complement.offset_histogram.iter()
                .map(|(offset, count)| (format_signed_offset(*offset), *count)),
            Some("count"),
        );
        result.observed_series(
            "reverse_complement_read_offset_histogram",
            "Each read's closest reverse-complement exact-hit offset in original FASTQ coordinates, relative to the expected region start. Each read contributes at most once; equal-distance ties use the earlier hit. This need not be a unique location.",
            self.reverse_complement.read_offset_histogram.iter()
                .map(|(offset, count)| (format_signed_offset(*offset), *count)),
            Some("count"),
        );
        result.observed_scalar(
            "reverse_complement_multi_hit_count",
            "Number of sampled reads with reverse-complement exact hits at more than one position.",
            self.reverse_complement.multi_hit_count,
            Some("count"),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_hits_are_counted_but_each_read_has_one_nearest_hit_per_orientation() {
        let mut counts = LocalizationCounts::default();
        counts.observe(&[2, 4, 6], &[6, 2], 4);
        counts.observe(&[], &[], 4);
        assert_eq!(
            counts.expected.offset_histogram,
            BTreeMap::from([(-2, 1), (0, 1), (2, 1)])
        );
        assert_eq!(
            counts.expected.read_offset_histogram,
            BTreeMap::from([(0, 1)])
        );
        assert_eq!(
            counts.reverse_complement.read_offset_histogram,
            BTreeMap::from([(-2, 1)])
        );
        assert_eq!(counts.expected.multi_hit_count, 1);
        assert_eq!(counts.reverse_complement.multi_hit_count, 1);
        assert_eq!(counts.expected.absent_count, 1);
        assert_eq!(counts.reverse_complement.absent_count, 1);
        assert_eq!(counts.orientation_counts, [0, 0, 1, 1]);
    }

    #[test]
    fn orientation_states_partition_reads_including_symmetric_sequences() {
        let mut counts = LocalizationCounts::default();
        counts.observe(&[3], &[], 3);
        counts.observe(&[], &[3], 3);
        counts.observe(&[3], &[3], 3);
        counts.observe(&[], &[], 3);
        assert_eq!(counts.orientation_counts, [1, 1, 1, 1]);
    }
}
