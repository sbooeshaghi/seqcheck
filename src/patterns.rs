//! Mechanical patterns supported by exact fixed anchors, not edit histories.
use crate::structure::{Localization, Orientation, RegionStructure};
use serde::Serialize;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, clap::ValueEnum)]
#[serde(rename_all = "snake_case")]
#[clap(rename_all = "snake_case")]
pub enum PatternKind {
    CommonOffset,
    ReflectedReverseComplement,
    AnchorOrderChange,
    MixedOrientation,
    AnchorSpacingChange,
}

impl PatternKind {
    pub fn compatible_operators(self) -> &'static [&'static str] {
        match self {
            Self::CommonOffset => &[
                "ERR:operator:projection_start_shift",
                "ERR:operator:sequence_insertion",
                "ERR:operator:sequence_deletion",
            ],
            Self::ReflectedReverseComplement => &["ERR:operator:orientation_reversal"],
            Self::AnchorOrderChange => &["ERR:operator:region_permutation"],
            Self::MixedOrientation => &["ERR:operator:region_orientation_flip"],
            Self::AnchorSpacingChange => &[
                "ERR:operator:sequence_insertion",
                "ERR:operator:sequence_deletion",
                "ERR:operator:region_insertion",
                "ERR:operator:region_deletion",
            ],
        }
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct AnchorHit {
    pub region_id: String,
    pub expected_start: i64,
    pub observed_start: usize,
    pub observed_stop: usize,
    pub orientation: Orientation,
}

#[derive(Debug, Serialize)]
pub struct Pattern {
    pub kind: PatternKind,
    pub anchors: Vec<AnchorHit>,
    pub compatible_operators: &'static [&'static str],
    #[serde(skip_serializing_if = "Option::is_none")]
    pub offset: Option<i64>,
}

pub fn interpret(regions: &[RegionStructure], read_length: usize) -> Vec<Pattern> {
    let mut anchors: Vec<_> = regions
        .iter()
        .filter(|r| r.sequence_type == "fixed" && r.expected_stop > r.expected_start)
        .collect();
    anchors.sort_by_key(|r| (r.expected_start, r.expected_stop));
    if anchors.len() < 2 {
        return vec![];
    }
    // Repeated, palindromic and absent fixed anchors do not establish a structure.
    let Some(hits): Option<Vec<_>> = anchors
        .iter()
        .map(|r| match &r.localization {
            Localization::Unique {
                offset,
                orientation,
            } => Some(AnchorHit {
                region_id: r.region_id.clone(),
                expected_start: r.expected_start,
                observed_start: usize::try_from(r.expected_start + offset).ok()?,
                observed_stop: usize::try_from(r.expected_stop + offset).ok()?,
                orientation: orientation.clone(),
            }),
            _ => None,
        })
        .collect()
    else {
        return vec![];
    };
    if hits.iter().any(|h| h.observed_stop > read_length) {
        return vec![];
    }
    let forward = hits.iter().all(|h| h.orientation == Orientation::Expected);
    let reverse = hits
        .iter()
        .all(|h| h.orientation == Orientation::ReverseComplement);
    let reflected = reverse
        && anchors.iter().zip(&hits).all(|(r, h)| {
            r.expected_stop <= read_length as i64
                && h.observed_start == read_length - r.expected_stop as usize
        });
    let mut kinds = Vec::new();
    if reflected {
        kinds.push((PatternKind::ReflectedReverseComplement, None));
    }
    let offset = hits[0].observed_start as i64 - hits[0].expected_start;
    if forward
        && offset != 0
        && hits
            .iter()
            .all(|h| h.observed_start as i64 - h.expected_start == offset)
    {
        kinds.push((PatternKind::CommonOffset, Some(offset)));
    }
    let nonoverlap = hits.iter().enumerate().all(|(i, a)| {
        hits[i + 1..]
            .iter()
            .all(|b| a.observed_stop <= b.observed_start || b.observed_stop <= a.observed_start)
    });
    if nonoverlap {
        if forward
            && hits
                .windows(2)
                .any(|w| w[0].observed_start > w[1].observed_start)
        {
            kinds.push((PatternKind::AnchorOrderChange, None));
        }
        if !forward && !reverse {
            kinds.push((PatternKind::MixedOrientation, None));
        }
        // Spacing is a separate observation; it can coexist with a regional flip.
        if !reverse
            && hits
                .windows(2)
                .all(|w| w[0].observed_stop <= w[1].observed_start)
            && hits.windows(2).any(|w| {
                w[1].observed_start as i64 - w[0].observed_start as i64
                    != w[1].expected_start - w[0].expected_start
            })
        {
            kinds.push((PatternKind::AnchorSpacingChange, None));
        }
    }
    kinds
        .into_iter()
        .map(|(kind, offset)| Pattern {
            kind,
            anchors: hits.clone(),
            compatible_operators: kind.compatible_operators(),
            offset,
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::measure::SequenceEvidence;

    fn region(
        id: &str,
        start: i64,
        stop: i64,
        forward: &[usize],
        reverse: &[usize],
    ) -> RegionStructure {
        RegionStructure::new(
            id,
            "fixed",
            start,
            stop,
            &SequenceEvidence {
                observed: None,
                matches: None,
                expected_hits: forward.to_vec(),
                reverse_complement_hits: reverse.to_vec(),
            },
        )
    }

    #[test]
    fn mixed_orientation_and_spacing_are_separate_observations() {
        let regions = vec![
            region("linker-2", 18, 48, &[18], &[]),
            region("linker-1", 56, 78, &[], &[58]),
        ];
        let patterns = interpret(&regions, 86);
        assert_eq!(
            patterns.iter().map(|p| p.kind).collect::<Vec<_>>(),
            vec![
                PatternKind::MixedOrientation,
                PatternKind::AnchorSpacingChange
            ]
        );
        assert_eq!(patterns[0].anchors[1].observed_stop, 80);
        assert_eq!(
            patterns[0].anchors[1].orientation,
            Orientation::ReverseComplement
        );
        let nominal_flip = vec![regions[0].clone(), region("linker-1", 56, 78, &[], &[56])];
        assert_eq!(interpret(&nominal_flip, 86).len(), 1);
    }

    #[test]
    fn missing_repeated_and_palindromic_anchors_remain_unclassified() {
        let anchor = region("a", 0, 4, &[0], &[]);
        for uncertain in [
            region("b", 8, 12, &[], &[]),
            region("b", 8, 12, &[8, 12], &[]),
            region("b", 8, 12, &[8], &[8]),
        ] {
            assert!(interpret(&[anchor.clone(), uncertain], 20).is_empty());
        }
    }

    #[test]
    fn overlapping_hits_do_not_establish_rearrangements() {
        assert!(interpret(
            &[region("a", 0, 8, &[0], &[]), region("b", 8, 12, &[], &[4])],
            20
        )
        .is_empty());
        assert!(interpret(
            &[region("a", 0, 8, &[2], &[]), region("b", 8, 12, &[0], &[])],
            20
        )
        .is_empty());
    }

    #[test]
    fn whole_read_reflection_uses_region_ends_and_not_just_reverse_hits() {
        let a = region("a", 0, 4, &[], &[16]);
        let b = region("b", 8, 14, &[], &[6]);
        assert_eq!(
            interpret(&[a.clone(), b], 20)[0].kind,
            PatternKind::ReflectedReverseComplement
        );
        assert!(interpret(&[a, region("b", 8, 14, &[], &[5])], 20).is_empty());
    }

    #[test]
    fn nominal_order_is_independent_of_input_vector_order() {
        let a = region("a", 0, 4, &[1], &[]);
        let b = region("b", 8, 12, &[9], &[]);
        let patterns = interpret(&[b, a], 20);
        assert_eq!(patterns.len(), 1);
        assert_eq!(patterns[0].kind, PatternKind::CommonOffset);
        assert_eq!(patterns[0].offset, Some(1));
    }

    #[test]
    fn compatible_operations_exist_in_registry() {
        let registry: serde_json::Value =
            serde_json::from_str(include_str!("../registry/mechanical_errors.json")).unwrap();
        for kind in [
            PatternKind::CommonOffset,
            PatternKind::ReflectedReverseComplement,
            PatternKind::AnchorOrderChange,
            PatternKind::MixedOrientation,
            PatternKind::AnchorSpacingChange,
        ] {
            for id in kind.compatible_operators() {
                assert!(registry["operators"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .any(|o| o["id"] == *id));
            }
        }
    }
}
