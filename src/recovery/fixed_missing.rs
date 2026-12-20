//! Spec-based N imputation, not recovery of observed base calls or unknown identity.

use super::{
    rejected, Constraint, Edit, Reconstruction, RecoveryDecision, RecoveryDesign, RecoveryType,
    Region, Rejection,
};
use crate::sequence::{is_concrete_dna, reverse_complement_sequence};
use anyhow::Result;
use std::collections::BTreeSet;

impl RecoveryDesign {
    pub(super) fn recover_fixed_missing(
        &self,
        sequence: &str,
        quality: &str,
    ) -> Result<RecoveryDecision> {
        let normalized = sequence.to_ascii_uppercase();
        if !normalized.bytes().all(|b| b"ACGTN".contains(&b)) {
            return Ok(rejected(Rejection::NonCanonical));
        }
        if sequence.len() != self.length {
            return Ok(rejected(Rejection::NoCandidate));
        }
        let mut masked = vec![false; self.regions.len()];
        let mut corrected = sequence.as_bytes().to_vec();
        let mut qualities = quality.as_bytes().to_vec();
        let mut edits = Vec::new();
        for (i, r) in self.regions.iter().enumerate() {
            let observed = &normalized[r.start..r.stop];
            if !observed.contains('N') {
                continue;
            }
            let Constraint::Fixed(expected) = &r.constraint else {
                // No onlist lookup, consensus, or UMI guessing for unknown calls.
                return Ok(rejected(Rejection::NonCanonical));
            };
            if !r.full {
                return Ok(rejected(Rejection::InsufficientFixedSupport));
            }
            masked[i] = true;
            for (offset, base) in observed.bytes().enumerate() {
                if base == b'N' {
                    let pos = r.start + offset;
                    corrected[pos] = expected.as_bytes()[offset];
                    qualities[pos] = b'!';
                    edits.push(Edit {
                        kind: RecoveryType::FixedMissing,
                        region_id: Some(r.id.clone()),
                        input_interval: [pos, pos + 1],
                        output_interval: [pos, pos + 1],
                    });
                }
            }
        }
        let corrected = String::from_utf8(corrected)?;
        if edits.is_empty() || !self.matches(&corrected.to_ascii_uppercase()) {
            return Ok(rejected(Rejection::NoCandidate));
        }
        if let Err(original_reason) = self.unmasked_neighbor_support(&normalized, &masked) {
            match self.joint_fixed_support(&normalized, &masked) {
                Ok(()) => {}
                Err(Rejection::InsufficientFixedSupport) => return Ok(rejected(original_reason)),
                Err(reason) => return Ok(rejected(reason)),
            }
        }
        Ok(RecoveryDecision {
            rejection: None,
            reconstruction: Some(Reconstruction {
                sequence: corrected,
                quality: String::from_utf8(qualities)?,
                types: BTreeSet::from([RecoveryType::FixedMissing]),
                explanations: vec![edits],
            }),
        })
    }

    fn unmasked_neighbor_support(
        &self,
        sequence: &str,
        masked: &[bool],
    ) -> std::result::Result<(), Rejection> {
        let supports = |i: usize| {
            !masked[i]
                && self.regions[i].full
                && !matches!(self.regions[i].constraint, Constraint::Random)
        };
        let mut i = 0;
        while i < self.regions.len() {
            if !masked[i] {
                i += 1;
                continue;
            }
            let first = i;
            while i < self.regions.len() && masked[i] {
                i += 1;
            }
            let end = i;
            let mut left = first;
            while left > 0 && supports(left - 1) {
                left -= 1;
            }
            let mut right = end;
            while right < self.regions.len() && supports(right) {
                right += 1;
            }
            let mut support_bases = 0;
            for (start, stop, boundary) in [
                (left, first, first == 0),
                (end, right, end == self.regions.len()),
            ] {
                if start == stop {
                    if !boundary {
                        return Err(Rejection::InsufficientFixedSupport);
                    }
                    continue;
                }
                let block = &self.regions[start..stop];
                let width = block.last().unwrap().stop - block[0].start;
                if width < 8 {
                    return Err(Rejection::InsufficientFixedSupport);
                }
                support_bases += width;
                if !unique_support(sequence, block) {
                    return Err(Rejection::Ambiguous);
                }
            }
            if support_bases < 16 {
                return Err(Rejection::InsufficientFixedSupport);
            }
        }
        Ok(())
    }

    fn joint_fixed_support(
        &self,
        sequence: &str,
        masked: &[bool],
    ) -> std::result::Result<(), Rejection> {
        let full_constrained = |r: &Region| r.full && !matches!(r.constraint, Constraint::Random);
        let mut index = 0;
        while index < self.regions.len() {
            if !full_constrained(&self.regions[index]) {
                index += 1;
                continue;
            }
            let first = index;
            while index < self.regions.len() && full_constrained(&self.regions[index]) {
                index += 1;
            }
            if !masked[first..index].iter().any(|&m| m) {
                continue;
            }
            let block = &self.regions[first..index];
            let mut segments = Vec::new();
            let mut supporting_regions = 0;
            for r in block {
                if !matches!(r.constraint, Constraint::Fixed(_)) {
                    continue;
                }
                let before = segments.len();
                let mut start = r.start;
                for stop in r.start..=r.stop {
                    if stop == r.stop || sequence.as_bytes()[stop] == b'N' {
                        if stop - start >= 12 {
                            segments.push((start, stop));
                        }
                        start = stop + 1;
                    }
                }
                supporting_regions += usize::from(segments.len() > before);
            }
            if supporting_regions < 2 {
                return Err(Rejection::InsufficientFixedSupport);
            }
            let left = segments[0].0;
            let right = segments.last().unwrap().1;
            // Outside the observed span, permit extension only to a read boundary,
            // through full constrained regions. Never infer across unknown sequence.
            for pos in block[0].start..block.last().unwrap().stop {
                if sequence.as_bytes()[pos] == b'N'
                    && ((pos < left && block[0].start != 0)
                        || (pos >= right && block.last().unwrap().stop != self.length))
                {
                    return Err(Rejection::InsufficientFixedSupport);
                }
            }
            if !unique_joint_segments(sequence, &segments) {
                return Err(Rejection::Ambiguous);
            }
        }
        Ok(())
    }
}

fn unique_joint_segments(sequence: &str, segments: &[(usize, usize)]) -> bool {
    let left = segments[0].0;
    let right = segments.last().unwrap().1;
    let reverse = segments
        .iter()
        .map(|&(start, stop)| reverse_complement_sequence(&sequence[start..stop]))
        .collect::<Vec<_>>();
    let mut placements = 0;
    for pos in 0..=sequence.len() - (right - left) {
        for reversed in [false, true] {
            let matches = segments.iter().enumerate().all(|(i, &(start, stop))| {
                let offset = if reversed { right - stop } else { start - left };
                let expected = if reversed {
                    &reverse[i]
                } else {
                    &sequence[start..stop]
                };
                &sequence[pos + offset..pos + offset + stop - start] == expected
            });
            if matches {
                if reversed || pos != left {
                    return false;
                }
                placements += 1;
            }
        }
    }
    placements == 1
}

fn unique_support(sequence: &str, regions: &[Region]) -> bool {
    let start = regions[0].start;
    let width = regions.last().unwrap().stop - start;
    let matches = |word: &str| {
        regions
            .iter()
            .all(|r| r.constraint.matches(&word[r.start - start..r.stop - start]))
    };
    let mut placements = 0;
    for pos in 0..=sequence.len() - width {
        let word = &sequence[pos..pos + width];
        if !is_concrete_dna(word) {
            continue;
        }
        for (reverse, candidate) in [
            (false, word.to_string()),
            (true, reverse_complement_sequence(word)),
        ] {
            if matches(&candidate) {
                if reverse || pos != start {
                    return false;
                }
                placements += 1;
            }
        }
    }
    placements == 1
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::recovery::RecoveryPolicy;
    use std::collections::HashSet;

    const BARCODE: &str = "GGCCTCACTTGGTCCA";
    fn design(parts: Vec<(usize, Constraint)>) -> RecoveryDesign {
        let mut pos = 0;
        let regions = parts
            .into_iter()
            .enumerate()
            .map(|(i, (length, constraint))| {
                let start = pos;
                pos += length;
                Region {
                    id: format!("r{i}"),
                    start,
                    stop: pos,
                    full: true,
                    constraint,
                }
            })
            .collect();
        RecoveryDesign {
            length: pos,
            regions,
        }
    }
    fn barcode(seq: &str) -> Constraint {
        Constraint::Onlist(HashSet::from([seq.into()]).into())
    }
    fn edge() -> RecoveryDesign {
        design(vec![
            (8, Constraint::Fixed("CAGACGCG".into())),
            (16, barcode(BARCODE)),
        ])
    }
    fn run(d: &RecoveryDesign, seq: &str) -> RecoveryDecision {
        d.recover(
            seq,
            &"I".repeat(seq.len()),
            &RecoveryPolicy {
                types: BTreeSet::from([RecoveryType::FixedMissing]),
                max_substitutions: 1,
                max_prefix: 12,
            },
        )
        .unwrap()
    }

    #[test]
    fn edge_full_missing_linker_is_inferred_with_q0() {
        let d = edge();
        let seq = format!("NNNNNNNN{BARCODE}");
        let r = run(&d, &seq).reconstruction.unwrap();
        assert_eq!(r.sequence, format!("CAGACGCG{BARCODE}"));
        assert_eq!(r.quality, format!("!!!!!!!!{}", "I".repeat(16)));
        assert_eq!(r.explanations[0].len(), 8);
    }
    #[test]
    fn partial_ns_preserve_known_calls_case_and_quality() {
        let r = run(&edge(), &format!("caNacNcN{}", BARCODE.to_lowercase()))
            .reconstruction
            .unwrap();
        assert_eq!(r.sequence, format!("caGacGcG{}", BARCODE.to_lowercase()));
        assert_eq!(&r.quality[..8], "II!II!I!");
    }
    #[test]
    fn barcode_and_umi_ns_or_other_ambiguity_are_never_filled() {
        assert_eq!(
            run(&edge(), "NNNNNNNNNGCCTCACTTGGTCCA").rejection,
            Some(Rejection::NonCanonical)
        );
        let d = design(vec![
            (8, Constraint::Fixed("CAGACGCG".into())),
            (16, barcode(BARCODE)),
            (4, Constraint::Random),
        ]);
        assert_eq!(
            run(&d, &format!("NNNNNNNN{BARCODE}AANA")).rejection,
            Some(Rejection::NonCanonical)
        );
        assert_eq!(
            run(&edge(), &format!("RNNNNNNN{BARCODE}")).rejection,
            Some(Rejection::NonCanonical)
        );
    }
    #[test]
    fn known_mismatch_offlist_and_wrong_length_are_not_composed() {
        assert_eq!(
            run(&edge(), &format!("ANNNNNNN{BARCODE}")).rejection,
            Some(Rejection::NoCandidate)
        );
        assert_eq!(
            run(&edge(), "NNNNNNNNAGCCTCACTTGGTCCA").rejection,
            Some(Rejection::NoCandidate)
        );
        assert_eq!(
            run(&edge(), &format!("NNNNNNN{BARCODE}")).rejection,
            Some(Rejection::NoCandidate)
        );
    }
    #[test]
    fn internal_missing_fixed_requires_two_sided_support() {
        let d = design(vec![
            (8, barcode("GGCCTCAC")),
            (4, Constraint::Fixed("ACGT".into())),
            (8, barcode("TTGGTCCA")),
        ]);
        assert!(run(&d, "GGCCTCACNNNNTTGGTCCA").reconstruction.is_some());
        let d = design(vec![
            (8, Constraint::Random),
            (4, Constraint::Fixed("ACGT".into())),
            (16, barcode(BARCODE)),
        ]);
        assert_eq!(
            run(&d, &format!("AAAAAAAA NNNN{BARCODE}").replace(' ', "")).rejection,
            Some(Rejection::InsufficientFixedSupport)
        );
    }
    #[test]
    fn weak_partial_or_unanchored_context_is_not_enough() {
        let d = design(vec![
            (8, Constraint::Fixed("CAGACGCG".into())),
            (8, barcode("GGCCTCAC")),
        ]);
        assert_eq!(
            run(&d, "NNNNNNNNGGCCTCAC").rejection,
            Some(Rejection::InsufficientFixedSupport)
        );
        let d = design(vec![(8, Constraint::Fixed("CAGACGCG".into()))]);
        assert_eq!(
            run(&d, "NNNNNNNN").rejection,
            Some(Rejection::InsufficientFixedSupport)
        );
        let mut d = edge();
        d.regions[0].full = false;
        assert_eq!(
            run(&d, &format!("NNNNNNNN{BARCODE}")).rejection,
            Some(Rejection::InsufficientFixedSupport)
        );
    }
    #[test]
    fn repeated_or_reverse_compatible_support_is_ambiguous() {
        let mut d = edge();
        if let Constraint::Onlist(entries) = &mut d.regions[1].constraint {
            std::sync::Arc::make_mut(entries).insert(reverse_complement_sequence(BARCODE));
        }
        assert_eq!(
            run(&d, &format!("NNNNNNNN{BARCODE}")).rejection,
            Some(Rejection::Ambiguous)
        );
        let d = design(vec![
            (8, Constraint::Fixed("CAGACGCG".into())),
            (16, barcode(BARCODE)),
            (16, Constraint::Random),
        ]);
        assert_eq!(
            run(&d, &format!("NNNNNNNN{BARCODE}{BARCODE}")).rejection,
            Some(Rejection::Ambiguous)
        );
    }
    #[test]
    fn default_remains_noncanonical_and_exact_matches_stay_unchanged() {
        let d = edge();
        let seq = format!("NNNNNNNN{BARCODE}");
        let p = RecoveryPolicy {
            types: BTreeSet::from([RecoveryType::Perfect, RecoveryType::Substitution]),
            max_substitutions: 1,
            max_prefix: 12,
        };
        assert_eq!(
            d.recover(&seq, &"I".repeat(24), &p).unwrap().rejection,
            Some(Rejection::NonCanonical)
        );
        let clean = format!("cagacgcg{}", BARCODE.to_lowercase());
        let r = run(&d, &clean).reconstruction.unwrap();
        assert_eq!(r.sequence, clean);
        assert_eq!(r.types, BTreeSet::from([RecoveryType::Perfect]));
    }

    fn joint_fixture() -> (RecoveryDesign, String) {
        let barcodes = ["GGATTAGG", "TAGACGGA", "TGATACGT"];
        let onlist = || {
            Constraint::Onlist(
                barcodes
                    .iter()
                    .map(|s| s.to_string())
                    .collect::<HashSet<_>>()
                    .into(),
            )
        };
        let d = design(vec![
            (15, Constraint::Fixed("TCGGACGATCATGGG".into())),
            (8, onlist()),
            (
                30,
                Constraint::Fixed("CAAGTATGCAGCGCGCTCAAGCACGTGGAT".into()),
            ),
            (8, onlist()),
            (
                30,
                Constraint::Fixed("AGTCGTACGCCGATGCGAAACATCGGCCAC".into()),
            ),
            (8, onlist()),
        ]);
        (d, "TCNNNCNATCATGGGGGATTAGGCANGTATGCAGCGCGCTCAAGCACGTGGATTAGACGGAAGTCGTACGCCGATGCGAAACATCGGCCACTGATACGT".into())
    }

    #[test]
    fn joint_linker_segments_resolve_reused_barcode_lists() {
        let (d, s) = joint_fixture();
        let r = run(&d, &s).reconstruction.unwrap();
        assert!(d.matches(&r.sequence));
        for (pos, (before, after)) in s.bytes().zip(r.sequence.bytes()).enumerate() {
            if before == b'N' {
                assert_eq!(r.quality.as_bytes()[pos], b'!');
            } else {
                assert_eq!(before, after);
                assert_eq!(r.quality.as_bytes()[pos], b'I');
            }
        }
        assert_eq!(&r.sequence[15..23], "GGATTAGG");
        let mut third_linker = r.sequence.into_bytes();
        third_linker[75] = b'N';
        assert!(run(&d, &String::from_utf8(third_linker).unwrap())
            .reconstruction
            .is_some());
    }

    #[test]
    fn joint_support_rejects_repeated_and_reverse_constellations() {
        let (mut d, s) = joint_fixture();
        let complete = run(&d, &s).reconstruction.unwrap().sequence;
        d.regions.push(Region {
            id: "insert".into(),
            start: 99,
            stop: 198,
            full: true,
            constraint: Constraint::Random,
        });
        d.length = 198;
        for duplicate in [complete.clone(), reverse_complement_sequence(&complete)] {
            assert_eq!(
                run(&d, &format!("{s}{duplicate}")).rejection,
                Some(Rejection::Ambiguous)
            );
        }
    }

    #[test]
    fn joint_support_does_not_bridge_random_or_partial_regions() {
        let (mut d, s) = joint_fixture();
        d.regions[3].constraint = Constraint::Random;
        assert!(run(&d, &s).reconstruction.is_none());
        let (mut d, s) = joint_fixture();
        d.regions[3].full = false;
        assert!(run(&d, &s).reconstruction.is_none());
    }

    #[test]
    fn joint_support_requires_distinct_fixed_regions_and_observed_bases() {
        let d = design(vec![
            (26, Constraint::Fixed("ACGTCAGTACGATGCTAGCAGTACGA".into())),
            (8, barcode("GGATTAGG")),
        ]);
        // Two long observed runs in one linker are not two independent regions.
        assert_eq!(
            run(&d, "ACGTCAGTACGANGCTAGCAGTACGAGGATTAGG").rejection,
            Some(Rejection::InsufficientFixedSupport)
        );
        let (d, s) = joint_fixture();
        let mut masked = s.into_bytes();
        for region in &d.regions {
            if matches!(region.constraint, Constraint::Fixed(_)) {
                masked[region.start..region.stop].fill(b'N');
            }
        }
        assert!(run(&d, &String::from_utf8(masked).unwrap())
            .reconstruction
            .is_none());
    }

    #[test]
    fn joint_support_never_repairs_unknown_identity_or_wrong_spacing() {
        let (d, s) = joint_fixture();
        let mut barcode_n = s.clone().into_bytes();
        barcode_n[16] = b'N';
        assert_eq!(
            run(&d, &String::from_utf8(barcode_n).unwrap()).rejection,
            Some(Rejection::NonCanonical)
        );
        assert_eq!(
            run(&d, &format!("{}A", &s[1..])).rejection,
            Some(Rejection::NoCandidate)
        );
        let mut conflict = s.into_bytes();
        conflict[41] = b'A' + u8::from(conflict[41] == b'A') * 2;
        assert_eq!(
            run(&d, &String::from_utf8(conflict).unwrap()).rejection,
            Some(Rejection::NoCandidate)
        );
    }

    #[test]
    fn joint_placement_uses_spacing_not_individual_uniqueness() {
        let a = "ACGTCAGTACGA";
        let b = "GCTAGCAGTACG";
        let s = format!("{a}AAAA{b}TTTT{a}");
        assert!(unique_joint_segments(&s, &[(0, 12), (16, 28)]));
        let duplicated = format!("{s}TTTT{a}AAAA{b}");
        assert!(!unique_joint_segments(&duplicated, &[(0, 12), (16, 28)]));
        let wrong_spacing = format!("{s}TTTT{a}AAA{b}");
        assert!(unique_joint_segments(&wrong_spacing, &[(0, 12), (16, 28)]));
    }
}
