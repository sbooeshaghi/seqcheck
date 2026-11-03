//! Resolve exact hits jointly, conditional on declared region order and spacing.
//!
//! A placement is a non-overlapping chain in one read orientation. We maximize
//! the number of regions, then the number of preserved nominal gaps. We never
//! break a tie by proximity to the declared position, and retain all best chains.

use crate::measure::SequenceEvidence;
use crate::structure::{Orientation, RegionStructure};
use serde::Serialize;

pub struct RegionCandidates {
    pub region: RegionStructure,
    expected: Vec<usize>,
    reverse: Vec<usize>,
}

impl RegionCandidates {
    pub fn new(id: &str, kind: &str, start: i64, stop: i64, e: &SequenceEvidence) -> Self {
        Self {
            region: RegionStructure::new(id, kind, start, stop, e),
            expected: e.expected_hits.clone(),
            reverse: e.reverse_complement_hits.clone(),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize)]
#[serde(tag = "status", rename_all = "snake_case")]
pub enum JointLocalization {
    Missing,
    NotPlaced,
    Ambiguous,
    Resolved {
        offset: i64,
        orientation: Orientation,
    },
}

#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize)]
pub struct RegionPlacement {
    pub region_id: String,
    pub localization: JointLocalization,
}

#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize)]
pub struct JointPlacement {
    pub matched_regions: usize,
    pub preserved_gaps: usize,
    pub regions: Vec<RegionPlacement>,
}

#[derive(Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord)]
struct Support {
    regions: usize,
    gaps: usize,
}

struct Hit {
    region: usize,
    start: i64,
    stop: i64,
    observed_start: i64,
    reverse: bool,
}

// Input regions are sorted in nominal read order by ReadStructure::new.
pub fn resolve(regions: &[RegionCandidates], read_length: usize) -> JointPlacement {
    let mut hits = Vec::new();
    for (index, candidates) in regions.iter().enumerate() {
        let width = candidates.region.expected_stop - candidates.region.expected_start;
        for (reverse, positions) in [(false, &candidates.expected), (true, &candidates.reverse)] {
            let mut positions = positions.clone();
            positions.sort_unstable();
            positions.dedup();
            for position in positions {
                let observed_start = position as i64;
                let start = if reverse {
                    read_length as i64 - observed_start - width
                } else {
                    observed_start
                };
                hits.push(Hit {
                    region: index,
                    start,
                    stop: start + width,
                    observed_start,
                    reverse,
                });
            }
        }
    }
    let edge = |a: &Hit, b: &Hit| -> Option<usize> {
        let ra = &regions[a.region].region;
        let rb = &regions[b.region].region;
        if a.region >= b.region
            || a.reverse != b.reverse
            || a.stop > b.start
            || ra.expected_stop > rb.expected_start
        {
            return None;
        }
        Some(usize::from(
            b.start - a.stop == rb.expected_start - ra.expected_stop,
        ))
    };
    let single = Support {
        regions: 1,
        gaps: 0,
    };
    let mut forward = vec![single; hits.len()];
    let mut backward = vec![single; hits.len()];
    // Intersections record which regions occur in every optimal prefix. This
    // avoids enumerating exponentially many tied chains or counting them in u64.
    let mut mandatory = vec![vec![false; regions.len()]; hits.len()];
    for (i, hit) in hits.iter().enumerate() {
        for j in 0..i {
            if let Some(gap) = edge(&hits[j], hit) {
                let support = Support {
                    regions: forward[j].regions + 1,
                    gaps: forward[j].gaps + gap,
                };
                if support > forward[i] {
                    forward[i] = support;
                    mandatory[i] = mandatory[j].clone();
                } else if support == forward[i] {
                    let (previous, current) = mandatory.split_at_mut(i);
                    for (required, present) in current[0].iter_mut().zip(&previous[j]) {
                        *required &= present;
                    }
                }
            }
        }
        mandatory[i][hit.region] = true;
    }
    for i in (0..hits.len()).rev() {
        for j in i + 1..hits.len() {
            if let Some(gap) = edge(&hits[i], &hits[j]) {
                backward[i] = backward[i].max(Support {
                    regions: backward[j].regions + 1,
                    gaps: backward[j].gaps + gap,
                });
            }
        }
    }
    let best = forward.iter().copied().max().unwrap_or_default();
    let mut required = vec![true; regions.len()];
    let mut active: Vec<Vec<&Hit>> = vec![Vec::new(); regions.len()];
    for (i, hit) in hits.iter().enumerate() {
        if forward[i] == best {
            for (required, present) in required.iter_mut().zip(&mandatory[i]) {
                *required &= present;
            }
        }
        let through = Support {
            regions: forward[i].regions + backward[i].regions - 1,
            gaps: forward[i].gaps + backward[i].gaps,
        };
        if through == best {
            active[hit.region].push(hit);
        }
    }
    JointPlacement {
        matched_regions: best.regions,
        preserved_gaps: best.gaps,
        regions: regions
            .iter()
            .enumerate()
            .map(|(index, candidates)| {
                let localization = match active[index].as_slice() {
                    [] if candidates.expected.is_empty() && candidates.reverse.is_empty() => {
                        JointLocalization::Missing
                    }
                    [] => JointLocalization::NotPlaced,
                    [hit] if required[index] => JointLocalization::Resolved {
                        offset: hit.observed_start - candidates.region.expected_start,
                        orientation: if hit.reverse {
                            Orientation::ReverseComplement
                        } else {
                            Orientation::Expected
                        },
                    },
                    _ => JointLocalization::Ambiguous,
                };
                RegionPlacement {
                    region_id: candidates.region.region_id.clone(),
                    localization,
                }
            })
            .collect(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn region(
        id: &str,
        start: i64,
        stop: i64,
        expected: &[usize],
        reverse: &[usize],
    ) -> RegionCandidates {
        RegionCandidates::new(
            id,
            "onlist",
            start,
            stop,
            &SequenceEvidence {
                observed: None,
                matches: Some(false),
                expected_hits: expected.to_vec(),
                reverse_complement_hits: reverse.to_vec(),
            },
        )
    }

    fn resolved(offset: i64, reverse: bool) -> JointLocalization {
        JointLocalization::Resolved {
            offset,
            orientation: if reverse {
                Orientation::ReverseComplement
            } else {
                Orientation::Expected
            },
        }
    }

    fn locations(p: JointPlacement) -> Vec<JointLocalization> {
        p.regions.into_iter().map(|r| r.localization).collect()
    }

    #[test]
    fn shared_lists_resolve_by_order_with_and_without_linker() {
        for middle in [vec![2], vec![]] {
            let r = [
                region("bc3", 0, 2, &[0, 6], &[]),
                region("linker", 2, 6, &middle, &[]),
                region("bc2", 6, 8, &[0, 6], &[]),
            ];
            let p = resolve(&r, 8);
            assert_eq!(p.matched_regions, if middle.is_empty() { 2 } else { 3 });
            assert_eq!(p.preserved_gaps, p.matched_regions - 1);
            assert_eq!(p.regions[0].localization, resolved(0, false));
            assert_eq!(p.regions[2].localization, resolved(0, false));
        }
    }

    #[test]
    fn shifted_and_reverse_complemented_reads_keep_observed_coordinates() {
        let r = [
            region("bc3", 0, 2, &[1, 7], &[]),
            region("linker", 2, 6, &[3], &[]),
            region("bc2", 6, 8, &[1, 7], &[]),
        ];
        assert_eq!(locations(resolve(&r, 9)), vec![resolved(1, false); 3]);
        let r = [
            region("bc3", 0, 2, &[], &[0, 6]),
            region("linker", 2, 6, &[], &[2]),
            region("bc2", 6, 8, &[], &[0, 6]),
        ];
        assert_eq!(
            locations(resolve(&r, 8)),
            vec![resolved(6, true), resolved(0, true), resolved(-6, true)]
        );
    }

    #[test]
    fn insertion_changes_gap_without_forcing_a_nominal_hit() {
        let r = [
            region("bc3", 0, 2, &[0, 7], &[]),
            region("linker", 2, 6, &[3], &[]),
            region("bc2", 6, 8, &[0, 7], &[]),
        ];
        let p = resolve(&r, 9);
        assert_eq!(p.matched_regions, 3);
        assert_eq!(p.preserved_gaps, 1);
        assert_eq!(
            locations(p),
            vec![resolved(0, false), resolved(1, false), resolved(1, false)]
        );
    }

    #[test]
    fn repeated_structures_and_palindromes_stay_ambiguous() {
        let r = [
            region("bc3", 0, 2, &[0, 6, 10, 16], &[]),
            region("linker", 2, 6, &[2, 12], &[]),
            region("bc2", 6, 8, &[0, 6, 10, 16], &[]),
        ];
        assert_eq!(
            locations(resolve(&r, 18)),
            vec![JointLocalization::Ambiguous; 3]
        );
        let r = [region("a", 0, 2, &[0], &[2]), region("b", 2, 4, &[2], &[0])];
        assert_eq!(
            locations(resolve(&r, 4)),
            vec![JointLocalization::Ambiguous; 2]
        );
    }

    #[test]
    fn one_hit_cannot_supply_two_regions_and_optional_regions_are_ambiguous() {
        let r = [region("a", 0, 2, &[0], &[]), region("b", 2, 4, &[0], &[])];
        let p = resolve(&r, 4);
        assert_eq!(p.matched_regions, 1);
        assert_eq!(locations(p), vec![JointLocalization::Ambiguous; 2]);
    }

    #[test]
    fn incidental_hit_inside_linker_is_not_placed() {
        let r = [
            region("bc3", 0, 2, &[0], &[]),
            region("linker", 2, 8, &[2], &[]),
            region("bc1", 8, 10, &[4], &[]),
        ];
        assert_eq!(
            locations(resolve(&r, 10)),
            vec![
                resolved(0, false),
                resolved(0, false),
                JointLocalization::NotPlaced
            ]
        );
    }

    #[test]
    fn empty_hits_and_single_unique_hit_are_explicit() {
        assert_eq!(resolve(&[], 8).matched_regions, 0);
        let r = [region("a", 0, 2, &[], &[])];
        assert_eq!(locations(resolve(&r, 8)), vec![JointLocalization::Missing]);
        let r = [region("a", 0, 2, &[6, 6], &[])];
        assert_eq!(locations(resolve(&r, 8)), vec![resolved(6, false)]);
    }

    // Independent exhaustive oracle: choose zero or one hit per region, then
    // inspect complete assignments. No dynamic-programming states are reused.
    fn exhaustive(regions: &[RegionCandidates], length: usize) -> JointPlacement {
        type Choice = Option<(usize, bool)>;
        let mut assignments: Vec<Vec<Choice>> = vec![vec![]];
        for r in regions {
            let choices: Vec<_> = std::iter::once(None)
                .chain(r.expected.iter().map(|p| Some((*p, false))))
                .chain(r.reverse.iter().map(|p| Some((*p, true))))
                .collect();
            assignments = assignments
                .into_iter()
                .flat_map(|a| {
                    choices.iter().map(move |c| {
                        let mut a = a.clone();
                        a.push(*c);
                        a
                    })
                })
                .collect();
        }
        let mut best = (0, 0);
        let mut winners = Vec::new();
        for assignment in assignments {
            let chosen: Vec<_> = assignment
                .iter()
                .enumerate()
                .filter_map(|(i, c)| {
                    c.map(|(p, rev)| {
                        let width =
                            regions[i].region.expected_stop - regions[i].region.expected_start;
                        let start = if rev {
                            length as i64 - p as i64 - width
                        } else {
                            p as i64
                        };
                        (i, start, start + width, rev)
                    })
                })
                .collect();
            let mut valid = true;
            let mut gaps = 0;
            for pair in chosen.windows(2) {
                let (a, b) = (pair[0], pair[1]);
                let nominal_gap =
                    regions[b.0].region.expected_start - regions[a.0].region.expected_stop;
                if a.3 != b.3 || b.1 < a.2 || nominal_gap < 0 {
                    valid = false;
                    break;
                }
                gaps += usize::from(b.1 - a.2 == nominal_gap);
            }
            if !valid {
                continue;
            }
            let support = (chosen.len(), gaps);
            if support > best {
                best = support;
                winners.clear();
            }
            if support == best {
                winners.push(assignment);
            }
        }
        JointPlacement {
            matched_regions: best.0,
            preserved_gaps: best.1,
            regions: regions
                .iter()
                .enumerate()
                .map(|(i, r)| {
                    let mut choices: Vec<_> = winners.iter().map(|a| a[i]).collect();
                    choices.sort_unstable();
                    choices.dedup();
                    let localization = match choices.as_slice() {
                        [None] if r.expected.is_empty() && r.reverse.is_empty() => {
                            JointLocalization::Missing
                        }
                        [None] => JointLocalization::NotPlaced,
                        [Some((p, rev))] => resolved(*p as i64 - r.region.expected_start, *rev),
                        _ => JointLocalization::Ambiguous,
                    };
                    RegionPlacement {
                        region_id: r.region.region_id.clone(),
                        localization,
                    }
                })
                .collect(),
        }
    }

    #[test]
    fn dynamic_program_matches_exhaustive_assignments() {
        let mut seed = 19_u64;
        for _ in 0..500 {
            let mut r = Vec::new();
            for i in 0..3 {
                let mut hits = [Vec::new(), Vec::new()];
                for strand in &mut hits {
                    for p in 0..5 {
                        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                        if seed >> 62 == 0 {
                            strand.push(p);
                        }
                    }
                }
                r.push(region(
                    &format!("r{i}"),
                    i * 2,
                    i * 2 + 2,
                    &hits[0],
                    &hits[1],
                ));
            }
            assert_eq!(resolve(&r, 6), exhaustive(&r, 6));
        }
    }
}
