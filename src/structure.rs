//! Joint exact-hit observations, not inferred edit histories or biological causes.

use crate::context::ResolvedInput;
use crate::measure::{Agreement, SequenceEvidence};
use crate::placement::{JointLocalization, JointPlacement, RegionCandidates};
use crate::report::{fraction_or_none, AtomicResult, ResultBuilder};
use crate::scan::FastqRecord;
use anyhow::{bail, Result};
use serde::Serialize;
use std::collections::HashMap;

#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize)]
#[serde(tag = "status", rename_all = "snake_case")]
pub enum Localization {
    Missing,
    Ambiguous,
    Unique {
        offset: i64,
        orientation: Orientation,
    },
}

#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Orientation {
    Expected,
    ReverseComplement,
}

#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize)]
pub struct RegionStructure {
    pub region_id: String,
    pub sequence_type: String,
    pub expected_start: i64,
    pub expected_stop: i64,
    pub declared_match: Option<bool>,
    pub localization: Localization,
}

impl RegionStructure {
    pub fn new(id: &str, kind: &str, start: i64, stop: i64, evidence: &SequenceEvidence) -> Self {
        let localization = match (
            evidence.expected_hits.as_slice(),
            evidence.reverse_complement_hits.as_slice(),
        ) {
            ([], []) => Localization::Missing,
            ([position], []) => Localization::Unique {
                offset: *position as i64 - start,
                orientation: Orientation::Expected,
            },
            ([], [position]) => Localization::Unique {
                offset: *position as i64 - start,
                orientation: Orientation::ReverseComplement,
            },
            _ => Localization::Ambiguous,
        };
        Self {
            region_id: id.into(),
            sequence_type: kind.into(),
            expected_start: start,
            expected_stop: stop,
            declared_match: evidence.matches,
            localization,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize)]
pub struct ReadStructure {
    pub schema_version: &'static str,
    pub read_id: String,
    pub expected_min_length: i64,
    pub expected_max_length: i64,
    pub length: usize,
    pub require_canonical: bool,
    pub agreement: Agreement,
    pub unresolved_regions: Vec<String>,
    pub regions: Vec<RegionStructure>,
    pub joint_placement: JointPlacement,
}

impl ReadStructure {
    pub fn description(&self) -> String {
        let regions = self
            .regions
            .iter()
            .zip(&self.joint_placement.regions)
            .map(|(r, joint)| {
                let agreement = match r.declared_match {
                    Some(true) => "match",
                    Some(false) if r.sequence_type == "onlist" => "offlist",
                    Some(false) => "mismatch",
                    None => "uncovered",
                };
                let location = match &r.localization {
                    Localization::Missing => "no exact hit".into(),
                    Localization::Ambiguous => "multiple candidate hits".into(),
                    Localization::Unique {
                        offset,
                        orientation,
                    } => format!(
                        "offset {offset:+}, {}",
                        if *orientation == Orientation::Expected {
                            "expected orientation"
                        } else {
                            "reverse complement"
                        }
                    ),
                };
                let placement = match &joint.localization {
                    JointLocalization::Resolved {
                        offset,
                        orientation,
                    } => format!(
                        "joint {offset:+} {}",
                        if *orientation == Orientation::Expected {
                            "expected"
                        } else {
                            "reverse complement"
                        }
                    ),
                    JointLocalization::Missing => "joint no hit".into(),
                    JointLocalization::NotPlaced => "joint not placed".into(),
                    JointLocalization::Ambiguous => "joint ambiguous".into(),
                };
                format!("{}: {agreement}, {location}, {placement}", r.region_id)
            })
            .collect::<Vec<_>>()
            .join("; ");
        let agreement = match self.agreement {
            Agreement::Match => "match",
            Agreement::Mismatch => "mismatch",
            Agreement::Unresolved => "unresolved",
        };
        let mut text = format!(
            "{} bases; agreement {}; {}",
            self.length,
            agreement,
            if regions.is_empty() {
                "no fixed/onlist regions localized"
            } else {
                &regions
            }
        );
        if !self.unresolved_regions.is_empty() {
            text.push_str(&format!(
                "; unresolved geometry: {}",
                self.unresolved_regions.join(", ")
            ));
        }
        text
    }

    pub fn new(
        input: &ResolvedInput,
        length: usize,
        agreement: Agreement,
        require_canonical: bool,
        mut candidates: Vec<RegionCandidates>,
    ) -> Self {
        candidates.sort_by(|a, b| {
            let (a, b) = (&a.region, &b.region);
            (a.expected_start, a.expected_stop, &a.region_id).cmp(&(
                b.expected_start,
                b.expected_stop,
                &b.region_id,
            ))
        });
        let joint_placement = crate::placement::resolve(&candidates, length);
        let regions = candidates.into_iter().map(|r| r.region).collect();
        let mut unresolved_regions: Vec<_> = input
            .indeterminate_regions
            .iter()
            .map(|r| r.region_id.clone())
            .collect();
        unresolved_regions.sort();
        Self {
            schema_version: "0.2.0",
            read_id: input.read.read_id.clone(),
            expected_min_length: input.read.min_len,
            expected_max_length: input.read.max_len,
            length,
            require_canonical,
            agreement,
            unresolved_regions,
            regions,
            joint_placement,
        }
    }

    pub fn id(&self) -> String {
        let bytes = serde_json::to_vec(self).expect("structure serializes");
        let digest = ring::digest::digest(&ring::digest::SHA256, &bytes);
        let hex: String = digest.as_ref().iter().map(|b| format!("{b:02x}")).collect();
        format!("structure:{hex}")
    }
}

pub fn parse_structure_id(value: &str) -> Result<String, String> {
    if value.strip_prefix("structure:").is_some_and(|hex| {
        hex.len() == 64
            && hex
                .bytes()
                .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
    }) {
        Ok(value.into())
    } else {
        Err(
            "expected structure: followed by 64 lowercase SHA-256 hex digits from check or inspect"
                .into(),
        )
    }
}

#[derive(Serialize)]
struct Example {
    name: String,
    record_index: usize,
}

#[derive(Serialize)]
struct PatternCount {
    id: String,
    count: usize,
    example: Example,
}

pub(crate) struct StructureCounts {
    max_patterns: usize,
    counts: HashMap<ReadStructure, PatternCount>,
}

impl StructureCounts {
    pub fn new(max_patterns: usize) -> Self {
        Self {
            max_patterns,
            counts: HashMap::new(),
        }
    }

    pub fn observe(&mut self, pattern: ReadStructure, record: FastqRecord<'_>) -> Result<()> {
        if let Some(value) = self.counts.get_mut(&pattern) {
            value.count += 1;
        } else {
            if self.counts.len() >= self.max_patterns {
                bail!("read-structure pattern limit ({}) exceeded for read '{}'; no counts were dropped; increase --max-structure-patterns", self.max_patterns, pattern.read_id);
            }
            let value = PatternCount {
                id: pattern.id(),
                count: 1,
                example: Example {
                    name: record.name.into(),
                    record_index: record.index,
                },
            };
            self.counts.insert(pattern, value);
        }
        Ok(())
    }

    pub fn finish(
        self,
        input: &ResolvedInput,
        sampled_count: usize,
        require_canonical: bool,
    ) -> AtomicResult {
        let mut counts: Vec<_> = self.counts.into_iter().collect();
        counts.sort_by(|a, b| b.1.count.cmp(&a.1.count).then_with(|| a.1.id.cmp(&b.1.id)));
        let mut result = ResultBuilder::new(
            "read_structure",
            vec![input.file_id()],
            vec![input.read.read_id.clone()],
            Vec::new(),
        );
        result.expected_scalar("scope", "Pattern counts describe one supplied FASTQ/read object, not relationships across multiple read objects or molecule provenance.", "per_read", None);
        result.expected_scalar("require_canonical", "Use the same canonical-base policy when selecting this pattern with inspect or extract.", require_canonical, None);
        result.expected_scalar(
            "max_patterns",
            "Distinct-pattern limit per input; exceeding it fails instead of dropping counts.",
            self.max_patterns,
            Some("count"),
        );
        result.expected_scalar("localization_rule", "Unique requires exactly one full exact hit across both orientations. Missing means no full exact hit, not deletion. Ambiguous candidates are not assigned; candidate sets can differ within one coarse pattern. Declared match is independent of localization; null means uncovered. Random regions are not localized. IDs hash the versioned pattern, excluding file paths, sequence identities, quality and example names.", "exact_unique_or_missing_or_ambiguous", None);
        result.expected_scalar("joint_placement_rule", "Order-preserving, non-overlapping exact-hit chains in either whole-read orientation. Maximize matched regions, then preserved nominal gaps between consecutive placed regions (including gaps spanning skipped regions). Resolved means the same hit occurs in every best chain; a tie in position, orientation, or inclusion remains ambiguous. Not placed means hits exist but none occurs in a best chain. No proximity tie-break, approximate matching, or UMI localization. Conditional on this model, not proof of molecule origin or an edit history; independent evidence and declared agreement are unchanged.", "max_regions_then_preserved_gaps_v1", None);
        result.observed_scalar(
            "sampled_count",
            "Number of inspected records from this FASTQ; each contributes to exactly one pattern.",
            sampled_count,
            Some("count"),
        );
        result.observed_scalar(
            "distinct_pattern_count",
            "Number of observed coarse read-structure patterns.",
            counts.len(),
            Some("count"),
        );
        result.observed_scalar("top_10_fraction", "Fraction of inspected records in the ten most frequent patterns; null for empty input.", fraction_or_none(counts.iter().take(10).map(|x| x.1.count).sum(), sampled_count), Some("fraction"));
        let mut mechanical_counts = std::collections::BTreeMap::new();
        for (pattern, value) in &counts {
            for observed in crate::patterns::interpret(&pattern.regions, pattern.length) {
                *mechanical_counts.entry(observed.kind).or_insert(0usize) += value.count;
            }
        }
        result.observed_records("mechanical_patterns", "Exact unique fixed-anchor observations, counted once per kind per read. Kinds overlap and counts must not be added. Compatible operators are non-exhaustive alternatives or parts of a composition, not inferred edit histories, source identities, or rescue counts. Missing or ambiguous fixed anchors remain unclassified.",
            mechanical_counts.into_iter().map(|(kind, count)| serde_json::json!({
                "kind": kind, "count": count,
                "fraction": fraction_or_none(count, sampled_count),
                "compatible_operators": kind.compatible_operators(),
            })).collect::<Vec<_>>());
        result.observed_records("structure_patterns", "All observed patterns, sorted by decreasing count then ID. Fractions use all inspected records. The example is one original record, not a consensus. inspect returns its complete candidate hits; extract --structure-pattern selects pattern members. Frequencies describe observations, not frequencies of uniquely diagnosed error causes.",
            counts.into_iter().map(|(pattern, value)| serde_json::json!({
                "id": value.id, "count": value.count,
                "description": pattern.description(),
                "mechanical_patterns": crate::patterns::interpret(&pattern.regions, pattern.length),
                "fraction": fraction_or_none(value.count, sampled_count),
                "pattern": pattern, "example": value.example,
            })).collect::<Vec<_>>());
        result.build()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn evidence(matches: Option<bool>, expected: &[usize], reverse: &[usize]) -> SequenceEvidence {
        SequenceEvidence {
            observed: None,
            matches,
            expected_hits: expected.to_vec(),
            reverse_complement_hits: reverse.to_vec(),
        }
    }
    fn pattern() -> ReadStructure {
        ReadStructure {
            schema_version: "0.1.0",
            read_id: "read".into(),
            expected_min_length: 12,
            expected_max_length: 12,
            length: 12,
            require_canonical: false,
            agreement: Agreement::Match,
            unresolved_regions: vec![],
            regions: vec![RegionStructure::new(
                "linker",
                "fixed",
                4,
                8,
                &evidence(Some(true), &[4], &[]),
            )],
            joint_placement: JointPlacement {
                matched_regions: 1,
                preserved_gaps: 0,
                regions: vec![crate::placement::RegionPlacement {
                    region_id: "linker".into(),
                    localization: JointLocalization::Resolved {
                        offset: 0,
                        orientation: Orientation::Expected,
                    },
                }],
            },
        }
    }
    #[test]
    fn localization_never_forces_repeated_or_palindromic_hits() {
        for (e, expected) in [
            (evidence(None, &[], &[]), Localization::Missing),
            (
                evidence(Some(false), &[2], &[]),
                Localization::Unique {
                    offset: -2,
                    orientation: Orientation::Expected,
                },
            ),
            (
                evidence(Some(false), &[], &[6]),
                Localization::Unique {
                    offset: 2,
                    orientation: Orientation::ReverseComplement,
                },
            ),
            (evidence(Some(true), &[4, 10], &[]), Localization::Ambiguous),
            (evidence(Some(true), &[4], &[4]), Localization::Ambiguous),
        ] {
            let r = RegionStructure::new("region", "onlist", 4, 8, &e);
            assert_eq!(r.localization, expected);
            assert_eq!(r.declared_match, e.matches);
        }
    }
    #[test]
    fn ids_depend_on_structure_not_sequence_identity() {
        let a = pattern();
        let mut b = a.clone();
        assert_eq!(a.id(), b.id());
        assert!(parse_structure_id(&a.id()).is_ok());
        b.regions[0].localization = Localization::Ambiguous;
        assert_ne!(a.id(), b.id());
        b = a.clone();
        b.require_canonical = true;
        assert_ne!(a.id(), b.id());
        b = a.clone();
        b.read_id = "different read".into();
        assert_ne!(a.id(), b.id());
        b = a.clone();
        b.unresolved_regions.push("variable".into());
        assert_ne!(a.id(), b.id());
        b = a.clone();
        b.joint_placement.regions[0].localization = JointLocalization::Ambiguous;
        assert_ne!(a.id(), b.id());
        assert!(parse_structure_id("structure:abc").is_err());
        assert!(parse_structure_id(&format!("structure:{}", "A".repeat(64))).is_err());
    }
    #[test]
    fn counter_limit_preserves_existing_patterns_and_first_example() {
        let mut counter = StructureCounts::new(1);
        let mut record = FastqRecord {
            index: 9,
            name: "first",
            header: "first",
            sequence: "ACGT",
            quality: "IIII",
        };
        counter.observe(pattern(), record).unwrap();
        record.index = 12;
        record.name = "second";
        counter.observe(pattern(), record).unwrap();
        let mut other = pattern();
        other.length = 11;
        assert!(counter.observe(other, record).is_err());
        assert_eq!(counter.counts.len(), 1);
        let value = counter.counts.values().next().unwrap();
        assert_eq!(value.count, 2);
        assert_eq!(value.example.record_index, 9);
    }
}
