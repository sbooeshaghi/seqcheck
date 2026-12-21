//! Exact per-read evidence shared by aggregate QC and read inspection.

use crate::context::{LoadedOnlist, OnlistProjection, ResolvedInput};
use crate::scan::{extract_region, extract_region_slice, FastqRecord};
use crate::sequence::{
    find_all_exact_hits, is_concrete_dna, project_read_slice, reverse_complement_sequence,
};
use anyhow::{anyhow, Result};
use seqspec::region::RegionCoordinate;
use serde::Serialize;
use std::collections::{HashMap, HashSet};

#[derive(Debug, Serialize)]
pub struct SequenceEvidence {
    #[serde(skip_serializing)]
    pub observed: Option<String>,
    pub matches: Option<bool>,
    pub expected_hits: Vec<usize>,
    pub reverse_complement_hits: Vec<usize>,
}

pub fn fixed_evidence(
    sequence: &str,
    region: &RegionCoordinate,
    expected: &str,
) -> SequenceEvidence {
    let observed = extract_region(sequence, region);
    SequenceEvidence {
        matches: observed.as_ref().map(|value| value == expected),
        observed,
        expected_hits: find_all_exact_hits(sequence, expected),
        reverse_complement_hits: find_all_exact_hits(
            sequence,
            &reverse_complement_sequence(expected),
        ),
    }
}

pub fn onlist_evidence(
    sequence: &str,
    reverse_complement: &str,
    region: &RegionCoordinate,
    entries: &HashSet<String>,
) -> SequenceEvidence {
    let width = (region.stop - region.start) as usize;
    let observed = extract_region(sequence, region);
    SequenceEvidence {
        matches: observed.as_ref().map(|value| entries.contains(value)),
        observed,
        expected_hits: find_all_onlist_hits(sequence, entries, width),
        reverse_complement_hits: find_all_onlist_hits(reverse_complement, entries, width)
            .into_iter()
            .map(|hit| sequence.len() - hit - width)
            .collect(),
    }
}

pub fn find_all_onlist_hits(sequence: &str, entries: &HashSet<String>, width: usize) -> Vec<usize> {
    if width == 0 || width > sequence.len() || entries.is_empty() {
        return Vec::new();
    }
    sequence
        .as_bytes()
        .windows(width)
        .enumerate()
        .filter_map(|(position, window)| {
            let candidate = std::str::from_utf8(window).ok()?;
            entries.contains(candidate).then_some(position)
        })
        .collect()
}

pub fn project_onlist_to_region(
    list: LoadedOnlist,
    region: &RegionCoordinate,
    negative: bool,
) -> LoadedOnlist {
    onlist_projection(list, region, negative).loaded_onlist
}

pub(crate) fn onlist_projection(
    mut list: LoadedOnlist,
    region: &RegionCoordinate,
    negative: bool,
) -> OnlistProjection {
    let source_entry_count = list.entries.len();
    let mut collisions = HashMap::new();
    let width = (region.stop - region.start) as usize;
    if negative
        || region.region_offset != 0
        || list.entries.iter().any(|entry| entry.len() != width)
    {
        let mut projected = HashSet::new();
        for entry in list.entries.iter() {
            if let Some(slice) =
                project_read_slice(entry, region.region_offset as usize, width, negative)
            {
                if let Some(previous) = projected.replace(slice) {
                    *collisions.entry(previous).or_insert(1) += 1;
                }
            }
        }
        list.entries = projected.into();
    }
    OnlistProjection {
        source_entry_count,
        loaded_onlist: list,
        collisions: std::sync::Arc::new(collisions),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, clap::ValueEnum)]
#[serde(rename_all = "snake_case")]
pub enum Agreement {
    Match,
    Mismatch,
    Unresolved,
}

pub fn tuple_agreement(observations: &[ReadObservation]) -> Agreement {
    if observations
        .iter()
        .any(|r| r.agreement == Agreement::Mismatch)
    {
        Agreement::Mismatch
    } else if observations.is_empty()
        || observations
            .iter()
            .any(|r| r.agreement == Agreement::Unresolved)
    {
        Agreement::Unresolved
    } else {
        Agreement::Match
    }
}

pub fn length_matches(len: usize, min: i64, max: i64) -> bool {
    (len as i64) >= min && (len as i64) <= max
}

pub fn joint_agreement(
    input: &ResolvedInput,
    sequence: &str,
    sequence_matches: bool,
    require_canonical: bool,
) -> Agreement {
    let covered = input
        .coordinates
        .iter()
        .all(|region| extract_region_slice(sequence, region).is_some());
    if !length_matches(sequence.len(), input.read.min_len, input.read.max_len)
        || !covered
        || !sequence_matches
        || (require_canonical && !is_concrete_dna(sequence))
    {
        Agreement::Mismatch
    } else if !input.indeterminate_regions.is_empty() || input.coordinates.is_empty() {
        Agreement::Unresolved
    } else {
        Agreement::Match
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, clap::ValueEnum)]
#[serde(rename_all = "snake_case")]
#[clap(rename_all = "snake_case")]
pub enum Finding {
    LengthMismatch,
    Uncovered,
    FixedMismatch,
    Offlist,
    Displaced,
    ReverseComplementHit,
    MultipleHits,
    NonAcgt,
    LowQuality,
    GeometryUnresolved,
}

#[derive(Debug, Serialize)]
pub struct RegionObservation {
    pub region_id: String,
    pub sequence_type: String,
    pub start: i64,
    pub stop: i64,
    pub sequence: Option<SequenceEvidence>,
    pub observed: Option<String>,
    pub observed_bases: usize,
    pub low_quality_bases: usize,
    pub findings: Vec<Finding>,
}

#[derive(Debug, Serialize)]
pub struct ReadObservation {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub motif: Option<crate::motif::Observation>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub library_search: Option<crate::library_search::LibraryObservation>,
    pub structure_pattern_id: String,
    pub structure_pattern: crate::structure::ReadStructure,
    pub patterns: Vec<crate::patterns::Pattern>,
    pub input: String,
    pub read_id: String,
    pub record_index: usize,
    pub name: String,
    pub length: usize,
    pub require_canonical: bool,
    pub minimum_phred: u8,
    pub maximum_low_quality_fraction: f64,
    pub agreement: Agreement,
    pub findings: Vec<Finding>,
    pub unresolved_regions: Vec<String>,
    pub regions: Vec<RegionObservation>,
}

enum Constraint {
    Fixed(String),
    Onlist(LoadedOnlist),
    Unconstrained,
}

pub struct ReadEvaluator {
    input: ResolvedInput,
    constraints: Vec<Constraint>,
    require_canonical: bool,
    minimum_phred: u8,
    maximum_low_quality_fraction: f64,
}

impl ReadEvaluator {
    pub fn new(
        input: &ResolvedInput,
        require_canonical: bool,
        minimum_phred: u8,
        maximum_low_quality_fraction: f64,
    ) -> Result<Self> {
        crate::commands::quality::QualityPolicy::new(minimum_phred, maximum_low_quality_fraction)?;
        let negative = input.read.strand == "neg";
        let constraints = input
            .coordinates
            .iter()
            .map(|region| {
                Ok(match region.region.sequence_type.as_str() {
                    "fixed" => Constraint::Fixed(
                        project_read_slice(
                            &region.region.sequence,
                            region.region_offset as usize,
                            (region.stop - region.start) as usize,
                            negative,
                        )
                        .ok_or_else(|| {
                            anyhow!(
                                "fixed sequence is shorter than region '{}'",
                                region.region.region_id
                            )
                        })?,
                    ),
                    "onlist" => Constraint::Onlist(input.projected_onlist(region)?.1),
                    _ => Constraint::Unconstrained,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        Ok(Self {
            input: input.clone(),
            constraints,
            require_canonical,
            minimum_phred,
            maximum_low_quality_fraction,
        })
    }

    pub fn observe(&self, record: FastqRecord<'_>) -> ReadObservation {
        let sequence = record.sequence.to_ascii_uppercase();
        let reverse = reverse_complement_sequence(&sequence);
        let mut regions = Vec::new();
        let mut all_match = true;
        for (region, constraint) in self.input.coordinates.iter().zip(&self.constraints) {
            let evidence = match constraint {
                Constraint::Fixed(expected) => Some(fixed_evidence(&sequence, region, expected)),
                Constraint::Onlist(list) => {
                    Some(onlist_evidence(&sequence, &reverse, region, &list.entries))
                }
                Constraint::Unconstrained => None,
            };
            let observed = extract_region(&sequence, region);
            let mut findings = Vec::new();
            if observed.is_none() {
                findings.push(Finding::Uncovered);
            }
            if let Some(e) = &evidence {
                all_match &= e.matches == Some(true);
                if e.matches == Some(false) {
                    findings.push(if region.region.sequence_type == "fixed" {
                        Finding::FixedMismatch
                    } else {
                        Finding::Offlist
                    });
                }
                if e.matches != Some(true) && !e.expected_hits.is_empty() {
                    findings.push(Finding::Displaced);
                }
                if !e.reverse_complement_hits.is_empty() {
                    findings.push(Finding::ReverseComplementHit);
                }
                if e.expected_hits.len() > 1 {
                    findings.push(Finding::MultipleHits);
                }
            }
            let start = (region.start as usize).min(sequence.len());
            let stop = (region.stop as usize).min(sequence.len());
            let bases = &sequence[start..stop];
            if !bases.is_empty() && !is_concrete_dna(bases) {
                findings.push(Finding::NonAcgt);
            }
            let low_quality_bases = record.quality.as_bytes()[start..stop]
                .iter()
                .filter(|q| **q - 33 < self.minimum_phred)
                .count();
            if !bases.is_empty()
                && low_quality_bases as f64 / bases.len() as f64 > self.maximum_low_quality_fraction
            {
                findings.push(Finding::LowQuality);
            }
            regions.push(RegionObservation {
                region_id: region.region.region_id.clone(),
                sequence_type: region.region.sequence_type.clone(),
                start: region.start,
                stop: region.stop,
                sequence: evidence,
                observed,
                observed_bases: bases.len(),
                low_quality_bases,
                findings,
            });
        }
        let mut findings = Vec::new();
        if !length_matches(
            record.len(),
            self.input.read.min_len,
            self.input.read.max_len,
        ) {
            findings.push(Finding::LengthMismatch);
        }
        if !self.input.indeterminate_regions.is_empty() || self.input.coordinates.is_empty() {
            findings.push(Finding::GeometryUnresolved);
        }
        if !is_concrete_dna(&sequence) {
            findings.push(Finding::NonAcgt);
        }
        let agreement = joint_agreement(&self.input, &sequence, all_match, self.require_canonical);
        let structure_pattern = crate::structure::ReadStructure::new(
            &self.input,
            record.len(),
            agreement,
            self.require_canonical,
            regions
                .iter()
                .filter_map(|region| {
                    region.sequence.as_ref().map(|evidence| {
                        crate::placement::RegionCandidates::new(
                            &region.region_id,
                            &region.sequence_type,
                            region.start,
                            region.stop,
                            evidence,
                        )
                    })
                })
                .collect(),
        );
        let patterns = crate::patterns::interpret(&structure_pattern.regions, record.len());
        ReadObservation {
            motif: None,
            library_search: None,
            structure_pattern_id: structure_pattern.id(),
            structure_pattern,
            patterns,
            input: self.input.input_source.clone(),
            read_id: self.input.read.read_id.clone(),
            record_index: record.index,
            name: record.name.to_string(),
            length: record.len(),
            require_canonical: self.require_canonical,
            minimum_phred: self.minimum_phred,
            maximum_low_quality_fraction: self.maximum_low_quality_fraction,
            agreement,
            findings,
            unresolved_regions: self
                .input
                .indeterminate_regions
                .iter()
                .map(|r| r.region_id.clone())
                .collect(),
            regions,
        }
    }
}
