//! Conservative read-through recovery from original, synchronized mates.

use super::{
    rejected, Constraint, Edit, Reconstruction, RecoveryDecision, RecoveryDesign, RecoveryType,
    Rejection,
};
use crate::context::LoadedInputs;
use crate::library_search::{
    LibraryCatalog, LibraryObservation, LibrarySearch, LibrarySearchArgs, Orientation,
};
use crate::scan::FastqRecord;
use crate::sequence::{is_concrete_dna, reverse_complement_sequence};
use anyhow::{ensure, Context, Result};
use serde::Serialize;
use std::collections::BTreeSet;

#[derive(Debug, Clone, Copy, clap::ValueEnum, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum PairedRecoveryMode {
    ReadThrough,
}

#[derive(Debug, Clone, Serialize)]
pub struct PairedPolicy {
    pub mode: PairedRecoveryMode,
    pub minimum_retained_length: usize,
    pub minimum_donor_phred: u8,
}

#[derive(Debug, Serialize)]
pub struct MateBase {
    pub recipient_position: usize,
    pub donor_position: usize,
    pub original: char,
    pub replacement: char,
    pub donor_phred: u8,
}

#[derive(Debug, Serialize)]
pub struct PairedEvidence {
    pub status: &'static str,
    pub reason: &'static str,
    /// One-based indices within the declared file tuple, not command-line order.
    pub transcript_mate: usize,
    pub technical_mate: usize,
    pub anchor_region_ids: [String; 2],
    pub agreeing_barcode_region_ids: Vec<String>,
    pub retained_interval: Option<[usize; 2]>,
    pub copied_bases: Vec<MateBase>,
}

pub struct PairedDesign {
    transcript: usize,
    technical: usize,
    transcript_length: usize,
    technical_design: RecoveryDesign,
    searches: Vec<LibrarySearch>,
    anchors: [String; 2],
    anchor_offsets: [usize; 2],
    identity_regions: Vec<usize>,
    policy: PairedPolicy,
}

impl PairedDesign {
    pub fn new(
        loaded: &LoadedInputs,
        modality: &str,
        indices: &[usize],
        designs: &[RecoveryDesign],
        policy: PairedPolicy,
    ) -> Result<Self> {
        Self::with_catalog(loaded, modality, indices, designs, policy, &mut None)
    }

    pub(crate) fn with_catalog(
        loaded: &LoadedInputs,
        modality: &str,
        indices: &[usize],
        designs: &[RecoveryDesign],
        policy: PairedPolicy,
        shared: &mut Option<std::sync::Arc<LibraryCatalog>>,
    ) -> Result<Self> {
        ensure!(
            indices.len() == 2,
            "paired read-through requires exactly two complete declared mates"
        );
        let transcript = indices.iter().position(|&i| loaded.inputs[i].read.strand == "pos"
            && designs[i].regions.len() == 1
            && designs[i].regions[0].full
            && matches!(designs[i].regions[0].constraint, Constraint::Random))
            .context("paired read-through requires a positive-strand read covering one full random insert region")?;
        let technical = 1 - transcript;
        let input = &loaded.inputs[indices[technical]];
        ensure!(
            input.read.strand == "neg",
            "paired read-through requires an opposite-strand technical mate"
        );
        let design = designs[indices[technical]].clone();
        ensure!(
            design.regions.iter().all(|r| r.full),
            "paired read-through requires full technical regions"
        );
        let library = loaded
            .spec
            .get_libspec(modality)
            .context("missing library modality")?;
        let leaves = library.get_leaves();
        let insert_id = &designs[indices[transcript]].regions[0].id;
        let start = leaves
            .iter()
            .position(|r| &r.region_id == insert_id)
            .context("insert missing from library")?
            + 1;
        let block = leaves
            .get(start..start + design.regions.len())
            .context("technical block must follow the insert")?;
        ensure!(block.iter().zip(design.regions.iter().rev()).all(|(a,b)| a.region_id == b.id),
            "paired read-through requires the technical mate to cover consecutive full regions immediately after the insert");
        let anchors = design
            .regions
            .iter()
            .rev()
            .filter(|r| matches!(&r.constraint, Constraint::Fixed(s) if s.len() >= 12))
            .collect::<Vec<_>>();
        ensure!(anchors.len() == 2, "paired read-through currently requires exactly two full fixed anchors of at least 12 bases in the technical block");
        let anchor_ids = [anchors[0].id.clone(), anchors[1].id.clone()];
        let anchor_offsets = [
            design.length - anchors[0].stop,
            design.length - anchors[1].stop,
        ];
        let identity_regions = design
            .regions
            .iter()
            .enumerate()
            .rev()
            .filter(|(_, r)| {
                matches!(r.constraint, Constraint::Onlist(_))
                    && design.length - r.stop < anchor_offsets[1]
            })
            .map(|(i, _)| i)
            .take(2)
            .collect::<Vec<_>>();
        ensure!(
            identity_regions.len() == 2,
            "paired read-through requires two onlist identity regions before the second anchor"
        );
        let catalog = match shared {
            Some(catalog) => catalog,
            None => shared.insert(LibraryCatalog::new(loaded, modality)?),
        };
        let args = LibrarySearchArgs {
            library_search: true,
            library_min_anchor_length: 12,
            library_max_hits: 10000,
        };
        let searches = indices
            .iter()
            .map(|&i| LibrarySearch::new(catalog.clone(), &loaded.inputs[i], &args))
            .collect();
        Ok(Self {
            transcript,
            technical,
            transcript_length: designs[indices[transcript]].length,
            technical_design: design,
            searches,
            anchors: anchor_ids,
            anchor_offsets,
            identity_regions,
            policy,
        })
    }

    fn offset(
        &self,
        observation: &LibraryObservation,
        orientation: Orientation,
        length: usize,
    ) -> Option<usize> {
        let pair = observation
            .fixed_anchor_pairs
            .iter()
            .find(|p| p.pair.region_ids == self.anchors && p.pair.orientation == orientation)?;
        let mut offsets = Vec::new();
        for (&index, &expected) in pair.pair.hit_indices.iter().zip(&self.anchor_offsets) {
            let h = &observation.hits[index];
            let start = if orientation == Orientation::Forward {
                h.start
            } else {
                length.checked_sub(h.stop)?
            };
            offsets.push(start.checked_sub(expected)?);
        }
        (offsets[0] == offsets[1]).then_some(offsets[0])
    }

    /// Apply only original-mate evidence; never use independently corrected reads
    /// as donors. A failed paired attempt leaves ordinary filtering unchanged.
    pub fn apply(
        &self,
        records: &[FastqRecord<'_>],
        decisions: &mut [RecoveryDecision],
    ) -> Result<PairedEvidence> {
        ensure!(
            records.len() == 2 && decisions.len() == 2,
            "paired recovery needs two records and decisions"
        );
        for record in records {
            ensure!(
                record.sequence.is_ascii()
                    && record.sequence.len() == record.quality.len()
                    && record.quality.bytes().all(|q| (33..=126).contains(&q)),
                "invalid paired FASTQ record"
            );
        }
        ensure!(
            crate::scan::normalize_record_name(records[0].name)
                == crate::scan::normalize_record_name(records[1].name),
            "paired recovery names differ"
        );
        let a = records[self.transcript];
        let b = records[self.technical];
        let mut evidence = PairedEvidence {
            status: "not_applied",
            reason: "no_unique_expected_anchors",
            transcript_mate: self.transcript + 1,
            technical_mate: self.technical + 1,
            anchor_region_ids: self.anchors.clone(),
            agreeing_barcode_region_ids: vec![],
            retained_interval: None,
            copied_bases: vec![],
        };
        if a.sequence.len() != self.transcript_length
            || b.sequence.len() != self.technical_design.length
        {
            evidence.reason = "non_nominal_input_length";
            return Ok(evidence);
        }
        let obs_a = self.searches[self.transcript].observe(a)?;
        let obs_b = self.searches[self.technical].observe(b)?;
        let Some(d) = self.offset(&obs_a, Orientation::Forward, a.sequence.len()) else {
            return Ok(evidence);
        };
        if self.offset(&obs_b, Orientation::ReverseComplement, b.sequence.len()) != Some(0) {
            return Ok(evidence);
        }
        if d == 0 || d >= a.sequence.len() || !is_concrete_dna(&a.sequence[..d]) {
            evidence.reason = "empty_or_noncanonical_insert";
            return Ok(evidence);
        }
        let s = a.sequence.to_ascii_uppercase();
        let t = b.sequence.to_ascii_uppercase();
        // Complementation can map unsupported characters to N. Only a literal N is repairable.
        if !t.bytes().all(|base| b"ACGTN".contains(&base)) {
            evidence.reason = "unsupported_technical_base";
            return Ok(evidence);
        }
        let forward = reverse_complement_sequence(&t);
        for &index in &self.identity_regions {
            let region = &self.technical_design.regions[index];
            let lo = self.technical_design.length - region.stop;
            let hi = self.technical_design.length - region.start;
            if d + hi > s.len()
                || s[d + lo..d + hi] != forward[lo..hi]
                || !region.constraint.matches(&t[region.start..region.stop])
            {
                evidence.reason = "identity_regions_not_shared_and_onlist";
                return Ok(evidence);
            }
            evidence.agreeing_barcode_region_ids.push(region.id.clone());
        }
        let mut sequence = b.sequence.as_bytes().to_vec();
        let mut quality = b.quality.as_bytes().to_vec();
        let mut copied = Vec::new();
        for (j, &base) in forward.as_bytes().iter().enumerate() {
            let donor = s.as_bytes().get(d + j).copied();
            let position = t.len() - 1 - j;
            if let Some(observed) = donor {
                if b"ACGT".contains(&base) && b"ACGT".contains(&observed) && base != observed {
                    evidence.reason = "conflicting_canonical_mate_bases";
                    return Ok(evidence);
                }
            }
            if base == b'N' {
                let Some(observed) = donor.filter(|v| b"ACGT".contains(v)) else {
                    evidence.reason = "N_without_observed_mate_base";
                    return Ok(evidence);
                };
                let phred = a.quality.as_bytes()[d + j] - 33;
                if phred < self.policy.minimum_donor_phred {
                    evidence.reason = "low_quality_donor";
                    return Ok(evidence);
                }
                let replacement =
                    reverse_complement_sequence(std::str::from_utf8(&[observed])?).as_bytes()[0];
                sequence[position] = replacement;
                quality[position] = a.quality.as_bytes()[d + j];
                copied.push(MateBase {
                    recipient_position: position,
                    donor_position: d + j,
                    original: b.sequence.as_bytes()[position] as char,
                    replacement: replacement as char,
                    donor_phred: phred,
                });
            }
        }
        let sequence = String::from_utf8(sequence)?;
        if !self
            .technical_design
            .matches(&sequence.to_ascii_uppercase())
        {
            evidence.reason = "technical_read_not_exact_after_observed_N_repair";
            return Ok(evidence);
        }
        evidence.retained_interval = Some([0, d]);
        if d < self.policy.minimum_retained_length {
            decisions[self.transcript] = rejected(Rejection::PairedTooShort);
            evidence.status = "rejected";
            evidence.reason = "retained_insert_below_minimum";
            return Ok(evidence);
        }
        decisions[self.transcript] = RecoveryDecision {
            rejection: None,
            reconstruction: Some(Reconstruction {
                sequence: a.sequence[..d].to_string(),
                quality: a.quality[..d].to_string(),
                types: BTreeSet::from([RecoveryType::ReadThroughTrim]),
                explanations: vec![vec![Edit {
                    kind: RecoveryType::ReadThroughTrim,
                    region_id: None,
                    input_interval: [d, a.sequence.len()],
                    output_interval: [d, d],
                }]],
            }),
        };
        let changed = !copied.is_empty();
        decisions[self.technical] = RecoveryDecision {
            rejection: None,
            reconstruction: Some(Reconstruction {
                sequence,
                quality: String::from_utf8(quality)?,
                types: BTreeSet::from([if changed {
                    RecoveryType::MateSupportedN
                } else {
                    RecoveryType::Perfect
                }]),
                explanations: if changed {
                    vec![copied
                        .iter()
                        .map(|c| Edit {
                            kind: RecoveryType::MateSupportedN,
                            region_id: self
                                .technical_design
                                .regions
                                .iter()
                                .find(|r| {
                                    r.start <= c.recipient_position && c.recipient_position < r.stop
                                })
                                .map(|r| r.id.clone()),
                            input_interval: [c.recipient_position, c.recipient_position + 1],
                            output_interval: [c.recipient_position, c.recipient_position + 1],
                        })
                        .collect()]
                } else {
                    vec![]
                },
            }),
        };
        evidence.status = "applied";
        evidence.reason = "shared_anchors_identities_and_observed_bases";
        evidence.copied_bases = copied;
        Ok(evidence)
    }
}
