//! Bounded reconstruction, separate from exact QC. Uniqueness is conditional on
//! the enabled rules, not proof of the original molecule or of a biological cause.

use crate::context::ResolvedInput;
use crate::sequence::{is_concrete_dna, project_read_slice, reverse_complement_sequence};
use anyhow::{bail, ensure, Context, Result};
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet, HashSet};

mod fixed_missing;
pub mod paired;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, clap::ValueEnum)]
#[serde(rename_all = "kebab-case")]
pub enum RecoveryType {
    Perfect,
    Substitution,
    PrefixInsertion,
    ReverseComplement,
    FixedInsertion,
    FixedDeletion,
    FixedMissing,
    #[value(skip)]
    ReadThroughTrim,
    #[value(skip)]
    MateSupportedN,
}

#[derive(Debug, Clone, Serialize)]
pub struct RecoveryPolicy {
    pub types: BTreeSet<RecoveryType>,
    pub max_substitutions: usize,
    pub max_prefix: usize,
}

#[derive(Debug, Clone)]
enum Constraint {
    Fixed(String),
    Onlist(std::sync::Arc<HashSet<String>>),
    Random,
}

impl Constraint {
    fn matches(&self, observed: &str) -> bool {
        match self {
            Self::Fixed(expected) => observed == expected,
            Self::Onlist(entries) => entries.contains(observed),
            Self::Random => true,
        }
    }
}

#[derive(Debug, Clone)]
struct Region {
    id: String,
    start: usize,
    stop: usize,
    full: bool,
    constraint: Constraint,
}

#[derive(Debug, Clone)]
pub struct RecoveryDesign {
    length: usize,
    regions: Vec<Region>,
}

#[derive(Debug, Clone, Serialize)]
pub struct Edit {
    pub kind: RecoveryType,
    pub region_id: Option<String>,
    /// Zero-based, half-open interval in the input FASTQ orientation.
    pub input_interval: [usize; 2],
    /// Zero-based, half-open interval in the corrected FASTQ orientation.
    pub output_interval: [usize; 2],
}

#[derive(Debug, Clone, Serialize)]
pub struct Reconstruction {
    pub sequence: String,
    pub quality: String,
    pub types: BTreeSet<RecoveryType>,
    /// Alternative edit histories can yield the same sequence. Quality is the
    /// per-position minimum across histories. Single-read inferred/changed bases
    /// are Q0; paired observed-base repairs retain the donor quality.
    pub explanations: Vec<Vec<Edit>>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Rejection {
    NonCanonical,
    NoCandidate,
    Ambiguous,
    PairedTooShort,
    InsufficientFixedSupport,
}

#[derive(Debug)]
pub struct RecoveryDecision {
    pub reconstruction: Option<Reconstruction>,
    pub rejection: Option<Rejection>,
}

impl RecoveryDesign {
    pub fn fingerprint(&self) -> String {
        let regions = self
            .regions
            .iter()
            .map(|r| {
                let (kind, entries) = match &r.constraint {
                    Constraint::Fixed(s) => ("fixed", vec![s.as_str()]),
                    Constraint::Onlist(list) => {
                        let mut values = list.iter().map(String::as_str).collect::<Vec<_>>();
                        values.sort_unstable();
                        ("onlist", values)
                    }
                    Constraint::Random => ("random", vec![]),
                };
                serde_json::json!({"id": r.id, "start": r.start, "stop": r.stop,
                "full": r.full, "kind": kind, "sequences": entries})
            })
            .collect::<Vec<_>>();
        ring::digest::digest(
            &ring::digest::SHA256,
            &serde_json::to_vec(&regions).expect("serializable design"),
        )
        .as_ref()
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
    }

    pub fn new(input: &ResolvedInput) -> Result<Self> {
        ensure!(
            input.read.min_len > 0 && input.read.min_len == input.read.max_len,
            "filter requires a fixed positive read length for '{}'",
            input.read.read_id
        );
        ensure!(
            input.indeterminate_regions.is_empty(),
            "filter requires determinate coordinates"
        );
        let length = usize::try_from(input.read.max_len)?;
        let mut regions = Vec::new();
        for r in &input.coordinates {
            let start = usize::try_from(r.start)?;
            let stop = usize::try_from(r.stop)?;
            ensure!(
                stop > start && stop <= length,
                "invalid filter region interval"
            );
            let negative = input.read.strand == "neg";
            let constraint = match r.region.sequence_type.as_str() {
                "fixed" => {
                    let sequence = project_read_slice(
                        &r.region.sequence,
                        r.region_offset as usize,
                        stop - start,
                        negative,
                    )
                    .context("fixed sequence does not cover its projected interval")?;
                    ensure!(
                        is_concrete_dna(&sequence),
                        "filter requires canonical fixed sequences"
                    );
                    Constraint::Fixed(sequence)
                }
                "onlist" => {
                    let (_, list) = input.projected_onlist(r)?;
                    ensure!(
                        !list.entries.is_empty(),
                        "empty projected onlist for '{}'",
                        r.region.region_id
                    );
                    Constraint::Onlist(list.entries)
                }
                "random" => Constraint::Random,
                other => bail!("unsupported filter sequence_type '{other}'"),
            };
            regions.push(Region {
                id: r.region.region_id.clone(),
                start,
                stop,
                full: r.region.min_len == (stop - start) as i64
                    && r.region.max_len == (stop - start) as i64,
                constraint,
            });
        }
        regions.sort_by_key(|r| r.start);
        let mut end = 0;
        for region in &regions {
            ensure!(
                region.start == end,
                "filter requires complete, nonoverlapping region coverage"
            );
            end = region.stop;
        }
        ensure!(
            end == length,
            "filter cannot reconstruct undeclared read bases"
        );
        Ok(Self { length, regions })
    }

    fn matches(&self, sequence: &str) -> bool {
        sequence.len() == self.length
            && is_concrete_dna(sequence)
            && self
                .regions
                .iter()
                .all(|r| r.constraint.matches(&sequence[r.start..r.stop]))
    }

    pub fn recover(
        &self,
        sequence: &str,
        quality: &str,
        policy: &RecoveryPolicy,
    ) -> Result<RecoveryDecision> {
        ensure!(
            sequence.len() == quality.len() && quality.bytes().all(|q| (33..=126).contains(&q)),
            "invalid FASTQ quality"
        );
        ensure!(
            policy.max_substitutions <= 2,
            "maximum supported substitution radius is 2"
        );
        if !is_concrete_dna(sequence) {
            if policy.types.contains(&RecoveryType::FixedMissing) {
                return self.recover_fixed_missing(sequence, quality);
            }
            return Ok(rejected(Rejection::NonCanonical));
        }
        let normalized = sequence.to_ascii_uppercase();
        // Exact agreement is a pass-through decision, not a correction search.
        // This applies even when the caller lists only correction types.
        if self.matches(&normalized) {
            return Ok(RecoveryDecision {
                reconstruction: Some(Reconstruction {
                    sequence: sequence.to_string(),
                    quality: quality.to_string(),
                    types: BTreeSet::from([RecoveryType::Perfect]),
                    explanations: vec![vec![]],
                }),
                rejection: None,
            });
        }
        let mut candidates = BTreeMap::<String, Reconstruction>::new();
        let mut add = |seq: String, qual: String, kind: RecoveryType, edits: Vec<Edit>| {
            if !self.matches(&seq.to_ascii_uppercase()) {
                return;
            }
            let key = seq.to_ascii_uppercase();
            if let Some(existing) = candidates.get_mut(&key) {
                existing.types.insert(kind);
                existing.explanations.push(edits);
                existing.quality = existing
                    .quality
                    .bytes()
                    .zip(qual.bytes())
                    .map(|(a, b)| a.min(b) as char)
                    .collect();
            } else {
                candidates.insert(
                    key,
                    Reconstruction {
                        sequence: seq,
                        quality: qual,
                        types: BTreeSet::from([kind]),
                        explanations: vec![edits],
                    },
                );
            }
        };
        // Search the entire radius, not only nearest entries. A farther allowed
        // identity is still a competing original under the stated error bound.
        let mut ambiguous_substitution = false;
        if policy.types.contains(&RecoveryType::Substitution) && sequence.len() == self.length {
            let mut corrected = sequence.as_bytes().to_vec();
            let mut corrected_quality = quality.as_bytes().to_vec();
            let mut edits = Vec::new();
            let mut possible = true;
            let mut ambiguous = false;
            for r in &self.regions {
                let observed = &normalized[r.start..r.stop];
                let choices = match &r.constraint {
                    Constraint::Random => vec![observed.to_string()],
                    Constraint::Fixed(expected) => {
                        if distance(observed, expected) <= policy.max_substitutions {
                            vec![expected.clone()]
                        } else {
                            vec![]
                        }
                    }
                    Constraint::Onlist(entries) => {
                        within_radius(observed, entries, policy.max_substitutions)
                    }
                };
                if choices.is_empty() {
                    possible = false;
                }
                if choices.len() > 1 {
                    ambiguous = true;
                }
                if let Some(choice) = choices.first() {
                    for (offset, (a, b)) in observed.bytes().zip(choice.bytes()).enumerate() {
                        if a != b {
                            let pos = r.start + offset;
                            corrected[pos] = b;
                            corrected_quality[pos] = b'!';
                            edits.push(Edit {
                                kind: RecoveryType::Substitution,
                                region_id: Some(r.id.clone()),
                                input_interval: [pos, pos + 1],
                                output_interval: [pos, pos + 1],
                            });
                        }
                    }
                }
            }
            if possible && ambiguous {
                ambiguous_substitution = true;
            }
            if possible && !ambiguous && !edits.is_empty() {
                add(
                    String::from_utf8(corrected)?,
                    String::from_utf8(corrected_quality)?,
                    RecoveryType::Substitution,
                    edits,
                );
            }
        }

        // Whole-read transformations need sequence evidence, not just random regions.
        let constrained = self
            .regions
            .iter()
            .filter(|r| !matches!(r.constraint, Constraint::Random))
            .count();
        let anchored = constrained >= 2
            && self
                .regions
                .iter()
                .any(|r| matches!(r.constraint, Constraint::Fixed(_)));
        if anchored
            && policy.types.contains(&RecoveryType::ReverseComplement)
            && sequence.len() == self.length
        {
            add(
                reverse_complement_sequence(sequence),
                quality.chars().rev().collect(),
                RecoveryType::ReverseComplement,
                vec![Edit {
                    kind: RecoveryType::ReverseComplement,
                    region_id: None,
                    input_interval: [0, sequence.len()],
                    output_interval: [0, self.length],
                }],
            );
        }
        if anchored
            && policy.types.contains(&RecoveryType::PrefixInsertion)
            && sequence.len() > self.length
        {
            let extra = sequence.len() - self.length;
            if extra <= policy.max_prefix {
                add(
                    sequence[extra..].to_string(),
                    quality[extra..].to_string(),
                    RecoveryType::PrefixInsertion,
                    vec![Edit {
                        kind: RecoveryType::PrefixInsertion,
                        region_id: None,
                        input_interval: [0, extra],
                        output_interval: [0, 0],
                    }],
                );
            }
        }

        for (i, r) in self.regions.iter().enumerate() {
            let Constraint::Fixed(expected) = &r.constraint else {
                continue;
            };
            // Only fully sequenced fixed regions with constrained neighbors. This
            // does not infer indels in arbitrary UMI/cDNA or complete clipped barcodes.
            if !r.full
                || i == 0
                || i + 1 == self.regions.len()
                || matches!(self.regions[i - 1].constraint, Constraint::Random)
                || matches!(self.regions[i + 1].constraint, Constraint::Random)
            {
                continue;
            }
            if policy.types.contains(&RecoveryType::FixedInsertion)
                && sequence.len() == self.length + 1
            {
                let observed = &normalized[r.start..r.stop + 1];
                for site in 1..expected.len() {
                    if without_base(observed, site) != *expected {
                        continue;
                    }
                    let pos = r.start + site;
                    add(
                        without_base(sequence, pos),
                        without_base(quality, pos),
                        RecoveryType::FixedInsertion,
                        vec![Edit {
                            kind: RecoveryType::FixedInsertion,
                            region_id: Some(r.id.clone()),
                            input_interval: [pos, pos + 1],
                            output_interval: [pos, pos],
                        }],
                    );
                }
            }
            if policy.types.contains(&RecoveryType::FixedDeletion)
                && (sequence.len() + 1 == self.length || sequence.len() == self.length)
                && expected.len() >= 3
            {
                let observed = &normalized[r.start..r.stop - 1];
                for site in 1..expected.len() - 1 {
                    if without_base(expected, site) != observed {
                        continue;
                    }
                    let pos = r.start + site;
                    let mut seq = sequence[..self.length - 1].to_string();
                    seq.insert(pos, expected.as_bytes()[site] as char);
                    let mut qual = quality[..self.length - 1].to_string();
                    qual.insert(pos, '!');
                    let mut edits = vec![Edit {
                        kind: RecoveryType::FixedDeletion,
                        region_id: Some(r.id.clone()),
                        input_interval: [pos, pos],
                        output_interval: [pos, pos + 1],
                    }];
                    if sequence.len() == self.length {
                        edits.push(Edit {
                            kind: RecoveryType::FixedDeletion,
                            region_id: None,
                            input_interval: [self.length - 1, self.length],
                            output_interval: [self.length, self.length],
                        });
                    }
                    add(seq, qual, RecoveryType::FixedDeletion, edits);
                }
            }
        }
        if ambiguous_substitution || candidates.len() > 1 {
            return Ok(rejected(Rejection::Ambiguous));
        }
        Ok(match candidates.into_values().next() {
            Some(reconstruction) => RecoveryDecision {
                reconstruction: Some(reconstruction),
                rejection: None,
            },
            None => rejected(Rejection::NoCandidate),
        })
    }
}

fn rejected(reason: Rejection) -> RecoveryDecision {
    RecoveryDecision {
        reconstruction: None,
        rejection: Some(reason),
    }
}

fn distance(a: &str, b: &str) -> usize {
    a.bytes().zip(b.bytes()).filter(|(a, b)| a != b).count()
}

fn without_base(sequence: &str, position: usize) -> String {
    format!("{}{}", &sequence[..position], &sequence[position + 1..])
}

fn within_radius(observed: &str, entries: &HashSet<String>, radius: usize) -> Vec<String> {
    fn visit(
        word: &mut [u8],
        entries: &HashSet<String>,
        remaining: usize,
        start: usize,
        found: &mut Vec<String>,
    ) {
        if found.len() >= 2 {
            return;
        }
        let value = std::str::from_utf8(word).expect("canonical DNA");
        if entries.contains(value) {
            found.push(value.to_string());
        }
        if remaining == 0 || found.len() >= 2 {
            return;
        }
        for i in start..word.len() {
            let old = word[i];
            for base in b"ACGT" {
                if *base == old {
                    continue;
                }
                word[i] = *base;
                visit(word, entries, remaining - 1, i + 1, found);
                if found.len() >= 2 {
                    break;
                }
            }
            word[i] = old;
            if found.len() >= 2 {
                break;
            }
        }
    }
    let mut found = Vec::new();
    visit(
        &mut observed.as_bytes().to_vec(),
        entries,
        radius,
        0,
        &mut found,
    );
    found
}

#[cfg(test)]
mod tests {
    use super::*;

    const CLEAN: &str = "AGACGTGATCCTATAGG";

    #[test]
    fn parse_exact_match_precedes_indel_search() {
        // Saved Parse reservoir record 35; both BC1 strings occur in the
        // projected onlist. The fixture retains just those identities.
        let sequence = "CTAGTCTCCATAGGATGAGTGGCCGATGTTTCGCATCGGCGTACGACTCGCTGATCATCCACGTGCTTGAGACTGTGGATTTGGCA";
        let alternate = "CTAGTCTCCATAGGATGAGTGGCCGATGTTTCGCATCGGCGTACGACTCGCTGATCATCCACGTGCTTGAGACTGTGGGATTTGGC";
        let regions = vec![
            (0, 10, Constraint::Random),
            (
                10,
                18,
                Constraint::Onlist(HashSet::from(["TAGGATGA".into()]).into()),
            ),
            (
                18,
                48,
                Constraint::Fixed("GTGGCCGATGTTTCGCATCGGCGTACGACT".into()),
            ),
            (
                48,
                56,
                Constraint::Onlist(HashSet::from(["CGCTGATC".into()]).into()),
            ),
            (56, 78, Constraint::Fixed("ATCCACGTGCTTGAGACTGTGG".into())),
            (
                78,
                86,
                Constraint::Onlist(HashSet::from(["ATTTGGCA".into(), "GATTTGGC".into()]).into()),
            ),
        ]
        .into_iter()
        .enumerate()
        .map(|(i, (start, stop, constraint))| Region {
            id: format!("r{i}"),
            start,
            stop,
            full: true,
            constraint,
        })
        .collect();
        let d = RecoveryDesign {
            length: 86,
            regions,
        };
        assert!(d.matches(sequence));
        assert!(d.matches(alternate));
        let quality = "I".repeat(86);
        assert_eq!(
            d.recover(sequence, &quality, &policy(&[RecoveryType::Perfect]))
                .unwrap()
                .reconstruction
                .unwrap()
                .sequence,
            sequence
        );
        assert_eq!(
            d.recover(sequence, &quality, &policy(&[RecoveryType::FixedDeletion]))
                .unwrap()
                .reconstruction
                .unwrap()
                .sequence,
            sequence
        );
        assert_eq!(
            d.recover(
                sequence,
                &quality,
                &policy(&[RecoveryType::Perfect, RecoveryType::FixedDeletion])
            )
            .unwrap()
            .reconstruction
            .unwrap()
            .quality,
            quality
        );
    }

    fn design() -> RecoveryDesign {
        let regions = vec![
            (0, 2, Constraint::Random),
            (
                2,
                6,
                Constraint::Onlist(HashSet::from(["ACGT".into(), "TGCA".into()]).into()),
            ),
            (6, 11, Constraint::Fixed("GATCC".into())),
            (
                11,
                15,
                Constraint::Onlist(HashSet::from(["TATA".into(), "CGCG".into()]).into()),
            ),
            (15, 17, Constraint::Random),
        ]
        .into_iter()
        .enumerate()
        .map(|(i, (start, stop, constraint))| Region {
            id: format!("r{i}"),
            start,
            stop,
            full: true,
            constraint,
        })
        .collect();
        RecoveryDesign {
            length: 17,
            regions,
        }
    }
    fn policy(types: &[RecoveryType]) -> RecoveryPolicy {
        RecoveryPolicy {
            types: types.iter().copied().collect(),
            max_substitutions: 1,
            max_prefix: 4,
        }
    }
    fn run(sequence: &str, types: &[RecoveryType]) -> RecoveryDecision {
        design()
            .recover(sequence, &"I".repeat(sequence.len()), &policy(types))
            .unwrap()
    }

    #[test]
    fn perfect_preserves_bases_quality_and_does_not_claim_umi_truth() {
        let sequence = CLEAN.to_ascii_lowercase();
        let quality = "!#$%&'()*+,-./012";
        let result = design()
            .recover(&sequence, quality, &policy(&[RecoveryType::Perfect]))
            .unwrap()
            .reconstruction
            .unwrap();
        assert_eq!(result.sequence, sequence);
        assert_eq!(result.quality, quality);
        assert!(
            run(&CLEAN.replacen("AG", "AA", 1), &[RecoveryType::Perfect])
                .reconstruction
                .is_some()
        );
        assert_eq!(
            run(
                &CLEAN.replacen("AG", "AN", 1),
                &[RecoveryType::Perfect, RecoveryType::Substitution]
            )
            .rejection,
            Some(Rejection::NonCanonical)
        );
    }

    #[test]
    fn unique_substitutions_are_bounded_per_region_and_receive_q0() {
        let bad = "AGACGAGATGCTATAGG";
        let result = run(bad, &[RecoveryType::Substitution])
            .reconstruction
            .unwrap();
        assert_eq!(result.sequence, CLEAN);
        assert_eq!(result.quality.as_bytes()[5], b'!');
        assert_eq!(result.quality.as_bytes()[9], b'!');
        assert_eq!(result.quality.bytes().filter(|b| *b == b'!').count(), 2);
        let lower = run(&bad.to_ascii_lowercase(), &[RecoveryType::Substitution])
            .reconstruction
            .unwrap();
        assert_eq!(&lower.sequence[..2], "ag");
        assert_eq!(&lower.sequence[15..], "gg");
        assert_eq!(lower.sequence.to_ascii_uppercase(), CLEAN);
        assert!(run(CLEAN, &[RecoveryType::Substitution])
            .reconstruction
            .is_some());
        assert!(run("AGACGAGGGGCTATAGG", &[RecoveryType::Substitution])
            .reconstruction
            .is_none());
    }

    #[test]
    fn entire_radius_not_nearest_only_and_not_first_candidate() {
        let entries = HashSet::from(["AAAA".into(), "AACC".into()]);
        assert_eq!(within_radius("AAAC", &entries, 1).len(), 2);
        assert_eq!(within_radius("AAAA", &entries, 2).len(), 2);
        let mut d = design();
        d.regions[1].constraint =
            Constraint::Onlist(HashSet::from(["ACGT".into(), "ACGA".into()]).into());
        let result = d
            .recover(
                &CLEAN.replace("GATCC", "GGTCC"),
                &"I".repeat(17),
                &policy(&[RecoveryType::Perfect, RecoveryType::Substitution]),
            )
            .unwrap();
        assert_eq!(result.rejection, Some(Rejection::Ambiguous));
    }

    #[test]
    fn radius_search_matches_exhaustive_enumeration() {
        let entries: HashSet<String> = HashSet::from(["ACGT".into(), "TGCA".into(), "AAAA".into()]);
        for code in 0..256 {
            let word: String = (0..4)
                .map(|i| b"ACGT"[(code >> (2 * i)) & 3] as char)
                .collect();
            for radius in 0..=2 {
                let expected = entries
                    .iter()
                    .filter(|e| distance(&word, e) <= radius)
                    .count()
                    .min(2);
                assert_eq!(within_radius(&word, &entries, radius).len(), expected);
            }
        }
    }

    #[test]
    fn prefix_shift_requires_complete_observed_design_and_no_substitutions() {
        let seq = format!("TC{CLEAN}");
        let qual = format!("!!{}", "I".repeat(17));
        let result = design()
            .recover(&seq, &qual, &policy(&[RecoveryType::PrefixInsertion]))
            .unwrap()
            .reconstruction
            .unwrap();
        assert_eq!(result.sequence, CLEAN);
        assert_eq!(result.quality, "I".repeat(17));
        assert!(run(&seq[..17], &[RecoveryType::PrefixInsertion])
            .reconstruction
            .is_none());
        assert!(run(
            &format!("TC{}", CLEAN.replacen("GATCC", "GGTCC", 1)),
            &[RecoveryType::PrefixInsertion, RecoveryType::Substitution]
        )
        .reconstruction
        .is_none());
    }

    #[test]
    fn reverse_complement_reverses_quality_not_complements_it() {
        let quality = "!#$%&'()*+,-./012";
        let result = design()
            .recover(
                &reverse_complement_sequence(CLEAN),
                quality,
                &policy(&[RecoveryType::ReverseComplement]),
            )
            .unwrap()
            .reconstruction
            .unwrap();
        assert_eq!(result.sequence, CLEAN);
        assert_eq!(result.quality, quality.chars().rev().collect::<String>());
    }

    #[test]
    fn fixed_indels_require_exact_brackets_and_keep_every_unknown_base() {
        let deletion = without_base(CLEAN, 8);
        for seq in [&deletion, &format!("{deletion}A")] {
            let result = run(seq, &[RecoveryType::FixedDeletion])
                .reconstruction
                .unwrap();
            assert_eq!(result.sequence, CLEAN);
            assert_eq!(result.quality.as_bytes()[8], b'!');
        }
        let mut insertion = CLEAN.to_string();
        insertion.insert(8, 'G');
        assert_eq!(
            run(&insertion, &[RecoveryType::FixedInsertion])
                .reconstruction
                .unwrap()
                .sequence,
            CLEAN
        );
        assert!(run(&insertion[..17], &[RecoveryType::FixedInsertion])
            .reconstruction
            .is_none());
        assert!(run(
            &deletion.replacen("ACGT", "ACGA", 1),
            &[RecoveryType::FixedDeletion, RecoveryType::Substitution]
        )
        .reconstruction
        .is_none());
        assert!(run(&without_base(CLEAN, 0), &[RecoveryType::FixedDeletion])
            .reconstruction
            .is_none());
    }

    #[test]
    fn equivalent_indel_sites_merge_and_use_conservative_quality() {
        let mut d = design();
        d.regions[2].constraint = Constraint::Fixed("AAAAA".into());
        let seq = CLEAN.replace("GATCC", "AAAA");
        let result = d
            .recover(
                &seq,
                &"I".repeat(seq.len()),
                &policy(&[RecoveryType::FixedDeletion]),
            )
            .unwrap()
            .reconstruction
            .unwrap();
        assert_eq!(result.explanations.len(), 3);
        assert_eq!(&result.quality[7..10], "!!!");
        assert_eq!(result.sequence, CLEAN.replace("GATCC", "AAAAA"));
    }

    #[test]
    fn exact_matches_win_but_competing_corrections_remain_ambiguous() {
        let mut d = RecoveryDesign {
            length: 6,
            regions: vec![
                Region {
                    id: "left".into(),
                    start: 0,
                    stop: 2,
                    full: true,
                    constraint: Constraint::Fixed("AT".into()),
                },
                Region {
                    id: "umi".into(),
                    start: 2,
                    stop: 4,
                    full: true,
                    constraint: Constraint::Random,
                },
                Region {
                    id: "right".into(),
                    start: 4,
                    stop: 6,
                    full: true,
                    constraint: Constraint::Fixed("AT".into()),
                },
            ],
        };
        assert_eq!(
            d.recover(
                "ATAAAT",
                "IIIIII",
                &policy(&[RecoveryType::Perfect, RecoveryType::ReverseComplement])
            )
            .unwrap()
            .reconstruction
            .unwrap()
            .sequence,
            "ATAAAT"
        );
        d.regions[0].constraint = Constraint::Fixed("AC".into());
        assert_eq!(
            d.recover(
                "ATAAGT",
                "IIIIII",
                &policy(&[RecoveryType::Substitution, RecoveryType::ReverseComplement])
            )
            .unwrap()
            .rejection,
            Some(Rejection::Ambiguous)
        );
    }

    #[test]
    fn boundary_indels_and_unanchored_shifts_are_not_searched() {
        assert!(run(&without_base(CLEAN, 6), &[RecoveryType::FixedDeletion])
            .reconstruction
            .is_none());
        let d = RecoveryDesign {
            length: 3,
            regions: vec![Region {
                id: "umi".into(),
                start: 0,
                stop: 3,
                full: true,
                constraint: Constraint::Random,
            }],
        };
        assert!(d
            .recover("ACGT", "IIII", &policy(&[RecoveryType::PrefixInsertion]))
            .unwrap()
            .reconstruction
            .is_none());
        assert!(d
            .recover("ACG", "III", &policy(&[RecoveryType::ReverseComplement]))
            .unwrap()
            .reconstruction
            .is_some());
    }
}
