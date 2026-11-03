//! Read-coordinate hypotheses from sequence evidence. No reference assay enters prediction.
pub mod resources;
mod templates;

use anyhow::{ensure, Result};
use resources::{Catalog, Knowledge};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

/// An equally scored catalog/orientation at the same selected interval.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord)]
pub struct CatalogAlternative {
    pub catalog_sha256: String,
    pub orientation: String,
    pub support_counts: [usize; 2],
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Region {
    pub start: usize,
    pub end: usize,
    pub class: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub consensus: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub catalog_sha256: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub orientation: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub support_counts: Option<[usize; 2]>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub start_evidence: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub catalog_alternatives: Vec<CatalogAlternative>,
}
impl Region {
    fn new(start: usize, end: usize, class: &str) -> Self {
        Self {
            start,
            end,
            class: class.into(),
            consensus: None,
            catalog_sha256: None,
            orientation: None,
            support_counts: None,
            start_evidence: None,
            catalog_alternatives: Vec::new(),
        }
    }
}
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Candidate {
    pub model: String,
    pub coordinate_system: String,
    pub observed_extent: usize,
    pub regions: Vec<Region>,
    pub component: String,
    pub input_records: [usize; 2],
    pub component_records: [usize; 2],
    pub low_complexity_onsets: Vec<usize>,
    pub template_completion: templates::Completion,
}

fn base(b: u8) -> Option<usize> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}
pub(crate) fn code(word: &[u8], reverse: bool) -> Option<u64> {
    let mut value = 0u64;
    if reverse {
        for b in word.iter().rev() {
            value = (value << 2) | (3 - base(*b)? as u64);
        }
    } else {
        for b in word {
            value = (value << 2) | base(*b)? as u64;
        }
    }
    Some(value)
}
fn entropy(counts: impl Iterator<Item = usize>) -> f64 {
    let counts: Vec<_> = counts.collect();
    let total = counts.iter().sum::<usize>() as f64;
    counts
        .into_iter()
        .filter(|n| *n > 0)
        .map(|n| {
            let p = n as f64 / total;
            -p * p.log2()
        })
        .sum()
}
pub(crate) fn sequence_entropy(s: &[u8]) -> f64 {
    entropy((0..4).map(|b| s.iter().filter(|x| base(**x) == Some(b)).count()))
}
pub(crate) fn fixed_match(read: &[u8], start: usize, expected: &[u8]) -> bool {
    let Some(window) = read.get(start..start + expected.len()) else {
        return false;
    };
    let mut missing = 0;
    for (a, b) in window.iter().zip(expected) {
        if base(*a).is_none() {
            missing += 1;
        } else if a != b {
            return false;
        }
    }
    missing <= usize::from(expected.len() >= 13)
}
pub(crate) fn catalog_match(read: &[u8], start: usize, c: &Catalog, reverse: bool) -> Option<u64> {
    let code = code(read.get(start..start + c.width)?, reverse)?;
    c.codes.contains(&code).then_some(code)
}
fn component(parts: [&[Vec<u8>]; 2]) -> ([Vec<&[u8]>; 2], bool) {
    let filtered = parts.map(|p| {
        p.iter()
            .filter(|s| {
                (0..4)
                    .map(|b| s.iter().filter(|x| base(**x) == Some(b)).count())
                    .max()
                    .unwrap_or(0) as f64
                    / (s.len() as f64)
                    < 0.9
            })
            .map(Vec::as_slice)
            .collect::<Vec<_>>()
    });
    if (0..2).all(|i| {
        filtered[i].len() >= 100
            && (0.1..=0.9).contains(&(filtered[i].len() as f64 / parts[i].len() as f64))
    }) {
        (filtered, true)
    } else {
        (parts.map(|p| p.iter().map(Vec::as_slice).collect()), false)
    }
}

/// Disjoint discovery and confirmation records are supplied by the caller.
/// Quality scores are validated at input; the selected model uses all called bases (Q0).
pub fn infer(
    discovery: &[Vec<u8>],
    selection: &[Vec<u8>],
    knowledge: &Knowledge,
) -> Result<Candidate> {
    ensure!(
        !discovery.is_empty() && !selection.is_empty(),
        "inference requires two nonempty read subsets"
    );
    ensure!(
        discovery
            .iter()
            .chain(selection)
            .all(|r| !r.is_empty() && r.iter().all(u8::is_ascii_uppercase)),
        "inference requires nonempty uppercase sequence strings"
    );
    let mut lengths: Vec<_> = discovery.iter().map(Vec::len).collect();
    lengths.sort_unstable();
    let extent = lengths[(lengths.len() - 1) / 2];
    ensure!(
        (1..=2048).contains(&extent),
        "median read length must be in 1..2048"
    );
    let (parts, filtered) = component([discovery, selection]);
    let mut hits = Vec::new();
    for c in &knowledge.catalogs {
        if c.width > extent {
            continue;
        }
        let chance = c.codes.len() as f64 / 4f64.powi(c.width as i32);
        if chance > 0.01 {
            continue;
        }
        for start in 0..=extent - c.width {
            for reverse in [false, true] {
                let mut counts = BTreeMap::new();
                for r in &parts[0] {
                    if let Some(word) = catalog_match(r, start, c, reverse) {
                        *counts.entry(word).or_insert(0usize) += 1;
                    }
                }
                let ns = [
                    counts.values().sum::<usize>(),
                    parts[1]
                        .iter()
                        .filter(|r| catalog_match(r, start, c, reverse).is_some())
                        .count(),
                ];
                let support = support(ns, &parts);
                let variable =
                    counts.len() >= 4 && entropy(counts.values().copied()) >= 1. && support >= 0.5;
                let edge = (8..=12).contains(&c.width)
                    && c.codes.len() <= 384
                    && support >= 0.9
                    && (start == 0 || start + c.width == extent);
                if variable || edge {
                    let mut r = Region::new(start, start + c.width, "catalog");
                    r.catalog_sha256 = Some(c.sha256.clone());
                    r.orientation = Some(
                        if reverse {
                            "reverse_complement"
                        } else {
                            "forward"
                        }
                        .into(),
                    );
                    r.support_counts = Some(ns);
                    hits.push((r, support * -chance.ln()));
                }
            }
        }
    }
    let mut anchors = select_intervals(hits, extent);
    let mut blocked = vec![false; extent];
    for r in &anchors {
        blocked[r.start..r.end].fill(true);
    }
    let full_words: BTreeSet<_> = knowledge
        .motifs
        .iter()
        .flat_map(|s| [s.clone(), crate::sequence::reverse_complement_sequence(s)])
        .collect();
    let mut motifs = Vec::new();
    let mut seen = BTreeSet::new();
    for word in &knowledge.motifs {
        for sequence in [
            word.clone(),
            crate::sequence::reverse_complement_sequence(word),
        ] {
            // Clipped occurrences affect first-insertion tie order when the same
            // string is also a complete motif. Only complete strings can be anchors.
            let word = sequence;
            for offset in (12isize - word.len() as isize).min(0)..extent as isize - 7 {
                let start = offset.max(0) as usize;
                let end = (extent as isize).min(offset + word.len() as isize) as usize;
                let sequence = word
                    [(start as isize - offset) as usize..(end as isize - offset) as usize]
                    .to_owned();
                let width = end - start;
                if width < if width == word.len() { 8 } else { 12 }
                    || !full_words.contains(&sequence)
                    || sequence_entropy(sequence.as_bytes()) < 1.
                {
                    continue;
                }
                if blocked[start..start + width].iter().any(|b| *b)
                    || !seen.insert((start, sequence.clone()))
                {
                    continue;
                }
                let ns = parts.each_ref().map(|p| {
                    p.iter()
                        .filter(|r| fixed_match(r, start, sequence.as_bytes()))
                        .count()
                });
                let fraction = support(ns, &parts);
                if fraction >= 0.25 {
                    let mut r = Region::new(start, start + width, "conserved");
                    r.consensus = Some(sequence.clone());
                    r.support_counts = Some(ns);
                    motifs.push((
                        r,
                        fraction * width as f64 * sequence_entropy(sequence.as_bytes()),
                    ));
                }
            }
        }
    }
    anchors.extend(select_intervals(motifs, extent));
    for r in &anchors {
        blocked[r.start..r.end].fill(true);
    }
    let (mask, consensus) = conservation(&parts[0], extent, &blocked);
    let (selection_mask, selection_consensus) = conservation(&parts[1], extent, &blocked);
    let mut onsets = Vec::new();
    let mut i = 0;
    while i < extent {
        let start = i;
        while i < extent && mask[i] == mask[start] {
            i += 1;
        }
        if !mask[start] {
            continue;
        }
        let sequence = &consensus[start..i];
        if sequence.iter().all(|b| *b == sequence[0]) {
            if start > 0
                && selection_mask[start]
                && !selection_mask[start - 1]
                && selection_consensus[start] == sequence[0]
            {
                onsets.push(start);
            }
        } else {
            let mut r = Region::new(start, i, "conserved");
            r.consensus = Some(String::from_utf8(sequence.to_vec())?);
            anchors.push(r);
        }
    }
    let mut cuts = BTreeSet::from([0, extent]);
    cuts.extend(onsets.iter().copied());
    for r in &anchors {
        cuts.extend([r.start, r.end]);
    }
    let by_start: BTreeMap<_, _> = anchors.into_iter().map(|r| (r.start, r)).collect();
    let cuts: Vec<_> = cuts.into_iter().collect();
    let regions = cuts
        .windows(2)
        .map(|w| {
            by_start
                .get(&w[0])
                .cloned()
                .unwrap_or_else(|| Region::new(w[0], w[1], "unresolved"))
        })
        .collect();
    let mut candidate = Candidate {
        model: "supported_anchors_v1".into(),
        coordinate_system: "FASTQ orientation; zero-based half-open".into(),
        observed_extent: extent,
        regions,
        component: if filtered { "nonhomopolymer" } else { "all" }.into(),
        input_records: [discovery.len(), selection.len()],
        component_records: [parts[0].len(), parts[1].len()],
        low_complexity_onsets: onsets,
        template_completion: Default::default(),
    };
    templates::complete(&mut candidate, &parts, knowledge)?;
    Ok(candidate)
}
fn support(ns: [usize; 2], parts: &[Vec<&[u8]>; 2]) -> f64 {
    (ns[0] as f64 / parts[0].len() as f64).min(ns[1] as f64 / parts[1].len() as f64)
}
fn select_intervals(hits: Vec<(Region, f64)>, extent: usize) -> Vec<Region> {
    let mut scores = vec![0.; extent + 1];
    let mut paths: Vec<Vec<usize>> = vec![vec![]; extent + 1];
    for end in 1..=extent {
        scores[end] = scores[end - 1];
        paths[end] = paths[end - 1].clone();
        for (i, (r, weight)) in hits.iter().enumerate().filter(|(_, h)| h.0.end == end) {
            let score = scores[r.start] + weight;
            if score > scores[end] {
                scores[end] = score;
                paths[end] = paths[r.start].clone();
                paths[end].push(i);
            }
        }
    }
    paths[extent]
        .iter()
        .map(|i| {
            let (selected, weight) = &hits[*i];
            let mut region = selected.clone();
            if selected.catalog_sha256.is_some() {
                // Preserve the validated selection rule, but do not hide equally supported lists.
                region.catalog_alternatives = hits
                    .iter()
                    .enumerate()
                    .filter_map(|(j, (r, score))| {
                        if j == *i
                            || r.start != selected.start
                            || r.end != selected.end
                            || score != weight
                        {
                            return None;
                        }
                        Some(CatalogAlternative {
                            catalog_sha256: r.catalog_sha256.clone()?,
                            orientation: r.orientation.clone()?,
                            support_counts: r.support_counts?,
                        })
                    })
                    .collect();
                region.catalog_alternatives.sort();
                region.catalog_alternatives.dedup();
            }
            region
        })
        .collect()
}
fn conservation(reads: &[&[u8]], extent: usize, blocked: &[bool]) -> (Vec<bool>, Vec<u8>) {
    let mut counts = vec![[0usize; 4]; extent];
    for read in reads {
        for (i, b) in read.iter().take(extent).enumerate() {
            if let Some(b) = base(*b) {
                counts[i][b] += 1;
            }
        }
    }
    let mut background = [0.5; 4];
    for c in &counts {
        for b in 0..4 {
            background[b] += c[b] as f64;
        }
    }
    let total: f64 = background.iter().sum();
    for b in &mut background {
        *b /= total;
    }
    let mut scores = [0., -1.5];
    let mut history = Vec::new();
    let mut consensus = Vec::new();
    for (i, c) in counts.iter().enumerate() {
        let mut b = 0;
        for j in 1..4 {
            if c[j] > c[b] {
                b = j;
            }
        }
        consensus.push(b"ACGT"[b]);
        let coverage = c.iter().sum::<usize>();
        let d = c[b] as f64 / coverage.max(1) as f64;
        let p = background[b];
        let mut emission = d * (0.95 / p).ln() + (1. - d) * ((1. - 0.95) / (1. - p)).ln();
        if d < 0.75 {
            emission = emission.min(d - 0.75);
        }
        if blocked[i] || (coverage as f64) < reads.len() as f64 * 0.5 {
            emission = -1e6;
        }
        let parents = [
            usize::from(scores[1] - 1.5 > scores[0]),
            usize::from(scores[1] > scores[0] - 1.5),
        ];
        scores = [
            scores[parents[0]] - if parents[0] == 1 { 1.5 } else { 0. },
            scores[parents[1]] - if parents[1] == 0 { 1.5 } else { 0. } + emission,
        ];
        history.push(parents);
    }
    let mut state = usize::from(scores[1] > scores[0]);
    let mut mask = vec![false; extent];
    for i in (0..extent).rev() {
        mask[i] = state == 1;
        state = history[i][state];
    }
    let mut i = 0;
    while i < extent {
        let start = i;
        while i < extent && mask[i] == mask[start] {
            i += 1;
        }
        if mask[start] && i - start < 4 {
            mask[start..i].fill(false);
        }
    }
    (mask, consensus)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn clipped_motifs_preserve_full_motif_tie_order() {
        let reads = vec![b"GACGTACGTACA".to_vec(), b"CAGGTACGTACA".to_vec()];
        let knowledge = Knowledge {
            motifs: vec![
                "AGACGTACGTACA".into(),
                "CAGGTACGTACA".into(),
                "GACGTACGTACA".into(),
            ],
            ..Default::default()
        };
        let candidate = infer(&reads, &reads, &knowledge).unwrap();
        assert_eq!(
            candidate.regions[0].consensus.as_deref(),
            Some("GACGTACGTACA")
        );
    }
    #[test]
    fn conflicting_templates_do_not_invent_unanimous_boundaries() {
        let reads: Vec<_> = b"ACGT"
            .iter()
            .map(|b| [b"ACGTACGT".to_vec(), vec![*b; 16]].concat())
            .collect();
        let templates=[4,6].map(|n|serde_json::from_value(serde_json::json!({"id":format!("template{n}"),"regions":[{"min_len":8,"max_len":8,"sequence_type":"fixed","sequence":"ACGTACGT"},{"min_len":n,"max_len":n,"sequence_type":"random"},{"min_len":16-n,"max_len":16-n,"sequence_type":"random"}]})).unwrap()).to_vec();
        let knowledge = Knowledge {
            templates,
            ..Default::default()
        };
        let candidate = infer(&reads, &reads, &knowledge).unwrap();
        assert_eq!(candidate.template_completion.status, "ambiguous");
        assert!(candidate.template_completion.added_boundaries.is_empty());
        assert_eq!(candidate.template_completion.alternative_ids.len(), 2);
    }
    #[test]
    fn compatible_fixed_matches_do_not_count_padding_as_missing_calls() {
        let word = b"ACGTACGTACGTA";
        assert!(fixed_match(b"ACGTACGTACGTN", 0, word));
        assert!(!fixed_match(b"ACGTACGTACGT", 0, word));
        assert!(!fixed_match(b"ACGTACGTACGTG", 0, word));
        assert!(!fixed_match(b"ACGTACGTACGNN", 0, word));
        assert!(!fixed_match(b"ACGTACGN", 0, b"ACGTACGT"));
    }
    #[test]
    fn interval_ties_preserve_the_first_path_and_never_overlap() {
        let a = Region::new(0, 8, "first");
        let b = Region::new(0, 8, "second");
        let c = Region::new(8, 12, "third");
        assert_eq!(
            select_intervals(vec![(a.clone(), 1.), (b, 1.), (c.clone(), 1.)], 12),
            vec![a, c]
        );
    }
    #[test]
    fn reverse_catalog_requires_complete_canonical_windows() {
        let c = resources::Catalog {
            path: "unused".into(),
            sha256: "test".into(),
            width: 8,
            codes: std::collections::HashSet::from([code(b"AACCGGTA", false).unwrap()]),
        };
        assert!(catalog_match(b"TACCGGTT", 0, &c, true).is_some());
        assert!(catalog_match(b"TACCGGT", 0, &c, true).is_none());
        assert!(catalog_match(b"TACCGGTN", 0, &c, true).is_none());
        assert!(catalog_match(b"TACCGGTT", 0, &c, false).is_none());
    }
}
