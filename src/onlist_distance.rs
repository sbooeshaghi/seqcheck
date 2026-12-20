//! Optional nearest-list diagnostics. These never decide QC or reconstruction.

use crate::report::ResultBuilder;
use serde::Serialize;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fmt;
use std::str::FromStr;

const CACHE_LIMIT: usize = 4096;

#[derive(Debug, Clone, Default, clap::Args)]
pub struct DistanceArgs {
    #[arg(
        long,
        value_name = "METRIC[:N]",
        help = "Diagnose onlist differences: hamming or levenshtein, optionally :1 or :2 (default :1); never changes exact QC or reads"
    )]
    pub distance: Option<Distance>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Metric {
    Hamming,
    Levenshtein,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub struct Distance {
    metric: Metric,
    maximum: usize,
}

impl FromStr for Distance {
    type Err = String;

    fn from_str(value: &str) -> Result<Self, Self::Err> {
        let (metric, maximum) = value.split_once(':').unwrap_or((value, "1"));
        let metric = match metric {
            "hamming" => Metric::Hamming,
            "levenshtein" => Metric::Levenshtein,
            _ => return Err("expected hamming[:1|2] or levenshtein[:1|2]".into()),
        };
        let maximum = maximum
            .parse::<usize>()
            .map_err(|_| "distance limit must be 1 or 2")?;
        if !(1..=2).contains(&maximum) {
            return Err("distance limit must be 1 or 2".into());
        }
        Ok(Self { metric, maximum })
    }
}

impl fmt::Display for Distance {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{}:{}",
            match self.metric {
                Metric::Hamming => "hamming",
                Metric::Levenshtein => "levenshtein",
            },
            self.maximum
        )
    }
}

#[derive(Debug, Clone)]
struct Candidates {
    distance: Option<usize>,
    nearest: Vec<String>,
    multiple_within_radius: bool,
}

fn hamming(a: &[u8], b: &[u8]) -> usize {
    if a.len() != b.len() {
        return usize::MAX;
    }
    a.iter().zip(b).filter(|(a, b)| a != b).count()
}

fn levenshtein(a: &[u8], b: &[u8]) -> usize {
    let mut previous: Vec<usize> = (0..=b.len()).collect();
    let mut current = vec![0; b.len() + 1];
    for (i, x) in a.iter().enumerate() {
        current[0] = i + 1;
        for (j, y) in b.iter().enumerate() {
            current[j + 1] = (previous[j] + usize::from(x != y))
                .min(previous[j + 1] + 1)
                .min(current[j] + 1);
        }
        std::mem::swap(&mut previous, &mut current);
    }
    previous[b.len()]
}

fn one_edit(word: &str, metric: Metric, mut visit: impl FnMut(String)) {
    let bytes = word.as_bytes();
    for i in 0..bytes.len() {
        for &base in b"ACGT" {
            if bytes[i] != base {
                let mut next = bytes.to_vec();
                next[i] = base;
                visit(String::from_utf8(next).unwrap());
            }
        }
        if metric == Metric::Levenshtein {
            let mut next = bytes.to_vec();
            next.remove(i);
            visit(String::from_utf8(next).unwrap());
        }
    }
    if metric == Metric::Levenshtein {
        for i in 0..=bytes.len() {
            for &base in b"ACGT" {
                let mut next = bytes.to_vec();
                next.insert(i, base);
                visit(String::from_utf8(next).unwrap());
            }
        }
    }
}

fn candidates(word: &str, entries: &HashSet<String>, settings: Distance) -> Candidates {
    let mut found = Candidates {
        distance: None,
        nearest: vec![],
        multiple_within_radius: false,
    };
    let mut hits = 0;
    let mut retain = |candidate: &str, distance: usize| {
        hits += 1;
        found.multiple_within_radius = hits > 1;
        match found.distance {
            Some(best) if distance > best => {}
            Some(best) if distance == best => {
                if found.nearest.len() < 2 {
                    found.nearest.push(candidate.to_string());
                }
            }
            _ => {
                found.distance = Some(distance);
                found.nearest = vec![candidate.to_string()];
            }
        }
    };
    // Scan small lists, but enumerate bounded DNA neighborhoods for large lists.
    let one = match settings.metric {
        Metric::Hamming => 3 * word.len(),
        Metric::Levenshtein => 8 * word.len() + 4,
    };
    let budget = if settings.maximum == 1 {
        one
    } else {
        one.saturating_mul(one)
    };
    if entries.len() <= budget {
        for entry in entries {
            let distance = match settings.metric {
                Metric::Hamming => hamming(word.as_bytes(), entry.as_bytes()),
                Metric::Levenshtein => {
                    if word.len().abs_diff(entry.len()) > settings.maximum {
                        continue;
                    }
                    levenshtein(word.as_bytes(), entry.as_bytes())
                }
            };
            if distance <= settings.maximum {
                retain(entry, distance);
            }
        }
    } else {
        let mut first = HashSet::new();
        one_edit(word, settings.metric, |next| {
            first.insert(next);
        });
        for next in &first {
            if entries.contains(next) {
                retain(next, 1);
            }
        }
        if settings.maximum == 2 {
            let mut seen = first.clone();
            seen.insert(word.to_string());
            for next in &first {
                one_edit(next, settings.metric, |second| {
                    if seen.insert(second.clone()) && entries.contains(&second) {
                        retain(&second, 2);
                    }
                });
            }
        }
    }
    found
}

#[derive(Debug, Clone, Serialize)]
struct DistanceBin {
    distance: usize,
    exact_count: usize,
    unique_nearest_count: usize,
    ambiguous_nearest_count: usize,
}

#[derive(Debug, Clone, Default)]
struct EditCount {
    count: usize,
    score_sum: usize,
    quality_count: usize,
    quality_histogram: BTreeMap<usize, usize>,
}

type EditKey = (usize, &'static str, Option<u8>, Option<u8>);

#[derive(Debug, Clone, PartialEq, Eq)]
struct Edit {
    kind: &'static str,
    position: usize,
    observed: Option<u8>,
    candidate: Option<u8>,
}

fn edits(observed: &str, candidate: &str, metric: Metric) -> Option<Vec<Edit>> {
    let a = observed.as_bytes();
    let b = candidate.as_bytes();
    if metric == Metric::Hamming {
        return Some(
            a.iter()
                .zip(b)
                .enumerate()
                .filter(|(_, (x, y))| x != y)
                .map(|(position, (&x, &y))| Edit {
                    kind: "substitution",
                    position,
                    observed: Some(x),
                    candidate: Some(y),
                })
                .collect(),
        );
    }
    let cols = b.len() + 1;
    let mut scores = vec![0; (a.len() + 1) * cols];
    let mut paths = vec![1u8; scores.len()];
    for i in 0..=a.len() {
        scores[i * cols] = i;
    }
    for (j, score) in scores[..cols].iter_mut().enumerate() {
        *score = j;
    }
    for i in 1..=a.len() {
        for j in 1..=b.len() {
            let choices = [
                ((i - 1) * cols + j - 1, usize::from(a[i - 1] != b[j - 1])),
                ((i - 1) * cols + j, 1),
                (i * cols + j - 1, 1),
            ];
            let best = choices
                .iter()
                .map(|(k, cost)| scores[*k] + cost)
                .min()
                .unwrap();
            scores[i * cols + j] = best;
            paths[i * cols + j] = choices
                .iter()
                .filter(|(k, cost)| scores[*k] + cost == best)
                .map(|(k, _)| paths[*k] as usize)
                .sum::<usize>()
                .min(2) as u8;
        }
    }
    if *paths.last().unwrap() > 1 {
        return None;
    }
    let (mut i, mut j) = (a.len(), b.len());
    let mut result = Vec::new();
    while i > 0 || j > 0 {
        let score = scores[i * cols + j];
        if i > 0
            && j > 0
            && scores[(i - 1) * cols + j - 1] + usize::from(a[i - 1] != b[j - 1]) == score
        {
            if a[i - 1] != b[j - 1] {
                result.push(Edit {
                    kind: "substitution",
                    position: i - 1,
                    observed: Some(a[i - 1]),
                    candidate: Some(b[j - 1]),
                });
            }
            i -= 1;
            j -= 1;
        } else if i > 0 && scores[(i - 1) * cols + j] + 1 == score {
            result.push(Edit {
                kind: "insertion_in_observed",
                position: i - 1,
                observed: Some(a[i - 1]),
                candidate: None,
            });
            i -= 1;
        } else {
            result.push(Edit {
                kind: "deletion_in_observed",
                position: i,
                observed: None,
                candidate: Some(b[j - 1]),
            });
            j -= 1;
        }
    }
    Some(result)
}

#[derive(Debug, Clone)]
pub(crate) struct DistanceDiagnostics {
    settings: Distance,
    start: usize,
    bins: Vec<DistanceBin>,
    noncanonical: usize,
    unmatched: usize,
    competing: usize,
    unique_with_competing: usize,
    ambiguous_alignment: usize,
    profiled_reads: usize,
    cache: HashMap<String, Candidates>,
    profile: BTreeMap<EditKey, EditCount>,
}

impl DistanceDiagnostics {
    pub(crate) fn new(settings: Distance, start: usize) -> Self {
        Self {
            settings,
            start,
            bins: (0..=settings.maximum)
                .map(|distance| DistanceBin {
                    distance,
                    exact_count: 0,
                    unique_nearest_count: 0,
                    ambiguous_nearest_count: 0,
                })
                .collect(),
            noncanonical: 0,
            unmatched: 0,
            competing: 0,
            unique_with_competing: 0,
            ambiguous_alignment: 0,
            profiled_reads: 0,
            cache: HashMap::new(),
            profile: BTreeMap::new(),
        }
    }

    pub(crate) fn observe(&mut self, observed: &str, quality: &str, entries: &HashSet<String>) {
        if entries.contains(observed) {
            self.bins[0].exact_count += 1;
            return;
        }
        if !crate::sequence::is_concrete_dna(observed) {
            self.noncanonical += 1;
            return;
        }
        let found = self
            .cache
            .get(observed)
            .cloned()
            .unwrap_or_else(|| candidates(observed, entries, self.settings));
        if self.cache.len() < CACHE_LIMIT {
            self.cache
                .entry(observed.into())
                .or_insert_with(|| found.clone());
        }
        let Some(distance) = found.distance else {
            self.unmatched += 1;
            return;
        };
        if found.multiple_within_radius {
            self.competing += 1;
        }
        if found.nearest.len() != 1 {
            self.bins[distance].ambiguous_nearest_count += 1;
            return;
        }
        self.bins[distance].unique_nearest_count += 1;
        if found.multiple_within_radius {
            self.unique_with_competing += 1;
        }
        let Some(edits) = edits(observed, &found.nearest[0], self.settings.metric) else {
            self.ambiguous_alignment += 1;
            return;
        };
        self.profiled_reads += 1;
        for edit in edits {
            let count = self
                .profile
                .entry((edit.position, edit.kind, edit.observed, edit.candidate))
                .or_default();
            count.count += 1;
            if edit.observed.is_some() {
                let score = (quality.as_bytes()[edit.position] - b'!') as usize;
                count.score_sum += score;
                count.quality_count += 1;
                *count.quality_histogram.entry(score).or_default() += 1;
            }
        }
    }

    pub(crate) fn append(&self, result: &mut ResultBuilder) {
        result.expected_records("distance_diagnostic_policy", "Nearest candidate in the projected, read-oriented list; fixed declared slice, canonical bases only, exact-first. Candidates and edit alignments must be unique for positional profiles. No read correction or QC changes.", vec![self.settings]);
        result.observed_records("distance_counts", "Covered reads partitioned into exact matches, unique nearest candidates, and tied nearest candidates by distance. These are not confirmed corrected identities.", &self.bins);
        for (name, description, count) in [
            ("distance_no_candidate_count", "Canonical offlist slices without a candidate within the requested distance.", self.unmatched),
            ("distance_noncanonical_count", "Offlist slices with non-ACGT bases; N is not treated as a wildcard or guessed.", self.noncanonical),
            ("distance_multiple_within_radius_count", "Offlist slices with at least two candidates anywhere within the requested radius, including farther candidates.", self.competing),
            ("distance_unique_nearest_with_competing_count", "Offlist slices with one nearest candidate but additional farther candidates within the radius; nearest-first assignment is not whole-radius uniqueness.", self.unique_with_competing),
            ("distance_ambiguous_alignment_count", "Unique-nearest slices with multiple optimal Levenshtein alignments; edit positions are not assigned.", self.ambiguous_alignment),
            ("distance_profiled_read_count", "Offlist reads with one nearest candidate and one edit alignment, included in the edit profile.", self.profiled_reads),
        ] { result.observed_scalar(name, description, count, Some("count")); }
        let rows = self.profile.iter().map(|((position, kind, observed, candidate), count)| {
            serde_json::json!({ "region_position": position+1, "read_position": self.start+position+1, "kind": kind,
                "observed_base": observed.map(|b| (b as char).to_string()), "candidate_base": candidate.map(|b| (b as char).to_string()),
                "count": count.count, "quality_count": count.quality_count,
                "mean_phred": if count.quality_count == 0 { None } else { Some(count.score_sum as f64/count.quality_count as f64) },
                "q30_count": count.quality_histogram.range(30..).map(|(_, n)| n).sum::<usize>(),
                "phred_histogram": count.quality_histogram })
        }).collect::<Vec<_>>();
        result.observed_records("distance_edit_profile", "Observed versus unique candidate bases, one-based region/read positions and reported qualities. Deletions use a boundary before the named position (width+1 is after the slice) and have no observed quality. Counts are edit events; a read can contribute at multiple positions. No physical cause or true identity is inferred.", rows);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_compact_distance() {
        assert_eq!(
            "hamming".parse::<Distance>().unwrap(),
            Distance {
                metric: Metric::Hamming,
                maximum: 1
            }
        );
        assert_eq!("levenshtein:2".parse::<Distance>().unwrap().maximum, 2);
        for value in [
            "2",
            "hamming:0",
            "hamming:3",
            "hamming:",
            "levenshtein:2:1",
            "fuzzy",
        ] {
            assert!(value.parse::<Distance>().is_err());
        }
    }

    #[test]
    fn nearest_and_radius_uniqueness_are_different() {
        let entries = HashSet::from(["AAAC".into(), "AACC".into()]);
        let found = candidates("AAAA", &entries, "hamming:2".parse().unwrap());
        assert_eq!(found.nearest, vec!["AAAC"]);
        assert!(found.multiple_within_radius);
        assert_eq!(found.distance, Some(1));
    }

    #[test]
    fn ties_do_not_generate_profiles_or_guess_ns() {
        let entries = HashSet::from(["AAAC".into(), "AAAG".into()]);
        let mut d = DistanceDiagnostics::new("hamming:2".parse().unwrap(), 10);
        d.observe("AAAA", "IIII", &entries);
        d.observe("AAAN", "IIII", &entries);
        d.observe("TTTT", "IIII", &entries);
        d.observe("AAAC", "IIII", &entries);
        assert_eq!(d.bins[1].ambiguous_nearest_count, 1);
        assert_eq!(d.noncanonical, 1);
        assert_eq!(d.unmatched, 1);
        assert_eq!(d.bins[0].exact_count, 1);
        assert!(d.profile.is_empty());
    }

    #[test]
    fn repeated_levenshtein_alignment_is_not_localized() {
        assert!(edits("AAAA", "AAA", Metric::Levenshtein).is_none());
        let edit = edits("ACGT", "AGT", Metric::Levenshtein).unwrap();
        assert_eq!(
            edit,
            vec![Edit {
                kind: "insertion_in_observed",
                position: 1,
                observed: Some(b'C'),
                candidate: None
            }]
        );
        assert_eq!(levenshtein(b"ACGT", b"AGT"), 1);
        assert_eq!(hamming(b"ACGT", b"AGT"), usize::MAX);
    }

    #[test]
    fn profile_keeps_observed_quality_and_coordinates() {
        let mut d = DistanceDiagnostics::new("hamming:2".parse().unwrap(), 30);
        d.observe("AAAA", "?III", &HashSet::from(["CAAA".into()]));
        let row = &d.profile[&(0, "substitution", Some(b'A'), Some(b'C'))];
        assert_eq!(row.count, 1);
        assert_eq!(row.quality_histogram[&30], 1);
        assert_eq!(d.profiled_reads, 1);
    }

    #[test]
    fn neighborhood_search_matches_exhaustive_distances() {
        let mut entries = HashSet::new();
        for value in 0..4096 {
            let word = (0..6)
                .map(|i| b"ACGT"[(value >> (2 * i)) & 3] as char)
                .collect::<String>();
            entries.insert(word);
        }
        entries.extend(["AAAC".into(), "AACC".into()]);
        for metric in [Metric::Hamming, Metric::Levenshtein] {
            for maximum in [1, 2] {
                for word in ["AAAA", "TTTT", "ACGT", "GGGC"] {
                    let expected = entries
                        .iter()
                        .filter_map(|entry| {
                            let d = match metric {
                                Metric::Hamming => hamming(word.as_bytes(), entry.as_bytes()),
                                Metric::Levenshtein => {
                                    levenshtein(word.as_bytes(), entry.as_bytes())
                                }
                            };
                            (d <= maximum).then_some(d)
                        })
                        .collect::<Vec<_>>();
                    let nearest = expected.iter().min().copied();
                    let actual = candidates(word, &entries, Distance { metric, maximum });
                    assert_eq!(actual.distance, nearest);
                    assert_eq!(actual.multiple_within_radius, expected.len() > 1);
                    assert_eq!(
                        actual.nearest.len(),
                        expected
                            .iter()
                            .filter(|&&d| Some(d) == nearest)
                            .count()
                            .min(2)
                    );
                }
            }
        }
    }

    #[test]
    fn ambiguous_alignment_keeps_distance_but_not_edit_positions() {
        let mut d = DistanceDiagnostics::new("levenshtein:2".parse().unwrap(), 0);
        d.observe("AAAA", "IIII", &HashSet::from(["AAA".into()]));
        assert_eq!(d.bins[1].unique_nearest_count, 1);
        assert_eq!(d.ambiguous_alignment, 1);
        assert!(d.profile.is_empty());
    }
}
