//! Exact library-wide sequence evidence, separate from agreement and correction.

use crate::context::{LoadedInputs, ResolvedInput};
use crate::report::{AtomicResult, ResultBuilder};
use crate::scan::FastqRecord;
use crate::sequence::{is_concrete_dna, reverse_complement_sequence};
use anyhow::{ensure, Context, Result};
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::sync::Arc;

#[derive(Debug, Clone, clap::Args)]
pub struct LibrarySearchArgs {
    #[arg(
        long,
        help = "Search full fixed/onlist sequences from the shared library in each read; diagnostic only"
    )]
    pub library_search: bool,
    #[arg(long, default_value_t = 12, value_parser = clap::value_parser!(u32).range(1..),
        help = "Minimum fixed-sequence length supporting an ordered adjacent-region pair")]
    pub library_min_anchor_length: u32,
    #[arg(long, default_value_t = 10000, value_parser = clap::value_parser!(u32).range(1..),
        help = "Maximum library hits per read; exceeding this fails rather than truncating evidence")]
    pub library_max_hits: u32,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Orientation {
    Forward,
    ReverseComplement,
    Both,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Placement {
    Expected,
    UnexpectedPosition,
    OutsideDeclaredSpan,
    Unresolved,
}

impl Placement {
    pub fn unexpected(self) -> bool {
        matches!(self, Self::UnexpectedPosition | Self::OutsideDeclaredSpan)
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct LibraryHit {
    pub region_id: String,
    pub sequence_type: String,
    pub leaf_index: usize,
    pub start: usize,
    pub stop: usize,
    /// Relative to the library, not the nominal strand of this read.
    pub orientation: Orientation,
    pub library_sequence: String,
    pub placement: Placement,
    pub unique_region_identity: bool,
    pub minimum_phred: u8,
}

#[derive(Debug, Serialize)]
pub struct OrderedPair {
    pub region_ids: [String; 2],
    /// Indices into this observation's hits, in library order.
    pub hit_indices: [usize; 2],
    pub orientation: Orientation,
    pub unexpected: bool,
}

#[derive(Debug, Serialize)]
pub struct LibraryObservation {
    pub hits: Vec<LibraryHit>,
    pub ordered_pairs: Vec<OrderedPair>,
    pub fixed_anchor_pairs: Vec<FixedAnchorPair>,
}

#[derive(Debug, Serialize)]
pub struct FixedAnchorPair {
    #[serde(flatten)]
    pub pair: OrderedPair,
    pub gap: usize,
}

impl LibraryObservation {
    pub fn has_unexpected(&self, region_id: Option<&str>) -> bool {
        self.hits
            .iter()
            .any(|h| h.placement.unexpected() && region_id.is_none_or(|id| id == h.region_id))
    }
}

#[derive(Debug, Serialize)]
struct CatalogRegion {
    region_id: String,
    sequence_type: String,
    sequence_count: usize,
    lengths: BTreeSet<usize>,
    skipped_reason: Option<String>,
    min_len: i64,
    max_len: i64,
}

struct Target {
    region: usize,
    orientation: Orientation,
    library_sequence: String,
}

pub struct LibraryCatalog {
    regions: Vec<CatalogRegion>,
    by_length: BTreeMap<usize, HashMap<String, Vec<Target>>>,
}

impl LibraryCatalog {
    pub fn new(loaded: &LoadedInputs, modality: &str) -> Result<Arc<Self>> {
        let library = loaded
            .spec
            .get_libspec(modality)
            .context("missing library modality")?;
        let input = loaded.inputs.first().context("no supplied reads")?;
        let mut catalog = Self {
            regions: Vec::new(),
            by_length: BTreeMap::new(),
        };
        for region in library.get_leaves() {
            let mut sequences = BTreeSet::new();
            let skipped_reason = match region.sequence_type.as_str() {
                "fixed" if !region.sequence.is_empty() && is_concrete_dna(&region.sequence) => {
                    sequences.insert(region.sequence.to_ascii_uppercase());
                    None
                }
                "onlist" => {
                    sequences.extend(input.onlist(&region)?.entries.iter().cloned());
                    None
                }
                "fixed" => {
                    Some("noncanonical or empty fixed sequence; no wildcard search".to_string())
                }
                _ => Some("no enumerated sequence constraint".to_string()),
            };
            let index = catalog.regions.len();
            catalog.regions.push(CatalogRegion {
                region_id: region.region_id.clone(),
                sequence_type: region.sequence_type.clone(),
                sequence_count: sequences.len(),
                lengths: sequences.iter().map(String::len).collect(),
                skipped_reason,
                min_len: region.min_len,
                max_len: region.max_len,
            });
            for sequence in sequences {
                ensure!(
                    !sequence.is_empty() && is_concrete_dna(&sequence),
                    "invalid library search sequence"
                );
                let reverse = reverse_complement_sequence(&sequence);
                let index_for_length = catalog.by_length.entry(sequence.len()).or_default();
                let palindrome = sequence == reverse;
                index_for_length
                    .entry(sequence.clone())
                    .or_default()
                    .push(Target {
                        region: index,
                        orientation: if palindrome {
                            Orientation::Both
                        } else {
                            Orientation::Forward
                        },
                        library_sequence: sequence.clone(),
                    });
                if !palindrome {
                    index_for_length.entry(reverse).or_default().push(Target {
                        region: index,
                        orientation: Orientation::ReverseComplement,
                        library_sequence: sequence,
                    });
                }
            }
        }
        Ok(Arc::new(catalog))
    }
}

pub struct LibrarySearch {
    catalog: Arc<LibraryCatalog>,
    input: ResolvedInput,
    min_anchor: usize,
    max_hits: usize,
}

impl LibrarySearch {
    pub fn new(
        catalog: Arc<LibraryCatalog>,
        input: &ResolvedInput,
        args: &LibrarySearchArgs,
    ) -> Self {
        Self {
            catalog,
            input: input.clone(),
            min_anchor: args.library_min_anchor_length as usize,
            max_hits: args.library_max_hits as usize,
        }
    }

    fn placement(
        &self,
        id: &str,
        start: usize,
        stop: usize,
        orientation: Orientation,
    ) -> Placement {
        if self
            .input
            .indeterminate_regions
            .iter()
            .any(|r| r.region_id == id)
        {
            return Placement::Unresolved;
        }
        let Some(region) = self
            .input
            .coordinates
            .iter()
            .find(|r| r.region.region_id == id)
        else {
            return Placement::OutsideDeclaredSpan;
        };
        let strand_agrees = orientation == Orientation::Both
            || (self.input.read.strand == "neg") == (orientation == Orientation::ReverseComplement);
        if region.start == start as i64 && region.stop == stop as i64 && strand_agrees {
            Placement::Expected
        } else {
            Placement::UnexpectedPosition
        }
    }

    pub fn observe(&self, record: FastqRecord<'_>) -> Result<LibraryObservation> {
        let sequence = record.sequence.to_ascii_uppercase();
        let mut hits = Vec::new();
        for (&width, index) in &self.catalog.by_length {
            if width > sequence.len() {
                continue;
            }
            for (start, window) in sequence.as_bytes().windows(width).enumerate() {
                let Ok(word) = std::str::from_utf8(window) else {
                    continue;
                };
                let Some(targets) = index.get(word) else {
                    continue;
                };
                let unique_region = targets.iter().all(|t| t.region == targets[0].region);
                for target in targets {
                    ensure!(hits.len() < self.max_hits, "library search exceeds {} hits at record {}; increase --library-max-hits explicitly", self.max_hits, record.index);
                    let r = &self.catalog.regions[target.region];
                    hits.push(LibraryHit {
                        region_id: r.region_id.clone(),
                        sequence_type: r.sequence_type.clone(),
                        leaf_index: target.region,
                        start,
                        stop: start + width,
                        orientation: target.orientation,
                        library_sequence: target.library_sequence.clone(),
                        placement: self.placement(
                            &r.region_id,
                            start,
                            start + width,
                            target.orientation,
                        ),
                        unique_region_identity: unique_region,
                        minimum_phred: record.quality.as_bytes()[start..start + width]
                            .iter()
                            .min()
                            .copied()
                            .unwrap_or(33)
                            .saturating_sub(33),
                    });
                }
            }
        }
        hits.sort_by_key(|h| (h.start, h.stop, h.leaf_index));
        let ordered_pairs = ordered_pairs(&hits, self.min_anchor);
        let fixed_anchor_pairs = fixed_anchor_pairs(&hits, &self.catalog.regions, self.min_anchor);
        Ok(LibraryObservation {
            hits,
            ordered_pairs,
            fixed_anchor_pairs,
        })
    }
}

fn fixed_anchor_pairs(
    hits: &[LibraryHit],
    regions: &[CatalogRegion],
    min_anchor: usize,
) -> Vec<FixedAnchorPair> {
    let mut counts = BTreeMap::<usize, usize>::new();
    for h in hits {
        *counts.entry(h.leaf_index).or_default() += 1;
    }
    let anchors = hits
        .iter()
        .enumerate()
        .filter(|(_, h)| {
            h.sequence_type == "fixed"
                && h.stop - h.start >= min_anchor
                && h.unique_region_identity
                && h.orientation != Orientation::Both
                && h.placement != Placement::Unresolved
                && counts[&h.leaf_index] == 1
        })
        .collect::<Vec<_>>();
    let mut output = Vec::new();
    for &(ai, a) in &anchors {
        for &(bi, b) in &anchors {
            if a.leaf_index >= b.leaf_index || a.orientation != b.orientation {
                continue;
            }
            let between = &regions[a.leaf_index + 1..b.leaf_index];
            if between
                .iter()
                .any(|r| r.min_len != r.max_len || r.min_len < 0)
            {
                continue;
            }
            let expected = between
                .iter()
                .try_fold(0usize, |n, r| n.checked_add(r.min_len as usize));
            let observed = match a.orientation {
                Orientation::Forward => b.start.checked_sub(a.stop),
                Orientation::ReverseComplement => a.start.checked_sub(b.stop),
                Orientation::Both => None,
            };
            if let (Some(expected), Some(observed)) = (expected, observed) {
                if expected == observed {
                    output.push(FixedAnchorPair {
                        pair: OrderedPair {
                            region_ids: [a.region_id.clone(), b.region_id.clone()],
                            hit_indices: [ai, bi],
                            orientation: a.orientation,
                            unexpected: a.placement.unexpected() || b.placement.unexpected(),
                        },
                        gap: observed,
                    });
                }
            }
        }
    }
    output.sort_by_key(|p| {
        (
            hits[p.pair.hit_indices[0]].leaf_index,
            hits[p.pair.hit_indices[1]].leaf_index,
        )
    });
    output
}

fn ordered_pairs(hits: &[LibraryHit], min_anchor: usize) -> Vec<OrderedPair> {
    let mut by_region = BTreeMap::<usize, Vec<usize>>::new();
    for (i, hit) in hits.iter().enumerate() {
        by_region.entry(hit.leaf_index).or_default().push(i);
    }
    let mut pairs = Vec::new();
    for (&region, indices) in &by_region {
        let Some(next) = by_region.get(&(region + 1)) else {
            continue;
        };
        if indices.len() != 1 || next.len() != 1 {
            continue;
        }
        let (a, b) = (&hits[indices[0]], &hits[next[0]]);
        if !a.unique_region_identity
            || !b.unique_region_identity
            || a.orientation == Orientation::Both
            || a.orientation != b.orientation
            || a.placement == Placement::Unresolved
            || b.placement == Placement::Unresolved
        {
            continue;
        }
        let adjacent = match a.orientation {
            Orientation::Forward => a.stop == b.start,
            Orientation::ReverseComplement => b.stop == a.start,
            Orientation::Both => false,
        };
        let anchored = [a, b]
            .iter()
            .any(|h| h.sequence_type == "fixed" && h.stop - h.start >= min_anchor);
        if adjacent && anchored {
            pairs.push(OrderedPair {
                region_ids: [a.region_id.clone(), b.region_id.clone()],
                hit_indices: [indices[0], next[0]],
                orientation: a.orientation,
                unexpected: a.placement.unexpected() || b.placement.unexpected(),
            });
        }
    }
    pairs
}

pub struct LibraryCollector {
    search: LibrarySearch,
    counts: BTreeMap<(String, Placement), [usize; 2]>,
    pairs: BTreeMap<([String; 2], bool), usize>,
    unexpected_fixed: usize,
    unexpected_onlist: usize,
    unexpected_ordered: usize,
    fixed_pairs: BTreeMap<([String; 2], bool, usize), usize>,
    unexpected_fixed_pairs: usize,
}

impl LibraryCollector {
    pub fn new(search: LibrarySearch) -> Self {
        Self {
            search,
            counts: BTreeMap::new(),
            pairs: BTreeMap::new(),
            unexpected_fixed: 0,
            unexpected_onlist: 0,
            unexpected_ordered: 0,
            fixed_pairs: BTreeMap::new(),
            unexpected_fixed_pairs: 0,
        }
    }
    pub fn observe(&mut self, record: FastqRecord<'_>) -> Result<()> {
        let observation = self.search.observe(record)?;
        let mut seen = BTreeSet::new();
        for hit in &observation.hits {
            let key = (hit.region_id.clone(), hit.placement);
            self.counts.entry(key.clone()).or_default()[1] += 1;
            seen.insert(key);
        }
        for key in seen {
            self.counts.entry(key).or_default()[0] += 1;
        }
        for kind in ["fixed", "onlist"] {
            if observation
                .hits
                .iter()
                .any(|h| h.sequence_type == kind && h.placement.unexpected())
            {
                if kind == "fixed" {
                    self.unexpected_fixed += 1;
                } else {
                    self.unexpected_onlist += 1;
                }
            }
        }
        self.unexpected_ordered +=
            usize::from(observation.ordered_pairs.iter().any(|p| p.unexpected));
        for pair in observation.ordered_pairs {
            *self
                .pairs
                .entry((pair.region_ids, pair.unexpected))
                .or_default() += 1;
        }
        self.unexpected_fixed_pairs += usize::from(
            observation
                .fixed_anchor_pairs
                .iter()
                .any(|p| p.pair.unexpected),
        );
        for pair in observation.fixed_anchor_pairs {
            *self
                .fixed_pairs
                .entry((pair.pair.region_ids, pair.pair.unexpected, pair.gap))
                .or_default() += 1;
        }
        Ok(())
    }
    pub fn finish(self, sampled_count: usize) -> AtomicResult {
        let mut b = ResultBuilder::new(
            "library_search",
            vec![self.search.input.file_id()],
            vec![self.search.input.read.read_id.clone()],
            Vec::new(),
        );
        b.expected_records("catalog", "Full leaf sequences in this modality; random/unsupported regions explicitly excluded. No partial or approximate search.", &self.search.catalog.regions);
        b.expected_scalar("minimum_anchor_length", "Minimum fixed length supporting an ordered adjacent pair; no biological mechanism or recoverability is inferred.", self.search.min_anchor, Some("nt"));
        b.expected_scalar(
            "maximum_hits_per_read",
            "Exceeding this limit fails without truncation.",
            self.search.max_hits,
            Some("count"),
        );
        for (name, value) in [
            ("sampled_count", sampled_count),
            ("unexpected_fixed_reads", self.unexpected_fixed),
            ("unexpected_onlist_reads", self.unexpected_onlist),
            ("unexpected_ordered_pair_reads", self.unexpected_ordered),
            (
                "unexpected_fixed_anchor_pair_reads",
                self.unexpected_fixed_pairs,
            ),
        ] {
            b.observed_scalar(name, "Count of sampled reads, not summed hits. Categories overlap; isolated matches are not established errors.", value, Some("count"));
        }
        b.observed_records("region_hits", "Read counts and hit counts by full region and placement; denominator is sampled_count. Unresolved geometry is not called unexpected.", self.counts.into_iter().map(|((region_id,placement),[reads,hits])| serde_json::json!({"region_id":region_id,"placement":placement,"read_count":reads,"hit_count":hits})).collect::<Vec<_>>());
        b.observed_records("ordered_pairs", "Two adjacent library leaves, unique locations and identities, consistent orientation, and at least one sufficiently long fixed sequence. Not a reconstruction or swap call.", self.pairs.into_iter().map(|((region_ids,unexpected),count)| serde_json::json!({"region_ids":region_ids,"unexpected":unexpected,"read_count":count})).collect::<Vec<_>>());
        b.observed_records("fixed_anchor_pairs", "Two unique long fixed hits in library order/orientation with exactly the declared intervening length. Variable gaps excluded. Does not establish intervening barcode identities or recoverability.", self.fixed_pairs.into_iter().map(|((region_ids,unexpected,gap),count)| serde_json::json!({"region_ids":region_ids,"unexpected":unexpected,"gap":gap,"read_count":count})).collect::<Vec<_>>());
        b.build()
    }
}

/// Compare only uniquely located and uniquely attributed full onlist hits.
pub fn shared_onlist_hits(reads: &[crate::measure::ReadObservation]) -> Vec<serde_json::Value> {
    let unique = |read: &crate::measure::ReadObservation| {
        let mut groups = BTreeMap::<String, Vec<LibraryHit>>::new();
        if let Some(o) = &read.library_search {
            for h in &o.hits {
                groups
                    .entry(h.region_id.clone())
                    .or_default()
                    .push(h.clone());
            }
        }
        groups
            .into_iter()
            .filter_map(|(id, h)| {
                (h.len() == 1
                    && h[0].sequence_type == "onlist"
                    && h[0].unique_region_identity
                    && h[0].orientation != Orientation::Both)
                    .then(|| (id, h[0].clone()))
            })
            .collect::<BTreeMap<_, _>>()
    };
    let maps = reads.iter().map(unique).collect::<Vec<_>>();
    let mut output = Vec::new();
    for i in 0..reads.len() {
        for j in i + 1..reads.len() {
            for (id, a) in &maps[i] {
                if let Some(b) = maps[j].get(id) {
                    output.push(serde_json::json!({"region_id":id,"read_ids":[reads[i].read_id,reads[j].read_id],
                        "same_library_sequence":a.library_sequence==b.library_sequence,
                        "hits":[a,b],"interpretation":"Exact identities at unique hits; not proof that both hits represent the same molecule component"}));
                }
            }
        }
    }
    output
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hit(index: usize, start: usize, width: usize, kind: &str) -> LibraryHit {
        LibraryHit {
            region_id: format!("r{index}"),
            sequence_type: kind.to_string(),
            leaf_index: index,
            start,
            stop: start + width,
            orientation: Orientation::Forward,
            library_sequence: "A".repeat(width),
            placement: Placement::OutsideDeclaredSpan,
            unique_region_identity: true,
            minimum_phred: 40,
        }
    }

    #[test]
    fn ordered_evidence_requires_unique_identity_orientation_adjacency_and_anchor() {
        let a = hit(3, 0, 12, "fixed");
        let b = hit(4, 12, 8, "onlist");
        assert_eq!(ordered_pairs(&[a.clone(), b.clone()], 12).len(), 1);
        assert!(ordered_pairs(&[a.clone(), b.clone()], 13).is_empty());
        let mut ambiguous = a.clone();
        ambiguous.unique_region_identity = false;
        assert!(ordered_pairs(&[ambiguous, b.clone()], 12).is_empty());
        let mut palindrome = a.clone();
        palindrome.orientation = Orientation::Both;
        assert!(ordered_pairs(&[palindrome, b.clone()], 12).is_empty());
        assert!(ordered_pairs(&[a.clone(), a.clone(), b.clone()], 12).is_empty());
        let mut gap = b.clone();
        gap.start += 1;
        gap.stop += 1;
        assert!(ordered_pairs(&[a.clone(), gap], 12).is_empty());
        let mut not_adjacent = b.clone();
        not_adjacent.leaf_index += 1;
        assert!(ordered_pairs(&[a, not_adjacent], 12).is_empty());
        let mut a = hit(3, 8, 12, "fixed");
        let mut b = hit(4, 0, 8, "onlist");
        a.orientation = Orientation::ReverseComplement;
        b.orientation = Orientation::ReverseComplement;
        assert_eq!(ordered_pairs(&[b.clone(), a.clone()], 12).len(), 1);
        b.orientation = Orientation::Forward;
        assert!(ordered_pairs(&[b, a], 12).is_empty());
    }
}
