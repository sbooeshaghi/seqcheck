//! Optional evidence about technical sequences. Does not affect read agreement.
use crate::context::ResolvedInput;
use crate::library_search::Orientation;
use crate::sequence::{find_all_exact_hits, is_concrete_dna, reverse_complement_sequence};
use anyhow::{ensure, Context, Result};
use serde::Serialize;
use std::collections::{BTreeMap, HashSet};
use std::path::{Path, PathBuf};
use std::sync::Arc;

#[derive(Debug, clap::Args)]
pub struct MotifOptions {
    #[arg(
        long,
        value_name = "TSV",
        help = "Search a local list of technical sequences (name TAB sequence); diagnostic only"
    )]
    pub motifs: Option<PathBuf>,
    #[arg(
        long,
        requires = "motifs",
        help = "Disable 3' truncation at poly(A) junctions and interrupted A runs; retain exact read-end clipping"
    )]
    pub motif_strict: bool,
    #[arg(long, requires = "motifs", default_value_t = 20, value_parser = clap::value_parser!(u32).range(1..),
          help = "Minimum exact bases for a clipped motif or truncated poly(A) junction; full matches always count")]
    pub motif_min_overlap: u32,
    #[arg(long, requires = "motifs", default_value_t = 10, value_parser = clap::value_parser!(u32).range(1..),
          help = "Minimum number of A bases next to a motif, excluding any interruption")]
    pub motif_min_poly_a: u32,
    #[arg(long, requires = "motifs", default_value_t = 12, value_parser = clap::value_parser!(u32).range(2..),
          help = "Minimum unassigned, non-homopolymer A/C/G/T flank for a potential insert")]
    pub motif_min_insert: u32,
}

#[derive(Debug, Serialize)]
pub struct Motif {
    pub name: String,
    pub sequence: String,
    #[serde(skip)]
    reverse: String,
}

#[derive(Debug, Serialize)]
pub struct Panel {
    pub motifs: Vec<Motif>,
    pub strict: bool,
    pub min_overlap: usize,
    pub min_poly_a: usize,
    pub min_insert: usize,
}

impl MotifOptions {
    pub fn load(&self) -> Result<Option<Arc<Panel>>> {
        self.motifs
            .as_deref()
            .map(|path| self.read(path).map(Arc::new))
            .transpose()
    }

    fn read(&self, path: &Path) -> Result<Panel> {
        let text = std::fs::read_to_string(path)
            .with_context(|| format!("cannot read motifs from {}", path.display()))?;
        let mut motifs = Vec::new();
        let mut names = HashSet::new();
        let mut words = HashSet::new();
        for (i, line) in text.lines().enumerate() {
            let n = i + 1;
            if line.trim().is_empty() || line.trim_start().starts_with('#') {
                continue;
            }
            let (name, sequence) = line
                .split_once('\t')
                .with_context(|| format!("motif line {n}: expected name TAB sequence"))?;
            if motifs.is_empty() && name == "name" && sequence == "sequence" {
                continue;
            }
            let name = name.trim();
            let sequence = sequence.to_ascii_uppercase();
            ensure!(
                !name.is_empty() && names.insert(name),
                "motif line {n}: empty or duplicate name"
            );
            ensure!(
                is_concrete_dna(&sequence) && sequence.len() <= 2048,
                "motif line {n}: expected 1..2048 A/C/G/T bases"
            );
            let reverse = reverse_complement_sequence(&sequence);
            ensure!(
                words.insert(sequence.clone().min(reverse.clone())),
                "motif line {n}: duplicate sequence or reverse complement"
            );
            motifs.push(Motif {
                name: name.to_owned(),
                sequence,
                reverse,
            });
        }
        ensure!(!motifs.is_empty(), "motif list is empty");
        Ok(Panel {
            motifs,
            strict: self.motif_strict,
            min_overlap: self.motif_min_overlap as usize,
            min_poly_a: self.motif_min_poly_a as usize,
            min_insert: self.motif_min_insert as usize,
        })
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Location {
    RandomBiological,
    OtherRandom,
    Constrained,
    BoundarySpanning,
    Unresolved,
    Outside,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Following {
    PolyA,
    InterruptedPolyA,
    TechnicalMotif,
    PotentialInsert,
    ReadEnd,
    AmbiguousOrientation,
    Unclassified,
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize)]
pub struct ContextKey {
    pub motif: String,
    pub partial: bool,
    pub missing_3p_bases: usize,
    pub orientation: Orientation,
    pub location: Location,
    pub region_id: Option<String>,
    pub following: Following,
}

#[derive(Debug, Serialize)]
pub struct Hit {
    #[serde(flatten)]
    pub context: ContextKey,
    pub start: usize,
    pub stop: usize,
    pub adjacent_a_bases: usize,
    pub poly_a_bases: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub poly_a_interruption: Option<Interruption>,
    pub unassigned_flank_bases: usize,
}

#[derive(Debug, Serialize)]
pub struct Interruption {
    pub position: usize,
    pub base: char,
}

#[derive(Debug, Serialize)]
pub struct Observation {
    pub hits: Vec<Hit>,
    pub technical_sequence_only: bool,
    pub technical_sequence_with_interruption: bool,
    pub unassigned_bases: usize,
}

impl Observation {
    pub fn has_unexpected(&self, region_id: Option<&str>) -> bool {
        self.hits.iter().any(|hit| {
            hit.context.location == Location::RandomBiological
                && region_id.is_none_or(|id| hit.context.region_id.as_deref() == Some(id))
        })
    }
}

pub(crate) fn region_location(r: &seqspec::region::Region) -> Location {
    let role = &r.region_type;
    if r.sequence_type != "random" {
        Location::Constrained
    } else if (role.is_transcript() || role.is_genome() || role.is_feature())
        && !role.is_molecule_barcode()
        && !role.is_cell_or_nucleus_barcode()
        && !role.is_technical_skip()
    {
        Location::RandomBiological
    } else {
        Location::OtherRandom
    }
}

fn locate(input: &ResolvedInput, start: usize, stop: usize) -> (Location, Option<String>) {
    let (start, stop) = (start as i64, stop as i64);
    for r in &input.coordinates {
        if r.start <= start && stop <= r.stop {
            return (region_location(&r.region), Some(r.region.region_id.clone()));
        }
        if start < r.stop && r.start < stop {
            return (Location::BoundarySpanning, None);
        }
    }
    if input
        .indeterminate_regions
        .iter()
        .any(|r| start < r.stop_max && r.start_min < stop)
    {
        (Location::Unresolved, None)
    } else {
        (Location::Outside, None)
    }
}

// A clipped hit must touch a read end and the opposite end of the motif.
// Only the longest such overlap is kept on each end in each orientation.
fn matches(read: &str, word: &str, minimum: usize, mut emit: impl FnMut(usize, usize)) {
    let full = find_all_exact_hits(read, word);
    for &start in &full {
        emit(start, start + word.len());
    }
    let limit = read.len().min(word.len() - 1);
    if full.first() != Some(&0) {
        if let Some(k) = (minimum..=limit)
            .rev()
            .find(|&k| read.starts_with(&word[word.len() - k..]))
        {
            emit(0, k);
        }
    }
    if full
        .last()
        .is_none_or(|&start| start + word.len() != read.len())
    {
        if let Some(k) = (minimum..=limit)
            .rev()
            .find(|&k| read.ends_with(&word[..k]))
        {
            emit(read.len() - k, read.len());
        }
    }
}

// Only an isolated canonical base between two A runs is eligible. Never bridge
// a missing call, a gap, a terminal mismatch or two adjacent substitutions.
const MIN_FLANK: usize = 3;
const MAX_TRUNCATION: usize = 2;

#[derive(Default)]
struct Tail {
    adjacent: usize,
    bases: usize,
    interruption: Option<usize>,
}

impl Tail {
    fn measure(read: &[u8], start: usize, stop: usize, strand: Orientation, panel: &Panel) -> Self {
        if strand == Orientation::Both {
            return Self::default();
        }
        let reverse = strand == Orientation::ReverseComplement;
        let position = |offset: usize| {
            if reverse {
                start - 1 - offset
            } else {
                stop + offset
            }
        };
        let len = if reverse { start } else { read.len() - stop };
        let expected = if reverse { b'T' } else { b'A' };
        let run = |offset: usize| {
            (offset..len)
                .take_while(|&i| read[position(i)] == expected)
                .count()
        };
        let adjacent = run(0);
        if !panel.strict
            && adjacent >= MIN_FLANK
            && adjacent < len
            && b"ACGT".contains(&read[position(adjacent)])
        {
            let next = run(adjacent + 1);
            if next >= MIN_FLANK && adjacent + next >= panel.min_poly_a {
                return Self {
                    adjacent,
                    bases: adjacent + next,
                    interruption: Some(position(adjacent)),
                };
            }
        }
        let bases = if adjacent >= panel.min_poly_a {
            adjacent
        } else {
            0
        };
        Self {
            adjacent,
            bases,
            interruption: None,
        }
    }
}

fn classify_flank(
    hit: &mut Hit,
    mut positions: impl Iterator<Item = usize>,
    bases: &[u8],
    covered: &[bool],
    input: &ResolvedInput,
    minimum: usize,
) -> Following {
    let Some(first) = positions.next() else {
        return Following::ReadEnd;
    };
    if covered[first] {
        return Following::TechnicalMotif;
    }
    let mut variable = false;
    for i in std::iter::once(first).chain(positions) {
        if covered[i] || !b"ACGT".contains(&bases[i]) {
            break;
        }
        variable |= bases[i] != bases[first];
        hit.unassigned_flank_bases += 1;
    }
    if !variable || hit.unassigned_flank_bases < minimum {
        return Following::Unclassified;
    }
    // Do not call a known barcode, UMI or fixed sequence a potential insert.
    let (start, stop) = if hit.context.orientation == Orientation::Forward {
        (hit.stop, hit.stop + minimum)
    } else {
        (hit.start - minimum, hit.start)
    };
    match locate(input, start, stop).0 {
        Location::RandomBiological | Location::Unresolved => Following::PotentialInsert,
        _ => Following::Unclassified,
    }
}

impl Motif {
    fn search(
        &self,
        read: &str,
        panel: &Panel,
        mut emit: impl FnMut(usize, usize, Orientation, usize),
    ) {
        let available = self.sequence.len().saturating_sub(panel.min_overlap.max(1));
        let max_missing = if panel.strict {
            0
        } else {
            available.min(MAX_TRUNCATION)
        };
        for missing in 0..=max_missing {
            let end = self.sequence.len() - missing;
            // A terminal A is indistinguishable from the first A of a tail.
            // Keep the longer exact alignment rather than inferring loss.
            if missing > 0 && self.sequence.as_bytes()[end] == b'A' {
                continue;
            }
            for (word, strand) in [
                (&self.sequence[..end], Orientation::Forward),
                (&self.reverse[missing..], Orientation::ReverseComplement),
            ] {
                matches(read, word, panel.min_overlap, |start, stop| {
                    if missing == 0
                        || Tail::measure(read.as_bytes(), start, stop, strand, panel).bases > 0
                    {
                        emit(start, stop, strand, missing);
                    }
                });
            }
        }
    }
}

impl Panel {
    pub fn observe(&self, input: &ResolvedInput, sequence: &str) -> Result<Observation> {
        ensure!(sequence.is_ascii(), "non-ASCII motif input");
        let read = sequence.to_ascii_uppercase();
        let mut spans = BTreeMap::new();
        for (index, motif) in self.motifs.iter().enumerate() {
            motif.search(&read, self, |start, stop, strand, missing| {
                let (orientation, lost) = spans
                    .entry((start, stop, index))
                    .or_insert((strand, missing));
                if *orientation != strand {
                    *orientation = Orientation::Both;
                }
                *lost = (*lost).min(missing);
            });
            ensure!(
                spans.len() <= 10_000,
                "more than 10000 motif hits on one read; use longer motifs or overlaps"
            );
        }
        if spans.is_empty() {
            return Ok(Observation {
                hits: vec![],
                technical_sequence_only: false,
                technical_sequence_with_interruption: false,
                unassigned_bases: read.len(),
            });
        }
        let bases = read.as_bytes();
        let mut covered = vec![false; read.len()];
        let mut interrupted = vec![false; read.len()];
        let mut hits = Vec::with_capacity(spans.len());
        // Mark the union before examining flanks. Another known motif is not an insert.
        for ((start, stop, index), (orientation, missing_3p_bases)) in spans {
            let motif = &self.motifs[index];
            let (location, region_id) = locate(input, start, stop);
            let tail = Tail::measure(bases, start, stop, orientation, self);
            covered[start..stop].fill(true);
            let following = if tail.bases != 0 {
                let span = tail.bases + usize::from(tail.interruption.is_some());
                let begin = if orientation == Orientation::Forward {
                    stop
                } else {
                    start - span
                };
                if let Some(pos) = tail.interruption {
                    covered[begin..pos].fill(true);
                    covered[pos + 1..begin + span].fill(true);
                    interrupted[pos] = true;
                    Following::InterruptedPolyA
                } else {
                    covered[begin..begin + span].fill(true);
                    Following::PolyA
                }
            } else if orientation == Orientation::Both {
                Following::AmbiguousOrientation
            } else {
                Following::Unclassified
            };
            hits.push(Hit {
                context: ContextKey {
                    motif: motif.name.clone(),
                    partial: stop - start < motif.sequence.len(),
                    missing_3p_bases,
                    orientation,
                    location,
                    region_id,
                    following,
                },
                start,
                stop,
                adjacent_a_bases: tail.adjacent,
                poly_a_bases: tail.bases,
                poly_a_interruption: tail.interruption.map(|position| Interruption {
                    position,
                    base: bases[position] as char,
                }),
                unassigned_flank_bases: 0,
            });
        }
        for hit in &mut hits {
            if hit.context.following != Following::Unclassified {
                continue;
            }
            hit.context.following = if hit.context.orientation == Orientation::ReverseComplement {
                classify_flank(
                    hit,
                    (0..hit.start).rev(),
                    bases,
                    &covered,
                    input,
                    self.min_insert,
                )
            } else {
                classify_flank(
                    hit,
                    hit.stop..read.len(),
                    bases,
                    &covered,
                    input,
                    self.min_insert,
                )
            };
        }
        let unassigned_bases = covered.iter().filter(|&&b| !b).count();
        Ok(Observation {
            hits,
            technical_sequence_only: unassigned_bases == 0,
            technical_sequence_with_interruption: unassigned_bases > 0
                && covered
                    .iter()
                    .zip(interrupted)
                    .all(|(&matched, gap)| matched || gap),
            unassigned_bases,
        })
    }
}
