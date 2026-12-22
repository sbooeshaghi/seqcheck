//! Conditional checks retain the original comparison and its denominator.
//! All list projections are those already resolved for the ordinary QC scan.
use super::{call, compare, complement, flank, Status};
use crate::context::LoadedInputs;
use crate::relation_plan::{word_start, Anchor, Basis, Check, Plan, Test};
use crate::scan::FastqRecord;
use anyhow::{ensure, Context, Result};
use std::{
    collections::{HashMap, HashSet},
    sync::Arc,
};

type Words = Arc<HashSet<String>>;

enum Predicate {
    Fixed(usize, usize, String),
    Listed(usize, usize, usize, Words),
}

fn word(read: &[u8], start: usize, width: usize) -> Option<String> {
    (start..start + width)
        .map(|i| call(read, i).map(char::from))
        .collect()
}

impl Predicate {
    fn evaluate(&self, reads: [&[u8]; 2]) -> Status {
        match self {
            Self::Fixed(i, start, bases) => flank(reads[*i], *start, bases),
            Self::Listed(i, start, width, words) => match word(reads[*i], *start, *width) {
                None => Status::Unknown,
                Some(s) if words.contains(&s) => Status::Match,
                _ => Status::Mismatch,
            },
        }
    }
}

pub(super) struct Conditional {
    predicates: Vec<Predicate>,
    check: usize,
    starts: [usize; 2],
    words: [Words; 2],
    counts: ConditionalCounts,
    // Marginal counts in shared offset order, for all non-self pairings.
    frequencies: HashMap<Vec<u8>, [u64; 2]>,
}

impl Conditional {
    pub(super) fn bind(t: &Test, plan: &Plan, loaded: &LoadedInputs) -> Result<Self> {
        let check = t
            .check
            .checked_sub(1)
            .context("condition index is one based")?;
        let Some(Check::Equal {
            basis: Basis::SameSymbol,
            reads,
            cycles,
            ..
        }) = plan.checks.get(check)
        else {
            anyhow::bail!("conditions require a same-symbol equality")
        };
        ensure!(reads[0] != reads[1], "expected separate reads");
        let starts = [
            word_start(cycles, 0).context("noncontiguous word")?,
            word_start(cycles, 1).context("noncontiguous word")?,
        ];
        let inputs = reads
            .each_ref()
            .map(|r| loaded.inputs.iter().find(|x| x.read.read_id == *r));
        let list = |side: usize, start: usize, width: usize| -> Result<Words> {
            // Missing mates give unresolved calls, never a false onlist match.
            let Some(input) = inputs[side] else {
                return Ok(Arc::default());
            };
            let coord = input
                .coordinates
                .iter()
                .find(|c| {
                    c.start + 1 == start as i64
                        && c.stop - c.start == width as i64
                        && c.region_offset == 0
                        && c.region.sequence_type == "onlist"
                        && c.region.min_len == width as i64
                        && c.region.max_len == width as i64
                })
                .context("condition requires a complete projected onlist")?;
            Ok(input.projected_onlist(coord)?.1.entries)
        };
        let words = [
            list(0, starts[0], cycles.len())?,
            list(1, starts[1], cycles.len())?,
        ];
        let mut predicates = Vec::new();
        for anchor in &t.when {
            let (id, start, n) = match anchor {
                Anchor::Fixed { read, start, bases } => {
                    ensure!(
                        bases.bytes().all(|x| b"ACGT".contains(&x)),
                        "invalid fixed condition"
                    );
                    (read, *start, bases.len())
                }
                Anchor::Onlist { read, start, width } => (read, *start, *width),
            };
            let i = reads
                .iter()
                .position(|s| s == id)
                .context("condition outside compared reads")?;
            let end = start.checked_add(n).context("condition overflow")?;
            let limit = loaded
                .spec
                .sequence_spec
                .iter()
                .find(|r| r.read_id == *id)
                .context("unknown read")?
                .max_len;
            ensure!(
                start > 0 && n > 0 && end - 1 <= usize::try_from(limit)?,
                "invalid condition interval"
            );
            ensure!(
                end <= starts[i] || start >= starts[i] + cycles.len(),
                "layout condition touches the tested word"
            );
            predicates.push(match anchor {
                Anchor::Fixed { bases, .. } => Predicate::Fixed(i, start, bases.clone()),
                Anchor::Onlist { .. } => Predicate::Listed(i, start, n, list(i, start, n)?),
            });
        }
        Ok(Self {
            check,
            predicates,
            words,
            starts,
            counts: ConditionalCounts::default(),
            frequencies: HashMap::new(),
        })
    }

    pub(super) fn observe(
        &mut self,
        plan: &Plan,
        slots: &[[Option<usize>; 2]],
        tuple: &[FastqRecord<'_>],
    ) {
        let reads = slots[self.check].map(|j| j.map_or(&[][..], |i| tuple[i].sequence.as_bytes()));
        let Check::Equal {
            cycles,
            complement: rc,
            ..
        } = &plan.checks[self.check]
        else {
            unreachable!()
        };
        let c = &mut self.counts;
        let mut unknown = false;
        for p in &self.predicates {
            match p.evaluate(reads) {
                Status::Mismatch => {
                    c.layout_mismatches += 1;
                    return;
                }
                Status::Unknown => unknown = true,
                Status::Match => {}
            }
        }
        if unknown {
            c.layout_unresolved += 1;
            return;
        }
        c.layout_matches += 1;
        let listed = |i: usize, shift: usize| {
            word(reads[i], self.starts[i] + shift, cycles.len()).map(|s| self.words[i].contains(&s))
        };
        let equal = |shift: usize| {
            compare(cycles.iter().map(|&[x, y]| {
                let v = call(reads[1], y + shift);
                (call(reads[0], x), if *rc { v.map(complement) } else { v })
            })) == Status::Match
        };
        // Same layout selection, move only the second word by one cycle.
        let left = listed(0, 0);
        if left == Some(true) && equal(1) && listed(1, 1) == Some(true) {
            c.plus_one_matches += 1
        }
        let matched = equal(0);
        c.matching_before_lists += u64::from(matched);
        match (left, listed(1, 0)) {
            (Some(true), Some(true)) => {}
            (None, _) | (_, None) => {
                c.uncalled += 1;
                return;
            }
            _ => {
                c.offlist += 1;
                return;
            }
        }
        c.eligible += 1;
        if matched {
            c.matching += 1
        } else {
            c.mismatching += 1;
            if c.examples.len() < 4 {
                c.examples.push(tuple[0].index)
            }
        }
        for i in 0..2 {
            let key = cycles
                .iter()
                .map(|pair| {
                    let b = call(reads[i], pair[i]).expect("complete onlist word");
                    if i == 1 && *rc {
                        complement(b)
                    } else {
                        b
                    }
                })
                .collect();
            self.frequencies.entry(key).or_default()[i] += 1;
        }
    }

    pub(super) fn finish(self) -> ConditionalCounts {
        let mut c = self.counts;
        if c.eligible > 1 {
            // Every ordered off-diagonal pair occurs in one nonzero cyclic shift.
            let all: u128 = self
                .frequencies
                .values()
                .map(|[x, y]| u128::from(*x) * u128::from(*y))
                .sum();
            c.mean_wrong_mate =
                Some((all - u128::from(c.matching)) as f64 / (c.eligible - 1) as f64);
        }
        c
    }
}
/// Layout predicates and the two list tests never use barcode equality.
#[derive(Default, Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct ConditionalCounts {
    pub layout_matches: u64,
    pub layout_mismatches: u64,
    pub layout_unresolved: u64,
    pub matching_before_lists: u64,
    pub offlist: u64,
    pub uncalled: u64,
    pub eligible: u64,
    pub matching: u64,
    pub mismatching: u64,
    pub mean_wrong_mate: Option<f64>,
    pub plus_one_matches: u64,
    pub examples: Vec<usize>,
}
