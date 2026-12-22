//! Evaluate precompiled cycle comparisons while the ordinary collectors run.
mod conditional;
use crate::context::LoadedInputs;
use crate::relation_plan::{self, Bound, Check};
use crate::report::{AssessmentType, AtomicResult, ResultBuilder};
use crate::scan::FastqRecord;
use anyhow::Result;
use conditional::Conditional;
use std::path::Path;

#[derive(Default, Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Counts {
    pub matching: u64,
    pub mismatching: u64,
    pub unresolved: u64,
    pub before_only: u64,
    pub after_only: u64,
    pub both: u64,
    pub examples: Vec<usize>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Status {
    Match,
    Mismatch,
    Unknown,
}

fn call(read: &[u8], cycle: usize) -> Option<u8> {
    read.get(cycle - 1)
        .map(u8::to_ascii_uppercase)
        .filter(|b| b"ACGT".contains(b))
}

fn compare(pairs: impl Iterator<Item = (Option<u8>, Option<u8>)>) -> Status {
    let mut status = Status::Match;
    for pair in pairs {
        match pair {
            (Some(a), Some(b)) if a != b => return Status::Mismatch,
            (Some(_), Some(_)) => {}
            _ => status = Status::Unknown,
        }
    }
    status
}

fn flank(read: &[u8], start: usize, expected: &str) -> Status {
    if expected.is_empty() {
        return Status::Unknown;
    }
    compare(
        expected
            .bytes()
            .enumerate()
            .map(|(i, b)| (call(read, start + i), Some(b))),
    )
}

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'T' => b'A',
        b'G' => b'C',
        _ => b'G',
    }
}

impl Counts {
    fn observe(&mut self, check: &Check, x: &[u8], y: &[u8], index: usize) {
        use Status::*;
        let status = match check {
            Check::Equal {
                cycles,
                complement: rc,
                ..
            } => compare(cycles.iter().map(|&[a, b]| {
                let base = call(y, b);
                (call(x, a), if *rc { base.map(complement) } else { base })
            })),
            Check::Junction {
                after,
                before_bases,
                after_bases,
                ..
            } => {
                let l = flank(x, after + 1 - before_bases.len(), before_bases);
                let r = flank(x, after + 1, after_bases);
                match (l, r) {
                    (Match, Match) => Match,
                    (Mismatch, Match) => {
                        self.before_only += 1;
                        Mismatch
                    }
                    (Match, Mismatch) => {
                        self.after_only += 1;
                        Mismatch
                    }
                    (Mismatch, Mismatch) => {
                        self.both += 1;
                        Mismatch
                    }
                    // One known contradiction still counts. We cannot
                    // localize it to one side when the other is unknown.
                    (Mismatch, _) | (_, Mismatch) => Mismatch,
                    _ => Unknown,
                }
            }
        };
        match status {
            Match => self.matching += 1,
            Unknown => self.unresolved += 1,
            Mismatch => {
                self.mismatching += 1;
                if self.examples.len() < 4 {
                    self.examples.push(index)
                }
            }
        }
    }
}

pub(crate) struct Evaluator {
    bound: Bound,
    slots: Vec<[Option<usize>; 2]>,
    counts: Vec<Counts>,
    conditional: Vec<Conditional>,
}

impl Evaluator {
    pub(crate) fn new(path: &Path, config: Option<&str>, loaded: &LoadedInputs) -> Result<Self> {
        let bound = relation_plan::load(path, config, &loaded.spec)?;
        let checks = &bound.plan.checks;
        let find = |id: &str| loaded.inputs.iter().position(|i| i.read.read_id == id);
        let slots = checks
            .iter()
            .map(|c| match c {
                Check::Equal { reads, .. } => [find(&reads[0]), find(&reads[1])],
                Check::Junction { read, .. } => [find(read), None],
            })
            .collect();
        let counts = vec![Counts::default(); checks.len()];
        let conditional = bound
            .conditions
            .iter()
            .flat_map(|g| &g.tests)
            .map(|test| Conditional::bind(test, &bound.plan, loaded))
            .collect::<Result<_>>()?;
        Ok(Self {
            conditional,
            bound,
            slots,
            counts,
        })
    }
    pub(crate) fn observe(&mut self, tuple: &[FastqRecord<'_>]) {
        for test in &mut self.conditional {
            test.observe(&self.bound.plan, &self.slots, tuple);
        }
        let read = |i: Option<usize>| i.map_or(&[][..], |j| tuple[j].sequence.as_bytes());
        for ((check, [x, y]), count) in self
            .bound
            .plan
            .checks
            .iter()
            .zip(&self.slots)
            .zip(&mut self.counts)
        {
            count.observe(check, read(*x), read(*y), tuple[0].index);
        }
    }
    pub(crate) fn finish(self, loaded: &LoadedInputs, n: usize) -> AtomicResult {
        // SeqMake interprets a "relations" row as actual measurements.
        let empty = self.bound.plan.checks.is_empty();
        let mut row = ResultBuilder::new(
            if empty { "relation_plan" } else { "relations" },
            loaded.inputs.iter().map(|i| i.file_id()).collect(),
            loaded
                .inputs
                .iter()
                .map(|i| i.read.read_id.clone())
                .collect(),
            vec![],
        );
        row.expected_scalar(
            "configuration",
            "Named sequencing configuration",
            self.bound.config,
            None,
        );
        row.expected_scalar(
            "trace_sha256",
            "Checked construction",
            self.bound.trace_sha256,
            None,
        );
        row.expected_scalar(
            "plan_sha256",
            "SeqSpec and ordered checks",
            self.bound.plan.plan_sha256,
            None,
        );
        let exp = row.expected_records(
            "checks",
            "In plan order, one-based retained cycles. Junctions compare fixed flanks only.",
            self.bound.plan.checks,
        );
        row.observed_scalar("sampled_count", "Synchronized tuples", n, Some("count"));
        if empty {
            let count = row.observed_scalar(
                "applicable_check_count",
                "Within-tuple checks in the selected plan",
                0,
                Some("count"),
            );
            row.assessment(
                AssessmentType::Interpretation,
                "no_applicable_relation_checks",
                "This configuration has no within-tuple checks. Only ordinary QC was evaluated.",
                vec![exp],
                vec![count],
            );
            return row.build();
        }
        let obs=row.observed_records("counts","Matches require complete evidence. One definite difference is a mismatch. Examples are up to four one-based tuple numbers. Side-specific counts require both sides to be classified.",&self.counts);
        if let Some(group) = self.bound.conditions {
            row.expected_scalar(
                "conditions_sha256",
                "Eligibility tests bound to the plan",
                group.sha256,
                None,
            );
            row.expected_records("conditions","Each row tests two complete onlist words after its layout anchors. Rows may overlap.",group.tests);
            row.observed_records("conditional_counts","Per condition, in order. The wrong-mate mean excludes self-pairs. The offset control moves the second word one cycle later.",self.conditional.into_iter().map(Conditional::finish).collect::<Vec<_>>());
        }
        let failed = self.counts.iter().filter(|v| v.mismatching > 0).count();
        let unknown = self
            .counts
            .iter()
            .filter(|v| v.matching + v.mismatching == 0)
            .count();
        row.assessment(if failed>0 {AssessmentType::Warning} else if unknown>0 {AssessmentType::Interpretation} else {AssessmentType::Pass},
            "relation_evidence",format!("{failed} checks with discrepancies, {unknown} without decisive evidence. These measurements cannot establish a molecular cause."),vec![exp],vec![obs]);
        row.build()
    }
}
