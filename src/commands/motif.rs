use crate::context::ResolvedInput;
use crate::library_search::Orientation;
use crate::motif::{region_location, ContextKey, Following, Location, MotifOptions, Panel};
use crate::report::{fraction_or_none, input_check_result, AtomicResult, Report, ResultBuilder};
use crate::scan::{run_collector, FastqCollector, FastqRecord};
use crate::CommonMetricArgs;
use anyhow::{Context, Result};
use serde_json::json;
use std::collections::BTreeMap;
use std::sync::Arc;

#[derive(Debug, clap::Args)]
pub struct MotifArgs {
    #[command(flatten)]
    pub options: MotifOptions,
    #[command(flatten)]
    pub common: CommonMetricArgs,
}

pub fn run(args: &MotifArgs) -> Result<()> {
    let panel = args
        .options
        .load()?
        .context("motif requires --motifs TSV")?;
    let loaded = args.common.input.load()?;
    let n = args.common.input.n_reads;
    let mut report = Report::new(
        "motif",
        loaded.spec_source.clone(),
        &args.common.input.modality,
        n,
    );
    report.results.push(input_check_result(&loaded.input_check));
    for input in &loaded.inputs {
        let collector = MotifCollector::new(input, panel.clone());
        report.results.push(run_collector(input, n, collector)?);
    }
    args.common.write_report(&report)
}

#[derive(Default)]
struct Counts {
    reads: usize,
    hits: usize,
    technical_only: usize,
    last_record: Option<usize>,
}

impl Counts {
    fn add(&mut self, index: usize, technical_only: bool) {
        self.hits += 1;
        if self.last_record != Some(index) {
            self.reads += 1;
            self.technical_only += usize::from(technical_only);
            self.last_record = Some(index);
        }
    }
}

type Position = (String, Orientation, usize, usize);

pub(crate) struct MotifCollector {
    input: ResolvedInput,
    panel: Arc<Panel>,
    any: usize,
    full: usize,
    unexpected: usize,
    unresolved: usize,
    junction: usize,
    poly_a: usize,
    interrupted_poly_a: usize,
    truncated_junction: usize,
    technical_with_interruption: usize,
    potential_insert: usize,
    technical_only: usize,
    by_motif: BTreeMap<String, Counts>,
    by_region: BTreeMap<String, Counts>,
    by_context: BTreeMap<ContextKey, Counts>,
    positions: BTreeMap<Position, usize>,
}

impl MotifCollector {
    pub(crate) fn new(input: &ResolvedInput, panel: Arc<Panel>) -> Self {
        Self {
            input: input.clone(),
            panel,
            any: 0,
            full: 0,
            unexpected: 0,
            technical_only: 0,
            unresolved: 0,
            junction: 0,
            poly_a: 0,
            interrupted_poly_a: 0,
            truncated_junction: 0,
            technical_with_interruption: 0,
            potential_insert: 0,
            by_motif: BTreeMap::new(),
            by_region: BTreeMap::new(),
            by_context: BTreeMap::new(),
            positions: BTreeMap::new(),
        }
    }
}

impl FastqCollector for MotifCollector {
    type Output = AtomicResult;

    fn observe(&mut self, record: FastqRecord<'_>) -> Result<()> {
        let obs = self.panel.observe(&self.input, record.sequence)?;
        self.any += usize::from(!obs.hits.is_empty());
        self.full += usize::from(obs.hits.iter().any(|h| !h.context.partial));
        self.unexpected += usize::from(obs.has_unexpected(None));
        self.unresolved += usize::from(
            obs.hits
                .iter()
                .any(|h| h.context.location == Location::Unresolved),
        );
        let has = |context| obs.hits.iter().any(|h| h.context.following == context);
        let exact = has(Following::PolyA);
        let interrupted = has(Following::InterruptedPolyA);
        self.junction += usize::from(exact || interrupted);
        self.poly_a += usize::from(exact);
        self.interrupted_poly_a += usize::from(interrupted);
        self.truncated_junction +=
            usize::from(obs.hits.iter().any(|h| h.context.missing_3p_bases != 0));
        self.technical_with_interruption += usize::from(obs.technical_sequence_with_interruption);
        self.potential_insert += usize::from(has(Following::PotentialInsert));
        self.technical_only += usize::from(obs.technical_sequence_only);
        for hit in obs.hits {
            let key = hit.context;
            self.by_motif
                .entry(key.motif.clone())
                .or_default()
                .add(record.index, obs.technical_sequence_only);
            if let Some(region) = &key.region_id {
                self.by_region
                    .entry(region.clone())
                    .or_default()
                    .add(record.index, obs.technical_sequence_only);
            }
            *self
                .positions
                .entry((key.motif.clone(), key.orientation, hit.start, hit.stop))
                .or_default() += 1;
            self.by_context
                .entry(key)
                .or_default()
                .add(record.index, obs.technical_sequence_only);
        }
        Ok(())
    }

    fn finish(self, n: usize) -> AtomicResult {
        let mut b = ResultBuilder::new(
            "motif",
            vec![self.input.file_id()],
            vec![self.input.read.read_id.clone()],
            Vec::new(),
        );
        b.expected_records(
            "motifs",
            "Technical sequences in forward orientation; both strands searched.",
            &self.panel.motifs,
        );
        b.expected_scalar(
            "strict",
            "Disable terminal motif loss at poly(A) junctions and interrupted A runs.",
            self.panel.strict,
            None,
        );
        for (name, value, definition) in [
            ("min_overlap", self.panel.min_overlap, "Minimum exact retained length for a clipped or truncated match."),
            ("min_poly_a", self.panel.min_poly_a, "Minimum number of A bases, excluding interruptions, in motif orientation."),
            ("min_insert", self.panel.min_insert, "Minimum non-homopolymer canonical flank not explained by listed sequences. Not proof of an insert.")
        ] {
            b.expected_scalar(name, definition, value, Some("nt"));
        }
        for (name, value, definition) in [
            ("sampled_count", n, "All inspected reads; denominator for every fraction below."),
            ("hit_read_count", self.any, "Reads containing one or more listed motifs."),
            ("full_read_count", self.full, "Reads with at least one full match."),
            ("partial_only_read_count", self.any - self.full, "Reads with partial matches but no full match."),
            ("unexpected_read_count", self.unexpected, "Reads with a hit wholly within a resolved random biological region; diagnostic only."),
            ("unresolved_read_count", self.unresolved, "Reads with a hit in an indeterminate interval. These hits cannot be assigned to an exact region."),
            ("poly_a_junction_read_count", self.junction, "Distinct reads with any qualifying poly(A) junction, uninterrupted or interrupted."),
            ("poly_a_read_count", self.poly_a, "Reads with an uninterrupted A run immediately after a full or partial motif, in motif orientation."),
            ("interrupted_poly_a_read_count", self.interrupted_poly_a, "Reads with a qualifying A run interrupted by one canonical non-A base."),
            ("truncated_poly_a_read_count", self.truncated_junction, "Reads with one or two 3' motif bases absent at an observed poly(A) junction."),
            ("potential_insert_read_count", self.potential_insert, "Reads with a potential insert following a match, not proof of biological origin."),
            ("technical_sequence_only_count", self.technical_only, "Reads entirely covered by listed matches and adjacent qualifying poly(A) runs; not a claim about origin."),
            ("technical_sequence_with_interruption_count", self.technical_with_interruption, "Reads whose only unassigned bases are observed interruptions of qualifying A runs. Excludes fully covered reads."),
        ] {
            b.observed_scalar(name, definition, value, Some("count"));
        }
        b.observed_scalar(
            "hit_read_fraction",
            "Reads with any motif divided by sampled reads.",
            fraction_or_none(self.any, n),
            Some("fraction"),
        );
        let rows = self
            .panel
            .motifs
            .iter()
            .map(|m| {
                let counts = self.by_motif.get(&m.name);
                let reads = counts.map_or(0, |c| c.reads);
                json!({
                    "motif": m.name, "read_count": reads,
                    "hit_count": counts.map_or(0, |c| c.hits),
                    "technical_only_read_count": counts.map_or(0, |c| c.technical_only),
                    "read_fraction": fraction_or_none(reads, n)
                })
            })
            .collect::<Vec<_>>();
        b.observed_records("by_motif", "Distinct reads and occurrences by motif.", rows);
        let regions = self
            .input
            .coordinates
            .iter()
            .map(|r| {
                let counts = self.by_region.get(&r.region.region_id);
                let reads = counts.map_or(0, |c| c.reads);
                json!({
                    "region_id": r.region.region_id, "region_type": r.region.region_type.display(),
                    "sequence_type": r.region.sequence_type, "location": region_location(&r.region),
                    "read_count": reads, "hit_count": counts.map_or(0, |c| c.hits),
                    "technical_only_read_count": counts.map_or(0, |c| c.technical_only),
                    "read_fraction": fraction_or_none(reads, n)
                })
            })
            .collect::<Vec<_>>();
        b.observed_records("by_region", "Hits wholly contained in exact projected intervals. Indeterminate regions are not negative calls.", regions);
        let rows = self
            .by_context
            .into_iter()
            .map(|(key, counts)| {
                let mut row = json!(key);
                row["read_count"] = json!(counts.reads);
                row["hit_count"] = json!(counts.hits);
                row["technical_only_read_count"] = json!(counts.technical_only);
                row["read_fraction"] = json!(fraction_or_none(counts.reads, n));
                row
            })
            .collect::<Vec<_>>();
        b.observed_records("contexts", "Distinct reads per combination, not additive. Following sequence is in motif orientation.", rows);
        let rows = self.positions.into_iter().map(|((name, strand, start, stop), count)| {
            json!({"motif":name,"orientation":strand,"start":start,"stop":stop,"hit_count":count})
        }).collect::<Vec<_>>();
        b.observed_records(
            "positions",
            "Exact occurrences in zero-based, half-open FASTQ coordinates.",
            rows,
        );
        b.build()
    }
}
