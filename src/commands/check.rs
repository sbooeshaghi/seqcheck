use crate::commands::composition::CompositionCollector;
use crate::commands::coverage::{self, CoverageCollector};
use crate::commands::fixed::FixedCollector;
use crate::commands::length::LengthCollector;
use crate::commands::onlist::OnlistCollector;
use crate::commands::overlap::{self, OverlapPolicy, OverlapPolicyArgs};
use crate::commands::primer::PrimerCollector;
use crate::commands::quality::{QualityCollector, QualityPolicy, QualityPolicyArgs};
use crate::commands::random::RandomCollector;
use crate::report::{input_check_result, AtomicResult, Report};
use crate::scan::{run_collector, FastqCollector, FastqRecord};
use crate::CommonMetricArgs;
use anyhow::Result;

#[derive(Debug, clap::Args)]
pub struct CheckArgs {
    /// SeqMake relations JSON. Evaluate on synchronized tuples during this scan.
    #[arg(long)]
    pub relations: Option<std::path::PathBuf>,
    /// Named configuration in the relations document.
    #[arg(long, requires = "relations")]
    pub config: Option<String>,
    #[command(flatten)]
    pub motifs: crate::motif::MotifOptions,
    #[command(flatten)]
    pub limits: crate::commands::random::RandomLimits,
    #[command(flatten)]
    pub diagnostic: crate::onlist_distance::DistanceArgs,
    #[command(flatten)]
    pub library: crate::library_search::LibrarySearchArgs,
    #[arg(long, default_value_t = 10000, value_parser = clap::value_parser!(u32).range(1..),
        help = "Maximum distinct read-structure patterns per input; exceeding this fails rather than dropping counts")]
    pub max_structure_patterns: u32,
    #[command(flatten)]
    pub common: CommonMetricArgs,

    #[command(flatten)]
    pub quality: QualityPolicyArgs,

    #[command(flatten)]
    pub overlap: OverlapPolicyArgs,

    #[arg(
        long,
        help = "Require A/C/G/T-only reads for joint sequence agreement (quality and UMI uniqueness are not required)"
    )]
    pub require_canonical: bool,
}

struct CheckCollectorBundle {
    motif: Option<crate::commands::motif::MotifCollector>,
    library: Option<crate::library_search::LibraryCollector>,
    input: crate::context::ResolvedInput,
    require_canonical: bool,
    agreement_counts: [usize; 3],
    structure_counts: crate::structure::StructureCounts,
    length: LengthCollector,
    coverage: CoverageCollector,
    quality: QualityCollector,
    composition: CompositionCollector,
    primer: Option<PrimerCollector>,
    fixed: FixedCollector,
    onlist: OnlistCollector,
    random: RandomCollector,
}

pub fn run(args: &CheckArgs) -> Result<()> {
    let quality_policy = QualityPolicy::new(
        args.quality.minimum_phred,
        args.quality.maximum_low_quality_fraction,
    )?;
    let overlap_policy = OverlapPolicy::new(
        args.overlap.maximum_overlap_mismatch_fraction,
        args.overlap.minimum_overlap_comparable_fraction,
    )?;
    let motifs = args.motifs.load()?;
    let loaded = args.common.input.load()?;

    let mut report = Report::new(
        "check",
        loaded.spec_source.clone(),
        &args.common.input.modality,
        args.common.input.n_reads,
    );
    report.results.push(input_check_result(&loaded.input_check));
    let catalog = args
        .library
        .library_search
        .then(|| crate::library_search::LibraryCatalog::new(&loaded, &args.common.input.modality))
        .transpose()?;

    let evaluator = args
        .relations
        .as_deref()
        .map(|path| crate::relations::Evaluator::new(path, args.config.as_deref(), &loaded))
        .transpose()?;
    let mut bundles = Vec::new();
    for input in &loaded.inputs {
        let collector = CheckCollectorBundle::new(
            input,
            quality_policy,
            args,
            motifs
                .as_ref()
                .map(|panel| crate::commands::motif::MotifCollector::new(input, panel.clone())),
            catalog.as_ref().map(|c| {
                crate::library_search::LibraryCollector::new(
                    crate::library_search::LibrarySearch::new(c.clone(), input, &args.library),
                )
            }),
        )?;
        if evaluator.is_some() {
            bundles.push(collector);
        } else {
            report
                .results
                .extend(run_collector(input, args.common.input.n_reads, collector)?);
        }
    }
    if let Some(mut evaluator) = evaluator {
        let n =
            crate::scan::scan_read_tuples(&loaded.inputs, args.common.input.n_reads, |records| {
                for (bundle, record) in bundles.iter_mut().zip(records) {
                    bundle.observe(*record)?;
                }
                evaluator.observe(records);
                Ok(())
            })?;
        for bundle in bundles {
            report.results.extend(bundle.finish(n));
        }
        report.results.push(evaluator.finish(&loaded, n));
    }
    report.results.extend(overlap::collect_results(
        &loaded,
        &args.common.input.modality,
        args.common.input.n_reads,
        overlap_policy,
    )?);
    report.results.push(coverage::library_coverage(&loaded)?);

    args.common.write_report(&report)
}

impl CheckCollectorBundle {
    fn new(
        input: &crate::context::ResolvedInput,
        quality_policy: QualityPolicy,
        args: &CheckArgs,
        motif: Option<crate::commands::motif::MotifCollector>,
        library: Option<crate::library_search::LibraryCollector>,
    ) -> Result<Self> {
        Ok(Self {
            motif,
            library,
            input: input.clone(),
            require_canonical: args.require_canonical,
            agreement_counts: [0; 3],
            structure_counts: crate::structure::StructureCounts::new(
                args.max_structure_patterns as usize,
            ),
            length: LengthCollector::new(input),
            coverage: CoverageCollector::new(input),
            quality: QualityCollector::new(input, quality_policy),
            composition: CompositionCollector::new(input),
            primer: PrimerCollector::new(input),
            fixed: FixedCollector::new(input)?,
            onlist: OnlistCollector::new(input, args.diagnostic.distance)?,
            random: RandomCollector::new(input, args.limits.max_random_sequences),
        })
    }
}

impl FastqCollector for CheckCollectorBundle {
    type Output = Vec<AtomicResult>;

    fn observe(&mut self, record: FastqRecord<'_>) -> Result<()> {
        if let Some(motif) = &mut self.motif {
            motif.observe(record)?;
        }
        if let Some(library) = &mut self.library {
            library.observe(record)?;
        }
        self.length.observe(record)?;
        self.coverage.observe(record)?;
        self.quality.observe(record)?;
        self.composition.observe(record)?;
        if let Some(primer) = self.primer.as_mut() {
            primer.observe(record)?;
        }
        let mut regions = Vec::new();
        let mut retain = |region: &seqspec::region::RegionCoordinate,
                          evidence: &crate::measure::SequenceEvidence| {
            regions.push(crate::placement::RegionCandidates::new(
                &region.region.region_id,
                &region.region.sequence_type,
                region.start,
                region.stop,
                evidence,
            ));
        };
        let fixed_matches = self.fixed.observe_with_evidence(record, &mut retain)?;
        let onlist_matches = self.onlist.observe_with_evidence(record, &mut retain)?;
        let agreement = crate::measure::joint_agreement(
            &self.input,
            record.sequence,
            fixed_matches && onlist_matches,
            self.require_canonical,
        );
        let index = match agreement {
            crate::measure::Agreement::Match => 0,
            crate::measure::Agreement::Mismatch => 1,
            crate::measure::Agreement::Unresolved => 2,
        };
        self.agreement_counts[index] += 1;
        self.structure_counts.observe(
            crate::structure::ReadStructure::new(
                &self.input,
                record.len(),
                agreement,
                self.require_canonical,
                regions,
            ),
            record,
        )?;
        self.random.observe(record)?;
        Ok(())
    }

    fn finish(self, sampled_count: usize) -> Vec<AtomicResult> {
        let mut results = Vec::new();
        if let Some(motif) = self.motif {
            results.push(motif.finish(sampled_count));
        }
        if let Some(library) = self.library {
            results.push(library.finish(sampled_count));
        }
        let mut agreement = crate::report::ResultBuilder::new(
            "agreement",
            vec![self.input.file_id()],
            vec![self.input.read.read_id.clone()],
            Vec::new(),
        );
        agreement.expected_scalar("require_canonical", "Whether joint agreement requires A/C/G/T-only reads. No quality threshold or UMI uniqueness requirement is applied.", self.require_canonical, None);
        agreement.observed_scalar(
            "sampled_count",
            "Number of records inspected from this FASTQ; sampling details are reported in input_check.",
            sampled_count,
            Some("count"),
        );
        for (name, count) in ["matching_count", "mismatching_count", "unresolved_count"]
            .into_iter()
            .zip(self.agreement_counts)
        {
            agreement.observed_scalar(name, "Joint length, coverage, and exact fixed/onlist agreement. Unresolved geometry cannot establish a match; a known violation establishes a mismatch.", count, Some("count"));
        }
        agreement.observed_scalar("matching_fraction", "Joint matching records divided by all inspected records, including unresolved records.", crate::report::fraction_or_none(self.agreement_counts[0], sampled_count), Some("fraction"));
        results.push(agreement.build());
        results.push(self.structure_counts.finish(
            &self.input,
            sampled_count,
            self.require_canonical,
        ));
        results.push(self.length.finish(sampled_count));
        results.extend(self.coverage.finish(sampled_count));
        results.extend(self.quality.finish(sampled_count));
        results.extend(self.composition.finish(sampled_count));
        if let Some(primer) = self.primer {
            results.push(primer.finish(sampled_count));
        }
        results.extend(self.fixed.finish(sampled_count));
        results.extend(self.onlist.finish(sampled_count));
        results.extend(self.random.finish(sampled_count));
        results
    }
}
