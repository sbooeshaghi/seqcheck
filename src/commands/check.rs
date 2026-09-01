use crate::commands::coverage::CoverageCollector;
use crate::commands::fixed::FixedCollector;
use crate::commands::length::LengthCollector;
use crate::commands::onlist::OnlistCollector;
use crate::commands::overlap::{self, OverlapPolicy, OverlapPolicyArgs};
use crate::commands::primer::PrimerCollector;
use crate::commands::quality::{QualityCollector, QualityPolicy, QualityPolicyArgs};
use crate::commands::random::RandomCollector;
use crate::context::load_resolved_inputs;
use crate::report::{input_check_result, write_report, AtomicResult, Report};
use crate::scan::{run_collector, FastqCollector, FastqRecord};
use crate::CommonMetricArgs;
use anyhow::Result;

#[derive(Debug, clap::Args)]
pub struct CheckArgs {
    #[command(flatten)]
    pub common: CommonMetricArgs,

    #[command(flatten)]
    pub quality: QualityPolicyArgs,

    #[command(flatten)]
    pub overlap: OverlapPolicyArgs,
}

struct CheckCollectorBundle {
    length: LengthCollector,
    coverage: CoverageCollector,
    quality: QualityCollector,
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
    let loaded = load_resolved_inputs(
        &args.common.spec,
        &args.common.modality,
        &args.common.fastqs,
        args.common.n_reads,
        args.common.auth_profile.as_deref(),
    )?;

    let mut report = Report::new(
        "check",
        args.common.spec.clone(),
        &args.common.modality,
        args.common.n_reads,
    );
    report.results.push(input_check_result(&loaded.input_check));

    for input in &loaded.inputs {
        report.results.extend(run_collector(
            input,
            args.common.n_reads,
            CheckCollectorBundle::new(input, &loaded.remote_access, quality_policy)?,
        )?);
    }
    report.results.extend(overlap::collect_results(
        &loaded,
        &args.common.modality,
        args.common.n_reads,
        overlap_policy,
    )?);

    write_report(&args.common.output, args.common.format, &report)
}

impl CheckCollectorBundle {
    fn new(
        input: &crate::context::ResolvedInput,
        remote_access: &crate::auth::RemoteAccess,
        quality_policy: QualityPolicy,
    ) -> Result<Self> {
        Ok(Self {
            length: LengthCollector::new(input),
            coverage: CoverageCollector::new(input),
            quality: QualityCollector::new(input, quality_policy),
            primer: PrimerCollector::new(input),
            fixed: FixedCollector::new(input)?,
            onlist: OnlistCollector::new(input, remote_access)?,
            random: RandomCollector::new(input),
        })
    }
}

impl FastqCollector for CheckCollectorBundle {
    type Output = Vec<AtomicResult>;

    fn observe(&mut self, record: FastqRecord<'_>) -> Result<()> {
        self.length.observe(record)?;
        self.coverage.observe(record)?;
        self.quality.observe(record)?;
        if let Some(primer) = self.primer.as_mut() {
            primer.observe(record)?;
        }
        self.fixed.observe(record)?;
        self.onlist.observe(record)?;
        self.random.observe(record)?;
        Ok(())
    }

    fn finish(self, sampled_count: usize) -> Vec<AtomicResult> {
        let mut results = Vec::new();
        results.push(self.length.finish(sampled_count));
        results.extend(self.coverage.finish(sampled_count));
        results.extend(self.quality.finish(sampled_count));
        if let Some(primer) = self.primer {
            results.push(primer.finish(sampled_count));
        }
        results.extend(self.fixed.finish(sampled_count));
        results.extend(self.onlist.finish(sampled_count));
        results.extend(self.random.finish(sampled_count));
        results
    }
}
