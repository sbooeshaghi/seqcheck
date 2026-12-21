pub mod auth;
pub mod commands;
pub mod context;
pub mod html_report;
pub mod inference;
pub mod library_search;

mod input;
pub mod measure;
pub mod motif;
pub mod onlist_distance;
pub mod patterns;
pub mod placement;
mod record_output;
pub mod recovery;
mod relation_plan;
mod relations;
pub mod report;
pub mod sampling;
pub mod scan;
pub mod sequence;
pub mod structure;
mod timestamp;
mod tuples;

use anyhow::Result;
use clap::{Args, Parser, Subcommand};
use report::OutputFormat;
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(
    name = "seqcheck",
    version,
    about = "Measure FASTQ agreement with seqspec read designs"
)]
pub struct Cli {
    #[command(subcommand)]
    pub command: Commands,
}

#[derive(Subcommand, Debug)]
pub enum Commands {
    #[command(hide = true)]
    Auth(commands::auth::AuthArgs),
    /// Summarize read agreement, regional QC, and operational overlap.
    Check(commands::check::CheckArgs),
    /// Infer candidate read structures from sequence anchors and optional template priors.
    Infer(commands::infer::InferArgs),
    /// Stream per-read regional evidence as JSONL, retaining supplied read tuples.
    Inspect(commands::records::InspectArgs),
    /// Select original FASTQ records by findings; retain supplied tuples by default.
    Extract(commands::records::ExtractArgs),
    /// Filter supplied tuples and correct uniquely supported, explicitly permitted errors.
    Filter(commands::filter::FilterArgs),
    /// Measure observed coverage of declared regions.
    Coverage(commands::coverage::CoverageArgs),
    /// Extract sequences within one declared region.
    Cut(commands::cut::CutArgs),
    /// Measure exact fixed-sequence agreement, positions, and orientations.
    Fixed(commands::fixed::FixedArgs),
    /// Count observed sequences within one declared region.
    Hist(commands::hist::HistArgs),
    /// Compare read lengths with the declared range.
    Length(commands::length::LengthArgs),
    /// Locate named technical sequences and describe their regional context.
    Motif(commands::motif::MotifArgs),
    /// Measure barcode-list membership, positions, and orientations.
    Onlist(commands::onlist::OnlistArgs),
    /// Compare bases shared by read objects within declared regions.
    Overlap(commands::overlap::OverlapArgs),
    /// Locate the declared primer sequence in observed reads.
    Primer(commands::primer::PrimerArgs),
    /// Measure regional and per-position Phred quality.
    Quality(commands::quality::QualityArgs),
    /// Count A/C/G/T and non-ACGT bases at each position within declared regions.
    Composition(commands::composition::CompositionArgs),
    /// Measure sequence diversity and non-ACGT content in random regions.
    Random(commands::random::RandomArgs),
    /// Render a saved JSON QC report as HTML.
    Report(commands::report::ReportArgs),
    /// Show the tool version, seqspec file version, and assay ID.
    Version(commands::version::VersionArgs),
}

pub(crate) fn parse_fraction(value: &str) -> std::result::Result<f64, String> {
    let fraction: f64 = value
        .parse()
        .map_err(|_| "expected a number in 0..=1".to_string())?;
    if fraction.is_finite() && (0.0..=1.0).contains(&fraction) {
        Ok(fraction)
    } else {
        Err("expected a finite number in 0..=1".to_string())
    }
}

#[derive(Debug, Clone, Args)]
pub struct CommonMetricArgs {
    #[arg(
        long,
        value_enum,
        help = "Return status 3 after reporting assessments at this severity or worse"
    )]
    pub fail_on: Option<report::FailOn>,
    #[command(flatten)]
    pub input: ReadInputArgs,
    #[arg(short = 'o', long, help = "Path to output file", value_name = "OUT")]
    pub output: Option<PathBuf>,

    #[arg(
        long,
        help = "Output format",
        value_enum,
        default_value_t = OutputFormat::Text
    )]
    pub format: OutputFormat,
}

impl CommonMetricArgs {
    pub fn write_report(&self, report: &report::Report) -> Result<()> {
        report::write_report_with_policy(&self.output, self.format, report, self.fail_on)
    }
}

#[derive(Debug, Clone, Args)]
pub struct ReadInputArgs {
    #[arg(long, value_enum, default_value_t = sampling::Sampling::Prefix, help = "Prefix inspects first N; reservoir scans all records and retains N synchronized tuples")]
    pub sampling: sampling::Sampling,
    #[arg(
        long,
        default_value_t = 17,
        help = "Reproducible reservoir sampling seed"
    )]
    pub seed: u64,

    #[arg(
        short = 'm',
        long,
        help = "Modality to inspect",
        value_name = "MODALITY",
        required = true
    )]
    pub modality: String,

    #[arg(
        short = 's',
        long = "spec",
        visible_alias = "yaml",
        help = "Path or URL to seqspec YAML file",
        value_name = "SPEC",
        required = true
    )]
    pub spec: String,

    #[arg(
        short = 'n',
        long = "n-reads",
        help = "Number of records per FASTQ, selected by --sampling (0 streams all records)",
        default_value_t = 10000,
        value_name = "N"
    )]
    pub n_reads: usize,

    #[arg(
        long,
        env = "SEQCHECK_AUTH_PROFILE",
        help = "Auth profile name for remote resources declared in the seqspec",
        value_name = "PROFILE"
    )]
    pub auth_profile: Option<String>,

    #[arg(
        help = "FASTQ files or URLs to inspect",
        required = true,
        value_name = "FASTQ"
    )]
    pub fastqs: Vec<String>,
}

impl ReadInputArgs {
    pub(crate) fn resolve(&self) -> Result<context::LoadedInputs> {
        context::load_resolved_inputs(
            &self.spec,
            &self.modality,
            &self.fastqs,
            self.n_reads,
            self.auth_profile.as_deref(),
        )
    }

    pub fn load(&self) -> Result<context::LoadedInputs> {
        self.load_independent(false)
    }
    pub fn load_independent(&self, independent: bool) -> Result<context::LoadedInputs> {
        let mut loaded = self.resolve()?;
        if self.sampling == sampling::Sampling::Reservoir {
            sampling::reservoir(&mut loaded, self.n_reads, self.seed, independent)?;
        }
        Ok(loaded)
    }
}

pub fn run() -> Result<()> {
    let cli = Cli::parse();

    match cli.command {
        Commands::Auth(args) => commands::auth::run(&args),
        Commands::Infer(args) => commands::infer::run(&args),
        Commands::Inspect(args) => commands::records::inspect(&args),
        Commands::Extract(args) => commands::records::extract(&args),
        Commands::Filter(args) => commands::filter::run(&args),
        Commands::Check(args) => commands::check::run(&args),
        Commands::Coverage(args) => commands::coverage::run(&args),
        Commands::Cut(args) => commands::cut::run(&args),
        Commands::Fixed(args) => commands::fixed::run(&args),
        Commands::Hist(args) => commands::hist::run(&args),
        Commands::Length(args) => commands::length::run(&args),
        Commands::Motif(args) => commands::motif::run(&args),
        Commands::Onlist(args) => commands::onlist::run(&args),
        Commands::Overlap(args) => commands::overlap::run(&args),
        Commands::Primer(args) => commands::primer::run(&args),
        Commands::Quality(args) => commands::quality::run(&args),
        Commands::Composition(args) => commands::composition::run(&args),
        Commands::Random(args) => commands::random::run(&args),
        Commands::Report(args) => commands::report::run(&args),
        Commands::Version(args) => commands::version::run(&args),
    }
}
