use crate::auth::RemoteAccess;
use crate::report::OutputFormat;
use anyhow::Result;
use clap::Args;
use serde::Serialize;
use std::io::{Read, Write};
use std::path::PathBuf;

#[derive(Debug, Args)]
pub struct VersionArgs {
    #[arg(short = 'o', long, help = "Path to output file", value_name = "OUT")]
    pub output: Option<PathBuf>,

    #[arg(
        short = 's',
        long = "spec",
        visible_alias = "yaml",
        help = "Path or URL to seqspec YAML file",
        value_name = "SPEC",
        required = true
    )]
    pub spec: String,

    #[arg(long, help = "Output format", value_enum, default_value_t = OutputFormat::Text)]
    pub format: OutputFormat,

    #[arg(
        long,
        env = "SEQCHECK_AUTH_PROFILE",
        help = "Auth profile name for remote resources declared in the seqspec",
        value_name = "PROFILE"
    )]
    pub auth_profile: Option<String>,
}

#[derive(Debug, Clone, Serialize)]
struct VersionReport {
    seqcheck_version: String,
    seqspec_file_version: Option<String>,
    assay_id: String,
}

pub fn run(args: &VersionArgs) -> Result<()> {
    let remote_access = RemoteAccess::load(args.auth_profile.as_deref())?;
    let bytes = if seqspec::utils::is_remote_source(&args.spec) {
        remote_access.with_reader(&args.spec, |mut reader| {
            let mut data = Vec::new();
            reader.read_to_end(&mut data)?;
            Ok(data)
        })?
    } else {
        std::fs::read(&args.spec)?
    };
    let spec = seqspec::utils::spec_header(&bytes)?;
    let report = VersionReport {
        seqcheck_version: env!("CARGO_PKG_VERSION").to_string(),
        seqspec_file_version: spec.seqspec_version.clone(),
        assay_id: spec.assay_id,
    };

    let payload = match args.format {
        OutputFormat::Text => format!(
            "seqcheck version: {}\nseqspec file version: {}\nassay_id: {}",
            report.seqcheck_version,
            report
                .seqspec_file_version
                .clone()
                .unwrap_or_else(|| "unknown".to_string()),
            report.assay_id,
        ),
        OutputFormat::Json => serde_json::to_string_pretty(&report)?,
    };

    let mut output = crate::record_output::RecordOutput::new(args.output.as_deref())?;
    output.writer.write_all(payload.as_bytes())?;
    if !payload.ends_with('\n') {
        output.writer.write_all(b"\n")?;
    }
    output.finish()
}
