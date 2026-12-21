use crate::auth::RemoteAccess;
use crate::sequence::is_concrete_dna;
use anyhow::{anyhow, bail, Context, Result};
use seqspec::assay::Assay;
use seqspec::file::File;
use seqspec::models::region_type::RegionTypeValue;
use seqspec::onlist::Onlist;
use seqspec::read::Read;
use seqspec::region::{Region, RegionCoordinate};
use serde::Serialize;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::Read as IoRead;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

#[derive(Debug, Clone, Serialize)]
pub struct ExpectedRegion {
    pub region_id: String,
    pub name: String,
    pub region_type: RegionTypeValue,
    pub sequence_type: String,
    pub start: usize,
    pub stop: usize,
    pub expected_sequence: String,
}

#[derive(Debug, Clone)]
pub struct LoadedInputs {
    pub spec_source: String,
    pub spec: Assay,
    pub input_check: InputCheck,
    pub inputs: Vec<ResolvedInput>,
    pub remote_access: RemoteAccess,
}

#[derive(Debug, Clone, Serialize, PartialEq, Eq)]
pub struct ExpectedFile {
    pub read_id: String,
    pub file_id: String,
    pub filename: String,
    pub url_basename: String,
}

#[derive(Debug, Clone, Serialize, PartialEq, Eq)]
pub struct MatchedInput {
    pub input_path: String,
    pub read_id: String,
    pub file_id: String,
    pub matched_by: String,
}

#[derive(Debug, Clone, Serialize, PartialEq, Eq)]
pub struct InputCheck {
    pub sampling: Vec<crate::sampling::SamplingSummary>,
    pub expected_files: Vec<ExpectedFile>,
    pub supplied_inputs: Vec<String>,
    pub matched_inputs: Vec<MatchedInput>,
    pub missing_expected_files: Vec<ExpectedFile>,
    pub indeterminate_regions: BTreeMap<String, Vec<IndeterminateRegion>>,
}

pub use seqspec::utils::IndeterminateRegion;

#[derive(Debug, Clone)]
pub struct ResolvedInput {
    resources: Arc<Mutex<OnlistCache>>,
    pub(crate) remote_url: Option<String>,
    pub sample: Option<std::sync::Arc<crate::sampling::ReadSample>>,
    pub input_source: String,
    pub input_path: PathBuf,
    pub read: Read,
    pub matched_file: Option<File>,
    pub matched_by: String,
    pub coordinates: Vec<RegionCoordinate>,
    pub indeterminate_regions: Vec<IndeterminateRegion>,
    pub primer_region: Region,
    pub spec_base: Option<PathBuf>,
    pub remote_access: RemoteAccess,
}

#[derive(Debug, Clone)]
pub struct LoadedOnlist {
    pub source: String,
    pub entries: Arc<HashSet<String>>,
}

#[derive(Debug, Clone)]
pub(crate) struct OnlistProjection {
    pub source_entry_count: usize,
    pub loaded_onlist: LoadedOnlist,
    // Only slices shared by multiple distinct full entries need a count.
    pub collisions: Arc<HashMap<String, usize>>,
}

// One validated spec and modality per run. Different regions can select different
// columns of the same file. Read orientation and truncation affect only projection.
#[derive(Debug, Default)]
struct OnlistCache {
    original: BTreeMap<String, LoadedOnlist>,
    projected: BTreeMap<(String, i64, i64, bool), OnlistProjection>,
}

#[derive(Debug, Clone)]
struct Candidate {
    rank: usize,
    read: Read,
    matched_file: Option<File>,
    matched_by: &'static str,
}

impl ResolvedInput {
    pub(crate) fn onlist(&self, region: &Region) -> Result<LoadedOnlist> {
        let mut resources = self
            .resources
            .lock()
            .map_err(|_| anyhow!("onlist cache unavailable"))?;
        if let Some(list) = resources.original.get(&region.region_id) {
            return Ok(list.clone());
        }
        let list = load_onlist(self.spec_base.as_deref(), region, &self.remote_access)?;
        resources
            .original
            .insert(region.region_id.clone(), list.clone());
        Ok(list)
    }

    pub(crate) fn projected_onlist(
        &self,
        region: &RegionCoordinate,
    ) -> Result<(usize, LoadedOnlist)> {
        let projection = self.onlist_projection(region)?;
        Ok((projection.source_entry_count, projection.loaded_onlist))
    }

    pub(crate) fn onlist_projection(&self, region: &RegionCoordinate) -> Result<OnlistProjection> {
        let list = self.onlist(&region.region)?;
        let negative = self.read.strand == "neg";
        let key = (
            region.region.region_id.clone(),
            region.region_offset,
            region.stop - region.start,
            negative,
        );
        let mut resources = self
            .resources
            .lock()
            .map_err(|_| anyhow!("onlist cache unavailable"))?;
        let projected = resources
            .projected
            .entry(key)
            .or_insert_with(|| crate::measure::onlist_projection(list, region, negative));
        Ok(projected.clone())
    }

    pub fn file_id(&self) -> String {
        self.matched_file
            .as_ref()
            .map(|file| file.file_id.clone())
            .unwrap_or_else(|| self.read.read_id.clone())
    }

    pub fn expected_regions(&self) -> Vec<ExpectedRegion> {
        self.coordinates
            .iter()
            .map(|region| ExpectedRegion {
                region_id: region.region.region_id.clone(),
                name: region.region.name.clone(),
                region_type: region.region.region_type.clone(),
                sequence_type: region.region.sequence_type.clone(),
                start: usize::try_from(region.start).unwrap_or_default(),
                stop: usize::try_from(region.stop).unwrap_or_default(),
                expected_sequence: region.region.sequence.clone(),
            })
            .collect()
    }

    pub fn expected_stop(&self) -> usize {
        self.coordinates
            .iter()
            .map(|region| usize::try_from(region.stop).unwrap_or_default())
            .max()
            .unwrap_or_default()
    }

    pub fn match_key(&self) -> (String, Option<String>) {
        (
            self.read.read_id.clone(),
            self.matched_file.as_ref().map(|file| file.file_id.clone()),
        )
    }
}

pub fn load_spec(spec_source: &str, remote_access: &RemoteAccess) -> Result<Assay> {
    let raw_spec = load_spec_raw(spec_source, remote_access)?;
    let allow_legacy_metadata =
        !matches!(raw_spec.seqspec_version.as_deref(), Some("0.5.0" | "0.6.0"));
    let spec = normalize_spec_version(raw_spec)?;
    validate_spec_for_seqcheck(&spec, allow_legacy_metadata)?;
    Ok(spec)
}

pub fn load_spec_raw(spec_source: &str, remote_access: &RemoteAccess) -> Result<Assay> {
    let spec = if seqspec::utils::is_remote_source(spec_source) {
        remote_access.with_reader(spec_source, |mut reader| {
            let mut data = Vec::new();
            reader.read_to_end(&mut data)?;
            seqspec::utils::load_spec_bytes(&data)
        })?
    } else {
        let spec_path = Path::new(spec_source);
        if !spec_path.exists() {
            bail!("spec file does not exist: {}", spec_source);
        }
        seqspec::utils::load_spec_path(spec_path)?
    };
    Ok(spec)
}

fn normalize_spec_version(spec: Assay) -> Result<Assay> {
    let version = spec
        .seqspec_version
        .clone()
        .unwrap_or_else(|| "0.0.0".to_string());

    let normalized = match version.as_str() {
        "0.0.0" | "0.1.0" | "0.1.1" | "0.2.0" | "0.3.0" | "0.4.0" => {
            seqspec::seqspec_upgrade::seqspec_upgrade(spec, &version)
        }
        "0.5.0" | "0.6.0" => spec,
        _ => bail!(
            "unsupported seqspec_version '{}'; seqcheck supports seqspec versions through 0.6.0",
            version
        ),
    };
    Ok(normalized)
}

fn validate_spec_for_seqcheck(spec: &Assay, allow_legacy_metadata: bool) -> Result<()> {
    const LEGACY_METADATA_FIELDS: &[&str] = &[
        "date",
        "library_kit",
        "library_protocol",
        "md5",
        "sequence_kit",
        "sequence_protocol",
    ];

    let errors = seqspec::seqspec_check::seqspec_check_without_external(spec)
        .into_iter()
        .filter(|diagnostic| {
            !(allow_legacy_metadata
                && diagnostic.error_type == "check_schema"
                && LEGACY_METADATA_FIELDS.contains(&diagnostic.error_object.as_str()))
        })
        .filter(|diagnostic| diagnostic.severity == "error")
        .collect::<Vec<_>>();
    if errors.is_empty() {
        return Ok(());
    }

    let details = errors
        .iter()
        .map(|diagnostic| format!("{}: {}", diagnostic.error_type, diagnostic.error_message))
        .collect::<Vec<_>>()
        .join("; ");
    bail!("seqspec schema or structural validation failed: {details}")
}

pub fn load_resolved_inputs(
    spec_source: &str,
    modality: &str,
    fastqs: &[String],
    _n_reads: usize,
    auth_profile: Option<&str>,
) -> Result<LoadedInputs> {
    let remote_access = RemoteAccess::load(auth_profile)?;
    let spec = load_spec(spec_source, &remote_access)?;
    let spec_base = seqspec::utils::spec_base_from_source(spec_source);
    let expected_files = expected_files_for_modality(&spec, modality)?;
    let resources = Arc::new(Mutex::new(OnlistCache::default()));

    let inputs = fastqs
        .iter()
        .map(|fastq| {
            resolve_input(
                &spec,
                modality,
                spec_base.as_deref(),
                fastq,
                &remote_access,
                resources.clone(),
            )
        })
        .collect::<Result<Vec<_>>>()?;

    ensure_unique_matches(&inputs)?;

    let input_check = build_input_check(expected_files, fastqs, &inputs);

    Ok(LoadedInputs {
        spec_source: if seqspec::utils::is_remote_source(spec_source) {
            crate::auth::source_label(spec_source)
        } else {
            std::env::current_dir()?
                .join(spec_source)
                .display()
                .to_string()
        },
        spec,
        input_check,
        inputs,
        remote_access,
    })
}

pub fn filter_regions_by_id(
    input: &ResolvedInput,
    region_id: &str,
) -> Result<Vec<RegionCoordinate>> {
    if input
        .indeterminate_regions
        .iter()
        .any(|region| region.region_id == region_id)
    {
        bail!(
            "region '{}' has indeterminate coordinates on read '{}'; variable-length regions prevent exact extraction",
            region_id, input.read.read_id
        );
    }
    let filtered: Vec<RegionCoordinate> = input
        .coordinates
        .iter()
        .filter(|region| region.region.region_id == region_id)
        .cloned()
        .collect();

    if filtered.is_empty() {
        bail!(
            "region '{}' is not present on read '{}' for {}",
            region_id,
            input.read.read_id,
            input.input_source
        );
    }

    Ok(filtered)
}

pub fn filter_regions_by_sequence_type(
    input: &ResolvedInput,
    sequence_type: &str,
) -> Vec<RegionCoordinate> {
    input
        .coordinates
        .iter()
        .filter(|region| region.region.sequence_type == sequence_type)
        .cloned()
        .collect()
}

pub fn load_onlist(
    spec_base: Option<&Path>,
    region: &Region,
    remote_access: &RemoteAccess,
) -> Result<LoadedOnlist> {
    let onlist = region
        .onlist
        .as_ref()
        .with_context(|| format!("region '{}' has no onlist", region.region_id))?;
    let source = onlist_source(spec_base, onlist)?;
    let label = crate::auth::source_label(&source);

    let entries = match onlist.urltype.as_str() {
        "local" => read_onlist_entries(std::fs::File::open(&source)?, region)
            .with_context(|| format!("failed to read onlist '{}'", source))?,
        "http" | "https" | "ftp" => read_remote_onlist_entries(remote_access, region, &source)
            .with_context(|| format!("failed to stream remote onlist '{}'", label))?,
        other => bail!(
            "unsupported onlist urltype '{}' for region '{}'",
            other,
            region.region_id
        ),
    };
    if entries.is_empty() {
        bail!("onlist '{}' contains no sequence entries", label);
    }

    Ok(LoadedOnlist {
        source: label,
        entries: Arc::new(entries),
    })
}

fn resolve_input(
    spec: &Assay,
    modality: &str,
    spec_base: Option<&Path>,
    input_source: &str,
    remote_access: &RemoteAccess,
    resources: Arc<Mutex<OnlistCache>>,
) -> Result<ResolvedInput> {
    let input_path = if seqspec::utils::is_remote_source(input_source) {
        PathBuf::from(input_source_basename(input_source)?)
    } else {
        let path = PathBuf::from(input_source);
        if !path.exists() {
            bail!("FASTQ does not exist: {}", path.display());
        }
        path
    };

    let basename = input_source_basename(input_source)?;
    let candidate = resolve_candidate(spec, modality, &basename)?;
    let primer_region = resolve_primer_region(spec, modality, &candidate.read)?;
    let (_, regions) =
        seqspec::utils::map_read_id_to_regions(spec, modality, &candidate.read.read_id)
            .map_err(|err| anyhow!("failed to map read '{}': {}", candidate.read.read_id, err))?;
    let (coordinates, indeterminate_regions) =
        seqspec::utils::project_read_regions(&candidate.read, regions)
            .map_err(anyhow::Error::msg)?;

    Ok(ResolvedInput {
        resources,
        sample: None,
        input_source: crate::auth::source_label(input_source),
        remote_url: seqspec::utils::is_remote_source(input_source)
            .then(|| input_source.to_string()),
        input_path,
        read: candidate.read,
        matched_file: candidate.matched_file,
        matched_by: candidate.matched_by.to_string(),
        coordinates,
        indeterminate_regions,
        primer_region,
        spec_base: spec_base.map(Path::to_path_buf),
        remote_access: remote_access.clone(),
    })
}

pub(crate) fn input_source_basename(input_source: &str) -> Result<String> {
    if seqspec::utils::is_remote_source(input_source) {
        let trimmed = input_source
            .split(['?', '#'])
            .next()
            .unwrap_or(input_source);
        let basename = trimmed.rsplit('/').next().unwrap_or_default().to_string();
        if basename.is_empty() {
            bail!(
                "remote FASTQ URL has no basename: {}",
                crate::auth::source_label(input_source)
            );
        }
        Ok(basename)
    } else {
        Path::new(input_source)
            .file_name()
            .and_then(|name| name.to_str())
            .map(|name| name.to_string())
            .ok_or_else(|| anyhow!("invalid FASTQ path: {}", input_source))
    }
}

fn resolve_candidate(spec: &Assay, modality: &str, basename: &str) -> Result<Candidate> {
    let reads = spec.get_seqspec(modality);
    if reads.is_empty() {
        bail!("modality '{}' is not present in the seqspec", modality);
    }

    let mut candidates = Vec::new();

    for read in reads {
        for file in &read.files {
            if file.file_id == basename {
                candidates.push(Candidate {
                    rank: 0,
                    read: read.clone(),
                    matched_file: Some(file.clone()),
                    matched_by: "file_id",
                });
            }
            if file.filename == basename {
                candidates.push(Candidate {
                    rank: 1,
                    read: read.clone(),
                    matched_file: Some(file.clone()),
                    matched_by: "filename",
                });
            }
            let url_basename = input_source_basename(&file.url).unwrap_or_default();
            if !url_basename.is_empty() && url_basename == basename {
                candidates.push(Candidate {
                    rank: 2,
                    read: read.clone(),
                    matched_file: Some(file.clone()),
                    matched_by: "url_basename",
                });
            }
        }

        if read.read_id == basename {
            candidates.push(Candidate {
                rank: 3,
                read: read.clone(),
                matched_file: None,
                matched_by: "read_id",
            });
        }
    }

    let normalized_basename = normalize_fastq_name(basename);
    for read in spec.get_seqspec(modality) {
        for file in &read.files {
            let url_basename = input_source_basename(&file.url).unwrap_or_default();
            if [
                file.file_id.as_str(),
                file.filename.as_str(),
                url_basename.as_str(),
            ]
            .iter()
            .any(|value| normalize_fastq_name(value) == normalized_basename)
            {
                candidates.push(Candidate {
                    rank: 4,
                    read: read.clone(),
                    matched_file: Some(file.clone()),
                    matched_by: "normalized_fastq_name",
                });
            }
        }
        if normalize_fastq_name(&read.read_id) == normalized_basename {
            candidates.push(Candidate {
                rank: 5,
                read: read.clone(),
                matched_file: None,
                matched_by: "normalized_read_id",
            });
        }
    }

    candidates.sort_by(|left, right| {
        left.rank
            .cmp(&right.rank)
            .then_with(|| left.read.read_id.cmp(&right.read.read_id))
    });

    let Some(best) = candidates.first().cloned() else {
        bail!(
            "could not match '{}' to any read in modality '{}'; tried exact and normalized file_id, filename, url basename, and read_id",
            basename,
            modality
        );
    };

    if let Some(conflict) = candidates.iter().skip(1).find(|candidate| {
        candidate.rank == best.rank
            && (candidate.read.read_id != best.read.read_id
                || candidate.matched_file.as_ref().map(|file| &file.file_id)
                    != best.matched_file.as_ref().map(|file| &file.file_id))
    }) {
        bail!(
            "FASTQ '{}' matched multiple read/file mappings at the same priority: '{}'/{} and '{}'/{}",
            basename,
            best.read.read_id,
            best.matched_file.as_ref().map(|file| file.file_id.as_str()).unwrap_or("<read>"),
            conflict.read.read_id,
            conflict.matched_file.as_ref().map(|file| file.file_id.as_str()).unwrap_or("<read>")
        );
    }

    Ok(best)
}

fn normalize_fastq_name(value: &str) -> &str {
    let lowered = value.to_ascii_lowercase();
    let without_compression_len = if lowered.ends_with(".gz") {
        value.len() - ".gz".len()
    } else {
        value.len()
    };
    let lowered = &lowered[..without_compression_len];
    let suffix_len = if lowered.ends_with(".fastq") {
        ".fastq".len()
    } else if lowered.ends_with(".fq") {
        ".fq".len()
    } else {
        0
    };
    &value[..without_compression_len - suffix_len]
}

fn onlist_source(spec_base: Option<&Path>, onlist: &Onlist) -> Result<String> {
    if onlist.urltype == "local" {
        let relative = PathBuf::from(
            seqspec::utils::local_onlist_locator(onlist).map_err(|err| anyhow!(err))?,
        );
        let resolved = if relative.is_absolute() {
            relative
        } else if let Some(base) = spec_base {
            base.join(relative)
        } else {
            bail!(
                "cannot resolve local onlist '{}' without a local seqspec source",
                onlist.filename
            );
        };
        Ok(resolved.to_string_lossy().to_string())
    } else {
        Ok(onlist.url.clone())
    }
}

fn expected_files_for_modality(spec: &Assay, modality: &str) -> Result<Vec<ExpectedFile>> {
    let reads = spec.get_seqspec(modality);
    if reads.is_empty() {
        bail!("modality '{}' is not present in the seqspec", modality);
    }

    Ok(reads
        .into_iter()
        .flat_map(|read| {
            read.files.into_iter().map(move |file| ExpectedFile {
                read_id: read.read_id.clone(),
                file_id: file.file_id,
                filename: file.filename.clone(),
                url_basename: input_source_basename(&file.url).unwrap_or_default(),
            })
        })
        .collect())
}

fn build_input_check(
    expected_files: Vec<ExpectedFile>,
    fastqs: &[String],
    inputs: &[ResolvedInput],
) -> InputCheck {
    let matched_inputs = inputs
        .iter()
        .map(|input| MatchedInput {
            input_path: input.input_source.clone(),
            read_id: input.read.read_id.clone(),
            file_id: input.file_id(),
            matched_by: input.matched_by.clone(),
        })
        .collect::<Vec<_>>();

    let matched_keys = inputs
        .iter()
        .filter_map(|input| {
            input
                .matched_file
                .as_ref()
                .map(|file| (input.read.read_id.clone(), file.file_id.clone()))
        })
        .collect::<HashSet<_>>();

    let missing_expected_files = expected_files
        .iter()
        .filter(|expected| {
            !matched_keys.contains(&(expected.read_id.clone(), expected.file_id.clone()))
        })
        .cloned()
        .collect();

    InputCheck {
        sampling: Vec::new(),
        expected_files,
        supplied_inputs: fastqs
            .iter()
            .map(|f| crate::auth::source_label(f))
            .collect(),
        matched_inputs,
        missing_expected_files,
        indeterminate_regions: inputs
            .iter()
            .filter(|input| !input.indeterminate_regions.is_empty())
            .map(|input| {
                (
                    input.read.read_id.clone(),
                    input.indeterminate_regions.clone(),
                )
            })
            .collect(),
    }
}

fn ensure_unique_matches(inputs: &[ResolvedInput]) -> Result<()> {
    let mut seen = BTreeMap::<(String, Option<String>), String>::new();

    for input in inputs {
        let key = input.match_key();
        if let Some(previous_path) = seen.insert(key.clone(), input.input_source.clone()) {
            let file_label = key
                .1
                .as_deref()
                .map(|file_id| format!("file '{}'", file_id))
                .unwrap_or_else(|| "read-only match".to_string());
            bail!(
                "FASTQ '{}' and '{}' both resolved to read '{}' ({})",
                previous_path,
                input.input_source,
                key.0,
                file_label
            );
        }
    }

    Ok(())
}

fn resolve_primer_region(spec: &Assay, modality: &str, read: &Read) -> Result<Region> {
    let libspec = spec
        .get_libspec(modality)
        .ok_or_else(|| anyhow!("modality '{}' is not present in the library_spec", modality))?;

    libspec
        .get_region_by_id(&read.primer_id)
        .into_iter()
        .next()
        .ok_or_else(|| {
            anyhow!(
                "read '{}' primer_id '{}' does not resolve to a region in modality '{}'",
                read.read_id,
                read.primer_id,
                modality
            )
        })
}

fn normalize_onlist_text(region: &Region, text: &str) -> Result<HashSet<String>> {
    if let Some(entries) = try_parse_delimited_onlist(region, text)? {
        return Ok(entries);
    }
    let mut entries = HashSet::new();
    for value in text
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
    {
        if !field_matches_region(value, region) {
            bail!(
                "invalid onlist sequence '{}' for region '{}': expected A/C/G/T and length {}..={}",
                value,
                region.region_id,
                region.min_len,
                region.max_len
            );
        }
        entries.insert(value.to_ascii_uppercase());
    }
    Ok(entries)
}

fn try_parse_delimited_onlist(region: &Region, text: &str) -> Result<Option<HashSet<String>>> {
    let candidate_lines = text
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .collect::<Vec<_>>();
    if candidate_lines.is_empty() {
        return Ok(None);
    }

    let mut best_delimiter = None;
    let mut best_column_rows = 0usize;
    let mut best_width = 0usize;
    for delimiter in [',', '\t'] {
        let rows_with_columns = candidate_lines
            .iter()
            .filter(|line| line.contains(delimiter))
            .count();
        let width = candidate_lines
            .iter()
            .map(|line| line.split(delimiter).count())
            .max()
            .unwrap_or_default();
        if rows_with_columns > best_column_rows
            || (rows_with_columns == best_column_rows && width > best_width)
        {
            best_delimiter = Some(delimiter);
            best_column_rows = rows_with_columns;
            best_width = width;
        }
    }

    let Some(delimiter) = best_delimiter else {
        return Ok(None);
    };
    if best_column_rows == 0 || best_width < 2 {
        return Ok(None);
    }

    for line in &candidate_lines {
        for field in line.split(delimiter).map(str::trim) {
            if field.contains('"')
                && !(field.starts_with('"')
                    && field.ends_with('"')
                    && field.bytes().filter(|b| *b == b'"').count() == 2)
            {
                bail!("quoted delimiters and escaped quotes are not supported in onlist tables; provide a plain sequence column");
            }
        }
    }
    let rows = candidate_lines
        .iter()
        .map(|line| {
            line.split(delimiter)
                .map(normalize_cell)
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let has_header = detect_header(region, &rows);
    let header = has_header.then(|| rows[0].clone());
    let data_rows = if has_header { &rows[1..] } else { &rows[..] };
    if data_rows.is_empty() {
        bail!(
            "onlist table for region '{}' has no data rows",
            region.region_id
        );
    }

    let mut column_match_counts = vec![0usize; best_width];
    for row in data_rows {
        for (idx, value) in row.iter().enumerate() {
            if field_matches_region(value, region) {
                column_match_counts[idx] += 1;
            }
        }
    }

    let candidate_columns = column_match_counts
        .iter()
        .enumerate()
        .filter_map(|(idx, count)| if *count > 0 { Some(idx) } else { None })
        .collect::<Vec<_>>();
    if candidate_columns.is_empty() {
        bail!(
            "onlist table for region '{}' has no valid sequence column",
            region.region_id
        );
    }

    let selected_columns = select_onlist_columns(region, header.as_deref(), &column_match_counts);
    let selected_columns = if selected_columns.is_empty() {
        candidate_columns
    } else {
        selected_columns
    };
    if selected_columns.len() != 1 {
        bail!(
            "onlist for region '{}' has multiple candidate sequence columns; provide a resource with one unambiguous sequence column",
            region.region_id
        );
    }

    let mut entries = HashSet::new();
    for (row_number, row) in data_rows.iter().enumerate() {
        for idx in &selected_columns {
            let value = row.get(*idx).map(String::as_str).unwrap_or("");
            if !field_matches_region(value, region) {
                bail!("invalid onlist sequence '{}' for region '{}' in data row {}: expected A/C/G/T and length {}..={}", value, region.region_id, row_number + 1, region.min_len, region.max_len);
            }
            entries.insert(value.to_ascii_uppercase());
        }
    }

    if entries.is_empty() {
        return Ok(None);
    }

    Ok(Some(entries))
}

fn normalize_cell(value: &str) -> String {
    value.trim().trim_matches('"').to_string()
}

fn field_matches_region(value: &str, region: &Region) -> bool {
    if !is_concrete_dna(value) {
        return false;
    }
    let len = value.len();
    let min_len = usize::try_from(region.min_len).unwrap_or_default();
    let max_len = usize::try_from(region.max_len).unwrap_or_default();
    len >= min_len && len <= max_len
}

fn detect_header(region: &Region, rows: &[Vec<String>]) -> bool {
    if rows
        .first()
        .is_some_and(|row| row.iter().any(|value| is_concrete_dna(value)))
    {
        return false;
    }
    if rows.len() < 2 {
        return false;
    }
    let first_matches = rows[0]
        .iter()
        .filter(|value| field_matches_region(value, region))
        .count();
    let recognizable_header = rows[0].iter().any(|value| {
        region_header_score(region, value) > 0
            || matches!(
                value.to_ascii_lowercase().as_str(),
                "id" | "name" | "sequence" | "index"
            )
    });
    let subsequent_matches = rows[1..]
        .iter()
        .take(5)
        .map(|row| {
            row.iter()
                .filter(|value| field_matches_region(value, region))
                .count()
        })
        .sum::<usize>();

    first_matches == 0 && recognizable_header && subsequent_matches > 0
}

fn select_onlist_columns(
    region: &Region,
    header: Option<&[String]>,
    column_match_counts: &[usize],
) -> Vec<usize> {
    let candidate_columns = column_match_counts
        .iter()
        .enumerate()
        .filter_map(|(idx, count)| if *count > 0 { Some(idx) } else { None })
        .collect::<Vec<_>>();
    if candidate_columns.is_empty() {
        return Vec::new();
    }

    if let Some(header) = header {
        let mut best_score = i32::MIN;
        let mut best_columns = Vec::new();
        for (idx, name) in header.iter().enumerate() {
            let score = region_header_score(region, name);
            if score > best_score {
                best_score = score;
                best_columns.clear();
                best_columns.push(idx);
            } else if score == best_score {
                best_columns.push(idx);
            }
        }
        if best_score > 0 {
            return best_columns;
        }
    }

    candidate_columns
}

fn region_header_score(region: &Region, header: &str) -> i32 {
    let header = header.to_ascii_lowercase();
    let mut score = 0;

    if region.region_type.is_index5() {
        if header.contains("i5") || header.contains("index5") || header.contains("index 5") {
            score += 8;
        }
        if header.contains("index2") {
            score += 6;
        }
        if header.contains("i7") {
            score -= 8;
        }
    }
    if region.region_type.is_index7() {
        if header.contains("i7") || header.contains("index7") || header.contains("index 7") {
            score += 8;
        }
        if header.contains("index(") {
            score += 2;
        }
        if header.contains("i5") || header.contains("index2") {
            score -= 8;
        }
    }
    if region.region_type.is_cell_or_nucleus_barcode() {
        if header.contains("barcode") {
            score += 8;
        }
        if header.contains("cell") || header.contains("cb") {
            score += 4;
        }
    }
    if region.region_type.is_molecule_barcode() && header.contains("umi") {
        score += 8;
    }
    if region.region_type.has_term("RGN:measure:guide")
        && (header.contains("spacer")
            || header.contains("guide")
            || header.contains("grna")
            || header.contains("sgrna"))
    {
        score += 8;
    }

    for token in tokenize_region_metadata(region) {
        if token.len() > 1 && header.contains(&token) {
            score += 2;
        }
    }

    score
}

fn tokenize_region_metadata(region: &Region) -> Vec<String> {
    format!(
        "{} {} {}",
        region.region_id, region.name, region.region_type
    )
    .split(|c: char| !c.is_ascii_alphanumeric())
    .filter(|token| !token.is_empty())
    .map(|token| token.to_ascii_lowercase())
    .collect()
}

fn read_remote_onlist_entries(
    remote_access: &RemoteAccess,
    region: &Region,
    url: &str,
) -> Result<HashSet<String>> {
    remote_access.with_reader(url, |reader| read_onlist_entries(reader, region))
}

fn read_onlist_entries(reader: impl IoRead, region: &Region) -> Result<HashSet<String>> {
    let mut text = String::new();
    crate::input::decompress(reader)?.read_to_string(&mut text)?;
    normalize_onlist_text(region, &text)
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use seqspec::assay::Assay;
    use seqspec::file::File;
    use seqspec::onlist::Onlist;
    use seqspec::read::Read;
    use seqspec::region::Region;
    use std::io::{Read as IoReadTrait, Write};
    use std::net::TcpListener;
    use std::thread;

    fn sample_file(file_id: &str, filename: &str, url: &str) -> File {
        File::new(
            file_id.to_string(),
            filename.to_string(),
            "fastq".to_string(),
            0,
            url.to_string(),
            "local".to_string(),
            String::new(),
        )
    }

    fn sample_assay() -> Assay {
        let read = Read::new(
            "rna_R1".to_string(),
            "RNA Read 1".to_string(),
            "rna".to_string(),
            "primer".to_string(),
            6,
            6,
            "pos".to_string(),
            vec![sample_file(
                "R1.fastq.gz",
                "R1.fastq.gz",
                "fastqs/R1.fastq.gz",
            )],
        );
        let library = Region::new(
            "rna".to_string(),
            "rna".to_string(),
            "RNA".to_string(),
            "joined".to_string(),
            "AAAANNNNTT".to_string(),
            10,
            10,
            None,
            vec![
                Region::new(
                    "primer".to_string(),
                    "truseq_read1".to_string(),
                    "Primer".to_string(),
                    "fixed".to_string(),
                    "AAAA".to_string(),
                    4,
                    4,
                    None,
                    vec![],
                ),
                Region::new(
                    "barcode".to_string(),
                    "barcode".to_string(),
                    "Barcode".to_string(),
                    "onlist".to_string(),
                    "NNNN".to_string(),
                    4,
                    4,
                    Some(Onlist::new(
                        "barcodes.txt".to_string(),
                        "barcodes.txt".to_string(),
                        "txt".to_string(),
                        0,
                        "barcodes.txt".to_string(),
                        "local".to_string(),
                        String::new(),
                    )),
                    vec![],
                ),
                Region::new(
                    "tail".to_string(),
                    "linker".to_string(),
                    "Tail".to_string(),
                    "fixed".to_string(),
                    "TT".to_string(),
                    2,
                    2,
                    None,
                    vec![],
                ),
            ],
        );

        Assay::new(
            "test".to_string(),
            "test".to_string(),
            String::new(),
            "2026-03-19".to_string(),
            String::new(),
            vec!["rna".to_string()],
            String::new(),
            vec![read],
            vec![library],
            None,
            None,
            None,
            None,
            Some("0.4.0".to_string()),
        )
    }

    fn primer_region(assay: &Assay, region_id: &str) -> Region {
        assay
            .get_libspec("rna")
            .unwrap()
            .get_region_by_id(region_id)
            .into_iter()
            .next()
            .unwrap()
    }

    #[test]
    fn test_resolve_candidate_matches_by_file_id() {
        let candidate = resolve_candidate(&sample_assay(), "rna", "R1.fastq.gz").unwrap();
        assert_eq!(candidate.read.read_id, "rna_R1");
        assert_eq!(candidate.matched_by, "file_id");
    }

    #[test]
    fn test_same_read_file_ambiguity_is_not_resolved_by_order() {
        let mut spec = sample_assay();
        spec.sequence_spec[0].files = vec![
            sample_file("lane1", "shared.fastq", "one.fastq"),
            sample_file("lane2", "shared.fastq", "two.fastq"),
        ];
        assert!(resolve_candidate(&spec, "rna", "shared.fastq").is_err());
        spec.sequence_spec[0].files.reverse();
        assert!(resolve_candidate(&spec, "rna", "shared.fastq").is_err());
    }

    #[test]
    fn test_resolve_candidate_matches_by_read_id() {
        let candidate = resolve_candidate(&sample_assay(), "rna", "rna_R1").unwrap();
        assert_eq!(candidate.read.read_id, "rna_R1");
        assert_eq!(candidate.matched_by, "read_id");
    }

    #[test]
    fn test_resolve_candidate_matches_normalized_fastq_name() {
        let candidate = resolve_candidate(&sample_assay(), "rna", "R1.fastq").unwrap();
        assert_eq!(candidate.read.read_id, "rna_R1");
        assert_eq!(candidate.matched_by, "normalized_fastq_name");
    }

    #[test]
    fn onlists_share_source_but_not_incompatible_projections() {
        let _guard = crate::auth::test_env_lock()
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let loaded = load_resolved_inputs(
            "tests/fixtures/synthetic/spec_0_5.yaml",
            "rna",
            &["tests/fixtures/synthetic/fastqs/synthetic_R1.fastq".to_owned()],
            1,
            None,
        )
        .unwrap();
        let input = &loaded.inputs[0];
        let region = filter_regions_by_sequence_type(input, "onlist").remove(0);
        let source = input.onlist(&region.region).unwrap();
        let (_, full) = input.projected_onlist(&region).unwrap();
        assert!(Arc::ptr_eq(&source.entries, &full.entries));
        let mut short = region.clone();
        short.stop = short.start + 2;
        let (_, projected) = input.projected_onlist(&short).unwrap();
        assert!(!Arc::ptr_eq(&projected.entries, &full.entries));
        let mut mate = input.clone();
        let (_, reused) = mate.projected_onlist(&short).unwrap();
        assert!(Arc::ptr_eq(&projected.entries, &reused.entries));
        let mut shifted = short.clone();
        shifted.region_offset = 1;
        let (_, middle) = mate.projected_onlist(&shifted).unwrap();
        assert!(!Arc::ptr_eq(&middle.entries, &projected.entries));
        assert_eq!(
            *middle.entries,
            HashSet::from(["CG".to_owned(), "GC".to_owned()])
        );
        assert_eq!(
            *projected.entries,
            HashSet::from(["AC".to_owned(), "TG".to_owned()])
        );
        mate.read.strand = "neg".into();
        let (_, flipped) = mate.projected_onlist(&short).unwrap();
        assert!(!Arc::ptr_eq(&flipped.entries, &projected.entries));
        assert!(Arc::ptr_eq(
            &mate.onlist(&region.region).unwrap().entries,
            &source.entries
        ));
    }

    #[test]
    fn test_load_onlist_reads_first_column() {
        let root = std::env::temp_dir().join(format!(
            "seqcheck-test-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir_all(&root).unwrap();
        std::fs::write(root.join("barcodes.txt"), "AAAA\t1\nCCCC\t2\n").unwrap();

        let library = sample_assay().get_libspec("rna").unwrap();
        let barcode = library.get_region_by_id("barcode").pop().unwrap();
        let access = RemoteAccess::anonymous();
        let loaded = load_onlist(Some(&root), &barcode, &access).unwrap();

        assert!(loaded.entries.contains("AAAA"));
        assert!(loaded.entries.contains("CCCC"));
        assert_eq!(loaded.entries.len(), 2);

        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn test_onlist_source_prefers_url_when_present_for_local_onlists() {
        let root = PathBuf::from("/tmp/spec-root");
        let onlist = Onlist::new(
            "ol".to_string(),
            "barcodes.txt".to_string(),
            "txt".to_string(),
            0,
            "nested/barcodes.txt".to_string(),
            "local".to_string(),
            String::new(),
        );

        let source = onlist_source(Some(&root), &onlist).unwrap();
        assert_eq!(source, "/tmp/spec-root/nested/barcodes.txt");
    }

    #[test]
    fn test_onlist_source_errors_when_local_url_is_empty() {
        let root = PathBuf::from("/tmp/spec-root");
        let onlist = Onlist::new(
            "ol".to_string(),
            "barcodes.txt".to_string(),
            "txt".to_string(),
            0,
            String::new(),
            "local".to_string(),
            String::new(),
        );

        let error = onlist_source(Some(&root), &onlist).unwrap_err();
        assert_eq!(
            error.to_string(),
            "local onlist 'barcodes.txt' has empty url"
        );
    }

    #[test]
    fn test_onlists_do_not_silently_filter_invalid_rows_or_union_columns() {
        let barcode = primer_region(&sample_assay(), "barcode");
        for text in [
            "ACGTA\n",
            "ACGTA\t1\n",
            "ACGT\nACGTA\n",
            "ACGT\t1\nACGTA\t2\n",
            "ACGT\tTGCA\n",
            "id,barcode\na,ACGT\nb,ACGTA\n",
            "barcode,barcode\nACGTA,ACGT\n",
            "barcode,other\nACGTA,ACGT\n",
            "ACGN\t1\nACGT\t2\n",
            "id,barcode\n\"a,b\",ACGT\n",
        ] {
            assert!(normalize_onlist_text(&barcode, text).is_err(), "{text}");
        }
        assert_eq!(
            normalize_onlist_text(&barcode, "# comment\nacgt\n\nTGCA\n").unwrap(),
            HashSet::from(["ACGT".into(), "TGCA".into()])
        );
    }

    #[test]
    fn test_load_onlist_rejects_empty_resource() {
        let root = std::env::temp_dir().join(format!(
            "seqcheck-empty-onlist-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir_all(&root).unwrap();
        std::fs::write(root.join("empty.txt"), b"").unwrap();
        let region = Region::new(
            "barcode".to_string(),
            "barcode".to_string(),
            "Barcode".to_string(),
            "onlist".to_string(),
            "NNNN".to_string(),
            4,
            4,
            Some(Onlist::new(
                "empty.txt".to_string(),
                "empty.txt".to_string(),
                "txt".to_string(),
                0,
                "empty.txt".to_string(),
                "local".to_string(),
                String::new(),
            )),
            vec![],
        );

        let error = load_onlist(Some(&root), &region, &RemoteAccess::anonymous()).unwrap_err();

        assert!(error.to_string().contains("contains no sequence entries"));
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn test_load_spec_upgrades_0_3_0_to_current_version() {
        let mut assay = sample_assay();
        assay.seqspec_version = Some("0.3.0".to_string());

        let root = std::env::temp_dir().join(format!(
            "seqcheck-test-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir_all(&root).unwrap();
        let path = root.join("spec.yaml");
        std::fs::write(&path, assay.to_bytes().unwrap()).unwrap();

        let loaded = load_spec(path.to_str().unwrap(), &RemoteAccess::anonymous()).unwrap();
        assert_eq!(loaded.seqspec_version.as_deref(), Some("0.5.0"));

        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn test_normalize_spec_upgrades_0_4_0_region_types() {
        let loaded = normalize_spec_version(sample_assay()).unwrap();

        assert_eq!(loaded.seqspec_version.as_deref(), Some("0.5.0"));
        assert!(primer_region(&loaded, "barcode")
            .region_type
            .has_term("RGN:partition:cell"));
    }

    #[test]
    fn test_normalize_spec_rejects_unknown_future_version() {
        let mut assay = sample_assay();
        assay.seqspec_version = Some("9.0.0".to_string());

        let error = normalize_spec_version(assay).unwrap_err();

        assert!(error
            .to_string()
            .contains("unsupported seqspec_version '9.0.0'"));
    }

    #[test]
    fn test_validate_spec_rejects_invalid_read_geometry() {
        let mut assay = normalize_spec_version(sample_assay()).unwrap();
        assay.sequence_spec[0].max_len = 100;

        let error = validate_spec_for_seqcheck(&assay, true).unwrap_err();

        assert!(error
            .to_string()
            .contains("check_read_length_against_library"));
    }

    #[test]
    fn test_validate_spec_checks_native_current_schema() {
        let mut assay = load_spec_raw(
            "tests/fixtures/overlap/spec.yaml",
            &RemoteAccess::anonymous(),
        )
        .unwrap();
        assay.sequence_spec[0].strand = "sideways".to_string();

        let error = validate_spec_for_seqcheck(&assay, false).unwrap_err();

        assert!(error.to_string().contains("check_schema"));
        assert!(error.to_string().contains("sideways"));
    }

    #[test]
    fn test_validate_spec_checks_operational_fields_after_legacy_upgrade() {
        let mut assay = normalize_spec_version(sample_assay()).unwrap();
        assay.sequence_spec[0].strand = "sideways".to_string();

        let error = validate_spec_for_seqcheck(&assay, true).unwrap_err();

        assert!(error.to_string().contains("check_schema"));
        assert!(error.to_string().contains("sideways"));
    }

    #[test]
    fn test_normalize_onlist_reader_handles_gzip_stream() {
        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(b"AAAA\t1\nCCCC\t2\n").unwrap();
        let compressed = encoder.finish().unwrap();

        let observed =
            read_onlist_entries(&compressed[..], &primer_region(&sample_assay(), "barcode"))
                .unwrap();

        assert!(observed.contains("AAAA"));
        assert!(observed.contains("CCCC"));
        assert_eq!(observed.len(), 2);
    }

    #[test]
    fn test_url_basenames_ignore_query_and_fragment() {
        for suffix in ["?token=abc", "#download", "?token=abc#download"] {
            assert_eq!(
                input_source_basename(&format!("https://example.org/R1.fastq.gz{suffix}")).unwrap(),
                "R1.fastq.gz"
            );
        }
        let mut spec = sample_assay();
        spec.sequence_spec[0].files[0].file_id = "id".into();
        spec.sequence_spec[0].files[0].filename = "name".into();
        spec.sequence_spec[0].files[0].url = "https://example.org/R1.fastq.gz?token=abc".into();
        assert_eq!(
            resolve_candidate(&spec, "rna", "R1.fastq.gz")
                .unwrap()
                .matched_by,
            "url_basename"
        );
        assert_eq!(
            expected_files_for_modality(&spec, "rna").unwrap()[0].url_basename,
            "R1.fastq.gz"
        );
    }

    #[test]
    fn test_normalize_onlist_text_parses_illumina_dual_index_csv_for_index7() {
        let region = Region::new_with_region_type_value(
            "idx7".to_string(),
            RegionTypeValue::from(vec![
                "RGN:partition:sample".to_string(),
                "RGN:technical:index7".to_string(),
            ]),
            "Index 7".to_string(),
            "onlist".to_string(),
            String::new(),
            10,
            10,
            Some(Onlist::new(
                "ol".to_string(),
                "illumina.csv.gz".to_string(),
                "csv.gz".to_string(),
                0,
                "illumina.csv.gz".to_string(),
                "local".to_string(),
                String::new(),
            )),
            vec![],
        );
        let text = "\
# comment\n\
index_name,index(i7),index2_workflow_a(i5),index2_workflow_b(i5)\n\
SI-A1,CCTGTCAGGG,AGTGTTACCT,AGGTAACACT\n\
SI-A2,GTGGATCAAA,GCCAACCCTG,CAGGGTTGGC\n";

        let observed = normalize_onlist_text(&region, text).unwrap();

        assert!(observed.contains("CCTGTCAGGG"));
        assert!(observed.contains("GTGGATCAAA"));
        assert_eq!(observed.len(), 2);
    }

    #[test]
    fn technical_index_and_nucleus_roles_select_onlist_columns() {
        let table = "id,index(i7),index2_workflow_a(i5)\nrow,ACGT,TGCA\n";
        for (terms, expected) in [
            (vec!["RGN:technical:index7"], "ACGT"),
            (
                vec!["RGN:partition:library", "RGN:technical:index7"],
                "ACGT",
            ),
            (
                vec!["RGN:partition:library", "RGN:technical:index5"],
                "TGCA",
            ),
        ] {
            let region = Region::new_with_region_type_value(
                "x".into(),
                RegionTypeValue::from(terms.into_iter().map(String::from).collect::<Vec<_>>()),
                "x".into(),
                "onlist".into(),
                String::new(),
                4,
                4,
                None,
                vec![],
            );
            let observed = normalize_onlist_text(&region, table).unwrap();
            assert_eq!(observed.len(), 1);
            assert!(observed.contains(expected));
        }
        let region = Region::new_with_region_type_value(
            "x".into(),
            RegionTypeValue::from("RGN:partition:nucleus"),
            "x".into(),
            "onlist".into(),
            String::new(),
            4,
            4,
            None,
            vec![],
        );
        let observed = normalize_onlist_text(&region, "barcode,other\nACGT,TGCA\n").unwrap();
        assert_eq!(observed.len(), 1);
        assert!(observed.contains("ACGT"));
    }

    #[test]
    fn test_region_header_score_uses_ontology_semantics() {
        let cell_barcode = Region::new_with_region_type_value(
            "cell_id".to_string(),
            RegionTypeValue::from(vec!["RGN:partition:cell".to_string()]),
            "Cell identifier".to_string(),
            "onlist".to_string(),
            String::new(),
            16,
            16,
            None,
            vec![],
        );
        let guide = Region::new_with_region_type_value(
            "feature".to_string(),
            RegionTypeValue::from(vec![
                "RGN:measure:guide".to_string(),
                "RGN:classify:perturbation".to_string(),
            ]),
            "Perturbation feature".to_string(),
            "onlist".to_string(),
            String::new(),
            20,
            20,
            None,
            vec![],
        );

        assert!(region_header_score(&cell_barcode, "cell_barcode") >= 8);
        assert!(region_header_score(&guide, "sgRNA spacer") >= 8);
    }

    #[test]
    fn test_onlist_rejects_ambiguous_index5_workflows() {
        let region = Region::new(
            "idx5".to_string(),
            "index5".to_string(),
            "Index 5".to_string(),
            "onlist".to_string(),
            String::new(),
            10,
            10,
            Some(Onlist::new(
                "ol".to_string(),
                "illumina.csv.gz".to_string(),
                "csv.gz".to_string(),
                0,
                "illumina.csv.gz".to_string(),
                "local".to_string(),
                String::new(),
            )),
            vec![],
        );
        let text = "\
# comment\n\
index_name,index(i7),index2_workflow_a(i5),index2_workflow_b(i5)\n\
SI-A1,CCTGTCAGGG,AGTGTTACCT,AGGTAACACT\n\
SI-A2,GTGGATCAAA,GCCAACCCTG,CAGGGTTGGC\n";

        assert!(normalize_onlist_text(&region, text)
            .unwrap_err()
            .to_string()
            .contains("multiple candidate sequence columns"));
    }

    #[test]
    fn test_read_remote_onlist_entries_streams_gzip_over_http() {
        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(b"AAAA\t1\n").unwrap();
        let mut body = encoder.finish().unwrap();
        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(b"CCCC\t2\n").unwrap();
        body.extend(encoder.finish().unwrap());

        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let addr = listener.local_addr().unwrap();
        let server = thread::spawn(move || {
            let (mut stream, _) = listener.accept().unwrap();
            let mut buffer = [0_u8; 4096];
            let _ = stream.read(&mut buffer);
            let response = format!(
                "HTTP/1.1 200 OK\r\nContent-Length: {}\r\nConnection: close\r\n\r\n",
                body.len()
            );
            stream.write_all(response.as_bytes()).unwrap();
            stream.write_all(&body).unwrap();
        });

        let access = RemoteAccess::anonymous();
        let region = Region::new(
            "barcode".to_string(),
            "barcode".to_string(),
            "Barcode".to_string(),
            "onlist".to_string(),
            String::new(),
            4,
            4,
            None,
            vec![],
        );
        let observed = read_remote_onlist_entries(
            &access,
            &region,
            &format!("http://{}/barcodes.txt?download=1", addr),
        )
        .unwrap();

        server.join().unwrap();

        assert!(observed.contains("AAAA"));
        assert!(observed.contains("CCCC"));
        assert_eq!(observed.len(), 2);
    }

    #[test]
    fn test_load_resolved_inputs_accepts_remote_spec_and_fastq() {
        let _guard = crate::auth::test_env_lock()
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        std::env::remove_var("SEQCHECK_AUTH_CONFIG");

        let spec_bytes = sample_assay().to_bytes().unwrap();
        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(b"@r1\nCCCCTT\n+\nFFFFFF\n").unwrap();
        let fastq_bytes = encoder.finish().unwrap();

        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let addr = listener.local_addr().unwrap();
        let server = thread::spawn(move || {
            for _ in 0..2 {
                let (mut stream, _) = listener.accept().unwrap();
                let mut buffer = [0_u8; 4096];
                let bytes_read = stream.read(&mut buffer).unwrap();
                let request = String::from_utf8_lossy(&buffer[..bytes_read]);
                let (path, body) = if request.starts_with("GET /spec.yaml") {
                    ("/spec.yaml", &spec_bytes)
                } else {
                    ("/R1.fastq.gz", &fastq_bytes)
                };
                assert!(request.contains(path));
                let response = format!(
                    "HTTP/1.1 200 OK\r\nContent-Length: {}\r\nConnection: close\r\n\r\n",
                    body.len()
                );
                stream.write_all(response.as_bytes()).unwrap();
                stream.write_all(body).unwrap();
            }
        });

        let spec_url = format!("http://{}/spec.yaml", addr);
        let fastq_url = format!("http://{}/R1.fastq.gz", addr);
        let loaded = load_resolved_inputs(
            &format!("{spec_url}?signature=hidden"),
            "rna",
            &[format!("{fastq_url}?signature=hidden")],
            1,
            None,
        )
        .unwrap();

        assert_eq!(loaded.spec_source, spec_url);
        assert_eq!(loaded.input_check.supplied_inputs, vec![fastq_url.clone()]);
        assert_eq!(loaded.inputs.len(), 1);
        assert_eq!(loaded.inputs[0].input_source, fastq_url);
        assert!(loaded.inputs[0]
            .remote_url
            .as_ref()
            .unwrap()
            .ends_with("?signature=hidden"));
        assert!(!serde_json::to_string(&loaded.input_check)
            .unwrap()
            .contains("hidden"));
        assert!(loaded.inputs[0].spec_base.is_none());
        let sampled = crate::scan::scan_fastq_records(&loaded.inputs[0], 1, |_| Ok(())).unwrap();
        assert_eq!(sampled, 1);

        server.join().unwrap();
    }

    #[test]
    fn test_filter_regions_by_id_finds_expected_region() {
        let assay = sample_assay();
        let spec_base = PathBuf::from(".");
        let (_, regions) = seqspec::utils::map_read_id_to_regions(&assay, "rna", "rna_R1").unwrap();
        let coordinates = seqspec::utils::itx_read(
            seqspec::utils::project_regions_to_coordinates(regions),
            0,
            8,
        );
        let input = ResolvedInput {
            resources: Default::default(),
            remote_url: None,
            sample: None,
            input_source: "R1.fastq.gz".to_string(),
            input_path: PathBuf::from("R1.fastq.gz"),
            read: assay.get_read("rna_R1").unwrap(),
            matched_file: None,
            matched_by: "read_id".to_string(),
            coordinates,
            indeterminate_regions: Vec::new(),
            primer_region: primer_region(&assay, "primer"),
            spec_base: Some(spec_base),
            remote_access: RemoteAccess::anonymous(),
        };

        let barcode = filter_regions_by_id(&input, "barcode").unwrap();
        assert_eq!(barcode.len(), 1);
        assert_eq!(barcode[0].region.region_id, "barcode");
    }
}
