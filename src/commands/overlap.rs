use crate::context::{LoadedInputs, ResolvedInput};
use crate::report::{
    fraction_or_none, input_check_result, AssessmentType, AtomicResult, Report, ResultBuilder,
};
use crate::scan::normalize_record_name;
use crate::scan::{next_owned_fastq_record, open_fastq, OwnedFastqRecord};
use crate::CommonMetricArgs;
use anyhow::{bail, Context, Result};
use seqspec::read::Read;
use seqspec::region::Region;
use serde::Serialize;

#[derive(Debug, clap::Args)]
pub struct OverlapArgs {
    #[command(flatten)]
    pub common: CommonMetricArgs,

    #[command(flatten)]
    pub policy: OverlapPolicyArgs,
}

#[derive(Debug, Clone, clap::Args)]
pub struct OverlapPolicyArgs {
    #[arg(
        long,
        default_value_t = 0.01,
        value_parser = crate::parse_fraction,
        help = "Largest allowed mismatch fraction across a shared region or at one region position",
        value_name = "FRACTION"
    )]
    pub maximum_overlap_mismatch_fraction: f64,

    #[arg(
        long,
        default_value_t = 0.9,
        value_parser = crate::parse_fraction,
        help = "Smallest required comparable fraction across a shared region and at each position",
        value_name = "FRACTION"
    )]
    pub minimum_overlap_comparable_fraction: f64,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct OverlapPolicy {
    maximum_mismatch_fraction: f64,
    minimum_comparable_fraction: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
struct LibraryInterval {
    start: i64,
    stop: i64,
}

impl LibraryInterval {
    fn len(self) -> usize {
        usize::try_from(self.stop - self.start).unwrap_or_default()
    }

    fn intersect(self, other: Self) -> Option<Self> {
        let interval = Self {
            start: self.start.max(other.start),
            stop: self.stop.min(other.stop),
        };
        (interval.start < interval.stop).then_some(interval)
    }
}

#[derive(Debug, Clone)]
struct ReadProjection {
    read_id: String,
    strand: String,
    primer_boundary: i64,
    interval: LibraryInterval,
}

#[derive(Debug, Clone)]
struct SharedRegion {
    region: Region,
    region_interval: LibraryInterval,
    shared_interval: LibraryInterval,
    left_read: ReadProjection,
    right_read: ReadProjection,
    variable_length_regions: Vec<String>,
}

#[derive(Debug, Clone)]
struct IndeterminateOverlap {
    left_read: ReadProjection,
    right_read: ReadProjection,
    anchor_span: LibraryInterval,
    maximum_coordinate_gap: i64,
    maximum_length_contraction: i64,
    variable_length_regions: Vec<String>,
}

#[derive(Debug, Clone)]
enum PairOverlapGeometry {
    Exact(Vec<SharedRegion>),
    Indeterminate(IndeterminateOverlap),
    Disjoint,
}

#[derive(Debug, Clone, Default)]
struct OverlapRegionState {
    paired_record_count: usize,
    fully_observed_record_count: usize,
    partially_observed_record_count: usize,
    unobserved_record_count: usize,
    fully_compared_record_count: usize,
    fully_matching_record_count: usize,
    observed_base_pair_count: usize,
    compared_base_count: usize,
    matching_base_count: usize,
    mismatch_base_count: usize,
    unresolved_base_count: usize,
    position_compared_counts: Vec<usize>,
    position_mismatch_counts: Vec<usize>,
}

#[derive(Debug, Clone, Serialize)]
struct PositionAgreement {
    region_position: usize,
    library_position: i64,
    compared_base_count: usize,
    comparable_fraction: Option<f64>,
    mismatch_base_count: usize,
    mismatch_fraction: Option<f64>,
}

pub fn run(args: &OverlapArgs) -> Result<()> {
    let policy = OverlapPolicy::new(
        args.policy.maximum_overlap_mismatch_fraction,
        args.policy.minimum_overlap_comparable_fraction,
    )?;
    let loaded = args.common.input.load()?;
    let mut report = Report::new(
        "overlap",
        loaded.spec_source.clone(),
        &args.common.input.modality,
        args.common.input.n_reads,
    );
    report.results.push(input_check_result(&loaded.input_check));
    report.results.extend(collect_results(
        &loaded,
        &args.common.input.modality,
        args.common.input.n_reads,
        policy,
    )?);

    args.common.write_report(&report)
}

pub(crate) fn collect_results(
    loaded: &LoadedInputs,
    modality: &str,
    n_reads: usize,
    policy: OverlapPolicy,
) -> Result<Vec<AtomicResult>> {
    let mut results = Vec::new();
    let mut paired_input_count = 0usize;

    for left_index in 0..loaded.inputs.len() {
        for right_index in left_index + 1..loaded.inputs.len() {
            let left = &loaded.inputs[left_index];
            let right = &loaded.inputs[right_index];
            if !crate::tuples::files_are_paired(left, right) {
                continue;
            }
            paired_input_count += 1;

            match pair_overlap_geometry(&loaded.spec, modality, &left.read, &right.read)? {
                PairOverlapGeometry::Exact(shared_regions) => {
                    results.extend(check_input_pair(
                        left,
                        right,
                        &shared_regions,
                        n_reads,
                        policy,
                    )?);
                }
                PairOverlapGeometry::Indeterminate(geometry) => {
                    results.push(build_indeterminate_pair_result(left, right, &geometry));
                }
                PairOverlapGeometry::Disjoint => {}
            }
        }
    }

    if results.is_empty() {
        results.push(build_not_applicable_result(loaded, paired_input_count));
    }

    Ok(results)
}

fn build_not_applicable_result(loaded: &LoadedInputs, paired_input_count: usize) -> AtomicResult {
    let mut result = ResultBuilder::new(
        "overlap",
        loaded.inputs.iter().map(ResolvedInput::file_id).collect(),
        loaded
            .inputs
            .iter()
            .map(|input| input.read.read_id.clone())
            .collect(),
        Vec::new(),
    );
    let scope_id = result.expected_scalar(
        "comparison_scope",
        "Operational overlap requires two supplied read files whose declared read spans share at least one leaf-region segment.",
        "paired_shared_region_segments",
        None,
    );
    let pairs_id = result.observed_scalar(
        "paired_input_count",
        "Number of supplied file pairs associated with different read ids.",
        paired_input_count,
        Some("count"),
    );
    let segments_id = result.observed_scalar(
        "shared_region_segment_count",
        "Number of declared shared leaf-region segments available for operational comparison.",
        0,
        Some("count"),
    );
    let (code, description) = if paired_input_count == 0 {
        (
            "no_paired_overlap_inputs",
            "No supplied FASTQ files form a declared read pair; operational overlap is not applicable.",
        )
    } else {
        (
            "no_shared_region_segments",
            "The supplied read pairs have no shared leaf-region segment; operational overlap is not applicable.",
        )
    };
    result.assessment(
        AssessmentType::Interpretation,
        code,
        description,
        vec![scope_id],
        vec![pairs_id, segments_id],
    );
    result.build()
}

impl OverlapPolicy {
    pub(crate) fn new(
        maximum_mismatch_fraction: f64,
        minimum_comparable_fraction: f64,
    ) -> Result<Self> {
        if !maximum_mismatch_fraction.is_finite()
            || !(0.0..=1.0).contains(&maximum_mismatch_fraction)
        {
            bail!(
                "--maximum-overlap-mismatch-fraction must be between 0 and 1, got {maximum_mismatch_fraction}"
            );
        }
        if !minimum_comparable_fraction.is_finite()
            || !(0.0..=1.0).contains(&minimum_comparable_fraction)
        {
            bail!(
                "--minimum-overlap-comparable-fraction must be between 0 and 1, got {minimum_comparable_fraction}"
            );
        }
        Ok(Self {
            maximum_mismatch_fraction,
            minimum_comparable_fraction,
        })
    }
}

fn pair_overlap_geometry(
    spec: &seqspec::assay::Assay,
    modality: &str,
    left: &Read,
    right: &Read,
) -> Result<PairOverlapGeometry> {
    let library = spec
        .get_libspec(modality)
        .with_context(|| format!("modality '{modality}' is not present in the library_spec"))?;
    let left_read = project_read(&library, left)?;
    let right_read = project_read(&library, right)?;
    let coordinates = seqspec::utils::project_regions_to_coordinates(library.get_leaves());
    let Some(read_overlap) = left_read.interval.intersect(right_read.interval) else {
        return Ok(
            indeterminate_disjoint_overlap(&coordinates, left_read, right_read)
                .map(PairOverlapGeometry::Indeterminate)
                .unwrap_or(PairOverlapGeometry::Disjoint),
        );
    };

    let shared_regions = coordinates
        .iter()
        .filter_map(|coordinate| {
            let region_interval = LibraryInterval {
                start: coordinate.start,
                stop: coordinate.stop,
            };
            region_interval
                .intersect(read_overlap)
                .map(|shared_interval| SharedRegion {
                    region: coordinate.region.clone(),
                    region_interval,
                    shared_interval,
                    left_read: left_read.clone(),
                    right_read: right_read.clone(),
                    variable_length_regions: variable_length_regions_on_paths(
                        &coordinates,
                        &left_read,
                        &right_read,
                        shared_interval,
                    ),
                })
        })
        .collect::<Vec<_>>();
    if shared_regions.is_empty() {
        Ok(PairOverlapGeometry::Disjoint)
    } else {
        Ok(PairOverlapGeometry::Exact(shared_regions))
    }
}

fn indeterminate_disjoint_overlap(
    coordinates: &[seqspec::region::RegionCoordinate],
    left_read: ReadProjection,
    right_read: ReadProjection,
) -> Option<IndeterminateOverlap> {
    let maximum_coordinate_gap = if left_read.interval.stop <= right_read.interval.start {
        right_read.interval.start - left_read.interval.stop
    } else if right_read.interval.stop <= left_read.interval.start {
        left_read.interval.start - right_read.interval.stop
    } else {
        return None;
    };
    let left_anchor = left_read.primer_boundary;
    let right_anchor = right_read.primer_boundary;
    let anchor_span = LibraryInterval {
        start: left_anchor.min(right_anchor),
        stop: left_anchor.max(right_anchor),
    };
    let mut maximum_length_contraction = 0i64;
    let mut variable_length_regions = Vec::new();

    for coordinate in coordinates {
        if coordinate.region.min_len == coordinate.region.max_len {
            continue;
        }
        let interval = LibraryInterval {
            start: coordinate.start,
            stop: coordinate.stop,
        };
        if interval.intersect(anchor_span).is_some() {
            maximum_length_contraction += coordinate.region.max_len - coordinate.region.min_len;
            variable_length_regions.push(coordinate.region.region_id.clone());
        }
    }

    (maximum_length_contraction > maximum_coordinate_gap).then_some(IndeterminateOverlap {
        left_read,
        right_read,
        anchor_span,
        maximum_coordinate_gap,
        maximum_length_contraction,
        variable_length_regions,
    })
}

fn build_indeterminate_pair_result(
    left: &ResolvedInput,
    right: &ResolvedInput,
    geometry: &IndeterminateOverlap,
) -> AtomicResult {
    let mut result = ResultBuilder::new(
        "overlap",
        vec![left.file_id(), right.file_id()],
        vec![
            geometry.left_read.read_id.clone(),
            geometry.right_read.read_id.clone(),
        ],
        geometry.variable_length_regions.clone(),
    );
    let geometry_id = result.expected_records(
        "overlap_geometry",
        "Read projections and variable region lengths that make operational overlap indeterminate.",
        vec![serde_json::json!({
            "comparison_supported": false,
            "coordinate_basis": "seqspec_max_len",
            "anchor_start": geometry.anchor_span.start,
            "anchor_stop": geometry.anchor_span.stop,
            "maximum_coordinate_gap": geometry.maximum_coordinate_gap,
            "maximum_length_contraction": geometry.maximum_length_contraction,
            "variable_length_regions_between_anchors": geometry.variable_length_regions,
            "left_read": {
                "read_id": geometry.left_read.read_id,
                "strand": geometry.left_read.strand,
                "start": geometry.left_read.interval.start,
                "stop": geometry.left_read.interval.stop,
            },
            "right_read": {
                "read_id": geometry.right_read.read_id,
                "strand": geometry.right_read.strand,
                "start": geometry.right_read.interval.start,
                "stop": geometry.right_read.interval.stop,
            },
        })],
    );
    result.assessment(
        AssessmentType::Interpretation,
        "overlap_geometry_indeterminate",
        format!(
            "The maximum-length projection leaves a {} base gap, but region(s) {} permit up to {} bases of contraction between read anchors. The reads may overlap, but equivalent bases cannot be located from the declaration alone, so no sequence agreement was assessed.",
            geometry.maximum_coordinate_gap,
            geometry.variable_length_regions.join(", "),
            geometry.maximum_length_contraction,
        ),
        vec![geometry_id],
        Vec::new(),
    );
    result.build()
}

fn variable_length_regions_on_paths(
    coordinates: &[seqspec::region::RegionCoordinate],
    left: &ReadProjection,
    right: &ReadProjection,
    shared: LibraryInterval,
) -> Vec<String> {
    let paths = [
        path_to_shared_region(left, shared),
        path_to_shared_region(right, shared),
    ];
    let mut region_ids = Vec::new();

    for coordinate in coordinates {
        if coordinate.region.min_len == coordinate.region.max_len {
            continue;
        }
        let interval = LibraryInterval {
            start: coordinate.start,
            stop: coordinate.stop,
        };
        if paths.iter().any(|path| path.intersect(interval).is_some())
            && !region_ids.contains(&coordinate.region.region_id)
        {
            region_ids.push(coordinate.region.region_id.clone());
        }
    }

    region_ids
}

fn path_to_shared_region(read: &ReadProjection, shared: LibraryInterval) -> LibraryInterval {
    if read.strand == "neg" {
        LibraryInterval {
            start: shared.start,
            stop: read.primer_boundary,
        }
    } else {
        LibraryInterval {
            start: read.primer_boundary,
            stop: shared.stop,
        }
    }
}

fn project_read(library: &Region, read: &Read) -> Result<ReadProjection> {
    let regions = library.get_leaves_with_region_id(&read.primer_id);
    let coordinates = seqspec::utils::project_regions_to_coordinates(regions);
    let primer = coordinates
        .iter()
        .find(|coordinate| coordinate.region.region_id == read.primer_id)
        .with_context(|| {
            format!(
                "read '{}' primer_id '{}' is not present in the library",
                read.read_id, read.primer_id
            )
        })?;

    let (start, stop) = read
        .window(primer.start, primer.stop)
        .map_err(anyhow::Error::msg)?;
    let interval = LibraryInterval { start, stop };

    Ok(ReadProjection {
        read_id: read.read_id.clone(),
        strand: read.strand.clone(),
        primer_boundary: if read.strand == "neg" {
            primer.start
        } else {
            primer.stop
        },
        interval,
    })
}

fn check_input_pair(
    left: &ResolvedInput,
    right: &ResolvedInput,
    shared_regions: &[SharedRegion],
    n_reads: usize,
    policy: OverlapPolicy,
) -> Result<Vec<AtomicResult>> {
    let mut states = shared_regions
        .iter()
        .map(|region| OverlapRegionState {
            position_compared_counts: vec![0; region.shared_interval.len()],
            position_mismatch_counts: vec![0; region.shared_interval.len()],
            ..OverlapRegionState::default()
        })
        .collect::<Vec<_>>();
    let mut left_records = open_fastq(left)?;
    let mut right_records = open_fastq(right)?;
    let limit = if n_reads == 0 { usize::MAX } else { n_reads };
    let mut paired_record_count = 0usize;
    let mut record_count_consistent = left
        .sample
        .as_ref()
        .zip(right.sample.as_ref())
        .map(|(a, b)| a.streamed_records == b.streamed_records);

    while paired_record_count < limit {
        let record_index = paired_record_count + 1;
        let left_record =
            next_owned_fastq_record(&mut left_records, &left.input_source, record_index)?;
        let right_record =
            next_owned_fastq_record(&mut right_records, &right.input_source, record_index)?;

        let (left_record, right_record) = match (left_record, right_record) {
            (Some(left_record), Some(right_record)) => (left_record, right_record),
            (None, None) => {
                record_count_consistent = Some(true);
                break;
            }
            _ => {
                record_count_consistent = Some(false);
                break;
            }
        };
        ensure_paired_names(left, right, &left_record, &right_record)?;

        paired_record_count += 1;
        for (region, state) in shared_regions.iter().zip(states.iter_mut()) {
            observe_region(region, state, &left_record.sequence, &right_record.sequence)?;
        }
    }

    Ok(shared_regions
        .iter()
        .zip(states.iter())
        .map(|(region, state)| {
            build_result(left, right, region, state, record_count_consistent, policy)
        })
        .collect())
}

fn ensure_paired_names(
    left: &ResolvedInput,
    right: &ResolvedInput,
    left_record: &OwnedFastqRecord,
    right_record: &OwnedFastqRecord,
) -> Result<()> {
    if normalize_record_name(&left_record.name) != normalize_record_name(&right_record.name) {
        bail!(
            "FASTQ records are not paired at record {}: '{}' in {} does not match '{}' in {}",
            left_record.index,
            left_record.name,
            left.input_source,
            right_record.name,
            right.input_source
        );
    }
    Ok(())
}

fn observe_region(
    region: &SharedRegion,
    state: &mut OverlapRegionState,
    left_sequence: &str,
    right_sequence: &str,
) -> Result<()> {
    state.paired_record_count += 1;
    if !region.variable_length_regions.is_empty() {
        return Ok(());
    }
    let left_observed = observed_interval(&region.left_read, left_sequence.len());
    let right_observed = observed_interval(&region.right_read, right_sequence.len());
    let Some(observed_interval) = region
        .shared_interval
        .intersect(left_observed)
        .and_then(|interval| interval.intersect(right_observed))
    else {
        state.unobserved_record_count += 1;
        return Ok(());
    };

    if observed_interval == region.shared_interval {
        state.fully_observed_record_count += 1;
    } else {
        state.partially_observed_record_count += 1;
    }

    let left_bases = orient_interval(left_sequence, &region.left_read, observed_interval)?;
    let right_bases = orient_interval(right_sequence, &region.right_read, observed_interval)?;
    let mut record_compared_count = 0usize;
    let mut record_mismatch_count = 0usize;
    state.observed_base_pair_count += observed_interval.len();

    for (offset, (left_base, right_base)) in left_bases.into_iter().zip(right_bases).enumerate() {
        let shared_position =
            usize::try_from(observed_interval.start - region.shared_interval.start)
                .unwrap_or_default()
                + offset;
        if is_canonical_base(left_base) && is_canonical_base(right_base) {
            state.compared_base_count += 1;
            state.position_compared_counts[shared_position] += 1;
            record_compared_count += 1;
            if left_base == right_base {
                state.matching_base_count += 1;
            } else {
                state.mismatch_base_count += 1;
                state.position_mismatch_counts[shared_position] += 1;
                record_mismatch_count += 1;
            }
        } else {
            state.unresolved_base_count += 1;
        }
    }

    if observed_interval == region.shared_interval
        && record_compared_count == region.shared_interval.len()
    {
        state.fully_compared_record_count += 1;
        if record_mismatch_count == 0 {
            state.fully_matching_record_count += 1;
        }
    }

    Ok(())
}

fn observed_interval(read: &ReadProjection, observed_len: usize) -> LibraryInterval {
    let declared_len = read.interval.len();
    let observed_len = observed_len.min(declared_len) as i64;
    if read.strand == "neg" {
        LibraryInterval {
            start: read.interval.stop - observed_len,
            stop: read.interval.stop,
        }
    } else {
        LibraryInterval {
            start: read.interval.start,
            stop: read.interval.start + observed_len,
        }
    }
}

fn orient_interval(
    sequence: &str,
    read: &ReadProjection,
    interval: LibraryInterval,
) -> Result<Vec<u8>> {
    let (start, stop) = if read.strand == "neg" {
        (
            usize::try_from(read.interval.stop - interval.stop)?,
            usize::try_from(read.interval.stop - interval.start)?,
        )
    } else {
        (
            usize::try_from(interval.start - read.interval.start)?,
            usize::try_from(interval.stop - read.interval.start)?,
        )
    };
    let slice = sequence
        .as_bytes()
        .get(start..stop)
        .with_context(|| "observed overlap interval lies outside the FASTQ sequence")?;

    if read.strand == "neg" {
        Ok(slice.iter().rev().copied().map(complement_base).collect())
    } else {
        Ok(slice.iter().copied().map(to_upper_base).collect())
    }
}

fn to_upper_base(base: u8) -> u8 {
    base.to_ascii_uppercase()
}

fn complement_base(base: u8) -> u8 {
    match to_upper_base(base) {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        other => other,
    }
}

fn is_canonical_base(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T')
}

fn build_result(
    left: &ResolvedInput,
    right: &ResolvedInput,
    region: &SharedRegion,
    state: &OverlapRegionState,
    record_count_consistent: Option<bool>,
    policy: OverlapPolicy,
) -> AtomicResult {
    let expected_base_pair_count = state
        .paired_record_count
        .saturating_mul(region.shared_interval.len());
    let comparable_fraction = fraction_or_none(state.compared_base_count, expected_base_pair_count);
    let position_agreement = state
        .position_compared_counts
        .iter()
        .zip(state.position_mismatch_counts.iter())
        .enumerate()
        .map(|(offset, (compared, mismatches))| PositionAgreement {
            region_position: usize::try_from(
                region.shared_interval.start - region.region_interval.start,
            )
            .unwrap_or_default()
                + offset
                + 1,
            library_position: region.shared_interval.start + offset as i64,
            compared_base_count: *compared,
            comparable_fraction: fraction_or_none(*compared, state.paired_record_count),
            mismatch_base_count: *mismatches,
            mismatch_fraction: fraction_or_none(*mismatches, *compared),
        })
        .collect::<Vec<_>>();
    let maximum_position_mismatch_fraction = position_agreement
        .iter()
        .filter_map(|position| position.mismatch_fraction)
        .reduce(f64::max);
    let supported_position_mismatch_fraction = position_agreement
        .iter()
        .filter(|position| {
            position
                .comparable_fraction
                .is_some_and(|fraction| fraction >= policy.minimum_comparable_fraction)
        })
        .filter_map(|position| position.mismatch_fraction)
        .reduce(f64::max);
    let minimum_position_comparable_fraction = position_agreement
        .iter()
        .filter_map(|position| position.comparable_fraction)
        .reduce(f64::min);
    let mut result = ResultBuilder::new(
        "overlap",
        vec![left.file_id(), right.file_id()],
        vec![
            region.left_read.read_id.clone(),
            region.right_read.read_id.clone(),
        ],
        vec![region.region.region_id.clone()],
    );
    let region_id = result.expected_records(
        "shared_region",
        "Seqspec region and zero-based half-open declared library coordinates shared by both reads.",
        vec![serde_json::json!({
            "comparison_supported": region.variable_length_regions.is_empty(),
            "coordinate_basis": "seqspec_max_len",
            "name": region.region.name,
            "region_type": region.region.region_type,
            "sequence_type": region.region.sequence_type,
            "region_start": region.region_interval.start,
            "region_stop": region.region_interval.stop,
            "region_min_len": region.region.min_len,
            "region_max_len": region.region.max_len,
            "shared_start": region.shared_interval.start,
            "shared_stop": region.shared_interval.stop,
            "shared_len": region.shared_interval.len(),
            "variable_length_regions_on_projection_paths": region.variable_length_regions,
            "region_shared_start": region.shared_interval.start - region.region_interval.start,
            "region_shared_stop": region.shared_interval.stop - region.region_interval.start,
        })],
    );
    let reads_id = result.expected_records(
        "read_projections",
        "Declared read spans in zero-based half-open library coordinates computed from seqspec max_len values.",
        vec![
            serde_json::json!({
                "read_id": region.left_read.read_id,
                "strand": region.left_read.strand,
                "start": region.left_read.interval.start,
                "stop": region.left_read.interval.stop,
            }),
            serde_json::json!({
                "read_id": region.right_read.read_id,
                "strand": region.right_read.strand,
                "start": region.right_read.interval.start,
                "stop": region.right_read.interval.stop,
            }),
        ],
    );
    let threshold_id = result.expected_scalar(
        "maximum_overlap_mismatch_fraction",
        "Largest allowed mismatch fraction among canonical base pairs across this region or at one region position.",
        policy.maximum_mismatch_fraction,
        Some("fraction"),
    );
    let comparable_threshold_id = result.expected_scalar(
        "minimum_overlap_comparable_fraction",
        "Smallest required fraction of declared base pairs that can be compared as canonical bases across the shared region and at each position.",
        policy.minimum_comparable_fraction,
        Some("fraction"),
    );
    let paired_id = result.observed_scalar(
        "paired_record_count",
        "Number of FASTQ records paired by normalized record name.",
        state.paired_record_count,
        Some("count"),
    );
    let fully_observed_id = result.observed_scalar(
        "fully_observed_record_count",
        "Number of paired records in which both reads observe the full declared shared segment.",
        state.fully_observed_record_count,
        Some("count"),
    );
    let partially_observed_id = result.observed_scalar(
        "partially_observed_record_count",
        "Number of paired records in which both reads observe only part of the declared shared segment.",
        state.partially_observed_record_count,
        Some("count"),
    );
    let unobserved_id = result.observed_scalar(
        "unobserved_record_count",
        "Number of paired records with no mutually observed bases in the declared shared segment.",
        state.unobserved_record_count,
        Some("count"),
    );
    let fully_compared_id = result.observed_scalar(
        "fully_compared_record_count",
        "Number of paired records with canonical bases compared across the full shared segment.",
        state.fully_compared_record_count,
        Some("count"),
    );
    let fully_matching_id = result.observed_scalar(
        "fully_matching_record_count",
        "Number of fully compared records with no mismatches in the shared segment.",
        state.fully_matching_record_count,
        Some("count"),
    );
    let fully_matching_fraction_id = result.observed_scalar(
        "fully_matching_record_fraction",
        "Fraction of fully compared records with no mismatches in the shared segment.",
        fraction_or_none(
            state.fully_matching_record_count,
            state.fully_compared_record_count,
        ),
        Some("fraction"),
    );
    let observed_base_pairs_id = result.observed_scalar(
        "observed_base_pair_count",
        "Number of mutually observed base pairs, including pairs with an ambiguous base.",
        state.observed_base_pair_count,
        Some("count"),
    );
    let expected_base_pairs_id = result.observed_scalar(
        "expected_base_pair_count",
        "Number of base pairs available if every paired record covers the full declared shared segment.",
        expected_base_pair_count,
        Some("count"),
    );
    let compared_id = result.observed_scalar(
        "compared_base_count",
        "Number of mutually observed base pairs where both bases are A, C, G, or T.",
        state.compared_base_count,
        Some("count"),
    );
    let matching_id = result.observed_scalar(
        "matching_base_count",
        "Number of comparable canonical base pairs that agree.",
        state.matching_base_count,
        Some("count"),
    );
    let mismatch_id = result.observed_scalar(
        "mismatch_base_count",
        "Number of comparable canonical base pairs that disagree.",
        state.mismatch_base_count,
        Some("count"),
    );
    let unresolved_id = result.observed_scalar(
        "unresolved_base_count",
        "Number of mutually observed base pairs excluded because at least one base is ambiguous.",
        state.unresolved_base_count,
        Some("count"),
    );
    let mismatch_fraction = fraction_or_none(state.mismatch_base_count, state.compared_base_count);
    let mismatch_fraction_id = result.observed_scalar(
        "mismatch_fraction",
        "Fraction of comparable canonical base pairs that disagree.",
        mismatch_fraction,
        Some("fraction"),
    );
    let agreement_fraction_id = result.observed_scalar(
        "agreement_fraction",
        "Fraction of comparable canonical base pairs that agree.",
        fraction_or_none(state.matching_base_count, state.compared_base_count),
        Some("fraction"),
    );
    let comparable_fraction_id = result.observed_scalar(
        "comparable_fraction",
        "Fraction of declared shared base pairs observed as canonical bases in both reads.",
        comparable_fraction,
        Some("fraction"),
    );
    let position_id = result.observed_records(
        "position_agreement",
        "Agreement at each one-based region position and zero-based declared library position in the shared segment.",
        position_agreement,
    );
    let maximum_position_mismatch_id = result.observed_scalar(
        "maximum_position_mismatch_fraction",
        "Largest mismatch fraction at any one region position in the shared segment.",
        maximum_position_mismatch_fraction,
        Some("fraction"),
    );
    let minimum_position_comparable_id = result.observed_scalar(
        "minimum_position_comparable_fraction",
        "Smallest comparable base fraction at any one region position in the shared segment.",
        minimum_position_comparable_fraction,
        Some("fraction"),
    );
    let pairing_id = result.observed_scalar(
        "record_count_consistent",
        "Whether both complete FASTQs contain the same number of records. Full-stream reservoir validation is retained during replay; null for an unvalidated prefix.",
        record_count_consistent,
        None,
    );

    let expected_ids = vec![region_id, reads_id, threshold_id, comparable_threshold_id];
    let observed_ids = vec![
        paired_id,
        fully_observed_id,
        partially_observed_id,
        unobserved_id,
        fully_compared_id,
        fully_matching_id,
        fully_matching_fraction_id,
        observed_base_pairs_id,
        expected_base_pairs_id,
        compared_id,
        matching_id,
        mismatch_id,
        unresolved_id,
        mismatch_fraction_id,
        agreement_fraction_id,
        comparable_fraction_id,
        position_id,
        maximum_position_mismatch_id,
        minimum_position_comparable_id,
        pairing_id,
    ];

    if record_count_consistent == Some(false) {
        result.assessment(
            AssessmentType::Warning,
            "overlap_record_count_mismatch",
            "The paired FASTQs ended at different records; overlap evidence is incomplete.",
            expected_ids.clone(),
            observed_ids.clone(),
        );
    }

    if !region.variable_length_regions.is_empty() {
        result.assessment(
            AssessmentType::Interpretation,
            "overlap_geometry_indeterminate",
            format!(
                "Region '{}' was not compared because variable-length region(s) {} make equivalent base coordinates indeterminate.",
                region.region.region_id,
                region.variable_length_regions.join(", ")
            ),
            expected_ids,
            observed_ids,
        );
    } else if state.paired_record_count == 0 {
        result.assessment(
            AssessmentType::Warning,
            "no_paired_reads_observed",
            "No paired FASTQ records were observed; this shared region could not be checked.",
            expected_ids,
            observed_ids,
        );
    } else if state.observed_base_pair_count == 0 {
        result.assessment(
            AssessmentType::Warning,
            "overlap_not_observed",
            "No bases were mutually observed in this shared region.",
            expected_ids,
            observed_ids,
        );
    } else if state.compared_base_count == 0 {
        result.assessment(
            AssessmentType::Warning,
            "overlap_not_comparable",
            "Bases were mutually observed in this shared region, but every pair contained an ambiguous base.",
            expected_ids,
            observed_ids,
        );
    } else {
        let mismatch_exceeds_policy = mismatch_fraction
            .is_some_and(|fraction| fraction > policy.maximum_mismatch_fraction)
            || supported_position_mismatch_fraction
                .is_some_and(|fraction| fraction > policy.maximum_mismatch_fraction);
        let evidence_is_incomplete = comparable_fraction
            .is_some_and(|fraction| fraction < policy.minimum_comparable_fraction)
            || minimum_position_comparable_fraction
                .is_some_and(|fraction| fraction < policy.minimum_comparable_fraction);

        if mismatch_exceeds_policy {
            result.assessment(
                AssessmentType::Warning,
                "overlap_sequence_mismatch",
                format!(
                    "Region '{}' has an overlap mismatch fraction above {:.4} across the region or at one sufficiently observed position.",
                    region.region.region_id, policy.maximum_mismatch_fraction
                ),
                expected_ids.clone(),
                observed_ids.clone(),
            );
        }
        if evidence_is_incomplete {
            result.assessment(
                AssessmentType::Warning,
                "overlap_evidence_incomplete",
                format!(
                    "Region '{}' has a comparable base fraction below {:.4} across the region or at one position.",
                    region.region.region_id, policy.minimum_comparable_fraction
                ),
                expected_ids.clone(),
                observed_ids.clone(),
            );
        }
        if !mismatch_exceeds_policy
            && !evidence_is_incomplete
            && record_count_consistent != Some(false)
        {
            result.assessment(
                AssessmentType::Pass,
                "overlap_sequences_agree",
                format!(
                    "Region '{}' has sufficient comparable evidence and mismatch fractions at or below {:.4} across the region and at every position.",
                    region.region.region_id, policy.maximum_mismatch_fraction,
                ),
                expected_ids,
                observed_ids,
            );
        }
    }

    result.build()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn projection(strand: &str) -> ReadProjection {
        ReadProjection {
            read_id: "read".to_string(),
            strand: strand.to_string(),
            primer_boundary: if strand == "neg" { 10 } else { 4 },
            interval: LibraryInterval { start: 4, stop: 10 },
        }
    }

    #[test]
    fn offset_changes_the_observation_but_not_the_path_from_the_primer() {
        let spec = seqspec::utils::load_spec_path(std::path::Path::new(
            "tests/fixtures/synthetic/spec_0_5.yaml",
        ))
        .unwrap();
        let lib = &spec.library_spec[0];
        let mut read = spec.sequence_spec[0].clone();
        read.max_len = 3;
        read.offset = 5;
        let projected = project_read(lib, &read).unwrap();
        let window = projected.interval;
        assert_eq!((window.start, window.stop), (9, 12));
        let mut coordinates = seqspec::utils::project_regions_to_coordinates(lib.get_leaves());
        coordinates[1].region.min_len = 2;
        assert_eq!(
            variable_length_regions_on_paths(&coordinates, &projected, &projected, window),
            ["barcode"]
        );
    }

    #[test]
    fn test_overlap_policy_rejects_invalid_values() {
        assert!(OverlapPolicy::new(-0.1, 0.9).is_err());
        assert!(OverlapPolicy::new(1.1, 0.9).is_err());
        assert!(OverlapPolicy::new(f64::NAN, 0.9).is_err());
        assert!(OverlapPolicy::new(0.01, -0.1).is_err());
        assert!(OverlapPolicy::new(0.01, 1.1).is_err());
        assert!(OverlapPolicy::new(0.01, f64::NAN).is_err());
    }

    #[test]
    fn test_record_name_normalization_accepts_mate_suffixes() {
        assert_eq!(normalize_record_name("molecule/1"), "molecule");
        assert_eq!(normalize_record_name("molecule/2"), "molecule");
        assert_eq!(normalize_record_name("molecule"), "molecule");
    }

    #[test]
    fn test_orient_interval_uses_library_orientation() {
        let interval = LibraryInterval { start: 5, stop: 9 };
        assert_eq!(
            orient_interval("AACGTA", &projection("pos"), interval).unwrap(),
            b"ACGT"
        );
        assert_eq!(
            orient_interval("TACGTT", &projection("neg"), interval).unwrap(),
            b"ACGT"
        );
    }
}
