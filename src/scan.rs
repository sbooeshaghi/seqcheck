use crate::context::ResolvedInput;
use anyhow::{bail, Context, Result};
use seqspec::region::RegionCoordinate;
use seqspec::utils::is_remote_source;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};

const PHRED_OFFSET: u8 = 33;
const MAXIMUM_PHRED: u8 = 93;

pub trait FastqCollector {
    type Output;

    fn observe(&mut self, record: FastqRecord<'_>) -> Result<()>;

    fn finish(self, sampled_count: usize) -> Self::Output;
}

#[derive(Debug, Clone, Copy)]
pub struct FastqRecord<'a> {
    pub index: usize,
    pub name: &'a str,
    pub header: &'a str,
    pub sequence: &'a str,
    pub quality: &'a str,
}

#[derive(Debug, Clone)]
pub(crate) struct OwnedFastqRecord {
    pub index: usize,
    pub name: String,
    pub sequence: String,
}

impl FastqRecord<'_> {
    pub fn len(&self) -> usize {
        self.sequence.len()
    }

    pub fn is_empty(&self) -> bool {
        self.sequence.is_empty()
    }
}

pub fn scan_fastq<S, F>(
    input: &ResolvedInput,
    n_reads: usize,
    mut state: S,
    mut update: F,
) -> Result<(S, usize)>
where
    F: FnMut(&mut S, FastqRecord<'_>) -> Result<()>,
{
    let sampled = scan_fastq_records(input, n_reads, |record| update(&mut state, record))?;

    Ok((state, sampled))
}

pub fn scan_fastq_records<F>(input: &ResolvedInput, n_reads: usize, mut observe: F) -> Result<usize>
where
    F: FnMut(FastqRecord<'_>) -> Result<()>,
{
    let limit = if n_reads == 0 { usize::MAX } else { n_reads };
    let mut records = open_fastq(input)?;
    let mut sampled = 0usize;

    while sampled < limit {
        if !records.next().with_context(|| {
            format!(
                "failed to read FASTQ record {} from {}",
                sampled + 1,
                input.input_source
            )
        })? {
            break;
        }

        let sequence = &records.sequence;
        let quality = &records.quality;
        validate_fastq_record(sequence, quality, records.record_index)?;
        sampled += 1;
        observe(FastqRecord {
            index: records.record_index,
            name: &records.name,
            header: &records.header,
            sequence,
            quality,
        })
        .with_context(|| {
            format!(
                "failed to inspect FASTQ record {} from {}",
                records.record_index, input.input_source
            )
        })?;
    }

    Ok(sampled)
}

/// Traverse a tuple with any number of declared read objects in source order.
pub fn scan_read_tuples<F>(
    inputs: &[ResolvedInput],
    n_reads: usize,
    mut observe: F,
) -> Result<usize>
where
    F: FnMut(&[FastqRecord<'_>]) -> Result<()>,
{
    if inputs.is_empty() {
        bail!("no FASTQ inputs supplied");
    }
    let mut read_ids = std::collections::HashSet::new();
    for input in inputs {
        if !read_ids.insert(&input.read.read_id) {
            bail!("tuple inputs must represent distinct read objects; multiple files for '{}' require independent processing", input.read.read_id);
        }
    }
    let mut readers = inputs.iter().map(open_fastq).collect::<Result<Vec<_>>>()?;
    let mut count = 0;
    while n_reads == 0 || count < n_reads {
        let present = readers
            .iter_mut()
            .zip(inputs)
            .map(|(reader, input)| {
                reader.next().with_context(|| {
                    format!(
                        "failed to read FASTQ record {} from {}",
                        count + 1,
                        input.input_source
                    )
                })
            })
            .collect::<Result<Vec<_>>>()?;
        if present.iter().all(|p| !p) {
            break;
        }
        if present.iter().any(|p| !p) {
            bail!(
                "FASTQ tuple has unequal record counts at record {}",
                count + 1
            );
        }
        count += 1;
        let records = readers
            .iter()
            .map(|r| FastqRecord {
                index: r.record_index,
                name: &r.name,
                header: &r.header,
                sequence: &r.sequence,
                quality: &r.quality,
            })
            .collect::<Vec<_>>();
        for (record, input) in records.iter().zip(inputs) {
            validate_fastq_record(record.sequence, record.quality, record.index).with_context(
                || {
                    format!(
                        "invalid FASTQ record {} in {}",
                        record.index, input.input_source
                    )
                },
            )?;
            if normalize_record_name(record.name) != normalize_record_name(records[0].name) {
                bail!(
                    "FASTQ tuple names differ at record {}: '{}' in {} does not match '{}'",
                    record.index,
                    record.name,
                    input.input_source,
                    records[0].name
                );
            }
        }
        observe(&records)
            .with_context(|| format!("failed to process tuple record {}", records[0].index))?;
    }
    Ok(count)
}

pub(crate) fn normalize_record_name(name: &str) -> &str {
    name.strip_suffix("/1")
        .or_else(|| name.strip_suffix("/2"))
        .unwrap_or(name)
}

pub(crate) fn open_fastq(input: &ResolvedInput) -> Result<FastqReader> {
    if let Some(sample) = &input.sample {
        let mut reader = FastqReader::new(Box::new(std::io::Cursor::new(Vec::<u8>::new())))?;
        reader.sample = Some(sample.clone());
        return Ok(reader);
    }
    if is_remote_source(&input.input_source) {
        input
            .remote_access
            .with_reader(&input.input_source, FastqReader::new)
    } else {
        FastqReader::new(Box::new(File::open(&input.input_path)?))
    }
}

pub(crate) fn next_owned_fastq_record(
    records: &mut FastqReader,
    input_source: &str,
    record_index: usize,
) -> Result<Option<OwnedFastqRecord>> {
    if !records.next().with_context(|| {
        format!(
            "failed to read FASTQ record {} from {}",
            record_index, input_source
        )
    })? {
        return Ok(None);
    }

    let sequence = &records.sequence;
    let quality = &records.quality;
    validate_fastq_record(sequence, quality, record_index)?;

    Ok(Some(OwnedFastqRecord {
        index: records.record_index,
        name: records.name.clone(),
        sequence: sequence.to_string(),
    }))
}

pub(crate) struct FastqReader {
    sample: Option<std::sync::Arc<crate::sampling::ReadSample>>,
    sample_cursor: usize,
    record_index: usize,
    reader: Box<dyn BufRead>,
    line: String,
    name: String,
    header: String,
    sequence: String,
    quality: String,
}

impl FastqReader {
    fn new(reader: Box<dyn Read>) -> Result<Self> {
        let reader = Box::new(BufReader::new(crate::input::decompress(reader)?));
        Ok(Self {
            sample: None,
            sample_cursor: 0,
            record_index: 0,
            reader,
            line: String::new(),
            name: String::new(),
            header: String::new(),
            sequence: String::new(),
            quality: String::new(),
        })
    }

    fn read_line(&mut self) -> Result<bool> {
        self.line.clear();
        if self.reader.read_line(&mut self.line)? == 0 {
            return Ok(false);
        }
        if self.line.ends_with('\n') {
            self.line.pop();
            if self.line.ends_with('\r') {
                self.line.pop();
            }
        }
        Ok(true)
    }

    fn next(&mut self) -> Result<bool> {
        if let Some(sample) = &self.sample {
            let Some(record) = sample.records.get(self.sample_cursor) else {
                return Ok(false);
            };
            self.sample_cursor += 1;
            self.record_index = record.index;
            self.name.clone_from(&record.name);
            self.header.clone_from(&record.header);
            self.sequence.clone_from(&record.sequence);
            self.quality.clone_from(&record.quality);
            return Ok(true);
        }
        if !self.read_line()? {
            return Ok(false);
        }
        let header = self
            .line
            .strip_prefix('@')
            .context("expected FASTQ @ header")?;
        if header.trim().is_empty() {
            bail!("FASTQ header has no read name");
        }
        self.name.clear();
        self.header = header.to_string();
        self.name
            .push_str(header.split_whitespace().next().unwrap());
        self.sequence.clear();
        loop {
            if !self.read_line()? {
                bail!("FASTQ record has no + separator or quality scores");
            }
            if self.line.starts_with('+') {
                break;
            }
            if self.line.is_empty() || !self.line.bytes().all(|base| base.is_ascii_alphabetic()) {
                bail!("invalid FASTQ sequence line; the + separator must begin its own line");
            }
            self.sequence.push_str(&self.line);
        }
        if self.sequence.is_empty() {
            bail!("FASTQ record has an empty sequence");
        }
        self.quality.clear();
        while self.quality.len() < self.sequence.len() {
            if !self.read_line()? || self.line.is_empty() {
                bail!("FASTQ record has incomplete quality scores");
            }
            self.quality.push_str(&self.line);
        }
        if self.quality.len() != self.sequence.len() {
            bail!("FASTQ sequence and quality lengths differ");
        }
        self.record_index += 1;
        Ok(true)
    }
}

fn validate_fastq_record(sequence: &str, quality: &str, record_index: usize) -> Result<()> {
    if !sequence.is_ascii() {
        bail!("record {record_index} has a non-ASCII FASTQ sequence");
    }
    if quality.is_empty() {
        bail!("record {record_index} has no FASTQ quality scores; seqcheck requires FASTQ input");
    }
    if sequence.len() != quality.len() {
        bail!(
            "record {record_index} has sequence length {} but quality length {}",
            sequence.len(),
            quality.len()
        );
    }
    if !quality.is_ascii() {
        bail!("record {record_index} has non-ASCII FASTQ quality scores");
    }
    if quality
        .bytes()
        .any(|encoded| !(PHRED_OFFSET..=PHRED_OFFSET + MAXIMUM_PHRED).contains(&encoded))
    {
        bail!("record {record_index} has a quality score outside the Phred+33 range 0..=93");
    }

    Ok(())
}

pub fn run_collector<C>(
    input: &ResolvedInput,
    n_reads: usize,
    mut collector: C,
) -> Result<C::Output>
where
    C: FastqCollector,
{
    let sampled_count = scan_fastq_records(input, n_reads, |record| collector.observe(record))?;
    Ok(collector.finish(sampled_count))
}

pub fn region_stop(region: &RegionCoordinate) -> usize {
    usize::try_from(region.stop).unwrap_or_default()
}

pub fn region_start(region: &RegionCoordinate) -> usize {
    usize::try_from(region.start).unwrap_or_default()
}

pub fn is_region_covered(read_len: usize, region: &RegionCoordinate) -> bool {
    read_len >= region_stop(region)
}

pub fn extract_region_slice<'a>(sequence: &'a str, region: &RegionCoordinate) -> Option<&'a str> {
    let start = region_start(region);
    let stop = region_stop(region);
    if stop > sequence.len() || start > stop {
        return None;
    }
    Some(&sequence[start..stop])
}

pub fn extract_region(sequence: &str, region: &RegionCoordinate) -> Option<String> {
    extract_region_slice(sequence, region).map(str::to_string)
}

/// Read a bounded local FASTQ prefix without requiring an existing assay.
pub fn read_sequence_prefix(path: &std::path::Path, n: usize) -> Result<Vec<Vec<u8>>> {
    anyhow::ensure!(n > 0, "inference requires a bounded read count");
    let mut reader = FastqReader::new(Box::new(File::open(path)?))?;
    let mut sequences = Vec::new();
    while sequences.len() < n && reader.next()? {
        validate_fastq_record(&reader.sequence, &reader.quality, reader.record_index)?;
        sequences.push(reader.sequence.to_ascii_uppercase().into_bytes());
    }
    Ok(sequences)
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::write::GzEncoder;
    use flate2::Compression;

    #[test]
    fn test_fastq_validation_requires_matching_phred33_scores() {
        assert!(validate_fastq_record("ACG", "!I~", 1).is_ok());
        assert!(validate_fastq_record("AC\u{00e9}", "III", 1).is_err());
        assert!(validate_fastq_record("ACG", "", 1).is_err());
        assert!(validate_fastq_record("ACG", "II", 1).is_err());
        assert!(validate_fastq_record("ACG", "II\u{7f}", 1).is_err());
        assert!(validate_fastq_record("ACG", "II\u{00e9}", 1).is_err());
    }

    #[test]
    fn test_local_input_is_empty_after_gzip_decompression() {
        let path = std::env::temp_dir().join(format!(
            "seqcheck-empty-{}-{}.fastq.gz",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        let encoder = GzEncoder::new(Vec::new(), Compression::default());
        std::fs::write(&path, encoder.finish().unwrap()).unwrap();

        let mut reader = FastqReader::new(Box::new(File::open(&path).unwrap())).unwrap();
        assert!(!reader.next().unwrap());

        std::fs::remove_file(path).unwrap();
    }
}
