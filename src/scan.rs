use crate::context::ResolvedInput;
use anyhow::{bail, Context, Result};
use flate2::read::MultiGzDecoder;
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
    let Some(mut records) = open_fastq(input)? else {
        return Ok(0);
    };
    let mut sampled = 0usize;

    while sampled < limit {
        let Some(record) = records.iter_record().with_context(|| {
            format!(
                "failed to read FASTQ record {} from {}",
                sampled + 1,
                input.input_source
            )
        })?
        else {
            break;
        };

        let sequence = record.seq();
        let quality = record.qual();
        validate_fastq_record(sequence, quality, sampled + 1)?;
        sampled += 1;
        observe(FastqRecord {
            index: sampled,
            sequence,
            quality,
        })
        .with_context(|| {
            format!(
                "failed to inspect FASTQ record {} from {}",
                sampled, input.input_source
            )
        })?;
    }

    Ok(sampled)
}

pub(crate) fn open_fastq(input: &ResolvedInput) -> Result<Option<kseq::Paths<'static>>> {
    if is_remote_source(&input.input_source) {
        input
            .remote_access
            .with_reader(&input.input_source, |reader| {
                let mut reader = BufReader::new(reader);
                let prefix = reader.fill_buf()?;
                if prefix.is_empty() {
                    return Ok(None);
                }
                if prefix.starts_with(&[0x1f, 0x8b]) {
                    let mut reader = BufReader::new(MultiGzDecoder::new(reader));
                    if reader.fill_buf()?.is_empty() {
                        return Ok(None);
                    }
                    return kseq::parse_reader(reader)
                        .map(Some)
                        .with_context(|| format!("failed to open FASTQ {}", input.input_source));
                }
                kseq::parse_reader(reader)
                    .map(Some)
                    .with_context(|| format!("failed to open FASTQ {}", input.input_source))
            })
    } else if local_input_is_empty(&input.input_path)? {
        Ok(None)
    } else {
        Ok(Some(
            kseq::parse_path(input.input_path.clone())
                .with_context(|| format!("failed to open FASTQ {}", input.input_source))?,
        ))
    }
}

pub(crate) fn next_owned_fastq_record(
    records: &mut kseq::Paths<'static>,
    input_source: &str,
    record_index: usize,
) -> Result<Option<OwnedFastqRecord>> {
    let Some(record) = records.iter_record().with_context(|| {
        format!(
            "failed to read FASTQ record {} from {}",
            record_index, input_source
        )
    })?
    else {
        return Ok(None);
    };

    let sequence = record.seq();
    let quality = record.qual();
    validate_fastq_record(sequence, quality, record_index)?;

    Ok(Some(OwnedFastqRecord {
        index: record_index,
        name: record.head().to_string(),
        sequence: sequence.to_string(),
    }))
}

fn local_input_is_empty(path: &std::path::Path) -> Result<bool> {
    let mut file = File::open(path)?;
    let mut prefix = [0u8; 2];
    let prefix_len = file.read(&mut prefix)?;
    if prefix_len == 0 {
        return Ok(true);
    }
    if prefix_len < 2 || prefix != [0x1f, 0x8b] {
        return Ok(false);
    }

    let file = File::open(path)?;
    let mut decoder = MultiGzDecoder::new(file);
    let mut byte = [0u8; 1];
    Ok(decoder.read(&mut byte)? == 0)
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

        assert!(local_input_is_empty(&path).unwrap());

        std::fs::remove_file(path).unwrap();
    }
}
