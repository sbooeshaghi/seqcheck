//! One reproducible selection of whole read tuples, reused by every measurement.
use crate::context::LoadedInputs;
use crate::scan::{scan_read_tuples, FastqRecord};
use anyhow::{ensure, Result};
use rand::{RngExt, SeedableRng};
use rand_pcg::Pcg64;
use serde::Serialize;
use std::sync::Arc;

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, clap::ValueEnum)]
pub enum Sampling {
    #[default]
    Prefix,
    Reservoir,
}

#[derive(Debug)]
pub struct ReadSample {
    pub records: Vec<StoredRecord>,
    pub streamed_records: usize,
}

#[derive(Debug, Clone)]
pub struct StoredRecord {
    pub index: usize,
    pub name: String,
    pub header: String,
    pub sequence: String,
    pub quality: String,
}
impl From<FastqRecord<'_>> for StoredRecord {
    fn from(r: FastqRecord<'_>) -> Self {
        Self {
            index: r.index,
            name: r.name.into(),
            header: r.header.into(),
            sequence: r.sequence.into(),
            quality: r.quality.into(),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct SamplingSummary {
    pub method: &'static str,
    pub seed: u64,
    pub input_sources: Vec<String>,
    pub requested_records: usize,
    pub streamed_records_per_input: usize,
    pub retained_records_per_input: usize,
}

pub fn reservoir(loaded: &mut LoadedInputs, n: usize, seed: u64, independent: bool) -> Result<()> {
    ensure!(
        loaded.inputs.iter().all(|i| i.sample.is_none()),
        "reservoir selection requires unsampled inputs"
    );
    if n == 0 {
        return Ok(());
    }
    let groups = if independent {
        (0..loaded.inputs.len())
            .map(|i| vec![i])
            .collect::<Vec<_>>()
    } else {
        vec![(0..loaded.inputs.len()).collect()]
    };
    for group in groups {
        let inputs = group
            .iter()
            .map(|i| loaded.inputs[*i].clone())
            .collect::<Vec<_>>();
        let mut rng = Pcg64::seed_from_u64(seed);
        let mut selected: Vec<Vec<StoredRecord>> = Vec::new();
        let count = scan_read_tuples(&inputs, 0, |records| {
            let seen = records[0].index;
            let slot = if seen <= n {
                seen - 1
            } else {
                rng.random_range(0..seen as u64) as usize
            };
            if slot < n {
                let tuple = records.iter().copied().map(StoredRecord::from).collect();
                if selected.len() < n {
                    selected.push(tuple);
                } else {
                    selected[slot] = tuple;
                }
            }
            Ok(())
        })?;
        selected.sort_unstable_by_key(|tuple| tuple[0].index);
        loaded.input_check.sampling.push(SamplingSummary {
            method: "algorithm_r_pcg64_v1",
            seed,
            input_sources: inputs.iter().map(|i| i.input_source.clone()).collect(),
            requested_records: n,
            streamed_records_per_input: count,
            retained_records_per_input: selected.len(),
        });
        let mut columns = vec![Vec::new(); group.len()];
        for tuple in selected {
            for (column, record) in columns.iter_mut().zip(tuple) {
                column.push(record);
            }
        }
        for (index, records) in group.into_iter().zip(columns) {
            loaded.inputs[index].sample = Some(Arc::new(ReadSample {
                records,
                streamed_records: count,
            }));
        }
    }
    Ok(())
}
