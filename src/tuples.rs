//! File-list positions identify lanes; record names only check synchronization within a lane.
use crate::context::{LoadedInputs, ResolvedInput};
use anyhow::{ensure, Result};
use std::collections::HashSet;

pub(crate) fn file_ordinal(input: &ResolvedInput) -> Option<usize> {
    let id = &input.matched_file.as_ref()?.file_id;
    input.read.files.iter().position(|file| &file.file_id == id)
}

pub(crate) fn files_are_paired(a: &ResolvedInput, b: &ResolvedInput) -> bool {
    if a.read.read_id == b.read.read_id {
        return false;
    }
    match (file_ordinal(a), file_ordinal(b)) {
        (Some(i), Some(j)) => i == j,
        // A read ID alone cannot disambiguate multiple declared files.
        (None, None) => a.read.files.len() <= 1 && b.read.files.len() <= 1,
        _ => false,
    }
}

pub(crate) fn validate(inputs: &[ResolvedInput]) -> Result<()> {
    ensure!(!inputs.is_empty(), "no FASTQ inputs supplied");
    let mut ids = HashSet::new();
    for input in inputs {
        ensure!(ids.insert(&input.read.read_id),
            "tuple inputs must represent distinct read objects; multiple files for '{}' require independent processing", input.read.read_id);
    }
    ensure!(inputs.iter().skip(1).all(|i| files_are_paired(&inputs[0], i)),
        "supplied mates do not identify the same declared file tuple; supply files from one file-list position or process independently");
    Ok(())
}

pub(crate) fn groups(loaded: &LoadedInputs, independent: bool) -> Result<Vec<Vec<usize>>> {
    let indices = 0..loaded.inputs.len();
    if independent {
        Ok(indices.map(|i| vec![i]).collect())
    } else {
        validate(&loaded.inputs)?;
        Ok(vec![indices.collect()])
    }
}

pub(crate) fn complete(loaded: &LoadedInputs, modality: &str, indices: &[usize]) -> bool {
    let reads = loaded.spec.get_seqspec(modality);
    let mut declared = reads.iter().filter(|r| !r.files.is_empty());
    let n = declared.clone().count();
    n > 0
        && indices.len() == n
        && declared.all(|r| {
            indices.iter().any(|&i| {
                let input = &loaded.inputs[i];
                input.read.read_id == r.read_id && file_ordinal(input).is_some()
            })
        })
}
