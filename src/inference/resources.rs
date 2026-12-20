//! Versioned sequence priors, independent of target labels and evaluation datasets.
use super::code;
use anyhow::{ensure, Context, Result};
use serde::Deserialize;
use std::collections::{BTreeSet, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};

#[derive(Debug)]
pub struct Catalog {
    pub path: PathBuf,
    pub sha256: String,
    pub width: usize,
    pub codes: HashSet<u64>,
}
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TemplateRegion {
    pub min_len: usize,
    pub max_len: usize,
    pub sequence_type: String,
    pub sequence: Option<String>,
    #[serde(default)]
    pub catalogs: Vec<String>,
    pub orientation: Option<String>,
}
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Template {
    pub id: String,
    pub regions: Vec<TemplateRegion>,
}
#[derive(Debug, Default)]
pub struct Knowledge {
    pub manifest_sha256: Option<String>,
    pub catalogs: Vec<Catalog>,
    pub motifs: Vec<String>,
    pub templates: Vec<Template>,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Manifest {
    schema_version: String,
    #[serde(default)]
    catalogs: Vec<CatalogSource>,
    #[serde(default)]
    motifs: Vec<String>,
    #[serde(default)]
    templates: Vec<Template>,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct CatalogSource {
    path: PathBuf,
    sha256: String,
}

pub fn sha256_bytes(bytes: &[u8]) -> String {
    ring::digest::digest(&ring::digest::SHA256, bytes)
        .as_ref()
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

pub fn sha256(path: &Path) -> Result<String> {
    let mut reader = File::open(path)?;
    let mut digest = ring::digest::Context::new(&ring::digest::SHA256);
    let mut buffer = [0; 65536];
    loop {
        let n = reader.read(&mut buffer)?;
        if n == 0 {
            break;
        }
        digest.update(&buffer[..n]);
    }
    Ok(digest
        .finish()
        .as_ref()
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect())
}
impl Knowledge {
    pub fn load(path: &Path) -> Result<Self> {
        let manifest_bytes = std::fs::read(path)?;
        let manifest: Manifest = serde_json::from_slice(&manifest_bytes)?;
        ensure!(
            manifest.schema_version == "0.1.0",
            "unsupported inference catalog schema"
        );
        let mut catalogs = Vec::new();
        let mut hashes = HashSet::new();
        for source in manifest.catalogs {
            let path = path.parent().unwrap_or(Path::new(".")).join(source.path);
            let bytes = std::fs::read(&path)?;
            let actual = sha256_bytes(&bytes);
            ensure!(
                actual == source.sha256,
                "catalog checksum mismatch: {}",
                path.display()
            );
            ensure!(hashes.insert(actual.clone()), "duplicate catalog checksum");
            let reader = BufReader::new(crate::input::decompress(std::io::Cursor::new(bytes))?);
            let mut codes = HashSet::new();
            let mut width = 0;
            for line in reader.lines() {
                let word = line?.trim().to_ascii_uppercase();
                if word.is_empty() {
                    continue;
                }
                ensure!(
                    (1..=32).contains(&word.len()) && (width == 0 || width == word.len()),
                    "catalog words must have one length in 1..32"
                );
                width = word.len();
                codes
                    .insert(code(word.as_bytes(), false).context("noncanonical catalog sequence")?);
            }
            ensure!(!codes.is_empty(), "empty sequence catalog");
            catalogs.push(Catalog {
                path,
                sha256: actual,
                width,
                codes,
            });
        }
        let mut motifs = BTreeSet::new();
        for sequence in manifest.motifs {
            let sequence = sequence.to_ascii_uppercase();
            ensure!(
                (1..=2048).contains(&sequence.len())
                    && sequence.bytes().all(|b| super::base(b).is_some()),
                "motifs require 1..2048 canonical bases"
            );
            motifs.insert(
                sequence
                    .clone()
                    .min(crate::sequence::reverse_complement_sequence(&sequence)),
            );
        }
        let mut ids = HashSet::new();
        for template in &manifest.templates {
            ensure!(
                !template.id.is_empty() && ids.insert(&template.id),
                "template IDs must be nonempty and unique"
            );
            ensure!(!template.regions.is_empty(), "empty template");
            for r in &template.regions {
                ensure!(
                    r.min_len <= r.max_len
                        && ["fixed", "random", "onlist"].contains(&r.sequence_type.as_str()),
                    "invalid template region"
                );
                if let Some(s) = &r.sequence {
                    ensure!(
                        r.sequence_type == "fixed"
                            && r.min_len == r.max_len
                            && s.len() == r.min_len
                            && s.bytes().all(|b| super::base(b).is_some()),
                        "invalid template fixed sequence"
                    );
                }
                if !r.catalogs.is_empty() {
                    ensure!(
                        r.catalogs.iter().collect::<HashSet<_>>().len() == r.catalogs.len(),
                        "duplicate template catalog reference"
                    );
                    ensure!(
                        r.sequence_type == "onlist"
                            && matches!(
                                r.orientation.as_deref(),
                                Some("forward" | "reverse_complement")
                            ),
                        "invalid template catalog orientation"
                    );
                    ensure!(
                        r.catalogs.iter().all(|k| hashes.contains(k)),
                        "template references unknown catalog"
                    );
                    for catalog in catalogs.iter().filter(|c| r.catalogs.contains(&c.sha256)) {
                        ensure!(
                            (r.min_len..=r.max_len).contains(&catalog.width),
                            "template '{}' catalog width {} outside declared region length {}..={}",
                            template.id,
                            catalog.width,
                            r.min_len,
                            r.max_len
                        );
                    }
                }
            }
        }
        Ok(Self {
            manifest_sha256: Some(sha256_bytes(&manifest_bytes)),
            catalogs,
            motifs: motifs.into_iter().collect(),
            templates: manifest.templates,
        })
    }
}
