//! Stream outputs without replacing existing files or publishing incomplete files.

use anyhow::{bail, Context, Result};
use std::fs::{self, OpenOptions};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

static NEXT_OUTPUT: AtomicU64 = AtomicU64::new(0);

pub(crate) struct RecordOutput {
    pub writer: Box<dyn Write>,
    destination: Option<PathBuf>,
    temporary: Option<PathBuf>,
}

impl RecordOutput {
    pub fn new(destination: Option<&Path>) -> Result<Self> {
        let Some(destination) = destination else {
            return Ok(Self {
                writer: Box::new(BufWriter::new(std::io::stdout())),
                destination: None,
                temporary: None,
            });
        };
        if fs::symlink_metadata(destination).is_ok() {
            bail!("refusing to overwrite {}", destination.display());
        }
        let parent = destination
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let temporary = parent.join(format!(
            ".seqcheck-{}-{}.tmp",
            std::process::id(),
            NEXT_OUTPUT.fetch_add(1, Ordering::Relaxed)
        ));
        let file = OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&temporary)
            .with_context(|| format!("cannot create output beside {}", destination.display()))?;
        Ok(Self {
            writer: Box::new(BufWriter::new(file)),
            destination: Some(destination.to_path_buf()),
            temporary: Some(temporary),
        })
    }

    pub fn finish(mut self) -> Result<()> {
        self.writer.flush()?;
        if let (Some(temporary), Some(destination)) = (&self.temporary, &self.destination) {
            // A hard link publishes a complete file and refuses an existing destination.
            fs::hard_link(temporary, destination)
                .with_context(|| format!("cannot publish {}", destination.display()))?;
        }
        Ok(())
    }
}

impl Drop for RecordOutput {
    fn drop(&mut self) {
        if let Some(path) = &self.temporary {
            let _ = fs::remove_file(path);
        }
    }
}

/// Test new names with the filesystem's naming rules, including case and Unicode aliases.
pub(crate) fn ensure_distinct(paths: &[&Path]) -> Result<()> {
    let mut parents = std::collections::HashMap::new();
    for path in paths {
        let parent = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let name = path.file_name().context("output path has no filename")?;
        let identity = same_file::Handle::from_path(parent)?;
        parents
            .entry(identity)
            .or_insert_with(|| (parent, Vec::new()))
            .1
            .push(name);
    }
    for (_, (parent, names)) in parents {
        if names.len() < 2 {
            continue;
        }
        let probe = tempfile::Builder::new()
            .prefix(".seqcheck-probe-")
            .tempdir_in(parent)?;
        for name in names {
            OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(probe.path().join(name))
                .with_context(|| {
                    format!(
                        "output paths alias on this filesystem: {}",
                        parent.join(name).display()
                    )
                })?;
        }
    }
    Ok(())
}
