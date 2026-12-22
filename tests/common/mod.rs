use serde_json::{json, Value};
use std::{fs, path::Path};

/// Bind the synthetic list to the exact bytes the test supplies.
pub fn write_onlist(path: impl AsRef<Path>, contents: impl AsRef<[u8]>) -> Value {
    let path = path.as_ref();
    let bytes = contents.as_ref();
    fs::write(path, bytes).unwrap();
    let name = path.file_name().unwrap().to_str().unwrap();
    json!({
        "file_id": name, "filename": name, "filetype": "txt",
        "url": path, "urltype": "local", "filesize": bytes.len(),
        "md5": format!("{:x}", md5::compute(bytes))
    })
}
