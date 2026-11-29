use anyhow::Result;
use std::path::Path;

pub use srtc_data::download::{fetch_source, sha256_file, verify_if_requested};

pub fn fetch_source_with_manifest_dir(
    source: &super::manifest::DataSource,
    manifest_dir: &Path,
) -> Result<()> {
    srtc_data::download::fetch_source(source, manifest_dir)
}
