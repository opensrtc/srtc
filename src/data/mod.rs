pub mod download;
pub mod endf;
pub mod jendl;
pub mod manifest;
pub mod nist;
pub mod normalize;
pub mod pipeline;
pub mod tendl;
pub mod xcom;

use anyhow::{Context, Result};
use std::fs;
use std::path::Path;

pub fn ensure_dir(path: &Path) -> Result<()> {
    fs::create_dir_all(path).with_context(|| format!("creating {}", path.display()))
}
