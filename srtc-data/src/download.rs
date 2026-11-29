use anyhow::{bail, Context, Result};
use sha2::{Digest, Sha256};
use std::fs;
use std::io::Read;
use std::path::Path;

use crate::manifest::DataSource;

pub fn fetch_source(source: &DataSource, manifest_dir: &Path) -> Result<()> {
    if let Some(parent) = source.cache_file.parent() {
        crate::ensure_dir(parent)?;
    }
    if source.cache_file.is_file()
        && verify_if_requested(&source.cache_file, source.sha256.as_deref())?
    {
        return Ok(());
    }

    if let Some(path) = source.url.strip_prefix("file://") {
        let src = resolve_file_url(path, manifest_dir);
        fs::copy(&src, &source.cache_file).with_context(|| {
            format!(
                "copying {} to {}",
                src.display(),
                source.cache_file.display()
            )
        })?;
        verify_if_requested(&source.cache_file, source.sha256.as_deref())?;
        return Ok(());
    }

    let response = reqwest::blocking::get(&source.url)
        .with_context(|| format!("downloading {}", source.url))?
        .error_for_status()
        .with_context(|| format!("request failed for {}", source.url))?;
    let bytes = response.bytes()?;
    fs::write(&source.cache_file, bytes.as_ref())
        .with_context(|| format!("writing {}", source.cache_file.display()))?;
    verify_if_requested(&source.cache_file, source.sha256.as_deref())?;
    Ok(())
}

fn resolve_file_url(path: &str, manifest_dir: &Path) -> PathBuf {
    let path = Path::new(path);
    if path.is_absolute() {
        path.to_path_buf()
    } else {
        manifest_dir.join(path)
    }
}

use std::path::PathBuf;

pub fn verify_if_requested(path: &Path, expected: Option<&str>) -> Result<bool> {
    let Some(expected) = expected else {
        return Ok(path.is_file());
    };
    let digest = sha256_file(path)?;
    if digest.eq_ignore_ascii_case(expected) {
        Ok(true)
    } else {
        bail!(
            "checksum mismatch for {}: expected {}, got {}",
            path.display(),
            expected,
            digest
        )
    }
}

pub fn sha256_file(path: &Path) -> Result<String> {
    let mut file = fs::File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let mut hasher = Sha256::new();
    let mut buffer = [0u8; 8192];
    loop {
        let n = file.read(&mut buffer)?;
        if n == 0 {
            break;
        }
        hasher.update(&buffer[..n]);
    }
    Ok(format!("{:x}", hasher.finalize()))
}
