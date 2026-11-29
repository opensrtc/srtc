use anyhow::{Context, Result};
use serde::Deserialize;
use std::fs;
use std::path::{Path, PathBuf};

#[derive(Debug, Clone, Deserialize)]
pub struct DataManifest {
    #[serde(default = "default_cache_dir")]
    pub cache_dir: PathBuf,
    #[serde(default = "default_processed_dir")]
    pub processed_dir: PathBuf,
    #[serde(default)]
    pub sources: Vec<DataSource>,
    #[serde(default)]
    pub selection: Selection,
}

#[derive(Debug, Clone, Deserialize)]
pub struct DataSource {
    pub name: String,
    pub kind: SourceKind,
    pub url: String,
    pub cache_file: PathBuf,
    pub sha256: Option<String>,
    #[serde(default)]
    pub enabled: bool,
}

#[derive(Debug, Clone, Copy, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum SourceKind {
    NistStopping,
    XcomPhoton,
    TendlEndf,
    JendlEndf,
}

#[derive(Debug, Clone, Default, Deserialize)]
pub struct Selection {
    #[serde(default)]
    pub particles: Vec<String>,
    #[serde(default)]
    pub materials: Vec<String>,
}

impl DataManifest {
    pub fn load(path: &Path) -> Result<Self> {
        let text =
            fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
        let mut manifest: Self = toml::from_str(&text).context("parsing data manifest")?;
        let base = path.parent().unwrap_or_else(|| Path::new("."));
        let manifest_dir = base.to_path_buf();
        manifest.cache_dir = resolve(base, &manifest.cache_dir);
        manifest.processed_dir = resolve(base, &manifest.processed_dir);
        for source in &mut manifest.sources {
            source.cache_file =
                resolve_cache_file(&manifest.cache_dir, &manifest_dir, &source.cache_file);
        }
        Ok(manifest)
    }

    pub fn enabled_sources(&self) -> impl Iterator<Item = &DataSource> {
        self.sources.iter().filter(|s| s.enabled)
    }
}

fn resolve(base: &Path, path: &Path) -> PathBuf {
    if path.is_absolute() {
        path.to_path_buf()
    } else {
        base.join(path)
    }
}

fn resolve_cache_file(cache_dir: &Path, manifest_dir: &Path, path: &Path) -> PathBuf {
    if path.is_absolute() {
        path.to_path_buf()
    } else {
        let cache_path = cache_dir.join(path);
        if cache_path.exists() {
            cache_path
        } else {
            manifest_dir.join(path)
        }
    }
}

fn default_cache_dir() -> PathBuf {
    PathBuf::from("data/cache")
}

fn default_processed_dir() -> PathBuf {
    PathBuf::from("data/processed")
}
