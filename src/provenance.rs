//! Build/run provenance stamped onto every comparison and run artifact.
//!
//! Now that SRTC dose and displacement-damage results are being compared against
//! commercial codes (OLTARIS, FASTRAD/OMERE, Shield2Dose), each generated CSV/Markdown
//! file records the exact git commit that produced it. The commit is baked in at build
//! time by `build.rs` via the `SRTC_GIT_COMMIT` env var (short hash, plus a `-dirty`
//! suffix when the working tree had uncommitted changes, or `"unknown"` when git was
//! unavailable).

use anyhow::{Context, Result};
use std::fs::File;
use std::io::Write as _;
use std::path::Path;
use std::time::{SystemTime, UNIX_EPOCH};

/// Short git commit hash the binary was built from (with a `-dirty` suffix when the
/// tree was dirty), or `"unknown"` when git was unavailable at build time.
pub fn git_commit() -> &'static str {
    option_env!("SRTC_GIT_COMMIT").unwrap_or("unknown")
}

/// Digest of the cross-section sources this binary was built from (see
/// `scripts/data_version.sh`), or `"unknown"` when it could not be computed.
pub fn xs_source_version() -> &'static str {
    option_env!("SRTC_XS_SOURCE_VERSION").unwrap_or("unknown")
}

/// File name written beside a physics library recording which cross-section code
/// produced it.
pub const DATA_STAMP_FILE: &str = "data_version.toml";

/// One independently-built half of a physics library.
///
/// A library directory holds two layers produced by different commands, and a
/// rebuild of one says nothing about the other:
///
/// | Layer | Files | Written by | Read by |
/// |---|---|---|---|
/// | [`DataLayer::Pointwise`] | `hadronic.h5`, `em_*.h5`, `materials.h5` | `srtc data process-run` | 1D forward MC |
/// | [`DataLayer::Multigroup`] | `multigroup_coupled.h5` | `srtc data build-multigroup` | 3D forward + adjoint MC |
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DataLayer {
    Pointwise,
    Multigroup,
}

impl DataLayer {
    /// Key recording this layer's version in the stamp file.
    fn key(self) -> &'static str {
        match self {
            DataLayer::Pointwise => "pointwise_version",
            DataLayer::Multigroup => "multigroup_version",
        }
    }

    /// A file whose presence means this layer exists in the directory.
    fn witness(self) -> &'static str {
        match self {
            DataLayer::Pointwise => "hadronic.h5",
            DataLayer::Multigroup => "multigroup_coupled.h5",
        }
    }

    /// Key recording the digest of this layer's own bytes.
    fn digest_key(self) -> &'static str {
        match self {
            DataLayer::Pointwise => "pointwise_digest",
            DataLayer::Multigroup => "multigroup_digest",
        }
    }

    /// The library files this layer owns, in the order its writer produces them.
    ///
    /// `index.toml` is deliberately absent: it is a manifest of the others, not
    /// physics, and the digest is meant to answer a question about the data.
    fn files(self) -> &'static [&'static str] {
        match self {
            DataLayer::Pointwise => &[
                "materials.h5",
                "em_stopping.h5",
                "em_photon.h5",
                "em_electron_scatter.h5",
                "hadronic.h5",
                "fragmentation.h5",
            ],
            DataLayer::Multigroup => &["multigroup_coupled.h5"],
        }
    }

    const ALL: [DataLayer; 2] = [DataLayer::Pointwise, DataLayer::Multigroup];
}

/// Stamp a freshly written physics-library directory with the cross-section source
/// version that produced it.
///
/// Nothing else records this. `cargo build` writes the `data/processed` ROOT, not the
/// per-library subdir, so a `jendl-5` tree survives arbitrarily many cross-section
/// changes untouched and unmarked — which is how a two-day-old `hadronic.h5` once read
/// as a physics regression (see `scripts/ci_run_tests.sh`). A server can now compare
/// this stamp against its own [`xs_source_version`] and refuse to transport against
/// libraries the code has since disowned.
///
/// Use this only when EVERY layer was just rebuilt. To record a rebuild of one layer,
/// call [`write_data_stamp_layer`] — the stamp is directory-level, so stamping after a
/// multigroup-only rebuild used to certify pointwise tables that had not been touched
/// since an older cross-section version, and no reader could tell.
///
/// Best-effort: a stamp that cannot be written must not fail a library build that
/// otherwise succeeded, so errors are reported to stderr and swallowed.
pub fn write_data_stamp(out_dir: &Path) {
    write_data_stamp_layers(out_dir, &DataLayer::ALL);
}

/// Record that `layer` was just rebuilt, leaving the other layers' recorded versions
/// as they were.
pub fn write_data_stamp_layer(out_dir: &Path, layer: DataLayer) {
    write_data_stamp_layers(out_dir, &[layer]);
}

fn write_data_stamp_layers(out_dir: &Path, rebuilt: &[DataLayer]) {
    let path = out_dir.join(DATA_STAMP_FILE);
    let previous = std::fs::read_to_string(&path).unwrap_or_default();
    let current = xs_source_version();

    // Version now recorded for each layer: `current` for what was just rebuilt,
    // otherwise whatever the previous stamp said. A pre-layer stamp only carried the
    // aggregate `xs_source_version`, which claimed to cover the whole directory — so
    // that is the honest fallback for a layer with no entry of its own.
    let legacy = read_stamp_key(&previous, "xs_source_version");
    let version_of = |layer: DataLayer| -> Option<String> {
        if rebuilt.contains(&layer) {
            return Some(current.to_string());
        }
        read_stamp_key(&previous, layer.key()).or_else(|| legacy.clone())
    };

    // The aggregate is what existing readers compare against, so it may only say
    // `current` when every layer actually PRESENT in the directory is current. A layer
    // that is present but has no recorded version is unverifiable, which at the point
    // of use is indistinguishable from wrong.
    let mut aggregate = current.to_string();
    for layer in DataLayer::ALL {
        if !out_dir.join(layer.witness()).is_file() {
            continue;
        }
        match version_of(layer) {
            Some(v) if v == current => {}
            Some(v) => {
                aggregate = v;
                break;
            }
            None => {
                aggregate = "unknown".to_string();
                break;
            }
        }
    }

    let mut body = String::from(
        "# Written by `srtc data ...`. Compared against the version baked into the\n\
         # binaries that read this library; a mismatch means the libraries predate the\n\
         # cross-section code. Regenerate with the srtc data subcommand that wrote it.\n\
         #\n\
         # `xs_source_version` is the aggregate: it matches the code only when EVERY\n\
         # layer present here does. The per-layer keys below say which half is behind\n\
         # (pointwise -> `srtc data process-run`, multigroup -> `srtc data\n\
         # build-multigroup`).\n\
         #\n\
         # The `*_digest` keys hash each layer's own files. The version keys say\n\
         # which code built a layer; the digests say whether these are still the\n\
         # bytes it built. A mismatch means the directory changed after it was\n\
         # stamped, which a partial or interrupted build leaves behind.\n",
    );
    body.push_str(&format!("xs_source_version = \"{aggregate}\"\n"));
    for layer in DataLayer::ALL {
        if let Some(v) = version_of(layer) {
            body.push_str(&format!("{} = \"{}\"\n", layer.key(), v));
        }
    }
    // Digest of each layer's bytes as they sit on disk right now. Re-derived for
    // every layer, not just the rebuilt one: this stamp is being rewritten, so a
    // digest carried over from the previous one would assert something about
    // files nobody just looked at. A layer with no files here records nothing.
    for layer in DataLayer::ALL {
        if let Some(d) = layer_content_digest(out_dir, layer) {
            body.push_str(&format!("{} = \"{}\"\n", layer.digest_key(), d));
        }
    }
    body.push_str(&format!("srtc_commit = \"{}\"\n", git_commit()));
    body.push_str(&format!("written_unix = {}\n", now_unix()));

    if let Err(err) = std::fs::write(&path, body) {
        eprintln!("warning: could not stamp {}: {err}", path.display());
    }
}

/// Digest of one layer's own bytes, as they sit in `dir` right now.
///
/// The source digest ([`xs_source_version`]) answers "was this built by this
/// cross-section code?". It cannot answer "is this still the data that was
/// built", because it describes the PRODUCER, not the product — a truncated
/// HDF5 from an interrupted `build-multigroup`, a file swapped under a volume
/// mount, or a hand-edited table all carry a stamp that still matches the code.
/// This digest closes that half: it is recorded when a layer is written and
/// re-derived when it is read.
///
/// Hashes each file's PATH and CONTENT, the way `scripts/data_version.sh` does,
/// so a file that goes missing changes the digest as surely as an edited one.
/// Missing files are hashed as absent rather than skipped. Returns `None` when
/// the layer owns no files here at all — there is nothing to describe.
///
/// Cost is ~3 s on the 430 MB jendl-5 tree (the largest file
/// decides, since files are hashed side by side), so `srtc mc3d` runs it while
/// it loads the same files.
pub fn layer_content_digest(dir: &Path, layer: DataLayer) -> Option<String> {
    use sha2::{Digest, Sha256};
    // Files are hashed side by side: one layer's cost is its largest file's.
    let files: Vec<Option<_>> = std::thread::scope(|s| {
        let hashes: Vec<_> = layer
            .files()
            .iter()
            .map(|name| {
                let path = dir.join(name);
                s.spawn(move || Some(Sha256::digest(std::fs::read(path).ok()?)))
            })
            .collect();
        hashes
            .into_iter()
            .map(|h| {
                h.join()
                    .unwrap_or_else(|panic| std::panic::resume_unwind(panic))
            })
            .collect()
    });
    let mut outer = Sha256::new();
    for (name, digest) in layer.files().iter().zip(&files) {
        outer.update(name.as_bytes());
        outer.update([0u8]);
        match digest {
            Some(d) => outer.update(d),
            // Recorded as a distinct value, so a deleted file cannot hash the
            // same as one that was never part of the layer.
            None => outer.update(b"absent"),
        }
        outer.update([0u8]);
    }
    files
        .iter()
        .any(Option::is_some)
        .then(|| format!("{:x}", outer.finalize())[..16].to_string())
}

/// What the recorded digest says about a layer's bytes.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ContentState {
    /// The layer's files hash to the digest recorded beside them.
    Match,
    /// They do not. The library changed after it was stamped.
    Mismatch { recorded: String, found: String },
    /// No digest was recorded. Libraries built before digests existed read this
    /// way, so it is reported but never blocks — a rebuild is what adds one.
    NotRecorded,
    /// The layer owns no files here.
    Absent,
}

/// Re-derive `layer`'s digest in `dir` and compare it against the recorded one.
pub fn read_layer_content(dir: &Path, layer: DataLayer) -> ContentState {
    let Some(found) = layer_content_digest(dir, layer) else {
        return ContentState::Absent;
    };
    let body = std::fs::read_to_string(dir.join(DATA_STAMP_FILE)).unwrap_or_default();
    match read_stamp_key(&body, layer.digest_key()) {
        None => ContentState::NotRecorded,
        Some(recorded) if recorded == found => ContentState::Match,
        Some(recorded) => ContentState::Mismatch { recorded, found },
    }
}

/// Gate a transport run on the layers it is about to read.
///
/// The viewer refuses a physics job whose library the code has disowned
/// (`require_current_data`); until now the CLI would transport against the same
/// library without a word, which is how a two-day-old `hadronic.h5` once read as
/// a physics regression. This is that gate for the command line.
///
/// It checks only the layers named, because that is what the run actually reads:
/// `srtc run` is 1D and touches pointwise alone, so a stale multigroup file is
/// none of its business. That is deliberately narrower than the viewer's
/// aggregate rule — a run is blocked by data it would have used, not by data
/// sitting next to it.
///
/// Two independent readings, and both must pass: the source digest (was this
/// built by this code?) and the content digest (is this still that data?).
///
/// Only a positive mismatch refuses. A layer carrying no recorded version, or no
/// recorded digest, is reported and allowed — `cargo build` writes the
/// `data/processed` root without stamping it, so refusing the unstamped would
/// refuse the repo's own build output and every stock deck in `examples/`.
/// Where a library's pointwise tables came from, as recorded beside them by
/// `srtc-data` (see `srtc_data::POINTWISE_PROVIDER_FILE`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PointwiseProvider {
    /// Synthesized from an evaluated nuclear data store. The label names which.
    Evaluated(String),
    /// `data/xs_sample` seeds plus the enabled manifest sources named here.
    Manifest(String),
    /// `data/xs_sample` ONLY — an engineering fixture, not physics.
    Seed,
    /// No provider recorded. Predates the marker, or the file was removed.
    Unknown,
}

/// Read what produced the pointwise tables in `dir`.
pub fn read_pointwise_provider(dir: &Path) -> PointwiseProvider {
    let Ok(body) = std::fs::read_to_string(dir.join(srtc_data::POINTWISE_PROVIDER_FILE)) else {
        return PointwiseProvider::Unknown;
    };
    let detail = read_stamp_key(&body, "pointwise_source").unwrap_or_default();
    match read_stamp_key(&body, "pointwise_provider").as_deref() {
        Some("evaluated") => PointwiseProvider::Evaluated(detail),
        Some("manifest") => PointwiseProvider::Manifest(detail),
        Some(p) if p == srtc_data::PROVIDER_SEED => PointwiseProvider::Seed,
        _ => PointwiseProvider::Unknown,
    }
}

/// Say so, unmissably, when a run is about to transport on engineering seed data.
///
/// `cargo build` populates the `data/processed` ROOT from the `data/xs_sample`
/// CSVs, which exist so the build pipeline has something to chew on before any
/// evaluated library is present. The result is a structurally valid HDF5 library
/// that produces plausible-looking numbers from fixture cross sections. Nothing
/// used to distinguish it at run time, so a fresh clone could transport on it and
/// report the answer as physics.
///
/// This warns rather than refuses, for the same reason [`require_current_layers`]
/// tolerates an unstamped library: refusing would refuse the repository's own
/// build output and every stock deck in `examples/`. The viewer, whose data
/// volume can always be reloaded, refuses instead.
fn warn_if_seed_pointwise(dir: &Path) {
    if read_pointwise_provider(dir) != PointwiseProvider::Seed {
        return;
    }
    // Built line by line: a `\n\` continuation inside one literal strips the
    // next line's indentation, so the banner would print flush-left.
    let rule = "=".repeat(76);
    let lines = [
        String::new(),
        rule.clone(),
        "[data] WARNING: THESE ARE NOT EVALUATED NUCLEAR DATA.".to_string(),
        String::new(),
        "The pointwise library in".to_string(),
        format!("    {}", dir.display()),
        "was built from the engineering seed tables in data/xs_sample/ alone. They".to_string(),
        "exist so the build pipeline has something to run on before any evaluated".to_string(),
        "library is present. Cross sections and stopping powers taken from them are".to_string(),
        "fixtures: a run will finish and print numbers, and those numbers are NOT".to_string(),
        "PHYSICAL. Do not quote, plot or compare them.".to_string(),
        String::new(),
        "To build a real library (~1 minute; downloads a small evaluated subset):".to_string(),
        "    ./scripts/fetch_physics_data.sh".to_string(),
        "then point the run at data/processed/jendl-5 (the stock examples already do).".to_string(),
        rule,
        String::new(),
    ];
    eprintln!("{}", lines.join("\n"));
}

/// Name the evaluated nuclear data a run is about to use, with the citation its
/// evaluator asks for (JENDL-5: JAEA's requested reference), and any evaluations
/// the library took from another library. One stderr line per run start; the
/// provider file written by `srtc-data` is the source.
fn note_nuclear_data(dir: &Path) {
    let PointwiseProvider::Evaluated(source) = read_pointwise_provider(dir) else {
        return;
    };
    let body =
        std::fs::read_to_string(dir.join(srtc_data::POINTWISE_PROVIDER_FILE)).unwrap_or_default();
    let citation = read_stamp_key(&body, "nuclear_data_citation")
        .map(|c| c.replace("\\\"", "\""))
        .unwrap_or_else(|| {
            if source.to_ascii_lowercase().contains("jendl") {
                srtc_data::endf_catalog::JENDL5_CITATION.to_string()
            } else {
                "see THIRD_PARTY.md".to_string()
            }
        });
    eprintln!("[data] nuclear data: {source} — cite: {citation}");
    if srtc_data::library_omits_neutrons(dir) {
        eprintln!(
            "[data] CHARGED-PARTICLE LIBRARY: no neutron data. Neutrons made by proton \
             reactions are not transported and their dose is NOT included (about 0.2% of \
             trapped-proton dose behind 10 g/cm² Al, 2.5% behind 50). For neutron \
             environments, thick shielding or neutron SEE/DDD, build the full library: \
             ./scripts/fetch_physics_data.sh --neutrons"
        );
    }
    if let Some(fallbacks) = read_stamp_key(&body, "fallback_evaluations") {
        let list = fallbacks.trim_matches(|c| c == '[' || c == ']').trim();
        if !list.is_empty() {
            eprintln!("[data] evaluations not in {source}: {list}");
        }
    }
}

pub fn require_current_layers(dir: &Path, needed: &[DataLayer]) -> Result<()> {
    // Independent of the version/digest readings: a library can be perfectly
    // current and stamped and still contain nothing but seed fixtures.
    if needed.contains(&DataLayer::Pointwise) {
        warn_if_seed_pointwise(dir);
        note_nuclear_data(dir);
    }
    // No expected version means this binary was built without the source tree,
    // so there is nothing to compare against and nothing to refuse on.
    let Some(layers) = read_data_layers(dir) else {
        return Ok(());
    };
    for (layer, state) in layers {
        if !needed.contains(&layer) {
            continue;
        }
        let complaint = match &state {
            LayerState::Stale { found } => Some(format!(
                "was built by cross-section code {found}, but this srtc is {}",
                xs_source_version()
            )),
            // Deliberately NOT a refusal, and this is the case that decides it:
            // `cargo build` populates the `data/processed` ROOT and stamps
            // nothing, so every stock deck in examples/ resolves to an unstamped
            // library. Refusing those would refuse the repo's own build output.
            // The viewer makes the OPPOSITE call and is right to: it refuses an
            // unstamped library, because a deployment whose data volume was never
            // reloaded once reported an air geometry's dose after transporting it
            // as aluminium. A container's volume can always be reloaded and
            // stamped; a source checkout's `data/processed` root cannot be, short
            // of a full pointwise rebuild. Different libraries, different call.
            LayerState::Unstamped => {
                eprintln!(
                    "[data] note: the {} layer in {} carries no recorded version, \
                     so it cannot be checked against this build. Rebuilding it \
                     with `{}` is what records one.",
                    layer.name(),
                    dir.display(),
                    layer.rebuild_command(dir),
                );
                None
            }
            LayerState::Current | LayerState::Absent => None,
        };
        if let Some(complaint) = complaint {
            anyhow::bail!(
                "this run reads the {} layer in {}, and it {complaint}.\n\
                 That layer feeds {}. Rebuild it with:\n    {}\n\
                 or pass --allow-stale-data to transport against it anyway.",
                layer.name(),
                dir.display(),
                layer.read_by(),
                layer.rebuild_command(dir),
            );
        }
        if let ContentState::Mismatch { recorded, found } = read_layer_content(dir, layer) {
            anyhow::bail!(
                "the {} layer in {} has changed since it was stamped: its files \
                 hash to {found}, but {recorded} was recorded beside them. The \
                 stamp describes data this directory no longer holds, which a \
                 partial or interrupted build leaves behind. Rebuild it with:\n    \
                 {}\nor pass --allow-stale-data to transport against it anyway.",
                layer.name(),
                dir.display(),
                layer.rebuild_command(dir),
            );
        }
    }
    Ok(())
}

/// What a library directory's stamp says about one layer, relative to this build.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum LayerState {
    /// The layer's files are not in this directory at all.
    Absent,
    /// Present and stamped with the version this build expects.
    Current,
    /// Present, but produced by different cross-section code.
    Stale { found: String },
    /// Present with no recorded version. Unverifiable, which at the point of use
    /// is indistinguishable from wrong.
    Unstamped,
}

impl LayerState {
    /// True when this layer may be transported against.
    pub fn usable(&self) -> bool {
        matches!(self, LayerState::Current | LayerState::Absent)
    }
}

impl DataLayer {
    /// Human name, as it appears in the stamp and in operator-facing messages.
    pub fn name(self) -> &'static str {
        match self {
            DataLayer::Pointwise => "pointwise",
            DataLayer::Multigroup => "multigroup",
        }
    }

    /// The transport stacks that read this layer — what a stale layer blocks.
    ///
    /// The pointwise entry names 3D as well, because a 3D run loads these tables
    /// for its volumetric dose and LET tallies even though it transports on the
    /// multigroup operator. Reading it as "1D only" understates what a stale
    /// pointwise layer costs.
    pub fn read_by(self) -> &'static str {
        match self {
            DataLayer::Pointwise => {
                "1D forward MC, and the dose/LET tallies of 3D forward + adjoint MC"
            }
            DataLayer::Multigroup => "3D forward MC and 3D adjoint MC",
        }
    }

    /// The `srtc data` subcommand that rebuilds this layer, formatted for `out_dir`.
    ///
    /// Both take `--merge` semantics for granted: `build-multigroup` merges by
    /// default and, when the stamp is stale, rebuilds every material the stamp has
    /// disowned rather than reusing it. Passing a small `--materials` set is
    /// therefore enough to recover a whole disowned library.
    pub fn rebuild_command(self, out_dir: &Path) -> String {
        match self {
            DataLayer::Pointwise => format!(
                "srtc data process-run --materials Al,Si --out {}",
                out_dir.display()
            ),
            DataLayer::Multigroup => format!(
                "srtc data build-multigroup --materials Al,Si --out {}",
                out_dir.display()
            ),
        }
    }

    pub fn all() -> [DataLayer; 2] {
        DataLayer::ALL
    }
}

/// Read a library directory's stamp and report each layer against this build.
///
/// This is the read side of [`write_data_stamp_layers`], and the only place the
/// legacy fallback is spelled out: a stamp written before per-layer keys existed
/// carried only `xs_source_version`, and it claimed to cover the whole directory —
/// so that is what it is read as.
///
/// Returns `None` when this build has no expected version (built without the source
/// tree), because then there is nothing to compare against.
pub fn read_data_layers(dir: &Path) -> Option<Vec<(DataLayer, LayerState)>> {
    let expected = match xs_source_version() {
        "unknown" | "" => return None,
        v => v,
    };
    let body = std::fs::read_to_string(dir.join(DATA_STAMP_FILE)).unwrap_or_default();
    let legacy = read_stamp_key(&body, "xs_source_version");
    Some(
        DataLayer::ALL
            .into_iter()
            .map(|layer| {
                let state = if !dir.join(layer.witness()).is_file() {
                    LayerState::Absent
                } else {
                    match read_stamp_key(&body, layer.key()).or_else(|| legacy.clone()) {
                        Some(v) if v == expected => LayerState::Current,
                        Some(found) => LayerState::Stale { found },
                        None => LayerState::Unstamped,
                    }
                };
                (layer, state)
            })
            .collect(),
    )
}

/// Read one `key = "value"` entry out of a stamp file body.
fn read_stamp_key(body: &str, key: &str) -> Option<String> {
    body.lines()
        .filter(|l| !l.trim_start().starts_with('#'))
        .filter_map(|l| l.split_once('='))
        .find(|(k, _)| k.trim() == key)
        .map(|(_, v)| v.trim().trim_matches('"').to_string())
}

/// Seconds since the Unix epoch, or `0` if the clock is before the epoch.
fn now_unix() -> u64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0)
}

/// Leading comment line for generated CSV files, e.g.
/// `# srtc_commit=1a2b3c4d generated_unix=1700000000`.
///
/// CSV readers in this crate skip `#`-prefixed lines (see [`csv_reader`]).
pub fn provenance_comment() -> String {
    format!(
        "# srtc_commit={} generated_unix={}",
        git_commit(),
        now_unix()
    )
}

/// One-line italic Markdown subtitle for generated `.md` reports.
pub fn provenance_md() -> String {
    format!(
        "_Generated by SRTC commit `{}` (unix {})._",
        git_commit(),
        now_unix()
    )
}

/// A [`csv::Reader`] builder configured to skip `#` provenance/comment lines, so
/// stamped CSVs remain machine-readable. Use this in place of `csv::Reader::from_*`
/// when re-reading files that may carry a provenance header.
pub fn csv_reader_builder() -> csv::ReaderBuilder {
    let mut builder = csv::ReaderBuilder::new();
    builder.comment(Some(b'#'));
    builder
}

/// Create a CSV file stamped with a leading `#` provenance comment, returning a
/// [`csv::Writer`] positioned to write the header/records after it. Drop-in for
/// `csv::Writer::from_path`. Readers should use [`csv_reader_builder`] (or set
/// `.comment(Some(b'#'))`) to skip the provenance line.
pub fn csv_writer(path: impl AsRef<Path>) -> Result<csv::Writer<File>> {
    let path = path.as_ref();
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)
                .with_context(|| format!("creating {}", parent.display()))?;
        }
    }
    let mut file =
        File::create(path).with_context(|| format!("creating CSV {}", path.display()))?;
    writeln!(file, "{}", provenance_comment())
        .with_context(|| format!("writing provenance to {}", path.display()))?;
    Ok(csv::Writer::from_writer(file))
}

/// Stamp a full CSV/Markdown file body with provenance. For `.md` files the
/// Markdown subtitle is prepended; otherwise a `#` comment line is prepended.
pub fn stamp(path: impl AsRef<Path>, body: impl AsRef<str>) -> String {
    let is_md = path
        .as_ref()
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("md"));
    if is_md {
        format!("{}\n\n{}", provenance_md(), body.as_ref())
    } else {
        format!("{}\n{}", provenance_comment(), body.as_ref())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn comment_line_is_hash_prefixed() {
        assert!(provenance_comment().starts_with("# srtc_commit="));
    }

    #[test]
    fn git_commit_is_non_empty() {
        assert!(!git_commit().is_empty());
    }

    fn read_key(dir: &Path, key: &str) -> Option<String> {
        read_stamp_key(
            &std::fs::read_to_string(dir.join(DATA_STAMP_FILE)).ok()?,
            key,
        )
    }

    /// Both layers present and both just built: the aggregate may claim current.
    #[test]
    fn full_rebuild_stamps_current() {
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(dir.path().join("hadronic.h5"), b"x").unwrap();
        std::fs::write(dir.path().join("multigroup_coupled.h5"), b"x").unwrap();
        write_data_stamp(dir.path());

        let current = xs_source_version();
        assert_eq!(
            read_key(dir.path(), "xs_source_version").as_deref(),
            Some(current)
        );
        assert_eq!(
            read_key(dir.path(), "pointwise_version").as_deref(),
            Some(current)
        );
        assert_eq!(
            read_key(dir.path(), "multigroup_version").as_deref(),
            Some(current)
        );
    }

    /// The regression this exists for: rebuilding multigroup beside untouched
    /// pointwise tables must NOT certify the whole directory as current. The old
    /// directory-level stamp did exactly that, and the 1D forward stack then read
    /// old-code `hadronic.h5` behind a `data_status: current` banner.
    #[test]
    fn multigroup_rebuild_does_not_certify_stale_pointwise() {
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(dir.path().join("hadronic.h5"), b"x").unwrap();
        std::fs::write(dir.path().join("multigroup_coupled.h5"), b"x").unwrap();
        // A pre-layer stamp from older cross-section code.
        std::fs::write(
            dir.path().join(DATA_STAMP_FILE),
            "xs_source_version = \"9203524bf05c74d9\"\n",
        )
        .unwrap();

        write_data_stamp_layer(dir.path(), DataLayer::Multigroup);

        let current = xs_source_version();
        assert_eq!(
            read_key(dir.path(), "multigroup_version").as_deref(),
            Some(current),
            "the layer that was rebuilt is current"
        );
        assert_eq!(
            read_key(dir.path(), "pointwise_version").as_deref(),
            Some("9203524bf05c74d9"),
            "the untouched layer keeps the version it was actually built from"
        );
        assert_eq!(
            read_key(dir.path(), "xs_source_version").as_deref(),
            Some("9203524bf05c74d9"),
            "the aggregate readers compare against must report the stale layer"
        );
    }

    /// Rebuilding the remaining layer clears the aggregate.
    #[test]
    fn stamping_both_layers_in_turn_reaches_current() {
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(dir.path().join("hadronic.h5"), b"x").unwrap();
        std::fs::write(dir.path().join("multigroup_coupled.h5"), b"x").unwrap();
        std::fs::write(
            dir.path().join(DATA_STAMP_FILE),
            "xs_source_version = \"9203524bf05c74d9\"\n",
        )
        .unwrap();

        write_data_stamp_layer(dir.path(), DataLayer::Multigroup);
        assert_ne!(
            read_key(dir.path(), "xs_source_version").as_deref(),
            Some(xs_source_version())
        );
        write_data_stamp_layer(dir.path(), DataLayer::Pointwise);
        assert_eq!(
            read_key(dir.path(), "xs_source_version").as_deref(),
            Some(xs_source_version()),
            "both layers rebuilt -> aggregate is current"
        );
    }

    /// A layer that is absent from the directory cannot hold the aggregate back:
    /// a multigroup-only library is legitimately current after a multigroup build.
    #[test]
    fn absent_layer_is_not_counted() {
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(dir.path().join("multigroup_coupled.h5"), b"x").unwrap();
        write_data_stamp_layer(dir.path(), DataLayer::Multigroup);
        assert_eq!(
            read_key(dir.path(), "xs_source_version").as_deref(),
            Some(xs_source_version())
        );
    }

    /// A present layer with no recorded version is unverifiable, which at the point
    /// of use is indistinguishable from wrong.
    #[test]
    fn unversioned_present_layer_blocks_current() {
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(dir.path().join("hadronic.h5"), b"x").unwrap();
        std::fs::write(dir.path().join("multigroup_coupled.h5"), b"x").unwrap();
        // No stamp at all: pointwise has no provenance.
        write_data_stamp_layer(dir.path(), DataLayer::Multigroup);
        assert_eq!(
            read_key(dir.path(), "xs_source_version").as_deref(),
            Some("unknown")
        );
    }

    #[test]
    fn stamp_key_ignores_comments() {
        let body = "# xs_source_version = \"commented\"\nxs_source_version = \"real\"\n";
        assert_eq!(
            read_stamp_key(body, "xs_source_version").as_deref(),
            Some("real")
        );
        assert_eq!(read_stamp_key(body, "absent"), None);
    }
    /// The digest must describe the layer's own bytes, and nothing else's.
    #[test]
    fn a_layers_digest_tracks_its_own_files() {
        let dir = tempfile::tempdir().unwrap();
        let mg = dir.path().join("multigroup_coupled.h5");
        std::fs::write(&mg, b"operator v1").unwrap();

        let first = layer_content_digest(dir.path(), DataLayer::Multigroup).unwrap();
        assert_eq!(
            layer_content_digest(dir.path(), DataLayer::Multigroup).as_deref(),
            Some(first.as_str()),
            "the digest must be stable for unchanged bytes"
        );

        // A pointwise file appearing beside it says nothing about multigroup.
        std::fs::write(dir.path().join("hadronic.h5"), b"reactions").unwrap();
        assert_eq!(
            layer_content_digest(dir.path(), DataLayer::Multigroup).as_deref(),
            Some(first.as_str()),
            "multigroup's digest must not move when a pointwise file lands"
        );

        std::fs::write(&mg, b"operator v2").unwrap();
        assert_ne!(
            layer_content_digest(dir.path(), DataLayer::Multigroup).unwrap(),
            first,
            "an edited file must change the digest"
        );

        // A layer with no files here describes nothing, rather than hashing empty.
        let bare = tempfile::tempdir().unwrap();
        assert_eq!(
            layer_content_digest(bare.path(), DataLayer::Multigroup),
            None
        );
    }

    /// A deleted file must not hash the same as one that was never in the layer.
    #[test]
    fn a_removed_file_changes_the_digest() {
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(dir.path().join("hadronic.h5"), b"reactions").unwrap();
        std::fs::write(dir.path().join("materials.h5"), b"materials").unwrap();
        let both = layer_content_digest(dir.path(), DataLayer::Pointwise).unwrap();

        std::fs::remove_file(dir.path().join("materials.h5")).unwrap();
        let one = layer_content_digest(dir.path(), DataLayer::Pointwise).unwrap();
        assert_ne!(both, one, "losing a file must be visible in the digest");
    }

    /// The reading that the source-version stamp cannot make: the code that built
    /// the library is unchanged, but the library is not the one it built.
    #[test]
    fn content_state_catches_a_library_edited_after_stamping() {
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(dir.path().join("multigroup_coupled.h5"), b"operator v1").unwrap();
        write_data_stamp_layer(dir.path(), DataLayer::Multigroup);
        assert_eq!(
            read_layer_content(dir.path(), DataLayer::Multigroup),
            ContentState::Match,
            "a freshly stamped library must verify against its own stamp"
        );

        // A truncated or half-rewritten file — what an interrupted build leaves.
        std::fs::write(
            dir.path().join("multigroup_coupled.h5"),
            b"operator v1 (trunc",
        )
        .unwrap();
        let state = read_layer_content(dir.path(), DataLayer::Multigroup);
        assert!(
            matches!(state, ContentState::Mismatch { .. }),
            "an edited library must not verify: {state:?}"
        );

        // Older libraries carry no digest at all, and must stay usable: a rebuild
        // is what adds one, so blocking on its absence would block everything.
        let old = tempfile::tempdir().unwrap();
        std::fs::write(old.path().join("multigroup_coupled.h5"), b"operator v1").unwrap();
        std::fs::write(
            old.path().join(DATA_STAMP_FILE),
            format!("xs_source_version = \"{}\"\n", xs_source_version()),
        )
        .unwrap();
        assert_eq!(
            read_layer_content(old.path(), DataLayer::Multigroup),
            ContentState::NotRecorded
        );
    }

    /// The gate checks the layers a run reads, and only those.
    #[test]
    fn the_gate_blocks_only_the_layers_a_run_reads() {
        // Nothing to compare against means nothing to refuse on, and the whole
        // gate is inert — including these assertions, so skip rather than lie.
        if matches!(xs_source_version(), "unknown" | "") {
            crate::testsupport::note_skip("this build has no cross-section source version");
            return;
        }
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(dir.path().join("multigroup_coupled.h5"), b"operator").unwrap();
        std::fs::write(dir.path().join("hadronic.h5"), b"reactions").unwrap();
        std::fs::write(
            dir.path().join(DATA_STAMP_FILE),
            format!(
                "xs_source_version = \"disowned0000000\"\n\
                 pointwise_version = \"disowned0000000\"\n\
                 multigroup_version = \"{}\"\n",
                xs_source_version()
            ),
        )
        .unwrap();

        // A 3D-only reader is untouched by a stale pointwise layer beside it.
        assert!(
            require_current_layers(dir.path(), &[DataLayer::Multigroup]).is_ok(),
            "a current multigroup layer must not be blocked by a stale neighbour"
        );

        let err = require_current_layers(dir.path(), &[DataLayer::Pointwise])
            .expect_err("a stale pointwise layer must block a run that reads it");
        let msg = format!("{err:#}");
        assert!(
            msg.contains("pointwise"),
            "message must name the layer: {msg}"
        );
        assert!(
            msg.contains("process-run"),
            "message must name the rebuild command: {msg}"
        );
    }

    /// The digest is one algorithm spelled twice: `srtc` writes it into the stamp,
    /// the viewer re-derives it to check the library it is about to run against.
    /// Nothing links the two crates (viewer-server deliberately does not depend on
    /// srtc-rs), so this fixture is the contract between them — the identical test
    /// lives in `srtc_rs::provenance`, and both must produce these exact values.
    /// If you change how the digest is computed, both tests fail together and the
    /// stamp format has changed for every existing library.
    #[test]
    fn digest_matches_the_cross_crate_fixture() {
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(
            dir.path().join("multigroup_coupled.h5"),
            b"fixture operator bytes",
        )
        .unwrap();
        assert_eq!(
            layer_content_digest(dir.path(), DataLayer::Multigroup).as_deref(),
            Some("d3c407d62b4e6eae"),
            "multigroup digest drifted from the format srtc and the viewer share"
        );

        // A layer with two of its six files missing: the absent ones must still
        // take part, or a truncated library could hash like a complete one.
        let pw = tempfile::tempdir().unwrap();
        for (name, body) in [
            ("materials.h5", "m"),
            ("em_stopping.h5", "s"),
            ("em_photon.h5", "p"),
            ("hadronic.h5", "h"),
        ] {
            std::fs::write(pw.path().join(name), body).unwrap();
        }
        assert_eq!(
            layer_content_digest(pw.path(), DataLayer::Pointwise).as_deref(),
            Some("f7c19c5678421761"),
            "pointwise digest drifted from the format srtc and the viewer share"
        );
    }

    /// An unstamped layer must run, or the repo's own build output stops working.
    ///
    /// `cargo build` populates the `data/processed` ROOT and stamps nothing, and
    /// every stock deck in `examples/` resolves its data_dir there. A gate that
    /// treated "unverifiable" as "wrong" refused `srtc -i
    /// examples/fwd_transport/oltaris_al_si.deck` outright.
    #[test]
    fn the_gate_allows_a_library_that_was_never_stamped() {
        if matches!(xs_source_version(), "unknown" | "") {
            crate::testsupport::note_skip("this build has no cross-section source version");
            return;
        }
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(dir.path().join("hadronic.h5"), b"reactions").unwrap();
        // No data_version.toml at all — exactly what cargo build leaves.
        assert!(
            require_current_layers(dir.path(), &[DataLayer::Pointwise]).is_ok(),
            "an unstamped library must still transport"
        );
    }

    /// A library whose bytes drifted is refused even though its versions match.
    #[test]
    fn the_gate_blocks_a_library_that_no_longer_matches_its_digest() {
        if matches!(xs_source_version(), "unknown" | "") {
            crate::testsupport::note_skip("this build has no cross-section source version");
            return;
        }
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(dir.path().join("multigroup_coupled.h5"), b"operator v1").unwrap();
        write_data_stamp_layer(dir.path(), DataLayer::Multigroup);
        assert!(require_current_layers(dir.path(), &[DataLayer::Multigroup]).is_ok());

        std::fs::write(dir.path().join("multigroup_coupled.h5"), b"operator v2").unwrap();
        let err = require_current_layers(dir.path(), &[DataLayer::Multigroup])
            .expect_err("a library that changed after stamping must be refused");
        let msg = format!("{err:#}");
        assert!(
            msg.contains("changed since it was stamped"),
            "the message must say the data drifted, not that the code did: {msg}"
        );
    }
}
