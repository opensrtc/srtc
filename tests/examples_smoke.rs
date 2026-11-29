//! Every committed example must parse, and every path it names must exist.
//!
//! This is the gate for the class of breakage a user meets first and a
//! regression suite never sees: the README's own quick start pointed at
//! `data/processed/jendl-5`, a directory a fresh clone does not have, so the
//! first command anyone ran failed. Nothing caught it, because no test reads the
//! `examples/` tree.
//!
//! Deliberately split in two:
//!
//! - **Parsing and path resolution** need no physics library at all, so they
//!   assert unconditionally. A deck that names a spectrum CSV which is not there
//!   is broken whether or not anyone has built cross sections.
//! - **Actually transporting** needs a library, and only the Al/Si examples are
//!   covered by the minimal CI build, so that half is scoped and skippable.
//!
//! Paths in a config resolve relative to the config file (`docs/input-and-output.md`),
//! which is itself a rule worth pinning: it is what lets `examples/` be committed
//! with relative paths and still work from the repository root.

use std::path::{Path, PathBuf};

const DATA_DIR: &str = "data/processed/jendl-5";

/// Every TOML or `.deck` input under `examples/`, recursively.
fn example_configs() -> Vec<PathBuf> {
    fn walk(dir: &Path, out: &mut Vec<PathBuf>) {
        let Ok(entries) = std::fs::read_dir(dir) else {
            return;
        };
        for e in entries.flatten() {
            let p = e.path();
            if p.is_dir() {
                walk(&p, out);
            } else if matches!(
                p.extension().and_then(|s| s.to_str()),
                Some("toml") | Some("deck")
            ) {
                out.push(p);
            }
        }
    }
    let mut out = Vec::new();
    walk(Path::new("examples"), &mut out);
    out.sort();
    out
}

#[test]
fn the_examples_directory_is_not_empty() {
    let configs = example_configs();
    assert!(
        configs.len() >= 20,
        "found only {} example configs; the walk is broken or examples/ was gutted",
        configs.len()
    );
}

/// Which loader an example belongs to.
///
/// The two transport stacks take different config schemas and different loaders:
/// `srtc run` reads the 1D/raytrace schema, `srtc mc3d` and `srtc detector-report`
/// read the 3D one. An example is well-formed if EITHER accepts it; it is broken
/// only if neither does.
enum Parsed {
    OneD(Box<srtc_rs::io::SimulationConfig>),
    ThreeD(Box<srtc_rs::mc3d::config::TransportConfig>),
}

fn parse_example(path: &Path) -> Result<Parsed, String> {
    let one_d = match srtc_rs::io::read_config(path) {
        Ok(cfg) => return Ok(Parsed::OneD(Box::new(cfg))),
        Err(e) => e,
    };
    match srtc_rs::mc3d::config::TransportConfig::from_file(path) {
        Ok(cfg) => Ok(Parsed::ThreeD(Box::new(cfg))),
        // Both errors, because which loader SHOULD have accepted it is the first
        // thing anyone reading the failure needs to work out.
        Err(three_d) => Err(format!(
            "neither loader accepts it.\n      as 1D: {one_d:#}\n      as 3D: {three_d}"
        )),
    }
}

/// Parse every example. A config that does not parse cannot be run by anyone.
#[test]
fn every_example_parses() {
    let mut failures = Vec::new();
    for path in example_configs() {
        if let Err(e) = parse_example(&path) {
            failures.push(format!("{}: {e}", path.display()));
        }
    }
    assert!(
        failures.is_empty(),
        "{} of the committed examples do not parse:\n  {}",
        failures.len(),
        failures.join("\n  ")
    );
}

/// Every file an example names must be present, and resolved relative to the
/// config rather than to the working directory.
#[test]
fn every_example_resolves_the_files_it_names() {
    let mut failures = Vec::new();
    for path in example_configs() {
        let cfg = match parse_example(&path) {
            // Paths in the 3D schema are repository-root relative, not
            // config-relative, so they are checked separately below.
            Ok(Parsed::ThreeD(cfg)) => {
                for (field, p) in [
                    ("geometry_path", &cfg.geometry_path),
                    ("output_path", &cfg.output_path),
                ] {
                    if p.is_absolute() {
                        failures.push(format!(
                            "{}: {field} {} is absolute; committed examples must be relative",
                            path.display(),
                            p.display()
                        ));
                    }
                }
                // The geometry deck is committed alongside, so unlike the
                // gitignored physics library it must actually be present.
                if !cfg.geometry_path.as_os_str().is_empty() && !cfg.geometry_path.is_file() {
                    failures.push(format!(
                        "{}: geometry_path {} does not exist",
                        path.display(),
                        cfg.geometry_path.display()
                    ));
                }
                continue;
            }
            Ok(Parsed::OneD(cfg)) => cfg,
            Err(_) => continue, // reported by every_example_parses
        };
        // `read_config` has ALREADY resolved spectrum_csv and data_dir relative to
        // the config file (docs/input-and-output.md), so these are usable as they
        // come back -- which is itself the behaviour being pinned.
        let spectrum = cfg.source.spectrum_csv.trim().to_string();
        if !spectrum.is_empty() && !Path::new(&spectrum).is_file() {
            failures.push(format!(
                "{}: spectrum_csv {spectrum} does not exist (resolved from the config's own directory)",
                path.display(),
            ));
        }

        // data_dir is the physics library, which is gitignored: its ABSENCE on a
        // clean clone is expected and not a failure. What IS a failure is a
        // committed example carrying an absolute path -- one machine's layout
        // leaking into the repository. Checked against the file's own text,
        // since the loader resolves the value before returning it.
        let text = std::fs::read_to_string(&path).unwrap_or_default();
        for line in text.lines() {
            let line = line.trim();
            if line.starts_with('#') || line.starts_with("c ") {
                continue;
            }
            if let Some((key, value)) = line.split_once('=') {
                let key = key
                    .trim()
                    .trim_start_matches(|c: char| !c.is_alphanumeric());
                if !matches!(key, "data_dir" | "spectrum_csv" | "DATA_DIR" | "SPECTRUM") {
                    continue;
                }
                let value = value.trim().trim_matches('"');
                if value.starts_with('/') || value.contains(":\\") {
                    failures.push(format!(
                        "{}: {key} = {value} is an absolute path; committed examples must be relative",
                        path.display(),
                    ));
                }
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} committed example(s) name files that are not there:\n  {}",
        failures.len(),
        failures.join("\n  ")
    );
}

/// The README's quick start, run for real at trivial statistics.
///
/// Whatever else changes, the first command a new user types has to work.
#[test]
fn the_readme_quick_start_runs() {
    let config = Path::new("examples/fwd_transport/oltaris_al_si.toml");
    assert!(config.is_file(), "{} is missing", config.display());

    if !Path::new(DATA_DIR).join("em_stopping.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("physics libraries ({DATA_DIR}) unavailable"));
        return;
    }

    let cfg = srtc_rs::io::read_config(config).expect("read the quick-start config");
    let engine = srtc_rs::transport::TransportEngine::new(cfg).expect("TransportEngine::new");
    let run = engine
        .run(srtc_rs::transport::RunRequest::new(
            1.0,
            64,
            srtc_rs::io::HistorySamplingMode::FixedPerBin,
            1,
        ))
        .expect("the quick-start run");
    assert!(
        run.dose_rad_day.is_finite() && run.dose_rad_day > 0.0,
        "quick start produced dose {}",
        run.dose_rad_day
    );
}
