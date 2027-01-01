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

/// The paths a 1D config names, as (upper-case key, value): `data_dir = "x"` in
/// TOML, and `DATA_DIR=x` or `FILE=x` anywhere on a `.deck` card.
fn named_paths(text: &str) -> Vec<(String, String)> {
    let mut out = Vec::new();
    for line in text.lines().map(str::trim) {
        if line.starts_with('#') || line.starts_with("c ") {
            continue;
        }
        let toml = line
            .split_once('=')
            .filter(|(key, _)| !key.trim().contains(' '));
        let cards = line.split_whitespace().filter_map(|t| t.split_once('='));
        for (key, value) in toml.into_iter().chain(cards) {
            let key = key.trim().to_ascii_uppercase();
            let value = value.trim().trim_matches('"');
            if matches!(key.as_str(), "DATA_DIR" | "SPECTRUM_CSV" | "FILE") && !value.is_empty() {
                let pair = (key, value.to_string());
                if !out.contains(&pair) {
                    out.push(pair);
                }
            }
        }
    }
    out
}

#[test]
fn named_paths_are_found_in_toml_and_on_deck_cards() {
    let pair = |k: &str, v: &str| (k.to_string(), v.to_string());
    assert_eq!(
        named_paths(
            "# DATA_DIR=/commented\ndata_dir = \"/opt/lib\"\nspectrum_csv=\"a.csv\"\n\
             PHYSICS DATA_DIR=/data STOPPING=TOTAL\nRAYTRACE_CURVE NAME=X FILE=c/x.csv\n"
        ),
        [
            pair("DATA_DIR", "/opt/lib"),
            pair("SPECTRUM_CSV", "a.csv"),
            pair("DATA_DIR", "/data"),
            pair("FILE", "c/x.csv"),
        ]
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
                if let Some(p) = cfg
                    .forward_source
                    .as_ref()
                    .and_then(|f| f.fluence_file.as_ref())
                {
                    if p.is_absolute() || !p.is_file() {
                        failures.push(format!(
                            "{}: fluence_file {} is absolute or does not exist",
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

        // The file's own text, since the loader resolves a path before
        // returning it. data_dir is the physics library, which is gitignored:
        // its ABSENCE on a clean clone is expected, an absolute path is not.
        // Every other file named must be there.
        let text = std::fs::read_to_string(&path).unwrap_or_default();
        for (key, value) in named_paths(&text) {
            if value.starts_with('/') || value.contains(":\\") {
                failures.push(format!(
                    "{}: {key} = {value} is an absolute path; committed examples must be relative",
                    path.display(),
                ));
                continue;
            }
            // An import's artifact is gitignored; the CAD file it is made from is not.
            let file = path.parent().unwrap().join(&value);
            let there = match value.strip_suffix(".geo/geometry.h5") {
                Some(stem) => ["step", "stp", "igs"].iter().any(|ext| {
                    path.parent()
                        .unwrap()
                        .join(format!("{stem}.{ext}"))
                        .is_file()
                }),
                None => file.is_file(),
            };
            if key != "DATA_DIR" && !there {
                failures.push(format!("{}: {key} {value} does not exist", path.display()));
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

/// Every source spectrum of a 1D example must carry particles: a spectrum that
/// integrates to zero stops the run before transport. The heavy-ion example
/// shipped that way, each differential spectrum being a single energy point
/// (#112). Needs no physics library.
#[test]
fn every_1d_example_has_a_source_to_run() {
    let mut failures = Vec::new();
    let mut checked = 0;
    for path in example_configs() {
        let Ok(Parsed::OneD(cfg)) = parse_example(&path) else {
            continue;
        };
        let specs = match cfg.source.particle_sources() {
            Ok(specs) => specs,
            Err(e) => {
                failures.push(format!("{}: {e:#}", path.display()));
                continue;
            }
        };
        for spec in specs {
            checked += 1;
            match srtc_rs::io::Spectrum::from_spec(&spec) {
                Ok(spectrum) if spectrum.integral() > 0.0 => {}
                Ok(_) => failures.push(format!(
                    "{}: the {} spectrum integrates to zero",
                    path.display(),
                    spec.particle
                )),
                Err(e) => failures.push(format!(
                    "{}: {} spectrum: {e:#}",
                    path.display(),
                    spec.particle
                )),
            }
        }
    }
    assert!(
        checked >= 10,
        "only {checked} source spectra found in the 1D examples"
    );
    assert!(
        failures.is_empty(),
        "{} example source(s) cannot be run:\n  {}",
        failures.len(),
        failures.join("\n  ")
    );
}

/// The heavy-ion example, run for real at trivial statistics: five primaries
/// through the PROTON, ALPHA, named-ion and generic ION cards (#112).
#[test]
fn the_heavy_ion_example_runs() {
    let config = Path::new("examples/fwd_transport/gcr_heavy_ions.deck");
    let mut cfg = srtc_rs::io::read_config(config).expect("read the heavy-ion example");
    // The deck names the seed library `cargo build` writes; where only an
    // evaluated one is present, run on that.
    if !Path::new(&cfg.physics.data_dir)
        .join("em_stopping.h5")
        .is_file()
    {
        cfg.physics.data_dir = DATA_DIR.to_string();
    }
    let primaries: Vec<String> = cfg
        .source
        .particle_sources()
        .expect("sources")
        .iter()
        .map(|spec| spec.particle.to_string())
        .collect();
    assert_eq!(primaries.len(), 5, "{primaries:?}");
    let data_dir = Path::new(&cfg.physics.data_dir);
    if !data_dir.join("em_stopping.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!(
            "physics libraries ({}) unavailable",
            data_dir.display()
        ));
        return;
    }
    let engine = srtc_rs::transport::TransportEngine::new(cfg).expect("TransportEngine::new");
    let run = engine
        .run(srtc_rs::transport::RunRequest::new(
            1.0,
            16,
            srtc_rs::io::HistorySamplingMode::FixedPerBin,
            1,
        ))
        .expect("the heavy-ion example run");
    // Each primary must reach the detector; protons alone give a positive total.
    let scored: Vec<String> = run
        .dose_rows
        .iter()
        .filter(|row| row.dose_rad.is_finite() && row.dose_rad > 0.0)
        .filter_map(|row| row.particle.map(|p| p.to_string()))
        .collect();
    println!("dose from {scored:?}");
    for primary in &primaries {
        assert!(
            scored.contains(primary),
            "no dose from {primary}; scored {scored:?}"
        );
    }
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

/// `srtc mc3d-batch` keeps the geometry and the library from one run to the next.
/// Each run must still be exactly what `srtc mc3d` gives alone, and a run on
/// another deck must not be handed the one before it.
#[cfg(feature = "geometry_3d")]
#[test]
fn a_batch_of_3d_runs_gives_what_each_gives_alone() {
    use std::process::Command;
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let lib = root.join(DATA_DIR);
    if !lib.join("multigroup_coupled.h5").is_file() || !lib.join("em_stopping.h5").is_file() {
        srtc_rs::testsupport::note_skip("mc3d-batch: no jendl-5 library");
        return;
    }
    let base = std::env::temp_dir().join(format!("srtc-mc3d-batch-{}", std::process::id()));
    // (shell thickness [cm], detector): two detectors on one deck, another deck,
    // then the first again.
    let runs = [(0.2, 1), (0.2, 2), (0.5, 1), (0.2, 1)];
    let write = |side: &str| -> Vec<PathBuf> {
        let one = |(k, &(cm, det)): (usize, &(f64, usize))| {
            let dir = base.join(side).join(k.to_string());
            std::fs::create_dir_all(&dir).unwrap();
            let deck = format!(
                "c Al shell\n1 SO 1.0\n2 SO {}\n3 SO 3.0\n10 0 -1 imp=1.0\n\
                 20 182 -2.6989 1 -2 imp=1.0\n25 0 2 -3 imp=1.0\n30 0 3 imp=0.0\n\
                 FC1 TYPE POINT 0 0 0\nFC2 TYPE POINT 0.5 0 0\n",
                1.0 + cm
            );
            std::fs::write(dir.join("geometry.mcnp"), deck).unwrap();
            let spectrum = "# Energy levels (MeV): 1.0 10.0 100.0\n# mjd,x,y,z,fluence\n\
                            57024.0,0.0,0.0,0.0,1.0e8,1.0e7,1.0e5\n";
            std::fs::write(dir.join("source.csv"), spectrum).unwrap();
            let config = format!(
                "mode = \"adjoint\"\nworkflow = \"pure_adjoint\"\nn_histories = 20\n\
                 source_sampling = \"fixed_per_bin\"\noutput_path = \"out.h5\"\n\
                 geometry_path = \"geometry.mcnp\"\nxs_path = \"{lib}\"\n\
                 source_path = \"{lib}\"\n[forward_source]\nregion_id = 2\n\
                 particle = \"proton\"\nfluence_file = \"source.csv\"\n\
                 transport_geometry = \"spherical_4pi\"\n[weight]\n\
                 region_importances = [1.0, 1.0, 1.0, 0.0]\n\
                 detector_response_material = \"silicon\"\ndetector_areal_g_cm2 = 0.0233\n\
                 adjoint_full_species = true\nadjoint_point_detector_id = {det}\n",
                lib = lib.display()
            );
            std::fs::write(dir.join("config.toml"), config).unwrap();
            dir
        };
        runs.iter().enumerate().map(one).collect()
    };
    let srtc = |cwd: &Path, args: &[&str]| -> String {
        let out = Command::new(env!("CARGO_BIN_EXE_srtc"))
            .current_dir(cwd)
            .args(args)
            .output()
            .expect("run srtc");
        let err = String::from_utf8_lossy(&out.stderr).into_owned();
        assert!(out.status.success(), "{args:?}: {err}");
        err
    };
    let tally = |dir: &PathBuf| std::fs::read_to_string(dir.join("tally.json")).unwrap();

    let alone = write("alone");
    for dir in &alone {
        let args = [
            "mc3d",
            "--config",
            "config.toml",
            "--tally-output",
            "tally.json",
        ];
        srtc(dir, &args);
    }
    let batch = write("batch");
    let log = srtc(
        &base,
        &["mc3d-batch", "batch/0", "batch/1", "batch/2", "batch/3"],
    );
    assert_eq!(log.matches("[mc3d-batch] run").count(), 8, "{log}");
    for (k, (a, b)) in alone.iter().zip(&batch).enumerate() {
        assert_eq!(tally(a), tally(b), "run {k}");
    }
    assert_ne!(tally(&batch[0]), tally(&batch[2]), "two decks, one answer");
    let _ = std::fs::remove_dir_all(&base);
}
