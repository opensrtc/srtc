//! Point detectors inside a very thin sheet: 5 cm x 5 cm x 1 um of aluminium.
//!
//! A sheet 50 000 times wider than it is thick is the geometry of a solar-cell
//! cover or a thermal blanket, and the one where a geometry kernel is most
//! likely to go wrong without saying so: surfaces 1e-4 cm apart, rays that run
//! almost parallel to them for centimetres, and a shielding distribution with
//! no typical value (0.5 um straight through, 25 000 um along the sheet).
//!
//! Two production runs are checked, driven as the viewer drives them:
//!
//! * `srtc run` with `TRANSPORT METHOD=RAYTRACE` on the MCNP geometry, against
//!   a closed form. From a point inside a box the path to the surface along any
//!   direction is known exactly, so the dose is the per-path transport (the
//!   same engine, called here directly) folded over the sphere of directions.
//!   What the comparison isolates is everything between the deck and the
//!   engine: the tracker, the ray grid, the path binning.
//! * `srtc mc3d`, the 3D point adjoint, against that raytrace. The two share
//!   no transport code, so agreement says neither has a geometry artefact.
//!
//! Sources: the worst-case geostationary plasma (which is what a micrometre of
//! aluminium is thin for) and the trapped AP9 / AE9 spectra. Detector points at
//! the centre, 0.2 um under the top face, and 1 um from a side face.
#![cfg(feature = "geometry_3d")]

use std::path::{Path, PathBuf};
use std::process::Command;

use srtc_rs::io::{Spectrum, TransportConfig, TransportGeometry};
use srtc_rs::physics::cuts::ParticleCuts;
use srtc_rs::physics::{MaterialKind, ParticleKind, PhysicsTables};
use srtc_rs::raytrace::deterministic::{DeterministicEngine, SourceCharacteristics};
use srtc_rs::raytrace::MaterialSegment;

const DATA_DIR: &str = "data/processed/jendl-5";
const SPECTRA_DIR: &str = "geant4/sphere_dose/spectra";
const AL_DENSITY_G_CM3: f64 = 2.699;
/// Half-extents of the sheet [cm]: 5 cm x 5 cm x 1 um.
const HALF: [f64; 3] = [2.5, 2.5, 0.5e-4];
/// Silicon depth the dose is averaged over [cm] (10 um).
const DETECTOR_CM: f64 = 1.0e-3;

/// (name, particle, spectrum file, transport floor [MeV]).
const SOURCES: [(&str, ParticleKind, &str, f64); 4] = [
    (
        "plasma electrons",
        ParticleKind::Electron,
        "plasma_geo_electron.txt",
        1.0e-3,
    ),
    (
        "plasma protons",
        ParticleKind::Proton,
        "plasma_geo_proton.txt",
        1.0e-3,
    ),
    (
        "AE9 electrons",
        ParticleKind::Electron,
        "ae9_electron.txt",
        0.1,
    ),
    ("AP9 protons", ParticleKind::Proton, "ap9_proton.txt", 0.1),
];

/// Flat-detector raytrace / Geant4 finite slab, measured 2026-12-12: plasma
/// protons 0.98-1.03; AP9 0.90-0.94 under 100 um and 1.02 at 1 mm; electrons
/// 0.86-1.10 to 5 um. Deeper electrons read high (1.25 at 10 um, more beyond:
/// the electron exit correction is fitted to a sphere) and are pinned in
/// `dose_depth_thin_shield`, not gated here.
const BAND_FLAT_PLASMA_P: (f64, f64) = (0.94, 1.07);
const BAND_FLAT_AP9: (f64, f64) = (0.86, 1.06);
const BAND_FLAT_ELECTRON_SHALLOW: (f64, f64) = (0.82, 1.15);

/// (name, position [cm]).
const POINTS: [(&str, [f64; 3]); 3] = [
    ("centre", [0.0, 0.0, 0.0]),
    ("0.2 um under the top face", [0.0, 0.0, 0.3e-4]),
    ("1 um from a side face", [2.4999, 0.0, 0.0]),
];

fn prerequisites_present() -> bool {
    if !Path::new(DATA_DIR).join("em_stopping.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("physics libraries ({DATA_DIR}) unavailable"));
        return false;
    }
    true
}

fn spectrum_points(file: &str) -> Vec<(f64, f64)> {
    let path = Path::new(SPECTRA_DIR).join(file);
    std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("{}: {e}", path.display()))
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .filter_map(|l| {
            let mut it = l.split_whitespace();
            Some((it.next()?.parse().ok()?, it.next()?.parse().ok()?))
        })
        .collect()
}

fn workdir(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("srtc_thin_slab_{tag}_{}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// Distance from `p` (inside the sheet) to its surface along unit vector `d` [cm].
fn exit_distance_cm(p: [f64; 3], d: [f64; 3]) -> f64 {
    (0..3)
        .filter(|&i| d[i] != 0.0)
        .map(|i| (d[i].signum() * HALF[i] - p[i]) / d[i])
        .fold(f64::INFINITY, f64::min)
}

/// Dose [rad/day] behind `path_cm` of aluminium on one ray, tabulated on a log
/// grid of path lengths from 1 nm to 10 cm and interpolated linearly in log
/// path. The engine is the one `srtc raytrace` calls per ray, with its
/// spherical exit correction.
struct PathDose {
    log_path: Vec<f64>,
    dose: Vec<f64>,
}

impl PathDose {
    fn build(tables: &PhysicsTables, kind: ParticleKind, file: &str, floor_mev: f64) -> Self {
        let source = SourceCharacteristics::from_spectrum(
            &Spectrum::from_points(spectrum_points(file)),
            kind,
            512,
        )
        .expect("source");
        let cuts = ParticleCuts::from_transport(&TransportConfig {
            min_energy_mev: floor_mev,
            ..TransportConfig::default()
        });
        let engine = DeterministicEngine::build(
            tables,
            &[MaterialKind::Al],
            MaterialKind::Si,
            DETECTOR_CM * MaterialKind::Si.density_g_cm3(),
            cuts,
            vec![source],
        )
        .expect("deterministic engine")
        .with_exit_geometry(TransportGeometry::Spherical4Pi);
        const N: usize = 640;
        let (lo, hi) = (1.0e-7_f64.ln(), 10.0_f64.ln());
        let log_path: Vec<f64> = (0..N)
            .map(|i| lo + (hi - lo) * i as f64 / (N - 1) as f64)
            .collect();
        let dose = log_path
            .iter()
            .map(|l| {
                engine
                    .propagate_segments(&[MaterialSegment {
                        material: MaterialKind::Al,
                        thickness_g_cm2: l.exp() * AL_DENSITY_G_CM3,
                    }])
                    .expect("propagate")
                    .dose_rad_day
            })
            .collect();
        Self { log_path, dose }
    }

    fn at(&self, path_cm: f64) -> f64 {
        let x = path_cm.ln();
        let n = self.log_path.len();
        let step = (self.log_path[n - 1] - self.log_path[0]) / (n - 1) as f64;
        let f = ((x - self.log_path[0]) / step).clamp(0.0, (n - 1) as f64 - 1e-9);
        let i = f as usize;
        let t = f - i as f64;
        self.dose[i] * (1.0 - t) + self.dose[i + 1] * t
    }

    /// The closed form: the per-ray dose averaged over all directions from `p`.
    /// Midpoints on an equal-solid-angle grid far finer than any run's.
    fn folded_over_directions(&self, p: [f64; 3]) -> f64 {
        const N_MU: usize = 4000;
        const N_PHI: usize = 96;
        let mut sum = 0.0;
        for i in 0..N_MU {
            let mu = -1.0 + 2.0 * (i as f64 + 0.5) / N_MU as f64;
            let s = (1.0 - mu * mu).sqrt();
            for j in 0..N_PHI {
                let phi = 2.0 * std::f64::consts::PI * (j as f64 + 0.5) / N_PHI as f64;
                sum += self.at(exit_distance_cm(p, [s * phi.cos(), s * phi.sin(), mu]));
            }
        }
        sum / (N_MU * N_PHI) as f64
    }
}

const GEOMETRY_CELLS: &str = "10 182 -2.699 -1 imp=1.0\n20 0 1 -2 imp=1.0\n30 0 2 imp=0.0\n";

fn surfaces() -> String {
    format!(
        "1 RPP {} {} {} {} {} {}\n2 SO 10.0\n",
        -HALF[0], HALF[0], -HALF[1], HALF[1], -HALF[2], HALF[2]
    )
}

/// `srtc run` with the deterministic raytrace on the sheet, detector at `p`.
fn cli_raytrace_dose(dir: &Path, kind: ParticleKind, file: &str, floor: f64, p: [f64; 3]) -> f64 {
    let data = std::fs::canonicalize(DATA_DIR).unwrap();
    let particle = if kind == ParticleKind::Proton {
        "PROTON"
    } else {
        "ELECTRON"
    };
    let mut deck = format!(
        "SPECTRUM PARTICLE={particle} UNIT=PER_DAY_CM2_MEV FORM=DIFFERENTIAL INTERP=LOG_LINEAR\n"
    );
    for (e, f) in spectrum_points(file) {
        deck.push_str(&format!("  {e:.6e} {f:.6e}\n"));
    }
    deck.push_str(&format!(
        "END_SPECTRUM\nMATERIAL NAME=AL DENSITY_G_CM3={AL_DENSITY_G_CM3}\n\
         MATERIAL NAME=SI DENSITY_G_CM3=2.33\n\
         DETECTOR MATERIAL=SI THICKNESS_CM={DETECTOR_CM} X={} Y={} Z={}\n\
         SHIELD MATERIAL=AL\nMCNP_GEOMETRY BEGIN\n\
         1 182 -{AL_DENSITY_G_CM3} -1 imp:n=1\n2 0 1 imp:n=0\nc\n1 RPP {} {} {} {} {} {}\nEND\n\
         PHYSICS DATA_DIR={}\nRAYTRACE N_AZIMUTH=180 N_POLAR=90 GEOMETRY=MCNP\n\
         TRANSPORT METHOD=RAYTRACE EMIN_MEV={floor}\n",
        p[0],
        p[1],
        p[2],
        -HALF[0],
        HALF[0],
        -HALF[1],
        HALF[1],
        -HALF[2],
        HALF[2],
        data.display()
    ));
    let deck_path = dir.join("slab.deck");
    std::fs::write(&deck_path, deck).unwrap();
    let out = dir.join("raytrace.csv");
    let o = Command::new(env!("CARGO_BIN_EXE_srtc"))
        .arg("run")
        .arg(&deck_path)
        .arg("--output")
        .arg(&out)
        .output()
        .expect("run srtc");
    assert!(
        o.status.success(),
        "srtc run failed: {}",
        String::from_utf8_lossy(&o.stderr)
    );
    let text = std::fs::read_to_string(&out).unwrap();
    text.lines()
        .nth(1)
        .and_then(|l| l.split(',').next())
        .and_then(|v| v.parse().ok())
        .unwrap_or_else(|| panic!("no dose in {text}"))
}

/// `srtc mc3d`, pure adjoint from a point detector at `p` in the sheet.
fn cli_adjoint_dose(dir: &Path, kind: ParticleKind, file: &str, p: [f64; 3]) -> f64 {
    let data = std::fs::canonicalize(DATA_DIR).unwrap();
    let points = spectrum_points(file);
    let energies: Vec<String> = points.iter().map(|(e, _)| format!("{e:.6e}")).collect();
    let values: Vec<String> = points.iter().map(|(_, f)| format!("{f:.6e}")).collect();
    std::fs::write(
        dir.join("source.csv"),
        format!(
            "# Energy levels (MeV): {}\n# datetime,posx,posy,posz,fluence\n57024.0,0.0,0.0,0.0,{}\n",
            energies.join(" "),
            values.join(",")
        ),
    )
    .unwrap();
    std::fs::write(
        dir.join("geometry.mcnp"),
        format!(
            "{}{GEOMETRY_CELLS}FC1 TYPE POINT {} {} {}\n",
            surfaces(),
            p[0],
            p[1],
            p[2]
        ),
    )
    .unwrap();
    let particle = if kind == ParticleKind::Proton {
        "proton"
    } else {
        "electron"
    };
    std::fs::write(
        dir.join("config.toml"),
        format!(
            "mode = \"adjoint\"\nworkflow = \"pure_adjoint\"\nn_histories = 2000\n\
             source_sampling = \"fixed_per_bin\"\noutput_path = \"{dir}/out.h5\"\n\
             geometry_path = \"{dir}/geometry.mcnp\"\nxs_path = \"{data}\"\n\
             source_path = \"{data}\"\n\n[forward_source]\nregion_id = 1\n\
             particle = \"{particle}\"\nfluence_file = \"{dir}/source.csv\"\n\n\
             [weight]\ndetector_response_material = \"silicon\"\n\
             detector_areal_g_cm2 = {areal}\nregion_importances = [1.0, 1.0, 0.0]\n\
             weight_diagnostics = false\n",
            dir = dir.display(),
            data = data.display(),
            areal = DETECTOR_CM * 2.33,
        ),
    )
    .unwrap();
    let tally = dir.join("tally.json");
    let o = Command::new(env!("CARGO_BIN_EXE_srtc"))
        .args([
            "mc3d",
            "--config",
            dir.join("config.toml").to_str().unwrap(),
            "--tally-output",
            tally.to_str().unwrap(),
        ])
        .output()
        .expect("run srtc mc3d");
    assert!(
        o.status.success(),
        "srtc mc3d failed: {}",
        String::from_utf8_lossy(&o.stderr)
    );
    let json: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&tally).unwrap()).unwrap();
    json["detectors"][0]["dose"]
        .as_f64()
        .expect("detector dose")
}

/// The geometry itself, no transport: the path to the surface from the centre
/// is half the thickness over |cos|, capped by the sheet's width.
#[test]
fn exit_distance_is_the_closed_form() {
    let t = HALF[2];
    for mu in [1.0_f64, 0.5, 0.01, -0.3] {
        let s = (1.0 - mu * mu).sqrt();
        let d = exit_distance_cm([0.0; 3], [s, 0.0, mu]);
        assert!((d / (t / mu.abs()) - 1.0).abs() < 1e-12, "mu {mu}: {d}");
    }
    // Along the sheet: out through the side face, 2.5 cm away.
    assert!((exit_distance_cm([0.0; 3], [1.0, 0.0, 0.0]) - 2.5).abs() < 1e-12);
    // 0.2 um under the top face: 0.2 um up, 0.8 um down.
    let p = [0.0, 0.0, 0.3e-4];
    assert!((exit_distance_cm(p, [0.0, 0.0, 1.0]) - 0.2e-4).abs() < 1e-15);
    assert!((exit_distance_cm(p, [0.0, 0.0, -1.0]) - 0.8e-4).abs() < 1e-15);
}

/// `srtc raytrace` on the sheet reproduces the closed form, and the 3D point
/// adjoint agrees with it, at every point and for every source.
///
/// Measured 2026-12-12 (centre / under the top face / by a side face):
///
/// | source | raytrace / closed form | adjoint / raytrace |
/// |---|---|---|
/// | plasma electrons | 1.000 / 1.001 / 1.000 | 1.03 / 1.03 / 1.03 |
/// | plasma protons | 1.000 / 1.000 / 1.000 | 1.02 / 1.01 / 1.01 |
/// | AE9 electrons | 1.001 / 1.002 / 1.000 | 1.01 / 1.01 / 1.01 |
/// | AP9 protons | 1.001 / 1.001 / 1.000 | 1.12 / 1.11 / 1.11 |
///
/// The raytrace band is a geometry tolerance. The AP9 adjoint band PINS an
/// engine difference that is not geometric: it is the same at all three points,
/// and the raytrace reads AP9 protons 5-7% under Geant4 behind 50 um - 1 mm of
/// aluminium (`dose_depth_thin_shield`), which is where the slant paths of a
/// sheet put most of the solid angle.
#[test]
fn production_runs_in_a_thin_sheet_have_no_geometry_artefact() {
    if !prerequisites_present() {
        return;
    }
    let tables = PhysicsTables::load(Path::new(DATA_DIR)).expect("physics tables");
    let dir = workdir("run");
    let mut failures = Vec::new();
    let mut check = |label: String, value: f64, reference: f64, (lo, hi): (f64, f64)| {
        let (lo, hi) = srtc_rs::testsupport::record_comparison(&label, value, reference, lo, hi);
        let r = value / reference;
        println!("{label}: {r:.4}  ({value:.4e} rad/day)");
        if !(lo..=hi).contains(&r) {
            failures.push(format!("{label}: {r:.4} outside [{lo}, {hi}]"));
        }
    };
    for (name, kind, file, floor) in SOURCES {
        let table = PathDose::build(&tables, kind, file, floor);
        let adjoint_band = if name == "AP9 protons" {
            (1.03, 1.20)
        } else {
            (0.93, 1.10)
        };
        for (where_, p) in POINTS {
            let raytrace = cli_raytrace_dose(&dir, kind, file, floor, p);
            check(
                format!("{name}, point {where_}: srtc raytrace / closed form"),
                raytrace,
                table.folded_over_directions(p),
                (0.98, 1.02),
            );
            check(
                format!("{name}, point {where_}: 3D adjoint / srtc raytrace"),
                cli_adjoint_dose(&dir, kind, file, p),
                raytrace,
                adjoint_band,
            );
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

const REFERENCE_SLAB: &str = "geant4/sphere_dose/reference/thin_al_dose/thin_al_slab.csv";

/// Geant4 finite-slab dose [rad/day] and its standard error for `source`
/// behind `shell_um` of aluminium (10 um silicon layer).
fn geant4_slab(source: &str, shell_um: f64) -> (f64, f64) {
    let text = std::fs::read_to_string(REFERENCE_SLAB).expect("slab reference");
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .filter_map(|l| {
            let c: Vec<&str> = l.split(',').collect();
            let um: f64 = c.get(2)?.parse().ok()?;
            (c[0] == source && (um - shell_um).abs() < 1e-9)
                .then(|| Some((c[5].parse().ok()?, c[6].parse().ok()?)))?
        })
        .next()
        .unwrap_or_else(|| panic!("no {source} row at {shell_um} um"))
}

/// `srtc run` raytrace with the FLAT detector option (`RAYTRACE
/// DETECTOR_NORMAL_Z=1`), in the geometry of the finite-slab reference: a
/// 10 um silicon layer behind `shell_um` of aluminium, field on one side.
///
/// A raytrace looks in all directions, so the one-sided field is built by
/// symmetry: the point sits in a 0.2 um gap between two identical 5 cm sheets
/// and the answer is half the dose. (The gap subtends 8e-6 of the sphere.)
fn cli_flat_cell_dose(
    dir: &Path,
    kind: ParticleKind,
    file: &str,
    floor: f64,
    shell_um: f64,
) -> f64 {
    let data = std::fs::canonicalize(DATA_DIR).unwrap();
    let particle = if kind == ParticleKind::Proton {
        "PROTON"
    } else {
        "ELECTRON"
    };
    let (gap, top) = (1.0e-5, 1.0e-5 + shell_um * 1.0e-4);
    let mut deck = format!(
        "SPECTRUM PARTICLE={particle} UNIT=PER_DAY_CM2_MEV FORM=DIFFERENTIAL INTERP=LOG_LINEAR\n"
    );
    for (e, f) in spectrum_points(file) {
        deck.push_str(&format!("  {e:.6e} {f:.6e}\n"));
    }
    deck.push_str(&format!(
        "END_SPECTRUM\nMATERIAL NAME=AL DENSITY_G_CM3={AL_DENSITY_G_CM3}\n\
         MATERIAL NAME=SI DENSITY_G_CM3=2.33\n\
         DETECTOR MATERIAL=SI THICKNESS_CM=1.0e-3 X=0 Y=0 Z=0\n\
         SHIELD MATERIAL=AL\nMCNP_GEOMETRY BEGIN\n\
         1 182 -{AL_DENSITY_G_CM3} -1 imp:n=1\n2 182 -{AL_DENSITY_G_CM3} -2 imp:n=1\n\
         3 0 1 2 -3 imp:n=1\n4 0 3 imp:n=0\nc\n\
         1 RPP -2.5 2.5 -2.5 2.5 {gap:e} {top:e}\n2 RPP -2.5 2.5 -2.5 2.5 -{top:e} -{gap:e}\n\
         3 SO 10.0\nEND\n\
         PHYSICS DATA_DIR={}\n\
         RAYTRACE N_AZIMUTH=180 N_POLAR=90 GEOMETRY=MCNP DETECTOR_NORMAL_Z=1\n\
         TRANSPORT METHOD=RAYTRACE EMIN_MEV={floor}\n",
        data.display()
    ));
    let deck_path = dir.join("cell.deck");
    std::fs::write(&deck_path, deck).unwrap();
    let out = dir.join("cell.csv");
    let o = Command::new(env!("CARGO_BIN_EXE_srtc"))
        .arg("run")
        .arg(&deck_path)
        .arg("--output")
        .arg(&out)
        .output()
        .expect("run srtc");
    assert!(
        o.status.success(),
        "srtc run failed: {}",
        String::from_utf8_lossy(&o.stderr)
    );
    let text = std::fs::read_to_string(&out).unwrap();
    let dose: f64 = text
        .lines()
        .nth(1)
        .and_then(|l| l.split(',').next())
        .and_then(|v| v.parse().ok())
        .unwrap_or_else(|| panic!("no dose in {text}"));
    0.5 * dose
}

/// The flat-detector option, through the production command line, against
/// Geant4's finite slab. This is the solar-cell case: what stops in the cell
/// leaves all its energy there whatever its angle, so the cell's dose from a
/// stopping particle falls with the cosine, where a compact detector's does
/// not (plasma protons read 1.11-1.61 of Geant4 without the option).
#[test]
fn flat_detector_option_matches_the_geant4_finite_slab() {
    if !prerequisites_present() {
        return;
    }
    let dir = workdir("flat");
    let mut failures = Vec::new();
    // (reference source, particle, spectrum file, floor, depths [um], band).
    type Case = (
        &'static str,
        ParticleKind,
        &'static str,
        f64,
        &'static [f64],
        (f64, f64),
    );
    let cases: [Case; 4] = [
        (
            "plasma_p",
            ParticleKind::Proton,
            "plasma_geo_proton.txt",
            1.0e-3,
            &[0.1, 0.2, 0.5, 1.0, 2.0],
            BAND_FLAT_PLASMA_P,
        ),
        (
            "ap9",
            ParticleKind::Proton,
            "ap9_proton.txt",
            0.1,
            &[1.0, 10.0, 100.0, 1000.0],
            BAND_FLAT_AP9,
        ),
        (
            "plasma_e",
            ParticleKind::Electron,
            "plasma_geo_electron.txt",
            1.0e-3,
            &[1.0, 2.0, 5.0],
            BAND_FLAT_ELECTRON_SHALLOW,
        ),
        (
            "ae9",
            ParticleKind::Electron,
            "ae9_electron.txt",
            0.1,
            &[1.0, 2.0, 5.0],
            BAND_FLAT_ELECTRON_SHALLOW,
        ),
    ];
    for (source, kind, file, floor, depths, (lo, hi)) in cases {
        for &um in depths {
            let (reference, se) = geant4_slab(source, um);
            let dose = cli_flat_cell_dose(&dir, kind, file, floor, um);
            let r = dose / reference;
            let slack = 2.0 * se / reference;
            let label =
                format!("flat detector, {source} behind {um} um Al: srtc raytrace / Geant4");
            let (lo, hi) = srtc_rs::testsupport::record_comparison(
                &label,
                dose,
                reference,
                lo - slack,
                hi + slack,
            );
            println!("{label}: {r:.4}  ({dose:.4e} rad/day)");
            if !(lo..=hi).contains(&r) {
                failures.push(format!("{label}: {r:.4} outside [{lo}, {hi}]"));
            }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
