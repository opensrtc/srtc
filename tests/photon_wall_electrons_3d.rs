//! Reference regression: the dose mono-energetic photons deliver to a small Si
//! ball through a thin tungsten or copper wall, SRTC **3D multigroup forward**
//! against Geant4 (`geant4/sphere_dose/reference/photon_wall/photon_wall.csv`).
//!
//! A 0.2 mm shell is nearly transparent at these energies and the ball (0.1 mm
//! radius) is thinner than the electrons' range, so most of the dose is
//! electrons the photons free in the wall and send into the silicon. Below
//! ~500 keV in tungsten those are photo-electrons, and the row measures their
//! energy: the photon energy less the binding energy of the subshell that
//! absorbed it (K edge 69.5 keV in tungsten, 9.0 keV in copper).
//!
//! Until 2026-12-20 the multigroup γ→e row gave the photo-electron the full
//! photon energy (`srtc-data/src/multigroup/kernels.rs`), and these rows read
//! (20 000 000 histories, ±1%):
//!
//!   photon     W before   W after    Cu before   Cu after
//!   100 keV    9.78       1.94       1.56        1.27
//!   150 keV    3.58       1.70       1.12        1.08
//!   300 keV    1.38       1.02       0.95        0.93
//!   600 keV    1.04       0.96       0.95        0.95
//!   1.25 MeV   0.96       0.94       0.94        0.94
//!
//! That excess is what made the AE9 electron dose behind tungsten read high
//! (issue #101): the bremsstrahlung reaching the detector there is soft.
//!
//! The rest of the 150 keV tungsten excess was electron transport: an 80 keV
//! photo-electron's scattering was coarse below 100 keV, so it left the wall too
//! easily. With condensed-history scattering down to 10 keV (2026-12-29) the row
//! reads 1.19 (1.95 without it, K X-rays included, issue #28), and the others
//! 0.92–1.00.
//!
//! Gated: six of the ten rows (`BANDS`). Tungsten at 150 keV still sits high; what is left may be
//! the photo-electron's direction, one fixed cosine. The
//! 100 keV rows are in the reference file and not run here (the tungsten one
//! costs twice the others for a number that is not gated).
//!
//! ~3 min on 4 cores. Overrides: `SRTC_PHOTON_WALL_HIST` (histories, default
//! 1 000 000: ±4% per row), `SRTC_PHOTON_WALL_SEED` (default 1).
#![cfg(feature = "geometry_3d")]

use std::path::Path;
use std::str::FromStr;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::io::{HistorySamplingMode, SpectrumPoint};
use srtc_rs::mc3d::spherical_forward_run::solid_si_sphere_forward_material_mm;
use srtc_rs::mc3d::ParticleType;
use srtc_rs::physics::{MaterialKind, PhysicsTables};

const REFERENCE: &str = "geant4/sphere_dose/reference/photon_wall/photon_wall.csv";
const DATA_DIR: &str = "data/processed/jendl-5";

struct Band {
    /// Material column of the reference file.
    material: &'static str,
    /// Name the material registry knows it by.
    registry: &'static str,
    energy_mev: f64,
    lo: f64,
    hi: f64,
}

// Bands: the measured value ± max(3σ at the default histories, 10%).
const BANDS: &[Band] = &[
    Band {
        material: "W",
        registry: "W",
        energy_mev: 0.15,
        lo: 1.00,
        hi: 1.38,
    },
    Band {
        material: "W",
        registry: "W",
        energy_mev: 0.3,
        lo: 0.90,
        hi: 1.14,
    },
    Band {
        material: "W",
        registry: "W",
        energy_mev: 0.6,
        lo: 0.84,
        hi: 1.08,
    },
    Band {
        material: "W",
        registry: "W",
        energy_mev: 1.25,
        lo: 0.82,
        hi: 1.06,
    },
    Band {
        material: "Cu",
        registry: "Copper",
        energy_mev: 0.15,
        lo: 0.82,
        hi: 1.09,
    },
    Band {
        material: "Cu",
        registry: "Copper",
        energy_mev: 0.6,
        lo: 0.83,
        hi: 1.07,
    },
];

fn env_or<T: FromStr>(name: &str, default: T) -> T {
    std::env::var(name)
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(default)
}

/// `(shield_mm, det_mm, rad per photon/cm²)` for one reference row.
fn reference_row(material: &str, energy_mev: f64) -> Option<(f64, f64, f64)> {
    let text = std::fs::read_to_string(REFERENCE).ok()?;
    text.lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with("material"))
        .find_map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            let e: f64 = f.get(1)?.parse().ok()?;
            if f[0] != material || (e - energy_mev).abs() > 1e-9 {
                return None;
            }
            Some((
                f.get(2)?.parse().ok()?,
                f.get(3)?.parse().ok()?,
                f.get(4)?.parse().ok()?,
            ))
        })
}

#[test]
fn photon_dose_through_a_high_z_wall_matches_geant4() {
    let data = Path::new(DATA_DIR);
    if !data.join("multigroup_coupled.h5").is_file() || !Path::new(REFERENCE).is_file() {
        srtc_rs::testsupport::note_skip("multigroup data or photon-wall reference unavailable");
        return;
    }
    std::env::set_var("SRTC_SPHERE_NO_EXIT_CORR", "1");
    if std::env::var("SRTC_SPHERE_FWD_JOBS").is_err() {
        let n = std::thread::available_parallelism().map_or(1, |n| n.get());
        std::env::set_var("SRTC_SPHERE_FWD_JOBS", n.to_string());
    }
    let mg = MultigroupData::load(data).expect("multigroup library");
    let tables = PhysicsTables::load(data).expect("physics tables");
    let histories: usize = env_or("SRTC_PHOTON_WALL_HIST", 1_000_000);
    let seed: u64 = env_or("SRTC_PHOTON_WALL_SEED", 1);

    let mut failures = Vec::new();
    for b in BANDS {
        let (shield_mm, det_mm, g4) =
            reference_row(b.material, b.energy_mev).expect("reference row");
        let material = MaterialKind::from_str(b.registry).expect("shield material");
        if mg.material(material.id()).is_none() {
            srtc_rs::testsupport::note_skip(&format!("{} not in the library", b.registry));
            continue;
        }
        // A narrow flat box (±2%): the group binning integrates the spectrum,
        // and a single point integrates to zero. Its fluence is 0.04·E.
        let fluence = [
            SpectrumPoint {
                energy_mev: 0.98 * b.energy_mev,
                value: 1.0,
            },
            SpectrumPoint {
                energy_mev: 1.02 * b.energy_mev,
                value: 1.0,
            },
        ];
        let r = solid_si_sphere_forward_material_mm(
            material,
            shield_mm,
            det_mm / 10.0,
            &fluence,
            ParticleType::Photon,
            &mg,
            &tables,
            data,
            histories,
            seed,
            HistorySamplingMode::FixedPerBin,
        )
        .expect("forward sphere run");
        let per_fluence = r.dose_rad_day / (0.04 * b.energy_mev);
        let ratio = per_fluence / g4;
        eprintln!(
            "photon wall {} {} MeV: SRTC {:.4e} ± {:.1e}, Geant4 {:.4e} rad·cm², ratio {:.3} (band {:.2}–{:.2})",
            b.material,
            b.energy_mev,
            per_fluence,
            r.dose_std_rad / (0.04 * b.energy_mev),
            g4,
            ratio,
            b.lo,
            b.hi
        );
        let (lo, hi) = srtc_rs::testsupport::record_ratio(
            &format!(
                "3D forward photons {} MeV, {} {} mm wall, vs Geant4",
                b.energy_mev, b.material, shield_mm
            ),
            ratio,
            b.lo,
            b.hi,
        );
        if !(lo..=hi).contains(&ratio) {
            failures.push(format!(
                "{} {} MeV: SRTC/Geant4 {ratio:.3} outside {:.2}–{:.2}",
                b.material, b.energy_mev, lo, hi
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
