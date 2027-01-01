//! `RAYTRACE MODE=SPECTRUM` uses each material's own tables in a multi-material
//! scene.
//!
//! Spectrum mode used to read one precomputed spectrum-vs-depth table (made in
//! aluminium) at each ray's TOTAL areal density, so an Al + W shell was treated
//! as all aluminium. It now runs the same per-material deterministic engine as
//! dose mode. These tests drive the real binary on decks:
//!
//! - an Al + W shell must put the transmitted primary protons where slowing
//!   down in aluminium's table and then tungsten's puts them, not where an
//!   all-W or all-Al stack of the same g/cm² would;
//! - spectrum mode must write exactly the spectra dose mode writes as its
//!   `.spectra.csv` sidecar (one engine, two output formats).

use std::path::{Path, PathBuf};
use std::process::Command;

use srtc_rs::physics::{MaterialKind, ParticleKind, PhysicsTables};

const DATA: &str = "data/processed/jendl-5";

fn have_data() -> bool {
    Path::new(DATA).join("hadronic.h5").is_file()
}

fn deck(dir: &Path, name: &str, raytrace: &str) -> PathBuf {
    let data = std::fs::canonicalize(DATA).unwrap();
    let path = dir.join(format!("{name}.deck"));
    std::fs::write(
        &path,
        format!(
            "SPECTRUM PARTICLE=PROTON\n  150.0 1.0\n  150.1 1.0\nEND_SPECTRUM\n\
             MATERIAL NAME=AL DENSITY_G_CM3=2.699\nMATERIAL NAME=W DENSITY_G_CM3=19.3\n\
             MATERIAL NAME=SI DENSITY_G_CM3=2.33\n\
             SHIELD MATERIAL=AL\nLAYER 1 MATERIAL=AL THICKNESS_G_CM2=5.0\n\
             LAYER 2 MATERIAL=W THICKNESS_G_CM2=10.0\n\
             DETECTOR MATERIAL=SI THICKNESS_CM=0.01\n\
             PHYSICS DATA_DIR={}\n{raytrace}\nTRANSPORT METHOD=RAYTRACE\n",
            data.display()
        ),
    )
    .unwrap();
    path
}

fn run(deck: &Path, out: &Path) {
    let o = Command::new(env!("CARGO_BIN_EXE_srtc"))
        .arg("run")
        .arg(deck)
        .arg("--output")
        .arg(out)
        .output()
        .expect("run srtc");
    assert!(
        o.status.success(),
        "srtc run {} failed: {}",
        deck.display(),
        String::from_utf8_lossy(&o.stderr)
    );
}

/// (particle, bin_low, bin_high, fluence) rows of a spectrum CSV.
fn rows(path: &Path) -> Vec<(String, f64, f64, f64)> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            (
                f[0].to_string(),
                f[1].parse().unwrap(),
                f[2].parse().unwrap(),
                f[3].parse().unwrap(),
            )
        })
        .collect()
}

fn workdir(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("srtc_rt_spec_{tag}_{}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d
}

#[test]
fn spectrum_mode_slows_protons_through_each_materials_own_table() {
    if !have_data() {
        srtc_rs::testsupport::note_skip(&format!("{DATA} unavailable"));
        return;
    }
    let dir = workdir("multi");
    let d = deck(
        &dir,
        "spec",
        "RAYTRACE MODE=SPECTRUM SPECTRUM_PARTICLE=PROTON N_AZIMUTH=12 N_POLAR=6 GEOMETRY=SPHERE",
    );
    let out = dir.join("spec.csv");
    run(&d, &out);
    let spec = rows(&out);
    assert!(
        spec.iter().all(|r| r.0 == "proton"),
        "only protons requested"
    );
    assert!(
        dir.join("spec.dose.csv").is_file(),
        "dose row moves to a sidecar"
    );

    let tables = PhysicsTables::load(DATA).unwrap();
    let w = MaterialKind::from_id(269).unwrap();
    let p = ParticleKind::Proton;
    let e_al = tables
        .energy_after_g_cm2(p, MaterialKind::Al, 150.0, 5.0)
        .unwrap();
    let expected = tables.energy_after_g_cm2(p, w, e_al, 10.0).unwrap();
    let all_w = tables.energy_after_g_cm2(p, w, 150.0, 15.0).unwrap();
    let all_al = tables
        .energy_after_g_cm2(p, MaterialKind::Al, 150.0, 15.0)
        .unwrap();

    // Every ray of a sphere crosses the same path, so the primaries leave at one
    // energy and fill the bin that holds it.
    let peak = spec.iter().max_by(|a, b| a.3.total_cmp(&b.3)).unwrap();
    // 0.5% of slack: the exit energy here lies 0.03% from a bin edge.
    let at = |e: f64| peak.1 * 0.995 <= e && e < peak.2 * 1.005;
    println!(
        "peak bin {:.2}-{:.2} MeV; per-material {expected:.2}, all-W {all_w:.2}, all-Al {all_al:.2}",
        peak.1, peak.2
    );
    assert!(peak.3 > 0.0, "no primaries transmitted");
    assert!(
        at(expected),
        "peak bin {:.2}-{:.2} MeV does not hold the per-material exit energy {expected:.2}",
        peak.1,
        peak.2
    );
    assert!(
        !at(all_w) && !at(all_al),
        "peak bin {:.2}-{:.2} MeV cannot tell the materials apart (all-W {all_w:.2}, all-Al {all_al:.2})",
        peak.1,
        peak.2
    );
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn spectrum_mode_writes_the_same_spectra_as_dose_mode() {
    if !have_data() {
        srtc_rs::testsupport::note_skip(&format!("{DATA} unavailable"));
        return;
    }
    let dir = workdir("same");
    let spec_deck = deck(
        &dir,
        "spec",
        "RAYTRACE MODE=SPECTRUM N_AZIMUTH=12 N_POLAR=6 GEOMETRY=SPHERE",
    );
    let dose_deck = deck(
        &dir,
        "dose",
        "RAYTRACE N_AZIMUTH=12 N_POLAR=6 GEOMETRY=SPHERE",
    );
    run(&spec_deck, &dir.join("spec.csv"));
    run(&dose_deck, &dir.join("dose.csv"));
    let a = rows(&dir.join("spec.csv"));
    let b = rows(&dir.join("dose.spectra.csv"));
    assert!(a.iter().any(|r| r.3 > 0.0), "an empty spectrum");
    assert_eq!(a.len(), b.len(), "same species and bins");
    for (x, y) in a.iter().zip(&b) {
        assert_eq!(x, y);
    }
    let _ = std::fs::remove_dir_all(&dir);
}
