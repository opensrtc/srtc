//! On-demand multigroup material builds (`ensure_multigroup_materials_present`).
//!
//! The 3D engine silently substitutes the default material's cross sections for any
//! id missing from `multigroup_coupled.h5` (`MultigroupXs::matrices`), so a run that
//! introduces a new shielding material used to transport it as aluminium. The engine
//! now builds what it needs first; these tests pin the part of that which is easy to
//! get subtly wrong — reproducing the installed energy mesh.
//!
//! `multigroup_covers_materials` compares group *counts*, not bounds, and both of the
//! meshes shipped in this repo have 100 hadron groups: `data/processed` tops out at
//! 50.1 MeV and `data/processed/jendl-5` at 2 GeV. Rebuilding under default caps would
//! regrid every material already in the file while still passing the coverage check.

use std::path::{Path, PathBuf};

/// Libraries to check, if present. Both shipped meshes are covered so the 50.1 MeV /
/// 2 GeV divergence stays exercised wherever the checkout has them.
fn candidate_libraries() -> Vec<PathBuf> {
    let repo = Path::new(env!("CARGO_MANIFEST_DIR"));
    ["data/processed/jendl-5", "data/processed"]
        .iter()
        .map(|d| repo.join(d).join("multigroup_coupled.h5"))
        .filter(|p| p.is_file())
        .collect()
}

/// The reconstructed spec must regenerate the file's own group bounds.
///
/// This is the guard against a rebuild silently regridding materials the user never
/// touched: `energy_groups_from_library` reads the stored bounds back into an explicit
/// `e_max_mev`, which makes the rebuild ignore spectrum caps entirely.
#[test]
fn reconstructed_mesh_reproduces_the_installed_group_bounds() {
    use srtc_data::{GroupStructure, ParticleGroupKind};

    let libs = candidate_libraries();
    if libs.is_empty() {
        eprintln!("no multigroup library on disk; skipping");
        return;
    }
    for path in libs {
        let cfg = srtc_data::energy_groups_from_library(&path)
            .unwrap_or_else(|| panic!("reconstructing mesh from {}", path.display()));
        let loaded = srtc_data::read_multigroup_coupled(&path)
            .unwrap_or_else(|e| panic!("reading {}: {e}", path.display()));
        let m = loaded.first().expect("library has at least one material");

        // `None` caps: an explicit e_max in the reconstructed spec must win outright.
        let resolved = cfg.to_build_config(Default::default());
        let check = |label: &str, gs: GroupStructure, stored: &[f64]| {
            let rebuilt = gs.bounds_ev();
            assert_eq!(
                rebuilt.len(),
                stored.len(),
                "{}: {label} group count changed ({} -> {})",
                path.display(),
                stored.len(),
                rebuilt.len()
            );
            for (i, (a, b)) in stored.iter().zip(rebuilt.iter()).enumerate() {
                let rel = (a - b).abs() / a.abs().max(1.0);
                assert!(
                    rel < 1e-12,
                    "{}: {label} bound {i} moved {a} -> {b} (rel {rel:.3e}) — a rebuild \
                     would regrid the materials already in this library",
                    path.display()
                );
            }
        };
        check(
            "electron",
            resolved
                .electron
                .to_group_structure(ParticleGroupKind::Electron, None)
                .unwrap(),
            &m.group_bounds_e,
        );
        check(
            "photon",
            resolved
                .photon
                .to_group_structure(ParticleGroupKind::Photon, None)
                .unwrap(),
            &m.group_bounds_g,
        );
        check(
            "hadron",
            resolved
                .hadron
                .to_group_structure(ParticleGroupKind::Hadron, None)
                .unwrap(),
            &m.group_bounds_hadron,
        );
    }
}

/// A spectrum cap must NOT move the reconstructed mesh. `data/processed` was built with
/// a ~50 MeV proton cap; if caps could still override the reconstructed `e_max_mev`, an
/// on-demand build from a run with a 2 GeV environment would regrid it.
#[test]
fn spectrum_caps_do_not_override_a_reconstructed_mesh() {
    use srtc_data::{GroupStructure, ParticleGroupKind, SpectrumEnergyCaps};

    let Some(path) = candidate_libraries().into_iter().next() else {
        eprintln!("no multigroup library on disk; skipping");
        return;
    };
    let cfg = srtc_data::energy_groups_from_library(&path).expect("reconstructing mesh");
    let stored = srtc_data::read_multigroup_coupled(&path).expect("reading library");
    let hadron_top = stored.first().expect("a material").group_bounds_hadron[0];

    let caps = SpectrumEnergyCaps {
        proton_mev: Some(7.0),
        electron_mev: Some(3.0),
    };
    let resolved = cfg.to_build_config(caps);
    let gs: GroupStructure = resolved
        .hadron
        .to_group_structure(
            ParticleGroupKind::Hadron,
            caps.for_particle_group(ParticleGroupKind::Hadron),
        )
        .unwrap();
    let top = gs.bounds_ev()[0];
    assert!(
        (top - hadron_top).abs() / hadron_top < 1e-12,
        "a 7 MeV proton cap moved the hadron mesh top from {hadron_top} to {top} eV — \
         on-demand builds would regrid the installed library"
    );
}

/// A library that already covers the requested ids must not trigger a rebuild.
/// (Guards the hot path: every 3D run calls this, and a rebuild costs ~1.5 s/material.)
#[test]
fn covered_materials_need_no_rebuild() {
    let repo = Path::new(env!("CARGO_MANIFEST_DIR"));
    let dir = repo.join("data/processed/jendl-5");
    let path = dir.join("multigroup_coupled.h5");
    if !path.is_file() {
        eprintln!("no multigroup library on disk; skipping");
        return;
    }
    let present: Vec<u16> = srtc_data::read_multigroup_coupled(&path)
        .expect("reading library")
        .iter()
        .map(|m| m.material_id)
        .collect();
    assert!(!present.is_empty(), "library has materials");

    let before = std::fs::metadata(&path).and_then(|m| m.modified()).unwrap();
    srtc_data::ensure_multigroup_materials_present(repo, &present, &dir)
        .expect("coverage check on an already-complete library");
    let after = std::fs::metadata(&path).and_then(|m| m.modified()).unwrap();
    assert_eq!(
        before,
        after,
        "an already-covered run rewrote {} — the coverage check is not short-circuiting",
        path.display()
    );
}
