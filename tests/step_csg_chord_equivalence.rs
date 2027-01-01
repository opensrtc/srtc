//! End-to-end check of [`thickness_distribution`] against closed-form geometry.
//!
//! **Scope, and what already covers the rest.** CSG-vs-STEP shielding parity is
//! already validated thoroughly in `crates/srtc-cad/tests/raytrace_csg_vs_step.rs`
//! (real OCCT STEP → import → 180×360 fan → per-ray thickness vs analytic
//! `Sph`/`Rpp` twins, solids and shells, 1e-3 tolerance), and tessellation
//! convergence in `crates/srtc-cad/tests/roundtrip.rs::cylinder_volume_tracks_deflection`.
//! Neither goes through `thickness_distribution` — they use their own chord
//! walker — so the function the detector-siting gate actually depends on had no
//! end-to-end coverage. That is the gap this file fills, and the only one:
//! don't grow it into a second parity suite.
//!
//! The reference is closed form rather than a CSG twin, so a shared bug in the
//! CSG primitives cannot mask a mesh bug:
//!
//!   * **cube** — the solid-angle-vs-thickness histogram from the centre, from
//!     [`cube_thickness_histogram`];
//!   * **sphere** — every chord from the centre is exactly the radius, so the
//!     whole distribution must collapse to a delta.
//!
//! Needs no physics libraries. Skipped when `srtc-cad` is not built, since it
//! carries a heavy static OpenCASCADE dependency -- except under
//! `SRTC_REQUIRE_DATA=1`, where a missing binary fails. `ci_run_tests.sh cad`
//! builds the binary and runs this; the physics tier does not have it.

#![cfg(feature = "geometry_3d")]

use std::path::{Path, PathBuf};
use std::process::Command;

use srtc_rs::io::{GeometryConfig, McnpGeometryConfig, RaytraceGeometry};
use srtc_rs::physics::MaterialKind;
use srtc_rs::raytrace::{
    cube_thickness_histogram, thickness_distribution, McnpRaytraceModel, RayGrid, RaytraceRunner,
    ThicknessDistribution,
};
use srtc_rs::testsupport::note_skip;

/// Aluminum's compendium id (`data/compendium/materials.csv`), not its Z.
const AL_ID: usize = 182;

fn cad_binary() -> Option<PathBuf> {
    ["target/release/srtc-cad", "target/debug/srtc-cad"]
        .iter()
        .map(PathBuf::from)
        .find(|p| p.is_file())
        .map(|p| p.canonicalize().unwrap_or(p))
}

/// Generate + import a primitive, returning its artifact directory.
///
/// Both deflections are explicit because OCCT honours whichever is *tighter*:
/// pinning one fine makes the other inert.
fn make_primitive(dir: &Path, kind: &str, outer_mm: f64) -> PathBuf {
    let cad = cad_binary().expect("checked by caller");
    let out = dir.join(kind);
    let status = Command::new(cad)
        .args([
            "primitive",
            "--kind",
            kind,
            "--outer",
            &outer_mm.to_string(),
            "--lin-defl-mm",
            "0.02",
            "--ang-defl-deg",
            "1",
            "--out",
        ])
        .arg(&out)
        .status()
        .expect("running srtc-cad primitive");
    assert!(status.success(), "srtc-cad primitive {kind} failed");
    out
}

/// Run the production thickness report over an imported artifact.
fn distribution_for(artifact: &Path, world_radius_cm: f64, grid: RayGrid) -> ThicknessDistribution {
    let cfg = GeometryConfig {
        shield_material: MaterialKind::Al,
        detector_material: MaterialKind::Si,
        detector_thickness_cm: 0.01,
        layers: Vec::new(),
        material_densities: Default::default(),
        detector_material_name: String::new(),
    };
    let mcnp_cfg = McnpGeometryConfig {
        inline_text: format!(
            "1 {AL_ID} -2.6989 -1 imp=1.0\n\
             2 0 1 -2 imp=1.0\n\
             3 0 2 imp=0.0\n\
             c\n\
             1 MESH file={}/geometry.h5 part=p0000\n\
             2 SO {world_radius_cm}\n",
            artifact.display()
        ),
        file: None,
        material_map: Default::default(),
    };
    let model = McnpRaytraceModel::from_config(&mcnp_cfg, Some(Path::new(".")))
        .expect("building the MCNP model over the imported mesh");
    let layers: Vec<srtc_rs::io::ShieldLayer> = Vec::new();
    let runner = RaytraceRunner {
        grid,
        geometry: RaytraceGeometry::Mcnp,
        detector: glam::DVec3::ZERO,
        detector_normal: None,
        curve: None,
        layers: &layers,
        geometry_config: &cfg,
        source_extent_cm: world_radius_cm,
        mcnp_model: Some(model),
    };
    thickness_distribution(&runner, 400).expect("thickness distribution")
}

/// Solid-angle-weighted mean of a (thickness, weight) list.
fn weighted_mean(pairs: &[(f64, f64)]) -> f64 {
    let w: f64 = pairs.iter().map(|(_, w)| w).sum();
    pairs.iter().map(|(t, wt)| t * wt).sum::<f64>() / w
}

#[test]
fn cube_distribution_matches_the_analytic_chord_histogram() {
    let Some(_) = cad_binary() else {
        note_skip("srtc-cad not built (cargo build --release -p srtc-cad)");
        return;
    };
    let tmp = tempfile::tempdir().unwrap();
    let half_mm = 30.0;
    let half_cm = half_mm * 0.1;
    let artifact = make_primitive(tmp.path(), "cube", half_mm);

    let grid = RayGrid::new(64, 32);
    let got = distribution_for(&artifact, half_cm * 10.0, grid);

    let density = MaterialKind::Al.density_g_cm3();
    let analytic_mm_al = weighted_mean(&cube_thickness_histogram(
        grid.n_azimuth,
        grid.n_polar,
        half_cm,
        density,
    )) / (density * 0.1);

    let rel = (got.mean_al_equiv_mm - analytic_mm_al).abs() / analytic_mm_al;
    assert!(
        rel < 0.02,
        "mean chord: mesh {:.4} mm Al-eq vs analytic {analytic_mm_al:.4} ({:+.2}%)",
        got.mean_al_equiv_mm,
        rel * 100.0
    );

    // The face-normal chord is the shortest way out of a cube from its centre:
    // exactly the half-extent, which in mm of aluminum equivalent is that same
    // number again, since the material *is* aluminum. Nothing may be thinner —
    // anything less means a leak through the mesh.
    assert!(
        got.min_al_equiv_mm > 0.9 * half_mm,
        "minimum chord {:.4} mm undershoots the {half_mm:.1} mm half-extent",
        got.min_al_equiv_mm
    );
}

#[test]
fn sphere_distribution_collapses_onto_its_radius() {
    let Some(_) = cad_binary() else {
        note_skip("srtc-cad not built (cargo build --release -p srtc-cad)");
        return;
    };
    let tmp = tempfile::tempdir().unwrap();
    let radius_mm = 40.0;
    let artifact = make_primitive(tmp.path(), "sphere", radius_mm);

    let got = distribution_for(&artifact, radius_mm * 0.1 * 10.0, RayGrid::new(64, 32));

    let spread = (got.max_al_equiv_mm - got.min_al_equiv_mm) / radius_mm;
    assert!(
        spread < 0.02,
        "chord spread {:.3}% of the radius (min {:.4}, max {:.4} mm) — \
         a sphere's chords from the centre are all equal",
        spread * 100.0,
        got.min_al_equiv_mm,
        got.max_al_equiv_mm
    );

    // Tessellation inscribes the true surface, so the mesh may only undershoot.
    let rel = (got.mean_al_equiv_mm - radius_mm) / radius_mm;
    assert!(
        rel <= 0.002 && rel > -0.02,
        "mean chord {:.4} mm vs radius {radius_mm:.1} mm ({:+.3}%) — \
         tessellation should inscribe, not circumscribe",
        got.mean_al_equiv_mm,
        rel * 100.0
    );
}
