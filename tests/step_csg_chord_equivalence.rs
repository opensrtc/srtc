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
    let analytic: Vec<(f64, f64)> =
        cube_thickness_histogram(grid.n_azimuth, grid.n_polar, half_cm, density)
            .into_iter()
            .map(|(tau, w)| (tau / (density * 0.1), w))
            .collect();
    let total: f64 = analytic.iter().map(|(_, w)| w).sum();

    // Flat faces tessellate exactly, so only the tracer's surface nudge and the
    // f32 mesh are left.
    const TOL_MM: f64 = 1e-4;
    let extreme = |pick: fn(f64, f64) -> f64| analytic.iter().map(|p| p.0).reduce(pick).unwrap();
    for (what, mesh, expected) in [
        ("mean", got.mean_al_equiv_mm, weighted_mean(&analytic)),
        ("minimum", got.min_al_equiv_mm, extreme(f64::min)),
        ("maximum", got.max_al_equiv_mm, extreme(f64::max)),
    ] {
        println!("cube {what} chord: mesh {mesh:.6} mm, closed form {expected:.6}");
        assert!(
            (mesh - expected).abs() < TOL_MM,
            "{what} chord: mesh {mesh:.6} mm Al-eq, closed form {expected:.6}"
        );
    }

    // The histogram itself: at each bin edge, the solid angle below it, allowing
    // a chord within TOL_MM of the edge to fall on either side.
    assert!(got.bins.len() > 100, "{} bins", got.bins.len());
    let below = |mm: f64| -> f64 {
        let w: f64 = analytic.iter().filter(|p| p.0 <= mm).map(|p| p.1).sum();
        w / total
    };
    for bin in &got.bins {
        let (lo, hi) = (
            below(bin.al_equiv_mm_high - TOL_MM),
            below(bin.al_equiv_mm_high + TOL_MM),
        );
        assert!(
            bin.cumulative_frac > lo - 1e-9 && bin.cumulative_frac < hi + 1e-9,
            "{:.4} of the sky below {:.4} mm, closed form {lo:.4}-{hi:.4}",
            bin.cumulative_frac,
            bin.al_equiv_mm_high
        );
    }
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

    // Facets inscribe the sphere: no chord is longer than the radius, and the
    // shortest is short by the sagitta, 0.02 mm at most (`--lin-defl-mm`).
    println!(
        "sphere chords: {:.6}-{:.6} mm, mean {:.6}",
        got.min_al_equiv_mm, got.max_al_equiv_mm, got.mean_al_equiv_mm
    );
    assert!(
        got.max_al_equiv_mm < radius_mm + 1e-4,
        "longest chord {:.6} mm leaves a sphere of {radius_mm} mm",
        got.max_al_equiv_mm
    );
    assert!(
        got.min_al_equiv_mm > radius_mm - 0.02 - 1e-4,
        "shortest chord {:.6} mm of a {radius_mm} mm sphere meshed to 0.02 mm",
        got.min_al_equiv_mm
    );
}
