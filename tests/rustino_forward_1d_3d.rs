//! Rustino zero-σ 1D Spherical4Pi vs 3D solid-Si-sphere forward comparison.
//!
//! Wraps `validation::rustino_forward_1d_3d_compare` (1D `TransportEngine` vs 3D MC).
//! See `docs/TEST_AUDIT.md`.

#[cfg(feature = "geometry_3d")]
#[test]
fn phits_void_sphere_deck_mat_zero_smoke() {
    let out = tempfile::tempdir().expect("tempdir");
    let deck = out.path().join("void.inp");
    let si_r = srtc_rs::mc3d::spherical_forward_run::default_si_sphere_radius_cm(0.01);
    srtc_rs::validation::rustino_forward_1d_3d_compare::write_phits_void_sphere_deck(
        &deck, 1.0, 100.0, si_r, 5_000,
    )
    .expect("write deck");
    let text = std::fs::read_to_string(&deck).expect("read deck");
    assert!(
        text.contains("s-type =   9"),
        "expected isotropic shell source"
    );
    assert!(text.contains("dir =  iso"), "expected dir=iso");
    assert!(
        text.contains("10   0   -1"),
        "expected inner void mat=0 Si cell"
    );
    assert!(
        !text.contains("-1.e-12"),
        "trace density should not be used"
    );
    assert!(
        text.contains("[ M a t e r i a l ]"),
        "PHITS requires a material section"
    );
    assert!(
        text.contains("m1  H  1.0"),
        "dummy material for PHITS hatch"
    );
}

#[cfg(feature = "geometry_3d")]
#[test]
fn rustino_100mev_forward_1d_3d_smoke() {
    use std::path::Path;

    let data = Path::new("data/processed/jendl-5");
    if !data.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip rustino_forward_1d_3d: missing {}", data.display());
        return;
    }

    let out = tempfile::tempdir().expect("tempdir");
    srtc_rs::validation::rustino_forward_1d_3d_compare::compare_rustino_forward_1d_3d(
        data,
        data,
        out.path(),
        100.0,
        0.01,
        2_000,
        2_000,
        42,
        &[0.1, 1.0, 10.0],
        None,
        true,
    )
    .expect("rustino forward 1d/3d compare");

    let csv = out
        .path()
        .join("rustino_forward_1d_3d_rustino_100p000000MeV.csv");
    assert!(csv.is_file(), "missing {}", csv.display());

    // The writer puts a `# srtc_commit=...` provenance line first.
    let mut rdr = csv::ReaderBuilder::new()
        .comment(Some(b'#'))
        .from_path(&csv)
        .expect("read csv");
    let mut saw_thin_nonzero = false;
    for row in rdr.records() {
        let row = row.expect("csv row");
        let shield_mm: f64 = row.get(1).expect("shield_mm").parse().expect("parse mm");
        let track_3d: f64 = row.get(6).expect("track_3d").parse().expect("parse track");
        if shield_mm <= 1.0 && track_3d > 0.0 {
            saw_thin_nonzero = true;
        }
    }
    assert!(
        saw_thin_nonzero,
        "expected non-zero 3D track length at thin Al (0.1–1 mm) in {}",
        csv.display()
    );
}

#[cfg(feature = "geometry_3d")]
#[test]
fn parse_mono_phits_track_smoke() {
    use srtc_rs::mc3d::slab::sphere_volume_and_mass;
    use srtc_rs::mc3d::spherical_forward_run::default_si_sphere_radius_cm;
    use srtc_rs::physics::MaterialKind;

    let path = std::path::Path::new(
        "tests/comparisons/mono_forward_1d_3d/phits_runs/mono_void_0p1mm.inp/track_si.out",
    );
    if !path.is_file() {
        eprintln!("skip parse_mono_phits_track: missing {}", path.display());
        return;
    }
    let si_r = default_si_sphere_radius_cm(0.01);
    let (vol, _) = sphere_volume_and_mass(si_r, MaterialKind::Si.density_g_cm3());
    let track = srtc_rs::validation::rustino_forward_1d_3d_compare::parse_track_length_per_source(
        path, vol,
    )
    .expect("parse mono track");
    eprintln!("mono phits track parsed: {track:.6e}");
    assert!(
        track > 1e-3,
        "expected integrated track length > 1e-3, got {track}"
    );
}

#[cfg(feature = "geometry_3d")]
#[test]
fn parse_track_fluence_per_source_smoke() {
    use std::path::Path;

    let path = Path::new(
        "tests/comparisons/stratified_forward_rerun/rustino_forward_1d_3d/phits_runs/rustino_void_0p1mm.inp/track_si.out",
    );
    if !path.is_file() {
        eprintln!("skip parse_track_fluence: missing {}", path.display());
        return;
    }
    let total =
        srtc_rs::validation::rustino_forward_1d_3d_compare::parse_track_fluence_per_source(path)
            .expect("parse track");
    assert!(total >= 0.0);
}
