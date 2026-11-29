//! Mono-energetic 1D Spherical4Pi vs 3D solid-Si-sphere forward comparison.

#[cfg(feature = "geometry_3d")]
#[test]
fn mono_proton_100mev_forward_1d_3d_smoke() {
    use std::path::Path;

    let data = Path::new("data/processed/jendl-5");
    if !data.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip mono_forward_1d_3d: missing {}", data.display());
        return;
    }

    let out = tempfile::tempdir().expect("tempdir");
    srtc_rs::validation::mono_forward_1d_3d_compare::compare_mono_forward_1d_3d(
        data,
        data,
        out.path(),
        srtc_rs::physics::ParticleKind::Proton,
        100.0,
        0.01,
        2_000,
        2_000,
        42,
        &[0.1, 1.0, 10.0],
        None,
        true,
    )
    .expect("mono forward 1d/3d compare");

    let csv = out
        .path()
        .join("mono_forward_1d_3d_proton_100p000000MeV.csv");
    assert!(csv.is_file(), "missing {}", csv.display());

    // The writer puts a `# srtc_commit=...` provenance line first.
    let mut rdr = csv::ReaderBuilder::new()
        .comment(Some(b'#'))
        .from_path(&csv)
        .expect("read csv");
    let mut saw_thin_nonzero = false;
    for row in rdr.records() {
        let row = row.expect("csv row");
        let shield_mm: f64 = row.get(2).expect("shield_mm").parse().expect("parse mm");
        let dose_3d: f64 = row.get(6).expect("dose_3d").parse().expect("parse dose");
        if shield_mm <= 1.0 && dose_3d > 0.0 {
            saw_thin_nonzero = true;
        }
    }
    assert!(
        saw_thin_nonzero,
        "expected non-zero 3D dose at thin Al (0.1–1 mm) in {}",
        csv.display()
    );
}
