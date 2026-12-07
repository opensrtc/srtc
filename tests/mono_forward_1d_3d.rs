//! Mono-energetic 1D Spherical4Pi vs 3D solid-Si-sphere forward comparison:
//! 100 MeV protons through 0.1 / 1 / 10 mm Al, dose agreeing within 4σ + 3%.

#[cfg(feature = "geometry_3d")]
#[test]
fn mono_proton_100mev_forward_1d_matches_3d() {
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
        32_000,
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
    let headers = rdr.headers().expect("csv header").clone();
    let col = |name: &str| {
        headers
            .iter()
            .position(|h| h == name)
            .unwrap_or_else(|| panic!("column {name} in {}", csv.display()))
    };
    let (c_mm, c_1d, c_1d_sd, c_3d, c_3d_sd) = (
        col("shield_mm"),
        col("dose_1d_rad_day"),
        col("dose_1d_std_rad"),
        col("dose_3d_rad_day"),
        col("dose_3d_std_rad"),
    );
    let mut rows = 0;
    for row in rdr.records() {
        let row = row.expect("csv row");
        let get = |c: usize| -> f64 { row.get(c).expect("cell").parse().expect("number") };
        let (mm, d1, s1, d3, s3) = (get(c_mm), get(c_1d), get(c_1d_sd), get(c_3d), get(c_3d_sd));
        // The 1D Spherical4Pi engine and the 3D forward sphere solve the same
        // problem: a 100 MeV proton barely slows in ≤ 10 mm Al, so the two
        // must agree within their combined statistics plus 3% for the
        // geometry models.
        let tol = 4.0 * (s1 * s1 + s3 * s3).sqrt() + 0.03 * d1;
        println!(
            "{mm:>5} mm: 1D {d1:.4e} ± {s1:.1e}, 3D {d3:.4e} ± {s3:.1e}, 3D/1D {:.3}, \
             |Δ|/tol {:.2}",
            d3 / d1,
            (d3 - d1).abs() / tol
        );
        assert!(
            d1 > 0.0 && d3 > 0.0,
            "{mm} mm: a zero dose (1D {d1}, 3D {d3})"
        );
        assert!(
            (d3 - d1).abs() <= tol,
            "{mm} mm Al: 3D {d3:.4e} ± {s3:.1e} vs 1D {d1:.4e} ± {s1:.1e} differ by more \
             than 4σ + 3%"
        );
        rows += 1;
    }
    assert_eq!(rows, 3, "expected one row per shield in {}", csv.display());
}
