//! Mono-energetic 1D Spherical4Pi vs 3D solid-Si-sphere forward comparison:
//! 100 MeV protons through 0.1 / 1 / 10 mm Al, dose agreeing within 3% + 4σ, σ below 1.5%.

#[cfg(feature = "geometry_3d")]
#[test]
fn mono_proton_100mev_forward_1d_matches_3d() {
    use std::path::Path;

    let data = Path::new("data/processed/jendl-5");
    if !data.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("missing {}", data.display()));
        return;
    }

    // The source sphere grows with the shield and the detector does not: 87%, 33%
    // and 1.4% of the histories reach it.
    for (shield_mm, histories_3d) in [(0.1, 32_000), (1.0, 64_000), (10.0, 650_000)] {
        check(data, shield_mm, histories_3d);
    }
}

#[cfg(feature = "geometry_3d")]
fn check(data: &std::path::Path, shield_mm: f64, histories_3d: usize) {
    let out = tempfile::tempdir().expect("tempdir");
    srtc_rs::validation::mono_forward_1d_3d_compare::compare_mono_forward_1d_3d(
        data,
        data,
        out.path(),
        srtc_rs::physics::ParticleKind::Proton,
        100.0,
        0.01,
        20_000,
        histories_3d,
        42,
        &[shield_mm],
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
        // Both engines solve the same problem. The 3D reads 3-4% high: about 1% is
        // the proton slowing down inside the 1.3 mm Si ball, which the 1D's 0.1 mm
        // detector does not see; the cause of the rest is unknown. The seeds
        // scatter about twice as much as the error the 3D run reports.
        let sigma = (s1 * s1 + s3 * s3).sqrt();
        println!(
            "{mm:>5} mm: 1D {d1:.4e} ± {s1:.1e}, 3D {d3:.4e} ± {s3:.1e}, 3D/1D {:.3}",
            d3 / d1
        );
        assert!(
            d1 > 0.0 && d3 > 0.0,
            "{mm} mm: a zero dose (1D {d1}, 3D {d3})"
        );
        let (lo, hi) = srtc_rs::testsupport::record_comparison(
            &format!("100 MeV protons through {mm} mm Al: 3D forward / 1D dose"),
            d3,
            d1,
            0.91,
            1.09,
        );
        assert!(
            (lo..=hi).contains(&(d3 / d1)),
            "{mm} mm Al: 3D {d3:.4e} ± {s3:.1e} over 1D {d1:.4e} ± {s1:.1e} is outside [{lo}, {hi}]"
        );
        // The band is only as good as its σ.
        assert!(
            sigma < 0.015 * d1,
            "{mm} mm: σ is {:.1}%",
            100.0 * sigma / d1
        );
        rows += 1;
    }
    assert_eq!(rows, 1, "expected one row in {}", csv.display());
}
