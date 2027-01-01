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

/// Nothing interacts, so both legs have closed forms: 1D transmission 1, and a
/// 3D track length of V/(πR²) in the Si sphere, R the radius of the source.
#[cfg(feature = "geometry_3d")]
#[test]
fn rustino_track_length_and_transmission_match_the_closed_form() {
    use srtc_rs::mc3d::spherical_forward_run::default_si_sphere_radius_cm;
    use srtc_rs::validation::rustino_gate::sphere_track_length_rel_sigma;
    use std::path::Path;

    let data = Path::new("data/processed/jendl-5");
    if !data.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("missing {}", data.display()));
        return;
    }

    const N_3D: usize = 200_000;
    let out = tempfile::tempdir().expect("tempdir");
    srtc_rs::validation::rustino_forward_1d_3d_compare::compare_rustino_forward_1d_3d(
        data,
        data,
        out.path(),
        100.0,
        0.01,
        2_000,
        N_3D,
        42,
        &[0.1, 1.0, 10.0],
        None,
        true,
    )
    .expect("rustino forward 1d/3d compare");

    let csv = out
        .path()
        .join("rustino_forward_1d_3d_rustino_100p000000MeV.csv");
    // The writer puts a `# srtc_commit=...` provenance line first.
    let mut rdr = csv::ReaderBuilder::new()
        .comment(Some(b'#'))
        .from_path(&csv)
        .unwrap_or_else(|e| panic!("{}: {e}", csv.display()));
    let headers = rdr.headers().expect("csv header").clone();
    let col = |name: &str| {
        headers
            .iter()
            .position(|h| h == name)
            .unwrap_or_else(|| panic!("no column {name}"))
    };
    let (c_mm, c_1d, c_track, c_pencil) = (
        col("shield_mm"),
        col("fluence_1d_source_corrected"),
        col("track_length_3d_per_history"),
        col("mc3d_pencil_track_per_history"),
    );

    // Sphere with the volume of a 1 cm² × 0.01 cm slab.
    let r = (3.0 * 0.01 / (4.0 * std::f64::consts::PI)).cbrt();
    assert!((default_si_sphere_radius_cm(0.01) / r - 1.0).abs() < 1e-12);
    let mut rows = 0;
    for row in rdr.records() {
        let row = row.expect("csv row");
        let get = |c: usize| -> f64 { row[c].parse().expect("number") };
        let (mm, t_1d, track, pencil) = (get(c_mm), get(c_1d), get(c_track), get(c_pencil));
        let r_source = r + mm / 10.0;
        let expected = 0.01 / (std::f64::consts::PI * r_source * r_source);
        let sigma = sphere_track_length_rel_sigma(r, r_source, N_3D);
        println!(
            "{mm} mm: 1D T {t_1d:.6}, 3D track {track:.4e} cm, {:.4} ± {sigma:.4} of V/(πR²)",
            track / expected
        );
        // 0.07% of scatter: see `DEFAULT_TOL_1D_TRANSMISSION_PCT`.
        let (lo, hi) = srtc_rs::testsupport::record_ratio(
            &format!("no interactions, {mm} mm Al: 1D transmission / 1"),
            t_1d,
            0.995,
            1.005,
        );
        assert!(
            (lo..=hi).contains(&t_1d),
            "{mm} mm: 1D transmission {t_1d} outside [{lo}, {hi}]"
        );
        assert!(
            (track / expected - 1.0).abs() < 4.0 * sigma,
            "{mm} mm: 3D track length {track:.4e} cm, closed form {expected:.4e} ± {:.2}%",
            100.0 * sigma
        );
        // A pencil beam through the centre crosses one diameter.
        assert!(
            (pencil / (2.0 * r) - 1.0).abs() < 1e-5,
            "{mm} mm: pencil track {pencil} cm, diameter {}",
            2.0 * r
        );
        rows += 1;
    }
    assert_eq!(rows, 3);
}

/// PHITS `[T-Track]` output, `axis = eng`, cut to two bins: 0.5 × (3 − 1) +
/// 0.25 × (7 − 3) = 2 per cm² per source particle.
#[cfg(feature = "geometry_3d")]
#[test]
fn phits_track_output_integrates_over_energy() {
    use srtc_rs::validation::rustino_forward_1d_3d_compare::{
        parse_track_fluence_per_source, parse_track_length_per_source,
    };

    const TABLE: &str = "\
[ T-Track ]
     unit =    2            # unit is [1/cm^2/MeV/source]
#   num     reg     volume
#     1       10   5.0000E-01
h: n            x        y(all     ),hh0l    n
#  e-lower      e-upper      all        r.err
   1.0000E+00   3.0000E+00   5.0000E-01  0.0100
   3.0000E+00   7.0000E+00   2.5000E-01  0.0200

'no. =  1,  reg = 10'
wt: s(0.7)
   vol  &=&   5.0000E-01 [cm^3]
";
    let dir = tempfile::tempdir().expect("tempdir");
    let write = |name: &str, text: &str| {
        let path = dir.path().join(name);
        std::fs::write(&path, text).expect("write fixture");
        path
    };
    let good = write("track.out", TABLE);
    let fluence = parse_track_fluence_per_source(&good).expect("parse");
    assert!((fluence - 2.0).abs() < 1e-12, "{fluence}");
    let track = parse_track_length_per_source(&good, 0.5).expect("parse");
    assert!((track - 1.0).abs() < 1e-12, "{track}");

    // No result is an error, not a track length of zero.
    let bad_number = write("bad.out", &TABLE.replace("2.5000E-01", "*******"));
    let no_table = write("none.out", "[ T-Track ]\n");
    for path in [bad_number, no_table, dir.path().join("absent.out")] {
        assert!(
            parse_track_fluence_per_source(&path).is_err(),
            "{}",
            path.display()
        );
    }
}
