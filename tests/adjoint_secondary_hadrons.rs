//! Secondary protons and neutrons at a point: the 3D adjoint against the 3D forward.
//!
//! Both read one transfer operator, so behind a shield they must find the same
//! fluence of what protons make in it. Until 2026-12-25 they did not: an
//! energy-ratio factor on every adjoint hadron jump, and a redraw loop that gave up
//! on slow protons, left the adjoint's secondaries below 100 MeV at 0.01–0.3 of the
//! forward ones. Total dose hid it, being mostly primaries; displacement damage behind
//! thick shields is mostly these neutrons.
//!
//! 300–600 MeV protons on a 10 cm aluminium shell round a cavity. Forward: track
//! length in an air ball of 8 cm. Adjoint: three points at the radii that split the
//! ball's volume evenly, the scored dose divided by its response.
#![cfg(feature = "geometry_3d")]

use std::path::Path;
use std::process::Command;

const SHELL: &str = "15 0 1 -2 imp=1.0\n20 182 -2.6989 2 -3 imp=1.0\n\
                     25 0 3 -4 imp=1.0\n30 0 4 imp=0.0\n";
/// Bands [MeV] and what is accepted of adjoint ÷ forward. Measured 0.91–1.04 with
/// 6 million forward histories; at the million run here the forward errors are
/// 2–5% for neutrons and 8% for 5–20 MeV protons.
const NEUTRON: [(f64, f64, f64, f64); 4] = [
    (0.1, 1.0, 0.85, 1.15),
    (1.0, 5.0, 0.82, 1.15),
    (5.0, 20.0, 0.80, 1.25),
    (20.0, 100.0, 0.78, 1.25),
];
const PROTON: [(f64, f64, f64, f64); 2] = [(5.0, 20.0, 0.65, 1.35), (20.0, 100.0, 0.82, 1.18)];

fn run(lib: &Path, name: &str, detectors: &str, head: &str, weight: &str) -> serde_json::Value {
    let dir = std::env::temp_dir().join(format!("srtc-secondaries-{}-{name}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(
        dir.join("g.mcnp"),
        format!(
            "c shell\n1 SO 8\n2 SO 10\n3 SO 20\n4 SO 36\n\
             10 129 -0.001205 -1 imp=1.0\n{SHELL}{detectors}"
        ),
    )
    .unwrap();
    std::fs::write(
        dir.join("source.txt"),
        "# Energy levels (MeV): 300 350 400 450 500 550 600\n# mjd,x,y,z,fluence\n\
         57024.0,0.0,0.0,0.0,1e3,1e3,1e3,1e3,1e3,1e3,1e3\n",
    )
    .unwrap();
    std::fs::write(
        dir.join("c.toml"),
        format!(
            "{head}geometry_path = \"g.mcnp\"\nxs_path = \"{lib}\"\nsource_path = \"{lib}\"\n\
             output_path = \"o.h5\"\n[forward_source]\nregion_id = 3\nparticle = \"proton\"\n\
             fluence_file = \"source.txt\"\n[weight]\n\
             region_importances = [1.0, 1.0, 1.0, 1.0, 0.0]\nweight_diagnostics = false\n{weight}",
            lib = lib.display()
        ),
    )
    .unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_srtc"))
        .current_dir(&dir)
        .args([
            "mc3d",
            "--config",
            "c.toml",
            "--seed",
            &std::env::var("SRTC_SECONDARIES_SEED").unwrap_or_else(|_| "1".into()),
            "--tally-output",
            "t.json",
        ])
        .output()
        .expect("run srtc mc3d");
    assert!(
        out.status.success(),
        "{name}: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let text = std::fs::read_to_string(dir.join("t.json")).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    serde_json::from_str(&text).unwrap()
}

fn floats(v: &serde_json::Value) -> Vec<f64> {
    v.as_array()
        .expect("array")
        .iter()
        .map(|x| x.as_f64().unwrap())
        .collect()
}

/// A hard proton spectrum behind 50 g/cm², dose against Geant4
/// (`geant4/sphere_dose/reference/hard_protons.csv`, ±0.5%). Secondaries carry a
/// third of it, so this read 0.67 / 0.66 with neutrons and 0.64 without. Seeds 1–3,
/// 2026-12-25: with 1.01 / 0.99 (sd 0.005 / 0.02), without 0.91 / 0.90.
#[test]
fn hard_proton_dose_matches_geant4() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let lib = root.join("data/processed/jendl-5");
    if !lib.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("adjoint_secondary_hadrons: no jendl-5 library");
        return;
    }
    let read = |f: &str| std::fs::read_to_string(root.join("geant4/sphere_dose").join(f)).unwrap();
    let (mut energies, mut values) = (Vec::new(), Vec::new());
    for l in read("spectra/hard_protons.txt").lines() {
        if let Some((e, v)) = l.split_once(' ').filter(|_| !l.starts_with('#')) {
            energies.push(e.to_string());
            values.push(v.to_string());
        }
    }
    let spectrum = format!(
        "# Energy levels (MeV): {}\n# mjd,x,y,z,fluence\n57024.0,0.0,0.0,0.0,{}\n",
        energies.join(" "),
        values.join(",")
    );
    let reference = read("reference/hard_protons.csv");
    let mut failures = Vec::new();
    for (shield, material, density) in [("al", 182, 2.6989), ("fe", 271, 7.874)] {
        let row: Vec<&str> = reference
            .lines()
            .find(|l| l.starts_with(&format!("proton,{shield},")))
            .expect("reference row")
            .split(',')
            .collect();
        let f = |i: usize| row[i].parse::<f64>().unwrap();
        let (cavity, outer) = (f(3) / 10.0, (f(3) + f(2)) / 10.0);
        for (neutrons, lo, hi) in [(true, 0.90, 1.10), (false, 0.80, 1.00)] {
            let dir = std::env::temp_dir().join(format!(
                "srtc-hard-protons-{}-{shield}-{neutrons}",
                std::process::id()
            ));
            std::fs::create_dir_all(&dir).unwrap();
            std::fs::write(dir.join("source.txt"), &spectrum).unwrap();
            std::fs::write(
                dir.join("g.mcnp"),
                format!(
                    "c shell\n1 SO {cavity}\n2 SO {outer}\n3 SO {}\n10 0 -1 imp=1.0\n\
                     20 {material} -{density} 1 -2 imp=1.0\n25 0 2 -3 imp=1.0\n\
                     30 0 3 imp=0.0\nFC1 TYPE POINT 0 0 0\n",
                    1.3 * outer
                ),
            )
            .unwrap();
            std::fs::write(
                dir.join("c.toml"),
                format!(
                    "mode = \"adjoint\"\nworkflow = \"pure_adjoint\"\nn_histories = 1000\n\
                     source_sampling = \"fixed_per_bin\"\noutput_path = \"o.h5\"\n\
                     geometry_path = \"g.mcnp\"\nxs_path = \"{lib}\"\nsource_path = \"{lib}\"\n\
                     [forward_source]\nregion_id = 2\nparticle = \"proton\"\n\
                     fluence_file = \"source.txt\"\ntransport_geometry = \"spherical_4pi\"\n\
                     [weight]\nregion_importances = [1.0, 1.0, 1.0, 0.0]\n\
                     detector_response_material = \"silicon\"\ndetector_areal_g_cm2 = 0.0233\n\
                     adjoint_full_species = true\nadjoint_point_detector_id = 1\n\
                     weight_diagnostics = false\nadjoint_neutrons = {neutrons}\n",
                    lib = lib.display()
                ),
            )
            .unwrap();
            let out = Command::new(env!("CARGO_BIN_EXE_srtc"))
                .current_dir(&dir)
                .args(["mc3d", "--config", "c.toml", "--seed", "1"])
                .args(["--tally-output", "t.json"])
                .output()
                .expect("run srtc mc3d");
            assert!(
                out.status.success(),
                "{}",
                String::from_utf8_lossy(&out.stderr)
            );
            let text = std::fs::read_to_string(dir.join("t.json")).unwrap();
            let _ = std::fs::remove_dir_all(&dir);
            let t: serde_json::Value = serde_json::from_str(&text).unwrap();
            let dose = t["detectors"][0]["dose"].as_f64().unwrap();
            let what = if neutrons { "with" } else { "without" };
            let case =
                format!("hard protons behind 50 g/cm2 {shield}: adjoint {what} neutrons / Geant4");
            println!("{case}: {:.3}", dose / f(5));
            let (lo, hi) = srtc_rs::testsupport::record_comparison(&case, dose, f(5), lo, hi);
            if !(lo..=hi).contains(&(dose / f(5))) {
                failures.push(format!("{case}: {:.3} outside [{lo}, {hi}]", dose / f(5)));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn secondary_hadron_fluence_matches_the_forward_run() {
    let lib = Path::new(env!("CARGO_MANIFEST_DIR")).join("data/processed/jendl-5");
    if !lib.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("adjoint_secondary_hadrons: no jendl-5 library");
        return;
    }
    let forward = run(
        &lib,
        "forward",
        "FC1 TYPE VOLUME region_id=0\n",
        "mode = \"forward\"\nworkflow = \"pure_forward\"\nn_histories = 1500000\n\
         source_sampling = \"population\"\n",
        "",
    );
    let groups = &forward["groups"];
    let n = |k: &str| groups[k].as_u64().unwrap() as usize;
    let energy = floats(&groups["energy_mev"]);
    let protons = n("n_electron") + n("n_photon");
    let neutrons = protons + n("n_hadron");
    let area = forward["environment_area_cm2"].as_f64().unwrap();
    let there: Vec<f64> = floats(&forward["detectors"][0]["flux"])
        .iter()
        .map(|f| f * area)
        .collect();

    let mut here = vec![0.0; there.len()];
    for (k, r) in [4.370, 6.105, 7.269].iter().enumerate() {
        let t = run(
            &lib,
            &format!("adjoint{k}"),
            &format!("FC1 TYPE POINT 0 0 {r}\n"),
            "mode = \"adjoint\"\nworkflow = \"pure_adjoint\"\nn_histories = 1000\n\
             source_sampling = \"fixed_per_bin\"\n",
            "detector_response_material = \"silicon\"\ndetector_areal_g_cm2 = 0.0233\n\
             adjoint_full_species = true\nadjoint_point_detector_id = 1\nadjoint_neutrons = true\n",
        );
        let rad = srtc_rs::MEV_TO_J * 1.0e3 * srtc_rs::J_PER_KG_TO_RAD;
        let (score, response) = (floats(&t["adjoint_spectrum"]), floats(&t["response"]));
        for ((h, s), r) in here.iter_mut().zip(score).zip(response) {
            if r > 0.0 {
                *h += s / rad / r / 3.0;
            }
        }
    }

    let mut failures = Vec::new();
    for (what, first, len, bands) in [
        ("proton", protons, n("n_hadron"), &PROTON[..]),
        ("neutron", neutrons, n("n_neutron"), &NEUTRON[..]),
    ] {
        for &(lo, hi, least, most) in bands {
            let sum = |f: &[f64]| -> f64 {
                (first..first + len)
                    .filter(|&g| (lo..hi).contains(&energy[g]))
                    .map(|g| f[g])
                    .sum()
            };
            let r = sum(&here) / sum(&there);
            let case = format!("{what} fluence {lo}-{hi} MeV behind 10 cm Al: adjoint / forward");
            println!("{case}: {r:.3}");
            let (lo, hi) = srtc_rs::testsupport::record_ratio(&case, r, least, most);
            if !(lo..=hi).contains(&r) {
                failures.push(format!("{case}: {r:.3} outside [{lo}, {hi}]"));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
