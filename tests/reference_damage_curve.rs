//! `srtc dose-depth-curve --damage-material`: displacement damage against depth
//! from the 1D engine, against Geant4.
//!
//! Two references score damage as track length × NIEL with the curves SRTC folds,
//! so SRTC ÷ Geant4 compares transport and the part's response, not the NIEL:
//!
//! - `thin_cell_ddd/`: silicon behind 1–500 µm of aluminium. The arriving protons
//!   are soft and stop in the part, which the fold used to ignore: 4.9 of Geant4 at
//!   1 µm, and electrons 1.27 from those below the damage threshold (2026-12-25).
//!   `contact_electron.csv` carries the electrons to 1 and 2 mm.
//! - `deep_damage.csv`: a 100 µm silicon part in a cavity behind 1–200 mm of
//!   aluminium, 50 mm of iron and 200 mm of polyethylene, with the neutrons protons
//!   make in the shield. Its electron rows are for the 3D adjoint only: the 1D
//!   curve's part touches the shield, and in a cavity it reads 1.6–2.6 high.
//!
//! Neutron damage reads 1.2–1.9 of Geant4's FTFP_BERT. Its own nuclear models spread
//! over 20% (BERT-HP 0.96, INCL 1.13, BIC 1.17 of FTFP_BERT behind 100 mm), and
//! straight-ahead transport keeps every neutron on the axis. Bands: three seeds'
//! mean ± max(4 sd, 10%).
//!
//! The 3D adjoint is held to the same deep rows (`[displacement_damage]`): total
//! damage 1.02–1.16 to 27 g/cm², its neutrons 0.87–1.48.

use std::path::Path;
use std::process::Command;

const REFERENCE: &str = "geant4/sphere_dose/reference";

/// Seed of every run; `SRTC_DAMAGE_SEED` overrides.
fn seed() -> String {
    std::env::var("SRTC_DAMAGE_SEED").unwrap_or_else(|_| "1".into())
}

/// (proton, electron, neutron) damage [MeV/g/day] in silicon behind each depth.
fn curve(lib: &Path, particle: &str, um: f64, args: &[&str], neutrons: bool) -> Vec<[f64; 3]> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let dir = std::env::temp_dir().join(format!(
        "srtc-damage-curve-{}-{particle}-{um}-{}",
        std::process::id(),
        args.join("_").replace([',', ' '], "-")
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let spectrum = root
        .join("geant4/sphere_dose/spectra")
        .join(match particle {
            "proton" => "ap9_proton.txt",
            _ => "ae9_electron.txt",
        });
    let csv: String = std::fs::read_to_string(&spectrum)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split_whitespace().collect::<Vec<_>>().join(",") + "\n")
        .collect();
    std::fs::write(dir.join("s.csv"), csv).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_srtc"))
        .current_dir(&dir)
        .args(["dose-depth-curve", "--spectrum-csv", "s.csv"])
        .args(["--particle", particle, "--damage-material", "si"])
        .args(["--damage-thickness-um", &um.to_string()])
        .args(["--histories-per-bin", "1500", "--seed", &seed()])
        .args(["--transport-geometry", "spherical_4pi", "--out", "c.csv"])
        .arg("--data-dir")
        .arg(lib)
        .args(args)
        .output()
        .expect("run srtc");
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let text = std::fs::read_to_string(dir.join("c.csv")).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap().split(',').map(str::trim).collect();
    let column = |p: &str| {
        head.iter()
            .position(|h| h.starts_with(&format!("niel_{p}")))
    };
    // No neutron column where the library has no neutron data: not a zero.
    assert_eq!(column("neutron").is_some(), neutrons, "{head:?}");
    lines
        .take_while(|l| !l.is_empty())
        .map(|l| {
            let f: Vec<f64> = l.split(',').map(|x| x.trim().parse().unwrap()).collect();
            let at = |p| column(p).map_or(0.0, |i| f[i]);
            let d = [at("proton"), at("electron"), at("neutron")];
            assert!((at("total") - d.iter().sum::<f64>()).abs() <= 1e-5 * at("total"));
            d
        })
        .collect()
}

fn rows(file: &str) -> Vec<Vec<String>> {
    std::fs::read_to_string(Path::new(REFERENCE).join(file))
        .unwrap_or_else(|e| panic!("{file}: {e}"))
        .lines()
        .filter(|l| l.starts_with("proton,") || l.starts_with("electron,"))
        .map(|l| l.split(',').map(String::from).collect())
        .collect()
}

struct Gate(Vec<String>);

impl Gate {
    fn check(&mut self, case: String, srtc: f64, geant4: f64, (lo, hi): (f64, f64)) {
        println!("{case}: {:.3}", srtc / geant4);
        let (lo, hi) = srtc_rs::testsupport::record_comparison(&case, srtc, geant4, lo, hi);
        if !(lo..=hi).contains(&(srtc / geant4)) {
            self.0
                .push(format!("{case}: {:.3} outside [{lo}, {hi}]", srtc / geant4));
        }
    }
}

#[test]
fn damage_against_depth_matches_geant4() {
    let lib = Path::new(env!("CARGO_MANIFEST_DIR")).join("data/processed/jendl-5");
    if !lib.join("em_stopping.h5").is_file() {
        srtc_rs::testsupport::note_skip("reference_damage_curve: no jendl-5 library");
        return;
    }
    let neutrons = !srtc_data::library_omits_neutrons(&lib);
    let mut gate = Gate(Vec::new());

    // Micrometres: the part's own response.
    let thin = rows("thin_cell_ddd/thin_cell_ddd.csv");
    const SHELLS_MM: &str = "0.001,0.005,0.01,0.05,0.1,0.5";
    for (particle, radius_um) in [("proton", 75.0), ("proton", 7.5), ("electron", 75.0)] {
        // The part is the ball's mean chord. The ball sees the shell at a slant,
        // which costs soft protons up to 15% more behind 5–100 µm.
        let part = 4.0 / 3.0 * radius_um;
        let got = curve(&lib, particle, part, &["--depths-mm", SHELLS_MM], neutrons);
        for (mm, d) in SHELLS_MM.split(',').zip(got) {
            let um = mm.parse::<f64>().unwrap() * 1000.0;
            let row = thin
                .iter()
                .find(|r| {
                    r[0] == particle
                        && r[1] == "si"
                        && r[2].parse() == Ok(radius_um)
                        && (r[3].parse::<f64>().unwrap() - um).abs() < 1e-6
                })
                .unwrap_or_else(|| panic!("no {particle} {radius_um} {um} row"));
            let (mine, band) = match particle {
                "proton" if um > 100.0 && radius_um < 10.0 => (d[0], (0.60, 1.60)),
                "proton" => (d[0], (0.92, 1.25)),
                _ => (d[1], (0.90, 1.15)),
            };
            gate.check(
                format!("{particle} damage, {part:.0} um Si behind {um} um Al: 1D / Geant4"),
                mine,
                row[6].parse().unwrap(),
                band,
            );
        }
    }

    let contact = rows("thin_cell_ddd/contact_electron.csv");
    let got = curve(&lib, "electron", 100.0, &["--depths-mm", "1,2"], neutrons);
    assert_eq!(contact.len(), got.len());
    for (row, d) in contact.iter().zip(got) {
        gate.check(
            format!(
                "electron damage, 100 um Si touching {} um Al: 1D / Geant4",
                row[3]
            ),
            d[1],
            row[6].parse().unwrap(),
            (0.70, 1.20),
        );
    }

    // Millimetres to decimetres: transport, and the shield's neutrons.
    for r in rows("deep_damage.csv") {
        let (particle, shield, wall) = (r[0].as_str(), r[1].as_str(), &r[2]);
        let (slug, rho) = match shield {
            "al" => ("aluminum", 2.6989),
            "fe" => ("iron", 7.874),
            "pe" => ("polyethylene", 0.94),
            other => panic!("no slug for {other}"),
        };
        if particle == "electron" {
            continue;
        }
        let mm: f64 = wall.parse().unwrap();
        let density = rho.to_string();
        let args = [
            "--material",
            slug,
            "--density",
            &density,
            "--depths-mm",
            wall,
        ];
        let d = curve(&lib, particle, 100.0, &args, neutrons)[0];
        let geant4 = |i: usize| r[i].parse::<f64>().unwrap();
        let name = |p: &str| format!("{p} damage, 100 um Si behind {mm} mm {shield}: 1D / Geant4");
        // Polyethylene reads 0.90 (sd 0.02) and 200 mm of Al
        // 1.18 (0.07) over seeds 1–4 (2026-12-31).
        let band = match (shield, mm * rho / 10.0 > 25.0) {
            ("pe", _) => (0.81, 1.10),
            (_, true) => (0.90, 1.46),
            _ => (0.92, 1.15),
        };
        gate.check(name("proton"), d[0], geant4(7), band);
        // Neutrons that matter: a few percent of the damage and up.
        if neutrons && mm >= 10.0 {
            // PINNED high (module doc), each row at its mean ± max(4 sd, 10%):
            // 1.81 / 1.71 / 1.59 / 1.62 behind 10 / 30 / 100 / 200 mm Al, 1.21
            // behind Fe, 1.63 behind polyethylene (seeds 1–4, 2026-12-31).
            let band = match (shield, mm as u32) {
                ("al", 10) => (1.38, 2.23),
                ("al", 30) => (1.50, 1.92),
                ("al", 100) => (1.43, 1.76),
                ("al", 200) => (1.45, 1.79),
                ("fe", 50) => (1.09, 1.33),
                ("pe", 200) => (1.46, 1.79),
                _ => panic!("no neutron band behind {mm} mm {shield}"),
            };
            let label = name("neutron") + " [PINNED high]";
            gate.check(label, d[2], geant4(11), band);
        }
    }
    assert!(gate.0.is_empty(), "{}", gate.0.join("\n"));
}

/// Damage at the centre of the reference's own cavity, from the 3D adjoint.
#[cfg(feature = "geometry_3d")]
#[test]
fn adjoint_damage_behind_deep_shields_matches_geant4() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let lib = root.join("data/processed/jendl-5");
    if !lib.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("reference_damage_curve: no jendl-5 library");
        return;
    }
    // (particle, shield, wall [mm], material, density, areal scale to Geant4's
    // density, band on the total, band on the neutrons)
    type Band = (f64, f64);
    type Case<'a> = (&'a str, &'a str, &'a str, u16, f64, f64, Band, Option<Band>);
    const CASES: [Case; 4] = [
        ("proton", "al", "10", 182, 2.6989, 1.0, (0.93, 1.13), None),
        (
            "proton",
            "al",
            "100",
            182,
            2.6989,
            1.0,
            (1.03, 1.29),
            Some((1.15, 1.50)),
        ),
        (
            "proton",
            "pe",
            "200",
            235,
            0.93,
            0.94 / 0.93,
            (0.97, 1.21),
            Some((1.25, 1.60)),
        ),
        ("electron", "al", "2", 182, 2.6989, 1.0, (0.93, 1.15), None),
    ];
    let reference = rows("deep_damage.csv");
    let mut gate = Gate(Vec::new());
    for (particle, shield, wall, material, density, scale, total, neutron) in CASES {
        let row = reference
            .iter()
            .find(|r| r[0] == particle && r[1] == shield && r[2] == wall)
            .expect("reference row");
        let cavity: f64 = row[3].parse::<f64>().unwrap() / 10.0;
        let outer = cavity + wall.parse::<f64>().unwrap() / 10.0 * scale;
        let dir = std::env::temp_dir().join(format!(
            "srtc-damage-adjoint-{}-{particle}-{shield}-{wall}",
            std::process::id()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(
            dir.join("g.mcnp"),
            format!(
                "c shell\n1 SO {cavity}\n2 SO {outer}\n3 SO {}\n10 0 -1 imp=1.0\n\
                 20 {material} -{density} 1 -2 imp=1.0\n25 0 2 -3 imp=1.0\n30 0 3 imp=0.0\n\
                 FC1 TYPE POINT 0 0 0\n",
                1.3 * outer
            ),
        )
        .unwrap();
        let spectrum = root.join("test_spectrums/350x350x53_export").join(format!(
            "350x350x53.{}.output_mean_fluenceIntv.txt",
            if particle == "proton" { "AP9" } else { "AE9" }
        ));
        std::fs::write(
            dir.join("c.toml"),
            format!(
                "mode = \"adjoint\"\nworkflow = \"pure_adjoint\"\nn_histories = 1000\n\
                 source_sampling = \"fixed_per_bin\"\noutput_path = \"o.h5\"\n\
                 geometry_path = \"g.mcnp\"\nxs_path = \"{lib}\"\nsource_path = \"{lib}\"\n\
                 [forward_source]\nregion_id = 2\nparticle = \"{particle}\"\n\
                 fluence_file = \"{}\"\ntransport_geometry = \"spherical_4pi\"\n\
                 [weight]\nregion_importances = [1.0, 1.0, 1.0, 0.0]\n\
                 detector_response_material = \"silicon\"\ndetector_areal_g_cm2 = 0.0233\n\
                 adjoint_full_species = true\nadjoint_point_detector_id = 1\n\
                 weight_diagnostics = false\nadjoint_neutrons = {}\n\
                 [displacement_damage]\nmaterials = [\"si\"]\n",
                spectrum.display(),
                neutron.is_some(),
                lib = lib.display(),
            ),
        )
        .unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_srtc"))
            .current_dir(&dir)
            .args(["mc3d", "--config", "c.toml", "--seed", &seed()])
            .args(["--tally-output", "t.json"])
            .output()
            .expect("run srtc mc3d");
        let log = String::from_utf8_lossy(&out.stderr).into_owned();
        assert!(out.status.success(), "{log}");
        let text = std::fs::read_to_string(dir.join("t.json")).unwrap();
        let _ = std::fs::remove_dir_all(&dir);
        let t: serde_json::Value = serde_json::from_str(&text).unwrap();
        let damage = &t["displacement_damage"][0];
        let geant4 = |i: usize| row[i].parse::<f64>().unwrap();
        let name = |p: &str| {
            format!("{p} damage, 100 um Si in a cavity behind {wall} mm {shield}: adjoint / Geant4")
        };
        let mut all = geant4(7) + geant4(9);
        match neutron {
            Some(band) => {
                all += geant4(11);
                let n = damage["by_species"]["neutron"].as_f64().unwrap();
                gate.check(name("neutron"), n, geant4(11), band);
            }
            // Left out: null, not zero.
            None => assert!(damage["by_species"]["neutron"].is_null()),
        }
        let what = if neutron.is_some() {
            format!("{particle}-source total")
        } else {
            format!("{particle}-source, neutrons left out,")
        };
        gate.check(
            name(&what),
            damage["ddd_mev_per_g"].as_f64().unwrap(),
            all,
            total,
        );
    }
    assert!(gate.0.is_empty(), "{}", gate.0.join("\n"));
}
