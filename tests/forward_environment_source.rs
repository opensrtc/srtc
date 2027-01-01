//! A forward `[forward_source]` region source launches the environment from a
//! sphere enclosing every material region, not from the void cell's volume.
//!
//! The volume source birthed uniformly through the named void — which in a STEP
//! assembly deck is also every gap between parts — so part of the environment
//! started inside the shielding: in two nested Al shells sharing one void cell,
//! thickening the outer shell from 5 to 100 mm cut the dose to 0.53 where the
//! same shells with a separate source shell gave 0.115. It also sampled only a
//! fixed +-50 cm box about the origin, and its "per source particle" depended on
//! how much void the deck happened to have.
//!
//! Two checks through `srtc mc3d`:
//! * closed form — the mean flux in an empty ball inside an isotropic field is
//!   the field's fluence, so per-source flux x pi R^2 must equal the spectrum's
//!   total fluence (`environment_area_cm2` in tally.json is that pi R^2);
//! * layout invariance — the assembly layout (gaps and surroundings one void) and
//!   the same shells with a separate source shell are one problem and must give
//!   the same dose.
#![cfg(feature = "geometry_3d")]

use std::path::{Path, PathBuf};
use std::process::Command;

/// Flat 10-20 MeV proton box, 1e6 /cm2/MeV: total fluence 1e7 /cm2.
const SPECTRUM: &str = "#Energy (MeV),Fluence (per cm2 per MeV)\n10,1e6\n20,1e6\n";
const TOTAL_FLUENCE: f64 = 1.0e7;

const VOID_BALL: &str = "\
c empty detector ball; two Al specks give the material bounds
1 SO 1
2 S 5 0 0 0.01
3 S -5 0 0 0.01
4 SO 50
10 0 -1 imp=1.0
20 182 -2.6989 -2 imp=1.0
21 182 -2.6989 -3 imp=1.0
30 0 1 2 3 -4 imp=1.0
50 0 4 imp=0.0
FC1 NAME=ball TYPE VOLUME region_id=0
";

/// Si ball, two 1 mm Al shells; gaps and surroundings one void (assembly layout).
const ASSEMBLY: &str = "\
1 SO 1
2 SO 3
3 SO 3.1
4 SO 8
5 SO 8.1
6 SO 40
10 88 -2.33 -1 imp=1.0
15 0 1 -2 imp=1.0
20 182 -2.6989 2 -3 imp=1.0
30 182 -2.6989 4 -5 imp=1.0
40 0 (3 -4):(5 -6) imp=1.0
50 0 6 imp=0.0
FC1 NAME=si TYPE VOLUME region_id=0
";

/// The same shells with a separate void source shell outside them.
const SOURCE_SHELL: &str = "\
1 SO 1
2 SO 3
3 SO 3.1
4 SO 8
5 SO 8.1
6 SO 40
7 SO 41
10 88 -2.33 -1 imp=1.0
15 0 1 -2 imp=1.0
20 182 -2.6989 2 -3 imp=1.0
30 182 -2.6989 4 -5 imp=1.0
40 0 (3 -4):(5 -6) imp=1.0
45 0 6 -7 imp=1.0
50 0 7 imp=0.0
FC1 NAME=si TYPE VOLUME region_id=0
";

struct Tally {
    flux: f64,
    dose: f64,
    area: f64,
}

fn run(root: &Path, dir: &Path, name: &str, deck: &str, region: usize, n: usize) -> Tally {
    let lib = root.join("data/processed/jendl-5");
    std::fs::write(dir.join(format!("{name}.mcnp")), deck).unwrap();
    std::fs::write(dir.join("spectrum.csv"), SPECTRUM).unwrap();
    let cfg = dir.join(format!("{name}.toml"));
    std::fs::write(
        &cfg,
        format!(
            "mode = \"forward\"\nworkflow = \"pure_forward\"\nn_histories = {n}\n\
             output_path = \"{d}/{name}.h5\"\ngeometry_path = \"{d}/{name}.mcnp\"\n\
             xs_path = \"{lib}\"\nsource_path = \"{lib}\"\n\
             [forward_source]\nregion_id = {region}\nparticle = \"proton\"\n\
             fluence_file = \"{d}/spectrum.csv\"\n[weight]\nweight_diagnostics = false\n",
            d = dir.display(),
            lib = lib.display(),
        ),
    )
    .unwrap();
    let tally = dir.join(format!("{name}.json"));
    let out = Command::new(env!("CARGO_BIN_EXE_srtc"))
        .args(["mc3d", "--config"])
        .arg(&cfg)
        .args(["--seed", "7", "--tally-output"])
        .arg(&tally)
        .env_remove("SRTC_FWD_REGION_VOLUME")
        .output()
        .expect("run srtc mc3d");
    assert!(
        out.status.success(),
        "srtc mc3d failed for {name}: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let log = String::from_utf8_lossy(&out.stdout);
    let det = log
        .lines()
        .find(|l| l.contains("detector   1"))
        .unwrap_or_else(|| panic!("no detector line for {name}:\n{log}"));
    let grab = |key: &str| -> f64 {
        let rest = &det[det.find(key).unwrap() + key.len()..];
        rest.split_whitespace().next().unwrap().parse().unwrap()
    };
    let v: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&tally).unwrap()).unwrap();
    Tally {
        flux: grab("flux = "),
        dose: grab("dose = "),
        area: v["environment_area_cm2"]
            .as_f64()
            .expect("tally.json carries environment_area_cm2"),
    }
}

fn setup() -> Option<(PathBuf, PathBuf)> {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    if !root
        .join("data/processed/jendl-5/multigroup_coupled.h5")
        .is_file()
    {
        eprintln!("skip: no data/processed/jendl-5 library");
        return None;
    }
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("forward_environment_source");
    std::fs::create_dir_all(&dir).unwrap();
    Some((root, dir))
}

#[test]
fn empty_ball_sees_the_environment_fluence() {
    let Some((root, dir)) = setup() else { return };
    let t = run(&root, &dir, "void_ball", VOID_BALL, 3, 2_000_000);
    let r = t.flux * t.area / TOTAL_FLUENCE;
    eprintln!(
        "flux x pi R^2 / total fluence = {r:.4} (R^2 pi = {:.3} cm2)",
        t.area
    );
    // Only ~1/64 of the launches cross the R = 5 ball inside the R = 40 source
    // sphere: 200 000 of them scattered by 2%.
    let (lo, hi) = srtc_rs::testsupport::record_comparison(
        "empty ball in 10-20 MeV protons: flux x launch area / environment fluence",
        t.flux * t.area,
        TOTAL_FLUENCE,
        0.90,
        1.10,
    );
    assert!(
        (lo..=hi).contains(&r),
        "per-source flux x pi R^2 = {:.4e}, environment fluence {TOTAL_FLUENCE:.4e} \
         (ratio {r:.4}, limits {lo:.4}-{hi:.4})",
        t.flux * t.area
    );
}

#[test]
fn assembly_void_and_source_shell_are_the_same_problem() {
    let Some((root, dir)) = setup() else { return };
    let asm = run(&root, &dir, "assembly", ASSEMBLY, 4, 20_000);
    let shell = run(&root, &dir, "source_shell", SOURCE_SHELL, 5, 20_000);
    eprintln!(
        "Si dose per source: assembly {:.6e}, source shell {:.6e}",
        asm.dose, shell.dose
    );
    assert!(asm.dose > 0.0, "no dose scored");
    // Same launch sphere, same seed: the two decks must transport identically.
    assert_eq!(asm.area, shell.area, "launch spheres differ");
    let r = asm.dose / shell.dose;
    // Identical to all printed digits for every seed tried (2026-11-28); the
    // only slack needed is the 7-figure log format the dose is parsed from.
    assert!(
        (r - 1.0).abs() <= 1e-5,
        "assembly layout {:.6e} vs source shell {:.6e} (ratio {r:.4})",
        asm.dose,
        shell.dose
    );
}
