//! The adjoint must fold the environment where a particle LEAVES the geometry,
//! not where it first enters a void.
//!
//! A STEP assembly deck has one void cell that is both the gap between parts and
//! the space around them. Folding on first entry into that cell counted only the
//! shielding of the part a history started in: a 409-detector all-aluminium truck
//! read 2.5x the curve-mode raytrace, and the case below — two nested 5 mm shells
//! sharing one void cell — read the dose behind 5 mm (1.49 rad/day, AP9) instead
//! of the dose behind 10 mm (0.98).
//!
//! Three decks with the same 10 mm of aluminium between the detector and space
//! must therefore agree: one shell, two shells with an explicit outer source
//! shell, and two shells in the assembly layout.
#![cfg(feature = "geometry_3d")]

use std::path::{Path, PathBuf};
use std::process::Command;

const AP9: &str = "test_spectrums/350x350x53_export/350x350x53.AP9.output_mean_fluenceIntv.txt";

const ONE_SHELL: &str = "\
c one 10 mm Al shell; the void around it is the source region
1 SO 5
2 SO 6
3 SO 50
10 0 -1 imp=1.0
20 182 -2.6989 1 -2 imp=1.0
30 0 2 -3 imp=1.0
50 0 3 imp=0.0
FC1 NAME=center TYPE POINT 0 0 0
";

const TWO_SHELLS_SOURCE_SHELL: &str = "\
c two 5 mm Al shells; gap and surroundings are one void; a separate source shell
1 SO 5
2 SO 5.5
3 SO 20
4 SO 20.5
5 SO 50
6 SO 51
10 0 -1 imp=1.0
20 182 -2.6989 1 -2 imp=1.0
30 182 -2.6989 3 -4 imp=1.0
40 0 (2 -3):(4 -5) imp=1.0
45 0 5 -6 imp=1.0
50 0 6 imp=0.0
FC1 NAME=center TYPE POINT 0 0 0
";

const TWO_SHELLS_ASSEMBLY: &str = "\
c two 5 mm Al shells; gap and surroundings are one void, the source region
1 SO 5
2 SO 5.5
3 SO 20
4 SO 20.5
5 SO 50
10 0 -1 imp=1.0
20 182 -2.6989 1 -2 imp=1.0
30 182 -2.6989 3 -4 imp=1.0
40 0 (2 -3):(4 -5) imp=1.0
50 0 5 imp=0.0
FC1 NAME=center TYPE POINT 0 0 0
";

fn proton_dose(root: &Path, dir: &Path, name: &str, deck: &str, n_cells: usize) -> f64 {
    let lib = root.join("data/processed/jendl-5");
    let geometry = dir.join(format!("{name}.mcnp"));
    std::fs::write(&geometry, deck).unwrap();
    let mut importances = vec!["1.0"; n_cells - 1];
    importances.push("0.0");
    let config = dir.join(format!("{name}.toml"));
    std::fs::write(
        &config,
        format!(
            "mode = \"adjoint\"\nworkflow = \"pure_adjoint\"\nn_histories = 1000\n\
             source_sampling = \"fixed_per_bin\"\noutput_path = \"{out}\"\n\
             geometry_path = \"{geo}\"\nxs_path = \"{lib}\"\nsource_path = \"{lib}\"\n\
             [weight]\nregion_importances = [{imp}]\n\
             detector_response_material = \"silicon\"\ndetector_areal_g_cm2 = 0.1\n\
             adjoint_full_species = true\nweight_diagnostics = false\n",
            out = dir.join(format!("{name}.h5")).display(),
            geo = geometry.display(),
            lib = lib.display(),
            imp = importances.join(", "),
        ),
    )
    .unwrap();
    let report = dir.join(format!("{name}.txt"));
    let status = Command::new(env!("CARGO_BIN_EXE_srtc"))
        .arg("detector-report")
        .arg("--config")
        .arg(&config)
        .arg("--source")
        .arg(format!("AP9 protons:proton:{}", root.join(AP9).display()))
        .args(["--seed", "1", "--output"])
        .arg(&report)
        .env_remove("SRTC_ADJ_FOLD_AT_ESCAPE")
        .output()
        .expect("run srtc detector-report");
    assert!(
        status.status.success(),
        "detector-report failed for {name}: {}",
        String::from_utf8_lossy(&status.stderr)
    );
    let text = std::fs::read_to_string(&report).unwrap();
    let row = text
        .lines()
        .find(|l| l.starts_with("Det1,"))
        .unwrap_or_else(|| panic!("no Det1 row in {name} report"));
    row.split(',').nth(1).unwrap().trim().parse().unwrap()
}

#[test]
fn shielding_beyond_a_void_gap_is_counted() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    if !root
        .join("data/processed/jendl-5/multigroup_coupled.h5")
        .is_file()
    {
        eprintln!("skip: no data/processed/jendl-5 library");
        return;
    }
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("adjoint_escape_fold");
    std::fs::create_dir_all(&dir).unwrap();

    let one = proton_dose(&root, &dir, "one_shell", ONE_SHELL, 4);
    let shelled = proton_dose(&root, &dir, "two_source_shell", TWO_SHELLS_SOURCE_SHELL, 6);
    let assembly = proton_dose(&root, &dir, "two_assembly", TWO_SHELLS_ASSEMBLY, 5);
    eprintln!(
        "AP9 proton dose behind 10 mm Al [rad/day]: one shell {one:.4}, \
               two shells + source shell {shelled:.4}, two shells assembly layout {assembly:.4}"
    );

    // The assembly layout and the explicit source shell are the same problem.
    // Fold-on-entry made this ratio 1.52.
    // Same seed, same transport: equal to 4 figures for 4 seeds (2026-11-28).
    let r = assembly / shelled;
    assert!(
        (0.995..=1.005).contains(&r),
        "assembly-layout void changed the dose: {assembly:.4} vs {shelled:.4} (ratio {r:.3})"
    );
    // Splitting 10 mm into two shells does not change what is in the way.
    // From the centre every line of sight is radial, so both see exactly 10 mm.
    // 4 seeds (2026-11-28): 0.9989 / 0.9999 / 1.0002 / 1.0000 (sd 0.0006);
    // ±2% leaves room for the shells' different lateral scatter.
    let r = assembly / one;
    let (lo, hi) = srtc_rs::testsupport::record_comparison(
        "AP9 proton dose, two 5 mm Al shells vs one 10 mm shell",
        assembly,
        one,
        0.98,
        1.02,
    );
    assert!(
        (lo..=hi).contains(&r),
        "two 5 mm shells {assembly:.4} vs one 10 mm shell {one:.4} (ratio {r:.3}, \
         limits [{lo}, {hi}])"
    );
}
