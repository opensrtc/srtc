//! The 1D transmitted ELECTRON spectrum behind a thick shield must not collapse.
//!
//! Beyond a primary electron's CSDA range the transmitted electron flux is not
//! "the surviving primaries" — there are none. It is a secondary field: the
//! primaries convert to bremsstrahlung, those photons penetrate far further than
//! any electron, and they regenerate electrons by Compton and pair production
//! throughout the shield, including right at the exit face.
//!
//! This test exists because that field was being deleted. `spherical_4pi`'s
//! semi-analytic electron exit transmission asks "what fraction of electrons of
//! this energy survive crossing this shield", which is built for a PRIMARY
//! entering at the outer face — and it was applied to every electron using the
//! FULL stack thickness, including secondaries born a fraction of a millimetre
//! from the exit. Past the primary range that factor is essentially zero, so the
//! entire secondary field was multiplied away.
//!
//! Measured on the site-plot AE9 case at 10 g/cm² Al, the transmitted electron
//! flux was ~8500x below Geant4 while the bremsstrahlung photon field that
//! creates it agreed to within a factor of 2. Only electrons were affected: the
//! photon model is a flat cone factor with no depth term, and every other
//! species returns 1.0 — which is exactly the signature reported from the
//! published comparison plots.
//!
//! The gates below pin today's measured ratios at ±~4σ (2026-11-28). They are
//! regression pins on the 1D model, not a claim about how well the secondary
//! field matches Geant4; the channel disappearing again fails them by orders of
//! magnitude.

use std::io::Write;
use std::path::Path;

use srtc_rs::io::parse_novice_deck;
use srtc_rs::physics::ParticleKind;
use srtc_rs::transport::{RunRequest, TransportEngine};

const DATA: &str = "data/processed/jendl-5";

/// 5–5.5 MeV electrons: CSDA range in aluminium is ~2.6 g/cm², so at 10 g/cm²
/// every transmitted electron is necessarily secondary.
const MONO_E: &[(f64, f64)] = &[(5.0, 1.0e6), (5.5, 1.0e6)];

/// Well beyond the primary range, and the depth the published plots use.
const DEEP_G_CM2: f64 = 10.0;

fn skip_without_data() -> bool {
    if !Path::new(DATA).join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("electron_secondary_deep_shield: missing {DATA}"));
        return true;
    }
    false
}

fn engine(spectrum_csv: &Path) -> TransportEngine {
    let deck = format!(
        "TITLE ELECTRON_SECONDARY_DEEP\n\
         MATERIAL NAME=AL Z=13 A=26.9815385 DENSITY_G_CM3=2.699\n\
         MATERIAL NAME=SI Z=14 A=28.085 DENSITY_G_CM3=2.33\n\
         SPECTRUM PARTICLE=ELECTRON FILE={} UNIT=PER_DAY_CM2_MEV FORM=DIFFERENTIAL INTERP=LOG_LINEAR\n\
         SHIELD MATERIAL=AL\n\
         DETECTOR MATERIAL=SI THICKNESS_CM=0.01 AREA_CM2=1.0\n\
         PHYSICS DATA_DIR={DATA} PROVIDER=SAMPLE STOPPING=TOTAL EFFECTIVE_CHARGE_SCALING=NO\n\
         TRANSPORT EMIN_MEV=0.1 MAX_STEPS=20000 STEP_FRACTION=0.03 GEOMETRY=SPHERICAL_4PI\n\
         END\n",
        spectrum_csv.display()
    );
    let config = parse_novice_deck(&deck).expect("deck parses");
    TransportEngine::new(config).expect("transport engine")
}

/// Integrated transmitted fluence per species at one depth.
fn transmitted(depth_g_cm2: f64) -> (f64, f64) {
    // A directory per call: the tests of this file run in parallel.
    let dir = tempfile::tempdir().expect("temp dir");
    let csv = dir.path().join("mono_e.csv");
    let mut f = std::fs::File::create(&csv).expect("spectrum csv");
    writeln!(f, "energy_mev,fluence").unwrap();
    for (e, v) in MONO_E {
        writeln!(f, "{e},{v}").unwrap();
    }
    drop(f);

    let result = engine(&csv)
        .run(RunRequest {
            shield_depth_g_cm2: depth_g_cm2,
            history_count: 200_000,
            sampling: Default::default(),
            // SRTC_REF_SEED (default 1): the bands below are seed-scatter pins.
            seed: std::env::var("SRTC_REF_SEED")
                .ok()
                .and_then(|v| v.parse().ok())
                .unwrap_or(1),
            debug: false,
        })
        .expect("transport run");

    let sum = |kind: ParticleKind| -> f64 {
        result
            .spectrum_rows
            .iter()
            .filter(|r| r.particle == Some(kind))
            .map(|r| r.weighted_counts)
            .sum()
    };
    (sum(ParticleKind::Electron), sum(ParticleKind::Photon))
}

/// Behind 10 g/cm² Al — four times the primary CSDA range — there must still be
/// a transmitted electron field, and it must be commensurate with the
/// bremsstrahlung photon field that produces it.
#[test]
fn secondary_electrons_survive_beyond_the_primary_range() {
    if skip_without_data() {
        return;
    }
    let (electrons, photons) = transmitted(DEEP_G_CM2);
    assert!(
        photons > 0.0,
        "no bremsstrahlung photons at {DEEP_G_CM2} g/cm² — the test cannot say \
         anything about the electrons they should be producing"
    );
    let ratio = electrons / photons;
    // 3.9e-5 before the fix (1.7 electrons against 4.4e4 photons).
    let (lo, hi) = srtc_rs::testsupport::record_comparison(
        "transmitted electrons / photons behind 10 g/cm2 Al, over the recorded 0.0140",
        ratio,
        0.0140,
        0.88,
        1.12,
    );
    assert!(
        (lo..=hi).contains(&(ratio / 0.0140)),
        "transmitted electron/photon ratio {ratio:.3e} at {DEEP_G_CM2} g/cm² Al, \
         outside {lo}–{hi} of 0.0140. Far below it (~4e-5) the secondary \
         electron field has collapsed: the geometry exit correction is charging \
         secondaries for shield they were born behind."
    );
}

/// Inside the primary range the correction must be untouched — this is the
/// calibrated regime, validated against the Geant4 solid-sphere reference, and
/// the fix must not have moved it.
#[test]
fn shallow_shield_transmission_is_primary_dominated() {
    if skip_without_data() {
        return;
    }
    let (shallow_e, _) = transmitted(1.0);
    let (deep_e, _) = transmitted(DEEP_G_CM2);
    assert!(
        shallow_e > 0.0 && deep_e > 0.0,
        "both depths must transmit electrons ({shallow_e:.3e}, {deep_e:.3e})"
    );
    // 1 g/cm² is inside the 2.6 g/cm² range and 10 g/cm² is far outside it, so
    // the primary-dominated depth must still be far brighter. A fix that simply
    // stopped applying the correction would flatten this.
    let ratio = shallow_e / deep_e;
    eprintln!("shallow/deep electron ratio {ratio:.1}");
    let (lo, hi) = srtc_rs::testsupport::record_comparison(
        "electrons behind 1 / 10 g/cm2 Al, over the recorded 840",
        ratio,
        840.0,
        0.887,
        1.113,
    );
    assert!(
        (lo..=hi).contains(&(ratio / 840.0)),
        "electrons at 1 g/cm² ({shallow_e:.3e}) vs {DEEP_G_CM2} g/cm² ({deep_e:.3e}): \
         ratio {ratio:.0} outside {lo}–{hi} of 840"
    );
}
