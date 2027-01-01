//! Deterministic heavy-ion transport against OLTARIS BON2020.
//!
//! The external gate for the ion track added to `raytrace::deterministic`. The
//! OLTARIS BON2020 boundary flux (a full GCR spectrum, Z = 1..28) is transported
//! through aluminium slabs and the transmitted per-species integral flux is
//! compared with OLTARIS's own transmitted files at the same depths, all of
//! which are committed under `test_spectrums/oltaris_bon2020_hi/`.
//!
//! ## What this can and cannot agree on
//!
//! This engine's ion transport is stopping power plus attenuation by Geant4's
//! ion cross sections (`data/reference/ion_frag`), and it drops the fragments.
//! (The 1D Monte Carlo makes them: `gcr_silicon_dose_and_let_flux_match_oltaris`.)
//! So:
//!
//! - A **primary** species that only attenuates (Fe near the top of the
//!   spectrum) tracks OLTARIS.
//! - A **light** species that OLTARIS builds up from fragmenting heavies is
//!   under-predicted, and the deficit grows with depth.
//!
//! Bands here are therefore descriptive: they record where the model lands today
//! so a regression is visible, and they are deliberately not aspirational
//! targets. The `..._target_...` test carries what closing the fragment gap
//! would look like and is `#[ignore]`d.

use std::path::{Path, PathBuf};

use srtc_rs::io::TransportConfig;
use srtc_rs::physics::cuts::ParticleCuts;
use srtc_rs::physics::{MaterialKind, ParticleKind, PhysicsTables};
use srtc_rs::raytrace::deterministic::{DeterministicEngine, SourceCharacteristics};
use srtc_rs::raytrace::path::MaterialSegment;
use srtc_rs::validation::oltaris_hi::{
    boundary_source_spectra, integrate_oltaris_flux, oltaris_particle_spectrum,
    parse_oltaris_hi_flux, OltarisHiFlux, BOUNDARY_SPECTRUM, OLTARIS_HI_DEPTH_CASES,
};

const DATA_DIR: &str = "data/processed/jendl-5";
/// Characteristics per source spectrum. The GCR spectrum spans ~5 decades, so
/// 256 keeps ~50 per decade — enough that the transmitted integral is not
/// sampling-limited.
const N_CHARACTERISTICS: usize = 256;

fn spectrum_dir() -> PathBuf {
    Path::new("test_spectrums/oltaris_bon2020_hi/spectrums").to_path_buf()
}

fn load_boundary() -> Option<OltarisHiFlux> {
    let path = spectrum_dir().join(BOUNDARY_SPECTRUM);
    if !path.is_file() {
        srtc_rs::testsupport::note_skip(&format!("{} not on disk", path.display()));
        return None;
    }
    Some(parse_oltaris_hi_flux(&path).expect("parsing boundary flux"))
}

fn load_tables() -> Option<PhysicsTables> {
    if !Path::new(DATA_DIR).join("em_stopping.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("physics libraries ({DATA_DIR}) unavailable"));
        return None;
    }
    Some(PhysicsTables::load(DATA_DIR).expect("loading physics tables"))
}

/// Transmitted integral flux [#/cm²/day] per species through `tau` g/cm² of Al.
struct Transmitted {
    /// Ion species and their transmitted integral flux, engine order.
    ions: Vec<(ParticleKind, f64)>,
    proton: f64,
}

fn transport(tables: &PhysicsTables, boundary: &OltarisHiFlux, tau_g_cm2: f64) -> Transmitted {
    let sources: Vec<SourceCharacteristics> = boundary_source_spectra(boundary)
        .into_iter()
        .filter_map(|spec| {
            // Neutral and leptonic boundary components are not part of this
            // comparison: they are transported by the binned states, which the
            // proton/electron/photon/neutron validation already covers.
            if !matches!(
                spec.particle,
                ParticleKind::Photon | ParticleKind::Electron | ParticleKind::Neutron
            ) {
                let spectrum = srtc_rs::io::Spectrum::from_points(
                    spec.points
                        .iter()
                        .map(|p| (p.energy_mev, p.value))
                        .collect(),
                );
                SourceCharacteristics::from_spectrum(&spectrum, spec.particle, N_CHARACTERISTICS)
                    .ok()
            } else {
                None
            }
        })
        .collect();
    assert!(
        sources.len() > 5,
        "expected a multi-species GCR boundary, got {} sources",
        sources.len()
    );

    let detector = MaterialKind::Si;
    let engine = DeterministicEngine::build(
        tables,
        &[MaterialKind::Al],
        detector,
        detector.density_g_cm3() * 0.01,
        ParticleCuts::from_transport(&TransportConfig::default()),
        sources,
    )
    .expect("building deterministic engine");

    let result = engine
        .propagate_segments(&[MaterialSegment {
            material: MaterialKind::Al,
            thickness_g_cm2: tau_g_cm2,
        }])
        .expect("propagating");

    let ions = engine
        .ion_kinds()
        .iter()
        .enumerate()
        .map(|(i, &kind)| (kind, result.ion_spectra[i].iter().sum::<f64>()))
        .collect();
    Transmitted {
        ions,
        proton: result.spectra[0].iter().sum(),
    }
}

/// OLTARIS transmitted integral flux for one species at one depth.
fn oltaris_flux(file: &OltarisHiFlux, particle: ParticleKind) -> Option<f64> {
    (0..file.particles.len())
        .filter_map(|i| oltaris_particle_spectrum(file, i))
        .find(|s| s.particle == particle)
        .map(|s| integrate_oltaris_flux(&s.points))
}

/// Ratios SRTC/OLTARIS for the species that carry the heavy-ion dose, printed at
/// every depth so the fragment deficit is visible as a trend.
fn ratio_table() -> Option<Vec<(f64, Vec<(ParticleKind, f64, f64)>)>> {
    let tables = load_tables()?;
    let boundary = load_boundary()?;
    let mut out = Vec::new();
    for (file, depth) in OLTARIS_HI_DEPTH_CASES {
        let path = spectrum_dir().join(file);
        if !path.is_file() {
            srtc_rs::testsupport::note_skip(&format!("{} not on disk", path.display()));
            continue;
        }
        let reference = parse_oltaris_hi_flux(&path).expect("parsing reference");
        let srtc = transport(&tables, &boundary, depth);

        let mut rows = Vec::new();
        for (kind, flux) in &srtc.ions {
            if let Some(ref_flux) = oltaris_flux(&reference, *kind) {
                if ref_flux > 0.0 {
                    rows.push((*kind, *flux, ref_flux));
                }
            }
        }
        if let Some(ref_p) = oltaris_flux(&reference, ParticleKind::Proton) {
            if ref_p > 0.0 {
                rows.push((ParticleKind::Proton, srtc.proton, ref_p));
            }
        }
        out.push((depth, rows));
    }
    if out.is_empty() {
        return None;
    }
    Some(out)
}

fn report(table: &[(f64, Vec<(ParticleKind, f64, f64)>)]) {
    println!(
        "\n{:<10}{:<10}{:>14}{:>14}{:>10}",
        "depth", "species", "SRTC", "OLTARIS", "ratio"
    );
    for (depth, rows) in table {
        for (kind, srtc, reference) in rows {
            println!(
                "{:<10}{:<10}{:>14.4e}{:>14.4e}{:>10.3}",
                format!("{depth} g/cm²"),
                kind.to_string(),
                srtc,
                reference,
                srtc / reference
            );
        }
    }
    println!();
}

/// The thinnest shield is the one that tests *plumbing* rather than physics.
///
/// At 0.1 g/cm² Al almost nothing has happened yet (Fe survival is exp(-0.0038)
/// = 0.996), so every species must reproduce OLTARIS to within a percent or two.
/// This is what pins the whole ingestion chain: the BON2020 parse, the MeV/amu →
/// total-MeV conversion, the differential-flux division by A, the characteristic
/// sampling, and the integral estimator. Measured 2026-07-29: alpha 0.993,
/// C12 0.995, Fe56 0.997, proton 0.989.
///
/// If this test fails, no downstream number means anything.
#[test]
fn boundary_flux_survives_a_thin_shield_intact() {
    let Some(table) = ratio_table() else { return };
    report(&table);

    let (depth, rows) = &table[0];
    assert!(
        *depth <= 0.1,
        "expected the thinnest case first, got {depth} g/cm²"
    );
    let mut worst: Option<(ParticleKind, f64)> = None;
    for (kind, srtc, reference) in rows {
        let ratio = srtc / reference;
        if worst.is_none_or(|(_, w)| (ratio - 1.0).abs() > (w - 1.0f64).abs()) {
            worst = Some((*kind, ratio));
        }
    }
    let (kind, ratio) = worst.expect("species at the thinnest depth");
    assert!(
        (0.95..1.05).contains(&ratio),
        "at {depth} g/cm² Al the worst species is {kind} at {ratio:.3}× OLTARIS; \
         nothing has been transported yet, so this is an ingestion or \
         normalisation error, not physics"
    );
}

/// Iron over-predicts at depth, and by how much is a direct measurement of the
/// reaction cross section.
///
/// Fe is fed by no fragment source here, and the ratio is 1.00 at 0.1 g/cm², so
/// the depth trend is attenuation plus ranging-out and nothing else.
///
/// Measured, before and after the heavy-ion stopping fix of 2026-07-29 (ion mass
/// stopping power had an extra 1/A, making iron's range 56× too long so that
/// low-energy iron which should range out inside the slab survived instead):
///
/// | g/cm² Al | 0.1 | 0.4 | 1 | 2 | 5 | 10 | 20 |
/// |---|---|---|---|---|---|---|---|
/// | before | 0.997 | 1.002 | 1.016 | 1.034 | 1.122 | 1.271 | 1.524 |
/// | after | 0.997 | 1.001 | 1.010 | 1.018 | 1.072 | 1.152 | 1.262 |
///
/// So about half the deep excess was the range error, not the cross section.
/// The rest was the cross section: inverting 1.262 at 20 g/cm² gave OLTARIS an
/// effective Σ ≈ 0.050 cm²/g against our 0.038 — about 2.2 barn against the
/// placeholder model's 1.7. Since 2026-11-28 the ion cross section comes from
/// Geant4's Glauber–Gribov tables (`data/reference/ion_frag`, 2.29 b for Fe+Al
/// at 1 GeV/n), and iron tracks OLTARIS at every depth:
///
/// | g/cm² Al | 0.1 | 0.4 | 1 | 2 | 5 | 10 | 20 |
/// |---|---|---|---|---|---|---|---|
/// | Geant4 σ | 0.995 | 0.996 | 0.998 | 0.993 | 1.008 | 1.018 | 0.982 |
///
/// Transport here is deterministic, so there is no statistical scatter and the
/// bands can be tight: any movement is a code or data change, which is the
/// point.
#[test]
fn iron_at_depth_tracks_the_reaction_cross_section() {
    let Some(table) = ratio_table() else { return };

    let fe = ParticleKind::HeavyIon { z: 26, a: 56 };
    let ratios: Vec<(f64, f64)> = table
        .iter()
        .filter_map(|(depth, rows)| {
            rows.iter()
                .find(|(k, _, _)| *k == fe)
                .map(|(_, s, r)| (*depth, s / r))
        })
        .collect();
    assert!(
        ratios.len() >= 6,
        "expected Fe at most depths, got {ratios:?}"
    );

    // Shallow: attenuation has barely acted, so the cross-section error cannot
    // have accumulated yet.
    let (shallow_depth, shallow) = ratios[0];
    assert!(
        (0.95..1.05).contains(&shallow),
        "Fe at {shallow_depth} g/cm² is {shallow:.3}, expected ~1.00"
    );

    // Every depth within 5%: with the right cross section there is no
    // compounding error left (deterministic, so no noise floor either). A drift
    // back toward the old 1.26 at 20 g/cm² means the ion tables stopped loading.
    for &(d, r) in &ratios {
        assert!(
            (0.95..1.05).contains(&r),
            "Fe at {d} g/cm² is {r:.3}× OLTARIS, outside 1.00 ± 5% (measured \
             0.982–1.018 with the Geant4 ion cross sections)"
        );
    }
}

/// Protons under-predict at depth: OLTARIS builds them up from fragmenting
/// heavies and this deterministic engine makes no ion fragments (the 1D Monte
/// Carlo does, since 2026-11-28 — `tests/comparisons/oltaris_hi_1d`). Measured
/// 2026-07-29: 0.989 at 0.1 g/cm² falling to 0.560 at 20 g/cm². Since the
/// >200 MeV proton tables (2026-11-28) proton reactions make their own
/// secondary protons, and 20 g/cm² reads 0.789; what remains is the ion
/// fragment source.
#[test]
fn proton_deficit_at_depth_is_the_missing_fragment_source() {
    let Some(table) = ratio_table() else { return };

    let ratios: Vec<(f64, f64)> = table
        .iter()
        .filter_map(|(depth, rows)| {
            rows.iter()
                .find(|(k, _, _)| *k == ParticleKind::Proton)
                .map(|(_, s, r)| (*depth, s / r))
        })
        .collect();
    assert!(ratios.len() >= 6, "expected protons at most depths");

    let (_, shallow) = ratios[0];
    let (deep_depth, deep) = *ratios.last().unwrap();
    assert!(
        (0.95..1.05).contains(&shallow),
        "proton ratio at the thinnest depth is {shallow:.3}, expected ~1.00"
    );
    assert!(
        (0.70..0.88).contains(&deep),
        "proton at {deep_depth} g/cm² is {deep:.3}× OLTARIS, outside the measured \
         0.789 ± 0.09 — this deficit IS the missing ion fragment source, so a big \
         change means either fragments arrived or transport broke"
    );
}

/// Helium runs short with depth: OLTARIS builds it up from fragmenting heavies and
/// this engine drops the fragments. PINNED at the measured ratio of each depth,
/// ±0.015; there is no scatter, so a wider move is a code or data change. Read
/// 2026-12-31: 0.993 behind 0.1 g/cm² falling to 0.916 behind 20.
#[test]
fn fragment_deficit_grows_with_depth() {
    const MEASURED: [(f64, f64); 7] = [
        (0.1, 0.993),
        (0.4, 0.992),
        (1.0, 0.990),
        (2.0, 0.984),
        (5.0, 0.976),
        (10.0, 0.961),
        (20.0, 0.916),
    ];
    let Some(table) = ratio_table() else { return };
    let mut failures = Vec::new();
    for (depth, expected) in MEASURED {
        let (_, srtc, oltaris) = table
            .iter()
            .find(|(d, _)| *d == depth)
            .and_then(|(_, rows)| rows.iter().find(|(k, _, _)| *k == ParticleKind::Alpha))
            .unwrap_or_else(|| panic!("no helium at {depth} g/cm²"));
        let (lo, hi) = (expected - 0.015, expected + 0.015);
        let (lo, hi) = srtc_rs::testsupport::record_comparison(
            &format!("raytrace engine, helium flux behind {depth} g/cm2 Al: SRTC / OLTARIS [PINNED, no fragments]"),
            *srtc,
            *oltaris,
            lo,
            hi,
        );
        let ratio = srtc / oltaris;
        if !(lo..=hi).contains(&ratio) {
            failures.push(format!(
                "{depth} g/cm²: {ratio:.3} outside [{lo:.3}, {hi:.3}]"
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// What closing the fragment gap would look like: every compared species within
/// ±30% at every depth. Ignored until fragment production exists.
#[test]
#[ignore = "needs heavy-ion fragment production; attenuation-only under-predicts light ions at depth"]
fn srtc_deterministic_all_species_target_oltaris() {
    let Some(table) = ratio_table() else { return };
    report(&table);
    let mut failures = Vec::new();
    for (depth, rows) in &table {
        for (kind, srtc, reference) in rows {
            let ratio = srtc / reference;
            if !(0.7..1.3).contains(&ratio) {
                failures.push(format!("{kind} at {depth} g/cm²: {ratio:.3}"));
            }
        }
    }
    assert!(
        failures.is_empty(),
        "species outside ±30% of OLTARIS:\n  {}",
        failures.join("\n  ")
    );
}

/// What the GCR ion field does in silicon behind 0.1–20 g/cm² of aluminium,
/// from the 1D Monte Carlo (`srtc compare-oltaris-hi`): the dose, and the flux
/// above 1 MeV·cm²/mg. Both codes' transmitted spectra are folded with the same
/// stopping powers, so this weighs the per-species flux ratios by what they do:
/// the light fragments that read 0.4–0.7 of OLTARIS carry little of either.
///
/// Measured 2026-12-29 (20 000 histories per bin, seed 1): dose 0.97–1.00 to
/// 10 g/cm², and 0.90 at 20, pinned low: protons read 0.86 there and the ions
/// heavier than helium 0.90, cause unknown. Flux 0.96–1.01. Above
/// 10 MeV·cm²/mg the flux is a few ions in ten thousand and too noisy to gate.
#[test]
fn gcr_silicon_dose_and_let_flux_match_oltaris() {
    if load_boundary().is_none() || load_tables().is_none() {
        return;
    }
    let out = tempfile::tempdir().expect("tempdir");
    srtc_rs::validation::oltaris_hi::compare_oltaris_hi(
        &spectrum_dir(),
        Path::new(DATA_DIR),
        out.path(),
        0.01,
        20_000,
        1,
        0.4,
        srtc_rs::io::TransportGeometry::StraightAhead,
    )
    .expect("compare-oltaris-hi");
    let csv = std::fs::read_to_string(out.path().join("oltaris_hi_silicon_dose_let.csv"))
        .expect("silicon table");
    let mut failures = Vec::new();
    let mut checked = 0;
    for line in csv.lines() {
        let f: Vec<&str> = line.split(',').collect();
        let (lo, hi) = match f.get(1..=1) {
            Some(["flux with LET > 1 MeV cm2/mg [1/cm2/day]"]) => (0.92, 1.06),
            // The dose label holds a comma, so its quotes split the field.
            Some(["\"dose"]) if line.contains("all ions") => {
                if f[0].trim().parse() == Ok(20.0) {
                    (0.85, 0.95)
                } else {
                    (0.94, 1.06)
                }
            }
            _ => continue,
        };
        let n = |back: usize| f[f.len() - back].parse::<f64>().expect("number");
        let (oltaris, srtc, ratio) = (n(3), n(2), n(1));
        let what = format!(
            "GCR ions behind {} g/cm2 Al: silicon {}",
            f[0],
            if line.contains("dose") {
                "dose"
            } else {
                "flux above LET 1 MeV cm2/mg"
            }
        );
        let (lo, hi) = srtc_rs::testsupport::record_comparison(&what, srtc, oltaris, lo, hi);
        if !(lo..=hi).contains(&ratio) {
            failures.push(format!("{what}: {ratio:.3} outside {lo}-{hi}"));
        }
        checked += 1;
    }
    assert_eq!(checked, 14, "two rows at each of seven depths");
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
