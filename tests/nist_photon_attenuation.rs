//! Multigroup photon cross sections vs NIST XCOM mass attenuation coefficients.
//!
//! The photon block is the one place in the multigroup library that can be
//! checked against an authoritative external number with no modelling in
//! between: `sigma_total` in the gamma groups **is** mu/rho [cm^2/g], and NIST
//! publishes mu/rho for every element and for standard compounds.
//!
//! ## Why this test exists
//!
//! `collapse_macroscopic_*` computes
//!
//! ```text
//! Sigma/rho = sum_i f_i · sigma_i · N_A / A_i
//! ```
//!
//! which is the mass-macroscopic cross section **only when `f_i` is the weight
//! fraction** — that is what pairs with the per-element `N_A / A_i`. The photon
//! and hadron blocks were being fed *atom* fractions, which is exact for a pure
//! element (a = w = 1) but over-weights light constituents by `A_bar / A_i` in a
//! compound. Water measured **1.47x** NIST; Al, Si, Fe and W — the entire
//! historical validation set — were correct to a few percent, so nothing caught
//! it.
//!
//! A pure-element-only check cannot detect that class of error. This test
//! therefore pairs elements with **compounds spanning a wide A range**: water
//! and polyethylene are hydrogen-rich (H is where the over-weighting is most
//! extreme, `A_bar / A_H` ~ 6 for water).
//!
//! ## Tolerance
//!
//! The block sums Compton + photoelectric + pair and omits **coherent
//! (Rayleigh)** scattering, so it should sit slightly *below* the NIST
//! with-coherent totals used here. At 1 MeV coherent is well under 1%; the
//! measured elemental deficit is 2-6%, the balance being group averaging over a
//! 200-group log mesh. The band is therefore asymmetric: 0.90-1.05.

use std::path::Path;

const DATA_DIR: &str = "data/processed/jendl-5";

/// NIST XCOM total mass attenuation with coherent scattering [cm^2/g] at 1 MeV.
/// Compounds first — they are the cases a pure-element check cannot see.
///
/// Compound values follow from the NIST elemental coefficients by Bragg
/// additivity (exact for photons, which see independent atoms):
/// `H 0.1263 · C 0.06361 · O 0.06372` at 1 MeV.
/// - Water H2O: w_H = 0.11191 -> 0.11191·0.1263 + 0.88809·0.06372 = 0.07072
/// - Polyethylene C2H4: w_H = 0.14372 -> 0.14372·0.1263 + 0.85628·0.06361 = 0.07262
const NIST_1MEV: &[(&str, u16, f64)] = &[
    // (label, compendium material id, mu/rho at 1 MeV)
    ("Water", 11, 0.0707),
    ("Polyethylene", 235, 0.0726),
    ("Aluminum", 182, 0.0614),
    ("Silicon", 88, 0.0635),
    ("Iron", 271, 0.0599),
    ("Tungsten", 269, 0.0662),
];

const LO: f64 = 0.90;
const HI: f64 = 1.05;

fn data_available() -> bool {
    Path::new(DATA_DIR).join("multigroup_coupled.h5").is_file()
}

/// Photon `sigma_total` [cm^2/g] at `energy_mev` for `material_id`, or `None`
/// when the material is not present in the library.
fn photon_sigma_total(material_id: u16, energy_mev: f64) -> Option<f64> {
    let path = Path::new(DATA_DIR).join("multigroup_coupled.h5");
    // Only this material: reading the whole file (every material's transfer
    // matrices) per call, across parallel tests, peaked at 17.5 GB on the
    // 79-material library -- past a hosted runner's 16 GB.
    let loaded = srtc_data::read_multigroup_coupled_only(&path, &[material_id]).ok()?;
    let m = loaded.iter().find(|m| m.material_id == material_id)?;

    // Photon groups occupy [photon_base, photon_base + n_g) of the combined
    // space; bounds run high -> low in eV.
    let bounds = &m.group_bounds_g;
    let target_ev = energy_mev * 1.0e6;
    let g = (0..m.n_g()).find(|&i| bounds[i + 1] <= target_ev && target_ev <= bounds[i])?;
    Some(m.sigma_total[m.photon_base() + g])
}

#[test]
fn multigroup_photon_attenuation_matches_nist_at_1_mev() {
    if !data_available() {
        srtc_rs::testsupport::note_skip(&format!("multigroup library ({DATA_DIR}) unavailable"));
        return;
    }

    let mut checked = 0;
    let mut compounds_checked = 0;
    let mut failures = Vec::new();
    for (i, &(label, material_id, nist)) in NIST_1MEV.iter().enumerate() {
        let Some(sigma) = photon_sigma_total(material_id, 1.0) else {
            srtc_rs::testsupport::note_skip(&format!(
                "{label} (id {material_id}) not in the library; skipping"
            ));
            continue;
        };
        checked += 1;
        if i < 2 {
            compounds_checked += 1;
        }
        let ratio = sigma / nist;
        eprintln!(
            "{label:14} srtc {sigma:.5} vs NIST {nist:.4} cm^2/g  (ratio {ratio:.3}, band {LO:.2}-{HI:.2})"
        );
        if !(LO..=HI).contains(&ratio) {
            failures.push(format!(
                "{label}: mu/rho ratio {ratio:.3} outside [{LO:.2}, {HI:.2}] \
                 (srtc {sigma:.5}, NIST {nist:.4} cm^2/g)"
            ));
        }
    }

    // A pure-element-only run would pass even with the mixture weighting wrong,
    // so require at least one compound to have actually been measured.
    assert!(
        compounds_checked >= 1,
        "no compound (water / polyethylene) present in the library — this test cannot detect a \
         mixture-weighting error without one. Build with \
         `srtc data build-multigroup --materials water,polyethylene --merge`"
    );
    assert!(
        checked >= 3,
        "expected at least 3 materials in the library, found {checked}"
    );
    assert!(
        failures.is_empty(),
        "multigroup photon cross sections disagree with NIST XCOM:\n{}",
        failures.join("\n")
    );
}

/// The compound arm on its own, stated separately so a regression in mixture
/// handling is unmistakable in the failure output.
///
/// Feeding atom fractions to the weight-fraction formula leaves pure elements
/// exact and breaks only compounds, so a failure here with the element test
/// still passing points straight at the mixing convention.
#[test]
fn compound_photon_attenuation_matches_nist() {
    if !data_available() {
        srtc_rs::testsupport::note_skip(&format!("multigroup library ({DATA_DIR}) unavailable"));
        return;
    }
    for &(label, material_id, nist) in NIST_1MEV.iter().take(2) {
        let Some(sigma) = photon_sigma_total(material_id, 1.0) else {
            srtc_rs::testsupport::note_skip(&format!("{label} not in the library; skipping"));
            continue;
        };
        let ratio = sigma / nist;
        assert!(
            (LO..=HI).contains(&ratio),
            "{label} mu/rho ratio {ratio:.3} outside [{LO:.2}, {HI:.2}]. Pure elements passing \
             while this fails means the mixture weighting is wrong — the macroscopic sum needs \
             WEIGHT fractions to pair with N_A/A_i (see mixing.rs::collapse_macroscopic_weight)."
        );
    }
}

// ---------------------------------------------------------------------------
// Bragg additivity — an exact internal invariant, no external reference needed.
// ---------------------------------------------------------------------------

/// Compendium ids for the elemental builds used as additivity references.
fn elemental_id(symbol: &str) -> Option<u16> {
    match symbol {
        "H" => Some(353), // Hydrogen
        "O" => Some(289), // Oxygen
        "C" => Some(273), // Carbon, Graphite (reactor grade)
        _ => None,
    }
}

/// Photon mass cross sections are **exactly** additive by weight fraction:
/// photons see independent atoms, so
///
/// ```text
/// (mu/rho)_compound = sum_i w_i (mu/rho)_i
/// ```
///
/// holds to machine precision for every group, with no tolerance to argue about.
/// That makes it a sharper guard than the NIST comparison above: it needs no
/// external table, no coherent-scattering caveat, and no group-averaging
/// allowance — it fails if and only if the mixture weighting is wrong.
///
/// Measured at zero error for water and polyethylene after Phase 1.5. Under the
/// old atom-fraction convention water's hydrogen term was ~6x too large, so this
/// would have failed by ~50%.
///
/// The electron block is only approximately additive (~3% mean, driven by the
/// separately-sourced NIST stopping curves) and the hadron block is not additive
/// at all in `sigma_total`, since that is dominated by the CSD term rather than
/// by mixed nuclear cross sections. So this invariant is asserted for photons
/// only — see the note in `docs/XS_LIBRARY_PLAN.md` about the hadron gap.
#[test]
fn photon_cross_sections_are_exactly_weight_additive() {
    if !data_available() {
        srtc_rs::testsupport::note_skip(&format!("multigroup library ({DATA_DIR}) unavailable"));
        return;
    }
    let path = Path::new(DATA_DIR).join("multigroup_coupled.h5");
    let Ok(loaded) = srtc_data::read_multigroup_headers(&path) else {
        srtc_rs::testsupport::note_skip(&format!("cannot read {}", path.display()));
        return;
    };
    let get = |id: u16| loaded.iter().find(|m| m.material_id == id);

    // Weight fractions come from the compendium itself rather than being
    // hardcoded here: rounding a literal to six digits already shows up at the
    // 1e-5 level against an invariant that should be exact.
    let repo = Path::new(env!("CARGO_MANIFEST_DIR")).join("data/compendium");
    let Ok((_, elements)) = srtc_data::compendium::load_compendium(
        &repo.join("materials.csv"),
        &repo.join("material_elements.csv"),
    ) else {
        srtc_rs::testsupport::note_skip("compendium unavailable");
        return;
    };

    // Per-case tolerance, with the reason it is not machine epsilon.
    //   Water      -> H and O elemental builds are pure, so the identity is exact.
    //   Polyethylene -> its carbon reference is "Carbon, Graphite (reactor grade)",
    //                   which carries a 1 ppm boron impurity, so the reconstruction
    //                   is off by ~that fraction. Not a mixing error.
    let cases: &[(&str, u16, f64)] = &[("Water", 11, 1.0e-12), ("Polyethylene", 235, 5.0e-6)];

    let mut checked = 0;
    for &(label, cid, tol) in cases {
        let comp: Vec<(String, f64)> = elements
            .iter()
            .filter(|e| e.material_id == cid)
            .map(|e| (e.element.clone(), e.weight_fraction))
            .collect();
        let Some(compound) = get(cid) else {
            srtc_rs::testsupport::note_skip(&format!("{label} not in the library; skipping"));
            continue;
        };
        let refs: Option<Vec<_>> = comp
            .iter()
            .map(|(sym, w)| elemental_id(sym).and_then(get).map(|m| (*w, m)))
            .collect();
        let Some(refs) = refs else {
            srtc_rs::testsupport::note_skip(&format!(
                "{label}: elemental references not all built; skipping"
            ));
            continue;
        };
        checked += 1;

        let base = compound.photon_base();
        let mut worst = 0.0f64;
        for g in 0..compound.n_g() {
            let mixed: f64 = refs
                .iter()
                .map(|(w, m)| w * m.sigma_total[m.photon_base() + g])
                .sum();
            let actual = compound.sigma_total[base + g];
            if mixed.abs() < 1e-30 {
                continue;
            }
            worst = worst.max((actual / mixed - 1.0).abs());
        }
        eprintln!(
            "{label:14} photon Bragg-additivity worst relative error: {worst:.2e} (tol {tol:.0e})"
        );
        assert!(
            worst < tol,
            "{label}: photon cross sections deviate from weight-fraction additivity by \
             {worst:.3e} (expected exact). Photons see independent atoms, so any deviation \
             means the mixture weighting is wrong — see mixing.rs::collapse_macroscopic_weight."
        );
    }
    assert!(
        checked >= 1,
        "no compound with all its elemental references built — this invariant checked nothing. \
         Build water/polyethylene plus Hydrogen, Oxygen and graphite."
    );
}

// ---------------------------------------------------------------------------
// The POINTWISE photon table (em_photon.h5), read by the 1D forward stack.
//
// Built by different code (srtc-data/src/evaluated.rs::build_photon_rows) from
// the multigroup block above, and it carried both faults the multigroup side
// had already shed: elements weighted by ATOM fraction (polyethylene 1.5x over
// XCOM above 50 keV), and elements summed on disjoint energy grids (PE
// photoelectric interpolating to ~0 above 30 keV). Found 2026-11-25 behind the
// deep-polyethylene electron dose; these two tests are the guard.
// ---------------------------------------------------------------------------

/// `(energy_mev, total_cm2_g)` for one material of `em_photon.h5`, or `None`.
fn pointwise_total(material_id: u16) -> Option<Vec<(f64, f64)>> {
    let file = hdf5::File::open(Path::new(DATA_DIR).join("em_photon.h5")).ok()?;
    let group = file.group(&format!("materials/{material_id}")).ok()?;
    let e: Vec<f64> = group.dataset("energy_mev").ok()?.read_raw().ok()?;
    let t: Vec<f64> = group.dataset("total_cm2_g").ok()?.read_raw().ok()?;
    Some(e.into_iter().zip(t).collect())
}

/// Log-log interpolation, clamped at the ends — how the runtime reads the table.
fn loglog(curve: &[(f64, f64)], x: f64) -> f64 {
    if x <= curve[0].0 {
        return curve[0].1;
    }
    for w in curve.windows(2) {
        let ((x0, y0), (x1, y1)) = (w[0], w[1]);
        if x <= x1 {
            if x1 == x0 || y0 <= 0.0 || y1 <= 0.0 {
                return y0 + (y1 - y0) * (x - x0) / (x1 - x0).max(f64::MIN_POSITIVE);
            }
            return y0 * (y1 / y0).powf((x / x0).ln() / (x1 / x0).ln());
        }
    }
    curve[curve.len() - 1].1
}

#[test]
fn pointwise_photon_attenuation_matches_nist_at_1_mev() {
    if !Path::new(DATA_DIR).join("em_photon.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("pointwise library ({DATA_DIR}) unavailable"));
        return;
    }
    let mut failures = Vec::new();
    for &(label, id, nist) in NIST_1MEV {
        let Some(curve) = pointwise_total(id) else {
            srtc_rs::testsupport::note_skip(&format!("{label} not in em_photon.h5; skipping"));
            continue;
        };
        // The pointwise total omits coherent scattering: ~0.1% of XCOM at 1 MeV
        // for the light materials, ~2.5% for tungsten. Deterministic (no group
        // averaging either), measured 2026-11-28: water 0.998, PE 0.999, Al
        // 0.998, Si 0.998, Fe 0.992, W 0.961. The multigroup band (0.90–1.05)
        // carries a group-averaging allowance this table does not need.
        const PW_LO: f64 = 0.94;
        const PW_HI: f64 = 1.02;
        let ratio = loglog(&curve, 1.0) / nist;
        let (lo, hi) = srtc_rs::testsupport::record_ratio(
            &format!("{label} pointwise photon mu/rho at 1 MeV, vs NIST XCOM"),
            ratio,
            PW_LO,
            PW_HI,
        );
        if !(lo..=hi).contains(&ratio) {
            failures.push(format!("{label}: {ratio:.3}"));
        }
    }
    assert!(
        failures.is_empty(),
        "pointwise photon cross sections disagree with NIST XCOM: {failures:?}"
    );
}

/// The compound must equal Σ wᵢ·elementᵢ at every energy it tabulates, 1 keV
/// up. Its grid is the union of its elements' grids, and the elemental entries
/// in the same file are built from the same thinned evaluations, so at those
/// points the identity holds to the graphite reference's 1 ppm boron plus the
/// difference between interpolating the total here and each channel there
/// (measured 2.2e-3 for water, near 245 MeV where pair production rises). The
/// faults this guards against were 0.5 (atom fractions) and 18x (disjoint grids).
#[test]
fn pointwise_photon_cross_sections_are_weight_additive() {
    if !Path::new(DATA_DIR).join("em_photon.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("pointwise library ({DATA_DIR}) unavailable"));
        return;
    }
    let repo = Path::new(env!("CARGO_MANIFEST_DIR")).join("data/compendium");
    let Ok((_, elements)) = srtc_data::compendium::load_compendium(
        &repo.join("materials.csv"),
        &repo.join("material_elements.csv"),
    ) else {
        srtc_rs::testsupport::note_skip("compendium unavailable");
        return;
    };
    let evaluated: Vec<u16> =
        std::fs::read_to_string(Path::new(DATA_DIR).join("run_materials.txt"))
            .unwrap_or_default()
            .split(',')
            .filter_map(|s| s.trim().parse().ok())
            .collect();
    let mut checked = 0;
    for &(label, cid) in &[("Water", 11u16), ("Polyethylene", 235u16)] {
        let Some(compound) = pointwise_total(cid) else {
            srtc_rs::testsupport::note_skip(&format!("{label} not in em_photon.h5; skipping"));
            continue;
        };
        // Only materials in the library's pointwise run set (run_materials.txt)
        // are evaluations. Every other entry is synthesized from aluminium's
        // table (it even carries Al's 1.56 keV K-edge), so neither the compound
        // nor a reference outside the set has any mixing to check.
        if !evaluated.contains(&cid) {
            srtc_rs::testsupport::note_skip(&format!(
                "{label} is not in the pointwise run set (run_materials.txt); skipping"
            ));
            continue;
        }
        let refs: Option<Vec<(f64, Vec<(f64, f64)>)>> = elements
            .iter()
            .filter(|e| e.material_id == cid)
            .map(|e| {
                elemental_id(&e.element)
                    .filter(|id| evaluated.contains(id))
                    .and_then(pointwise_total)
                    .map(|c| (e.weight_fraction, c))
            })
            .collect();
        let Some(refs) = refs else {
            srtc_rs::testsupport::note_skip(&format!("{label}: elemental references missing"));
            continue;
        };
        checked += 1;
        let mut worst = (0.0f64, 0.0f64);
        for &(e, actual) in compound.iter().filter(|(e, _)| *e >= 1.0e-3) {
            let mixed: f64 = refs.iter().map(|(w, c)| w * loglog(c, e)).sum();
            // Energies are stored in whole eV. Photoabsorption falls as about
            // E⁻³, so at 1–2 keV one eV is 0.15–0.3% of it on either side:
            // twice the tolerance there.
            let rounding = if e < 2.0e-3 { 0.5 } else { 1.0 };
            let err = rounding * (actual / mixed - 1.0).abs();
            if err > worst.0 {
                worst = (err, e);
            }
        }
        eprintln!(
            "{label:14} pointwise photon additivity worst {:.2e} at {:.4} MeV",
            worst.0, worst.1
        );
        assert!(
            worst.0 < 5.0e-3,
            "{label}: pointwise photon total deviates from weight-fraction additivity by \
             {:.3e} at {:.4} MeV — see evaluated.rs::build_photon_rows",
            worst.0,
            worst.1
        );
    }
    if checked == 0 {
        // A library built for other materials has nothing to say here; the
        // default jendl-5 build carries water, polyethylene, H, C and O so it does.
        srtc_rs::testsupport::note_skip(
            "no compound with its elemental references in the pointwise run set — \
             build them with `srtc data process-run --materials ...,water_liquid,hydrogen,oxygen,\
             carbon_graphite_reactor_grade,polyethylene_non_borated`",
        );
    }
}
