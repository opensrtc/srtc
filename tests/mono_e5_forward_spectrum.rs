//! SRTC vs Geant4 forward electron spectral comparison (mono 5 MeV e⁻, Al sphere).
//!
//! Overlays the SRTC forward transported spectrum at the central Si detector against
//! the committed Geant4 reference (`geant4/sphere_dose/reference/mono_e5/`), depth by
//! depth. Both use the same track-length-flux estimator (SRTC `flux_by_group` /
//! Geant4 `SPECTRUM_OUT`) and the same Al-sphere + central-Si geometry, so the
//! comparison isolates *where in energy* SRTC and Geant4 diverge — the mean-energy
//! down-shift with depth is the key electron slowing-down check feeding the forward
//! over-diffusion / MS-shape work (`docs/ELECTRON_BACKSCATTER_DIAG.md`).
//!
//!   cargo test --release --features geometry_3d --test mono_e5_forward_spectrum -- \
//!       --ignored --nocapture --test-threads=1
//!
//! Diagnostics: they print and gate nothing. One thread, because
//! `matrix_vs_opsplit_slab_dose_depth` sets a process-wide variable the others read.
//!
//! Writes per-depth overlays to tests/comparisons/mono_e5_forward_spectrum/ (gitignored).

#![cfg(feature = "geometry_3d")]

use std::fs;
use std::path::Path;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::mc3d::ParticleType;
use srtc_rs::physics::PhysicsTables;
use srtc_rs::validation::sphere_spectrum_dump::{slab_spectrum_vec, sphere_spectrum_vec};

/// Parse the electron ("e-") rows of a Geant4 reference spectrum CSV into
/// `(e_mid_MeV, tracklen_per_src)`.
fn parse_g4_electron(path: &Path) -> Vec<(f64, f64)> {
    let mut out = Vec::new();
    let Ok(txt) = fs::read_to_string(path) else {
        return out;
    };
    for line in txt.lines().skip(1) {
        let c: Vec<&str> = line.split(',').collect();
        if c.len() < 5 || c[0] != "e-" {
            continue;
        }
        if let (Ok(e), Ok(f)) = (c[3].parse::<f64>(), c[4].parse::<f64>()) {
            if e > 0.0 && f > 0.0 {
                out.push((e, f));
            }
        }
    }
    out
}

/// Flux-weighted mean energy [MeV] of a `(e, flux)` spectrum.
fn mean_energy(spec: &[(f64, f64)]) -> f64 {
    let (mut num, mut den) = (0.0, 0.0);
    for &(e, f) in spec {
        num += e * f;
        den += f;
    }
    if den > 0.0 {
        num / den
    } else {
        f64::NAN
    }
}

/// Rebin a spectrum onto `nb` log bins over `[emin, emax]`, normalized to unit sum.
fn rebin_normalized(spec: &[(f64, f64)], emin: f64, emax: f64, nb: usize) -> Vec<f64> {
    let mut v = vec![0.0; nb];
    let lr = (emax / emin).ln();
    for &(e, f) in spec {
        if e <= 0.0 || f <= 0.0 {
            continue;
        }
        let b = ((e / emin).ln() / lr * nb as f64).floor();
        let b = (b.max(0.0) as usize).min(nb - 1);
        v[b] += f;
    }
    let s: f64 = v.iter().sum();
    if s > 0.0 {
        for x in &mut v {
            *x /= s;
        }
    }
    v
}

/// End-of-range stopping diagnostic: does the SRTC forward electron flux cut off at the
/// CSDA range in the CLEAN slab, or is there a high-energy halo that over-penetrates?
/// Physical: a 5 MeV e⁻ (CSDA range ≈ 9.3 mm Al) has ~zero flux beyond ~9 mm, and
/// essentially none above a few 100 keV past ~7 mm. Real high-E flux past the range = a
/// transport bug (electrons not ranging out); if the slab cuts off but the sphere does
/// not, the halo is a point-detector artifact only.
#[test]
#[ignore = "diagnostic: prints end-of-range penetration, no assertions"]
fn electron_end_of_range_penetration() {
    let dir = Path::new("data/processed/jendl-5");
    if !dir.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("multigroup unavailable");
        return;
    }
    let mg = MultigroupData::load(dir).expect("mg");
    let tables = PhysicsTables::load(dir).expect("tables");
    let e0 = 5.0f64;
    let histories: usize = std::env::var("SRTC_SPEC_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(40_000);
    let rho = srtc_rs::physics::MaterialKind::Al.density_g_cm3();
    let r0 = tables
        .csda_range_g_cm2(
            ParticleType::Electron,
            srtc_rs::physics::MaterialKind::Al,
            e0,
        )
        .map(|r| r / rho * 10.0)
        .unwrap_or(f64::NAN);

    eprintln!("\n# Electron end-of-range penetration (SLAB) — 5 MeV e⁻, CSDA range {r0:.2} mm");
    eprintln!(
        "{:>7} | {:>10} {:>8} {:>9} | {:>10} {:>9}",
        "depth", "slabΣflux", "slab⟨E⟩", "sl>3MeV", "sphΣflux", "sph⟨E⟩"
    );
    let mut ref_flux = 0.0;
    for (i, &d) in [2.0f64, 5.0, 8.0, 10.0, 12.0, 15.0].iter().enumerate() {
        let slab =
            slab_spectrum_vec(e0, d, ParticleType::Electron, histories, &mg, &tables).unwrap();
        let s_tot: f64 = slab.iter().map(|x| x.1).sum();
        let s_hi: f64 = slab.iter().filter(|x| x.0 > 3.0).map(|x| x.1).sum();
        if i == 0 {
            ref_flux = s_tot;
        }
        let det_cm = (0.1_f64.max(d / 10.0)) / 10.0;
        let sph = sphere_spectrum_vec(
            e0,
            d,
            ParticleType::Electron,
            det_cm,
            histories,
            &mg,
            &tables,
            dir,
        )
        .unwrap();
        let p_tot: f64 = sph.iter().map(|x| x.1).sum();
        eprintln!(
            "{d:>5.1}mm | {s_tot:>10.3e} {:>8.3} {:>9.3} | {p_tot:>10.3e} {:>9.3}",
            mean_energy(&slab),
            if s_tot > 0.0 { s_hi / s_tot } else { 0.0 },
            mean_energy(&sph)
        );
    }
    eprintln!(
        "\nslabΣflux should collapse past ~{r0:.0} mm (range) and sl>3MeV → 0 well before.\n\
         Residual high-E slab flux past the range = electrons not ranging out (the fix target)."
    );
    let _ = ref_flux;
}

/// Decisive check for the transposed-continuous-CSD path: the matrix CSDA is exactly
/// reciprocal, so IF its forward SLAB dose-depth ≈ the operator-split (which the 3-engine
/// comparison shows ≈ Geant4), then matrix CSD is the whole transpose fix. Compare the
/// two CSD modes' forward slab dose-depth (5 MeV e⁻).
#[test]
#[ignore = "diagnostic: prints matrix vs operator-split dose, no assertions"]
fn matrix_vs_opsplit_slab_dose_depth() {
    use srtc_rs::validation::electron_range_diag::slab_depth_dose_per_electron;
    let dir = Path::new("data/processed/jendl-5");
    if !dir.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("multigroup unavailable");
        return;
    }
    let mg = MultigroupData::load(dir).expect("mg");
    let tables = PhysicsTables::load(dir).expect("tables");
    let e0 = 5.0f64;
    let nd = 6000usize;
    std::env::remove_var("SRTC_E_CHMS");
    eprintln!("\n# Forward SLAB dose-depth: operator-split vs matrix CSD (5 MeV e⁻, Al)");
    eprintln!(
        "{:>8} | {:>14} {:>14} | {:>8}",
        "depth mm", "op-split", "matrix", "mx/op"
    );
    for &d in &[0.5f64, 1.0, 2.0, 3.0, 5.0, 8.0] {
        std::env::set_var("SRTC_DISABLE_E_CSD", "0");
        let op = slab_depth_dose_per_electron(e0, d / 10.0, 0.01, nd, &mg, &tables).unwrap();
        std::env::set_var("SRTC_DISABLE_E_CSD", "1");
        let mx = slab_depth_dose_per_electron(e0, d / 10.0, 0.01, nd, &mg, &tables).unwrap();
        std::env::remove_var("SRTC_DISABLE_E_CSD");
        eprintln!(
            "{d:>8.1} | {op:>14.4e} {mx:>14.4e} | {:>8.3}",
            if op > 0.0 { mx / op } else { f64::NAN }
        );
    }
    eprintln!(
        "\nIf mx/op ≈ 1 across depth, matrix CSD (reciprocal) reproduces the good\n\
         operator-split forward → matrix CSD IS the transpose fix. If mx front-loads\n\
         (mx/op ≫1 shallow, ≪1 deep), matrix CSD is not viable."
    );
}

/// Localize the sphere estimator artifact: is the harder-than-physical high-E peak
/// (SRTC sphere ⟨E⟩ ≫ E_csda at depth) driven by cross-species bremsstrahlung coupling
/// (photons penetrate the Al, regenerate hard electrons at the centre) or by a
/// direct source-electron / estimator path? Compare the 8 mm sphere spectrum with
/// electron→photon brems ON vs zeroed.
#[test]
#[ignore = "diagnostic: prints sphere brems localization, no assertions"]
fn sphere_estimator_brems_localization() {
    let dir = Path::new("data/processed/jendl-5");
    if !dir.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("multigroup unavailable");
        return;
    }
    let tables = PhysicsTables::load(dir).expect("tables");
    let e0 = 5.0f64;
    let histories: usize = std::env::var("SRTC_SPEC_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(60_000);

    // ⟨E⟩, fraction >3 MeV, and TOTAL flux magnitude (per source). If the total flux
    // falls ~exp(-depth) toward ~0 while ⟨E⟩ stays high, the pinning is a low-count
    // artifact; if the high-E flux has real magnitude at 30 mm, it is a spurious source
    // contribution (nothing physical reaches 30 mm ≫ the 9.3 mm range).
    let stats = |spec: &[(f64, f64)]| {
        let tot: f64 = spec.iter().map(|x| x.1).sum();
        let hi: f64 = spec.iter().filter(|x| x.0 > 3.0).map(|x| x.1).sum();
        (
            mean_energy(spec),
            if tot > 0.0 { hi / tot } else { 0.0 },
            tot,
        )
    };

    // 8 mm ≈ near range; 20/30 mm ≫ range (9.3 mm) — NOTHING can physically reach the
    // core there, so any 5 MeV electron flux is an unambiguous source-leak/estimator bug.
    for &depth in &[8.0f64, 20.0, 30.0] {
        let det_cm = (0.1_f64.max(depth / 10.0)) / 10.0;
        // brems ON
        let mg_on = MultigroupData::load(dir).expect("mg");
        let on = sphere_spectrum_vec(
            e0,
            depth,
            ParticleType::Electron,
            det_cm,
            histories,
            &mg_on,
            &tables,
            dir,
        )
        .unwrap();
        // brems OFF (zero electron→photon in every material)
        let mut mg_off = MultigroupData::load(dir).expect("mg");
        for m in mg_off.materials.iter_mut() {
            *m = std::sync::Arc::new(srtc_rs::mc3d::mgxs::zero_electron_brems(m));
        }
        let off = sphere_spectrum_vec(
            e0,
            depth,
            ParticleType::Electron,
            det_cm,
            histories,
            &mg_off,
            &tables,
            dir,
        )
        .unwrap();
        let (e_on, f_on, t_on) = stats(&on);
        let (e_off, f_off, t_off) = stats(&off);
        eprintln!("\n# Sphere estimator brems localization — 5 MeV e⁻, {depth:.0} mm Al");
        eprintln!("  brems ON : ⟨E⟩={e_on:.3} MeV,  frac(E>3MeV)={f_on:.3},  Σflux={t_on:.3e}");
        eprintln!("  brems OFF: ⟨E⟩={e_off:.3} MeV,  frac(E>3MeV)={f_off:.3},  Σflux={t_off:.3e}");
        eprintln!(
            "  → if OFF collapses the >3 MeV fraction, the hard peak is brems photon\n    \
             coupling (penetrating γ → hard e⁻ at centre); if it persists, it is a\n    \
             direct source-electron / estimator path."
        );
    }
}

/// Feasibility test for a geometric chord-length correction: is the sphere↔slab
/// spectral difference actually a *chord* (path-length) effect? A chord correction is
/// only valid if each estimator's ⟨E⟩ corresponds to some physical path length `s`
/// through the Al, i.e. `E = E_csda(s)` with `s ≥ depth`. Since `E_csda` decreases
/// monotonically with `s`, the hardest a spectrum can physically be is `E_csda(depth)`
/// (the straight-line chord `s = depth`). If a measured ⟨E⟩ EXCEEDS `E_csda(depth)`,
/// no chord explains it → it is a flux-estimator artifact, NOT correctable by chord
/// reweighting.
#[test]
#[ignore = "diagnostic: prints <E> vs E_csda, no assertions"]
fn chord_length_correction_feasibility() {
    let dir = Path::new("data/processed/jendl-5");
    if !dir.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("multigroup unavailable");
        return;
    }
    let mg = MultigroupData::load(dir).expect("mg");
    let tables = PhysicsTables::load(dir).expect("tables");
    let e0 = 5.0f64;
    let histories: usize = std::env::var("SRTC_SPEC_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(40_000);
    let rho = srtc_rs::physics::MaterialKind::Al.density_g_cm3();

    // CSDA range [mm Al] of an electron of energy E.
    let range_mm = |e: f64| {
        tables
            .csda_range_g_cm2(
                ParticleType::Electron,
                srtc_rs::physics::MaterialKind::Al,
                e,
            )
            .map(|r| r / rho * 10.0)
            .unwrap_or(f64::NAN)
    };
    let r0 = range_mm(e0);
    // E_csda(s): energy whose residual range is (r0 - s) mm — invert range by bisection.
    let e_csda = |s_mm: f64| {
        let target = (r0 - s_mm).max(0.0);
        if target <= 0.0 {
            return 0.0;
        }
        let (mut lo, mut hi) = (0.01f64, e0);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if range_mm(mid) < target {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };

    eprintln!(
        "\n# Chord-correction feasibility — 5 MeV e⁻, Al (CSDA range {r0:.2} mm)\n\
         E_csda(d) = hardest physically-possible ⟨E⟩ for a chord ≥ depth d.\n\
         sphere/E_csda > 1 ⇒ NOT a chord effect (flux-estimator artifact).\n"
    );
    eprintln!(
        "{:>7} | {:>9} | {:>9} {:>8} | {:>9} {:>8}",
        "depth", "E_csda(d)", "slab⟨E⟩", "sl/csda", "sphere⟨E⟩", "sph/csda"
    );
    for &d in &[1.0f64, 2.0, 3.0, 5.0, 8.0] {
        let ec = e_csda(d);
        let slab = mean_energy(
            &slab_spectrum_vec(e0, d, ParticleType::Electron, histories, &mg, &tables).unwrap(),
        );
        let det_cm = (0.1_f64.max(d / 10.0)) / 10.0; // Geant4-like tiny detector
        let sph = mean_energy(
            &sphere_spectrum_vec(
                e0,
                d,
                ParticleType::Electron,
                det_cm,
                histories,
                &mg,
                &tables,
                dir,
            )
            .unwrap(),
        );
        eprintln!(
            "{d:>5.1}mm | {ec:>9.3} | {slab:>9.3} {:>8.2} | {sph:>9.3} {:>8.2}",
            slab / ec,
            sph / ec
        );
    }
    eprintln!(
        "\nIf slab/csda ≤ ~1 (chord-consistent, softened by scatter) but sphere/csda ≫ 1,\n\
         the sphere pinning is a flux-estimator artifact — a geometric chord correction\n\
         cannot map it to the slab (it is not a path-length selection). Use the slab."
    );
}

/// Quantify the sphere "convention factor" — how much the tiny central-target flux
/// estimator biases the SRTC spectrum relative to the clean slab. Fix the physics and
/// depth; vary ONLY the central Si detector radius (as a fraction of the shield depth).
/// A tiny detector that pins ⟨E⟩ high and converges toward the slab ⟨E⟩ as it grows
/// isolates the estimator artifact (single variable). `convention = ⟨E⟩(tiny)/⟨E⟩(slab)`.
#[test]
#[ignore = "diagnostic: prints sphere/slab convention factor, no assertions"]
fn sphere_convention_factor_vs_slab() {
    let dir = Path::new("data/processed/jendl-5");
    if !dir.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("multigroup unavailable");
        return;
    }
    let mg = MultigroupData::load(dir).expect("mg");
    let tables = PhysicsTables::load(dir).expect("tables");
    let e0 = 5.0f64;
    let histories: usize = std::env::var("SRTC_SPEC_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(40_000);

    eprintln!(
        "\n# Sphere convention factor vs slab — SRTC forward 5 MeV e⁻, Al\n\
         Vary central Si detector radius (fraction of shield depth); everything else fixed.\n\
         ⟨E⟩ [MeV]; convention = sphere⟨E⟩ / slab⟨E⟩ (slab = no tiny-target selection).\n"
    );
    // Detector radius as a fraction of the shield depth (Geant4 uses R/10 = 0.1).
    let fracs = [0.1f64, 0.25, 0.5, 1.0];
    for &depth in &[3.0f64, 8.0] {
        let slab = slab_spectrum_vec(e0, depth, ParticleType::Electron, histories, &mg, &tables)
            .expect("slab");
        let e_slab = mean_energy(&slab);
        // Collect the whole row first so workflow stdout doesn't interleave it.
        let mut row = format!("{depth:>4.0} mm:  slab ⟨E⟩={e_slab:>6.3} |");
        for &fr in &fracs {
            let det_cm = (0.1_f64.max(depth * fr)) / 10.0; // det_mm→cm, min 0.1 mm
            let sp = sphere_spectrum_vec(
                e0,
                depth,
                ParticleType::Electron,
                det_cm,
                histories,
                &mg,
                &tables,
                dir,
            )
            .expect("sphere");
            let e_sp = mean_energy(&sp);
            row.push_str(&format!(
                "  Rx{fr}({:.2}mm) <E>={e_sp:>5.2} conv={:>4.2}",
                depth * fr,
                e_sp / e_slab
            ));
        }
        eprintln!("{row}");
    }
    eprintln!(
        "\nconv → 1 as the detector grows ⇒ the tiny-target (R×0.1) inflation is the sphere\n\
         convention factor; the residual at large R is real geometry (4π vs 1-sided slab)."
    );
}

#[test]
#[ignore = "diagnostic: prints the Geant4 comparison without gating it"]
fn mono_e5_forward_spectrum_vs_geant4() {
    let dir = Path::new("data/processed/jendl-5");
    let ref_dir = Path::new("geant4/sphere_dose/reference/mono_e5");
    if !dir.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("multigroup unavailable");
        return;
    }
    if !ref_dir.join("spectrum_1mm.csv").is_file() {
        srtc_rs::testsupport::note_skip("Geant4 mono_e5 reference unavailable");
        return;
    }
    let mg = MultigroupData::load(dir).expect("mg");
    let tables = PhysicsTables::load(dir).expect("tables");
    let e0 = 5.0f64;
    let histories: usize = std::env::var("SRTC_SPEC_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(40_000);

    // (depth_mm, filename tag) — matches the Geant4 sweep's `{r:g}`.replace('.','p').
    let depths: [(f64, &str); 7] = [
        (0.5, "0p5"),
        (1.0, "1"),
        (2.0, "2"),
        (3.0, "3"),
        (5.0, "5"),
        (8.0, "8"),
        (10.0, "10"),
    ];

    let out_dir = Path::new("tests/comparisons/mono_e5_forward_spectrum");
    let _ = fs::create_dir_all(out_dir);

    // Geant4 detector radius law: max(0.1 mm, R/10); SRTC takes cm.
    let si_radius_cm = |depth_mm: f64| (0.1_f64.max(depth_mm / 10.0)) / 10.0;

    eprintln!(
        "\n# SRTC vs Geant4 forward spectrum — mono 5 MeV e⁻, Al sphere, central Si\n\
         flux-weighted mean energy ⟨E⟩ [MeV] (electron block); ratio = SRTC/G4.\n"
    );
    // Three columns of flux-weighted ⟨E⟩: SRTC sphere (the like-for-like match to the
    // Geant4 sphere reference), SRTC SLAB (planar detector — de-confounds the sphere's
    // tiny-central-target flux-estimator selection), and Geant4 sphere. A pinned SRTC
    // sphere ⟨E⟩ with a down-shifting SRTC slab ⟨E⟩ ⇒ the pinning is the estimator
    // artifact, NOT a transport bug (see the memory / project-spectrum-comparison).
    eprintln!(
        "{:>8} | {:>11} {:>11} {:>11} | {:>9} {:>9}",
        "depth_mm", "SRTCsphere⟨E⟩", "SRTCslab⟨E⟩", "G4sphere⟨E⟩", "sph/G4", "slab/G4"
    );

    let (emin, emax, nb) = (0.05f64, 6.0f64, 14usize);
    for (depth, tag) in depths {
        let srtc = sphere_spectrum_vec(
            e0,
            depth,
            ParticleType::Electron,
            si_radius_cm(depth),
            histories,
            &mg,
            &tables,
            dir,
        )
        .expect("srtc sphere spectrum");
        let srtc_slab =
            slab_spectrum_vec(e0, depth, ParticleType::Electron, histories, &mg, &tables)
                .expect("srtc slab spectrum");
        let g4 = parse_g4_electron(&ref_dir.join(format!("spectrum_{tag}mm.csv")));
        if g4.is_empty() {
            eprintln!("{depth:>8.1} | (no G4 electron flux at this depth)");
            continue;
        }
        let (e_srtc, e_slab, e_g4) = (
            mean_energy(&srtc),
            mean_energy(&srtc_slab),
            mean_energy(&g4),
        );
        eprintln!(
            "{:>8.1} | {:>11.4} {:>11.4} {:>11.4} | {:>9.3} {:>9.3}",
            depth,
            e_srtc,
            e_slab,
            e_g4,
            e_srtc / e_g4,
            e_slab / e_g4
        );

        // Normalized-shape overlay CSV for plotting.
        let ns = rebin_normalized(&srtc, emin, emax, nb);
        let ng = rebin_normalized(&g4, emin, emax, nb);
        let mut csv = String::from("e_lo_MeV,e_hi_MeV,srtc_norm,g4_norm\n");
        for b in 0..nb {
            let lo = emin * (emax / emin).powf(b as f64 / nb as f64);
            let hi = emin * (emax / emin).powf((b + 1) as f64 / nb as f64);
            csv.push_str(&format!("{lo:.4e},{hi:.4e},{:.5},{:.5}\n", ns[b], ng[b]));
        }
        let _ = fs::write(out_dir.join(format!("overlay_{tag}mm.csv")), csv);

        assert!(
            e_srtc.is_finite() && e_srtc > 0.0,
            "SRTC ⟨E⟩ invalid at {depth} mm"
        );
    }
    eprintln!(
        "\nReading it: ⟨E⟩ falls with depth as electrons slow. If SRTC *sphere* ⟨E⟩ stays\n\
         pinned near 5 MeV while SRTC *slab* ⟨E⟩ down-shifts like Geant4, the sphere pinning\n\
         is the tiny-central-target flux-estimator artifact (Bug C regime), NOT a transport\n\
         bug — the slab is the clean energy-transport check. Overlays in {}.",
        out_dir.display()
    );
}
