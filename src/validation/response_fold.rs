//! Response-fold closure: does the adjoint's response operator reproduce the
//! forward's own dose from the forward's own arrival flux?
//!
//! This is the experiment `docs/ELECTRON_ADJOINT_CAMPAIGN_STATUS.md` names as the
//! next step, and it was ad hoc the first time — the 0.90 closure that exonerated
//! the response operator is recorded in `VALIDATION_REFERENCE.md` §7 as a
//! conclusion with no way to rerun it. It is a harness now because CH-MS has to
//! be held against exactly the same measurement.
//!
//! The question it answers is narrow and worth stating precisely. An adjoint dose
//! is `Σ_g φ†(g)·J(g)`: an arrival flux the reverse walk delivers, folded through
//! a response function. The deep-electron deficit is somewhere in that product.
//! Take the FORWARD's arrival flux — which is not in question, it is a direct
//! track-length tally — and fold it through the ADJOINT's response. If that
//! reproduces the forward's own deposited dose, then `J` is sound and the deficit
//! lives in `φ†`.
//!
//! The forward's dose is a genuinely independent number here: `dose_by_group`
//! comes from energy actually deposited along the tracks, while the fold applies
//! the analytic thin-detector response to the same tracks' path length. They are
//! two different estimators of one quantity, which is what makes the ratio mean
//! something.
//!
//! The site's spectrum panels cannot do this: they recover the adjoint spectrum by
//! dividing the same response back out, so the operation cancels exactly what is
//! in question.

use anyhow::Result;
use std::path::Path;

use crate::adjoint::MultigroupData;
use crate::io::{HistorySamplingMode, SpectrumPoint};
use crate::mc3d::spherical_forward_run::solid_si_sphere_forward_mm;
use crate::mc3d::spherical_run::particle_si_response;
use crate::mc3d::ParticleType;
use crate::physics::{MaterialKind, PhysicsTables};

/// MeV/kg → MeV/g.
const MEV_PER_KG_TO_MEV_PER_G: f64 = 1.0e-3;

/// One (source energy, shield) cell of the closure.
#[derive(Debug, Clone)]
pub struct FoldCell {
    pub e0_mev: f64,
    pub shield_mm: f64,
    /// Forward's deposited dose, summed over groups [MeV/g per history].
    pub dose_deposited_mev_g: f64,
    /// The same tracks' flux folded through the adjoint response [MeV/g per history].
    pub dose_folded_mev_g: f64,
    /// `dose_folded / dose_deposited`. ~0.90 is the recorded closure.
    pub closure: f64,
    /// Fraction of the folded dose contributed below `floor_mev`, which is where
    /// the recorded 10% residual was attributed.
    pub folded_below_floor: f64,
}

/// Fold the forward's arrival flux through the adjoint's response, on the solid
/// Si sphere + Al shell the campaign measures.
///
/// `areal_g_cm2` is the adjoint detector convention (0.1 g/cm² by default), and
/// it is the one place the two sides can disagree by construction: the response
/// caps a stopper's deposit at its kinetic energy over that areal mass, so a
/// value far from the actual Si sphere's areal density will not close. The
/// sphere's own areal density is passed by default for that reason.
#[allow(clippy::too_many_arguments)]
pub fn fold_cell(
    e0_mev: f64,
    shield_mm: f64,
    si_radius_cm: f64,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    data_dir: &Path,
    n_histories: usize,
    seed: u64,
    areal_g_cm2: Option<f64>,
    floor_mev: f64,
) -> Result<FoldCell> {
    let mono = [SpectrumPoint {
        energy_mev: e0_mev,
        value: 1.0,
    }];
    let fwd = solid_si_sphere_forward_mm(
        shield_mm,
        si_radius_cm,
        &mono,
        ParticleType::Electron,
        mg,
        tables,
        data_dir,
        n_histories,
        seed,
        true,
        None,
        HistorySamplingMode::Population,
    )?;

    let al_m = mg
        .material(MaterialKind::Al.id())
        .ok_or_else(|| anyhow::anyhow!("Al multigroup data missing"))?;
    // Default to the detector's own areal density: a thin-detector response is
    // defined per unit areal mass, and the sphere it is standing in for has one.
    let areal = areal_g_cm2.unwrap_or_else(|| {
        // Mean chord of a sphere is 4R/3; areal mass along it is ρ·4R/3.
        MaterialKind::Si.density_g_cm3() * 4.0 * si_radius_cm / 3.0
    });
    let response = particle_si_response(al_m, tables, ParticleType::Electron, areal);

    let dose_deposited_mev_g =
        fwd.dose_mev_per_kg_by_group.iter().sum::<f64>() * MEV_PER_KG_TO_MEV_PER_G;

    let mut dose_folded_mev_g = 0.0;
    let mut below_floor = 0.0;
    for (g, &phi) in fwd.flux_by_group.iter().enumerate() {
        let j = response.get(g).copied().unwrap_or(0.0);
        let contrib = phi * j;
        dose_folded_mev_g += contrib;
        if fwd.group_energies_mev.get(g).copied().unwrap_or(0.0) < floor_mev {
            below_floor += contrib;
        }
    }

    Ok(FoldCell {
        e0_mev,
        shield_mm,
        dose_deposited_mev_g,
        dose_folded_mev_g,
        closure: dose_folded_mev_g / dose_deposited_mev_g.max(1e-300),
        folded_below_floor: below_floor / dose_folded_mev_g.max(1e-300),
    })
}

/// Print a closure table for a grid, labelled with the CH-MS state it ran under.
pub fn report(cells: &[FoldCell], chms: bool) {
    eprintln!(
        "\nresponse-fold closure (forward arrival flux x adjoint response / forward deposited dose)"
    );
    eprintln!("  SRTC_E_CHMS = {}", if chms { "1 (default)" } else { "0" });
    eprintln!("   E0[MeV]  shield[mm]   deposited     folded   closure   <floor");
    for c in cells {
        eprintln!(
            "  {:7.2}  {:9.2}  {:11.4e} {:10.4e}  {:7.3}  {:6.1}%",
            c.e0_mev,
            c.shield_mm,
            c.dose_deposited_mev_g,
            c.dose_folded_mev_g,
            c.closure,
            100.0 * c.folded_below_floor,
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The campaign's grid: the 1.08 g/cm² Al sphere (4.0 mm) at the source
    /// energies where CH-MS moves the dose the wrong way (2.5, 3.5, 5.0 MeV),
    /// plus the sub-range 1.5 MeV band for contrast.
    ///
    /// Run both ways and compare:
    ///   cargo test --release --features geometry_3d response_fold -- --ignored --nocapture
    ///   SRTC_E_CHMS=1 cargo test --release --features geometry_3d response_fold -- --ignored --nocapture
    ///
    /// Reading it: a closure that stays ~0.9 with CH-MS on says the response
    /// operator is still sound and the arrival SPECTRUM moved, so the next step
    /// is the band-by-band arrival comparison. A closure that moves says the
    /// weight carried per arrival changed, and the per-step climb tolls
    /// (`e_csd_measure`, `e_s_measure`) are where to look.
    /// How much of a deep electron adjoint dose is the bremsstrahlung channel the
    /// sphere harness never ran?
    ///
    /// Past ~1 g/cm² of Al an AE9 electron's range is spent and the dose at a
    /// central detector is photon-carried. Scoring that needs the `(Photon,
    /// Electron)` pass; the sphere ran only `(Electron, Electron)`.
    ///
    ///   cargo test --release --features geometry_3d brems_channel -- --ignored --nocapture
    #[test]
    #[ignore = "diagnostic: prints, asserts nothing; runs two adjoint passes per depth"]
    fn brems_channel_share_of_deep_electron_dose() {
        use crate::mc3d::spherical_run::{particle_si_response, run_adjoint_species_pass};
        use crate::physics::MaterialKind;
        use crate::validation::shield2dose::parse_irene_fluence;
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries unavailable");
            return;
        }
        let dd = Path::new("data/processed/jendl-5");
        let fl_path = Path::new(
            "test_spectrums/350x350x53_export/350x350x53.AE9.output_mean_fluenceIntv.txt",
        );
        if !fl_path.is_file() {
            crate::testsupport::note_skip("AE9 export not present");
            return;
        }
        let mg = MultigroupData::load(dd).expect("mg");
        let tables = PhysicsTables::load(dd).expect("tables");
        let fluence = parse_irene_fluence(fl_path).expect("fluence");
        let shield_m = mg.material(MaterialKind::Al.id()).expect("Al");
        let areal = det_areal_g_cm2();
        let n = std::env::var("SRTC_BREMS_HISTORIES")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(20_000usize);

        let r_e = particle_si_response(shield_m, &tables, ParticleType::Electron, areal);
        let r_g = particle_si_response(shield_m, &tables, ParticleType::Photon, areal);

        eprintln!("\nAE9 electron adjoint on an Al sphere: primary vs bremsstrahlung channel");
        eprintln!("  n={n} histories per pass, Si point detector, spherical_4pi");
        eprintln!("  mm     e->e [rad]   g->e [rad]    total     brem share");
        let depths: Vec<f64> = std::env::var("SRTC_BREMS_DEPTHS_MM")
            .ok()
            .map(|v| v.split(',').filter_map(|t| t.trim().parse().ok()).collect())
            .unwrap_or_else(|| vec![1.0, 2.0, 5.0, 10.0]);
        for &mm in &depths {
            let cm = mm / 10.0;
            let e = run_adjoint_species_pass(
                MaterialKind::Al,
                cm,
                &fluence,
                ParticleType::Electron,
                ParticleType::Electron,
                &mg,
                &tables,
                dd,
                r_e.clone(),
                n,
                11,
            )
            .expect("e pass");
            let g = run_adjoint_species_pass(
                MaterialKind::Al,
                cm,
                &fluence,
                ParticleType::Photon,
                ParticleType::Electron,
                &mg,
                &tables,
                dd,
                r_g.clone(),
                n,
                11,
            )
            .expect("g pass");
            let tot = e.dose_rad_day + g.dose_rad_day;
            eprintln!(
                "  {:4.1}  {:11.4e}  {:11.4e}  {:11.4e}   {:5.1}%",
                mm,
                e.dose_rad_day,
                g.dose_rad_day,
                tot,
                100.0 * g.dose_rad_day / tot.max(1e-300),
            );
        }
    }

    /// Si detector areal density [g/cm²] for the sphere-adjoint probes.
    ///
    /// The default is the 0.01 cm "thin detector" every SRTC/Shield2Dose dose
    /// number on this page uses: a POINT detector whose response is
    /// dE/dx × areal (charged-particle equilibrium), not a volume average.
    /// `SRTC_DET_AREAL_G_CM2` overrides it, which is how the point convention is
    /// swept toward a volume one — a Geant4 Si SPHERE of radius r has mean chord
    /// 4r/3, so the matching areal is ρ_Si·4r/3 (0.0932 for r = 0.3 mm, 0.3107
    /// for r = 1.0 mm). The two conventions diverge where the response's stop cap
    /// `(dedx·areal).min(E)` binds, i.e. once the detector is thick enough to
    /// stop the arriving electron rather than sample its dE/dx.
    fn det_areal_g_cm2() -> f64 {
        std::env::var("SRTC_DET_AREAL_G_CM2")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or_else(|| MaterialKind::Si.density_g_cm3() * 0.01)
    }

    /// Does the brems channel behave across materials, or only in aluminium?
    ///
    /// Bremsstrahlung yield scales roughly as Z², so a channel that was missing
    /// entirely should cost far more in tungsten (Z=74) than in aluminium
    /// (Z=13). If the fix is real the brem share must climb with Z at fixed
    /// areal depth; if it only ever fires in Al, something is material-specific.
    ///
    /// Depths are matched in **areal density**, not mm, so the comparison is of
    /// the same amount of shielding rather than the same geometry.
    ///
    ///   cargo test --release --features geometry_3d brems_across_materials -- --ignored --nocapture
    #[test]
    #[ignore = "diagnostic: prints, asserts nothing; two adjoint passes per (material, depth)"]
    fn brems_channel_across_materials() {
        use crate::mc3d::spherical_run::{particle_si_response, run_adjoint_species_pass};
        use crate::physics::MaterialKind;
        use crate::validation::shield2dose::parse_irene_fluence;
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries unavailable");
            return;
        }
        let dd = Path::new("data/processed/jendl-5");
        let fl = Path::new(
            "test_spectrums/350x350x53_export/350x350x53.AE9.output_mean_fluenceIntv.txt",
        );
        if !fl.is_file() {
            return;
        }
        let mg = MultigroupData::load(dd).expect("mg");
        let tables = PhysicsTables::load(dd).expect("tables");
        let fluence = parse_irene_fluence(fl).expect("fluence");
        let areal_det = det_areal_g_cm2();
        let n = std::env::var("SRTC_BREMS_HISTORIES")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(20_000usize);

        // (id, label, Z) — all present in the shipped multigroup library.
        let mats: &[(u16, &str, f64)] = &[
            (182, "Al", 13.0),
            (271, "Fe", 26.0),
            (27, "Cu", 29.0),
            (269, "W", 74.0),
        ];
        eprintln!("\nBrems channel vs shield material (AE9 electrons, Si point detector)");
        eprintln!("  n={n} per pass; depths matched in areal density [g/cm²]");
        eprintln!("  detector areal {areal_det:.4} g/cm² (SRTC_DET_AREAL_G_CM2)");
        eprintln!("  mat   Z   g/cm²    mm     e->e [rad]    g->e [rad]   brem share");
        for &g_cm2 in &[0.54f64, 1.35] {
            for &(id, label, z) in mats {
                let Ok(kind) = MaterialKind::from_id(id) else {
                    continue;
                };
                if mg.material(id).is_none() {
                    eprintln!("  {label}: absent from the library, skipped");
                    continue;
                }
                let rho = kind.density_g_cm3();
                let cm = g_cm2 / rho;
                let shield_m = mg.material(id).expect("mat");
                let r_e =
                    particle_si_response(shield_m, &tables, ParticleType::Electron, areal_det);
                let r_g = particle_si_response(shield_m, &tables, ParticleType::Photon, areal_det);
                let e = run_adjoint_species_pass(
                    kind,
                    cm,
                    &fluence,
                    ParticleType::Electron,
                    ParticleType::Electron,
                    &mg,
                    &tables,
                    dd,
                    r_e,
                    n,
                    11,
                );
                let g = run_adjoint_species_pass(
                    kind,
                    cm,
                    &fluence,
                    ParticleType::Photon,
                    ParticleType::Electron,
                    &mg,
                    &tables,
                    dd,
                    r_g,
                    n,
                    11,
                );
                match (e, g) {
                    (Ok(e), Ok(g)) => {
                        let tot = e.dose_rad_day + g.dose_rad_day;
                        eprintln!(
                            "  {:3}  {:3.0}  {:5.2}  {:5.2}  {:12.4e}  {:12.4e}   {:5.1}%",
                            label,
                            z,
                            g_cm2,
                            cm * 10.0,
                            e.dose_rad_day,
                            g.dose_rad_day,
                            100.0 * g.dose_rad_day / tot.max(1e-300),
                        );
                    }
                    _ => eprintln!("  {label}: pass failed"),
                }
            }
        }
    }

    /// The §7 closure, on the stack §7 measured it on: the **1D forward MC's**
    /// arrival spectrum folded through the adjoint response, against the 1D run's
    /// own dose. Reproducing ~0.90 here is what makes a CH-MS delta meaningful;
    /// the 3D-forward variant below is a different measurement.
    ///
    ///   cargo test --release --features geometry_3d fold_1d_closure -- --ignored --nocapture
    #[test]
    #[ignore = "diagnostic: prints, asserts only that the doses are finite; runs the 1D forward MC over the AE9 electron environment"]
    fn fold_1d_closure_vs_section7() {
        use crate::io::TransportGeometry;
        use crate::validation::shield2dose::{build_tasks, run_depth_tasks_parallel};
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries unavailable");
            return;
        }
        let dd = Path::new("data/processed/jendl-5");
        let export = Path::new("test_spectrums/350x350x53_export");
        if !export.is_dir() {
            crate::testsupport::note_skip("IRENE export not present");
            return;
        }
        let mg = MultigroupData::load(dd).expect("mg");
        let tables = PhysicsTables::load(dd).expect("tables");

        // spherical_4pi is the convention §7 states, and the trap the campaign
        // paid for: straight_ahead reads 2.5-3.6x high for electrons here.
        let det_cm = 0.01;
        let tasks = build_tasks(
            export,
            dd,
            det_cm,
            TransportGeometry::Spherical4Pi,
            2_000,
            7,
        )
        .expect("tasks");
        // The electron leg, at the depths bracketing 1.08 g/cm2 (4.0 mm Al).
        let picked: Vec<_> = tasks
            .into_iter()
            .filter(|t| t.case().particle_label == "electron")
            .filter(|t| (1.0..=6.0).contains(&t.shield_mm()))
            .collect();
        if picked.is_empty() {
            crate::testsupport::note_skip("no electron depths in range");
            return;
        }
        let (results, _) = run_depth_tasks_parallel(&picked, 8).expect("1D run");

        let areal = crate::physics::MaterialKind::Si.density_g_cm3() * det_cm;
        eprintln!("\n1D-forward response-fold closure (SRTC_E_CHMS has no effect on the 1D stack)");
        eprintln!("  shield[mm]   dose_total   dose_e-      folded    fold/tot  fold/e-");
        for r in &results {
            // Same (source_weight, histories) the dose itself is read with.
            let c = fold_1d(&r.run, 1.0, 1, &mg, &tables, areal, r.shield_mm).expect("fold");
            eprintln!(
                "  {:9.2}  {:11.4e} {:11.4e} {:11.4e}  {:8.3} {:8}",
                c.shield_mm,
                c.dose_rad_day,
                c.electron_dose_rad_day.unwrap_or(f64::NAN),
                c.folded_rad_day,
                c.closure,
                c.closure_vs_electron
                    .map(|v| format!("{v:.3}"))
                    .unwrap_or_else(|| "-".into()),
            );
            assert!(c.folded_rad_day.is_finite());
        }
    }

    #[test]
    #[ignore = "diagnostic: prints, asserts only that the doses are finite; slow 3D forward sweep; run explicitly (see doc comment)"]
    fn response_fold_closure_grid() {
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries unavailable");
            return;
        }
        let dd = Path::new("data/processed/jendl-5");
        let mg = MultigroupData::load(dd).expect("mg");
        let tables = PhysicsTables::load(dd).expect("tables");
        let chms = crate::mc3d::track::electron_chms_enabled();

        // 1.08 g/cm² Al = 4.0 mm; detector radius follows the Geant4 sphere
        // reference's per-depth convention (det_mm = shield_mm / 10).
        let shield_mm = 4.0;
        let si_r_cm = 0.04;
        let n = std::env::var("SRTC_FOLD_HISTORIES")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(200_000usize);

        let mut cells = Vec::new();
        for &e0 in &[1.5, 2.5, 3.5, 5.0] {
            // SRTC_FOLD_AREAL pins the response's areal mass, so the 3D fold can
            // be run against the same detector convention as the 1D one rather
            // than its own sphere's mean chord.
            let areal = std::env::var("SRTC_FOLD_AREAL")
                .ok()
                .and_then(|v| v.parse::<f64>().ok());
            let c = fold_cell(
                e0, shield_mm, si_r_cm, &mg, &tables, dd, n, 12345, areal, 0.1,
            )
            .expect("fold");
            cells.push(c);
        }
        report(&cells, chms);

        // Not a physics gate — this test exists to produce the comparison. It
        // only refuses numbers that cannot be read at all.
        for c in &cells {
            assert!(
                c.dose_deposited_mev_g.is_finite() && c.dose_folded_mev_g.is_finite(),
                "non-finite fold at {} MeV",
                c.e0_mev
            );
        }
    }
}

// ---------------------------------------------------------------------------
// The 1D-forward variant — the one §7's 0.90 was measured on
// ---------------------------------------------------------------------------

/// Fold the **1D forward MC's** arrival spectrum through the adjoint response.
///
/// This is the closure `VALIDATION_REFERENCE.md` §7 records at 0.90×, and it is
/// a different measurement from [`fold_cell`] above: §7 frames the whole
/// electron comparison as "adjoint ÷ 1D forward MC", so the arrival flux it
/// folds is the 1D stack's transported spectrum, not the 3D forward sphere's
/// track-length tally. The two are not interchangeable and their absolute
/// closures are not comparable.
///
/// Normalisation follows the dose exactly, and the trap is worth naming: the
/// `dose_rad`/`weighted_counts` pair both look like they need a per-history
/// division, and neither does. `RunResult::dose_rad_day` is built as
/// `total_dose_rad(1.0, 1)` (transport/mod.rs) — the tally weights already carry
/// the source fluence and the per-history average, so the `source_weight /
/// histories` arguments are identities there. Dividing by `run.histories` here
/// put the fold 4.4e4 low, which reads exactly like a broken response and is
/// only bookkeeping. The convention is mirrored rather than reinvented: pass the
/// same `(source_weight, histories)` this crate passes to `dose_rad`.
///
/// The 0.1 MeV floor §7 blames for the ~10% residual is the spectrum tally's own
/// `spectrum_tally_emin_mev` default — arrival flux below it is never scored, so
/// the fold cannot see it while the dose can.
pub struct Fold1dCell {
    pub shield_mm: f64,
    pub dose_rad_day: f64,
    pub folded_rad_day: f64,
    pub closure: f64,
    /// Electron-only dose row, when the run reports one — the fold is masked to
    /// electrons, so the total includes photon dose the fold cannot credit.
    pub electron_dose_rad_day: Option<f64>,
    pub closure_vs_electron: Option<f64>,
}

/// MeV/g → rad: `MEV_TO_J * J_PER_KG_TO_RAD * 1000 g/kg`.
const MEV_PER_G_TO_RAD: f64 = crate::MEV_TO_J * crate::J_PER_KG_TO_RAD * 1000.0;

/// Fold one 1D forward run's electron spectrum through the adjoint response.
pub fn fold_1d(
    run: &crate::transport::RunResult,
    source_weight: f64,
    histories: u64,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    areal_g_cm2: f64,
    shield_mm: f64,
) -> Result<Fold1dCell> {
    use crate::physics::ParticleKind;

    let al_m = mg
        .material(MaterialKind::Al.id())
        .ok_or_else(|| anyhow::anyhow!("Al multigroup data missing"))?;
    let response = particle_si_response(al_m, tables, ParticleType::Electron, areal_g_cm2);
    let gse = MultigroupData::electron_structure(al_m);
    let base = al_m.electron_base();

    let histories = histories.max(1) as f64;
    let mut folded_mev_g = 0.0;
    for row in &run.spectrum_rows {
        // Electron rows only, and never the heavy-ion secondary debug tally.
        if row.particle != Some(ParticleKind::Electron) || row.hi_secondary {
            continue;
        }
        let mid_mev = (row.bin_low_mev * row.bin_high_mev).sqrt();
        let Some(g) = gse.group_index(mid_mev * 1.0e6) else {
            continue;
        };
        let j = response.get(base + g).copied().unwrap_or(0.0);
        folded_mev_g += row.weighted_counts * source_weight / histories * j;
    }
    let folded_rad_day = folded_mev_g * MEV_PER_G_TO_RAD;

    let electron_dose_rad_day = run
        .dose_rows
        .iter()
        .find(|r| r.particle == Some(ParticleKind::Electron))
        .map(|r| r.dose_rad);

    Ok(Fold1dCell {
        shield_mm,
        dose_rad_day: run.dose_rad_day,
        folded_rad_day,
        closure: folded_rad_day / run.dose_rad_day.max(1e-300),
        electron_dose_rad_day,
        closure_vs_electron: electron_dose_rad_day.map(|d| folded_rad_day / d.max(1e-300)),
    })
}
