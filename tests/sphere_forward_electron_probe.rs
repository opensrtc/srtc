//! Diagnostic probe: mono-energetic electron dose-depth through the solid-Al-
//! sphere MG forward harness (`solid_si_sphere_forward_mm`), no exit
//! correction. Discriminates the AE9 sphere-forward anomaly (3.8x attenuation
//! 1->8 mm vs Geant4's 2200x): a mono line that attenuates properly indicts
//! the spectrum sampling/weighting; one that doesn't indicts the transport.
//! Run:
//!   SRTC_SPHERE_NO_EXIT_CORR=1 cargo test --release --features geometry_3d \
//!     --test sphere_forward_electron_probe -- --ignored --nocapture
#![cfg(feature = "geometry_3d")]

use std::path::Path;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::io::{HistorySamplingMode, SpectrumPoint};
use srtc_rs::mc3d::spherical_forward_run::solid_si_sphere_forward_mm;
use srtc_rs::mc3d::ParticleType;
use srtc_rs::physics::PhysicsTables;

const DATA_DIR: &str = "data/processed/jendl-5";

/// Histories per depth. The deepest points of a mono dose-depth curve are the
/// ones a shape comparison weighs most and the ones with the fewest survivors --
/// at 5 MeV and 10 mm of aluminium the primary range is spent, so 20 000
/// histories leave a handful of events and the point is noise. Override when the
/// deep end is load-bearing.
fn probe_histories() -> usize {
    std::env::var("SRTC_PROBE_HISTORIES")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(20_000)
}

/// Where do on-surface births land? Classifies points sampled exactly on the
/// outer Al sphere (the `SphericalExteriorSource` birth locus).
#[test]
#[ignore = "diagnostic probe"]
fn birth_point_region_classification() {
    use srtc_rs::mc3d::slab::build_spherical_si_al_geometry;
    for &mm in &[1.0f64, 5.0] {
        let det_cm = (0.1f64.max(mm / 10.0)) / 10.0;
        let (geometry, layout) = build_spherical_si_al_geometry(det_cm, mm / 10.0, 100.0);
        let mut counts = std::collections::HashMap::new();
        let n = 100_000u64;
        for i in 0..n {
            // Deterministic quasi-random directions on the sphere.
            let z = 2.0 * ((i as f64 + 0.5) / n as f64) - 1.0;
            let phi = 2.399963229728653 * i as f64; // golden angle
            let r = (1.0 - z * z).max(0.0).sqrt();
            let p = glam::DVec3::new(r * phi.cos(), r * phi.sin(), z) * layout.al_outer_radius_cm;
            *counts.entry(geometry.which_region(p)).or_insert(0u64) += 1;
        }
        eprintln!(
            "{mm} mm (r_outer {:.4} cm): {:?}  [shield={} source={}]",
            layout.al_outer_radius_cm, counts, layout.shield_region, layout.source_region
        );
    }
}

#[test]
#[ignore = "diagnostic probe"]
fn mono_electron_sphere_forward_dose_depth() {
    let data = Path::new(DATA_DIR);
    if !data.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: multigroup data unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    let e0: f64 = std::env::var("SRTC_PROBE_E0")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1.0);
    let fluence = vec![SpectrumPoint {
        energy_mev: e0,
        value: 1.0,
    }];
    let depths: Vec<f64> = std::env::var("SRTC_PROBE_DEPTHS")
        .ok()
        .map(|v| v.split(',').filter_map(|s| s.trim().parse().ok()).collect())
        .unwrap_or_else(|| vec![0.5, 1.0, 2.0, 3.0, 5.0]);
    // SRTC_PROBE_MATCH_G4_GEOM=1: treat `mm` as Geant4 does — the Al sphere
    // radius with the detector inside it — instead of as the Al thickness
    // outside it. Off reproduces M3/M4, whose deep points therefore carry 10%
    // more aluminium than the reference they were compared with (M5).
    let match_g4 = std::env::var("SRTC_PROBE_MATCH_G4_GEOM").as_deref() == Ok("1");
    for &mm in &depths {
        let det_cm = (0.1f64.max(mm / 10.0)) / 10.0;
        let al_mm = if match_g4 { mm - det_cm * 10.0 } else { mm };
        let r = solid_si_sphere_forward_mm(
            al_mm,
            det_cm,
            &fluence,
            ParticleType::Electron,
            &mg,
            &tables,
            data,
            probe_histories(),
            1,
            true, // per-history mono source at e0
            None,
            HistorySamplingMode::FixedPerBin,
        )
        .expect("forward run");
        let al_m = mg
            .material(srtc_rs::physics::MaterialKind::Al.id())
            .unwrap();
        let (n_e, n_g) = (al_m.n_e(), al_m.n_g());
        let e_flux: f64 = r.flux_by_group.iter().take(n_e).sum();
        let g_flux: f64 = r.flux_by_group.iter().skip(n_e).take(n_g).sum();
        // electron flux above 0.5 MeV (near-source survivors)
        let e_hi: f64 = r
            .flux_by_group
            .iter()
            .take(n_e)
            .zip(r.group_energies_mev.iter())
            .filter(|(_, e)| **e > 0.5)
            .map(|(f, _)| *f)
            .sum();
        eprintln!(
            "mono {e0} MeV, {mm} mm: dose {:.4e}  e_flux {:.3e} (>{:.1} MeV: {:.3e})  g_flux {:.3e}",
            r.dose_rad_day, e_flux, 0.5, e_hi, g_flux
        );
    }
}

/// Map the forward CH-MS effect across energy and depth, on a **range-scaled**
/// depth axis.
///
/// `mono_electron_sphere_forward_dose_depth` showed that at 5 MeV, CH-MS tracks
/// Geant4 out to ~0.3 of the CSDA range, overshoots near half the range, and
/// falls short past ~0.8 (docs/ELECTRON_ADJOINT_CHMS_LOG.md, M3). Those
/// landmarks are quoted as fractions of the range for a reason: if the feature is
/// a property of how far through its range an electron is, every energy should
/// collapse onto one curve in `depth / range` — and if it does not, the effect
/// carries an explicit energy scale and is something else.
///
/// Only the 5 MeV row has a committed Geant4 mono reference, so this measures
/// the CH-MS on/off RATIO, which needs no reference, and anchors it at 5 MeV.
///
/// Run both ways and diff the `map` lines:
///   SRTC_SPHERE_NO_EXIT_CORR=1 SRTC_PROBE_HISTORIES=200000 \
///     cargo test --release --features geometry_3d \
///     --test sphere_forward_electron_probe chms_map -- --ignored --nocapture
///   ... again with SRTC_E_CHMS=1
#[test]
#[ignore = "slow (E,depth) sweep; run explicitly, once per SRTC_E_CHMS setting"]
fn chms_map_energy_vs_range_fraction() {
    let data = Path::new(DATA_DIR);
    if !data.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("multigroup data unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    let al = srtc_rs::physics::MaterialKind::Al;
    // Aluminium density, to turn an areal range into a geometric depth.
    let rho = al.density_g_cm3();

    let energies: Vec<f64> = std::env::var("SRTC_MAP_E")
        .ok()
        .map(|v| v.split(',').filter_map(|s| s.trim().parse().ok()).collect())
        .unwrap_or_else(|| vec![1.0, 2.0, 3.5, 5.0, 8.0]);
    // Fractions of the CSDA range. 0.55 and 0.90 bracket the 5 MeV landmarks.
    let fracs: Vec<f64> = std::env::var("SRTC_MAP_F")
        .ok()
        .map(|v| v.split(',').filter_map(|s| s.trim().parse().ok()).collect())
        .unwrap_or_else(|| vec![0.10, 0.20, 0.35, 0.55, 0.75, 0.95]);

    let chms = srtc_rs::mc3d::track::electron_chms_enabled();
    eprintln!("# chms_map SRTC_E_CHMS={}", if chms { 1 } else { 0 });
    eprintln!("# e0_mev range_g_cm2 frac depth_mm dose_rad_day e_flux g_flux");

    for &e0 in &energies {
        let range = tables
            .csda_range_g_cm2(srtc_rs::physics::ParticleKind::Electron, al, e0)
            .expect("csda range");
        for &f in &fracs {
            let mm = 10.0 * f * range / rho;
            let det_cm = (0.1f64.max(mm / 10.0)) / 10.0;
            let fluence = vec![SpectrumPoint {
                energy_mev: e0,
                value: 1.0,
            }];
            let r = solid_si_sphere_forward_mm(
                mm,
                det_cm,
                &fluence,
                ParticleType::Electron,
                &mg,
                &tables,
                data,
                probe_histories(),
                1,
                true,
                None,
                HistorySamplingMode::FixedPerBin,
            )
            .expect("forward run");
            let al_m = mg.material(al.id()).unwrap();
            let (n_e, n_g) = (al_m.n_e(), al_m.n_g());
            let e_flux: f64 = r.flux_by_group.iter().take(n_e).sum();
            let g_flux: f64 = r.flux_by_group.iter().skip(n_e).take(n_g).sum();
            eprintln!(
                "map {e0:.2} {range:.4} {f:.2} {mm:.3} {:.6e} {:.6e} {:.6e}",
                r.dose_rad_day, e_flux, g_flux
            );
        }
    }
}

/// Is the forward bremsstrahlung production rate the cross-species cross section?
///
/// The electron free flight is sampled at `sigma_collision = sigma_t - sigma_csd`
/// and the collision is then split between same-block scatter and cross-species
/// production in proportion `same : cross` (`mgxs::sample_collision`). The brems
/// rate that comes out is therefore
///
///   sigma_collision * cross / (same + cross)
///
/// which equals `cross` -- the physical production rate -- only if
/// `sigma_collision == same + cross`. The CH-MS branch instead flies on
/// `sigma_hard + cross` and splits in proportion `hard : cross`, which yields
/// `cross` identically, with no dependence on the matrix total.
///
/// So the two paths agree on bremsstrahlung yield only where this ratio is 1.
/// This prints it per electron group.
///
///   cargo test --release --features geometry_3d \
///     --test sphere_forward_electron_probe brems_rate_consistency -- --ignored --nocapture
#[test]
#[ignore = "diagnostic: prints the per-group brems-rate ratio"]
fn brems_rate_consistency_between_flight_and_branching() {
    use srtc_rs::mc3d::mgxs::{CrossSections, MultigroupXs};
    use srtc_rs::mc3d::TransportMode;

    let data = Path::new(DATA_DIR);
    if !data.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("multigroup data unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let al = srtc_rs::physics::MaterialKind::Al;
    let xs = MultigroupXs::for_species(&mg, srtc_rs::physics::ParticleKind::Electron)
        .expect("electron xs");
    let m = mg.material(al.id()).expect("Al");
    let n_e = m.n_e();

    eprintln!("# electron groups in Al: brems rate as sampled vs as cross section");
    eprintln!("# g  E[MeV]   sigma_t    sigma_csd  sigma_coll  same       cross      coll/(same+cross)  brems_sampled/cross");
    let mut worst: f64 = 1.0;
    for g in (0..n_e).step_by((n_e / 24).max(1)) {
        let sigma_t = xs.sigma_total(g, al.id() as usize);
        let sigma_csd = xs.csda_neighbor_element(g, al.id() as usize, TransportMode::Forward);
        let (same, cross) =
            xs.reactive_macroscopic_cm1(g, al.id() as usize, TransportMode::Forward);
        let coll = (sigma_t - sigma_csd).max(0.0);
        let react = same + cross;
        if react <= 0.0 || cross <= 0.0 {
            continue;
        }
        let ratio = coll / react;
        // Brems events per unit path on the default path, divided by `cross`.
        let sampled_over_cross = coll * (cross / react) / cross;
        worst = worst.max(sampled_over_cross.max(1.0 / sampled_over_cross.max(1e-30)));
        eprintln!(
            "{g:4} {:8.4} {sigma_t:10.4e} {sigma_csd:10.4e} {coll:10.4e} {same:10.4e} {cross:10.4e} {ratio:12.4} {sampled_over_cross:18.4}",
            m.group_bounds_e.get(g).copied().unwrap_or(f64::NAN),
        );
    }
    eprintln!("\n# worst deviation from 1.0: {worst:.3}x");
}

/// AE9 trapped-electron dose vs aluminium depth through the 3D multigroup
/// forward sphere, at the depths and detector sizes of the committed Geant4
/// reference — which carries a Shield2Dose column for the same case, so one run
/// is scored against both external codes.
///
///   SRTC_SPHERE_NO_EXIT_CORR=1 SRTC_PROBE_HISTORIES=200000 \
///     cargo test --release --features geometry_3d \
///     --test sphere_forward_electron_probe ae9_sphere_forward -- --ignored --nocapture
#[test]
#[ignore = "AE9 spectrum through the 3D forward sphere; run explicitly per config"]
fn ae9_sphere_forward_dose_depth() {
    use srtc_rs::validation::shield2dose::parse_irene_fluence;

    let data = Path::new(DATA_DIR);
    let fl_path =
        Path::new("test_spectrums/350x350x53_export/350x350x53.AE9.output_mean_fluenceIntv.txt");
    if !data.join("multigroup_coupled.h5").is_file() || !fl_path.is_file() {
        srtc_rs::testsupport::note_skip("multigroup data or AE9 export unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    let fluence = parse_irene_fluence(fl_path).expect("AE9 fluence");

    // The Geant4 reference's own depth ladder and detector convention.
    let depths = [0.5f64, 1.0, 2.0, 3.0, 5.0, 8.0];
    eprintln!("# ae9 shield_mm dose_rad_day e_flux g_flux");
    // SRTC_PROBE_MATCH_G4_GEOM=1: treat `mm` as Geant4 does — the Al sphere
    // radius with the detector inside it — instead of as the Al thickness
    // outside it. Off reproduces M3/M4, whose deep points therefore carry 10%
    // more aluminium than the reference they were compared with (M5).
    let match_g4 = std::env::var("SRTC_PROBE_MATCH_G4_GEOM").as_deref() == Ok("1");
    for &mm in &depths {
        let det_cm = (0.1f64.max(mm / 10.0)) / 10.0;
        let al_mm = if match_g4 { mm - det_cm * 10.0 } else { mm };
        let r = solid_si_sphere_forward_mm(
            al_mm,
            det_cm,
            &fluence,
            ParticleType::Electron,
            &mg,
            &tables,
            data,
            probe_histories(),
            1,
            false,
            None,
            HistorySamplingMode::FixedPerBin,
        )
        .expect("forward run");
        let al_m = mg
            .material(srtc_rs::physics::MaterialKind::Al.id())
            .unwrap();
        let (n_e, n_g) = (al_m.n_e(), al_m.n_g());
        let e_flux: f64 = r.flux_by_group.iter().take(n_e).sum();
        let g_flux: f64 = r.flux_by_group.iter().skip(n_e).take(n_g).sum();
        // SRTC_PROBE_HIST_A>0: also run the 3D ADJOINT at the same Al depth, so
        // forward and adjoint are read against one Geant4 forward reference.
        let hist_a: usize = std::env::var("SRTC_PROBE_HIST_A")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(0);
        let adj = if hist_a > 0 {
            srtc_rs::mc3d::spherical_run::spherical_adjoint_dose_mm(
                al_mm,
                &fluence,
                ParticleType::Electron,
                &mg,
                &tables,
                data,
                0.01,
                hist_a,
                1,
            )
            .map(|d| (d.dose_rad_day, d.dose_std_rad))
            .unwrap_or((f64::NAN, f64::NAN))
        } else {
            (f64::NAN, f64::NAN)
        };
        eprintln!(
            "ae9 {mm} {:.6e} {:.6e} {:.6e} fwd_sd {:.2e} adj {:.6e} adj_sd {:.2e}",
            r.dose_rad_day, e_flux, g_flux, r.dose_std_rad, adj.0, adj.1
        );
    }
}

/// AE9 through a Fe or W sphere, **forward and adjoint side by side**, on the
/// Geant4 `fe_w_curves` convention (`mm` is the sphere radius, detector radius
/// max(0.1, mm/10) mm inside it). The Al probe above cannot tell an operator
/// error from an adjoint one in a high-Z shield; this can.
///
///   SRTC_SPHERE_NO_EXIT_CORR=1 SRTC_SPHERE_FWD_JOBS=96 SRTC_PROBE_SHIELD=fe \
///   SRTC_PROBE_DEPTHS=0.5,1,2,5,10 SRTC_PROBE_HISTORIES=20000 SRTC_PROBE_HIST_A=5000 \
///   cargo test --release --features geometry_3d --test sphere_forward_electron_probe \
///     ae9_material_sphere -- --ignored --nocapture
#[test]
#[ignore = "AE9 through a Fe/W sphere, forward and adjoint; run explicitly"]
fn ae9_material_sphere_forward_and_adjoint() {
    use srtc_rs::mc3d::spherical_forward_run::solid_si_sphere_forward_material_mm;
    use srtc_rs::mc3d::spherical_run::spherical_adjoint_dose_material_cm;
    use srtc_rs::validation::shield2dose::parse_irene_fluence;

    // SRTC_PROBE_DATA_DIR=<dir>: another library (a scratch rebuild).
    let data_dir = std::env::var("SRTC_PROBE_DATA_DIR").unwrap_or_else(|_| DATA_DIR.to_string());
    let data = Path::new(&data_dir);
    let fl_path =
        Path::new("test_spectrums/350x350x53_export/350x350x53.AE9.output_mean_fluenceIntv.txt");
    if !data.join("multigroup_coupled.h5").is_file() || !fl_path.is_file() {
        srtc_rs::testsupport::note_skip("multigroup data or AE9 export unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    let mut fluence = parse_irene_fluence(fl_path).expect("AE9 fluence");
    // SRTC_PROBE_E0=<MeV>: a mono-energetic line in place of the AE9 spectrum
    // (the same SpectrumPoint path both legs read), to resolve a forward/adjoint
    // mismatch by energy.
    if let Some(e0) = std::env::var("SRTC_PROBE_E0")
        .ok()
        .and_then(|v| v.parse::<f64>().ok())
    {
        // A narrow flat box (±2%): the group binning integrates the spectrum,
        // and a single point integrates to zero.
        fluence = vec![
            SpectrumPoint {
                energy_mev: 0.98 * e0,
                value: 1.0,
            },
            SpectrumPoint {
                energy_mev: 1.02 * e0,
                value: 1.0,
            },
        ];
    }
    let shield = match std::env::var("SRTC_PROBE_SHIELD")
        .unwrap_or_default()
        .to_ascii_lowercase()
        .as_str()
    {
        "w" => srtc_rs::physics::MaterialKind::Tungsten,
        "al" => srtc_rs::physics::MaterialKind::Al,
        "fe" | "" => srtc_rs::physics::MaterialKind::Iron,
        other => <srtc_rs::physics::MaterialKind as std::str::FromStr>::from_str(other)
            .expect("SRTC_PROBE_SHIELD material"),
    };
    let depths: Vec<f64> = std::env::var("SRTC_PROBE_DEPTHS")
        .ok()
        .map(|v| v.split(',').filter_map(|s| s.trim().parse().ok()).collect())
        .unwrap_or_else(|| vec![0.5, 1.0, 2.0, 5.0, 10.0]);
    let hist_a: usize = std::env::var("SRTC_PROBE_HIST_A")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(0);
    let seed: u64 = std::env::var("SRTC_PROBE_SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1);
    eprintln!("# mat {shield:?} mm fwd_rad_day fwd_sd adj_rad_day adj_sd");
    for &mm in &depths {
        // SRTC_PROBE_DET_MM=<mm>: override the detector-ball radius.
        let det_mm = std::env::var("SRTC_PROBE_DET_MM")
            .ok()
            .and_then(|v| v.parse::<f64>().ok())
            .unwrap_or_else(|| 0.1f64.max(mm / 10.0));
        // SRTC_PROBE_SHELL=1: R of shield OUTSIDE the Si ball (the shell
        // convention the point adjoint computes); default embeds the ball.
        let shell = std::env::var("SRTC_PROBE_SHELL").as_deref() == Ok("1");
        let r = solid_si_sphere_forward_material_mm(
            shield,
            if shell { mm } else { mm - det_mm },
            det_mm / 10.0,
            &fluence,
            // SRTC_PROBE_SOURCE=photon: a photon source for the forward leg
            // (photon → wall electron → Si checks; leave SRTC_PROBE_HIST_A unset).
            if std::env::var("SRTC_PROBE_SOURCE").as_deref() == Ok("photon") {
                ParticleType::Photon
            } else {
                ParticleType::Electron
            },
            &mg,
            &tables,
            data,
            probe_histories(),
            seed,
            HistorySamplingMode::FixedPerBin,
        )
        .expect("forward run");
        // SRTC_PROBE_ADJ_BALL=1: the adjoint in the Geant4 shell geometry (a Si
        // ball of radius det_mm inside R of shield, births over the ball).
        let adj_ball = std::env::var("SRTC_PROBE_ADJ_BALL").as_deref() == Ok("1");
        let adj = if hist_a > 0 && adj_ball {
            srtc_rs::mc3d::spherical_run::spherical_adjoint_dose_ball_cm(
                shield,
                mm / 10.0,
                det_mm / 10.0,
                &fluence,
                ParticleType::Electron,
                &mg,
                &tables,
                data,
                // SRTC_PROBE_ADJ_THICK_MM=<mm>: the thin-detector response's
                // slab (0 = the gated `reference_fe_w_dose_depth` convention;
                // default the ball radius, which caps stopping a second time).
                std::env::var("SRTC_PROBE_ADJ_THICK_MM")
                    .ok()
                    .and_then(|v| v.parse::<f64>().ok())
                    .unwrap_or(det_mm)
                    / 10.0,
                hist_a,
                seed,
            )
            .map(|d| (d.dose_rad_day, d.dose_std_rad))
            .unwrap_or((f64::NAN, f64::NAN))
        } else if hist_a > 0 {
            spherical_adjoint_dose_material_cm(
                shield,
                mm / 10.0,
                &fluence,
                ParticleType::Electron,
                &mg,
                &tables,
                data,
                det_mm / 10.0,
                hist_a,
                seed,
            )
            .map(|d| (d.dose_rad_day, d.dose_std_rad))
            .unwrap_or((f64::NAN, f64::NAN))
        } else {
            (f64::NAN, f64::NAN)
        };
        // The forward flux folded with the adjoint's OWN thin-detector response
        // (MeV·cm²/g per unit fluence), split by the block that carries it.
        // This is the quantity the adjoint estimates, in its convention — the
        // finite Si ball's energy-deposit tally above is not (a stopping
        // electron deposits all its energy there, not a dE/dx sample).
        let m = mg.material(shield.id()).expect("shield multigroup");
        let areal = srtc_rs::physics::MaterialKind::Si.density_g_cm3() * det_mm / 10.0;
        // The source sits on the OUTER surface: R of shield plus, in the shell
        // convention, the Si ball inside it.
        let r_out_cm = if shell {
            (mm + det_mm) / 10.0
        } else {
            mm / 10.0
        };
        let area = std::f64::consts::PI * r_out_cm * r_out_cm;
        let fold = |sp: ParticleType| -> f64 {
            srtc_rs::mc3d::spherical_run::particle_si_response(m, &tables, sp, areal)
                .iter()
                .zip(&r.flux_by_group)
                .map(|(resp, phi)| resp * phi)
                .sum::<f64>()
                * area
                * 1.602_176_634e-8
        };
        if std::env::var("SRTC_PROBE_DEBUG_FOLD").is_ok() {
            let re = srtc_rs::mc3d::spherical_run::particle_si_response(
                m,
                &tables,
                ParticleType::Electron,
                areal,
            );
            let rg = srtc_rs::mc3d::spherical_run::particle_si_response(
                m,
                &tables,
                ParticleType::Photon,
                areal,
            );
            eprintln!(
                "dbg len flux {} resp {} e_base {} g_base {} n_e {} n_g {}",
                r.flux_by_group.len(),
                re.len(),
                m.electron_base(),
                m.photon_base(),
                m.n_e(),
                m.n_g()
            );
            for g in (0..r.flux_by_group.len()).step_by(20) {
                eprintln!(
                    "dbg g {g} E {:.4e} flux {:.4e} re {:.4e} rg {:.4e}",
                    r.group_energies_mev.get(g).copied().unwrap_or(0.0),
                    r.flux_by_group[g],
                    re[g],
                    rg[g]
                );
            }
        }
        // SRTC_FOLD_OUT=<file>: the electron fold by coupled group (rad/day).
        if let Ok(path) = std::env::var("SRTC_FOLD_OUT") {
            let re = srtc_rs::mc3d::spherical_run::particle_si_response(
                m,
                &tables,
                ParticleType::Electron,
                areal,
            );
            let mut csv = String::from("group,e_mev,fold_rad_day\n");
            for g in 0..r.flux_by_group.len() {
                csv.push_str(&format!(
                    "{g},{:.6e},{:.6e}\n",
                    r.group_energies_mev[g],
                    re[g] * r.flux_by_group[g] * area * 1.602_176_634e-8
                ));
            }
            std::fs::write(path, csv).expect("write fold");
        }
        // SRTC_FLUX_OUT=<dir>: dump the forward detector flux per unit incident
        // fluence-rate unit (flux × πR²) by coupled group, with the photon
        // response, for comparison against Geant4's `spectrum_<mm>mm.csv`.
        if let Ok(dir) = std::env::var("SRTC_FLUX_OUT") {
            std::fs::create_dir_all(&dir).expect("out dir");
            let rg = srtc_rs::mc3d::spherical_run::particle_si_response(
                m,
                &tables,
                ParticleType::Photon,
                areal,
            );
            let re = srtc_rs::mc3d::spherical_run::particle_si_response(
                m,
                &tables,
                ParticleType::Electron,
                areal,
            );
            let mut csv = String::from("group,e_mev,flux_times_area,resp_e,resp_g\n");
            for g in 0..r.flux_by_group.len() {
                csv.push_str(&format!(
                    "{g},{:.6e},{:.6e},{:.6e},{:.6e}\n",
                    r.group_energies_mev[g],
                    r.flux_by_group[g] * area,
                    re[g],
                    rg[g]
                ));
            }
            std::fs::write(format!("{dir}/flux_{shield:?}_{mm}mm.csv"), csv).expect("write");
        }
        // SRTC_PROBE_SKIN=1: the two-step photon-carried dose (forward electron
        // flux by depth → brems emission density → photon-only adjoint).
        let skin = if hist_a > 0 && std::env::var("SRTC_PROBE_SKIN").as_deref() == Ok("1") {
            srtc_rs::mc3d::spherical_run::brems_skin_adjoint_dose(
                shield,
                mm / 10.0,
                &fluence,
                &mg,
                &tables,
                data,
                srtc_rs::physics::MaterialKind::Si.density_g_cm3() * det_mm / 10.0,
                probe_histories().min(20_000),
                hist_a,
                seed,
            )
            .map(|d| (d.dose_rad_day, d.dose_std_rad))
            .unwrap_or((f64::NAN, f64::NAN))
        } else {
            (f64::NAN, f64::NAN)
        };
        eprintln!(
            "matsphere {shield:?} {mm} {:.6e} {:.2e} {:.6e} {:.2e} fold_e {:.6e} fold_g {:.6e} skin {:.6e} {:.2e}",
            r.dose_rad_day,
            r.dose_std_rad,
            adj.0,
            adj.1,
            fold(ParticleType::Electron),
            fold(ParticleType::Photon),
            skin.0,
            skin.1
        );
    }
}

/// Species-resolved detector flux, per unit incident isotropic fluence, for the
/// four-engine flux scan (docs/ELECTRON_ADJOINT_CHMS_LOG.md, "The instrument has
/// to change"). Writes one CSV per depth in the SAME convention as the Geant4
/// `spectrum_*mm.csv` references, after both are normalised:
///
///   phi_norm(bin) = (track length / detector volume) per source × π R_s²
///
/// SRTC's `flux_by_group` is already track length ÷ volume per source, with the
/// source on the Al surface (R_s = R). An unshielded isotropic field gives
/// Σ phi_norm = 1, so absolute numbers are directly comparable — no ratio.
///
/// Must run with `SRTC_SPHERE_NO_EXIT_CORR=1`: the analytic shell correction
/// attenuates weight without degrading energy, so with it on the spectrum is
/// pinned at the source line and there is no photon transport in the shell.
///
///   SRTC_SPHERE_NO_EXIT_CORR=1 SRTC_PROBE_PARTICLE=photon SRTC_PROBE_E0=1 \
///   SRTC_PROBE_DEPTHS=2,10,30 SRTC_FLUX_OUT=out_dir SRTC_JOBS=32 \
///   cargo test --release --features geometry_3d --test sphere_forward_electron_probe \
///     species_flux_at_detector -- --ignored --nocapture
#[test]
#[ignore = "diagnostic probe"]
fn species_flux_at_detector() {
    let data = Path::new(DATA_DIR);
    if !data.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: multigroup data unavailable");
        return;
    }
    assert_eq!(
        std::env::var("SRTC_SPHERE_NO_EXIT_CORR").as_deref(),
        Ok("1"),
        "species flux needs SRTC_SPHERE_NO_EXIT_CORR=1 (the exit correction pins the spectrum)"
    );
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    let particle = match std::env::var("SRTC_PROBE_PARTICLE").as_deref() {
        Ok("photon") | Ok("gamma") => ParticleType::Photon,
        _ => ParticleType::Electron,
    };
    let e0: f64 = std::env::var("SRTC_PROBE_E0")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1.0);
    let depths: Vec<f64> = std::env::var("SRTC_PROBE_DEPTHS")
        .ok()
        .map(|v| v.split(',').filter_map(|s| s.trim().parse().ok()).collect())
        .unwrap_or_else(|| vec![2.0, 10.0, 30.0]);
    let out_dir = std::path::PathBuf::from(
        std::env::var("SRTC_FLUX_OUT").unwrap_or_else(|_| "target/species_flux".into()),
    );
    std::fs::create_dir_all(&out_dir).expect("out dir");
    let al_m = mg
        .material(srtc_rs::physics::MaterialKind::Al.id())
        .unwrap();
    let (n_e, n_g) = (al_m.n_e(), al_m.n_g());
    let blocks: [(&str, &[f64], usize); 2] = [
        ("e-", &al_m.group_bounds_e, 0),
        ("gamma", &al_m.group_bounds_g, n_e),
    ];
    // SRTC_PROBE_SPECTRUM=1 drives the spectrum path (`per_history_source =
    // false`) with Geant4's own two-point "mono" table instead of the mono path.
    let spectrum_path = std::env::var("SRTC_PROBE_SPECTRUM").as_deref() == Ok("1");
    let fluence = if spectrum_path {
        vec![
            SpectrumPoint {
                energy_mev: e0 * 0.98,
                value: 1.0,
            },
            SpectrumPoint {
                energy_mev: e0 * 1.02,
                value: 1.0,
            },
        ]
    } else {
        vec![SpectrumPoint {
            energy_mev: e0,
            value: 1.0,
        }]
    };
    for &mm in &depths {
        let det_mm = 0.1f64.max(mm / 10.0);
        // Geant4's `mm` is the Al sphere RADIUS with the detector inside it;
        // this harness's first argument is the Al THICKNESS outside the
        // detector. Pass R − det so the two are the same geometry.
        let r = solid_si_sphere_forward_mm(
            mm - det_mm,
            det_mm / 10.0,
            &fluence,
            particle,
            &mg,
            &tables,
            data,
            probe_histories(),
            1,
            !spectrum_path,
            None,
            HistorySamplingMode::FixedPerBin,
        )
        .expect("forward run");
        // R_s is the Al outer radius (= mm: the detector is inside it). The
        // harness's FixedPerBin double /N was fixed at source (M5 fault 1).
        let rs_cm = mm / 10.0;
        let area = std::f64::consts::PI * rs_cm * rs_cm;
        let tag = format!("{mm}").replace('.', "p");
        let path = out_dir.join(format!("spectrum_{tag}mm.csv"));
        let mut csv = String::from("species,e_lo_MeV,e_hi_MeV,phi_norm\n");
        let mut tot = [0.0f64; 2];
        for (k, (sp, bounds, base)) in blocks.iter().enumerate() {
            let n = bounds.len() - 1;
            debug_assert!(n == if k == 0 { n_e } else { n_g });
            for i in 0..n {
                // bounds are eV; order may be descending — report lo < hi.
                let (a, b) = (bounds[i] / 1e6, bounds[i + 1] / 1e6);
                let v = r.flux_by_group[base + i] * area;
                tot[k] += v;
                csv.push_str(&format!(
                    "{sp},{:.6e},{:.6e},{:.6e}\n",
                    a.min(b),
                    a.max(b),
                    v
                ));
            }
        }
        std::fs::write(&path, csv).expect("write csv");
        eprintln!(
            "flux {particle:?} {e0} MeV, {mm} mm (det {det_mm} mm): phi_e {:.4e}  phi_g {:.4e}  dose {:.4e}  -> {}",
            tot[0],
            tot[1],
            r.dose_rad_day,
            path.display()
        );
    }
}

/// SINGLE-PARTICLE brems-yield probe (docs/ELECTRON_ADJOINT_CHMS_LOG.md, M7).
///
/// One pencil electron at a time into a thick Al slab (no sphere, no detector,
/// no source normalization), tracked by `track_particle_3d` with waypoint
/// recording — the single-history debug mode — and with the SAME TrackOptions
/// the workflow builds. Per electron-energy bin it reports, side by side:
///
///   * ESTAR S_rad (mass radiative stopping, `data/fixtures/estar_electron_stopping.csv`)
///   * `rad_tab`   — the matrix-implied radiative rate the transport subtracts
///     from CSD under SRTC_E_DISCRETE_BREMS (`electron_brems_radiative_rate`)
///   * `S_rad_mc`  — photon energy ACTUALLY emitted per g/cm² of primary path
///   * `n_tab`/`n_mc` — matrix cross-species rate vs photons actually emitted, per g/cm²
///
/// plus the integral radiation yield Σk/E₀ against ESTAR's Y(E₀). Photons are
/// attributed to the energy bin of the waypoint segment they were emitted on
/// (matched by exact emission position), the same bin the path is charged to.
///
///   SRTC_E_CHMS=0|1 SRTC_E_DISCRETE_BREMS=0|1 SRTC_PROBE_E0=5 SRTC_PROBE_HISTORIES=20000 \
///   cargo test --release --features geometry_3d --test sphere_forward_electron_probe \
///     brems_yield_single_electron -- --ignored --nocapture
#[test]
#[ignore = "diagnostic probe"]
fn brems_yield_single_electron() {
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;
    use srtc_rs::mc3d::config::WeightConfig;
    use srtc_rs::mc3d::detector::DetectorBank;
    use srtc_rs::mc3d::mgxs::{CrossSections, MultigroupXs};
    use srtc_rs::mc3d::particle::Particle;
    use srtc_rs::mc3d::slab::SiDetectorMode;
    use srtc_rs::mc3d::track::{track_particle_3d, TrackEvent, TrackOptions};
    use srtc_rs::mc3d::{DVec3, TransportMode};
    use srtc_rs::physics::MaterialKind;

    let data = Path::new(DATA_DIR);
    if !data.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: multigroup data unavailable");
        return;
    }
    let flag = |k: &str, def: bool| {
        std::env::var(k)
            .map(|v| v == "1" || v.eq_ignore_ascii_case("true"))
            .unwrap_or(def)
    };
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    let xs = MultigroupXs::for_species(&mg, ParticleType::Electron).expect("xs");
    let e0: f64 = std::env::var("SRTC_PROBE_E0")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(5.0);
    let n = probe_histories();
    // SRTC_PROBE_MATERIAL: al (default) | si | fe | w | water | pe | graphite.
    let (al, estar_tag) = match std::env::var("SRTC_PROBE_MATERIAL")
        .unwrap_or_default()
        .to_ascii_lowercase()
        .as_str()
    {
        "si" => (MaterialKind::Si, "Si,"),
        "fe" => (MaterialKind::Iron, "Fe,"),
        "w" => (MaterialKind::Tungsten, "W,"),
        "water" => (MaterialKind::Water, "-"),
        "pe" => (MaterialKind::Polyethylene, "-"),
        "graphite" => (MaterialKind::Graphite, "-"),
        _ => (MaterialKind::Al, "Al,"),
    };
    let rho = al.density_g_cm3();
    let al_id = al.id() as usize;
    // 2x the CSDA range: every primary stops or backscatters.
    let al_cm = 2.0
        * tables
            .csda_range_g_cm2(ParticleType::Electron, al, e0)
            .expect("csda range")
        / rho;
    let (geometry, _) = srtc_rs::mc3d::slab::build_shield_slab_geometry_with_material(
        al_cm,
        1e-3,
        5.0,
        SiDetectorMode::Thin,
        al,
    );

    // Mirror WorkflowRunner::new's TrackOptions exactly, plus recording.
    let opts = TrackOptions {
        record_tracks: true,
        max_track_points: 1_000_000,
        electron_delta_rays: flag("SRTC_ELECTRON_DELTA", false),
        disable_electron_csd: flag("SRTC_DISABLE_E_CSD", false),
        electron_csd_exact_adjoint: flag("SRTC_E_CSD_EXACT_ADJ", false),
        electron_chms: srtc_rs::mc3d::track::electron_chms_enabled(),
        proton_chms: flag("SRTC_P_CHMS", true),
        proton_csd: flag("SRTC_P_CSD", true),
        ..TrackOptions::default()
    };
    let wc = WeightConfig::default();

    // ESTAR Al rows: E, S_col, S_rad, S_tot.
    let estar: Vec<(f64, f64, f64)> =
        std::fs::read_to_string("data/fixtures/estar_electron_stopping.csv")
            .expect("estar fixture")
            .lines()
            .filter(|l| l.starts_with(estar_tag))
            .map(|l| {
                let f: Vec<f64> = l.split(',').skip(1).map(|x| x.parse().unwrap()).collect();
                (f[0], f[2], f[3])
            })
            .collect();
    let estar_at = |e: f64, col: usize| -> f64 {
        if estar.len() < 2 {
            return f64::NAN;
        }
        let v = |r: &(f64, f64, f64)| if col == 0 { r.1 } else { r.2 };
        let i = estar
            .iter()
            .position(|r| r.0 >= e)
            .unwrap_or(estar.len() - 1)
            .max(1);
        let (a, b) = (&estar[i - 1], &estar[i]);
        let t = (e.ln() - a.0.ln()) / (b.0.ln() - a.0.ln());
        (v(a).ln() + t.clamp(0.0, 1.0) * (v(b).ln() - v(a).ln())).exp()
    };
    // ESTAR radiation yield Y(E0) = (1/E0) ∫ S_rad/S_tot dE (trapezoid on the table).
    let mut y_estar = 0.0;
    let mut prev: Option<(f64, f64)> = None;
    for r in estar.iter().filter(|r| r.0 <= e0 * 1.0001) {
        let f = r.1 / r.2;
        if let Some((pe, pf)) = prev {
            y_estar += 0.5 * (f + pf) * (r.0 - pe);
        }
        prev = Some((r.0, f));
    }
    y_estar /= e0;

    let edges = [0.01, 0.03, 0.1, 0.3, 0.5, 1.0, 2.0, 3.0, 4.0, e0 * 1.0001];
    let nb = edges.len() - 1;
    let bin_of = |e: f64| edges.windows(2).position(|w| e >= w[0] && e < w[1]);
    let (mut path_gcm2, mut k_sum, mut n_ph) = (vec![0.0; nb], vec![0.0; nb], vec![0.0; nb]);
    let (mut y_mc, mut unmatched, mut truncated, mut back) = (0.0f64, 0usize, 0usize, 0usize);

    let (mut stop_path, mut stop_z): (Vec<f64>, Vec<f64>) = (Vec::new(), Vec::new());
    for i in 0..n {
        let mut rng = ChaCha8Rng::seed_from_u64(424_242 + i as u64);
        let mut p = Particle::new(
            DVec3::new(0.0, 0.0, 1e-5),
            DVec3::new(0.0, 0.0, 1.0),
            e0,
            ParticleType::Electron,
            TransportMode::Forward,
            1.0,
        );
        let mut bank = DetectorBank::new();
        let res = track_particle_3d(
            &mut p,
            &geometry,
            &xs,
            Some(&tables),
            &wc,
            &mut bank,
            None,
            None,
            &opts,
            &mut rng,
        );
        let wp = &res.waypoints;
        if let Some(last) = wp.last() {
            if last.position[2] <= 0.0 {
                back += 1;
            } else if !matches!(last.event, TrackEvent::Death) || last.energy > 0.05 {
                // Ended inside the slab with energy left: a collision/point cap, not a stop.
                if last.position[2] < al_cm && last.energy > 0.05 {
                    truncated += 1;
                }
            }
        }
        let inside = |z: f64| z > 0.0 && z < al_cm;
        // Range statistics for primaries that stop in the slab: total path
        // (CSDA check — energy loss) and final depth (detour + straggling).
        if let Some(last) = wp.last() {
            if inside(last.position[2]) && last.energy <= 0.05 {
                let mut tot = 0.0;
                for w in wp.windows(2) {
                    let (a, b) = (w[0].position, w[1].position);
                    tot += ((b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2) + (b[2] - a[2]).powi(2))
                        .sqrt();
                }
                stop_path.push(tot * rho);
                stop_z.push(last.position[2] * rho);
            }
        }
        for w in wp.windows(2) {
            let (a, b) = (w[0].position, w[1].position);
            if inside(a[2]) && inside(b[2]) {
                if let Some(k) = bin_of(w[0].energy) {
                    let d = ((b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2) + (b[2] - a[2]).powi(2))
                        .sqrt();
                    path_gcm2[k] += d * rho;
                }
            }
        }
        for s in res
            .secondaries
            .iter()
            .filter(|s| s.particle_type == ParticleType::Photon)
        {
            y_mc += s.weight * s.energy / e0;
            let pos = [s.position.x, s.position.y, s.position.z];
            let j = wp.iter().position(|w| w.position == pos);
            match j.filter(|&j| j > 0).and_then(|j| bin_of(wp[j - 1].energy)) {
                Some(k) => {
                    k_sum[k] += s.weight * s.energy;
                    n_ph[k] += s.weight;
                }
                None => unmatched += 1,
            }
        }
    }
    eprintln!(
        "# brems_yield_single_electron {} E0={e0} MeV N={n} CHMS={} DISCRETE_BREMS={} \
         (backscattered {back}, truncated {truncated}, unmatched photons {unmatched})",
        al.name(),
        srtc_rs::mc3d::track::electron_chms_enabled() as u8,
        flag("SRTC_E_DISCRETE_BREMS", true) as u8,
    );
    eprintln!(
        "# radiation yield: MC {:.5}   ESTAR {y_estar:.5}   MC/ESTAR {:.3}",
        y_mc / n as f64,
        y_mc / n as f64 / y_estar
    );
    let csda = tables
        .csda_range_g_cm2(ParticleType::Electron, al, e0)
        .unwrap_or(f64::NAN);
    let stats = |v: &mut Vec<f64>| -> (f64, f64, f64, f64, f64) {
        v.sort_by(f64::total_cmp);
        let n = v.len().max(1) as f64;
        let mean = v.iter().sum::<f64>() / n;
        let sd = (v.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / n).sqrt();
        let q = |f: f64| {
            v.get(((v.len() as f64 - 1.0) * f) as usize)
                .copied()
                .unwrap_or(f64::NAN)
        };
        (mean, sd, q(0.5), q(0.9), q(0.99))
    };
    let (pm, psd, _, p90, p99) = stats(&mut stop_path);
    let (zm, zsd, z50, z90, z99) = stats(&mut stop_z);
    eprintln!(
        "# stopped {}: path/CSDA mean {:.3} sd {:.3} p90 {:.3} p99 {:.3}   (CSDA {csda:.4} g/cm2)",
        stop_path.len(),
        pm / csda,
        psd / csda,
        p90 / csda,
        p99 / csda
    );
    eprintln!(
        "# stop depth z/CSDA: mean {:.3} sd {:.3} p50 {:.3} p90 {:.3} p99 {:.3}",
        zm / csda,
        zsd / csda,
        z50 / csda,
        z90 / csda,
        z99 / csda
    );
    eprintln!(
        "{:>14} {:>9} {:>9} {:>9} {:>9} {:>8} {:>8} {:>9} {:>9} {:>8}",
        "E bin MeV",
        "path g/cm2",
        "S_rad_E",
        "rad_tab",
        "S_rad_mc",
        "mc/E",
        "tab/E",
        "n_tab",
        "n_mc",
        "nmc/tab"
    );
    for k in 0..nb {
        let ec = (edges[k] * edges[k + 1]).sqrt();
        let g = xs.group_of_energy_for(ec, ParticleType::Electron);
        let rad_tab = xs.electron_brems_radiative_rate(g, al_id);
        let (_same, cross) = xs.reactive_macroscopic_cm1(g, al_id, TransportMode::Forward);
        let n_tab = cross / rho;
        let s_e = estar_at(ec, 0);
        let p = path_gcm2[k].max(1e-300);
        let (s_mc, n_mc) = (k_sum[k] / p, n_ph[k] / p);
        eprintln!(
            "{:>6.3}-{:<7.3} {:>9.3e} {:>9.3e} {:>9.3e} {:>9.3e} {:>8.3} {:>8.3} {:>9.3e} {:>9.3e} {:>8.3}",
            edges[k], edges[k + 1], path_gcm2[k] / n as f64, s_e, rad_tab, s_mc,
            s_mc / s_e, rad_tab / s_e, n_tab, n_mc, n_mc / n_tab
        );
    }
}

/// The production adjoint path (`adjoint_point_species_spectrum`, what
/// `srtc mc3d` and the viewer run) on the harness sphere, with the analog photon
/// chain and with the two-step emission mesh, beside the harness's own two-step
/// number. The mesh run must reproduce the harness to be trusted anywhere else.
///
///   SRTC_PROBE_SHIELD=al SRTC_PROBE_DEPTHS=5,10 SRTC_PROBE_HIST_A=30000 \
///   cargo test --release --features geometry_3d --test sphere_forward_electron_probe \
///     production_adjoint_emission_mesh -- --ignored --nocapture
#[test]
#[ignore = "production adjoint, analog vs emission mesh vs harness; run explicitly"]
fn production_adjoint_emission_mesh_vs_harness() {
    use srtc_rs::mc3d::adjoint_species::adjoint_point_species_spectrum;
    use srtc_rs::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
    use srtc_rs::mc3d::slab::build_spherical_shell_geometry;
    use srtc_rs::mc3d::spherical_run::{particle_si_response, spherical_adjoint_dose_material_cm};
    use srtc_rs::mc3d::TransportMode;
    use srtc_rs::physics::MaterialKind;
    use srtc_rs::validation::shield2dose::parse_irene_fluence;

    let data = Path::new(DATA_DIR);
    let fl_path =
        Path::new("test_spectrums/350x350x53_export/350x350x53.AE9.output_mean_fluenceIntv.txt");
    if !data.join("multigroup_coupled.h5").is_file() || !fl_path.is_file() {
        srtc_rs::testsupport::note_skip("multigroup data or AE9 export unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    let mut fluence = parse_irene_fluence(fl_path).expect("AE9 fluence");
    // SRTC_PROBE_E0=<MeV>: a mono-energetic line in place of the AE9 spectrum
    // (the same SpectrumPoint path both legs read), to resolve a forward/adjoint
    // mismatch by energy.
    if let Some(e0) = std::env::var("SRTC_PROBE_E0")
        .ok()
        .and_then(|v| v.parse::<f64>().ok())
    {
        // A narrow flat box (±2%): the group binning integrates the spectrum,
        // and a single point integrates to zero.
        fluence = vec![
            SpectrumPoint {
                energy_mev: 0.98 * e0,
                value: 1.0,
            },
            SpectrumPoint {
                energy_mev: 1.02 * e0,
                value: 1.0,
            },
        ];
    }
    let shield = match std::env::var("SRTC_PROBE_SHIELD")
        .unwrap_or_default()
        .to_ascii_lowercase()
        .as_str()
    {
        "w" => MaterialKind::Tungsten,
        "fe" => MaterialKind::Iron,
        _ => MaterialKind::Al,
    };
    let depths: Vec<f64> = std::env::var("SRTC_PROBE_DEPTHS")
        .ok()
        .map(|v| v.split(',').filter_map(|s| s.trim().parse().ok()).collect())
        .unwrap_or_else(|| vec![5.0, 10.0]);
    let hist: usize = std::env::var("SRTC_PROBE_HIST_A")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(30_000);
    let jobs = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1);
    let m = mg.material(shield.id()).expect("shield multigroup");
    let conv = 1.602_176_634e-8; // MeV/g → rad
    for &mm in &depths {
        let det_mm = 0.1f64.max(mm / 10.0);
        let areal = MaterialKind::Si.density_g_cm3() * det_mm / 10.0;
        let (mut geometry, layout) = build_spherical_shell_geometry(shield, mm / 10.0, 100.0);
        geometry.detectors.push(geometry::Detector::point(
            1,
            "center",
            layout.detector_position,
        ));
        let re = particle_si_response(m, &tables, ParticleType::Electron, areal);
        let rg = particle_si_response(m, &tables, ParticleType::Photon, areal);
        let si_full: Vec<f64> = re.iter().zip(&rg).map(|(a, b)| a + b).collect();
        let config = TransportConfig {
            mesh_tallies: Vec::new(),
            charging: Default::default(),
            displacement_damage: Default::default(),
            seed: None,
            mode: TransportMode::Adjoint,
            workflow: WorkflowMode::PureAdjoint,
            n_histories: hist,
            geometry_path: "probe.mcnp".into(),
            xs_path: "data".into(),
            source_path: "data".into(),
            output_path: "probe.h5".into(),
            track_output: None,
            forward_source: None,
            source_sampling: HistorySamplingMode::Population,
            weight: WeightConfig {
                weight_diagnostics: false,
                ..WeightConfig::default()
            },
        };
        let run = |mesh: bool| -> (f64, f64) {
            if mesh {
                std::env::set_var("SRTC_ADJ_BREMS_MESH", "1");
            } else {
                std::env::remove_var("SRTC_ADJ_BREMS_MESH");
            }
            let spec = adjoint_point_species_spectrum(
                &config,
                &geometry,
                &mg,
                Some(&tables),
                m,
                &fluence,
                ParticleType::Electron,
                layout.source_region,
                &si_full,
                Some(1),
                1,
                jobs,
            )
            .expect("production adjoint");
            let (e0, ne, g0, ng) = (m.electron_base(), m.n_e(), m.photon_base(), m.n_g());
            (
                spec[e0..e0 + ne].iter().sum::<f64>() * conv,
                spec[g0..g0 + ng].iter().sum::<f64>() * conv,
            )
        };
        let analog = run(false);
        let mesh = run(true);
        std::env::remove_var("SRTC_ADJ_BREMS_MESH");
        std::env::set_var("SRTC_ADJ_TAIL", "1");
        let harness = spherical_adjoint_dose_material_cm(
            shield,
            mm / 10.0,
            &fluence,
            ParticleType::Electron,
            &mg,
            &tables,
            data,
            det_mm / 10.0,
            hist,
            1,
        )
        .expect("harness");
        eprintln!(
            "prodmesh {shield:?} {mm} analog e {:.4e} g {:.4e} | mesh e {:.4e} g {:.4e} | harness total {:.4e} ± {:.1e}",
            analog.0, analog.1, mesh.0, mesh.1, harness.dose_rad_day, harness.dose_std_rad
        );
    }
}

/// Forward reference for an arbitrary deck: the isotropic AE9 electron
/// environment transported forward, track-length flux scored in small volumes
/// and folded with the adjoint's own thin-detector response — the quantity
/// `srtc mc3d` reports for an adjoint point detector at the same place.
///
///   SRTC_PROBE_DECK=<deck.mcnp>           geometry
///   SRTC_PROBE_POINTS="x,y,z:vol;..."     a point inside each scoring cell and
///                                         that cell's volume in cm³
///   SRTC_PROBE_RADIUS=<cm>                source sphere about the origin; must
///                                         enclose every material region
///   SRTC_PROBE_HISTORIES / _BATCHES       histories per source bin, batches
///
///     SRTC_PROBE_DECK=... cargo test --release --features geometry_3d \
///         --test sphere_forward_electron_probe forward_fold_on_deck -- --ignored --nocapture
#[test]
#[ignore = "forward reference on a user deck; run explicitly with SRTC_PROBE_DECK"]
fn forward_fold_on_deck() {
    use rand::SeedableRng;
    use srtc_rs::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
    use srtc_rs::mc3d::detector::{DetectorBank, VolumetricDetector};
    use srtc_rs::mc3d::mgxs::MultigroupXs;
    use srtc_rs::mc3d::source::SourceSpectrum;
    use srtc_rs::mc3d::workflow::WorkflowRunner;
    use srtc_rs::mc3d::TransportMode;
    use srtc_rs::physics::MaterialKind;
    use srtc_rs::validation::shield2dose::parse_irene_fluence;

    let Ok(deck) = std::env::var("SRTC_PROBE_DECK") else {
        srtc_rs::testsupport::note_skip("SRTC_PROBE_DECK not set");
        return;
    };
    let data = Path::new(DATA_DIR);
    let fl_path =
        Path::new("test_spectrums/350x350x53_export/350x350x53.AE9.output_mean_fluenceIntv.txt");
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    let fluence = parse_irene_fluence(fl_path).expect("AE9 fluence");
    let geometry = geometry::parse_geometry_file(Path::new(&deck)).expect("deck");
    let radius: f64 = std::env::var("SRTC_PROBE_RADIUS")
        .ok()
        .and_then(|v| v.parse().ok())
        .expect("SRTC_PROBE_RADIUS");
    let source_region = geometry
        .which_region(geometry::DVec3::X * radius)
        .expect("source sphere lies in a region");
    let cells: Vec<(usize, f64)> = std::env::var("SRTC_PROBE_POINTS")
        .expect("SRTC_PROBE_POINTS")
        .split(';')
        .map(|s| {
            let (p, v) = s.split_once(':').expect("x,y,z:vol");
            let c: Vec<f64> = p
                .split(',')
                .map(|t| t.trim().parse().expect("coord"))
                .collect();
            let region = geometry
                .which_region(geometry::DVec3::new(c[0], c[1], c[2]))
                .expect("scoring point in a region");
            (region, v.trim().parse().expect("volume"))
        })
        .collect();
    let batches: u64 = std::env::var("SRTC_PROBE_BATCHES")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(8);
    let m = mg.material(MaterialKind::Al.id()).expect("Al multigroup");
    let response = MultigroupData::detector_response(m, &tables, MaterialKind::Si, 0.01);
    let (e0, ne, g0, ng) = (m.electron_base(), m.n_e(), m.photon_base(), m.n_g());
    let scale = std::f64::consts::PI * radius * radius * 1.602_176_634e-8;

    // [cell][batch] = (electron-carried, photon-carried) rad/day
    let mut rows: Vec<Vec<(f64, f64)>> = vec![Vec::new(); cells.len()];
    for b in 0..batches {
        let mut bank = DetectorBank::new();
        for (i, &(region, volume)) in cells.iter().enumerate() {
            let mut vol = VolumetricDetector::new(i + 1, format!("cell_{i}"), region, m.n_total);
            vol.region_volume = volume;
            vol.region_mass = volume * 1.0e-3;
            bank.volumetric_detectors.push(vol);
        }
        let config = TransportConfig {
            mesh_tallies: Vec::new(),
            charging: Default::default(),
            displacement_damage: Default::default(),
            seed: None,
            mode: TransportMode::Forward,
            workflow: WorkflowMode::PureForward,
            n_histories: probe_histories(),
            geometry_path: deck.clone().into(),
            xs_path: "data".into(),
            source_path: "data".into(),
            output_path: "probe.h5".into(),
            track_output: None,
            forward_source: None,
            source_sampling: HistorySamplingMode::FixedPerBin,
            weight: WeightConfig {
                weight_diagnostics: false,
                ..WeightConfig::default()
            },
        };
        let xs = MultigroupXs::for_species(&mg, ParticleType::Electron).expect("xs");
        let group_range = xs.primary_group_range();
        let mut runner = WorkflowRunner::new(
            config,
            geometry.clone(),
            Box::new(xs),
            Some(tables.clone()),
            bank,
        );
        runner.source_spectrum = Some(SourceSpectrum::from_irene_fluence(
            m,
            &fluence,
            ParticleType::Electron,
            Some(source_region),
            1.0,
        ));
        runner.forward_exterior_radius = Some(radius);
        runner.n_jobs = std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(1);
        runner.particle_type = ParticleType::Electron;
        runner.source_group_range = Some(group_range);
        runner.exit_correction = None;
        let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(1000 + b);
        let _ = runner.run(&mut rng);
        for (i, det) in runner.detectors.volumetric_detectors.iter().enumerate() {
            let fold = |lo: usize, n: usize| -> f64 {
                (lo..lo + n).map(|g| det.flux[g] * response[g]).sum::<f64>() * scale
            };
            rows[i].push((fold(e0, ne), fold(g0, ng)));
        }
    }
    let stat = |v: Vec<f64>| -> (f64, f64) {
        let n = v.len() as f64;
        let mean = v.iter().sum::<f64>() / n;
        let var = v.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (n - 1.0).max(1.0);
        (mean, (var / n).sqrt())
    };
    for (i, r) in rows.iter().enumerate() {
        let (e, de) = stat(r.iter().map(|x| x.0).collect());
        let (g, dg) = stat(r.iter().map(|x| x.1).collect());
        eprintln!(
            "deckfold cell {i} region {} electron {e:.4e} ± {de:.1e} photon {g:.4e} ± {dg:.1e} rad/day ({batches} batches)",
            cells[i].0
        );
    }
}

/// AP9 protons deep in aluminium, 3D FORWARD and 3D ADJOINT side by side, on the
/// Geant4 `ap9_proton_deep` convention (`mm` is the sphere radius, Si detector
/// radius mm/10 inside it). The adjoint reads 1.13 / 1.54 / 1.81 of Geant4 at
/// 100 / 200 / 300 mm through `detector-report`; this separates "the multigroup
/// operator is wrong" (forward high too) from "the adjoint walk is wrong".
///
///   SRTC_SPHERE_FWD_JOBS=96 SRTC_PROBE_HISTORIES=200000 SRTC_PROBE_HIST_A=2000 \
///   cargo test --release --features geometry_3d --test sphere_forward_electron_probe \
///       -- --ignored ap9_deep_forward_vs_adjoint --nocapture
#[test]
#[ignore = "AP9 protons through a deep Al sphere, forward and adjoint; run explicitly"]
fn ap9_deep_forward_vs_adjoint() {
    use srtc_rs::validation::shield2dose::parse_irene_fluence;

    // SRTC_PROBE_DATA overrides the library (a scratch build under test).
    let data_owned = std::env::var("SRTC_PROBE_DATA").unwrap_or_else(|_| DATA_DIR.to_string());
    let data = Path::new(&data_owned);
    let fl_path =
        Path::new("test_spectrums/350x350x53_export/350x350x53.AP9.output_mean_fluenceIntv.txt");
    if !data.join("multigroup_coupled.h5").is_file() || !fl_path.is_file() {
        srtc_rs::testsupport::note_skip("multigroup data or AP9 export unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    let ap9 = parse_irene_fluence(fl_path).expect("AP9 fluence");
    // SRTC_PROBE_PARTICLE=neutron: source particle for the box/mono modes, to
    // test one leg of the adjoint p<->n conversion chain in isolation.
    let src_particle = match std::env::var("SRTC_PROBE_PARTICLE").as_deref() {
        Ok("neutron") => ParticleType::Neutron,
        _ => ParticleType::Proton,
    };
    let depths: Vec<f64> = std::env::var("SRTC_PROBE_DEPTHS")
        .ok()
        .map(|v| v.split(',').filter_map(|x| x.trim().parse().ok()).collect())
        .unwrap_or_else(|| vec![37.05, 100.0, 200.0, 300.0]);
    // SRTC_PROBE_MONO=E0,E1,…: replace AP9 by a ±2% box at each E0 [MeV] and
    // read adjoint against forward (reciprocity; Geant4 not involved), to find
    // which source energies carry the deep adjoint excess.
    let monos: Vec<f64> = std::env::var("SRTC_PROBE_MONO")
        .ok()
        .map(|v| v.split(',').filter_map(|x| x.trim().parse().ok()).collect())
        .unwrap_or_default();
    // SRTC_PROBE_BOX=lo:hi;lo:hi [MeV]: a flat source exactly one multigroup
    // group wide, so the adjoint's group-integrated fold is exact and any
    // adjoint/forward mismatch is transport, not fold resolution.
    let boxes: Vec<(f64, f64)> = std::env::var("SRTC_PROBE_BOX")
        .ok()
        .map(|v| {
            v.split(';')
                .filter_map(|b| {
                    let (lo, hi) = b.split_once(':')?;
                    Some((lo.trim().parse().ok()?, hi.trim().parse().ok()?))
                })
                .collect()
        })
        .unwrap_or_default();
    let monos = if boxes.is_empty() { monos } else { vec![0.0] };
    let sources: Vec<(String, Vec<SpectrumPoint>)> = if !boxes.is_empty() {
        boxes
            .iter()
            .map(|&(lo, hi)| {
                let pts = vec![
                    SpectrumPoint {
                        energy_mev: lo * 1.0001,
                        value: 1.0,
                    },
                    SpectrumPoint {
                        energy_mev: hi * 0.9999,
                        value: 1.0,
                    },
                ];
                (format!("box{lo}-{hi}"), pts)
            })
            .collect()
    } else if monos.is_empty() {
        vec![("ap9".to_string(), ap9)]
    } else {
        monos
            .iter()
            .map(|&e| {
                let pts = [(0.97, 1e-12), (0.98, 1.0), (1.02, 1.0), (1.03, 1e-12)]
                    .iter()
                    .map(|&(f, v)| SpectrumPoint {
                        energy_mev: e * f,
                        value: v,
                    })
                    .collect();
                (format!("mono{e}"), pts)
            })
            .collect()
    };
    for (label, fluence) in &sources {
        let fluence = fluence.as_slice();
        let hist_a: usize = std::env::var("SRTC_PROBE_HIST_A")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(2000);
        let seed: u64 = std::env::var("SRTC_PROBE_SEED")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(1);
        let g4 = |mm: f64| match mm as i64 {
            37 => 0.3629,
            100 => 0.1242,
            200 => 0.03875,
            300 => 0.01042,
            _ => f64::NAN,
        };
        eprintln!("# ap9 sphere_mm  g4  fwd  fwd_sd  fwd/g4  adj  adj_sd  adj/g4");
        for &mm in &depths {
            let det_cm = (mm / 10.0) / 10.0;
            let al_mm = mm - det_cm * 10.0;
            let f = solid_si_sphere_forward_mm(
                al_mm,
                det_cm,
                fluence,
                src_particle,
                &mg,
                &tables,
                data,
                probe_histories(),
                seed,
                false,
                None,
                HistorySamplingMode::FixedPerBin,
            )
            .expect("forward run");
            let _ = srtc_rs::mc3d::source::adjoint_fold_moments(true);
            let a = srtc_rs::mc3d::spherical_run::spherical_adjoint_dose_mm(
                al_mm,
                fluence,
                src_particle,
                &mg,
                &tables,
                data,
                0.0429,
                hist_a,
                seed,
            )
            .map(|d| (d.dose_rad_day, d.dose_std_rad))
            .unwrap_or((f64::NAN, f64::NAN));
            let (fd, fc) = srtc_rs::mc3d::source::adjoint_fold_moments(true);
            eprintln!(
            "  fold {label} {mm}: direct sum {:.3e} n {} max {:.3e} | crossed sum {:.3e} n {} max {:.3e}",
            fd.sum, fd.n, fd.max, fc.sum, fc.n, fc.max
        );
            let g = if monos.is_empty() {
                g4(mm)
            } else {
                f.dose_rad_day
            };
            eprintln!(
                "{label} {mm} {g:.4e} {:.4e} {:.2e} {:.2} {:.4e} {:.2e} {:.2}",
                f.dose_rad_day,
                f.dose_std_rad,
                f.dose_rad_day / g,
                a.0,
                a.1,
                a.0 / g
            );
        }
    }
}
