//! SRTC transported-spectrum dump for SRTC-vs-Geant4 differential comparison.
//!
//! Runs the solid-Al-sphere forward MC and writes the per-group track-length flux
//! (`flux_by_group`) at the central Si detector — the same estimator the Geant4
//! `sphere_dose` app now emits (`SPECTRUM_OUT`). Compared bin-by-bin, this localizes
//! physics discrepancies by energy region rather than folding to one dose number.
#![cfg(feature = "geometry_3d")]

use anyhow::Result;
use std::io::Write;
use std::path::Path;

use crate::adjoint::MultigroupData;
use crate::io::{HistorySamplingMode, SpectrumPoint};
use crate::mc3d::spherical_forward_run::solid_si_sphere_forward_mm;
use crate::mc3d::ParticleType;
use crate::physics::PhysicsTables;

/// Write the SRTC transported flux spectrum (per group) at the central detector for
/// a mono `e0_mev` beam through `shield_mm` of Al, to `out` as CSV
/// (`e_mid_MeV,flux_per_src`).
pub fn dump_sphere_spectrum(
    e0_mev: f64,
    shield_mm: f64,
    particle: ParticleType,
    si_radius_cm: f64,
    n_histories: usize,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    data_dir: &Path,
    out: &Path,
) -> Result<()> {
    let spec = sphere_spectrum_vec(
        e0_mev,
        shield_mm,
        particle,
        si_radius_cm,
        n_histories,
        mg,
        tables,
        data_dir,
    )?;
    let mut f = std::fs::File::create(out)?;
    writeln!(f, "e_mid_MeV,flux_per_src")?;
    for (e, flux) in spec {
        writeln!(f, "{:.6e},{:.6e}", e, flux)?;
    }
    Ok(())
}

/// SRTC transported flux spectrum at the central Si detector as `(e_mid_MeV,
/// flux_per_src)` for the primary species' block — the in-memory form of
/// [`dump_sphere_spectrum`], for comparison harnesses (e.g. the Geant4 `mono_e5`
/// forward reference).
#[allow(clippy::too_many_arguments)]
pub fn sphere_spectrum_vec(
    e0_mev: f64,
    shield_mm: f64,
    particle: ParticleType,
    si_radius_cm: f64,
    n_histories: usize,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    data_dir: &Path,
) -> Result<Vec<(f64, f64)>> {
    let mono = [SpectrumPoint {
        energy_mev: e0_mev,
        value: 1.0,
    }];
    let r = solid_si_sphere_forward_mm(
        shield_mm,
        si_radius_cm,
        &mono,
        particle,
        mg,
        tables,
        data_dir,
        n_histories,
        1,
        true,
        None,
        HistorySamplingMode::Population,
    )?;
    // Extract only the primary species' coupled-group block (the 600 coupled
    // groups interleave e / γ / hadron / neutron energies).
    let m = mg.material(crate::physics::MaterialKind::Al.id()).unwrap();
    let (lo, hi) = match particle {
        ParticleType::Electron => (0, m.n_e()),
        ParticleType::Photon => (m.n_e(), m.n_e() + m.n_g()),
        ParticleType::Neutron => (m.neutron_base(), m.neutron_end()),
        _ => (m.n_e() + m.n_g(), m.neutron_base()), // proton / hadron block
    };
    let mut out = Vec::new();
    for g in lo..hi.min(r.group_energies_mev.len()) {
        let e = r.group_energies_mev[g];
        let flux = r.flux_by_group.get(g).copied().unwrap_or(0.0);
        if e > 0.0 {
            out.push((e, flux));
        }
    }
    Ok(out)
}

/// SRTC transported spectrum in a **slab** — normal-incidence mono beam, flux in a
/// thin Si layer behind `shield_mm` of Al. Removes the sphere's tiny-central-target
/// selection (the Bug C regime): the planar detector catches all forward flux, so
/// the spectrum reflects energy transport alone. Extracts the primary species block.
pub fn dump_slab_spectrum(
    e0_mev: f64,
    shield_mm: f64,
    particle: ParticleType,
    n_histories: usize,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    out: &Path,
) -> Result<()> {
    let spec = slab_spectrum_vec(e0_mev, shield_mm, particle, n_histories, mg, tables)?;
    let mut f = std::fs::File::create(out)?;
    writeln!(f, "e_mid_MeV,flux_per_src")?;
    for (e, flux) in spec {
        writeln!(f, "{:.6e},{:.6e}", e, flux)?;
    }
    Ok(())
}

/// In-memory form of [`dump_slab_spectrum`] — the SRTC slab transported spectrum
/// `(e_mid_MeV, flux_per_src)` for the primary block. The slab (planar detector, all
/// forward flux) de-confounds the sphere's tiny-central-target selection, so it is the
/// clean energy-transport check.
#[allow(clippy::too_many_arguments)]
pub fn slab_spectrum_vec(
    e0_mev: f64,
    shield_mm: f64,
    particle: ParticleType,
    n_histories: usize,
    mg: &MultigroupData,
    tables: &PhysicsTables,
) -> Result<Vec<(f64, f64)>> {
    let run = slab_run(e0_mev, shield_mm, particle, n_histories, mg, tables)?;
    let m = mg.material(crate::physics::MaterialKind::Al.id()).unwrap();
    let (lo, hi) = match particle {
        ParticleType::Electron => (0, m.n_e()),
        ParticleType::Photon => (m.n_e(), m.n_e() + m.n_g()),
        ParticleType::Neutron => (m.neutron_base(), m.neutron_end()),
        _ => (m.n_e() + m.n_g(), m.neutron_base()),
    };
    let mut out = Vec::new();
    for g in lo..hi.min(run.group_energies_mev.len()) {
        if run.group_energies_mev[g] > 0.0 {
            out.push((run.group_energies_mev[g], run.flux_per_src[g]));
        }
    }
    Ok(out)
}

/// Full result of a mono pencil-beam slab run: per-group track-length flux
/// (all coupled species blocks) and deposited energy in the Si layer, per source.
pub struct SlabRunResult {
    /// Group mid energies [MeV] over the full coupled vector.
    pub group_energies_mev: Vec<f64>,
    /// Track-length tally per group per source [cm/src] (detector volume = 1 cm³
    /// convention, i.e. raw track length in the Si layer).
    pub flux_per_src: Vec<f64>,
    /// Deposited energy in the Si layer per source [MeV/src].
    pub edep_mev_per_src: f64,
}

/// Mono pencil beam on the SRTC slab (Al `shield_mm`, thin Si behind): tally the
/// full coupled flux vector + Si edep. Shared by [`slab_spectrum_vec`] (primary
/// block) and [`slab_spectrum_all_species`] (3-way engine comparison).
pub fn slab_run(
    e0_mev: f64,
    shield_mm: f64,
    particle: ParticleType,
    n_histories: usize,
    mg: &MultigroupData,
    tables: &PhysicsTables,
) -> Result<SlabRunResult> {
    use crate::mc3d::config::WeightConfig;
    use crate::mc3d::detector::{DetectorBank, VolumetricDetector};
    use crate::mc3d::particle::Particle;
    use crate::mc3d::slab::{build_shield_slab_geometry_with_mode, SiDetectorMode};
    use crate::mc3d::track::{track_particle_3d, TrackOptions};
    use crate::mc3d::{mgxs::MultigroupXs, DVec3, TransportMode};
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;

    let (geometry, layout) = build_shield_slab_geometry_with_mode(
        shield_mm / 10.0,
        0.02,
        5.0,
        SiDetectorMode::Transport,
    );
    let xs = MultigroupXs::for_species(mg, particle)?;
    let m = mg.material(crate::physics::MaterialKind::Al.id()).unwrap();
    let n_groups = m.n_total;
    let wc = WeightConfig::default();
    let opts = TrackOptions {
        max_collisions: 4000,
        electron_chms: crate::mc3d::track::electron_chms_enabled(),
        ..TrackOptions::default()
    };
    let mut flux = vec![0.0f64; n_groups];
    let mut edep = 0.0f64;
    for i in 0..n_histories {
        let mut rng = ChaCha8Rng::seed_from_u64(9000 + i as u64);
        let mut p = Particle::new(
            DVec3::new(0.0, 0.0, -1e-4),
            DVec3::new(0.0, 0.0, 1.0),
            e0_mev,
            particle,
            TransportMode::Forward,
            1.0,
        );
        let mut bank = DetectorBank::new();
        let mut vol = VolumetricDetector::new(1, "si", layout.detector_region, n_groups);
        // volume = 1 → flux tally is raw track length [cm]; mass = 1 → dose tally
        // is raw weighted edep [MeV].
        vol.region_volume = 1.0;
        vol.region_mass = 1.0;
        bank.volumetric_detectors.push(vol);
        track_particle_3d(
            &mut p,
            &geometry,
            &xs,
            Some(tables),
            &wc,
            &mut bank,
            None,
            None,
            &opts,
            &mut rng,
        );
        for (g, v) in bank.volumetric_detectors[0].flux.iter().enumerate() {
            flux[g] += v;
        }
        edep += bank.volumetric_detectors[0].dose.iter().sum::<f64>();
    }
    let nn = n_histories.max(1) as f64;
    for v in &mut flux {
        *v /= nn;
    }
    Ok(SlabRunResult {
        group_energies_mev: m.group_energies().iter().map(|e| e / 1.0e6).collect(),
        flux_per_src: flux,
        edep_mev_per_src: edep / nn,
    })
}

/// COUPLED mono pencil-beam slab run via the production [`WorkflowRunner`] — unlike
/// [`slab_run`]'s bare tracking loop, the runner transports cross-species
/// secondaries (e→γ bremsstrahlung, p→n) with the production stack policy, so the
/// photon/neutron blocks fill. Same detector conventions (volume = 1 → tracklen
/// [cm/src]; mass = 1 → raw edep [MeV/src]).
pub fn slab_run_coupled(
    e0_mev: f64,
    shield_mm: f64,
    particle: ParticleType,
    n_histories: usize,
    mg: &MultigroupData,
    tables: &PhysicsTables,
) -> Result<SlabRunResult> {
    slab_run_coupled_material(
        e0_mev,
        shield_mm,
        particle,
        n_histories,
        mg,
        tables,
        crate::physics::MaterialKind::Al,
    )
}

/// [`slab_run_coupled`] with a selectable shield material (Fe/W validation).
pub fn slab_run_coupled_material(
    e0_mev: f64,
    shield_mm: f64,
    particle: ParticleType,
    n_histories: usize,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    shield_material: crate::physics::MaterialKind,
) -> Result<SlabRunResult> {
    let seed = std::env::var("SRTC_SLAB_SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(9000);
    slab_species_run(
        e0_mev,
        shield_mm,
        particle,
        n_histories,
        mg,
        tables,
        shield_material,
        &SlabSpeciesOptions {
            n_jobs: 1,
            seed,
            lateral_half_width_cm: None,
        },
    )
}

/// Run controls for [`slab_species_run`].
#[derive(Debug, Clone, Copy)]
pub struct SlabSpeciesOptions {
    /// Forward worker count. The result is fixed by (`seed`, `n_jobs`) — the
    /// histories are cut into `4·n_jobs` chunks with their own RNG streams —
    /// and not by how many threads rayon actually runs them on. 1 runs the
    /// sequential loop.
    pub n_jobs: usize,
    /// Seed of the runner's RNG.
    pub seed: u64,
    /// `Some(L)`: the slab stops at `|x|, |y| ≤ L` cm (the Geant4 `box` slab,
    /// [`crate::mc3d::slab::build_finite_shield_slab_geometry`]); `None`: the
    /// laterally infinite slab.
    pub lateral_half_width_cm: Option<f64>,
}

/// The coupled pencil-beam slab run behind [`slab_run_coupled_material`], with
/// the worker count, seed and lateral extent explicit (0.2 mm Si transport
/// detector behind `shield_mm` of `shield_material`).
#[allow(clippy::too_many_arguments)]
pub fn slab_species_run(
    e0_mev: f64,
    shield_mm: f64,
    particle: ParticleType,
    n_histories: usize,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    shield_material: crate::physics::MaterialKind,
    opts: &SlabSpeciesOptions,
) -> Result<SlabRunResult> {
    use crate::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
    use crate::mc3d::detector::{DetectorBank, VolumetricDetector};
    use crate::mc3d::forward_source::PencilBeamSource;
    use crate::mc3d::slab::{
        build_finite_shield_slab_geometry, build_shield_slab_geometry_with_material, SiDetectorMode,
    };
    use crate::mc3d::workflow::WorkflowRunner;
    use crate::mc3d::{mgxs::MultigroupXs, DVec3, TransportMode};
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;

    let (geometry, layout) = match opts.lateral_half_width_cm {
        Some(l) => build_finite_shield_slab_geometry(shield_mm / 10.0, 0.02, l, shield_material),
        None => build_shield_slab_geometry_with_material(
            shield_mm / 10.0,
            0.02,
            5.0,
            SiDetectorMode::Transport,
            shield_material,
        ),
    };
    let xs = MultigroupXs::for_species(mg, particle)?;
    let m = mg
        .material(shield_material.id())
        .or_else(|| mg.material(crate::physics::MaterialKind::Al.id()))
        .ok_or_else(|| anyhow::anyhow!("multigroup library has no shield material"))?;
    let n_groups = m.n_total;

    let mut bank = DetectorBank::new();
    let mut vol = VolumetricDetector::new(1, "si", layout.detector_region, n_groups);
    vol.region_volume = 1.0;
    vol.region_mass = 1.0;
    bank.volumetric_detectors.push(vol);

    let config = TransportConfig {
        mesh_tallies: Vec::new(),
        charging: Default::default(),
        displacement_damage: Default::default(),
        seed: None,
        mode: TransportMode::Forward,
        workflow: WorkflowMode::PureForward,
        n_histories,
        geometry_path: std::path::PathBuf::from("slab_coupled_stub.mcnp"),
        xs_path: std::path::PathBuf::from("data"),
        source_path: std::path::PathBuf::from("data"),
        output_path: std::path::PathBuf::from("slab_coupled_stub.h5"),
        track_output: None,
        forward_source: None,
        source_sampling: crate::io::HistorySamplingMode::Population,
        weight: WeightConfig {
            weight_diagnostics: false,
            ..WeightConfig::default()
        },
    };
    let mut runner =
        WorkflowRunner::new(config, geometry, Box::new(xs), Some(tables.clone()), bank);
    runner.particle_type = particle;
    runner.n_jobs = opts.n_jobs.max(1);
    runner.forward_pencil_beam = Some(PencilBeamSource::new(
        DVec3::new(0.0, 0.0, -1e-4),
        DVec3::new(0.0, 0.0, 1.0),
        e0_mev,
        1.0,
        particle,
    ));
    let mut rng = ChaCha8Rng::seed_from_u64(opts.seed);
    let _ = runner.run(&mut rng);

    let det = runner
        .detectors
        .volumetric_detectors
        .first()
        .ok_or_else(|| anyhow::anyhow!("volumetric detector missing after slab run"))?;
    let nn = n_histories.max(1) as f64;
    Ok(SlabRunResult {
        group_energies_mev: m.group_energies().iter().map(|e| e / 1.0e6).collect(),
        flux_per_src: det.flux.iter().map(|v| v / nn).collect(),
        edep_mev_per_src: det.dose.iter().sum::<f64>() / nn,
    })
}

/// Species labels of the coupled blocks, spelled as Geant4 names the particles
/// in the `SPECTRUM_OUT` CSV, with each block's `[lo, hi)` coupled-group range.
pub fn species_blocks(m: &srtc_data::MultigroupMatrices) -> [(&'static str, usize, usize); 8] {
    [
        ("e-", m.electron_base(), m.photon_base()),
        ("gamma", m.photon_base(), m.hadron_base()),
        ("proton", m.hadron_base(), m.neutron_base()),
        ("neutron", m.neutron_base(), m.neutron_end()),
        ("alpha", m.alpha_base(), m.he3_base()),
        ("He3", m.he3_base(), m.he3_end()),
        ("deuteron", m.deuteron_base(), m.triton_base()),
        ("triton", m.triton_base(), m.triton_end()),
    ]
}

fn split_species(
    run: &SlabRunResult,
    m: &srtc_data::MultigroupMatrices,
) -> Vec<(&'static str, Vec<(f64, f64)>)> {
    let mut out = Vec::new();
    for (label, lo, hi) in species_blocks(m) {
        let mut spec = Vec::new();
        for g in lo..hi.min(run.group_energies_mev.len()) {
            if run.group_energies_mev[g] > 0.0 {
                spec.push((run.group_energies_mev[g], run.flux_per_src[g]));
            }
        }
        out.push((label, spec));
    }
    out
}

/// Per-species Si track-length spectra of [`slab_species_run`] (labels as
/// [`species_blocks`]), plus the Si energy deposit [MeV/src].
#[allow(clippy::too_many_arguments)]
pub fn slab_species_spectra(
    e0_mev: f64,
    shield_mm: f64,
    particle: ParticleType,
    n_histories: usize,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    shield_material: crate::physics::MaterialKind,
    opts: &SlabSpeciesOptions,
) -> Result<(Vec<(&'static str, Vec<(f64, f64)>)>, f64)> {
    let run = slab_species_run(
        e0_mev,
        shield_mm,
        particle,
        n_histories,
        mg,
        tables,
        shield_material,
        opts,
    )?;
    let m = mg
        .material(shield_material.id())
        .or_else(|| mg.material(crate::physics::MaterialKind::Al.id()))
        .ok_or_else(|| anyhow::anyhow!("multigroup library has no shield material"))?;
    Ok((split_species(&run, m), run.edep_mev_per_src))
}

/// Per-species slab spectra for the mono pencil case — `(species label,
/// [(e_mid_MeV, tracklen_cm_per_src)])` for every coupled block, plus Si edep.
/// The species labels match the Geant4 `SPECTRUM_OUT` CSV (`e-`, `gamma`,
/// `proton`, `neutron`, `alpha`, `He3`, `deuteron`, `triton`) so the two files
/// compare row-for-row; a light-ion block a schema-1/2 library lacks comes back
/// empty.
pub fn slab_spectrum_all_species(
    e0_mev: f64,
    shield_mm: f64,
    particle: ParticleType,
    n_histories: usize,
    mg: &MultigroupData,
    tables: &PhysicsTables,
) -> Result<(Vec<(&'static str, Vec<(f64, f64)>)>, f64)> {
    slab_spectrum_all_species_material(
        e0_mev,
        shield_mm,
        particle,
        n_histories,
        mg,
        tables,
        crate::physics::MaterialKind::Al,
    )
}

/// [`slab_spectrum_all_species`] with a selectable shield material.
pub fn slab_spectrum_all_species_material(
    e0_mev: f64,
    shield_mm: f64,
    particle: ParticleType,
    n_histories: usize,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    shield_material: crate::physics::MaterialKind,
) -> Result<(Vec<(&'static str, Vec<(f64, f64)>)>, f64)> {
    // Coupled runner so the secondary blocks (γ from e⁻, n from p) fill.
    let run = slab_run_coupled_material(
        e0_mev,
        shield_mm,
        particle,
        n_histories,
        mg,
        tables,
        shield_material,
    )?;
    let m = mg
        .material(shield_material.id())
        .or_else(|| mg.material(crate::physics::MaterialKind::Al.id()))
        .ok_or_else(|| anyhow::anyhow!("multigroup library has no shield material"))?;
    Ok((split_species(&run, m), run.edep_mev_per_src))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[ignore = "diagnostic: prints, asserts nothing; spectrum dump; run explicitly"]
    fn dump_electron_sphere_spectra() {
        if !crate::processed_libraries_present() {
            return;
        }
        let dd = Path::new("data/processed/jendl-5");
        let mg = MultigroupData::load(dd).expect("mg");
        let tables = PhysicsTables::load(dd).expect("tables");
        let outdir =
            std::env::var("SRTC_SPEC_OUT").unwrap_or_else(|_| "/tmp/srtc_spec".to_string());
        std::fs::create_dir_all(&outdir).ok();
        let chms = crate::mc3d::track::electron_chms_enabled();
        // Species + mono source energy via env (default electron 2 MeV).
        let (particle, sp, e0) = match std::env::var("SRTC_SPEC_PARTICLE").as_deref() {
            Ok("gamma") | Ok("photon") => (ParticleType::Photon, "g2", 2.0),
            Ok("proton") => (ParticleType::Proton, "p30", 30.0),
            _ => (ParticleType::Electron, "e2", 2.0),
        };
        for mm in [1.0_f64, 2.0, 3.0] {
            let det_mm = (mm / 10.0).max(0.1);
            let si_r_cm = det_mm / 10.0;
            let tag = if chms && particle == ParticleType::Electron {
                "chms"
            } else {
                "opsplit"
            };
            let out = format!("{}/srtc_spec_{}_{}mm_{}.csv", outdir, sp, mm as u32, tag);
            dump_sphere_spectrum(
                e0,
                mm,
                particle,
                si_r_cm,
                800_000,
                &mg,
                &tables,
                dd,
                Path::new(&out),
            )
            .expect("dump");
            eprintln!("wrote {out}");
        }
    }

    /// Resolve the 2.3× adjoint over-prediction: SRTC sphere FORWARD vs ADJOINT
    /// dose for the same mono source (reciprocity must hold internally). adj/fwd ≈ 1
    /// ⇒ the 2.3× vs Geant4 is a comparison-convention artifact; adj/fwd ≈ 2.3 ⇒ a
    /// real adjoint over-normalization.
    #[test]
    #[ignore = "diagnostic: prints, asserts nothing; sphere forward-vs-adjoint self-consistency; run explicitly"]
    fn sphere_forward_vs_adjoint() {
        use crate::mc3d::spherical_forward_run::solid_si_sphere_forward_mm;
        use crate::mc3d::spherical_run::spherical_adjoint_dose_mm;
        if !crate::processed_libraries_present() {
            return;
        }
        let dd = Path::new("data/processed/jendl-5");
        let mg = MultigroupData::load(dd).expect("mg");
        let tables = PhysicsTables::load(dd).expect("tables");
        let mono = [SpectrumPoint {
            energy_mev: 2.0,
            value: 1.0,
        }];
        let chms = crate::mc3d::track::electron_chms_enabled();
        eprintln!("\nSRTC sphere forward vs adjoint (mono 2 MeV e-, CH-MS={chms})");
        eprintln!("  mm   forward_rad     adjoint_rad     adj/fwd");
        for mm in [0.5_f64, 1.0, 2.0] {
            let det_mm = (mm / 10.0).max(0.1);
            let si_r_cm = det_mm / 10.0;
            let fwd = solid_si_sphere_forward_mm(
                mm,
                si_r_cm,
                &mono,
                ParticleType::Electron,
                &mg,
                &tables,
                dd,
                200_000,
                1,
                true,
                None,
                HistorySamplingMode::Population,
            )
            .expect("fwd")
            .dose_rad_day;
            // adjoint detector thickness ≈ the Si sphere diameter for a matched areal.
            let adj = spherical_adjoint_dose_mm(
                mm,
                &mono,
                ParticleType::Electron,
                &mg,
                &tables,
                dd,
                2.0 * si_r_cm,
                200_000,
                2,
            )
            .expect("adj")
            .dose_rad_day;
            eprintln!(
                "  {:.1}  {:.4e}   {:.4e}   {:.2}",
                mm,
                fwd,
                adj,
                adj / fwd.max(1e-30)
            );
        }
    }

    #[test]
    #[ignore = "diagnostic: prints, asserts nothing; slab exit-spectrum dump; run explicitly"]
    fn dump_slab_spectra() {
        if !crate::processed_libraries_present() {
            return;
        }
        let dd = Path::new("data/processed/jendl-5");
        let mg = MultigroupData::load(dd).expect("mg");
        let tables = PhysicsTables::load(dd).expect("tables");
        let outdir =
            std::env::var("SRTC_SPEC_OUT").unwrap_or_else(|_| "/tmp/srtc_spec".to_string());
        std::fs::create_dir_all(&outdir).ok();
        let chms = crate::mc3d::track::electron_chms_enabled();
        let (particle, sp, e0) = match std::env::var("SRTC_SPEC_PARTICLE").as_deref() {
            Ok("gamma") | Ok("photon") => (ParticleType::Photon, "g2", 2.0),
            Ok("proton") => (ParticleType::Proton, "p30", 30.0),
            _ => (ParticleType::Electron, "e2", 2.0),
        };
        for mm in [1.0_f64, 2.0, 3.0] {
            let tag = if chms && particle == ParticleType::Electron {
                "chms"
            } else {
                "opsplit"
            };
            let out = format!("{}/srtc_slab_{}_{}mm_{}.csv", outdir, sp, mm as u32, tag);
            dump_slab_spectrum(e0, mm, particle, 400_000, &mg, &tables, Path::new(&out))
                .expect("slab");
            eprintln!("wrote {out}");
        }
    }
}
