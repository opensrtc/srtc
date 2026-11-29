//! Single-history event trace for physics debugging.
//!
//! When enabled, the transport loop records every event of one primary history —
//! each continuous slowing-down step (with its dE/dx and energy losses) and every
//! discrete reaction (with its macroscopic cross section and products). This lets a
//! single proton/neutron/electron/photon be inspected end-to-end and checked against
//! analytic expectations:
//!
//!  * **Continuous physics** — the report integrates NIST stopping power to a CSDA
//!    range and compares it to the summed step path, and lists per-step dE/dx so it
//!    can be checked against PSTAR/ESTAR by hand.
//!  * **Discrete physics** — every reaction logs the total macroscopic Σ [cm²/g] at
//!    the interaction energy and the sampled products, so branching and secondary
//!    energies can be checked against the cross-section libraries.
//!
//! The trace runs through the *production* transport path (`transport_history`), so
//! what it reports is exactly what the simulation does.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::{Context, Result};

use crate::physics::{MaterialKind, ParticleKind, PhysicsTables};

/// One recorded transport event.
#[derive(Clone, Debug)]
pub enum TraceEvent {
    /// A particle is pulled off the stack and begins its sub-track.
    TrackBegin {
        kind: ParticleKind,
        energy_mev: f64,
        weight: f64,
    },
    /// The physics data tables in use for this sub-track's (particle, material) —
    /// emitted once when the track begins so the per-step numbers have provenance.
    DataSources {
        kind: ParticleKind,
        material: MaterialKind,
        stopping_source: Option<String>,
        reaction_source: String,
    },
    /// One continuous slowing-down step of a charged particle. `sigma_reaction`
    /// is the total macroscopic discrete-reaction Σ competing with the step at
    /// this energy (hadronic for charged, attenuation for photon).
    Step {
        step: usize,
        kind: ParticleKind,
        material: MaterialKind,
        path_g_cm2: f64, // cumulative path length along this sub-track
        e_in: f64,
        e_out: f64,
        step_g_cm2: f64,
        dedx_mev_cm2_g: f64,
        sigma_reaction_mass_cm2_g: f64,
        collision_loss: f64,
        radiative_loss: f64,
    },
    /// A discrete reaction fired (hadronic reaction or photon interaction).
    /// `channel_sigmas` lists the competing partial cross sections at the
    /// interaction energy (e.g. photoelectric / Compton / pair for photons).
    Reaction {
        kind: ParticleKind,
        material: MaterialKind,
        e_mev: f64,
        interaction: String,
        source: String,
        sigma_mass_cm2_g: f64,
        channel_sigmas: Vec<(String, f64)>,
        products: Vec<(ParticleKind, f64, f64)>, // kind, energy_mev, weight
    },
    /// A secondary produced along a continuous step (δ-ray, bremsstrahlung photon).
    Secondary {
        origin: String,
        kind: ParticleKind,
        e_mev: f64,
        weight: f64,
    },
    /// A sub-track ends.
    TrackEnd {
        kind: ParticleKind,
        reason: String,
        e_mev: f64,
        path_g_cm2: f64,
    },
}

/// Accumulates the events of a single traced history.
pub struct EventTrace {
    pub primary: ParticleKind,
    pub energy0_mev: f64,
    pub material: MaterialKind,
    pub thickness_g_cm2: f64,
    pub seed: u64,
    pub events: Vec<TraceEvent>,
    /// Hard cap so a pathological history can't grow without bound.
    pub max_events: usize,
}

impl EventTrace {
    pub fn new(
        primary: ParticleKind,
        energy0_mev: f64,
        material: MaterialKind,
        thickness_g_cm2: f64,
        seed: u64,
    ) -> Self {
        Self {
            primary,
            energy0_mev,
            material,
            thickness_g_cm2,
            seed,
            events: Vec::new(),
            max_events: 200_000,
        }
    }

    pub fn push(&mut self, event: TraceEvent) {
        if self.events.len() < self.max_events {
            self.events.push(event);
        }
    }

    /// CSDA range [g/cm²] of the primary at `energy0` by numerically integrating
    /// 1/S(E) over energy (Simpson-ish on a log-energy grid), for the analytic
    /// cross-check against the simulated stopping path. Returns `None` for
    /// particles with no continuous stopping (neutron/photon).
    fn csda_range_g_cm2(&self, tables: &PhysicsTables, e0: f64, e_cut: f64) -> Option<f64> {
        if e0 <= e_cut {
            return Some(0.0);
        }
        let n = 400;
        let ln_lo = e_cut.max(1e-4).ln();
        let ln_hi = e0.ln();
        let d = (ln_hi - ln_lo) / n as f64;
        let mut range = 0.0;
        let mut any = false;
        let mut prev: Option<(f64, f64)> = None; // (E, 1/S)
        for i in 0..=n {
            let e = (ln_lo + d * i as f64).exp();
            let s = tables.stopping_power(self.primary, self.material, e)?;
            if s <= 0.0 {
                continue;
            }
            any = true;
            let inv = 1.0 / s;
            if let Some((e_prev, inv_prev)) = prev {
                range += 0.5 * (inv + inv_prev) * (e - e_prev); // trapezoid in E
            }
            prev = Some((e, inv));
        }
        any.then_some(range)
    }

    /// Write a human-readable trace + an analytic-check summary to `path`.
    pub fn write_report(&self, path: &Path, tables: &PhysicsTables, e_cut: f64) -> Result<()> {
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent).ok();
            }
        }
        let file = File::create(path).with_context(|| format!("creating {}", path.display()))?;
        let mut w = BufWriter::new(file);

        writeln!(w, "# SRTC single-history event trace")?;
        writeln!(
            w,
            "# primary={} energy0={:.6} MeV material={} thickness={:.4} g/cm² seed={}",
            self.primary, self.energy0_mev, self.material, self.thickness_g_cm2, self.seed
        )?;
        writeln!(w, "# events={}", self.events.len())?;
        writeln!(w)?;

        // Running tallies for the summary.
        let mut n_steps = 0usize;
        let mut collision_dep = 0.0;
        let mut radiative = 0.0;
        let mut n_reactions = 0usize;
        let mut n_secondaries = 0usize;
        let mut primary_path = 0.0f64;
        let mut primary_final_e = self.energy0_mev;

        for ev in &self.events {
            match ev {
                TraceEvent::TrackBegin {
                    kind,
                    energy_mev,
                    weight,
                } => {
                    writeln!(
                        w,
                        "TRACK  {kind:<8} E={energy_mev:>12.6} MeV  w={weight:.4e}"
                    )?;
                }
                TraceEvent::DataSources {
                    kind,
                    material,
                    stopping_source,
                    reaction_source,
                } => {
                    writeln!(w, "  data ({kind} in {material}):")?;
                    if let Some(s) = stopping_source {
                        writeln!(w, "        stopping dE/dx : {s}")?;
                    }
                    writeln!(w, "        reaction σ     : {reaction_source}")?;
                }
                TraceEvent::Step {
                    step,
                    kind,
                    material,
                    path_g_cm2,
                    e_in,
                    e_out,
                    step_g_cm2,
                    dedx_mev_cm2_g,
                    sigma_reaction_mass_cm2_g,
                    collision_loss,
                    radiative_loss,
                } => {
                    n_steps += 1;
                    collision_dep += collision_loss;
                    radiative += radiative_loss;
                    if *kind == self.primary {
                        primary_path = *path_g_cm2;
                        primary_final_e = *e_out;
                    }
                    writeln!(
                        w,
                        "  step {step:>5} {kind:<8} {material:<6} x={path_g_cm2:>10.5e} g/cm²  \
                         E {e_in:>11.5e}->{e_out:>11.5e}  dx={step_g_cm2:>9.4e}  \
                         dE/dx={dedx_mev_cm2_g:>9.4e}  Σ_reac={sigma_reaction_mass_cm2_g:>9.4e}  \
                         dE(col)={collision_loss:>9.4e}  dE(rad)={radiative_loss:>9.4e}"
                    )?;
                }
                TraceEvent::Reaction {
                    kind,
                    material,
                    e_mev,
                    interaction,
                    source,
                    sigma_mass_cm2_g,
                    channel_sigmas,
                    products,
                } => {
                    n_reactions += 1;
                    writeln!(
                        w,
                        "  REACT {kind:<8} {material:<6} E={e_mev:>11.5e} MeV  {interaction}  \
                         Σ_tot={sigma_mass_cm2_g:>9.4e} cm²/g  [{source}]"
                    )?;
                    for (name, sig) in channel_sigmas {
                        writeln!(w, "        · {name:<14} σ={sig:>9.4e} cm²/g")?;
                    }
                    for (pk, pe, pw) in products {
                        writeln!(w, "        -> {pk:<8} E={pe:>11.5e} MeV  w={pw:.4e}")?;
                    }
                }
                TraceEvent::Secondary {
                    origin,
                    kind,
                    e_mev,
                    weight,
                } => {
                    n_secondaries += 1;
                    writeln!(
                        w,
                        "        + {kind:<8} E={e_mev:>11.5e} MeV  w={weight:.4e}  ({origin})"
                    )?;
                }
                TraceEvent::TrackEnd {
                    kind,
                    reason,
                    e_mev,
                    path_g_cm2,
                } => {
                    writeln!(
                        w,
                        "END    {kind:<8} {reason:<10} E={e_mev:>12.6} MeV  path={path_g_cm2:.5e} g/cm²"
                    )?;
                    writeln!(w)?;
                }
            }
        }

        // ---- analytic cross-checks ----------------------------------------
        writeln!(w, "# ---- summary & analytic checks ----")?;
        writeln!(w, "# continuous steps        : {n_steps}")?;
        writeln!(w, "# collision energy loss   : {collision_dep:.6e} MeV")?;
        writeln!(w, "# radiative energy loss   : {radiative:.6e} MeV")?;
        writeln!(w, "# discrete reactions      : {n_reactions}")?;
        writeln!(w, "# secondaries produced    : {n_secondaries}")?;
        writeln!(
            w,
            "# primary path (simulated): {primary_path:.6e} g/cm²  (final E {primary_final_e:.6e} MeV)"
        )?;
        if let Some(csda) = self.csda_range_g_cm2(tables, self.energy0_mev, e_cut) {
            writeln!(w, "# primary CSDA range (∫dE/S): {csda:.6e} g/cm²")?;
            if primary_path > 0.0 && csda > 0.0 && primary_final_e <= e_cut * 1.001 {
                // Only compare when the primary actually stopped in the slab.
                let ratio = primary_path / csda;
                writeln!(
                    w,
                    "# path / CSDA range        : {ratio:.4}   (→1.0 confirms slowing-down integrates correctly)"
                )?;
            } else {
                writeln!(
                    w,
                    "# (primary did not stop in the slab — thicken the slab to check range vs CSDA)"
                )?;
            }
        }
        // Reference dE/dx at the starting energy for a quick eyeball vs PSTAR/ESTAR.
        if let Some(s0) = tables.stopping_power(self.primary, self.material, self.energy0_mev) {
            writeln!(
                w,
                "# dE/dx({:.3} MeV, {}) = {:.4e} MeV·cm²/g  (compare to NIST PSTAR/ESTAR)",
                self.energy0_mev, self.material, s0
            )?;
        }
        w.flush()?;
        Ok(())
    }
}
