//! Loader and group-source/response helpers for the coupled multigroup
//! forward+adjoint subsystem.
//!
//! Wraps [`MultigroupMatrices`] read from `multigroup_coupled.h5` and provides
//! the per-group external source (from an IRENE differential fluence) and the
//! per-group dose-response detector used by the S_N solver.

use anyhow::{bail, Context, Result};
use std::path::Path;
use std::sync::Arc;

use srtc_data::multigroup::groups::GroupStructure;
use srtc_data::{read_multigroup_coupled, read_multigroup_coupled_only, MultigroupMatrices};

use crate::io::SpectrumPoint;
use crate::physics::ParticleKind;

/// Loaded coupled multigroup data for one or more materials.
///
/// Matrices are held behind `Arc` so that engines built on top (`MultigroupXs`
/// per species, per-worker clones, sweeps) share one copy — each
/// `MultigroupMatrices` is ~tens of MB at production group counts, and the
/// former by-value clones doubled (or ×4-per-species-pass'd) resident memory.
#[derive(Debug, Clone)]
pub struct MultigroupData {
    pub materials: Vec<Arc<MultigroupMatrices>>,
}

impl MultigroupData {
    /// Load from a `multigroup_coupled.h5` file (or a directory containing it).
    pub fn load(path: &Path) -> Result<Self> {
        crate::library_cache::cached("multigroup", path, || Self::load_uncached(path))
    }

    fn load_uncached(path: &Path) -> Result<Self> {
        let file = if path.is_dir() {
            path.join("multigroup_coupled.h5")
        } else {
            path.to_path_buf()
        };
        let materials = read_multigroup_coupled(&file)
            .with_context(|| format!("reading {}", file.display()))?;
        if materials.is_empty() {
            bail!(
                "no coupled multigroup matrices in {} (run `srtc data build-multigroup`)",
                file.display()
            );
        }
        Ok(Self {
            materials: materials.into_iter().map(Arc::new).collect(),
        })
    }

    /// As [`load`](Self::load), but only the materials in `ids`; any the file
    /// does not hold are absent from the result, and the caller decides whether
    /// that matters. A run looks up the materials of its geometry and a
    /// reference material or two, and decoding all 79 of the standard library
    /// instead cost 20 s and 7 GB before the first history.
    ///
    /// The materials come back in the file's own order (names sorted as text),
    /// whichever way they were read, so the engine's reference material does
    /// not depend on the cache.
    pub fn load_only(path: &Path, ids: &[u16]) -> Result<Self> {
        let file = if path.is_dir() {
            path.join("multigroup_coupled.h5")
        } else {
            path.to_path_buf()
        };
        let mut ids = ids.to_vec();
        ids.sort_by_key(|id| id.to_string());
        ids.dedup();
        let context = || format!("reading {}", file.display());
        let mut materials: Vec<Arc<MultigroupMatrices>> = if crate::library_cache::enabled() {
            let mut out = Vec::new();
            for &id in &ids {
                let one = crate::library_cache::cached_part(
                    "multigroup material",
                    u64::from(id),
                    &file,
                    || {
                        Ok(read_multigroup_coupled_only(&file, &[id])?
                            .into_iter()
                            .next()
                            .map(Arc::new))
                    },
                )
                .with_context(context)?;
                out.extend(one);
            }
            out
        } else {
            read_multigroup_coupled_only(&file, &ids)
                .with_context(context)?
                .into_iter()
                .map(Arc::new)
                .collect()
        };
        materials.sort_by_key(|m| m.material_id.to_string());
        if materials.is_empty() {
            bail!(
                "none of the materials {ids:?} are in {} (run `srtc data build-multigroup`)",
                file.display()
            );
        }
        Ok(Self { materials })
    }

    /// Ids of every material this library holds, ascending.
    pub fn material_ids(&self) -> Vec<u16> {
        let mut ids: Vec<u16> = self.materials.iter().map(|m| m.material_id).collect();
        ids.sort_unstable();
        ids
    }

    ///
    /// A density variant (`MaterialKind::at_density`) reads its material's.
    pub fn material(&self, id: u16) -> Option<&MultigroupMatrices> {
        let id = crate::physics::MaterialKind::from_id(id).map_or(id, |m| m.library().id());
        self.materials
            .iter()
            .find(|m| m.material_id == id)
            .map(|a| a.as_ref())
    }

    /// Electron group structure of the given material.
    pub fn electron_structure(m: &MultigroupMatrices) -> GroupStructure {
        GroupStructure {
            bounds_ev: m.group_bounds_e.clone(),
        }
    }

    /// Photon group structure of the given material.
    pub fn photon_structure(m: &MultigroupMatrices) -> GroupStructure {
        GroupStructure {
            bounds_ev: m.group_bounds_g.clone(),
        }
    }

    /// Hadron (proton) group structure of the given material.
    pub fn hadron_structure(m: &MultigroupMatrices) -> GroupStructure {
        GroupStructure {
            bounds_ev: m.group_bounds_hadron.clone(),
        }
    }

    /// Neutron group structure of the given material (empty for legacy libraries).
    pub fn neutron_structure(m: &MultigroupMatrices) -> GroupStructure {
        GroupStructure {
            bounds_ev: m.group_bounds_neutron.clone(),
        }
    }

    /// Alpha (⁴He) group structure, total kinetic energy (empty for schema-1
    /// libraries).
    pub fn alpha_structure(m: &MultigroupMatrices) -> GroupStructure {
        GroupStructure {
            bounds_ev: m.group_bounds_alpha.clone(),
        }
    }

    /// ³He group structure, total kinetic energy (empty for schema-1 libraries).
    pub fn he3_structure(m: &MultigroupMatrices) -> GroupStructure {
        GroupStructure {
            bounds_ev: m.group_bounds_he3.clone(),
        }
    }

    /// Deuteron group structure, total kinetic energy (empty for schema-1/2
    /// libraries).
    pub fn deuteron_structure(m: &MultigroupMatrices) -> GroupStructure {
        GroupStructure {
            bounds_ev: m.group_bounds_deuteron.clone(),
        }
    }

    /// Triton group structure, total kinetic energy (empty for schema-1/2
    /// libraries).
    pub fn triton_structure(m: &MultigroupMatrices) -> GroupStructure {
        GroupStructure {
            bounds_ev: m.group_bounds_triton.clone(),
        }
    }

    /// The block a source species is placed in: its group structure, first
    /// coupled index and group count. Every light ion (α, ³He, d, t) goes to
    /// its own block; on a library without it, and for any z > 2 ion, this is
    /// an ERROR (never the proton block).
    pub fn species_block(
        m: &MultigroupMatrices,
        particle: ParticleKind,
    ) -> Result<(GroupStructure, usize, usize)> {
        let (lo, hi) = crate::mc3d::coupled::require_species_range(m, particle)?;
        // Decide by species, not by index: empty blocks share base indices.
        let gs = match particle {
            ParticleKind::Electron => Self::electron_structure(m),
            ParticleKind::Photon => Self::photon_structure(m),
            ParticleKind::Neutron if m.n_n() > 0 => Self::neutron_structure(m),
            ParticleKind::Alpha => Self::alpha_structure(m),
            ParticleKind::He3 => Self::he3_structure(m),
            ParticleKind::Deuteron => Self::deuteron_structure(m),
            ParticleKind::Triton => Self::triton_structure(m),
            _ => Self::hadron_structure(m),
        };
        Ok((gs, lo, hi - lo))
    }

    /// Combined-space external source vector (length `n_total`) built from an
    /// IRENE differential fluence (per cm^2 per MeV) for a given particle.
    ///
    /// The fluence is integrated over each group's energy width and placed in
    /// the particle's own block (see [`Self::species_block`]); other blocks are
    /// left at zero.
    ///
    /// Panics for a light-ion source on a library without its block (and for
    /// any z > 2 ion): run entry points refuse that first with
    /// [`Self::species_block`]'s error, and reaching it here is a missing
    /// check, not a reason to transport an ion as a proton.
    pub fn group_source(
        m: &MultigroupMatrices,
        fluence: &[SpectrumPoint],
        particle: ParticleKind,
    ) -> Vec<f64> {
        let mut s = vec![0.0; m.n_total];
        let (gs, base, n) = Self::species_block(m, particle).unwrap_or_else(|e| panic!("{e:#}"));
        for g in 0..n {
            s[base + g] = integrate_fluence_over_group(&gs, g, fluence);
        }
        // Loud floor accounting: report source fluence outside the transportable
        // group range (plasma spectra reach eV–keV; the blocks floor at ~1 keV).
        if let (Some(first), Some(lastp)) = (fluence.first(), fluence.last()) {
            let lo_ev = gs.bounds_ev.last().copied().unwrap_or(0.0);
            let hi_ev = gs.bounds_ev.first().copied().unwrap_or(f64::INFINITY);
            let total: f64 = trapz_fluence(fluence, first.energy_mev, lastp.energy_mev);
            let inside: f64 = trapz_fluence(
                fluence,
                (lo_ev / 1.0e6).max(first.energy_mev),
                (hi_ev / 1.0e6).min(lastp.energy_mev),
            );
            if total > 0.0 && inside < 0.99 * total {
                eprintln!(
                    "warning: {:.1}% of the source fluence lies outside the transportable \
                     {particle:?} group range [{:.3e}, {:.3e}] MeV and is NOT transported \
                     (spectrum spans [{:.3e}, {:.3e}] MeV). Sub-keV plasma populations are \
                     surface/charging physics, outside this transport's scope.",
                    100.0 * (1.0 - inside / total),
                    lo_ev / 1.0e6,
                    hi_ev / 1.0e6,
                    first.energy_mev,
                    lastp.energy_mev,
                );
            }
        }
        s
    }

    /// What to tell the user when more than 1% of a source lies ABOVE the
    /// species' top group, where nothing is transported: the dose is low by at
    /// least what those particles would have given (a cosmic-ray proton spectrum
    /// has a third of its fluence above the 2 GeV top).
    pub fn source_above_mesh(
        m: &MultigroupMatrices,
        fluence: &[SpectrumPoint],
        particle: ParticleKind,
    ) -> Option<String> {
        let (gs, _, _) = Self::species_block(m, particle).ok()?;
        let top = gs.bounds_ev.first()? / 1.0e6;
        let (first, last) = (fluence.first()?.energy_mev, fluence.last()?.energy_mev);
        let total = trapz_fluence(fluence, first, last);
        let above = trapz_fluence(fluence, top.max(first), last);
        (last > top && total > 0.0 && above > 0.01 * total).then(|| {
            let limit = if top >= 1000.0 {
                format!("{:.0} GeV", top / 1000.0)
            } else {
                format!("{top:.0} MeV")
            };
            let instead = if particle == ParticleKind::Proton {
                " The 1D engine carries it."
            } else {
                ""
            };
            format!(
                "{:.0}% of the {particle} environment is above {limit}, the top of the 3D \
                 transport tables, and was not transported: the dose leaves it out.{instead}",
                100.0 * above / total
            )
        })
    }

    /// Combined-space dose-response detector (length `n_total`).
    ///
    /// Energy-deposition (kerma-like) response: the response per unit group
    /// fluence is the group mid-energy in MeV for both electrons (full local
    /// deposition of the kinetic energy) and photons (energy ultimately
    /// transferred to and deposited by secondary electrons). This mirrors the
    /// Monte Carlo detector, whose photon/electron deposits scale with energy
    /// (see `physics::interaction::detector` and the photon `expected_edep`
    /// constants). Hadron groups use the same kerma-like mid-energy weighting.
    pub fn dose_response(m: &MultigroupMatrices) -> Vec<f64> {
        let mut r = vec![0.0; m.n_total];
        let gse = Self::electron_structure(m);
        for g in 0..m.n_e() {
            r[m.electron_base() + g] = gse.midpoint_energy(g) / 1.0e6;
        }
        let gsg = Self::photon_structure(m);
        for g in 0..m.n_g() {
            r[m.photon_base() + g] = gsg.midpoint_energy(g) / 1.0e6;
        }
        let gsh = Self::hadron_structure(m);
        for g in 0..m.n_h() {
            r[m.hadron_base() + g] = gsh.midpoint_energy(g) / 1.0e6;
        }
        // Neutron block (full-energy kerma-like weighting, mirroring the hadron
        // block); empty for legacy libraries with no neutron block.
        let gsn = Self::neutron_structure(m);
        for g in 0..m.n_n() {
            r[m.neutron_base() + g] = gsn.midpoint_energy(g) / 1.0e6;
        }
        // Helium blocks, likewise (empty for schema-1 libraries).
        let gsa = Self::alpha_structure(m);
        for g in 0..m.n_alpha() {
            r[m.alpha_base() + g] = gsa.midpoint_energy(g) / 1.0e6;
        }
        let gsh3 = Self::he3_structure(m);
        for g in 0..m.n_he3() {
            r[m.he3_base() + g] = gsh3.midpoint_energy(g) / 1.0e6;
        }
        // Deuteron / triton blocks (empty before schema 3).
        let gsd = Self::deuteron_structure(m);
        for g in 0..m.n_deuteron() {
            r[m.deuteron_base() + g] = gsd.midpoint_energy(g) / 1.0e6;
        }
        let gst = Self::triton_structure(m);
        for g in 0..m.n_triton() {
            r[m.triton_base() + g] = gst.midpoint_energy(g) / 1.0e6;
        }
        r
    }

    /// Thin-detector dose response (length `n_total`) modeling the **forward Monte
    /// Carlo silicon detector** rather than full-energy kerma.
    ///
    /// The response is the energy deposited per unit areal mass of silicon
    /// [MeV·cm²/g] by one particle of group `g` crossing the detector, i.e. the
    /// same physics the MC slab detector scores (`physics::interaction::detector`):
    ///
    /// * charged leptons / hadrons → `min(S/ρ(E)·ρt, E) / ρt`, the mass stopping
    ///   power **capped at the particle energy** (`ρt` = `detector_areal_g_cm2`). For
    ///   penetrating particles `S/ρ·ρt ≪ E`, so this reduces to the thickness-free
    ///   stopping power; for particles that stop in the detector (e.g. protons near
    ///   the Bragg peak) the deposit saturates at `E` exactly as the MC does
    ///   (`loss = (dedx·areal).min(E)`), which is genuinely thickness-dependent;
    /// * photons → `(μ/ρ)·E_dep`, the mass energy-transfer response (interactions
    ///   per areal mass times the expected local deposit); photons do not "stop", so
    ///   no cap is applied and the response is thickness-free.
    ///
    /// Group energies come from the shield-material group structure (shared
    /// coupled grid), but cross sections are always evaluated in **silicon** so the
    /// adjoint dose matches the MC detector. Unlike [`Self::dose_response`] (which
    /// credits each crossing particle its full energy), this tracks the forward MC.
    pub fn si_detector_response(
        m: &MultigroupMatrices,
        tables: &crate::physics::PhysicsTables,
        detector_areal_g_cm2: f64,
    ) -> Vec<f64> {
        Self::detector_response(
            m,
            tables,
            crate::physics::MaterialKind::Si,
            detector_areal_g_cm2,
        )
    }

    /// Per-group dose response [MeV·cm²/g] of a thin detector slab of any
    /// compendium (or user) material. Charged groups: dE/dx in the detector
    /// material capped at the particle energy (stoppers); photons: μ·⟨edep⟩;
    /// neutrons: the kerma factor. Materials without exact stopping/photon
    /// tables must carry the material (`PhysicsTables::require_material`).
    pub fn detector_response(
        m: &MultigroupMatrices,
        tables: &crate::physics::PhysicsTables,
        material: crate::physics::MaterialKind,
        detector_areal_g_cm2: f64,
    ) -> Vec<f64> {
        let det = material;
        let areal = detector_areal_g_cm2.max(1e-30);
        // Energy deposited per unit areal mass [MeV·cm²/g] by a charged particle.
        //
        // Protons and ions: the energy lost slowing through the slab along the
        // continuous-slowing-down path, E − E_out with E_out = R⁻¹(R(E) − t).
        // It is the whole energy for one that stops and dE/dx·t for one that
        // barely slows; in between — a particle crossing the slab while its
        // stopping power climbs toward the Bragg peak — it exceeds the
        // `min(dE/dx·t, E)` used until 2026-12, which read 0.79 of Geant4 for
        // 3 MeV protons in a 100 µm silicon cell and 0.90–0.97 on the AP9
        // spectrum behind 1–500 µm of aluminium (0.98–1.06 now).
        //
        // Electrons keep `min(dE/dx·t, E)`: they do not cross a slab on a
        // straight path, and the straight-path loss reads 1.10–1.35 of Geant4
        // in the same thin-cell cases against 1.02–1.24 for the cap.
        //
        // A slab that takes under 2% of the particle's energy is the thin
        // limit, dE/dx: there E − E_out is a difference of two table lookups,
        // and for a point detector (areal → 0) it is rounding noise over zero.
        let charged_response = |kind: ParticleKind, e_mev: f64| -> f64 {
            let dedx = tables.stopping_power(kind, det, e_mev).unwrap_or(0.0);
            if kind != ParticleKind::Electron && dedx * areal >= 0.02 * e_mev {
                if let Some(e_out) = tables.energy_after_g_cm2(kind, det, e_mev, areal) {
                    return (e_mev - e_out).max(0.0) / areal;
                }
            }
            (dedx * areal).min(e_mev) / areal
        };
        let mut r = vec![0.0; m.n_total];
        let gse = Self::electron_structure(m);
        for g in 0..m.n_e() {
            let e_mev = gse.midpoint_energy(g) / 1.0e6;
            r[m.electron_base() + g] = charged_response(ParticleKind::Electron, e_mev);
        }
        let gsg = Self::photon_structure(m);
        for g in 0..m.n_g() {
            let e_mev = gsg.midpoint_energy(g) / 1.0e6;
            let mu = tables.photon_total_cm2_g(det, e_mev).unwrap_or(0.0);
            let edep = tables.photon_expected_edep_mev(det, e_mev);
            r[m.photon_base() + g] = mu * edep;
        }
        let gsh = Self::hadron_structure(m);
        for g in 0..m.n_h() {
            let e_mev = gsh.midpoint_energy(g) / 1.0e6;
            r[m.hadron_base() + g] = charged_response(ParticleKind::Proton, e_mev);
        }
        // Neutron: the material's kerma factor, built per nuclide from each
        // reaction's own kinematics (`srtc_data::kerma`). Until 2026-12 this
        // was elastic recoil at the material's MEAN mass number (water A = 6,
        // not H and O) plus the full neutron energy for every non-elastic
        // reaction, capture and (n,n') included. A detector without kerma is
        // refused upstream (`PhysicsTables::require_material`), as one without
        // photon tables is; here it reads 0 like the photon block.
        let gsn = Self::neutron_structure(m);
        for g in 0..m.n_n() {
            let e_mev = gsn.midpoint_energy(g) / 1.0e6;
            r[m.neutron_base() + g] = tables.neutron_kerma(det, e_mev).unwrap_or(0.0);
        }
        // Helium: the same capped-stopping response as protons, on each
        // species' own stopping (`PhysicsTables::stopping_power` reads the
        // ASTAR alpha curve, ³He at equal velocity) — the stopping the 1D
        // dose/LET tallies and the 3D forward track-length tallies use.
        let gsa = Self::alpha_structure(m);
        for g in 0..m.n_alpha() {
            let e_mev = gsa.midpoint_energy(g) / 1.0e6;
            r[m.alpha_base() + g] = charged_response(ParticleKind::Alpha, e_mev);
        }
        let gsh3 = Self::he3_structure(m);
        for g in 0..m.n_he3() {
            let e_mev = gsh3.midpoint_energy(g) / 1.0e6;
            r[m.he3_base() + g] = charged_response(ParticleKind::He3, e_mev);
        }
        // Deuteron / triton: the proton curve at equal E/A (the same rule the
        // 1D stack and the 3D CSD step use).
        let gsd = Self::deuteron_structure(m);
        for g in 0..m.n_deuteron() {
            let e_mev = gsd.midpoint_energy(g) / 1.0e6;
            r[m.deuteron_base() + g] = charged_response(ParticleKind::Deuteron, e_mev);
        }
        let gst = Self::triton_structure(m);
        for g in 0..m.n_triton() {
            let e_mev = gst.midpoint_energy(g) / 1.0e6;
            r[m.triton_base() + g] = charged_response(ParticleKind::Triton, e_mev);
        }
        r
    }

    /// Local nuclear kerma [MeV·cm²/g] of the DETECTOR material's light-ion
    /// reactions, per coupled group (length `n_total`): `σ_in(g)·E_local(g)`,
    /// σ_in the material's nuclear removal (σ_t minus the forward CSDA
    /// element; the light-ion blocks carry no other channel) and `E_local` its
    /// `nuclear_local_mev` — the z ≥ 3 slow-remnant energy the forward tracker
    /// deposits at a reaction site. Adding it to a light-ion detector response
    /// is the adjoint transpose of that local deposit. Zero outside the
    /// light-ion blocks and for a library before schema 3.
    pub fn nuclear_local_kerma(det_m: &MultigroupMatrices) -> Vec<f64> {
        let mut k = vec![0.0; det_m.n_total];
        if det_m.nuclear_local_mev.len() != det_m.n_total {
            return k;
        }
        for (g, slot) in k
            .iter_mut()
            .enumerate()
            .take(det_m.triton_end())
            .skip(det_m.alpha_base())
        {
            let e_loc = det_m.nuclear_local_mev[g];
            if e_loc <= 0.0 {
                continue;
            }
            let (lo, hi) = crate::mc3d::coupled::block_range(det_m, g);
            let csda = if g + 1 < hi && g >= lo {
                det_m.forward(0, g, g + 1)
            } else {
                0.0
            };
            let sigma_in = (det_m.sigma_total[g] - csda).max(0.0);
            *slot = sigma_in * e_loc;
        }
        k
    }

    /// [`Self::detector_response`] plus the detector material's light-ion
    /// local nuclear kerma ([`Self::nuclear_local_kerma`]) when the library
    /// carries that material — the response a light-ion adjoint run must fold
    /// to transpose the forward tracker's local deposit of slow remnants.
    /// Without the material in the library the kerma term is omitted (it is
    /// ~1–2% of a 100 MeV/n ion's track dose) and a warning says so.
    pub fn detector_response_in(
        mg: &MultigroupData,
        m: &MultigroupMatrices,
        tables: &crate::physics::PhysicsTables,
        material: crate::physics::MaterialKind,
        detector_areal_g_cm2: f64,
    ) -> Vec<f64> {
        let mut r = Self::detector_response(m, tables, material, detector_areal_g_cm2);
        match mg.material(material.id()) {
            Some(det_m) if det_m.n_total == r.len() => {
                for (ri, ki) in r.iter_mut().zip(Self::nuclear_local_kerma(det_m)) {
                    *ri += ki;
                }
            }
            _ => {
                static WARNED: std::sync::Once = std::sync::Once::new();
                WARNED.call_once(|| {
                    eprintln!(
                        "srtc: detector material {material:?} is not in the multigroup library \
                         — the light-ion local nuclear kerma (slow remnants) is left out of its \
                         adjoint response"
                    );
                });
            }
        }
        r
    }
}

/// Integrate a differential fluence `phi(E)` [per cm^2 per MeV] over group `g`.
fn integrate_fluence_over_group(gs: &GroupStructure, g: usize, fluence: &[SpectrumPoint]) -> f64 {
    if fluence.is_empty() {
        return 0.0;
    }
    // Integrate in lethargy: dE = E du. fluence interpolated log-log in MeV.
    let nodes = gs.within_group_nodes(g, 24);
    let mut acc = 0.0;
    for (e_ev, du) in nodes {
        let e_mev = e_ev / 1.0e6;
        let phi = interp_loglin_mev(fluence, e_mev);
        acc += phi * e_mev * du; // phi(E) dE
    }
    acc.max(0.0)
}

/// Trapezoid ∫φ dE over the tabulated points restricted to `[lo, hi]` MeV.
fn trapz_fluence(points: &[SpectrumPoint], lo: f64, hi: f64) -> f64 {
    if hi <= lo {
        return 0.0;
    }
    let mut acc = 0.0;
    for w in points.windows(2) {
        let (e0, e1) = (w[0].energy_mev, w[1].energy_mev);
        let a = e0.max(lo);
        let b = e1.min(hi);
        if b <= a {
            continue;
        }
        let f = |e: f64| interp_loglin_mev(points, e);
        acc += 0.5 * (f(a) + f(b)) * (b - a);
    }
    acc
}

fn interp_loglin_mev(points: &[SpectrumPoint], e_mev: f64) -> f64 {
    if points.is_empty() {
        return 0.0;
    }
    // ZERO outside the tabulated support — a measured spectrum defines its own
    // range. The old clamp-to-endpoint silently manufactured flat phantom
    // tails across the whole group structure: a 2-point "mono" line became a
    // flat spectrum over the entire block (the 2026-07-17 probe bug), an AP9
    // file starting at 0.1 MeV grew a constant 3.9e8 plateau down to 1 keV,
    // and a plasma Maxwellian ending at ~0.2 MeV would grow a dose-dominating
    // tail up to 2 GeV. Spectra must cover the energy range they mean.
    if e_mev < points[0].energy_mev {
        return 0.0;
    }
    let last = points.len() - 1;
    if e_mev > points[last].energy_mev {
        return 0.0;
    }
    if e_mev >= points[last].energy_mev {
        return points[last].value;
    }
    for w in points.windows(2) {
        let (x0, y0) = (w[0].energy_mev, w[0].value);
        let (x1, y1) = (w[1].energy_mev, w[1].value);
        if x0 <= e_mev && e_mev <= x1 {
            if x0 <= 0.0 || x1 <= 0.0 {
                let t = (e_mev - x0) / (x1 - x0);
                return y0 + t * (y1 - y0);
            }
            let t = (e_mev.ln() - x0.ln()) / (x1.ln() - x0.ln());
            // Log-log wherever both ends are positive. Environment spectra are
            // steep and coarsely tabulated — AE9 falls 3.4x between its 1.5
            // and 2 MeV nodes — and interpolating the VALUE linearly across
            // such an interval manufactures fluence: 6-23% per band on AE9,
            // weighted toward the penetrating top of each interval. Geant4's
            // `sphere_dose` sampler and Shield2Dose both read these tables
            // log-log, so the old rule was a 17-38% forward dose excess
            // against either (ELECTRON_ADJOINT_CHMS_LOG.md M9).
            if y0 > 0.0 && y1 > 0.0 {
                return (y0.ln() + t * (y1.ln() - y0.ln())).exp();
            }
            return y0 + t * (y1 - y0);
        }
    }
    points[last].value
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::SpectrumPoint;
    use crate::physics::ParticleKind;
    use srtc_data::MultigroupMatrices;

    /// A selective load holds exactly the materials asked for that the file
    /// has, in the file's order whatever order they were asked in, and each is
    /// the material a second read gives. Guarded on the built library.
    #[test]
    fn load_only_reads_the_named_materials_in_file_order() {
        use crate::physics::MaterialKind;
        let data = Path::new("data/processed/jendl-5");
        if !data.join("multigroup_coupled.h5").is_file() {
            crate::testsupport::note_skip("multigroup libraries unavailable");
            return;
        }
        let (al, si) = (MaterialKind::Al.id(), MaterialKind::Si.id());
        // 182 sorts before 88 as text, which is the order of the file's groups.
        let a = MultigroupData::load_only(data, &[si, al, 65_000, al]).expect("load");
        let b = MultigroupData::load_only(&data.join("multigroup_coupled.h5"), &[al, si])
            .expect("load by file");
        let ids = |mg: &MultigroupData| -> Vec<u16> {
            mg.materials.iter().map(|m| m.material_id).collect()
        };
        assert_eq!(ids(&a), vec![al, si]);
        assert_eq!(ids(&b), vec![al, si]);
        for (x, y) in a.materials.iter().zip(&b.materials) {
            assert_eq!(x.n_total, y.n_total);
            assert!(!x.t_forward.is_empty() && x.t_forward == y.t_forward);
            assert!(x.t_adjoint == y.t_adjoint && x.sigma_total == y.sigma_total);
        }
        assert!(MultigroupData::load_only(data, &[65_000]).is_err());
    }

    /// Any compendium material must yield a positive charged+photon response
    /// (the material's own tables; never a scaled stand-in) that tracks its
    /// own physics, not silicon's. Guarded on the built data libraries.
    #[test]
    fn detector_response_supports_arbitrary_materials() {
        use crate::physics::{MaterialKind, PhysicsTables};
        use std::str::FromStr;
        let data = Path::new("data/processed/jendl-5");
        if !data.join("multigroup_coupled.h5").is_file() {
            crate::testsupport::note_skip("multigroup libraries unavailable");
            return;
        }
        let mg = MultigroupData::load(data).expect("mg");
        let tables = PhysicsTables::load(data).expect("tables");
        let m = mg.material(MaterialKind::Al.id()).expect("al mg");
        let gaas = MaterialKind::from_str("gallium_arsenide").expect("compendium GaAs");
        let r_si = MultigroupData::detector_response(m, &tables, MaterialKind::Si, 1.0e-3);
        let r_gaas = MultigroupData::detector_response(m, &tables, gaas, 1.0e-3);
        let r_w = MultigroupData::detector_response(m, &tables, MaterialKind::Tungsten, 1.0e-3);
        assert_eq!(r_si.len(), r_gaas.len());
        let e0 = m.electron_base();
        assert!(r_si[e0] > 0.0 && r_gaas[e0] > 0.0 && r_w[e0] > 0.0);
        // Proton stopping at 10 MeV (Geant4's PSTAR): GaAs 25.41, W 18.44 and
        // Si 34.55 MeV cm²/g. Silicon scaled by Z/A would give GaAs 0.888. The
        // group's own midpoint is within 18% of 10 MeV, which moves the ratios
        // by up to 2%.
        let mesh = MultigroupData::hadron_structure(m);
        let off_10 = |g: &usize| (mesh.midpoint_energy(*g) / 1.0e7).ln().abs();
        let p = m.hadron_base()
            + (0..m.n_h())
                .min_by(|a, b| off_10(a).total_cmp(&off_10(b)))
                .expect("proton groups");
        for (r, want) in [(&r_gaas, 25.41 / 34.55), (&r_w, 18.44 / 34.55)] {
            let ratio = r[p] / r_si[p];
            assert!(
                (ratio / want - 1.0).abs() < 0.03,
                "proton response over silicon's {ratio:.4}, stopping {want:.4}"
            );
        }
        // Photon block: Si and W have photon data of their own in every library
        // this test runs on. GaAs depends on which one: the installed standard
        // set (79 materials) has it, the Al/Si/Fe/W library CI builds does not.
        // Either its own data gives a response, or a run that uses it is
        // refused upstream (`PhysicsTables::require_material`); what must never
        // happen is a material without data that is not refused. Until
        // 2026-12-12 this asserted the refusal outright, and so failed on every
        // installed library.
        let g0 = m.photon_base();
        assert!(
            r_si[g0] > 0.0 && r_w[g0] > 0.0,
            "Si/W photon response is zero"
        );
        if tables.require_material(gaas, false).is_ok() {
            assert!(r_gaas[g0] > 0.0, "GaAs has data but no photon response");
        }
    }

    fn toy_matrices() -> MultigroupMatrices {
        MultigroupMatrices {
            n_total: 6,
            group_bounds_e: vec![1e9, 1e8, 1e7, 1e6],
            group_bounds_g: vec![1e6, 1e5, 1e4],
            group_bounds_hadron: vec![1e9, 1e8],
            ..Default::default()
        }
    }

    #[test]
    fn group_source_integrates_on_custom_log_grid() {
        let bounds: Vec<f64> = {
            let gs = srtc_data::GroupStructure::make_log_structure(1.0e6, 1.0e9, 100);
            gs.bounds_ev
        };
        let m = MultigroupMatrices {
            n_total: 102,
            group_bounds_hadron: bounds,
            ..Default::default()
        };
        // Flat phi(E)=1 per cm^2/MeV from 1–1000 MeV should deposit ~999 MeV/cm^2 per group sum.
        let mut fluence = Vec::new();
        for i in 0..50 {
            let e = 10.0_f64.powf(i as f64 / 49.0 * 3.0); // 1 .. 1000 MeV log-spaced
            fluence.push(SpectrumPoint {
                energy_mev: e,
                value: 1.0,
            });
        }
        let src = MultigroupData::group_source(&m, &fluence, ParticleKind::Proton);
        let hadron_sum: f64 = src[0..100].iter().sum();
        assert!(
            (hadron_sum - 999.0).abs() / 999.0 < 0.05,
            "expected ~999, got {hadron_sum}"
        );
    }

    #[test]
    fn a_source_above_the_mesh_is_reported() {
        let gs = srtc_data::GroupStructure::make_log_structure(1.0e6, 2.0e9, 100);
        let m = MultigroupMatrices {
            n_total: 102,
            group_bounds_hadron: gs.bounds_ev,
            group_bounds_e: srtc_data::GroupStructure::make_log_structure(1.0e3, 1.0e8, 50)
                .bounds_ev,
            ..Default::default()
        };
        let flat = |top: f64| {
            [10.0, 1000.0, top].map(|energy_mev| SpectrumPoint {
                energy_mev,
                value: 1.0,
            })
        };
        let says = |top| MultigroupData::source_above_mesh(&m, &flat(top), ParticleKind::Proton);
        assert_eq!(says(1500.0), None);
        let w = says(4000.0).expect("half the flux is above the top group");
        assert!(w.contains("50%") && w.contains("above 2 GeV"), "{w}");
        let w = MultigroupData::source_above_mesh(&m, &flat(1500.0), ParticleKind::Electron);
        assert!(w.unwrap().contains("above 100 MeV"));
    }

    #[test]
    fn monoenergetic_fluence_integrates_in_log_group() {
        use crate::validation::mono_forward_1d_3d_compare::monoenergetic_fluence_in_group;

        let gs = srtc_data::multigroup::groups::GroupStructure::make_log_structure(1e3, 1e8, 200);
        let m = MultigroupMatrices {
            n_total: 200,
            group_bounds_e: gs.bounds_ev.clone(),
            ..Default::default()
        };
        let fluence =
            monoenergetic_fluence_in_group(&m, 10.0, ParticleKind::Electron).expect("fluence");
        let g = gs.group_index(10.0e6).expect("10 MeV in range");
        let integral = integrate_fluence_over_group(&gs, g, &fluence);
        assert!(
            integral > 0.9 && integral < 1.1,
            "group-aligned mono bin should integrate to ~1 #/cm², got {integral}"
        );
    }

    /// Alpha and ³He sources land in their own blocks on a schema-2 layout,
    /// and are refused (not placed in the proton block) on a schema-1 one.
    #[test]
    fn helium_sources_use_helium_blocks_or_are_refused() {
        let fluence = vec![
            SpectrumPoint {
                energy_mev: 400.0,
                value: 1.0,
            },
            SpectrumPoint {
                energy_mev: 600.0,
                value: 1.0,
            },
        ];
        let he = MultigroupMatrices {
            n_total: 8,
            group_bounds_alpha: vec![4e9, 4e8],
            group_bounds_he3: vec![3e9, 3e8],
            ..toy_matrices()
        };
        let a = MultigroupData::group_source(&he, &fluence, ParticleKind::Alpha);
        assert!(
            a[6] > 0.0 && a[..6].iter().all(|&v| v == 0.0) && a[7] == 0.0,
            "{a:?}"
        );
        let h = MultigroupData::group_source(&he, &fluence, ParticleKind::He3);
        assert!(h[7] > 0.0 && h[..7].iter().all(|&v| v == 0.0), "{h:?}");

        let old = toy_matrices();
        let err = MultigroupData::species_block(&old, ParticleKind::Alpha)
            .unwrap_err()
            .to_string();
        assert!(err.contains("no helium block"), "{err}");
        let refused = std::panic::catch_unwind(|| {
            MultigroupData::group_source(&old, &fluence, ParticleKind::He3)
        });
        assert!(
            refused.is_err(),
            "a helium source must never land in the proton block"
        );
    }

    /// z > 2 ions have no block in the 3D stack: refused, never the proton
    /// block (they rode it, as protons, until 2026-11-28).
    #[test]
    fn group_source_refuses_heavy_ions() {
        let m = toy_matrices();
        let err = MultigroupData::species_block(&m, ParticleKind::HeavyIon { z: 26, a: 56 })
            .unwrap_err()
            .to_string();
        assert!(err.contains("no heavy-ion"), "{err}");
        let fluence = vec![
            SpectrumPoint {
                energy_mev: 400.0,
                value: 1.0,
            },
            SpectrumPoint {
                energy_mev: 600.0,
                value: 1.0,
            },
        ];
        let refused = std::panic::catch_unwind(|| {
            MultigroupData::group_source(&m, &fluence, ParticleKind::HeavyIon { z: 26, a: 56 })
        });
        assert!(
            refused.is_err(),
            "an iron source must never land in the proton block"
        );
    }

    /// Deuteron and triton sources land in their own blocks on a schema-3
    /// layout, and are refused on a schema-2 one.
    #[test]
    fn deuteron_triton_sources_use_their_blocks_or_are_refused() {
        let fluence = vec![
            SpectrumPoint {
                energy_mev: 400.0,
                value: 1.0,
            },
            SpectrumPoint {
                energy_mev: 600.0,
                value: 1.0,
            },
        ];
        let s3 = MultigroupMatrices {
            n_total: 10,
            group_bounds_alpha: vec![4e9, 4e8],
            group_bounds_he3: vec![3e9, 3e8],
            group_bounds_deuteron: vec![2e9, 2e8],
            group_bounds_triton: vec![3e9, 3e8],
            ..toy_matrices()
        };
        let d = MultigroupData::group_source(&s3, &fluence, ParticleKind::Deuteron);
        assert!(
            d[8] > 0.0 && d.iter().filter(|&&v| v > 0.0).count() == 1,
            "{d:?}"
        );
        let t = MultigroupData::group_source(&s3, &fluence, ParticleKind::Triton);
        assert!(
            t[9] > 0.0 && t.iter().filter(|&&v| v > 0.0).count() == 1,
            "{t:?}"
        );
        let s2 = MultigroupMatrices {
            n_total: 8,
            group_bounds_deuteron: Vec::new(),
            group_bounds_triton: Vec::new(),
            ..s3.clone()
        };
        let err = MultigroupData::species_block(&s2, ParticleKind::Deuteron)
            .unwrap_err()
            .to_string();
        assert!(err.contains("schema 3"), "{err}");
    }
}
