//! 3D transported proton spectrum for the OLTARIS Al-shield comparison.
//!
//! `compare-oltaris` (1D forward MC) already emits SRTC's transported proton
//! spectrum and the OLTARIS reference spectrum at each Al depth. This module adds
//! the **3D forward** counterpart: it drives the same incident AP9 fluence through
//! a solid Si sphere behind an Al shell and returns the track-length proton flux at
//! the detector, so 1D / 3D / OLTARIS transported spectra can be overlaid.
//!
//! The 3D path is only built with `--features geometry_3d`; without it the public
//! entry point returns a clear error.

#[cfg(feature = "geometry_3d")]
mod inner {
    use anyhow::Result;
    use std::path::Path;

    use crate::adjoint::MultigroupData;
    use crate::io::{HistorySamplingMode, SpectrumPoint};
    use crate::mc3d::mgxs::MultigroupXs;
    use crate::mc3d::spherical_forward_run::solid_si_sphere_forward_mm;
    use crate::mc3d::ParticleType;
    use crate::physics::PhysicsTables;

    /// Transported proton flux spectrum at the Si detector sphere behind an Al shell
    /// of `shield_mm`, driven by the `incident` proton fluence.
    ///
    /// Returns `(energy_mev, flux)` pairs over the proton (hadron) multigroup block,
    /// where `flux` is the per-history track-length flux estimate in the detector.
    /// `mg` / `tables` are loaded from the same processed-library directory used by
    /// the 1D run so the physics libraries match.
    pub fn proton_transported_spectrum_3d(
        shield_mm: f64,
        si_radius_cm: f64,
        incident: &[SpectrumPoint],
        mg_data_dir: &Path,
        data_dir: &Path,
        n_histories: usize,
        seed: u64,
    ) -> Result<Vec<(f64, f64)>> {
        let mg = MultigroupData::load(mg_data_dir)?;
        let tables = PhysicsTables::load(data_dir)?;
        let res = solid_si_sphere_forward_mm(
            shield_mm,
            si_radius_cm,
            incident,
            ParticleType::Proton,
            &mg,
            &tables,
            data_dir,
            n_histories,
            seed,
            false,
            None,
            HistorySamplingMode::FixedPerBin,
        )?;

        // Restrict to the proton primary block so the curve is a proton spectrum
        // rather than the full coupled e/γ/hadron flux vector.
        let xs = MultigroupXs::for_species(&mg, ParticleType::Proton)?;
        let (lo, hi) = xs.primary_group_range();
        let energies = &res.group_energies_mev;
        let flux = &res.flux_by_group;
        let hi = hi.min(energies.len()).min(flux.len());

        // The track-length estimator returns **per-group** integrated flux; divide
        // by each group's energy width to get a differential flux dΦ/dE per MeV so
        // it matches OLTARIS. Group edges are the geometric means of adjacent group
        // energies (a log grid), which is exact for a multigroup mesh.
        let e: Vec<f64> = (lo..hi).map(|g| energies[g]).collect();
        let f: Vec<f64> = (lo..hi).map(|g| flux[g]).collect();
        let n = e.len();
        Ok((0..n)
            .filter(|&i| e[i] > 0.0)
            .map(|i| {
                let lo_edge = if i == 0 {
                    e[0]
                } else {
                    (e[i] * e[i - 1]).sqrt()
                };
                let hi_edge = if i + 1 == n {
                    e[n - 1]
                } else {
                    (e[i] * e[i + 1]).sqrt()
                };
                let width = (hi_edge - lo_edge).abs();
                let dphi = if width > 0.0 { f[i] / width } else { 0.0 };
                (e[i], dphi)
            })
            .collect())
    }
}

#[cfg(feature = "geometry_3d")]
pub use inner::proton_transported_spectrum_3d;

#[cfg(not(feature = "geometry_3d"))]
pub fn proton_transported_spectrum_3d(
    _shield_mm: f64,
    _si_radius_cm: f64,
    _incident: &[crate::io::SpectrumPoint],
    _mg_data_dir: &std::path::Path,
    _data_dir: &std::path::Path,
    _n_histories: usize,
    _seed: u64,
) -> anyhow::Result<Vec<(f64, f64)>> {
    anyhow::bail!(
        "--emit-3d requires the `geometry_3d` feature; rebuild with \
         `cargo build --release --features geometry_3d`"
    )
}
