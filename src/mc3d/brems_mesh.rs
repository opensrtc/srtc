//! Bremsstrahlung emission density on a Cartesian mesh, for the two-step
//! photon-carried adjoint dose in an arbitrary geometry.
//!
//! The photon-carried dose behind a shield is `∫ q(x, Ω, k) ψ†(x, Ω, k)` — the
//! bremsstrahlung emission density times the adjoint photon flux. The analog
//! adjoint samples it through a γ†→e† conversion that only scores inside an
//! electron range of the environment, and returns almost none of it
//! (docs/ELECTRON_ADJOINT_CHMS_LOG.md M11–M12). Here it is evaluated in two
//! halves:
//!
//! 1. [`ElectronMomentMesh`] — a forward electron run tallies the electron
//!    flux per voxel, per material, in coarse energy bins and in real spherical
//!    harmonics to `L = 2` of the flight direction.
//! 2. [`BremsEmissionMesh`] — that flux times the e→γ production block, looked
//!    up along every adjoint photon flight segment.
//!
//! The sphere harness (`spherical_run::brems_skin_adjoint_dose`) is the same
//! estimator with the mesh replaced by depth × radial-cosine bins; it is the
//! reference this one is checked against.
//!
//! Two properties to keep in mind when reading results:
//!
//! - The tally is a track-length estimate over the whole voxel and the lookup
//!   integrates over the whole voxel, so the **total emission is conserved
//!   however coarse the mesh** — including voxels that straddle the surface.
//!   What a coarse mesh loses is the variation of the adjoint photon flux
//!   across a voxel.
//! - Bremsstrahlung leaves at the 2BS angle about the electron
//!   ([`crate::mc3d::brems_angle`]; collinear under
//!   `SRTC_BREMS_ANGLE=collinear`), folded into the `L = 2` expansion order by
//!   order. An `L = 2` expansion clamped at zero cannot hold a distribution
//!   narrower than about a hemisphere.

use std::collections::HashMap;

use geometry::DVec3;

/// Real orthonormal spherical harmonics, `L ≤ 2`.
pub const N_SH: usize = 9;

/// Coarse electron energy bins: log-spaced, [`BINS_PER_DECADE`] per decade
/// from [`E_MIN_MEV`].
pub const E_MIN_MEV: f64 = 1.0e-3;
pub const BINS_PER_DECADE: f64 = 8.0;
pub const N_E_BINS: usize = 36; // to 31.6 MeV

#[inline]
pub fn sh(d: DVec3) -> [f64; N_SH] {
    let (x, y, z) = (d.x, d.y, d.z);
    [
        0.282_094_791_773_878_14,
        0.488_602_511_902_919_9 * y,
        0.488_602_511_902_919_9 * z,
        0.488_602_511_902_919_9 * x,
        1.092_548_430_592_079_2 * x * y,
        1.092_548_430_592_079_2 * y * z,
        0.315_391_565_252_520_05 * (3.0 * z * z - 1.0),
        1.092_548_430_592_079_2 * x * z,
        0.546_274_215_296_039_6 * (x * x - y * y),
    ]
}

#[inline]
pub fn energy_bin(e_mev: f64) -> Option<usize> {
    if !(e_mev > E_MIN_MEV) {
        return None;
    }
    let b = ((e_mev / E_MIN_MEV).log10() * BINS_PER_DECADE) as usize;
    (b < N_E_BINS).then_some(b)
}

/// Uniform voxel grid shared by the tally and the lookup.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Grid {
    pub origin: [f64; 3],
    pub spacing: [f64; 3],
    pub bins: [usize; 3],
}

impl Grid {
    pub fn voxel_volume(&self) -> f64 {
        self.spacing[0] * self.spacing[1] * self.spacing[2]
    }

    /// Visit `(voxel index, path length)` along a segment (Amanatides–Woo),
    /// nothing when it misses the box.
    pub fn walk(&self, start: DVec3, dir: DVec3, length: f64, mut visit: impl FnMut(u32, f64)) {
        let lo = self.origin;
        let p = [start.x, start.y, start.z];
        let d = [dir.x, dir.y, dir.z];
        let (mut t_enter, mut t_exit) = (0.0f64, length);
        for a in 0..3 {
            let hi = lo[a] + self.spacing[a] * self.bins[a] as f64;
            if d[a].abs() < 1e-15 {
                if p[a] < lo[a] || p[a] > hi {
                    return;
                }
                continue;
            }
            let inv = 1.0 / d[a];
            let (mut t0, mut t1) = ((lo[a] - p[a]) * inv, (hi - p[a]) * inv);
            if t0 > t1 {
                std::mem::swap(&mut t0, &mut t1);
            }
            t_enter = t_enter.max(t0);
            t_exit = t_exit.min(t1);
            if t_enter >= t_exit {
                return;
            }
        }
        let eps = (t_exit - t_enter) * 1e-9 + 1e-12;
        let mut t = t_enter;
        while t < t_exit {
            let mut ijk = [0usize; 3];
            for a in 0..3 {
                let f = (p[a] + d[a] * (t + eps) - lo[a]) / self.spacing[a];
                if f < 0.0 {
                    return;
                }
                let i = f as usize;
                if i >= self.bins[a] {
                    return;
                }
                ijk[a] = i;
            }
            let mut t_next = t_exit;
            for a in 0..3 {
                if d[a].abs() < 1e-15 {
                    continue;
                }
                let face =
                    lo[a] + (if d[a] > 0.0 { ijk[a] + 1 } else { ijk[a] }) as f64 * self.spacing[a];
                let ta = (face - p[a]) / d[a];
                if ta > t + eps && ta < t_next {
                    t_next = ta;
                }
            }
            let seg = t_next - t;
            if seg > 0.0 {
                let idx = ijk[0] + self.bins[0] * (ijk[1] + self.bins[1] * ijk[2]);
                visit(idx as u32, seg);
            }
            t = t_next;
        }
    }
}

/// Forward tally: `Σ w · ℓ · Y_lm(Ω)` per (voxel, material, coarse energy bin).
/// Sparse — only voxels an electron has been in exist.
#[derive(Debug, Clone)]
pub struct ElectronMomentMesh {
    pub grid: Grid,
    /// `(voxel, material id) → [energy bin · N_SH + lm]`.
    pub cells: HashMap<(u32, u16), Box<[f64]>>,
}

impl ElectronMomentMesh {
    pub fn new(grid: Grid) -> Self {
        Self {
            grid,
            cells: HashMap::new(),
        }
    }

    pub fn score(
        &mut self,
        start: DVec3,
        dir: DVec3,
        length: f64,
        weight: f64,
        energy_mev: f64,
        material_id: usize,
    ) {
        let Some(bin) = energy_bin(energy_mev) else {
            return;
        };
        if length <= 0.0 || weight == 0.0 {
            return;
        }
        let y = sh(dir);
        let cells = &mut self.cells;
        self.grid.walk(start, dir, length, |voxel, seg| {
            let cell = cells
                .entry((voxel, material_id as u16))
                .or_insert_with(|| vec![0.0; N_E_BINS * N_SH].into_boxed_slice());
            let c = weight * seg;
            for (slot, ylm) in cell[bin * N_SH..(bin + 1) * N_SH].iter_mut().zip(y) {
                *slot += c * ylm;
            }
        });
    }

    pub fn clear(&mut self) {
        self.cells.clear();
    }

    pub fn merge(&mut self, other: &Self) {
        for (key, src) in &other.cells {
            match self.cells.get_mut(key) {
                Some(dst) => dst.iter_mut().zip(src.iter()).for_each(|(d, s)| *d += s),
                None => {
                    self.cells.insert(*key, src.clone());
                }
            }
        }
    }
}

/// Lookup side: emission density of photons in coupled group `k` along a
/// direction, per unit environment fluence.
#[derive(Debug, Clone)]
pub struct BremsEmissionMesh {
    pub grid: Grid,
    /// Per voxel: `(material id, moments[energy bin · N_SH + lm])`, already
    /// scaled so that `4π · Σ_lm moment · Y_lm(Ω)` is 4π × the per-steradian
    /// electron flux per unit fluence, voxel-averaged.
    pub cells: HashMap<u32, Vec<(u16, Box<[f32]>)>>,
    /// Per material: `ρ · σ(bin → k)` [1/cm], `[energy bin · n_groups + k]`,
    /// the production block averaged over the fine groups in each coarse bin.
    pub production: HashMap<u16, Vec<f32>>,
    pub n_groups: usize,
}

impl BremsEmissionMesh {
    /// Build from a merged forward tally. `scale` turns the raw `Σ w·ℓ` sums
    /// into flux per unit fluence (source-area factor ÷ voxel volume).
    pub fn from_tally(
        tally: &ElectronMomentMesh,
        scale: f64,
        production: HashMap<u16, Vec<f32>>,
        n_groups: usize,
    ) -> Self {
        let kernel_moments: Vec<(f64, f64)> = (0..N_E_BINS)
            .map(|b| {
                if crate::mc3d::brems_angle::angles_on() {
                    let e = E_MIN_MEV * 10f64.powf((b as f64 + 0.5) / BINS_PER_DECADE);
                    crate::mc3d::brems_angle::legendre_moments(e, 20_000, 0xB0 + b as u64)
                } else {
                    (1.0, 1.0)
                }
            })
            .collect();
        let mut cells: HashMap<u32, Vec<(u16, Box<[f32]>)>> = HashMap::new();
        for ((voxel, mat), m) in &tally.cells {
            if !production.contains_key(mat) {
                continue;
            }
            // Emission at the 2BS angle about the electron, not along it
            // (`brems_angle`): the L = 1 / 2 moments of the electron flux carry
            // the kernel's ⟨P₁⟩ / ⟨P₂⟩ (Funk–Hecke), per energy bin.
            let scaled: Box<[f32]> = m
                .iter()
                .enumerate()
                .map(|(i, v)| {
                    let (bin, lm) = (i / N_SH, i % N_SH);
                    let g = match lm {
                        0 => 1.0,
                        1..=3 => kernel_moments[bin].0,
                        _ => kernel_moments[bin].1,
                    };
                    (v * scale * g) as f32
                })
                .collect();
            cells.entry(*voxel).or_default().push((*mat, scaled));
        }
        Self {
            grid: tally.grid,
            cells,
            production,
            n_groups,
        }
    }

    /// `∫ q ds` along a straight ADJOINT flight segment. The adjoint photon
    /// retraces a forward photon backwards, so the emission direction looked
    /// up is `−dir`.
    pub fn track_integral(&self, start: DVec3, dir: DVec3, len: f64, group: usize) -> f64 {
        if len <= 0.0 || group >= self.n_groups {
            return 0.0;
        }
        let y = sh(-dir);
        let four_pi = 4.0 * std::f64::consts::PI;
        let mut sum = 0.0;
        self.grid.walk(start, dir, len, |voxel, seg| {
            let Some(entries) = self.cells.get(&voxel) else {
                return;
            };
            for (mat, moments) in entries {
                let Some(prod) = self.production.get(mat) else {
                    continue;
                };
                let mut q = 0.0;
                for bin in 0..N_E_BINS {
                    let sigma = prod[bin * self.n_groups + group] as f64;
                    if sigma <= 0.0 {
                        continue;
                    }
                    let m = &moments[bin * N_SH..(bin + 1) * N_SH];
                    if m[0] <= 0.0 {
                        continue;
                    }
                    let mut psi = 0.0;
                    for lm in 0..N_SH {
                        psi += m[lm] as f64 * y[lm];
                    }
                    if psi > 0.0 {
                        q += four_pi * psi * sigma;
                    }
                }
                sum += q * seg;
            }
        });
        sum
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn grid() -> Grid {
        Grid {
            origin: [-1.0, -1.0, -1.0],
            spacing: [0.5, 0.5, 0.5],
            bins: [4, 4, 4],
        }
    }

    /// The walk's pieces sum to the clipped chord, and a miss visits nothing.
    #[test]
    fn walk_conserves_path_length() {
        let g = grid();
        let mut total = 0.0;
        let dir = DVec3::new(1.0, 0.1, -0.05).normalize();
        g.walk(DVec3::new(-3.0, 0.1, 0.2), dir, 10.0, |_, s| total += s);
        // Chord of the [-1,1]³ box along this ray: x spans 2 → 2 / dir.x,
        // and y, z stay inside over that span.
        assert!((total - 2.0 / dir.x).abs() < 1e-9, "{total}");
        let mut n = 0;
        g.walk(DVec3::new(-3.0, 5.0, 0.0), DVec3::X, 10.0, |_, _| n += 1);
        assert_eq!(n, 0);
    }

    /// An isotropic electron flux gives the same emission in every direction,
    /// equal to flux × ρσ × path; a one-directional beam emits mostly along
    /// itself.
    #[test]
    fn isotropic_and_beamed_flux_reconstruct() {
        let g = grid();
        let n_groups = 3;
        let mut production = HashMap::new();
        let mut prod = vec![0.0f32; N_E_BINS * n_groups];
        let bin = energy_bin(1.0).unwrap();
        prod[bin * n_groups + 2] = 0.25;
        production.insert(7u16, prod);

        // Isotropic: many directions through one voxel, unit total path each.
        let mut iso = ElectronMomentMesh::new(g);
        let n = 2000;
        for i in 0..n {
            // Fibonacci sphere.
            let z = 1.0 - 2.0 * (i as f64 + 0.5) / n as f64;
            let phi = i as f64 * 2.399_963_229_728_653;
            let r = (1.0 - z * z).sqrt();
            let d = DVec3::new(r * phi.cos(), r * phi.sin(), z);
            iso.score(
                DVec3::new(0.25, 0.25, 0.25) - d * 0.1,
                d,
                0.2,
                1.0 / n as f64,
                1.0,
                7,
            );
        }
        // Σ w·ℓ = 0.2 in one voxel of volume 0.125 → flux 1.6.
        let mesh = BremsEmissionMesh::from_tally(
            &iso,
            1.0 / g.voxel_volume(),
            production.clone(),
            n_groups,
        );
        for d in [DVec3::X, -DVec3::Z, DVec3::new(0.6, 0.0, 0.8)] {
            let got = mesh.track_integral(DVec3::new(0.25, 0.25, 0.25) - d * 0.05, d, 0.1, 2);
            assert!((got - 1.6 * 0.25 * 0.1).abs() < 2e-3, "{d:?}: {got}");
        }
        assert_eq!(
            mesh.track_integral(DVec3::new(0.2, 0.2, 0.2), DVec3::X, 0.1, 1),
            0.0
        );

        // Beam along +x: an adjoint photon flying −x retraces +x emission.
        let mut beam = ElectronMomentMesh::new(g);
        beam.score(DVec3::new(0.05, 0.25, 0.25), DVec3::X, 0.4, 1.0, 1.0, 7);
        let mesh =
            BremsEmissionMesh::from_tally(&beam, 1.0 / g.voxel_volume(), production, n_groups);
        let along = mesh.track_integral(DVec3::new(0.4, 0.25, 0.25), -DVec3::X, 0.3, 2);
        let against = mesh.track_integral(DVec3::new(0.1, 0.25, 0.25), DVec3::X, 0.3, 2);
        assert!(along > 0.0);
        // A delta function truncated at L = 2 is (1 + 3μ + 5 P₂(μ)): 9 ahead,
        // 3 behind. Emitted at the 2BS angle about the beam the orders carry
        // ⟨P₁⟩ / ⟨P₂⟩ of that kernel, so behind / ahead is
        // (1 − 3g₁ + 5g₂) / (1 + 3g₁ + 5g₂) — broader than collinear's 1/3.
        let expect = if crate::mc3d::brems_angle::angles_on() {
            let e = E_MIN_MEV * 10f64.powf((bin as f64 + 0.5) / BINS_PER_DECADE);
            let (g1, g2) = crate::mc3d::brems_angle::legendre_moments(e, 20_000, 0xB0 + bin as u64);
            assert!(
                g1 < 1.0 && g2 < 1.0,
                "the emission kernel must be broader than a delta"
            );
            (1.0 - 3.0 * g1 + 5.0 * g2) / (1.0 + 3.0 * g1 + 5.0 * g2)
        } else {
            1.0 / 3.0
        };
        assert!(
            (against / along - expect).abs() < 0.01,
            "along {along} against {against}, expected ratio {expect}"
        );
    }
}
