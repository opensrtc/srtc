//! Cartesian mesh tally (MCNP `fmesh` / PHITS `[T-Track] mesh=xyz` analogue).
//!
//! A global axis-aligned box, **independent of the CSG geometry**, binned into
//! uniform voxels. Every flight segment is split at voxel boundaries and its
//! path length deposited into each voxel it crosses, so the estimate is a true
//! track-length flux and stays unbiased however coarse the mesh is. Depositing
//! at the segment midpoint instead — the obvious shortcut — biases badly as
//! soon as a segment is longer than a voxel, which is the normal case.
//!
//! Scores, all **per source particle** to match the volumetric detectors:
//!
//! | Quantity | Estimator | Units |
//! |---|---|---|
//! | `flux` | `Σ w·ℓ_voxel / V_voxel` | 1/cm²/source |
//! | `dose` | `Σ w·ΔE_voxel / m_voxel` | MeV/g/source |
//!
//! `dose` needs a per-voxel mass, so the voxel's material is looked up once at
//! setup from `Geometry::which_region` at the voxel centre. A voxel straddling
//! a material interface is therefore assigned to whichever material owns its
//! centre; refine the mesh where that matters.
//!
//! Output goes to VTK ImageData for ParaView — see [`super::vtk`].

use geometry::Geometry;
use serde::Deserialize;

use super::mgxs::CrossSections;
use super::ParticleType;

/// What a mesh tally scores. Both may be requested at once.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MeshScore {
    /// Track-length flux [1/cm²/source].
    Flux,
    /// Energy deposition per unit mass [MeV/g/source].
    Dose,
}

/// `[[mesh_tally]]` table.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MeshTallySpec {
    /// Output basename; the VTK file is `<name>.vti`.
    pub name: String,
    /// Lower corner of the box [cm].
    pub origin: [f64; 3],
    /// Box extent [cm]; every component must be positive.
    pub size: [f64; 3],
    /// Voxel counts per axis; every component must be non-zero.
    pub bins: [usize; 3],
    /// Quantities to score (default: flux only).
    #[serde(default = "default_scores")]
    pub score: Vec<MeshScore>,
    /// Species to score; empty (the default) means every species.
    #[serde(default)]
    pub particles: Vec<String>,
}

fn default_scores() -> Vec<MeshScore> {
    vec![MeshScore::Flux]
}

impl MeshTallySpec {
    pub fn validate(&self) -> anyhow::Result<()> {
        if self.name.trim().is_empty() {
            anyhow::bail!("mesh_tally.name must not be empty");
        }
        for (axis, s) in ["x", "y", "z"].iter().zip(self.size) {
            if !(s > 0.0) {
                anyhow::bail!(
                    "mesh_tally '{}': size.{axis} must be positive (got {s})",
                    self.name
                );
            }
        }
        for (axis, b) in ["x", "y", "z"].iter().zip(self.bins) {
            if b == 0 {
                anyhow::bail!("mesh_tally '{}': bins.{axis} must be non-zero", self.name);
            }
        }
        if self.score.is_empty() {
            anyhow::bail!(
                "mesh_tally '{}': score must list at least one of \"flux\", \"dose\"",
                self.name
            );
        }
        Ok(())
    }
}

/// A live Cartesian mesh tally.
#[derive(Debug, Clone)]
pub struct MeshTally {
    pub name: String,
    pub origin: [f64; 3],
    pub spacing: [f64; 3],
    pub bins: [usize; 3],
    pub scores: Vec<MeshScore>,
    /// `None` ⇒ score every species.
    pub species: Option<Vec<ParticleType>>,
    pub voxel_volume_cm3: f64,
    /// Per-voxel mass [g]; empty when no dose score was requested.
    pub voxel_mass_g: Vec<f64>,
    pub flux: Vec<f64>,
    /// Σ over histories of (the history's voxel total)², for the error.
    pub flux_sq: Vec<f64>,
    pub dose: Vec<f64>,
    pub dose_sq: Vec<f64>,
    /// The current history's voxel totals, moved into `*_sq` by
    /// [`Self::finish_history`]. One history crosses a voxel in many steps;
    /// squaring each step read the dose error up to 7× low.
    flux_hist: Vec<f64>,
    dose_hist: Vec<f64>,
    /// Voxels the current history touched (repeats allowed).
    touched: Vec<usize>,
    /// Source particles run, for the per-source divide at report time.
    pub histories: u64,
}

impl MeshTally {
    pub fn new(
        spec: &MeshTallySpec,
        geometry: &Geometry,
        xs: &dyn CrossSections,
    ) -> anyhow::Result<Self> {
        spec.validate()?;
        let [nx, ny, nz] = spec.bins;
        let n = nx * ny * nz;
        let spacing = [
            spec.size[0] / nx as f64,
            spec.size[1] / ny as f64,
            spec.size[2] / nz as f64,
        ];
        let voxel_volume_cm3 = spacing[0] * spacing[1] * spacing[2];

        let species = if spec.particles.is_empty() {
            None
        } else {
            let mut out = Vec::new();
            for p in &spec.particles {
                out.push(p.parse::<ParticleType>().map_err(|e| {
                    anyhow::anyhow!("mesh_tally '{}': particle '{p}': {e}", spec.name)
                })?);
            }
            Some(out)
        };

        let wants_dose = spec.score.contains(&MeshScore::Dose);
        // One material lookup per voxel, at setup, rather than per scoring event.
        let voxel_mass_g = if wants_dose {
            let mut mass = Vec::with_capacity(n);
            for k in 0..nz {
                for j in 0..ny {
                    for i in 0..nx {
                        let c = geometry::DVec3::new(
                            spec.origin[0] + (i as f64 + 0.5) * spacing[0],
                            spec.origin[1] + (j as f64 + 0.5) * spacing[1],
                            spec.origin[2] + (k as f64 + 0.5) * spacing[2],
                        );
                        let rho = geometry
                            .which_region(c)
                            .and_then(|r| geometry.regions.get(r))
                            .map(|r| xs.material_density_g_cm3(r.material_id))
                            .unwrap_or(0.0);
                        mass.push(rho * voxel_volume_cm3);
                    }
                }
            }
            mass
        } else {
            Vec::new()
        };

        Ok(Self {
            name: spec.name.clone(),
            origin: spec.origin,
            spacing,
            bins: spec.bins,
            scores: spec.score.clone(),
            species,
            voxel_volume_cm3,
            voxel_mass_g,
            flux: vec![0.0; n],
            flux_sq: vec![0.0; n],
            dose: vec![0.0; n],
            dose_sq: vec![0.0; n],
            flux_hist: vec![0.0; n],
            dose_hist: vec![0.0; n],
            touched: Vec::new(),
            histories: 0,
        })
    }

    pub fn n_voxels(&self) -> usize {
        self.bins[0] * self.bins[1] * self.bins[2]
    }

    fn scores_flux(&self) -> bool {
        self.scores.contains(&MeshScore::Flux)
    }

    fn scores_dose(&self) -> bool {
        self.scores.contains(&MeshScore::Dose)
    }

    /// Whether this tally scores `particle`.
    pub fn accepts(&self, particle: ParticleType) -> bool {
        match &self.species {
            None => true,
            Some(list) => list.contains(&particle),
        }
    }

    fn index(&self, i: usize, j: usize, k: usize) -> usize {
        i + self.bins[0] * (j + self.bins[1] * k)
    }

    /// Deposit one straight flight segment, splitting it at voxel boundaries.
    ///
    /// `energy_loss` is spread along the segment in proportion to path length,
    /// which is the same linear approximation the tracking loop already makes
    /// over a step.
    pub fn score_segment(
        &mut self,
        particle: ParticleType,
        start: geometry::DVec3,
        direction: geometry::DVec3,
        length: f64,
        weight: f64,
        energy_loss: f64,
    ) {
        if length <= 0.0 || weight == 0.0 || !self.accepts(particle) {
            return;
        }
        let dir = direction.normalize();
        if !dir.is_finite() {
            return;
        }
        let want_flux = self.scores_flux();
        let want_dose = self.scores_dose();
        let loss_per_cm = if length > 0.0 {
            energy_loss / length
        } else {
            0.0
        };

        for (idx, seg) in self.walk(start, dir, length) {
            if want_flux {
                let c = weight * seg / self.voxel_volume_cm3;
                self.flux[idx] += c;
                self.flux_hist[idx] += c;
            }
            if want_dose {
                let m = self.voxel_mass_g.get(idx).copied().unwrap_or(0.0);
                if m > 0.0 {
                    let c = weight * loss_per_cm * seg / m;
                    self.dose[idx] += c;
                    self.dose_hist[idx] += c;
                }
            }
            self.touched.push(idx);
        }
    }

    /// Deposit `energy` [MeV] at one point (dose only; a point carries no
    /// track length). Points outside the box contribute nothing.
    pub fn score_point(
        &mut self,
        particle: ParticleType,
        at: geometry::DVec3,
        weight: f64,
        energy: f64,
    ) {
        if energy <= 0.0 || weight == 0.0 || !self.accepts(particle) || !self.scores_dose() {
            return;
        }
        let p = [at.x, at.y, at.z];
        let mut ijk = [0usize; 3];
        for a in 0..3 {
            let u = (p[a] - self.origin[a]) / self.spacing[a];
            if !(u >= 0.0 && u < self.bins[a] as f64) {
                return;
            }
            ijk[a] = (u as usize).min(self.bins[a] - 1);
        }
        let idx = self.index(ijk[0], ijk[1], ijk[2]);
        let m = self.voxel_mass_g.get(idx).copied().unwrap_or(0.0);
        if m > 0.0 {
            let c = weight * energy / m;
            self.dose[idx] += c;
            self.dose_hist[idx] += c;
            self.touched.push(idx);
        }
    }

    /// End a source history: square its voxel totals into `flux_sq` / `dose_sq`.
    pub fn finish_history(&mut self) {
        for idx in self.touched.drain(..) {
            // Zeroed on the first visit, so a repeated voxel adds nothing.
            let f = std::mem::take(&mut self.flux_hist[idx]);
            self.flux_sq[idx] += f * f;
            let d = std::mem::take(&mut self.dose_hist[idx]);
            self.dose_sq[idx] += d * d;
        }
    }

    /// Voxel indices and path lengths along a segment (Amanatides–Woo DDA).
    ///
    /// Returns nothing when the segment misses the mesh box entirely — a
    /// particle outside the mesh must contribute nothing, rather than being
    /// clamped into an edge voxel (the bug the old per-detector `spatial_tally`
    /// has, where out-of-range points all pile into voxel 0).
    fn walk(&self, start: geometry::DVec3, dir: geometry::DVec3, length: f64) -> Vec<(usize, f64)> {
        let lo = self.origin;
        let hi = [
            lo[0] + self.spacing[0] * self.bins[0] as f64,
            lo[1] + self.spacing[1] * self.bins[1] as f64,
            lo[2] + self.spacing[2] * self.bins[2] as f64,
        ];
        let p = [start.x, start.y, start.z];
        let d = [dir.x, dir.y, dir.z];

        // Clip the segment to the box (slab method).
        let mut t_enter = 0.0f64;
        let mut t_exit = length;
        for a in 0..3 {
            if d[a].abs() < 1e-15 {
                if p[a] < lo[a] || p[a] > hi[a] {
                    return Vec::new();
                }
                continue;
            }
            let inv = 1.0 / d[a];
            let (mut t0, mut t1) = ((lo[a] - p[a]) * inv, (hi[a] - p[a]) * inv);
            if t0 > t1 {
                std::mem::swap(&mut t0, &mut t1);
            }
            t_enter = t_enter.max(t0);
            t_exit = t_exit.min(t1);
            if t_enter >= t_exit {
                return Vec::new();
            }
        }

        let mut out = Vec::new();
        let mut t = t_enter;
        // Nudge inside so the first voxel index is unambiguous on a face hit.
        let eps = (t_exit - t_enter) * 1e-9 + 1e-12;
        while t < t_exit {
            let mid = [
                p[0] + d[0] * (t + eps),
                p[1] + d[1] * (t + eps),
                p[2] + d[2] * (t + eps),
            ];
            let mut ijk = [0usize; 3];
            for a in 0..3 {
                let f = (mid[a] - lo[a]) / self.spacing[a];
                if f < 0.0 {
                    return out;
                }
                let i = f as usize;
                if i >= self.bins[a] {
                    return out;
                }
                ijk[a] = i;
            }
            // Distance to the next voxel face on each axis.
            let mut t_next = t_exit;
            for a in 0..3 {
                if d[a].abs() < 1e-15 {
                    continue;
                }
                let face = if d[a] > 0.0 {
                    lo[a] + (ijk[a] + 1) as f64 * self.spacing[a]
                } else {
                    lo[a] + ijk[a] as f64 * self.spacing[a]
                };
                let ta = (face - p[a]) / d[a];
                if ta > t && ta < t_next {
                    t_next = ta;
                }
            }
            let seg = (t_next - t).min(t_exit - t);
            if seg > 0.0 {
                out.push((self.index(ijk[0], ijk[1], ijk[2]), seg));
            }
            if t_next <= t {
                break; // numerical stall guard
            }
            t = t_next;
        }
        out
    }

    /// Per-source mean and 1σ relative error for a score.
    pub fn per_source(&self, score: MeshScore) -> (Vec<f64>, Vec<f64>) {
        let (sum, sum_sq) = match score {
            MeshScore::Flux => (&self.flux, &self.flux_sq),
            MeshScore::Dose => (&self.dose, &self.dose_sq),
        };
        let n = self.histories.max(1) as f64;
        let mean: Vec<f64> = sum.iter().map(|s| s / n).collect();
        let rel_err: Vec<f64> = mean
            .iter()
            .zip(sum_sq)
            .map(|(m, sq)| {
                if *m <= 0.0 {
                    0.0
                } else {
                    // SEM of the per-history mean, relative to it.
                    let var = (sq / n - m * m).max(0.0);
                    (var / n).sqrt() / m
                }
            })
            .collect();
        (mean, rel_err)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use geometry::DVec3;

    fn spec(bins: [usize; 3], scores: Vec<MeshScore>) -> MeshTallySpec {
        MeshTallySpec {
            name: "m".into(),
            origin: [0.0, 0.0, 0.0],
            size: [4.0, 4.0, 4.0],
            bins,
            score: scores,
            particles: Vec::new(),
        }
    }

    fn void_geometry() -> geometry::Geometry {
        geometry::parse_geometry("10 0 -1 imp=1.0\n20 0 1 imp=0.0\nc\n1 so 100.0\n").expect("parse")
    }

    fn tally(bins: [usize; 3]) -> MeshTally {
        let g = void_geometry();
        let xs = crate::mc3d::mgxs::AnalyticXs::single_group(0.0, 0.0);
        MeshTally::new(&spec(bins, vec![MeshScore::Flux]), &g, &xs).expect("build")
    }

    /// The whole point of the DDA: total deposited path length must equal the
    /// segment length inside the box, not the midpoint approximation.
    #[test]
    fn segment_path_length_is_conserved_across_voxels() {
        let mut t = tally([4, 4, 4]);
        t.score_segment(
            ParticleType::Proton,
            DVec3::new(0.5, 0.5, -3.0),
            DVec3::Z,
            10.0,
            1.0,
            0.0,
        );
        // Only the 4 cm inside the box counts; each voxel is 1 cm³ so flux == length.
        let total: f64 = t.flux.iter().sum::<f64>() * t.voxel_volume_cm3;
        assert!(
            (total - 4.0).abs() < 1e-9,
            "deposited {total} cm, expected 4"
        );
        // And it must be spread over the four voxels of that column, evenly.
        let nonzero = t.flux.iter().filter(|f| **f > 0.0).count();
        assert_eq!(nonzero, 4, "expected one voxel per z layer");
        for f in t.flux.iter().filter(|f| **f > 0.0) {
            assert!((f - 1.0).abs() < 1e-9, "uneven split: {f}");
        }
    }

    /// A diagonal crossing exercises all three axis steps at once.
    #[test]
    fn diagonal_segment_conserves_path_length() {
        let mut t = tally([4, 4, 4]);
        let dir = DVec3::new(1.0, 1.0, 1.0).normalize();
        let len = 4.0 * 3.0f64.sqrt();
        t.score_segment(
            ParticleType::Proton,
            DVec3::new(0.0, 0.0, 0.0),
            dir,
            len,
            1.0,
            0.0,
        );
        let total: f64 = t.flux.iter().sum::<f64>() * t.voxel_volume_cm3;
        assert!(
            (total - len).abs() < 1e-6,
            "deposited {total}, expected {len}"
        );
    }

    /// A track that never enters the box must contribute nothing — NOT pile
    /// into voxel 0, which is what an AABB-clamped index does.
    #[test]
    fn segment_outside_the_mesh_contributes_nothing() {
        let mut t = tally([4, 4, 4]);
        t.score_segment(
            ParticleType::Proton,
            DVec3::new(-50.0, -50.0, -50.0),
            DVec3::X,
            10.0,
            1.0,
            0.0,
        );
        assert!(t.flux.iter().all(|f| *f == 0.0), "scored outside the mesh");
    }

    /// A segment only partly inside deposits only the part inside.
    #[test]
    fn segment_is_clipped_to_the_box() {
        let mut t = tally([1, 1, 1]);
        t.score_segment(
            ParticleType::Proton,
            DVec3::new(2.0, 2.0, -1.0),
            DVec3::Z,
            3.0,
            1.0,
            0.0,
        );
        let total: f64 = t.flux.iter().sum::<f64>() * t.voxel_volume_cm3;
        assert!(
            (total - 2.0).abs() < 1e-9,
            "deposited {total} cm, expected 2"
        );
    }

    #[test]
    fn species_filter_rejects_other_particles() {
        let g = void_geometry();
        let xs = crate::mc3d::mgxs::AnalyticXs::single_group(0.0, 0.0);
        let mut s = spec([2, 2, 2], vec![MeshScore::Flux]);
        s.particles = vec!["neutron".into()];
        let mut t = MeshTally::new(&s, &g, &xs).expect("build");
        assert!(t.accepts(ParticleType::Neutron));
        assert!(!t.accepts(ParticleType::Proton));
        t.score_segment(
            ParticleType::Proton,
            DVec3::new(1.0, 1.0, 0.0),
            DVec3::Z,
            4.0,
            1.0,
            0.0,
        );
        assert!(
            t.flux.iter().all(|f| *f == 0.0),
            "filtered species still scored"
        );
    }

    #[test]
    fn invalid_specs_are_rejected_with_the_offending_key() {
        let mut s = spec([2, 2, 2], vec![MeshScore::Flux]);
        s.size[1] = 0.0;
        assert!(s.validate().unwrap_err().to_string().contains("size.y"));

        let mut s = spec([2, 0, 2], vec![MeshScore::Flux]);
        s.name = "m".into();
        assert!(s.validate().unwrap_err().to_string().contains("bins.y"));

        let s = spec([2, 2, 2], Vec::new());
        assert!(s.validate().unwrap_err().to_string().contains("score"));
    }

    /// Two histories, one crossing the voxel in four steps and one missing it:
    /// the error is that of the pair {x, 0}, whatever the number of steps.
    #[test]
    fn error_counts_a_history_once_however_many_steps_it_takes() {
        let mut t = tally([1, 1, 1]);
        for step in 0..4 {
            let at = DVec3::new(2.0, 2.0, step as f64);
            t.score_segment(ParticleType::Proton, at, DVec3::Z, 1.0, 1.0, 0.0);
        }
        t.finish_history();
        t.finish_history();
        t.histories = 2;
        let (_, rel_err) = t.per_source(MeshScore::Flux);
        assert!(
            (rel_err[0] - 0.5f64.sqrt()).abs() < 1e-12,
            "relative error {}",
            rel_err[0]
        );
    }

    #[test]
    fn per_source_divides_by_history_count() {
        let mut t = tally([1, 1, 1]);
        for _ in 0..10 {
            t.score_segment(
                ParticleType::Proton,
                DVec3::new(2.0, 2.0, 0.0),
                DVec3::Z,
                4.0,
                1.0,
                0.0,
            );
        }
        t.histories = 10;
        t.finish_history();
        let (mean, _) = t.per_source(MeshScore::Flux);
        // One 4 cm chord per history through a 64 cm³ voxel.
        assert!(
            (mean[0] - 4.0 / 64.0).abs() < 1e-9,
            "per-source flux {}",
            mean[0]
        );
    }
}
