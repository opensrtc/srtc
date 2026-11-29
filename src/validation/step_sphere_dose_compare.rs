//! STEP-sphere forward dose vs the committed Geant4 solid-sphere reference.
//!
//! For each depth in a Geant4 `dose_depth.csv` reference, load the matching
//! STEP-imported Al sphere mesh (generated via `srtc-cad primitive`), run the
//! 3D forward MC center-Si-detector dose through it (the same path as the CSG
//! sphere, only the outer Al boundary is the imported mesh), and compare against
//! `geant4_rad_day`. The output carries **both** the STEP-mesh and analytic-CSG
//! SRTC doses, so the primary result is **STEP ≡ CSG** — the imported mesh
//! reproduces the analytic-sphere dose.
//!
//! With `--with-1d`, an extra **SRTC 1D `Spherical4Pi` continuous-energy forward**
//! column is emitted — the OLTARIS/Shield2Dose-validated anchor (reuses
//! [`crate::validation::shield2dose::shield2dose_config`]). It tracks the Geant4
//! reference to within ~7–30% (e.g. AP9 proton: 1 mm 0.92×, 5 mm 1.01×), so it is
//! the trustworthy reference for the 3D-through-mesh dose rather than the raw
//! Geant4 ratio.
//!
//! NOTE on the 3D-forward columns: the mc3d 3D-forward isotropic-boundary-source
//! dose needed a `π R_s²` source-area normalization (see
//! `geant4/sphere_dose/KNOWN_ISSUES.md`). After that fix the 3D forward is
//! geometry-consistent (size/depth-flat) but still carries a ~2–3× multigroup-vs-
//! continuous residual vs the 1D column — a separate physics item.

#[cfg(feature = "geometry_3d")]
mod inner {
    use anyhow::{Context, Result};
    use std::fmt::Write as _;
    use std::path::Path;
    use std::sync::Arc;

    use crate::adjoint::MultigroupData;
    use crate::io::{HistorySamplingMode, SpectrumPoint, TransportGeometry};
    use crate::mc3d::spherical_forward_run::{
        meshed_al_sphere_forward_mm, solid_si_sphere_forward_mm,
    };
    use crate::physics::{MaterialKind, ParticleKind, PhysicsTables};
    use crate::transport::{RunRequest, TransportEngine};
    use crate::validation::shield2dose::{shield2dose_config, Shield2DoseCase};

    /// SRTC 1D `Spherical4Pi` continuous-energy forward dose [rad/day] for `fluence`
    /// through `shield_mm` of Al — the OLTARIS/Shield2Dose-validated anchor. Reuses
    /// the shield2dose forward config (differential `per_cm2_mev_interval` fluence
    /// with the 4π geometry fluence scaling).
    fn forward_1d_dose(
        fluence: &[SpectrumPoint],
        particle: ParticleKind,
        shield_mm: f64,
        data_dir: &Path,
        histories: u64,
        seed: u64,
    ) -> Result<f64> {
        let case = Shield2DoseCase {
            model: "",
            particle_label: "",
            particle,
            fluence_file: "",
            dose_file: "",
            min_energy_mev: 0.1,
        };
        let config = shield2dose_config(
            case,
            fluence,
            data_dir,
            0.01,
            0.1,
            TransportGeometry::Spherical4Pi,
        );
        let engine = TransportEngine::new(config)?;
        let shield_g_cm2 = shield_mm * MaterialKind::Al.density_g_cm3() / 10.0;
        let res = engine
            .run(RunRequest::new(
                shield_g_cm2,
                histories,
                HistorySamplingMode::Population,
                seed,
            ))
            .context("1D Spherical4Pi forward transport")?;
        Ok(res.dose_rad_day)
    }

    struct RefRow {
        shield_mm: f64,
        det_mm: f64,
        geant4_rad_day: f64,
    }

    /// Parse a two-column `energy_MeV  flux` differential-fluence file (whitespace
    /// or comma separated; `#` comments and blanks skipped) — the format the
    /// Geant4 sphere_dose harness uses (`spectra/*.txt`).
    fn parse_two_col_spectrum(path: &Path) -> Result<Vec<SpectrumPoint>> {
        let text =
            std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
        let mut pts = Vec::new();
        for line in text.lines() {
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let mut it = line.split([',', ' ', '\t']).filter(|s| !s.is_empty());
            let (Some(e), Some(v)) = (it.next(), it.next()) else {
                continue;
            };
            if let (Ok(energy_mev), Ok(value)) = (e.parse::<f64>(), v.parse::<f64>()) {
                if energy_mev > 0.0 && value > 0.0 {
                    pts.push(SpectrumPoint { energy_mev, value });
                }
            }
        }
        if pts.len() < 2 {
            anyhow::bail!("fewer than 2 spectrum points in {}", path.display());
        }
        Ok(pts)
    }

    /// Parse a Geant4 `dose_depth.csv`:
    /// `particle,shield_mm,geant4_rad_day,edep_MeV,n_events,det_mm,...`
    fn parse_reference(path: &Path) -> Result<Vec<RefRow>> {
        let text =
            std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
        let mut rows = Vec::new();
        for (i, line) in text.lines().enumerate() {
            if i == 0 || line.trim().is_empty() {
                continue; // header / blank
            }
            let f: Vec<&str> = line.split(',').collect();
            if f.len() < 6 {
                continue;
            }
            let shield_mm: f64 = f[1]
                .trim()
                .parse()
                .with_context(|| format!("shield_mm in {}: '{}'", path.display(), f[1]))?;
            let geant4_rad_day: f64 = f[2].trim().parse().unwrap_or(f64::NAN);
            let det_mm: f64 = f[5]
                .trim()
                .parse()
                .with_context(|| format!("det_mm in {}: '{}'", path.display(), f[5]))?;
            rows.push(RefRow {
                shield_mm,
                det_mm,
                geant4_rad_day,
            });
        }
        Ok(rows)
    }

    /// Locate the STEP sphere artifact for `shield_mm` under `geo_dir`. The driver
    /// script writes `sphere_<shield_mm>mm.geo/geometry.h5`; we try a few numeric
    /// spellings so 1, 1.0 and 1mm all resolve.
    fn load_sphere_mesh(geo_dir: &Path, shield_mm: f64) -> Result<Arc<geometry::TriMesh>> {
        let names = [
            format!("sphere_{shield_mm}mm.geo/geometry.h5"),
            format!("sphere_{shield_mm:.1}mm.geo/geometry.h5"),
            format!("sphere_{}mm.geo/geometry.h5", shield_mm as i64),
        ];
        let path = names
            .iter()
            .map(|n| geo_dir.join(n))
            .find(|p| p.is_file())
            .with_context(|| {
                format!(
                    "no STEP sphere artifact for {shield_mm} mm under {} (looked for sphere_<mm>mm.geo/geometry.h5)",
                    geo_dir.display()
                )
            })?;
        let mesh = geometry::mesh_io::load_trimesh(&path, None, None, 1.0, None, [0.0; 3])
            .map_err(|e| anyhow::anyhow!("loading mesh {}: {e}", path.display()))?;
        Ok(Arc::new(mesh))
    }

    #[allow(clippy::too_many_arguments)]
    pub fn compare_step_sphere_dose(
        reference: &Path,
        spectrum: &Path,
        particle: ParticleKind,
        geo_dir: &Path,
        data_dir: &Path,
        mg_data_dir: &Path,
        histories: usize,
        seed: u64,
        with_1d: bool,
        histories_1d: u64,
        out: &Path,
    ) -> Result<()> {
        let refs = parse_reference(reference)?;
        if refs.is_empty() {
            anyhow::bail!("no reference rows parsed from {}", reference.display());
        }
        let fluence = parse_two_col_spectrum(spectrum)?;
        let mg = MultigroupData::load(mg_data_dir)?;
        let tables = PhysicsTables::load(data_dir)?;

        let plabel = match particle {
            ParticleKind::Proton => "proton",
            ParticleKind::Electron => "electron",
            other => anyhow::bail!("unsupported particle {other:?} (want proton|electron)"),
        };

        let mut csv = String::from(
            "particle,shield_mm,det_mm,srtc_step_rad_day,srtc_csg_rad_day,srtc_1d_rad_day,geant4_rad_day,ratio_step_over_g4,ratio_csg_over_g4,ratio_1d_over_g4\n",
        );
        println!(
            "{:>7}  {:>7}  {:>13}  {:>13}  {:>13}  {:>13}  {:>8}  {:>8}",
            "R(mm)", "det(mm)", "srtc_step", "srtc_csg", "srtc_1d", "geant4", "csg/g4", "1d/g4"
        );
        for r in &refs {
            let mesh = load_sphere_mesh(geo_dir, r.shield_mm)?;
            let step = meshed_al_sphere_forward_mm(
                r.shield_mm,
                r.det_mm,
                mesh,
                &fluence,
                particle,
                &mg,
                &tables,
                data_dir,
                histories,
                seed,
                false,
                None,
                HistorySamplingMode::FixedPerBin,
            )?;
            // Analytic CSG twin at the same radii: Al thickness = R − det (mm),
            // central Si detector radius = det (mm).
            let csg = solid_si_sphere_forward_mm(
                (r.shield_mm - r.det_mm).max(1e-6),
                r.det_mm * 0.1,
                &fluence,
                particle,
                &mg,
                &tables,
                data_dir,
                histories,
                seed,
                false,
                None,
                HistorySamplingMode::FixedPerBin,
            )?;
            // SRTC 1D Spherical4Pi forward — the OLTARIS/Shield2Dose-validated anchor.
            let d1 = if with_1d {
                forward_1d_dose(
                    &fluence,
                    particle,
                    r.shield_mm,
                    data_dir,
                    histories_1d,
                    seed,
                )?
            } else {
                f64::NAN
            };
            let ratio = |d: f64| {
                if r.geant4_rad_day.is_finite() && r.geant4_rad_day > 0.0 {
                    d / r.geant4_rad_day
                } else {
                    f64::NAN
                }
            };
            writeln!(
                csv,
                "{plabel},{},{},{:.6e},{:.6e},{:.6e},{:.6e},{:.4},{:.4},{:.4}",
                r.shield_mm,
                r.det_mm,
                step.dose_rad_day,
                csg.dose_rad_day,
                d1,
                r.geant4_rad_day,
                ratio(step.dose_rad_day),
                ratio(csg.dose_rad_day),
                ratio(d1),
            )?;
            println!(
                "{:>7.1}  {:>7.2}  {:>13.4e}  {:>13.4e}  {:>13.4e}  {:>13.4e}  {:>8.4}  {:>8.4}",
                r.shield_mm,
                r.det_mm,
                step.dose_rad_day,
                csg.dose_rad_day,
                d1,
                r.geant4_rad_day,
                ratio(csg.dose_rad_day),
                ratio(d1),
            );
        }

        if let Some(parent) = out.parent() {
            std::fs::create_dir_all(parent).ok();
        }
        std::fs::write(out, &csv).with_context(|| format!("writing {}", out.display()))?;
        eprintln!("wrote {}", out.display());
        Ok(())
    }
}

#[cfg(feature = "geometry_3d")]
pub use inner::compare_step_sphere_dose;
