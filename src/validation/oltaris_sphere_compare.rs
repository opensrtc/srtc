//! OLTARIS solid-sphere validation: 3D MC adjoint vs TARIS output.
//!
//! OLTARIS transports the AP9 proton spectrum through a solid Fe or W sphere and
//! reports the differential fluence at the centre point (`li_flux3D.dat`). This
//! module compares the resulting Si dose with srtc 3D adjoint MC predictions.
//!
//! OLTARIS does not transport electrons, so only the proton column is used here.

#[cfg(feature = "geometry_3d")]
mod inner {
    use anyhow::{Context, Result};
    use rayon::prelude::*;
    use std::fmt::Write as _;
    use std::path::Path;
    use std::sync::Arc;

    use crate::adjoint::MultigroupData;
    use crate::io::SpectrumPoint;
    use crate::mc3d::spherical_run::spherical_adjoint_dose_material_cm;
    use crate::physics::{MaterialKind, ParticleKind, PhysicsTables};
    use crate::{J_PER_KG_TO_RAD, MEV_TO_J};

    const G_PER_KG: f64 = 1.0e3;
    const CONV: f64 = MEV_TO_J * G_PER_KG * J_PER_KG_TO_RAD;

    // TARIS 66-particle list order: photon,electron,positron,mu-,mu+,pi-,pi+,
    // neutron,proton,... (0-based).
    const TARIS_PROTON_IDX: usize = 8;
    const TARIS_NEUTRON_IDX: usize = 7;
    const TARIS_N_ENERGY: usize = 100;

    /// One comparison row.
    #[derive(Debug, Clone)]
    pub struct SphereCompareRow {
        pub material: MaterialKind,
        pub radius_mm: f64,
        pub oltaris_rad_day: f64,
        pub mc_3d_rad_day: f64,
        pub mc_3d_std_rad: f64,
        pub rel_3d_vs_oltaris_pct: f64,
    }

    /// Parse the proton differential fluence [p/(MeV/amu·day·cm²)] at the sphere
    /// centre from a TARIS `li_flux3D.dat` file.
    ///
    /// Returns `(energies_mev, flux)` each of length 100.
    pub fn parse_taris_proton_flux(path: &Path) -> Result<(Vec<f64>, Vec<f64>)> {
        parse_taris_flux_particle(path, TARIS_PROTON_IDX)
    }

    /// Parse the centre-point neutron differential fluence from `li_flux3D.dat`.
    pub fn parse_taris_neutron_flux(path: &Path) -> Result<(Vec<f64>, Vec<f64>)> {
        parse_taris_flux_particle(path, TARIS_NEUTRON_IDX)
    }

    /// Parse the centre-point differential fluence for TARIS particle `particle_idx`
    /// (0-based into the 66-particle list) from a `li_flux3D.dat` file.
    ///
    /// Returns `(energies_mev, flux)` each of length 100.
    pub fn parse_taris_flux_particle(
        path: &Path,
        particle_idx: usize,
    ) -> Result<(Vec<f64>, Vec<f64>)> {
        let text =
            std::fs::read_to_string(path).with_context(|| format!("read {}", path.display()))?;
        let mut lines = text.lines();

        // --- Skip until the energy array dimensions line ---
        // Look for `       1     100` followed by the energy data.
        let mut energies = Vec::with_capacity(TARIS_N_ENERGY);
        let mut in_energy = false;
        for line in &mut lines {
            let trimmed = line.trim();
            if trimmed.starts_with('C') || trimmed.is_empty() {
                continue;
            }
            // Check for "1 100" dimension line
            if !in_energy {
                let parts: Vec<&str> = trimmed.split_whitespace().collect();
                if parts.len() == 2 && parts[0] == "1" && parts[1] == "100" {
                    in_energy = true;
                    continue;
                }
            }
            if in_energy {
                for tok in trimmed.split_whitespace() {
                    if let Ok(v) = tok.parse::<f64>() {
                        energies.push(v);
                        if energies.len() == TARIS_N_ENERGY {
                            break;
                        }
                    }
                }
                if energies.len() == TARIS_N_ENERGY {
                    break;
                }
            }
        }
        anyhow::ensure!(
            energies.len() == TARIS_N_ENERGY,
            "expected 100 energy values, got {}",
            energies.len()
        );

        // Skip past particle list and "array dimensions and data" comment to data block.
        // Look for the "1 100 1 66" dimensions line.
        for line in &mut lines {
            let trimmed = line.trim();
            if trimmed.starts_with('C') || trimmed.is_empty() {
                continue;
            }
            let parts: Vec<&str> = trimmed.split_whitespace().collect();
            if parts.len() == 4
                && parts[0] == "1"
                && parts[1] == "100"
                && parts[2] == "1"
                && parts[3] == "66"
            {
                break;
            }
        }

        // Data is 66 × 100 = 6600 values; the requested particle block starts at
        // offset particle_idx * TARIS_N_ENERGY.
        let n_skip = particle_idx * TARIS_N_ENERGY;
        let n_read = TARIS_N_ENERGY;
        let mut all_data = Vec::with_capacity(n_skip + n_read);

        for line in &mut lines {
            let trimmed = line.trim();
            if trimmed.starts_with('C') || trimmed.is_empty() {
                continue;
            }
            for tok in trimmed.split_whitespace() {
                if let Ok(v) = tok.parse::<f64>() {
                    all_data.push(v);
                    if all_data.len() == n_skip + n_read {
                        break;
                    }
                }
            }
            if all_data.len() == n_skip + n_read {
                break;
            }
        }

        anyhow::ensure!(
            all_data.len() >= n_skip + n_read,
            "not enough data in {}: got {} values, need {}",
            path.display(),
            all_data.len(),
            n_skip + n_read
        );

        let flux = all_data[n_skip..n_skip + n_read].to_vec();
        Ok((energies, flux))
    }

    /// Convert OLTARIS centre-point proton fluence to Si dose [rad/day].
    ///
    /// `energies_mev` and `flux` are [p/(MeV/amu·day·cm²)]; for protons amu=1.
    pub fn oltaris_proton_si_dose(
        energies_mev: &[f64],
        flux: &[f64],
        tables: &PhysicsTables,
        detector_areal_g_cm2: f64,
    ) -> f64 {
        let n = energies_mev.len().min(flux.len());
        if n == 0 {
            return 0.0;
        }
        let mut dose_mev_g = 0.0;
        for i in 0..n {
            let e = energies_mev[i];
            let de = if i + 1 < n {
                energies_mev[i + 1] - e
            } else if i > 0 {
                e - energies_mev[i - 1]
            } else {
                continue;
            };
            if de <= 0.0 || flux[i] <= 0.0 || e <= 0.0 {
                continue;
            }
            // Dose = ∫ φ(E) S/ρ(E) dE  [MeV·p/(g·day)]; no ρt factor needed.
            if let Some(s_si) = tables.stopping_power(ParticleKind::Proton, MaterialKind::Si, e) {
                let response = (s_si * detector_areal_g_cm2).min(e) / detector_areal_g_cm2;
                dose_mev_g += flux[i] * de * response;
            }
        }
        dose_mev_g * CONV
    }

    fn rel_err_pct(computed: f64, reference: f64) -> f64 {
        if reference == 0.0 || !computed.is_finite() || !reference.is_finite() {
            f64::NAN
        } else {
            100.0 * (computed - reference) / reference
        }
    }

    /// Parse the proton boundary flux [p/(MeV/amu·day·cm²)] from a TARIS `li_flux.dat`
    /// file (2-particle format: neutron + proton).
    ///
    /// Returns `Vec<SpectrumPoint>` suitable for use as srtc external source.
    pub fn parse_taris_boundary_flux(path: &Path) -> Result<Vec<SpectrumPoint>> {
        let text =
            std::fs::read_to_string(path).with_context(|| format!("read {}", path.display()))?;
        let mut lines = text.lines();

        let mut energies = Vec::with_capacity(TARIS_N_ENERGY);
        let mut in_energy = false;
        for line in &mut lines {
            let trimmed = line.trim();
            if trimmed.starts_with('C') || trimmed.is_empty() {
                continue;
            }
            if !in_energy {
                let parts: Vec<&str> = trimmed.split_whitespace().collect();
                if parts.len() == 2 && parts[0] == "1" && parts[1] == "100" {
                    in_energy = true;
                    continue;
                }
            }
            if in_energy {
                for tok in trimmed.split_whitespace() {
                    if let Ok(v) = tok.parse::<f64>() {
                        energies.push(v);
                    }
                    if energies.len() == TARIS_N_ENERGY {
                        break;
                    }
                }
                if energies.len() == TARIS_N_ENERGY {
                    break;
                }
            }
        }
        anyhow::ensure!(energies.len() == TARIS_N_ENERGY, "energy parse failed");

        // Find "1 100 1 2" data header and read 200 values (neutron + proton)
        for line in &mut lines {
            let t = line.trim();
            if t.starts_with('C') || t.is_empty() {
                continue;
            }
            let p: Vec<&str> = t.split_whitespace().collect();
            if p.len() == 4 && p[0] == "1" && p[1] == "100" && p[2] == "1" && p[3] == "2" {
                break;
            }
        }
        let mut all_data: Vec<f64> = Vec::with_capacity(200);
        for line in &mut lines {
            let t = line.trim();
            if t.starts_with('C') || t.is_empty() {
                continue;
            }
            for tok in t.split_whitespace() {
                if let Ok(v) = tok.parse::<f64>() {
                    all_data.push(v);
                }
                if all_data.len() == 200 {
                    break;
                }
            }
            if all_data.len() == 200 {
                break;
            }
        }
        anyhow::ensure!(
            all_data.len() >= 200,
            "not enough data in {}",
            path.display()
        );
        let proton_flux = &all_data[100..200]; // second block = proton
        Ok(energies
            .iter()
            .zip(proton_flux)
            .filter_map(|(&e, &v)| {
                (e > 0.0 && v > 0.0).then_some(SpectrumPoint {
                    energy_mev: e,
                    value: v,
                })
            })
            .collect())
    }

    /// Run the OLTARIS solid-sphere comparison for a given material.
    ///
    /// `oltaris_sphere_dir` must contain subdirectories like `Fe_1mm_all_tables/`,
    /// one per sphere radius. The OLTARIS boundary flux (`li_flux.dat`) from the first
    /// case is used as the srtc external source — this is the same spectrum that OLTARIS
    /// used as input, giving a direct apples-to-apples physics comparison.
    pub fn run_oltaris_sphere_compare(
        material: MaterialKind,
        oltaris_sphere_dir: &Path,
        data_dir: &Path,
        mg_data_dir: &Path,
        detector_thickness_cm: f64,
        n_histories: usize,
        seed: u64,
        jobs: usize,
    ) -> Result<Vec<SphereCompareRow>> {
        let _ = rayon::ThreadPoolBuilder::new()
            .num_threads(jobs)
            .build_global();

        let mg = Arc::new(MultigroupData::load(mg_data_dir)?);
        let tables = Arc::new(PhysicsTables::load(data_dir)?);
        let detector_areal_g_cm2 = MaterialKind::Si.density_g_cm3() * detector_thickness_cm;

        // Discover radius directories
        let mut cases: Vec<(f64, std::path::PathBuf)> = std::fs::read_dir(oltaris_sphere_dir)
            .with_context(|| format!("read dir {}", oltaris_sphere_dir.display()))?
            .filter_map(|e| e.ok())
            .filter(|e| e.path().is_dir())
            .filter_map(|e| {
                let name = e.file_name().to_string_lossy().to_string();
                let radius_mm = parse_radius_mm_from_dirname(&name)?;
                let flux3d = e.path().join("LIGHT_ION_TRANSPORT").join("li_flux3D.dat");
                if flux3d.exists() {
                    Some((radius_mm, e.path()))
                } else {
                    None
                }
            })
            .collect();
        cases.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());

        anyhow::ensure!(
            !cases.is_empty(),
            "no OLTARIS cases found in {}",
            oltaris_sphere_dir.display()
        );

        // All cases share the same boundary flux; parse from the first case.
        let bdy_flux_path = cases[0].1.join("LIGHT_ION_TRANSPORT").join("li_flux.dat");
        let boundary_fluence = Arc::new(
            parse_taris_boundary_flux(&bdy_flux_path)
                .with_context(|| format!("parse boundary flux {}", bdy_flux_path.display()))?,
        );
        eprintln!(
            "[oltaris] boundary flux: {} energy points, peak proton ≈ {:.3e} p/(MeV·day·cm²)",
            boundary_fluence.len(),
            boundary_fluence
                .iter()
                .map(|p| p.value)
                .fold(f64::NAN, f64::max)
        );

        let rows: Vec<Result<SphereCompareRow>> = cases
            .into_par_iter()
            .enumerate()
            .map(|(i, (radius_mm, case_dir))| {
                let flux3d = case_dir.join("LIGHT_ION_TRANSPORT").join("li_flux3D.dat");
                let (energies, prot_flux) = parse_taris_proton_flux(&flux3d)
                    .with_context(|| format!("parse {}", flux3d.display()))?;
                let oltaris_rad_day =
                    oltaris_proton_si_dose(&energies, &prot_flux, &tables, detector_areal_g_cm2);

                let radius_cm = radius_mm / 10.0;

                let case_seed = seed.wrapping_add(i as u64);
                let mc = spherical_adjoint_dose_material_cm(
                    material,
                    radius_cm,
                    &boundary_fluence,
                    crate::mc3d::ParticleType::Proton,
                    &mg,
                    &tables,
                    data_dir,
                    detector_thickness_cm,
                    n_histories,
                    case_seed,
                )?;

                Ok(SphereCompareRow {
                    material,
                    radius_mm,
                    oltaris_rad_day,
                    mc_3d_rad_day: mc.dose_rad_day,
                    mc_3d_std_rad: mc.dose_std_rad,
                    rel_3d_vs_oltaris_pct: rel_err_pct(mc.dose_rad_day, oltaris_rad_day),
                })
            })
            .collect();

        rows.into_iter().collect()
    }

    /// Format the comparison rows as a markdown table.
    pub fn format_table(rows: &[SphereCompareRow]) -> String {
        let mut out = String::new();
        if rows.is_empty() {
            return out;
        }
        let mat = format!("{}", rows[0].material);
        writeln!(out, "# OLTARIS solid-sphere comparison — {mat}").unwrap();
        writeln!(
            out,
            "| Radius (mm) | OLTARIS (rad/day) | 3D MC (rad/day) | 3D σ | 3D/OLTARIS % |"
        )
        .unwrap();
        writeln!(out, "|---|---|---|---|---|").unwrap();
        for r in rows {
            writeln!(
                out,
                "| {:.2} | {:.4e} | {:.4e} | {:.4e} | {:+.1} |",
                r.radius_mm,
                r.oltaris_rad_day,
                r.mc_3d_rad_day,
                r.mc_3d_std_rad,
                r.rel_3d_vs_oltaris_pct,
            )
            .unwrap();
        }
        out
    }

    /// Print CSV to stdout.
    pub fn print_csv(rows: &[SphereCompareRow]) {
        println!("material,radius_mm,oltaris_rad_day,mc_3d_rad_day,mc_3d_std_rad,rel_3d_pct");
        for r in rows {
            println!(
                "{},{},{},{},{},{}",
                r.material,
                r.radius_mm,
                r.oltaris_rad_day,
                r.mc_3d_rad_day,
                r.mc_3d_std_rad,
                r.rel_3d_vs_oltaris_pct,
            );
        }
    }

    /// Extract radius in mm from directory names like `Fe_1mm_all_tables`, `W_0p5mm_all_tables`.
    fn parse_radius_mm_from_dirname(name: &str) -> Option<f64> {
        // Find the part between the first underscore and "mm"
        let rest = name.split_once('_')?.1;
        let mm_pos = rest.find("mm")?;
        let num_str = &rest[..mm_pos];
        // "p" represents decimal point in OLTARIS naming (0p5 → 0.5)
        let num_str = num_str.replace('p', ".");
        num_str.parse::<f64>().ok()
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        #[test]
        fn parse_radius_mm_from_dirname_examples() {
            assert_eq!(parse_radius_mm_from_dirname("Fe_1mm_all_tables"), Some(1.0));
            assert_eq!(
                parse_radius_mm_from_dirname("Fe_250mm_all_tables"),
                Some(250.0)
            );
            assert_eq!(
                parse_radius_mm_from_dirname("W_0p5mm_all_tables"),
                Some(0.5)
            );
            assert_eq!(
                parse_radius_mm_from_dirname("W_100p0mm_all_tables"),
                Some(100.0)
            );
        }
    }
}

#[cfg(feature = "geometry_3d")]
pub use inner::{
    format_table, oltaris_proton_si_dose, parse_taris_boundary_flux, parse_taris_neutron_flux,
    parse_taris_proton_flux, print_csv, run_oltaris_sphere_compare, SphereCompareRow,
};
