use std::fs::File;
use std::io::Write;
use std::path::Path;

use anyhow::Result;

use crate::io::SimulationConfig;
use crate::physics::hadronic::analytic::fallback;
use crate::physics::types::MaterialKind;
use crate::physics::{ParticleKind, PhysicsTables};

const SAMPLE_ENERGIES_MEV: [f64; 4] = [1.0, 10.0, 100.0, 1000.0];

pub fn write_physics_catalog(
    cfg: &SimulationConfig,
    tables: &PhysicsTables,
    material_ids: &[u16],
    debug_dir: &Path,
) -> Result<()> {
    let sources = cfg.source.particle_sources()?;
    let mut md = String::new();
    md.push_str("# SRTC physics catalog (debug)\n\n");
    md.push_str(&format!(
        "Data directory: `{}`\nProvider: `{}`\n\n",
        cfg.physics.data_dir, cfg.physics.provider
    ));

    let csv_path = debug_dir.join("physics_catalog.csv");
    let mut csv = File::create(&csv_path)?;
    writeln!(
        csv,
        "primary_particle,material,interaction,physics_model,data_source,energy_mev,xs_or_dedx"
    )?;

    for spec in &sources {
        md.push_str(&format!("## Primary: {}\n\n", spec.particle));
        md.push_str("| Material | Interaction | Model | Data source | Sample values |\n");
        md.push_str("| --- | --- | --- | --- | --- |\n");

        for &material_id in material_ids {
            let material = MaterialKind::from_id(material_id)?;
            let rows = catalog_rows(tables, spec.particle, material);
            for row in rows {
                md.push_str(&format!(
                    "| {} | {} | {} | {} | {} |\n",
                    material, row.interaction, row.model, row.source, row.sample_values
                ));
                for (energy, value) in &row.samples {
                    writeln!(
                        csv,
                        "{},{},{},{},{},{energy},{value:.6e}",
                        spec.particle, material, row.interaction, row.model, row.source,
                    )?;
                }
            }
        }
        md.push('\n');
    }

    let md_path = debug_dir.join("physics_catalog.md");
    std::fs::write(&md_path, md)?;
    Ok(())
}

struct CatalogRow {
    interaction: &'static str,
    model: &'static str,
    source: &'static str,
    sample_values: String,
    samples: Vec<(f64, f64)>,
}

fn catalog_rows(
    tables: &PhysicsTables,
    particle: ParticleKind,
    material: MaterialKind,
) -> Vec<CatalogRow> {
    let mut rows = Vec::new();
    match particle {
        ParticleKind::Electron => {
            rows.push(sample_row(
                "continuous slowing (collision)",
                "Berger-Seltzer / ENDF electron stopping",
                "em_stopping.h5 (ESTAR via data/reference/stopping)",
                |e| tables.stopping_power(particle, material, e),
            ));
            rows.push(sample_row(
                "elastic transport",
                "Mott-screened elastic (tabulated transport xs)",
                "em_electron_scatter.h5 (JENDL e- evaluations)",
                |e| tables.electron_transport_cm2_g(material, e),
            ));
            rows.push(sample_row(
                "bremsstrahlung",
                "Seltzer-Berger cross section + 1/k photon spectrum",
                "ENDF electron evaluations + analytic bremsstrahlung.rs",
                |e| {
                    tables
                        .stopping_power(particle, material, e)
                        .map(|dedx| dedx * 0.1)
                },
            ));
        }
        ParticleKind::Photon => {
            rows.push(sample_row(
                "photoelectric",
                "Photoelectric absorption (K-shell dominant)",
                "em_photon.h5 MF23 (JENDL photo, per material)",
                |e| {
                    tables
                        .photon_partials_cm2_g(material, e)
                        .map(|(pe, _, _)| pe)
                },
            ));
            rows.push(sample_row(
                "Compton",
                "Klein-Nishina with atomic binding",
                "em_photon.h5 MF23 (JENDL photo, per material)",
                |e| tables.photon_partials_cm2_g(material, e).map(|(_, c, _)| c),
            ));
            rows.push(sample_row(
                "pair production",
                "Bethe-Heitler pair production",
                "em_photon.h5 MF23 (JENDL photo, per material)",
                |e| tables.photon_partials_cm2_g(material, e).map(|(_, _, p)| p),
            ));
        }
        ParticleKind::Neutron => {
            rows.push(hadronic_row(tables, particle, material));
        }
        kind if kind.is_charged() && kind != ParticleKind::Electron => {
            rows.push(sample_row(
                "continuous stopping",
                "Bethe-Bloch z²/A scaling from proton stopping tables",
                "em_stopping.h5 proton reference + ion scaling (tables.rs)",
                |e| tables.stopping_power(kind, material, e),
            ));
            rows.push(hadronic_row(tables, kind, material));
        }
        _ => {}
    }
    rows
}

fn hadronic_row(
    tables: &PhysicsTables,
    particle: ParticleKind,
    material: MaterialKind,
) -> CatalogRow {
    let tabulated = tables.reaction_sigma_total_barn(particle, material, 100.0);
    let (model, source) = if tabulated > 0.0 {
        (
            "ENDF channel sampling + product tables",
            "hadronic.h5 (JENDL MF3 evaluated per element, mixed by atom fraction)",
        )
    } else {
        (
            "Tripathi total σ + abrasion fragmentation yields",
            "analytic fallback.rs (heavy_ion cross_section + fragmentation)",
        )
    };
    let channels = tables.reaction_channels(particle, material, 100.0);
    let channel_note = if channels.is_empty() {
        String::new()
    } else {
        format!(
            "; channels at 100 MeV: {}",
            channels
                .iter()
                .map(|(name, sigma)| format!("{name}={sigma:.3} barn"))
                .collect::<Vec<_>>()
                .join(", ")
        )
    };
    let mut samples = Vec::new();
    let mut parts = Vec::new();
    for &energy in &SAMPLE_ENERGIES_MEV {
        let sigma_barn = tables.reaction_sigma_total_barn(particle, material, energy);
        let sigma_barn = if sigma_barn > 0.0 {
            sigma_barn
        } else {
            fallback::analytic_sigma_barn(particle, material, energy).unwrap_or(0.0)
        };
        let macro_cm2_g = sigma_barn * 1.0e-24 * 6.022_140_76e23 / material.atomic_mass_g_mol();
        samples.push((energy, macro_cm2_g));
        parts.push(format!("{energy:.0} MeV: {macro_cm2_g:.3e} cm²/g"));
    }
    CatalogRow {
        interaction: "hadronic reaction",
        model,
        source: if channel_note.is_empty() {
            source
        } else {
            // leak channel info into sample_values only; keep source static
            source
        },
        sample_values: format!("{}{}", parts.join("; "), channel_note),
        samples,
    }
}

fn sample_row(
    interaction: &'static str,
    model: &'static str,
    source: &'static str,
    mut lookup: impl FnMut(f64) -> Option<f64>,
) -> CatalogRow {
    let mut samples = Vec::new();
    let mut parts = Vec::new();
    for &energy in &SAMPLE_ENERGIES_MEV {
        let value = lookup(energy).unwrap_or(0.0);
        samples.push((energy, value));
        parts.push(format!("{energy:.0} MeV: {value:.3e}"));
    }
    CatalogRow {
        interaction,
        model,
        source,
        sample_values: parts.join("; "),
        samples,
    }
}
