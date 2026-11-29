use anyhow::Result;
use std::path::Path;

use crate::data::nist::NistStoppingPoint;
use crate::physics::{ProductRow, ReactionRow};

pub fn write_stopping_power_legacy(path: &Path, rows: &[NistStoppingPoint]) -> Result<()> {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent)?;
    }
    let mut writer = csv::Writer::from_path(path)?;
    writer.write_record(["particle", "material", "energy_MeV", "dEdx_MeV_cm2_g"])?;
    for row in rows {
        writer.write_record([
            row.particle.to_string(),
            row.material.to_string(),
            row.energy_mev.to_string(),
            row.total_mev_cm2_g.to_string(),
        ])?;
    }
    writer.flush()?;
    Ok(())
}

pub fn write_reactions(path: &Path, rows: &[ReactionRow]) -> Result<()> {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent)?;
    }
    let mut writer = csv::Writer::from_path(path)?;
    writer.write_record([
        "projectile",
        "target",
        "energy_MeV",
        "channel",
        "sigma_barn",
    ])?;
    for row in rows {
        writer.write_record([
            row.projectile.to_string(),
            row.target.to_string(),
            row.energy_mev.to_string(),
            row.channel.clone(),
            row.sigma_barn.to_string(),
        ])?;
    }
    writer.flush()?;
    Ok(())
}

pub fn write_channel_products(path: &Path, rows: &[ProductRow]) -> Result<()> {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent)?;
    }
    let mut writer = csv::Writer::from_path(path)?;
    writer.write_record(["channel", "product", "multiplicity", "energy_fraction"])?;
    for row in rows {
        writer.write_record([
            row.channel.clone(),
            row.product.to_string(),
            row.multiplicity.to_string(),
            row.energy_fraction.to_string(),
        ])?;
    }
    writer.flush()?;
    Ok(())
}

pub fn default_products_for_channels(reactions: &[ReactionRow]) -> Vec<ProductRow> {
    let mut seen = std::collections::BTreeSet::new();
    let mut rows = Vec::new();
    for reaction in reactions {
        if !seen.insert(reaction.channel.clone()) {
            continue;
        }
        rows.push(ProductRow {
            channel: reaction.channel.clone(),
            product: reaction.projectile,
            multiplicity: 1.0,
            energy_fraction: if reaction.channel.contains("elastic") {
                0.9
            } else {
                0.55
            },
        });
    }
    rows
}
