use anyhow::Result;
use std::path::Path;

use crate::physics::hadronic::tabulated::mt_to_channel;
use crate::physics::{MaterialKind, ParticleKind, ReactionRow};

use super::endf::parse_endf_file;

pub fn process_tendl_file(
    path: &Path,
    projectile: ParticleKind,
    target: MaterialKind,
) -> Result<Vec<ReactionRow>> {
    let sections = parse_endf_file(path)?;
    let mut rows = Vec::new();
    for section in sections.into_iter().filter(|s| s.mf == 3) {
        let channel = mt_to_channel(projectile, target, section.mt);
        for (energy_mev, sigma_barn) in section.points {
            rows.push(ReactionRow {
                projectile,
                target,
                energy_mev,
                channel: channel.clone(),
                sigma_barn,
            });
        }
    }
    Ok(rows)
}
