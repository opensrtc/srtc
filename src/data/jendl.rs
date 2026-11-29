use anyhow::Result;
use std::path::Path;

use crate::physics::{MaterialKind, ParticleKind, ReactionRow};

use super::tendl::process_tendl_file;

pub fn process_jendl_neutron_file(path: &Path, target: MaterialKind) -> Result<Vec<ReactionRow>> {
    process_tendl_file(path, ParticleKind::Neutron, target)
}
