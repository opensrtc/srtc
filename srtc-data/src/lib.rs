pub mod compendium;
pub mod download;
pub mod electron_endf;
pub mod endf;
pub mod endf6;
pub mod endf_catalog;
pub mod endf_mf2;
pub mod endf_mf4;
pub mod endf_mf5;
pub mod endf_mf6;
pub mod evaluated;
pub mod hadron_he;
pub mod hdf5;
pub mod ion_frag;
pub mod isotopes;
pub mod kerma;
pub mod manifest;
pub mod multigroup;
pub mod niel_nuclear;
pub mod nist;
pub mod pipeline;
pub mod provenance;
pub mod stopping_db;
pub mod synthesize;
pub mod tendl;
pub mod types;
pub mod xcom;

pub use endf_catalog::LibrarySelection;
pub use evaluated::process_run_libraries_with_selection;
pub use evaluated::{
    element_atomic_mass, ensure_run_libraries, ensure_run_libraries_for_ids, process_run_libraries,
    resolve_run_material_ids,
};
pub use hdf5::{
    load_libraries, load_stopping_library, read_multigroup_coupled, read_multigroup_coupled_only,
    read_multigroup_headers, write_multigroup_coupled,
};
pub use multigroup::energy_spec::{
    max_particle_energy_from_spectrum, parse_energy_group_line, EnergyGroupConfig, EnergyGroupSpec,
    ParticleGroupKind, ResolvedEnergyGroupConfig, SpectrumEnergyCaps,
};
pub use multigroup::generate::{
    build_multigroup, build_multigroup_incremental, energy_groups_from_library,
    ensure_multigroup_libraries_for_ids, ensure_multigroup_materials_present,
    ensure_multigroup_materials_present_stamped, multigroup_covers_materials,
    MultigroupBuildConfig, MultigroupReuse,
};
pub use multigroup::groups::{GroupStructure, HadronGroupStructure};
pub use pipeline::{
    build_all, library_omits_neutrons, write_libraries_from_manifest,
    write_pointwise_provider_evaluated, NEUTRON_DATA_KEY, POINTWISE_PROVIDER_FILE, PROVIDER_SEED,
};
pub use provenance::{
    material_provenance, summarize as summarize_provenance, write_csv as write_provenance_csv,
};
pub use types::{FragmentationModel, MultigroupMatrices, PhotonRow, PhysicsBundle};

use anyhow::Result;
use std::path::Path;

pub fn ensure_dir(path: &Path) -> Result<()> {
    std::fs::create_dir_all(path).map_err(Into::into)
}
