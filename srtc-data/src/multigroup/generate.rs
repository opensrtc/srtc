//! `BuildMultigroup` generator entry point: build coupled multigroup matrices
//! for a set of materials and write them to `multigroup_coupled.h5`.

use anyhow::{Context, Result};
use rayon::prelude::*;
use std::path::{Path, PathBuf};

use crate::compendium::load_compendium;
use crate::endf_catalog::{EndfCatalog, LibrarySelection};
use crate::hdf5::MultigroupWriter;
use crate::multigroup::energy_spec::{
    EnergyGroupConfig, ParticleGroupKind, ResolvedEnergyGroupConfig, SpectrumEnergyCaps,
};
use crate::multigroup::groups::GroupStructure;
use crate::multigroup::matrices::{
    build_coupled, verify_transfer_matrix, HeliumBlocks, IonBlock, NeutronBlock,
    ProtonIonProduction,
};
use crate::multigroup::mixing::{
    electron_group_xs, neutron_group_xs, neutron_log_decrement, photon_group_xs, proton_group_xs,
    proton_neutron_production,
};
use crate::multigroup::stopping_lookup::{
    electron_slowdown_groups, ElectronStoppingLookup, HadronStoppingLookup,
};
use crate::types::{ElementFraction, MultigroupMatrices};

/// Default worker-thread count: all available CPU parallelism.
pub fn default_jobs() -> usize {
    std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1)
}

/// Configuration for a coupled multigroup build (all energies in eV unless noted).
#[derive(Debug, Clone)]
pub struct MultigroupBuildConfig {
    pub out: PathBuf,
    pub energy_groups: ResolvedEnergyGroupConfig,
    pub l_max: usize,
    /// Rayon worker threads used to build independent materials in parallel.
    pub jobs: usize,
    /// Which evaluated nuclear data library (or composite cascade) to use.
    pub library: LibrarySelection,
    /// False builds a charged-particle library: no neutron evaluation is read and
    /// the neutron block carries no interaction (`EndfCatalog::with_neutrons`).
    pub neutrons: bool,
    /// Vestigial: stopping now always comes from `crate::stopping_db`, and no
    /// build path reads this field. Kept so existing callers still compile.
    pub stopping_dir: Option<PathBuf>,
}

impl MultigroupBuildConfig {
    pub fn from_energy_groups(
        out: PathBuf,
        groups: &EnergyGroupConfig,
        spectrum_caps: SpectrumEnergyCaps,
        l_max: usize,
        jobs: usize,
    ) -> Self {
        Self {
            out,
            energy_groups: groups.to_build_config(spectrum_caps),
            l_max,
            jobs,
            library: LibrarySelection::default(),
            neutrons: true,
            stopping_dir: None,
        }
    }
}

impl Default for MultigroupBuildConfig {
    fn default() -> Self {
        Self {
            out: PathBuf::from("data/processed/jendl-5"),
            energy_groups: ResolvedEnergyGroupConfig::legacy(),
            l_max: 3,
            jobs: default_jobs(),
            library: LibrarySelection::default(),
            neutrons: true,
            stopping_dir: None,
        }
    }
}

/// Return true when `path` contains multigroup data for every id with matching group counts.
pub fn multigroup_covers_materials(
    path: &Path,
    material_ids: &[u16],
    cfg: &MultigroupBuildConfig,
) -> Result<bool> {
    if !path.is_file() {
        return Ok(false);
    }
    // Ids and meshes only: decoding every matrix to answer this cost a 1D run
    // 37 s and 6.7 GB on the 79-material library, twice.
    let loaded = crate::hdf5::read_multigroup_headers(path)?;
    if loaded.is_empty() {
        return Ok(false);
    }
    let eg = &cfg.energy_groups;
    for material in &loaded {
        if material.n_h() != eg.expected_n_h()
            || material.n_e() != eg.expected_n_e()
            || material.n_g() != eg.expected_n_g()
            // Neutron block reuses the hadron mesh; a library without it (legacy
            // n_n() == 0) is stale and must be rebuilt.
            || material.n_n() != eg.expected_n_n()
            // So do the helium blocks (schema 2); a schema-1 library is stale.
            || material.n_alpha() != eg.expected_n_h()
            || material.n_he3() != eg.expected_n_h()
            // And the deuteron / triton blocks (schema 3).
            || material.n_deuteron() != eg.expected_n_h()
            || material.n_triton() != eg.expected_n_h()
        {
            return Ok(false);
        }
    }
    Ok(material_ids
        .iter()
        .all(|id| loaded.iter().any(|m| m.material_id == *id)))
}

/// Reconstruct the energy-group configuration that reproduces an existing library's
/// mesh exactly, from the group bounds stored in the file.
///
/// Every block is built as a log-uniform mesh over `[e_min, e_max]`, and the bounds
/// are stored high → low, so `(bounds[0], bounds[last], len - 1)` recovers the
/// generating spec. Setting `e_max_mev` explicitly makes the rebuild ignore spectrum
/// caps — which is the point: adding one material must not regrid the others.
///
/// Returns `None` when the file is absent, empty, or has an unreadable/degenerate
/// mesh; the caller then falls back to the configured defaults.
pub fn energy_groups_from_library(path: &Path) -> Option<EnergyGroupConfig> {
    use crate::multigroup::energy_spec::EnergyGroupSpec;

    let loaded = crate::hdf5::read_multigroup_headers(path).ok()?;
    let m = loaded.first()?;
    // eV in the file, MeV in the spec.
    let spec = |bounds: &[f64]| -> Option<EnergyGroupSpec> {
        let (hi, lo) = (*bounds.first()?, *bounds.last()?);
        let n = bounds.len().checked_sub(1)?;
        if n == 0 || !(hi > lo) || lo <= 0.0 {
            return None;
        }
        Some(EnergyGroupSpec::log_uniform(
            lo / 1.0e6,
            Some(hi / 1.0e6),
            n,
        ))
    };
    // The neutron mesh is not log-uniform; it is read back as given. A
    // library that predates the separate neutron mesh (neutron bounds equal to
    // the hadron ones) gets the current default instead, which regrids it.
    let neutron = (m.group_bounds_neutron.len() >= 2
        && m.group_bounds_neutron != m.group_bounds_hadron)
        .then(|| EnergyGroupSpec::Explicit {
            bounds_mev: m.group_bounds_neutron.iter().map(|e| e / 1.0e6).collect(),
        });
    Some(EnergyGroupConfig {
        hadron: spec(&m.group_bounds_hadron),
        electron: spec(&m.group_bounds_e),
        photon: spec(&m.group_bounds_g),
        neutron,
    })
}

/// Ensure every id in `material_ids` has coupled multigroup data in
/// `out/multigroup_coupled.h5`, building the missing ones on demand.
///
/// This is the entry point for "a run needs a material the library doesn't have"
/// (e.g. the user builds an argon sphere in the viewer). It differs from
/// [`ensure_multigroup_libraries_for_ids`] in one important way: the rebuild
/// **preserves the existing library's energy mesh**, reconstructed from its stored
/// group bounds, instead of re-deriving it from the caller's spectrum caps.
///
/// That matters because [`multigroup_covers_materials`] compares group *counts*, not
/// bounds. `data/processed` was built with a 50.1 MeV hadron top and
/// `data/processed/jendl-5` with 2 GeV — both 100 groups. Rebuilding the union under
/// default caps would silently regrid every material already in the file from
/// 50.1 MeV to 2 GeV while still passing the coverage check, changing results for
/// materials the user never touched.
///
/// The file is rewritten wholesale by `build_multigroup`, so the new library is built
/// into a temporary directory and renamed into place — a concurrent run can never read
/// a half-written HDF5.
/// Does the library at `dir` carry `expected` in its `data_version.toml` stamp?
///
/// Gates whether already-built materials may be REUSED in an incremental build.
/// A stamp mismatch means the tables were produced by different cross-section
/// code than this binary carries, so mixing them with freshly built ones would
/// leave the library internally inconsistent — e.g. some materials with the
/// hadron→photon block and some without, which no downstream check can see.
/// `None` expected (an unstamped build) is treated as "cannot verify", so the
/// safe full rebuild is taken.
fn stamp_allows_reuse(dir: &Path, expected: Option<&str>) -> bool {
    let Some(expected) = expected else {
        return false;
    };
    let Ok(text) = std::fs::read_to_string(dir.join("data_version.toml")) else {
        // No stamp at all: provenance unknown, so don't reuse.
        return false;
    };
    text.lines()
        .filter_map(|l| l.split_once('='))
        .find(|(k, _)| k.trim() == "xs_source_version")
        .map(|(_, v)| v.trim().trim_matches('"') == expected)
        .unwrap_or(false)
}

pub fn ensure_multigroup_materials_present(
    repo: &Path,
    material_ids: &[u16],
    out: &Path,
) -> Result<()> {
    ensure_multigroup_materials_present_stamped(repo, material_ids, out, None)
}

/// As [`ensure_multigroup_materials_present`], but told which cross-section
/// version the caller's binary was built with, so already-present materials can
/// be reused instead of rebuilt when the stamp matches.
pub fn ensure_multigroup_materials_present_stamped(
    repo: &Path,
    material_ids: &[u16],
    out: &Path,
    expected_xs_version: Option<&str>,
) -> Result<()> {
    let path = out.join("multigroup_coupled.h5");
    // Preserve the installed mesh; fall back to the defaults for a first build.
    let energy_groups = energy_groups_from_library(&path).unwrap_or_default();
    let cfg = MultigroupBuildConfig::from_energy_groups(
        out.to_path_buf(),
        &energy_groups,
        SpectrumEnergyCaps::default(),
        3,
        default_jobs(),
    );
    if multigroup_covers_materials(&path, material_ids, &cfg)? {
        return Ok(());
    }

    let missing: Vec<u16> = {
        let present = crate::hdf5::read_multigroup_headers(&path).unwrap_or_default();
        material_ids
            .iter()
            .copied()
            .filter(|id| !present.iter().any(|m| m.material_id == *id))
            .collect()
    };

    // In a deployed runtime the raw nuclear data isn't present, so the build can't run.
    // Say so loudly — `MultigroupXs::matrices` will otherwise silently substitute the
    // default material's cross sections for these ids.
    if !crate::evaluated::synthesis_inputs_available(repo) {
        eprintln!(
            "srtc: WARNING material(s) {missing:?} are missing from {} and cannot be built \
             (nuclear-data inputs unavailable); the multigroup engine will SUBSTITUTE the \
             default material's cross sections for them",
            path.display()
        );
        return Ok(());
    }

    // Mesh-compatible materials already in the file. The file is rewritten
    // wholesale, so these have to come along either way; the only question is
    // whether they are REUSED verbatim or rebuilt from the evaluations.
    let eg = &cfg.energy_groups;
    // Headers only: which materials, on which mesh. The matrices are copied
    // one at a time by the build, never all held at once.
    let existing: Vec<MultigroupMatrices> = crate::hdf5::read_multigroup_headers(&path)
        .unwrap_or_default()
        .into_iter()
        .filter(|m| {
            m.n_h() == eg.expected_n_h()
                && m.n_e() == eg.expected_n_e()
                && m.n_g() == eg.expected_n_g()
        })
        .collect();
    // A schema-1 material (no helium blocks) cannot sit verbatim beside
    // schema-2 ones: it must be rebuilt, never reused — and never dropped.
    let all_have_helium = existing.iter().all(|m| {
        m.n_alpha() == eg.expected_n_h()
            && m.n_he3() == eg.expected_n_h()
            && m.n_deuteron() == eg.expected_n_h()
            && m.n_triton() == eg.expected_n_h()
    });

    // Reuse only when the stamp says the existing tables came from THIS
    // cross-section code. Otherwise rebuild them too, so a library that predates
    // a physics change is brought fully up to date rather than left half-old.
    let reuse_ok = stamp_allows_reuse(out, expected_xs_version) && all_have_helium;
    let (build_ids, reuse): (Vec<u16>, Vec<u16>) = if reuse_ok {
        let mut ids = missing.clone();
        ids.sort_unstable();
        ids.dedup();
        (ids, existing.iter().map(|m| m.material_id).collect())
    } else {
        let mut ids: Vec<u16> = material_ids.to_vec();
        for m in &existing {
            if !ids.contains(&m.material_id) {
                ids.push(m.material_id);
            }
        }
        ids.sort_unstable();
        ids.dedup();
        (ids, Vec::new())
    };
    let total = build_ids.len() + reuse.len();

    if reuse_ok {
        eprintln!(
            "srtc: material(s) {missing:?} not in {}; building {} new material(s) \
             and reusing {} (preserving the installed energy mesh) ...",
            path.display(),
            build_ids.len(),
            reuse.len(),
        );
    } else {
        eprintln!(
            "srtc: material(s) {missing:?} not in {}; the library's cross-section \
             stamp does not match this binary, so rebuilding all {} material(s) \
             (preserving the installed energy mesh) ...",
            path.display(),
            build_ids.len(),
        );
    }

    // Build beside the target, then rename: readers never see a partial file.
    let staging = out.join(".multigroup_build");
    std::fs::create_dir_all(&staging)
        .with_context(|| format!("creating multigroup staging dir {}", staging.display()))?;
    let mut staged_cfg = cfg.clone();
    staged_cfg.out = staging.clone();
    // Stopping tables live next to the real library, not in the staging dir.
    staged_cfg.stopping_dir = Some(out.to_path_buf());
    let build = build_multigroup_incremental(
        repo,
        &build_ids,
        Some(MultigroupReuse {
            from: &path,
            ids: &reuse,
        }),
        &staged_cfg,
    );
    let staged_file = staging.join("multigroup_coupled.h5");
    let result = build.and_then(|_| {
        std::fs::rename(&staged_file, &path).with_context(|| {
            format!(
                "installing rebuilt multigroup library {} -> {}",
                staged_file.display(),
                path.display()
            )
        })
    });
    let _ = std::fs::remove_dir_all(&staging);
    result?;

    eprintln!(
        "srtc: multigroup library ready at {} ({total} material(s))",
        path.display(),
    );
    Ok(())
}

/// Build coupled multigroup tables when missing or stale for the run materials.
pub fn ensure_multigroup_libraries_for_ids(
    repo: &Path,
    material_ids: &[u16],
    out: &Path,
    groups: Option<&EnergyGroupConfig>,
    spectrum_caps: SpectrumEnergyCaps,
) -> Result<()> {
    // An existing library keeps its own mesh. A run without an explicit group
    // structure used to size the mesh to ITS source spectrum (a 100 MeV test
    // beam asked for a 100.1 MeV hadron top), find the 1 keV–2 GeV library
    // "not covering" that, and rewrite every material onto the smaller mesh —
    // judged compatible by group COUNT alone. That silently removed every proton
    // group above 100 MeV from the shared library on 2026-11-27 (deep-proton
    // adjoint 0.002 of Geant4). Only an explicit mesh may change it.
    if groups.is_none() && out.join("multigroup_coupled.h5").is_file() {
        let _ = spectrum_caps;
        return ensure_multigroup_materials_present(repo, material_ids, out);
    }
    let energy_groups = groups.cloned().unwrap_or_default();
    let cfg = MultigroupBuildConfig::from_energy_groups(
        out.to_path_buf(),
        &energy_groups,
        spectrum_caps,
        3,
        default_jobs(),
    );
    let path = out.join("multigroup_coupled.h5");
    if multigroup_covers_materials(&path, material_ids, &cfg)? {
        eprintln!(
            "srtc: multigroup fast lookup ready at {} ({} material(s), {} hadron / {} photon / {} electron groups)",
            path.display(),
            material_ids.len(),
            cfg.energy_groups.expected_n_h(),
            cfg.energy_groups.expected_n_g(),
            cfg.energy_groups.expected_n_e(),
        );
        return Ok(());
    }

    // The multigroup table doesn't cover a requested material. In a source checkout we
    // rebuild it from JENDL; in a deployed runtime the raw data isn't present, so the
    // run that needs it is refused downstream (`srtc mc3d` names the material).
    if !crate::evaluated::synthesis_inputs_available(repo) {
        eprintln!(
            "srtc: multigroup lookup at {} does not cover material(s) {:?} and cannot be rebuilt \
             at runtime (nuclear-data inputs unavailable); a run that uses them will be \
             refused — build them into the library on a source checkout",
            path.display(),
            material_ids
        );
        return Ok(());
    }
    // Rebuild the UNION of requested + already-present (mesh-compatible) materials,
    // so a run that needs e.g. Fe doesn't clobber the Al/Si tables another run or
    // test relies on (the file is fully rewritten by build_multigroup).
    let mut union_ids: Vec<u16> = material_ids.to_vec();
    if path.is_file() {
        if let Ok(loaded) = crate::hdf5::read_multigroup_headers(&path) {
            let eg = &cfg.energy_groups;
            for m in &loaded {
                if m.n_h() == eg.expected_n_h()
                    && m.n_e() == eg.expected_n_e()
                    && m.n_g() == eg.expected_n_g()
                    && m.n_n() == eg.expected_n_n()
                    && !union_ids.contains(&m.material_id)
                {
                    union_ids.push(m.material_id);
                }
            }
        }
    }
    union_ids.sort_unstable();
    eprintln!(
        "srtc: building multigroup fast lookup from JENDL for {} material(s) ...",
        union_ids.len()
    );
    build_multigroup(repo, &union_ids, &cfg)?;
    eprintln!(
        "srtc: multigroup fast lookup ready at {} ({} material(s), {} hadron / {} photon / {} electron groups)",
        path.display(),
        material_ids.len(),
        cfg.energy_groups.expected_n_h(),
        cfg.energy_groups.expected_n_g(),
        cfg.energy_groups.expected_n_e(),
    );
    Ok(())
}

/// Build coupled multigroup matrices for `material_ids` and write the optional
/// `multigroup_coupled.h5` file under `cfg.out`.
pub fn build_multigroup(
    repo: &Path,
    material_ids: &[u16],
    cfg: &MultigroupBuildConfig,
) -> Result<Vec<u16>> {
    build_multigroup_incremental(repo, material_ids, None, cfg)
}

/// Materials to carry over verbatim from an existing `multigroup_coupled.h5`.
/// They are copied one at a time, so a merge never holds the old library in
/// memory.
#[derive(Debug, Clone, Copy)]
pub struct MultigroupReuse<'a> {
    pub from: &'a Path,
    pub ids: &'a [u16],
}

/// Build only `material_ids`, then write them out together with `reuse`.
/// Returns the material ids written, in file order.
///
/// Adding one material used to cost a rebuild of every material already in the
/// library — 71 s for a 13-material library on this machine, and growing with
/// each one added, because `build_multigroup` collapses the ENDF evaluations for
/// the whole union. That is the wrong shape for user-defined materials, which is
/// exactly when a new material shows up.
///
/// `reuse` entries are carried over **verbatim**, so the caller must have
/// checked two things first: that they share this build's group mesh, and that
/// they were produced by the same cross-section code (the `data_version.toml`
/// stamp). Mixing tables from two versions of the physics would give a library
/// that is internally inconsistent in a way nothing downstream can detect —
/// see `ensure_multigroup_materials_present`, which does both checks.
pub fn build_multigroup_incremental(
    repo: &Path,
    material_ids: &[u16],
    reuse: Option<MultigroupReuse<'_>>,
    cfg: &MultigroupBuildConfig,
) -> Result<Vec<u16>> {
    let compendium_dir = repo.join("data/compendium");
    let (materials, elements) = load_compendium(
        &compendium_dir.join("materials.csv"),
        &compendium_dir.join("material_elements.csv"),
    )?;
    let catalog = EndfCatalog::for_selection(repo, cfg.library).with_neutrons(cfg.neutrons);
    eprintln!(
        "srtc-data: using nuclear data library: {}{}",
        cfg.library.label(),
        if cfg.neutrons {
            ""
        } else {
            " (charged particles only: neutron data omitted)"
        }
    );

    // Stopping powers from the database (`crate::stopping_db`): the compendium
    // curve for a compendium id, Bragg additivity over the element tables for a
    // user-defined material. Never read back from a previously built
    // em_stopping.h5, and never derived from aluminium.
    let stopping_rows =
        crate::stopping_db::stopping_rows_for_ids(repo, &materials, &elements, material_ids)
            .with_context(|| "loading stopping powers for the multigroup build")?;
    let stopping = ElectronStoppingLookup::from_stopping_rows(&stopping_rows);
    let hadron_stopping = HadronStoppingLookup::from_stopping_rows(&stopping_rows);
    // ASTAR alpha curves for the helium blocks (³He reads them at equal velocity).
    let alpha_stopping = HadronStoppingLookup::for_particle(&stopping_rows, "alpha");
    // Geant4 ion tables for helium nuclear removal and production — the same
    // database the 1D library's `alpha_*_g4ion` / `he3_*_g4ion` rows come from.
    let ion_db = crate::ion_frag::IonFrag::load(repo)
        .with_context(|| "loading the ion reaction tables for the light-ion blocks")?;
    // Geant4 proton tables above 200 MeV, for proton → light-ion production
    // (the pointwise library's `_g4he` channel reads the same rows).
    let hadron_he = crate::hadron_he::HadronHe::load(repo)
        .with_context(|| "loading the high-energy hadron tables for p → light-ion production")?;

    let caps = cfg.energy_groups.spectrum_caps;
    let gs_e = cfg.energy_groups.electron.to_group_structure(
        ParticleGroupKind::Electron,
        caps.for_particle_group(ParticleGroupKind::Electron),
    )?;
    let gs_g = cfg.energy_groups.photon.to_group_structure(
        ParticleGroupKind::Photon,
        caps.for_particle_group(ParticleGroupKind::Photon),
    )?;
    let gs_h = cfg.energy_groups.hadron.to_group_structure(
        ParticleGroupKind::Hadron,
        caps.for_particle_group(ParticleGroupKind::Hadron),
    )?;
    let gs_n = cfg.energy_groups.neutron.to_group_structure(
        ParticleGroupKind::Hadron,
        caps.for_particle_group(ParticleGroupKind::Hadron),
    )?;

    // Each material's coupled matrices are fully independent, so build them in
    // parallel across a fixed Rayon pool — one batch of `jobs` materials at a
    // time, each batch written to disk and dropped before the next starts.
    // Holding every material until one final write cost ~260 MB per material
    // (20.6 GB for the 79-material standard library; the 411-material full
    // library could not be built on any ordinary machine). Batches are mapped
    // in input order, so the file — and every numeric value — is identical
    // for any `cfg.jobs` with the same batch boundaries (determinism of the
    // values does not depend on them at all).
    let jobs = cfg.jobs.max(1);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(jobs)
        .build()
        .context("building rayon thread pool for multigroup generation")?;

    std::fs::create_dir_all(&cfg.out).with_context(|| format!("creating {}", cfg.out.display()))?;
    let path = cfg.out.join("multigroup_coupled.h5");
    // Written beside the target and renamed over it: the reuse source is
    // usually this same file, and a reader must never see half a library.
    let partial = cfg.out.join("multigroup_coupled.h5.partial");
    let writer = MultigroupWriter::create(&partial)?;
    let mut written: Vec<u16> = Vec::new();

    let mut ids: Vec<u16> = material_ids.to_vec();
    ids.sort_unstable();
    ids.dedup();
    let started = std::time::Instant::now();
    for (k, batch) in ids.chunks(jobs).enumerate() {
        let built: Vec<Option<MultigroupMatrices>> = pool.install(|| {
            batch
                .par_iter()
                .map(|&material_id| {
                    build_one_material(
                        material_id,
                        &materials,
                        &elements,
                        &catalog,
                        &gs_e,
                        &gs_g,
                        &gs_h,
                        &gs_n,
                        &stopping,
                        &hadron_stopping,
                        &alpha_stopping,
                        &ion_db,
                        &hadron_he,
                        cfg.l_max,
                    )
                })
                .collect::<Result<Vec<_>>>()
        })?;
        for m in built.into_iter().flatten() {
            writer.write(&m)?;
            written.push(m.material_id);
        }
        if ids.len() > jobs {
            eprintln!(
                "srtc-data: multigroup batch {}/{}: {} of {} material(s) built ({:.0} s)",
                k + 1,
                ids.len().div_ceil(jobs),
                written.len(),
                ids.len(),
                started.elapsed().as_secs_f64()
            );
        }
    }
    let n_built = written.len();

    // Carry the reused tables in, one at a time, skipping any the build just
    // produced (a caller that lists an id in both wins with the freshly built one).
    if let Some(r) = reuse {
        let mut carry: Vec<u16> = r
            .ids
            .iter()
            .copied()
            .filter(|id| !written.contains(id))
            .collect();
        carry.sort_unstable();
        carry.dedup();
        written.extend(writer.copy_from(r.from, &carry)?);
    }
    drop(writer);
    std::fs::rename(&partial, &path)
        .with_context(|| format!("installing {} -> {}", partial.display(), path.display()))?;

    if written.len() == n_built {
        eprintln!(
            "srtc-data: wrote {} coupled multigroup material(s) to {}",
            written.len(),
            path.display()
        );
    } else {
        eprintln!(
            "srtc-data: wrote {} coupled multigroup material(s) to {} ({n_built} built, \
             {} reused)",
            written.len(),
            path.display(),
            written.len() - n_built,
        );
    }
    Ok(written)
}

/// Build the coupled matrices for a single material, or `None` if the material
/// is unknown or has no element fractions (skipped with a warning). Pure and
/// side-effect-free except for stderr diagnostics, so it is safe to run many
/// of these concurrently.
#[allow(clippy::too_many_arguments)]
fn build_one_material(
    material_id: u16,
    materials: &[crate::types::CompendiumMaterial],
    elements: &[ElementFraction],
    catalog: &EndfCatalog,
    gs_e: &GroupStructure,
    gs_g: &GroupStructure,
    gs_h: &GroupStructure,
    gs_n: &GroupStructure,
    stopping: &ElectronStoppingLookup,
    hadron_stopping: &HadronStoppingLookup,
    alpha_stopping: &HadronStoppingLookup,
    ion_db: &crate::ion_frag::IonFrag,
    hadron_he: &crate::hadron_he::HadronHe,
    l_max: usize,
) -> Result<Option<MultigroupMatrices>> {
    if !materials.iter().any(|m| m.id == material_id) {
        eprintln!("srtc-data: skipping unknown material id {material_id}");
        return Ok(None);
    }
    let fractions: Vec<&ElementFraction> = elements
        .iter()
        .filter(|e| e.material_id == material_id)
        .collect();
    if fractions.is_empty() {
        eprintln!("srtc-data: material {material_id} has no element fractions; skipping");
        return Ok(None);
    }

    let g_xs = photon_group_xs(catalog, &fractions, gs_g)
        .with_context(|| format!("photon mixing for material {material_id}"))?;
    // Lowest photon energy on the mesh — the same bound `matrices.rs` spreads
    // the bremsstrahlung block down to.
    let k_min_ev = gs_g.bounds_ev[gs_g.n_groups()].max(1.0);
    let e_xs = electron_group_xs(catalog, &fractions, gs_e, material_id, stopping, k_min_ev)
        .with_context(|| format!("electron mixing for material {material_id}"))?;
    // Proton block: real proton nuclear XS (elastic MT2 + nonelastic MT5), no
    // longer the neutron-XS proxy. The neutron block gets its own neutron XS in
    // Phase 1b-ii; cross-block p→n production is Phase 2.
    let mut h_xs = proton_group_xs(catalog, &fractions, gs_h)
        .with_context(|| format!("proton mixing for material {material_id}"))?;
    // Add proton CSDA stopping to the hadron block. At < 100 MeV, ionization
    // (σ = S/ΔE) exceeds nuclear reactions by ~100×; without it, protons never
    // interact and show 100% sphere-exit fraction regardless of shield thickness.
    let proton_points = hadron_stopping.material_points(material_id).unwrap_or(&[]);
    // Should be unreachable: `stopping_db::stopping_rows_for_ids` builds every
    // material (user ones by Bragg additivity) or fails the build. Kept as a
    // loud guard, because an empty table means zero CSDA slowdown — protons and
    // electrons that never lose energy by ionization — in a library that would
    // still report `adjoint_ready`.
    if proton_points.is_empty() {
        eprintln!(
            "srtc-data: WARNING material {material_id} has no NIST stopping data — its \
             multigroup tables will have ZERO ionization slowdown for protons and \
             electrons. Dose from this material will be wrong."
        );
    }
    h_xs.csda = electron_slowdown_groups(gs_h, proton_points);

    // Neutron block on its own mesh (`gs_n`, down to thermal): neutron nuclear
    // XS with NO stopping (neutral).
    let mut n_xs = neutron_group_xs(catalog, &fractions, gs_n)
        .with_context(|| format!("neutron mixing for material {material_id}"))?;
    n_xs.csda = vec![0.0; gs_n.n_groups()];
    // Above the evaluated 200 MeV top every hadron production table and the
    // non-elastic cross section come from the Geant4 tables
    // (`multigroup::g4_region`), as the light-ion production already did.
    let g4_p = hadron_he.material_rows("proton", material_id, "mg", &fractions);
    let g4_n = hadron_he.material_rows("neutron", material_id, "mg", &fractions);
    // Non-elastic cross section above the evaluated top from the Geant4 tables,
    // the same σ their production multiplicities are per reaction of. Until
    // 2026-12 every MF3 cross section held its 200 MeV value flat to 2 GeV.
    // (Elastic still does: the tables carry no elastic cross section.)
    {
        let mean_mass = 1.0
            / fractions
                .iter()
                .map(|f| f.weight_fraction / crate::element_atomic_mass(f.z))
                .sum::<f64>()
                .max(f64::MIN_POSITIVE);
        let to_cm2_g = 1.0e-24 * 6.022_140_76e23 / mean_mass;
        for g in 0..gs_h.n_groups() {
            if !crate::multigroup::g4_region::above_top(gs_h, g) {
                continue;
            }
            let e_mev = gs_h.midpoint_energy(g) / 1.0e6;
            h_xs.inelastic[g] = crate::multigroup::g4_region::sigma_barn(&g4_p, e_mev) * to_cm2_g;
        }
        for g in 0..gs_n.n_groups() {
            if !crate::multigroup::g4_region::above_top(gs_n, g) {
                continue;
            }
            let e_mev = gs_n.midpoint_energy(g) / 1.0e6;
            n_xs.inelastic[g] = crate::multigroup::g4_region::sigma_barn(&g4_n, e_mev) * to_cm2_g;
        }
    }
    let xi = neutron_log_decrement(&fractions);

    // Phase 2: proton→neutron (p,xn) production from the proton MF6 MT5 evaluation,
    // feeding the cross-block source into the neutron block.
    let pn = proton_neutron_production(catalog, &fractions, gs_h, gs_n, Some(&g4_p))
        .with_context(|| format!("p→n production for material {material_id}"))?;
    // (p,xp): the secondary protons a non-elastic reaction leaves, replacing
    // the legacy "primary survives one group down".
    let pp =
        crate::multigroup::mixing::proton_proton_production(catalog, &fractions, gs_h, Some(&g4_p))
            .with_context(|| format!("p→p production for material {material_id}"))?;
    // Phase-2 completion: the n→p RETURN channel from the neutron sublibrary
    // (MF6 MT5 ZAP=1001 ≥20 MeV + MF3 MT103 kinematic first cut below).
    let np = crate::multigroup::mixing::neutron_proton_production(
        catalog,
        &fractions,
        gs_n,
        gs_h,
        Some(&g4_n),
    )
    .with_context(|| format!("n→p production for material {material_id}"))?;

    // Hadron → photon prompt de-excitation γ (MF6 MT5 ZAP=0), for both the proton
    // and the neutron block. This is the channel that was structurally missing:
    // with it absent, `T[p→γ]` and the nonelastic part of `T[n→γ]` were exactly
    // zero in every material of every library, so a proton or neutron source
    // produced no photons at all (PHITS: 0.18 γ per 100 MeV source proton).
    let pg = crate::multigroup::mixing::hadron_photon_production(
        catalog,
        &fractions,
        gs_h,
        gs_g,
        "p",
        Some(&g4_p),
    )
    .with_context(|| format!("p→γ production for material {material_id}"))?;
    let ng = crate::multigroup::mixing::hadron_photon_production(
        catalog,
        &fractions,
        gs_n,
        gs_g,
        "n",
        Some(&g4_n),
    )
    .with_context(|| format!("n→γ production for material {material_id}"))?;
    // (n,xn) multiplicity ν and its emission spectrum, from the neutron MF6 MT5
    // ZAP=1 product. Without it the neutron block emitted exactly one neutron
    // per nonelastic reaction regardless of energy.
    let nn_mult = crate::multigroup::mixing::neutron_multiplicity_production(
        catalog,
        &fractions,
        gs_n,
        Some(&g4_n),
    )
    .with_context(|| format!("(n,xn) multiplicity for material {material_id}"))?;
    // Elastic / non-elastic / n→p secondaries from the evaluated channels, the
    // same rows the pointwise library writes (`neutron_channels`).
    let n_channels = {
        let material = materials
            .iter()
            .find(|m| m.id == material_id)
            .expect("checked above");
        let label = crate::synthesize::material_label(material);
        let r = crate::evaluated::hadronic_projectile_rows(
            catalog, material, &fractions, &label, "neutron", hadron_he,
        )
        .with_context(|| format!("evaluated neutron channels for material {material_id}"))?;
        let mut reactions = r.evaluated_reactions;
        reactions.extend(r.high_energy_reactions);
        let mut products = r.products;
        products.extend(
            crate::synthesize::default_products_for_channels(&reactions)
                .into_iter()
                .filter(|row| !r.evaluated_channels.contains(&row.channel)),
        );
        let photons =
            crate::multigroup::neutron_channels::photon_channels(catalog, &fractions, &label, gs_g)
                .with_context(|| format!("neutron photon channels for material {material_id}"))?;
        crate::multigroup::neutron_channels::collapse(
            &reactions,
            &products,
            &r.yields,
            &r.spectra,
            gs_n,
            gs_h,
            &photons,
            gs_g.n_groups(),
        )
    };
    if !pg.is_active() {
        eprintln!(
            "srtc-data: material {material_id} has no proton→γ production data \
             (no MF6 MT5 ZAP=0 in its proton evaluations) — proton runs in this \
             material will produce no de-excitation photons"
        );
    }

    // Helium blocks (schema 2): ASTAR stopping and the Geant4 ion tables.
    let alpha_points = alpha_stopping.material_points(material_id).unwrap_or(&[]);
    if alpha_points.is_empty() {
        anyhow::bail!(
            "material {material_id} has no ASTAR alpha stopping in the stopping database — \
             its helium blocks cannot be built (no curve is borrowed from another particle \
             or material)"
        );
    }
    // Light-ion blocks: ⁴He / ³He on the ASTAR curve, d / t on the PSTAR
    // proton curve at equal E/A (schema 3), nuclear data from the ion tables.
    use crate::multigroup::helium::{ion_block_data, proton_light_ion_production, Helium};
    let block_of = |sp: Helium| {
        ion_block_data(
            ion_db,
            sp,
            material_id,
            &fractions,
            gs_h,
            gs_n,
            gs_g,
            alpha_points,
            proton_points,
        )
    };
    let he_alpha = block_of(Helium::Alpha);
    let he_he3 = block_of(Helium::He3);
    let ion_d = block_of(Helium::Deuteron);
    let ion_t = block_of(Helium::Triton);
    // Proton → light-ion production (JENDL-5 MF6 MT5 ≤ 200 MeV, Geant4 above).
    let p_ion = |sp: Helium| {
        proton_light_ion_production(catalog, Some(hadron_he), material_id, &fractions, gs_h, sp)
            .with_context(|| format!("p→{} production for material {material_id}", sp.tag()))
    };
    let (p_alpha, p_he3, p_d, p_t) = (
        p_ion(Helium::Alpha)?,
        p_ion(Helium::He3)?,
        p_ion(Helium::Deuteron)?,
        p_ion(Helium::Triton)?,
    );
    // Neutron → light-ion production (the same sources, neutron projectile).
    let n_ion = |sp: Helium| {
        crate::multigroup::helium::neutron_light_ion_production(
            catalog,
            Some(hadron_he),
            material_id,
            &fractions,
            gs_n,
            gs_h,
            sp,
        )
        .with_context(|| format!("n→{} production for material {material_id}", sp.tag()))
    };
    let (n_alpha, n_he3, n_d, n_t) = (
        n_ion(Helium::Alpha)?,
        n_ion(Helium::He3)?,
        n_ion(Helium::Deuteron)?,
        n_ion(Helium::Triton)?,
    );
    fn ion_block(d: &crate::multigroup::helium::IonBlockData) -> IonBlock<'_> {
        IonBlock {
            gs: &d.gs,
            xs: &d.xs,
            to_proton: Some(&d.to_proton),
            to_neutron: Some(&d.to_neutron),
            to_alpha: Some(&d.to_alpha),
            to_he3: Some(&d.to_he3),
            to_deuteron: Some(&d.to_deuteron),
            to_triton: Some(&d.to_triton),
            to_photon: Some(&d.to_photon),
            local_mev: Some(&d.local_mev),
        }
    }

    let coupled = build_coupled(
        material_id,
        gs_e,
        gs_g,
        gs_h,
        &e_xs,
        &g_xs,
        &h_xs,
        Some(&pg),
        Some(NeutronBlock {
            gs_n,
            n_xs: &n_xs,
            xi,
            np: Some(&np),
            pn: Some(&pn),
            pp: Some(&pp),
            ng: Some(&ng),
            nn: Some(&nn_mult),
            channels: Some(&n_channels),
        }),
        Some(HeliumBlocks {
            alpha: ion_block(&he_alpha),
            he3: ion_block(&he_he3),
            deuteron: Some(ion_block(&ion_d)),
            triton: Some(ion_block(&ion_t)),
            from_proton: Some(ProtonIonProduction {
                to_alpha: Some(&p_alpha),
                to_he3: Some(&p_he3),
                to_deuteron: Some(&p_d),
                to_triton: Some(&p_t),
            }),
            from_neutron: Some(ProtonIonProduction {
                to_alpha: Some(&n_alpha),
                to_he3: Some(&n_he3),
                to_deuteron: Some(&n_d),
                to_triton: Some(&n_t),
            }),
        }),
        l_max,
    );

    // Self-consistency gate at build time.
    let report = verify_transfer_matrix(&coupled);
    if !report.all_ok() {
        eprintln!(
            "srtc-data: WARNING material {material_id} verification: budget_ok={} mu_ok={} adj_ok={} recip_ok={} annihilation_ok={} (excess={:.3e}, worst_mu={:.3})",
            report.scatter_budget_ok,
            report.mu_bar_in_range,
            report.adjoint_is_transpose,
            report.reciprocity_sum_rule_ok,
            report.annihilation_ok,
            report.max_budget_excess,
            report.worst_mu_bar,
        );
    }

    Ok(Some(coupled.to_multigroup()))
}
