//! Response kernels: transport run once, exported as the operator it is.
//!
//! # Why this exists
//!
//! A mission analysis wants the environment evaluated at every point of a
//! trajectory — 100 000+ samples for a year at one-minute cadence. Measured on
//! this code, a 21-depth proton curve is about five seconds, so re-running
//! transport per point is roughly **six days**. That is not a tuning problem;
//! it is the wrong shape.
//!
//! Transport is **linear in the source spectrum**: a history born in source bin
//! `i` knows nothing about the other bins. So a run that keeps its tallies
//! separated by birth bin is not one answer, it is the operator that produces
//! every answer:
//!
//! ```text
//! rate(depth) = <sigma, R[depth] · S> = <R[depth]^T · sigma, S> = <K, S>
//! ```
//!
//! `K` is a vector over source energy, and collapsing `R` to it costs one
//! matvec **per response** — not per trajectory point. After that a point is a
//! dot product and the whole orbit is one matrix multiply. Six days becomes
//! well under a second, behind a build measured in minutes.
//!
//! # The two legs are different objects
//!
//! **Protons** need a real matrix. The 1D Monte Carlo makes nuclear secondaries
//! and straggles energy, so one source bin feeds many exit bins.
//!
//! **Ions** need only a transmission table. With no fragment production an ion
//! merely slows and depletes, so one characteristic in is exactly one
//! characteristic out and the operator is diagonal in a transformed coordinate.
//! Per (species, depth, entry energy) the whole answer is an exit energy and a
//! surviving fraction — exact, far smaller, and with no output binning baked
//! in, so the LET axis can be rebinned (or recomputed in a different detector
//! material) without re-transporting.
//!
//! If fragment production is ever added that stops being true, which is why the
//! file records the assumption rather than leaving it implicit.

use std::path::Path;

use anyhow::{Context, Result};

use crate::physics::PhysicsTables;
use crate::raytrace::hi_depth::HiEngine;
use crate::raytrace::MaterialSegment;
use crate::transport::{ProtonResponse, TransportEngine};

/// What one heavy-ion species does to one entry energy at one depth.
#[derive(Debug, Clone)]
pub struct IonDepthRow {
    pub depth_g_cm2: f64,
    /// Index into [`ResponseKernel::ion_names`].
    pub species: usize,
    pub entry_energy_mev: f64,
    pub exit_energy_mev: f64,
    pub survival: f64,
    pub exit_let_si_kev_um: f64,
}

/// Both legs of a response kernel, ready to write.
#[derive(Debug, Clone)]
pub struct ResponseKernel {
    pub depths_g_cm2: Vec<f64>,
    pub shield_material: String,
    pub detector_material: String,
    /// One per depth, in `depths_g_cm2` order. Empty when no proton source.
    pub proton: Vec<ProtonResponse>,
    pub ion_names: Vec<String>,
    pub ion_z: Vec<u8>,
    pub ion_a: Vec<u16>,
    pub ion_rows: Vec<IonDepthRow>,
    pub ion_min_energy_mev_per_nucleon: f64,
    pub histories_per_bin: u64,
    pub seed: u64,
    /// How the heavy-ion environment file's units were read.
    pub flux_note: String,
    pub command: String,
}

/// Build the proton half at every depth.
pub fn proton_kernel(
    engine: &TransportEngine,
    depths_g_cm2: &[f64],
    histories_per_bin: u64,
    seed: u64,
) -> Result<Vec<ProtonResponse>> {
    depths_g_cm2
        .iter()
        .map(|&depth| {
            engine
                .proton_response(depth, histories_per_bin, seed)
                .with_context(|| format!("proton response at {depth} g/cm2"))
        })
        .collect()
}

/// Build the heavy-ion half at every depth.
///
/// Rows are emitted only for characteristics that survived above the
/// per-nucleon cut, so the table is sparse in exactly the way the physics is:
/// an ion that stopped inside the shield has no row rather than a zero one.
pub fn ion_kernel(
    hi: &HiEngine,
    material: crate::physics::MaterialKind,
    depths_g_cm2: &[f64],
) -> Result<Vec<IonDepthRow>> {
    let mut rows = Vec::new();
    for &depth in depths_g_cm2 {
        let path: Vec<MaterialSegment> = if depth > 0.0 {
            vec![MaterialSegment {
                material,
                thickness_g_cm2: depth,
            }]
        } else {
            Vec::new()
        };
        for row in hi
            .engine
            .ion_transmission(&path)
            .with_context(|| format!("ion transmission at {depth} g/cm2"))?
        {
            rows.push(IonDepthRow {
                depth_g_cm2: depth,
                species: row.ion,
                entry_energy_mev: row.entry_energy_mev,
                exit_energy_mev: row.exit_energy_mev,
                survival: row.survival,
                exit_let_si_kev_um: row.exit_let_si_kev_um,
            });
        }
    }
    Ok(rows)
}

impl ResponseKernel {
    /// Fold a proton source spectrum to dose at every depth.
    ///
    /// `source` is the integrated flux per source bin, in the order of
    /// `proton[0].energy_in_mev`. This is the whole point of the file, and it
    /// is deliberately trivial: `n_in` multiply-adds per depth.
    pub fn fold_proton_dose(&self, source: &[f64]) -> Vec<f64> {
        self.proton.iter().map(|r| r.fold_dose(source)).collect()
    }

    /// Reproduce the run the proton matrix was built from.
    ///
    /// The cheapest self-test a consumer can run before trusting the file: this
    /// must agree with a direct `dose-depth-curve` of the same environment.
    pub fn fold_reference_proton_dose(&self) -> Vec<f64> {
        self.proton
            .iter()
            .map(|r| r.fold_dose(&r.source_bin_integral))
            .collect()
    }

    pub fn write_hdf5(&self, path: impl AsRef<Path>) -> Result<()> {
        let path = path.as_ref();
        if let Some(parent) = path.parent() {
            std::fs::create_dir_all(parent).ok();
        }
        let file =
            hdf5::File::create(path).with_context(|| format!("creating {}", path.display()))?;

        write_str_attr(&file, "srtc_version", crate::provenance::git_commit())?;
        write_str_attr(&file, "command", &self.command)?;
        write_str_attr(&file, "shield_material", &self.shield_material)?;
        write_str_attr(&file, "detector_material", &self.detector_material)?;
        write_str_attr(&file, "flux_note", &self.flux_note)?;
        // Stated, not implied: an ion table is only a transmission table
        // because nothing fragments. A reader that finds this false knows the
        // heavy-ion flux at depth is a lower bound.
        write_str_attr(
            &file,
            "assumptions",
            "heavy ions: no fragment production, unrestricted LET; \
             proton matrix columns are per unit integrated source flux in the bin",
        )?;
        file.new_attr::<f64>()
            .create("ion_min_energy_mev_per_nucleon")?
            .write_scalar(&self.ion_min_energy_mev_per_nucleon)?;
        file.new_attr::<u64>()
            .create("histories_per_bin")?
            .write_scalar(&self.histories_per_bin)?;
        file.new_attr::<u64>()
            .create("seed")?
            .write_scalar(&self.seed)?;

        let axes = file.create_group("axes")?;
        axes.new_dataset_builder()
            .with_data(&self.depths_g_cm2)
            .create("depth_g_cm2")?;

        if let Some(first) = self.proton.first() {
            let n_d = self.proton.len();
            let n_i = first.energy_in_mev.len();
            let n_o = first.energy_out_edges_mev.len().saturating_sub(1);

            axes.new_dataset_builder()
                .with_data(&first.energy_in_mev)
                .create("proton_energy_in_mev")?;
            axes.new_dataset_builder()
                .with_data(&first.energy_in_edges_mev)
                .create("proton_energy_in_edges_mev")?;
            axes.new_dataset_builder()
                .with_data(&first.energy_out_edges_mev)
                .create("proton_energy_out_edges_mev")?;

            let proton = file.create_group("proton")?;
            proton
                .new_dataset_builder()
                .with_data(&flatten3(&self.proton, n_d, n_i, n_o, |r| &r.proton))
                .create("response")?;
            proton
                .new_dataset_builder()
                .with_data(&flatten3(&self.proton, n_d, n_i, n_o, |r| &r.neutron))
                .create("response_neutron")?;
            proton
                .new_dataset_builder()
                .with_data(&flatten2(&self.proton, n_d, n_i, |r| &r.dose_si_rad_day))
                .create("dose_si_rad_day")?;
            proton
                .new_dataset_builder()
                .with_data(&flatten2(&self.proton, n_d, n_i, |r| &r.rel_error))
                .create("rel_error")?;
            proton
                .new_dataset_builder()
                .with_data(&first.source_bin_integral)
                .create("reference_source")?;
        }

        if !self.ion_names.is_empty() {
            let names: Vec<hdf5::types::VarLenUnicode> = self
                .ion_names
                .iter()
                .map(|n| n.parse().unwrap_or_default())
                .collect();
            axes.new_dataset_builder()
                .with_data(&names)
                .create("ion_species")?;
            axes.new_dataset_builder()
                .with_data(&self.ion_z)
                .create("ion_z")?;
            axes.new_dataset_builder()
                .with_data(&self.ion_a)
                .create("ion_a")?;

            // A long table rather than a rectangular block: an ion that stopped
            // inside the shield has no exit energy, and a dense array would have
            // to invent one.
            let ion = file.create_group("ion")?;
            let col =
                |f: fn(&IonDepthRow) -> f64| -> Vec<f64> { self.ion_rows.iter().map(f).collect() };
            ion.new_dataset_builder()
                .with_data(&col(|r| r.depth_g_cm2))
                .create("depth_g_cm2")?;
            ion.new_dataset_builder()
                .with_data(
                    &self
                        .ion_rows
                        .iter()
                        .map(|r| r.species as u64)
                        .collect::<Vec<_>>(),
                )
                .create("species")?;
            ion.new_dataset_builder()
                .with_data(&col(|r| r.entry_energy_mev))
                .create("entry_energy_mev")?;
            ion.new_dataset_builder()
                .with_data(&col(|r| r.exit_energy_mev))
                .create("exit_energy_mev")?;
            ion.new_dataset_builder()
                .with_data(&col(|r| r.survival))
                .create("survival")?;
            ion.new_dataset_builder()
                .with_data(&col(|r| r.exit_let_si_kev_um))
                .create("exit_let_si_kev_um")?;
        }

        Ok(())
    }
}

fn write_str_attr(file: &hdf5::File, name: &str, value: &str) -> Result<()> {
    let text: hdf5::types::VarLenUnicode = value.parse().unwrap_or_default();
    file.new_attr::<hdf5::types::VarLenUnicode>()
        .create(name)?
        .write_scalar(&text)?;
    Ok(())
}

fn flatten2(
    responses: &[ProtonResponse],
    n_d: usize,
    n_i: usize,
    pick: fn(&ProtonResponse) -> &Vec<f64>,
) -> ndarray::Array2<f64> {
    let mut out = ndarray::Array2::<f64>::zeros((n_d, n_i));
    for (d, response) in responses.iter().enumerate() {
        for (i, v) in pick(response).iter().take(n_i).enumerate() {
            out[[d, i]] = *v;
        }
    }
    out
}

fn flatten3(
    responses: &[ProtonResponse],
    n_d: usize,
    n_i: usize,
    n_o: usize,
    pick: fn(&ProtonResponse) -> &Vec<Vec<f64>>,
) -> ndarray::Array3<f64> {
    let mut out = ndarray::Array3::<f64>::zeros((n_d, n_i, n_o));
    for (d, response) in responses.iter().enumerate() {
        for (i, row) in pick(response).iter().take(n_i).enumerate() {
            for (o, v) in row.iter().take(n_o).enumerate() {
                out[[d, i, o]] = *v;
            }
        }
    }
    out
}

/// Everything the export needs that is not one of the two engines.
pub struct KernelInputs<'a> {
    pub depths_g_cm2: &'a [f64],
    pub shield_material: String,
    pub detector_material: String,
    pub histories_per_bin: u64,
    pub seed: u64,
    pub ion_min_energy_mev_per_nucleon: f64,
    pub command: String,
}

/// Assemble both legs.
///
/// Either may be absent: an ion-only or proton-only kernel is a legitimate
/// product, and refusing one would make the common "I only have a GCR file"
/// case impossible.
pub fn build(
    inputs: KernelInputs<'_>,
    proton_engine: Option<&TransportEngine>,
    hi: Option<(&HiEngine, crate::physics::MaterialKind, &PhysicsTables)>,
) -> Result<ResponseKernel> {
    let proton = match proton_engine {
        Some(engine) => proton_kernel(
            engine,
            inputs.depths_g_cm2,
            inputs.histories_per_bin,
            inputs.seed,
        )?,
        None => Vec::new(),
    };

    let (ion_names, ion_z, ion_a, ion_rows, flux_note) = match hi {
        Some((hi, material, _)) => {
            let rows = ion_kernel(hi, material, inputs.depths_g_cm2)?;
            let kinds = hi.engine.ion_kinds();
            let z = kinds.iter().map(|k| k.to_ion().z).collect();
            let a = kinds.iter().map(|k| k.to_ion().a).collect();
            (hi.ion_names.clone(), z, a, rows, hi.flux_note.clone())
        }
        None => (
            Vec::new(),
            Vec::new(),
            Vec::new(),
            Vec::new(),
            String::new(),
        ),
    };

    Ok(ResponseKernel {
        depths_g_cm2: inputs.depths_g_cm2.to_vec(),
        shield_material: inputs.shield_material,
        detector_material: inputs.detector_material,
        proton,
        ion_names,
        ion_z,
        ion_a,
        ion_rows,
        ion_min_energy_mev_per_nucleon: inputs.ion_min_energy_mev_per_nucleon,
        histories_per_bin: inputs.histories_per_bin,
        seed: inputs.seed,
        flux_note,
        command: inputs.command,
    })
}
