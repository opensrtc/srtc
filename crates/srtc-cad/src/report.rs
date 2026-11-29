//! `import_report.json` structures (serialized per docs/STEP_IMPORT_PLAN.md §4:
//! every part gets an explicit healed/degraded/failed outcome). Deserialize is
//! derived throughout because the assembly supervisor re-reads per-part worker
//! reports when merging.

use serde::{Deserialize, Serialize};

#[derive(Serialize, Deserialize, Clone, Copy, PartialEq, Eq, Debug)]
#[serde(rename_all = "snake_case")]
pub enum Outcome {
    /// Valid B-rep, watertight mesh, no healing needed.
    Clean,
    /// Healing was applied and the mesh came out watertight.
    Healed,
    /// Mesh produced but not watertight (boundary / non-manifold /
    /// mis-oriented edges) — usable with tolerant tracking only.
    Degraded,
    /// Unrepairable mesh replaced by a stand-in solid (`--degraded bbox`).
    Fallback,
    /// No triangles produced (or dropped by `--degraded skip`).
    Failed,
}

impl Outcome {
    pub fn as_str(self) -> &'static str {
        match self {
            Outcome::Clean => "clean",
            Outcome::Healed => "healed",
            Outcome::Degraded => "degraded",
            Outcome::Fallback => "fallback",
            Outcome::Failed => "failed",
        }
    }
}

#[derive(Serialize, Deserialize, Debug)]
pub struct BrepReport {
    pub valid_initial: bool,
    pub healed_applied: bool,
    pub valid_final: bool,
    /// GProp volume of the (healed) B-rep; None if OCCT could not compute it.
    pub volume_cm3: Option<f64>,
    pub area_cm2: Option<f64>,
    pub faces: u32,
    pub faces_meshed: u32,
}

#[derive(Serialize, Deserialize, Debug)]
pub struct MeshReport {
    /// Tessellation nodes before welding (per-face duplicates included).
    pub vertices_raw: usize,
    pub vertices: usize,
    pub triangles: usize,
    pub boundary_edges: usize,
    pub nonmanifold_edges: usize,
    pub misoriented_edges: usize,
    pub flipped_winding: bool,
    pub watertight: bool,
    pub volume_cm3: f64,
    pub area_cm2: f64,
    pub bbox_min: [f64; 3],
    pub bbox_max: [f64; 3],
    // Mesh-level repair (ladder rung 2).
    #[serde(default)]
    pub triangles_reoriented: usize,
    #[serde(default)]
    pub holes_filled: usize,
    #[serde(default)]
    pub fill_triangles: usize,
    #[serde(default)]
    pub holes_left_open: usize,
}

/// Whether the meshed solid encloses the volume the B-rep says it should.
///
/// This exists because the two ways it can fail need different responses. A few
/// percent is tessellation error and you tighten `--lin-defl-mm`. A factor of
/// two or more — or a mesh that encloses volume when OCCT could not form a solid
/// at all — is a *different solid*, usually a CAD surface body whose cavity the
/// runtime's winding-number containment will fill with material. No deflection
/// setting fixes that one.
#[derive(Serialize, Deserialize, Debug, Clone, Copy, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum VolumeVerdict {
    /// B-rep and mesh volumes agree.
    Ok,
    /// Nothing to compare — no B-rep volume and no enclosed mesh volume either.
    NotChecked,
    /// Off by more than `VOLUME_WARN_FRAC` but within a factor of two: coarse
    /// tessellation is a plausible explanation.
    Deviation,
    /// The mesh encloses volume the B-rep does not justify.
    PhantomVolume,
}

#[derive(Serialize, Deserialize, Debug, Clone, Copy)]
pub struct VolumeCheck {
    pub verdict: VolumeVerdict,
    /// (mesh − brep) / brep volume, when the B-rep has a volume.
    pub deviation_frac: Option<f64>,
    /// Mesh volume as a fraction of its own bounding box. A thin shell that
    /// reads as solid sits near the box-filling end of this.
    pub enclosure_frac: Option<f64>,
}

#[derive(Serialize, Deserialize, Debug)]
pub struct PartReport {
    /// HDF5 group id (`p0000`, …); absent from the artifact when `failed`.
    pub id: String,
    pub name: String,
    pub outcome: Outcome,
    pub brep: BrepReport,
    pub mesh: MeshReport,
    /// (mesh − brep) / brep volume, when both are available.
    pub volume_deviation_frac: Option<f64>,
    #[serde(default = "VolumeCheck::not_checked")]
    pub volume_check: VolumeCheck,
    pub warnings: Vec<String>,
}

impl VolumeCheck {
    pub fn not_checked() -> Self {
        VolumeCheck {
            verdict: VolumeVerdict::NotChecked,
            deviation_frac: None,
            enclosure_frac: None,
        }
    }
}

#[derive(Serialize, Deserialize, Debug, Clone)]
pub struct ParamsReport {
    pub lin_defl_mm: f64,
    pub ang_defl_deg: f64,
    pub sew_tol_mm: f64,
    pub weld_tol_mm: f64,
    pub force_heal: bool,
    pub parallel: bool,
    #[serde(default)]
    pub max_hole_perimeter_mm: f64,
    #[serde(default)]
    pub degraded_policy: String,
}

#[derive(Serialize, Deserialize, Debug, Default)]
pub struct Totals {
    pub parts: usize,
    pub clean: usize,
    pub healed: usize,
    pub degraded: usize,
    #[serde(default)]
    pub fallback: usize,
    pub failed: usize,
}

impl Totals {
    pub fn count(&mut self, outcome: Outcome) {
        self.parts += 1;
        match outcome {
            Outcome::Clean => self.clean += 1,
            Outcome::Healed => self.healed += 1,
            Outcome::Degraded => self.degraded += 1,
            Outcome::Fallback => self.fallback += 1,
            Outcome::Failed => self.failed += 1,
        }
    }
}

/// One placed occurrence of a prototype part in a flattened assembly.
#[derive(Serialize, Deserialize, Debug, Clone)]
pub struct InstanceReport {
    /// Occurrence path, e.g. `as1/rod-assembly/rod`.
    pub path: String,
    /// Prototype part id (`p0000`, …).
    pub prototype: String,
    /// Row-major 3x4 rigid transform, translations in cm. The composition of
    /// `chain`, and what a `MESH instance=` card applies in one step.
    pub transform_cm: [f64; 12],
    /// Per-level placements of the assembly chain, root first — one entry per
    /// component of `path`. The viewer distributes these across its group tree so
    /// a sub-assembly is a real, movable level rather than a naming convention.
    ///
    /// Empty for artifacts imported before this existed; consumers must keep
    /// working from `transform_cm` alone in that case.
    #[serde(default)]
    pub chain: Vec<ChainLevelReport>,
}

/// One level of an occurrence's assembly chain.
#[derive(Serialize, Deserialize, Debug, Clone)]
pub struct ChainLevelReport {
    pub name: String,
    /// Row-major 3x4 rigid transform in the PARENT level's frame, translations cm.
    pub transform_cm: [f64; 12],
}

/// Assembly-level results (absent for single-part imports).
#[derive(Serialize, Deserialize, Debug, Clone)]
pub struct AssemblyReport {
    pub roots: Vec<String>,
    /// STEP file length unit expressed in cm (mm = 0.1).
    pub unit_cm: f64,
    pub instances: Vec<InstanceReport>,
}

#[derive(Serialize, Deserialize, Debug)]
pub struct ImportReport {
    pub tool: String,
    pub version: String,
    pub occt_version: String,
    pub created_unix: u64,
    pub elapsed_s: f64,
    pub source_file: String,
    pub source_sha256: String,
    pub params: ParamsReport,
    pub totals: Totals,
    pub parts: Vec<PartReport>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub assembly: Option<AssemblyReport>,
}
