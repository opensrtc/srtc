//! Ray-trace sectoring dose transport.
//!
//! From a detector point, cast rays over 4π with uniform azimuth and cosine (μ)
//! polar spacing ([`grid`]), trace each ray's per-material segments [g/cm²]
//! ([`path`]; `mcnp` for CSG/mesh scenes), and solid-angle average.
//!
//! What is averaged: the `srtc raytrace` dose and `MODE=SPECTRUM` both
//! propagate the source spectra along each distinct material stack with the
//! per-material [`deterministic::DeterministicEngine`] (each material's own
//! range, removal and secondary tables) — never a single-material depth table.
//! A tabulated dose-depth curve ([`curve`]), when loaded, is looked up at each
//! ray's TOTAL areal depth only as a cross-check (`curve_dose_rad_day`).
//!
//! [`RaytraceRunner::run`] (curve lookup) and [`RaytraceSpectrumRunner`]
//! (spectrum-vs-depth table read at total depth) remain for tests and the
//! curve cross-check; they treat a multi-material path as one material.
//! [`hi_depth`] runs the same engine for heavy-ion environments on a depth
//! ladder.

pub mod analytic;
pub mod curve;
pub mod deterministic;
pub mod grid;
pub mod hi_depth;
pub mod let_spectrum;
#[cfg(feature = "geometry_3d")]
pub mod mcnp;
pub mod path;
pub mod runner;
pub mod spectrum;
pub mod thickness;

pub use analytic::{
    cube_corner_thickness_g_cm2, cube_face_normal_thickness_g_cm2, cube_mean_thickness_reference,
    cube_slant_thickness_from_direction, cube_slant_thickness_g_cm2, cube_thickness_histogram,
};
pub use curve::{
    from_csv_with_header, load_dose_depth_curve, CurveLoadOptions, CurveUnits, DoseDepthCurve,
};
pub use deterministic::{
    DeterministicEngine, RayResult, SourceCharacteristics, Species, DEFAULT_CHARACTERISTICS,
    RAD_PER_MEV_G, SPECIES,
};
pub use grid::{RayGrid, WeightedDirection};
pub use hi_depth::{
    build_hi_engine, compute_hi_depth, run_hi_depth_sweep, HiDepthOptions, HiDepthPoint,
    HiDepthSweep, HiDepthSweepOptions, HiEngine, HiSpeciesTally,
};
pub use let_spectrum::{let_si_kev_um, LetGrid};
#[cfg(feature = "geometry_3d")]
pub use mcnp::McnpRaytraceModel;
pub use path::{standoff, MaterialSegment, RayPathDepth};
pub use runner::{
    load_curve_at_path, load_curve_for_config, load_spectrum_for_config, resolve_curve_path,
    resolve_spectrum_path, DeterministicFanResult, RaytraceResult, RaytraceRunner,
    RaytraceSpectrumRunner,
};
pub use spectrum::{
    depth_from_proton_filename, dir_has_spectrum_files, load_proton_spectrum_depth_files,
    load_spectrum_depth_dir, particle_dir_name, SpectrumAtDetector, SpectrumDepthSlice,
    SpectrumDepthTable,
};
pub use thickness::{g_cm2_per_mm_al, thickness_distribution, ThicknessBin, ThicknessDistribution};
