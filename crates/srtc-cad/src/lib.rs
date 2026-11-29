//! srtc-cad: STEP CAD import (Phase 1 of docs/STEP_IMPORT_PLAN.md).
//!
//! Pipeline: STEP file → OCCT (read, heal, tessellate) → Rust (weld, manifold
//! audit) → `geometry.h5` mesh artifact + `import_report.json`.
//! All lengths in the HDF5 artifact and reports are cm (SRTC convention);
//! the OCCT boundary works in mm (STEP convention).

pub mod artifact;
pub mod assembly;
pub mod deck_emit;
pub mod ffi;
pub mod gdml;
pub mod importer;
pub mod mesh;
pub mod part21;
pub mod repair;
pub mod report;
