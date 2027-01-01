//! cxx bridge to the OCCT shim (`cpp/shim.cpp`).
//!
//! Deliberately minimal (see docs/STEP_IMPORT_PLAN.md §2): the C++ side does
//! read → heal → mesh for one STEP file and returns plain vertex/index data;
//! all orchestration, mesh repair, and artifact writing happen in Rust.

use std::sync::Mutex;

#[cxx::bridge(namespace = "srtc_cad")]
mod bridge {
    /// Conversion parameters forwarded to OCCT. Lengths in mm (STEP native).
    #[derive(Debug, Clone)]
    struct ImportParams {
        /// BRepMesh linear deflection (max chord error), mm.
        lin_defl_mm: f64,
        /// BRepMesh angular deflection, radians.
        ang_defl_rad: f64,
        /// Sewing tolerance used when healing, mm.
        sew_tol_mm: f64,
        /// Run the sew + ShapeFix ladder even if the B-rep checks valid.
        force_heal: bool,
        /// Let BRepMesh triangulate faces in parallel.
        parallel: bool,
    }

    /// One transferred STEP root: tessellation (un-welded, per-face nodes)
    /// plus B-rep diagnostics. Coordinates are mm, xyz-interleaved.
    #[derive(Debug)]
    struct RawPart {
        name: String,
        vertices_mm: Vec<f64>,
        triangles: Vec<u32>,
        brep_valid_initial: bool,
        healed: bool,
        brep_valid_final: bool,
        /// GProp volume of the (possibly healed) shape; <= 0.0 if unavailable.
        brep_volume_mm3: f64,
        brep_area_mm2: f64,
        n_faces: u32,
        n_faces_meshed: u32,
        warnings: Vec<String>,
    }

    /// One placement of a part, for formats whose reader recovers an assembly
    /// (IGES subfigures). Transforms are row-major 3x4, translations in mm.
    #[derive(Debug)]
    struct RawInstance {
        /// Index into the scene's `parts`.
        prototype: u32,
        /// Occurrence path below the root, `/`-separated, ending in the part.
        path: String,
        /// Part frame → file frame: the composition of the levels.
        transform_mm: Vec<f64>,
        /// One name per component of `path`.
        level_names: Vec<String>,
        /// 12 numbers per level: its placement in the parent level's frame.
        level_transforms_mm: Vec<f64>,
    }

    /// Parts plus their placements. `instances` is empty when the file has no
    /// assembly structure: every part is then placed once, as it stands.
    #[derive(Debug)]
    struct RawScene {
        parts: Vec<RawPart>,
        instances: Vec<RawInstance>,
    }

    unsafe extern "C++" {
        include!("cpp/shim.h");

        fn import_step(path: &str, params: &ImportParams) -> Result<Vec<RawPart>>;
        fn import_iges(path: &str, params: &ImportParams) -> Result<RawScene>;
        fn write_test_step(path: &str, kind: &str) -> Result<()>;
        fn write_test_iges(path: &str, kind: &str, brep: bool) -> Result<()>;
        fn write_primitive_step(
            path: &str,
            kind: &str,
            outer_mm: f64,
            thickness_mm: f64,
        ) -> Result<()>;
        fn occt_version() -> String;

        /// Flush C/C++ streams, then end the process without static destructors.
        fn flush_and_exit(code: i32);
    }
}

pub use bridge::{ImportParams, RawInstance, RawPart, RawScene};

/// OCCT is not thread-safe (global sessions in the STEP reader/writer, shared
/// allocators); concurrent in-process calls segfault sporadically. Every entry
/// point below serializes on this lock — parallelism belongs at the process
/// level (the assembly worker pool), not here.
static OCCT_LOCK: Mutex<()> = Mutex::new(());

/// Read a STEP file, heal invalid roots, tessellate, and return one
/// `RawPart` per transferred root.
pub fn import_step(path: &str, params: &ImportParams) -> Result<Vec<RawPart>, cxx::Exception> {
    let _g = OCCT_LOCK.lock().unwrap();
    bridge::import_step(path, params)
}

/// Read an IGES file: one `RawPart` per body, plus the placements of every body
/// when the file groups them into subfigures.
pub fn import_iges(path: &str, params: &ImportParams) -> Result<RawScene, cxx::Exception> {
    let _g = OCCT_LOCK.lock().unwrap();
    bridge::import_iges(path, params)
}

pub fn write_test_iges(path: &str, kind: &str, brep: bool) -> Result<(), cxx::Exception> {
    let _g = OCCT_LOCK.lock().unwrap();
    bridge::write_test_iges(path, kind, brep)
}

/// Write a small synthetic STEP file (`box` | `cylinder` | `open-box`)
/// for tests and demos.
pub fn write_test_step(path: &str, kind: &str) -> Result<(), cxx::Exception> {
    let _g = OCCT_LOCK.lock().unwrap();
    bridge::write_test_step(path, kind)
}

/// Write a parametric primitive STEP file for CSG-vs-STEP parity tests. `kind`
/// is `"sphere"` or `"cube"`; `outer_mm` is the sphere radius / cube half-extent
/// (centered on the origin); `thickness_mm > 0` cuts a concentric inner
/// primitive to make a shell.
pub fn write_primitive_step(
    path: &str,
    kind: &str,
    outer_mm: f64,
    thickness_mm: f64,
) -> Result<(), cxx::Exception> {
    let _g = OCCT_LOCK.lock().unwrap();
    bridge::write_primitive_step(path, kind, outer_mm, thickness_mm)
}

/// End the process now, without running OpenCASCADE's static destructors.
///
/// On macOS they run in an order that crashes: its type registry is destroyed
/// before a static map that still refers to it. Every output file must already
/// be closed; nothing registered with `atexit` runs, HDF5's own cleanup included.
pub fn exit_without_destructors(code: i32) -> ! {
    use std::io::Write;
    let _ = std::io::stdout().flush();
    let _ = std::io::stderr().flush();
    bridge::flush_and_exit(code);
    unreachable!("flush_and_exit returned")
}

/// OCCT version string, e.g. "7.8.1".
pub fn occt_version() -> String {
    let _g = OCCT_LOCK.lock().unwrap();
    bridge::occt_version()
}
