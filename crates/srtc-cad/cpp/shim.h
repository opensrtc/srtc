#pragma once
#include "rust/cxx.h"

namespace srtc_cad {

// Shared structs are defined in the cxx-generated header
// (srtc-cad/src/ffi.rs.h); shim.cpp includes that before this file.
struct ImportParams;
struct RawPart;
struct RawInstance;
struct RawScene;

rust::Vec<RawPart> import_step(rust::Str path, ImportParams const &params);
RawScene import_iges(rust::Str path, ImportParams const &params);
void write_test_step(rust::Str path, rust::Str kind);
void write_test_iges(rust::Str path, rust::Str kind, bool brep);
// Parametric primitive for CSG-vs-STEP parity tests. `kind` is "sphere" or
// "cube"; `outer_mm` is the sphere radius / cube half-extent (centered at the
// origin); `thickness_mm` > 0 cuts a concentric inner primitive to make a shell.
void write_primitive_step(rust::Str path, rust::Str kind, double outer_mm,
                          double thickness_mm);
rust::String occt_version();

/// Flush the C and C++ output streams and end the process without running
/// static destructors or atexit handlers.
void flush_and_exit(int code);

} // namespace srtc_cad
