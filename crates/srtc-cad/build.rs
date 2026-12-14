fn main() {
    // Static OCCT built from the source vendored in occt-sys. The install lands
    // in target/OCCT (outside OUT_DIR), so it survives shim rebuilds; only
    // `cargo clean` forces a full OCCT recompile.
    occt_sys::build_occt();
    let occt = occt_sys::occt_path();

    cxx_build::bridge("src/ffi.rs")
        .file("cpp/shim.cpp")
        .include(std::env::var("CARGO_MANIFEST_DIR").unwrap())
        .include(occt.join("include"))
        .flag_if_supported("-std=c++17")
        .compile("srtc_cad_shim");

    println!(
        "cargo:rustc-link-search=native={}",
        occt.join("lib").display()
    );
    // Static OCCT toolkits, dependents before dependencies (GNU ld resolves
    // left-to-right). OCCT 7.8 names: STEP data exchange lives in TKDESTEP.
    for lib in [
        "TKDEIGES",
        "TKDESTEP",
        "TKDE",
        "TKXSBase",
        "TKMesh",
        "TKPrim",
        "TKBool",
        "TKBO",
        "TKShHealing",
        "TKTopAlgo",
        "TKGeomAlgo",
        "TKBRep",
        "TKGeomBase",
        "TKG3d",
        "TKG2d",
        "TKMath",
        "TKernel",
    ] {
        println!("cargo:rustc-link-lib=static={lib}");
    }
    println!("cargo:rustc-link-lib=dylib=pthread");
    println!("cargo:rustc-link-lib=dylib=dl");

    println!("cargo:rerun-if-changed=src/ffi.rs");
    println!("cargo:rerun-if-changed=cpp/shim.cpp");
    println!("cargo:rerun-if-changed=cpp/shim.h");
}
