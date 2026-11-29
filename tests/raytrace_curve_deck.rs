//! Integration tests for ray-trace dose-depth curve loading from example decks.

use std::path::PathBuf;

use srtc_rs::io::read_config;
use srtc_rs::raytrace::{load_curve_for_config, resolve_curve_path};

#[test]
fn example_deck_resolves_named_curve() {
    let deck = PathBuf::from("examples/raytrace/spherical_al.deck");
    let cfg = read_config(&deck).expect("parse example deck");
    let rt = cfg.raytrace.as_ref().expect("RAYTRACE card");
    assert_eq!(rt.curve_name.as_deref(), Some("AL_PROTON"));
    assert_eq!(cfg.raytrace_curves.len(), 2);

    let path = resolve_curve_path(rt, &cfg.raytrace_curves).expect("resolve curve");
    assert!(path.ends_with("curves/ap9_proton_al.csv"));

    let curve = load_curve_for_config(rt, &cfg.raytrace_curves, &cfg.geometry).expect("load curve");
    assert_eq!(curve.units().depth, "depth (mm Aluminum)");
    assert_eq!(curve.units().dose, "dose (Gy)");
    assert!((curve.doses()[0] - 0.1).abs() < 1e-9); // 1e-3 Gy → 0.1 rad/day
}

#[test]
fn sample_curve_with_g_cm2_header() {
    let deck = PathBuf::from("examples/raytrace/spherical_al.deck");
    let mut cfg = read_config(&deck).unwrap();
    let rt = cfg.raytrace.as_mut().unwrap();
    rt.curve_name = None;
    rt.dose_curve = Some(deck.parent().unwrap().join("sample_curve.csv"));

    let curve = load_curve_for_config(rt, &cfg.raytrace_curves, &cfg.geometry).unwrap();
    assert!(curve.units().depth.contains("g/cm"));
    assert!((curve.depths()[1] - 0.027).abs() < 1e-12);
}
