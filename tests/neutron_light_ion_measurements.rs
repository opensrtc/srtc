//! Light ions made by 96 MeV neutrons in silicon and iron, the 3D library
//! against measurement (issue #32).
//!
//! The library's neutron → deuteron / triton / ³He / alpha columns come from
//! the JENDL-5 evaluation (MF6 MT5), so this test is a check of the
//! evaluation as much as of SRTC's processing of it. The measured inclusive
//! production cross sections were taken with 96 MeV neutrons at The Svedberg
//! Laboratory:
//!
//! - silicon: U. Tippawan et al., Phys. Rev. C 69, 064609 (2004),
//!   arXiv:nucl-ex/0401017 (the 2006 erratum is not applied here);
//! - iron: V. Blideanu et al., Phys. Rev. C 70, 014607 (2004),
//!   arXiv:nucl-ex/0404039.
//!
//! **Known: JENDL-5 makes seven times too many tritons in silicon** and twice
//! the alphas; those rows are pinned, not agreed. SRTC uses the evaluated
//! numbers as they stand: evaluated data are not patched by hand, and
//! Geant4's own models are no better a source (2.6–6 times too few light ions).
//! What it means for a run: the triton dose neutrons make in a silicon
//! detector is high by that factor.
#![cfg(feature = "geometry_3d")]

use std::path::Path;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::mc3d::mgxs::MultigroupXs;
use srtc_rs::mc3d::ParticleType;
use srtc_rs::physics::MaterialKind;

const DATA_DIR: &str = "data/processed/jendl-5";
const AVOGADRO_BARN: f64 = 0.602_214_076;
const NEUTRON_MEV: f64 = 96.0;

struct Row {
    ion: &'static str,
    /// Measured cross section and its uncertainty [mb].
    measured_mb: (f64, f64),
    /// Band on library ÷ measured.
    band: (f64, f64),
}

const fn row(ion: &'static str, measured_mb: (f64, f64), band: (f64, f64)) -> Row {
    Row {
        ion,
        measured_mb,
        band,
    }
}

const SILICON: [Row; 4] = [
    row("deuteron", (81.0, 4.0), (0.85, 1.25)),
    // Pinned high: the evaluation.
    row("triton", (15.2, 0.8), (6.0, 8.0)),
    row("he3", (7.8, 0.5), (0.85, 1.35)),
    // Pinned high: the evaluation.
    row("alpha", (144.0, 7.0), (1.7, 2.4)),
];
const IRON: [Row; 4] = [
    row("deuteron", (131.0, 6.5), (0.85, 1.25)),
    row("triton", (21.0, 1.1), (0.95, 1.45)),
    // Pinned high: the evaluation.
    row("he3", (10.0, 0.5), (1.7, 2.5)),
    row("alpha", (167.0, 8.3), (0.65, 1.0)),
];

#[test]
fn light_ion_production_by_96_mev_neutrons_against_measurement() {
    if !Path::new(DATA_DIR).join("multigroup_coupled.h5").is_file()
        || srtc_data::library_omits_neutrons(Path::new(DATA_DIR))
    {
        srtc_rs::testsupport::note_skip("needs a multigroup library with neutrons");
        return;
    }
    let mg = MultigroupData::load(Path::new(DATA_DIR)).expect("multigroup");
    let xs = MultigroupXs::for_species(&mg, ParticleType::Neutron).expect("neutron operator");
    let group = xs.group_of_energy_for(NEUTRON_MEV, ParticleType::Neutron);
    let mut failures = Vec::new();
    for (name, material, atomic_mass, rows) in [
        ("Si", MaterialKind::Si, 28.085, &SILICON),
        ("Fe", MaterialKind::Iron, 55.845, &IRON),
    ] {
        let m = mg.material(material.id()).expect(name);
        for r in rows {
            let (lo, hi) = match r.ion {
                "alpha" => (m.alpha_base(), m.he3_base()),
                "he3" => (m.he3_base(), m.deuteron_base()),
                "deuteron" => (m.deuteron_base(), m.triton_base()),
                _ => (m.triton_base(), m.n_total),
            };
            let cm2_g: f64 = (lo..hi).map(|to| m.forward(0, group, to)).sum();
            let library_mb = 1.0e3 * cm2_g * atomic_mass / AVOGADRO_BARN;
            let ratio = library_mb / r.measured_mb.0;
            println!(
                "{name} (n,x{:<8}) at {NEUTRON_MEV} MeV: library {library_mb:7.1} mb, measured {:6.1} ± {:.1}, ratio {ratio:.3} (band {}–{})",
                r.ion, r.measured_mb.0, r.measured_mb.1, r.band.0, r.band.1
            );
            let (lo, hi) = srtc_rs::testsupport::record_comparison(
                &format!("{name} (n,x{}) at 96 MeV vs measurement", r.ion),
                library_mb,
                r.measured_mb.0,
                r.band.0,
                r.band.1,
            );
            if !(lo..=hi).contains(&ratio) {
                failures.push(format!("{name} {}: {ratio:.3}", r.ion));
            }
        }
    }
    assert!(failures.is_empty(), "light ions: {}", failures.join("; "));
}
