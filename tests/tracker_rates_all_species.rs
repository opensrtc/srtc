//! The 3D tracker's collision rates equal the multigroup operator's arrays —
//! exactly, no Monte Carlo — for every species block and across Z.
//!
//! `neutron_transport_consistency::tracker_neutron_rates_equal_the_operator`
//! found the tracker flying neutrons on σ_tr where σ_tr > σ_t (backward
//! within-group P1 at iron resonances) while the scatter side took no
//! correction: 3% of the neutrons lost per collision in those groups, invisible
//! to every reference comparison that did not happen to sit there. That class
//! of error — the tracker and the operator disagreeing on a rate — is cheap to
//! rule out exactly, so it is ruled out here for every block the library
//! carries (e⁻, γ, p, n, α, ³He, d, t) in Al, Fe, W, Cu, water and
//! polyethylene.
//!
//! Per group g of a block [a, b), with σ_t, σ_tr and T₀ from the operator:
//!
//! * flight: the tracker's macroscopic σ_t ÷ ρ = min(σ_t, σ_tr) = σ_t − δ,
//!   δ = max(σ_t − σ_tr, 0) the within-group transport correction;
//! * scatter: the tracker's same-species scatter ÷ ρ = Σ_{to∈[a,b)} T₀[g,to] − δ
//!   (the correction comes off the within-group term).
#![cfg(feature = "geometry_3d")]

use std::path::Path;
use std::str::FromStr;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::mc3d::coupled::species_range;
use srtc_rs::mc3d::mgxs::{CrossSections, MultigroupXs};
use srtc_rs::mc3d::{ParticleType, TransportMode};
use srtc_rs::physics::MaterialKind;

const DATA_DIR: &str = "data/processed/jendl-5";

const MATERIALS: &[&str] = &["Al", "Iron", "Tungsten", "copper", "water", "polyethylene"];
const SPECIES: &[ParticleType] = &[
    ParticleType::Electron,
    ParticleType::Photon,
    ParticleType::Proton,
    ParticleType::Neutron,
    ParticleType::Alpha,
    ParticleType::He3,
    ParticleType::Deuteron,
    ParticleType::Triton,
];

#[test]
fn tracker_rates_equal_the_operator_for_every_species_and_material() {
    if !Path::new(DATA_DIR).join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("multigroup library ({DATA_DIR}) unavailable"));
        return;
    }
    let mg = MultigroupData::load(Path::new(DATA_DIR)).expect("multigroup");
    let xs = MultigroupXs::for_coupled_all(&mg).expect("coupled operator");
    let mut bad = Vec::new();
    let mut checked = 0usize;
    for name in MATERIALS {
        let kind = MaterialKind::from_str(name).expect("material");
        let id = kind.id() as usize;
        let m = mg
            .material(kind.id())
            .unwrap_or_else(|| panic!("{name} in the library"));
        let rho = xs.density_of(id);
        for &sp in SPECIES {
            let Some((a, b)) = species_range(m, sp) else {
                continue;
            };
            let before = checked;
            let (mut n_bad, mut first) = (0, String::new());
            for g in a..b {
                let st = m.sigma_total[g];
                if st <= 0.0 {
                    continue;
                }
                let delta = (st - m.sigma_transport[g]).max(0.0);
                let flight = xs.sigma_total(g, id) / rho;
                let scatter = xs.sigma_scatter(g, id, TransportMode::Forward) / rho;
                let row: f64 = (a..b).map(|to| m.forward(0, g, to)).sum();
                let want_scatter = (row - delta).max(0.0);
                checked += 1;
                let tol = 1e-9 * st;
                if (flight - (st - delta)).abs() > tol || (scatter - want_scatter).abs() > tol {
                    n_bad += 1;
                    if first.is_empty() {
                        first = format!(
                            "g{g}: flight {flight:.6e} vs {:.6e}, scatter {scatter:.6e} vs {want_scatter:.6e}",
                            st - delta
                        );
                    }
                }
            }
            // A charged-particle library has few neutron groups with a rate.
            assert!(
                sp == ParticleType::Neutron || checked - before > (b - a) / 2,
                "{name} {sp:?}: only {} of {} groups have a rate",
                checked - before,
                b - a
            );
            if n_bad > 0 {
                bad.push(format!("{name} {sp:?}: {n_bad} groups, first {first}"));
            }
        }
    }
    println!("{checked} group rates checked");
    for b in &bad {
        println!("  {b}");
    }
    assert!(checked > 3000, "only {checked} groups checked");
    assert!(
        bad.is_empty(),
        "tracker rates depart from the operator:\n  {}",
        bad.join("\n  ")
    );
}
