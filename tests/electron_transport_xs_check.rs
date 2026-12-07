//! Is the multigroup electron σ_transport (used as the isotropic-scatter collision
//! rate) physically too strong? Compare it to the Highland first transport XS
//! G₁ = (13.6/βpc)²/X₀ [1/cm], the physically-anchored multiple-scattering strength.
//! If σ_transport ≫ G₁_Highland, the isotropic within-group scatter over-diffuses
//! (η≈0.46 vs physical ~0.12) — a DATA-level cause (transport correction), not the
//! angular sampler. See docs/ELECTRON_BACKSCATTER_DIAG.md.
//!
//!   cargo test --release --features geometry_3d --test electron_transport_xs_check -- --nocapture

#![cfg(feature = "geometry_3d")]

use std::path::Path;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::mc3d::mgxs::{CrossSections, MultigroupXs};
use srtc_rs::mc3d::ParticleType;
use srtc_rs::physics::MaterialKind;

#[test]
#[ignore = "diagnostic: prints σ_tr vs Highland, no assertions"]
fn electron_sigma_transport_vs_highland() {
    let dir = Path::new("data/processed/jendl-5");
    if !dir.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: multigroup unavailable");
        return;
    }
    let mg = MultigroupData::load(dir).expect("mg");
    let xs = MultigroupXs::for_species(&mg, ParticleType::Electron).expect("xs");
    let al = MaterialKind::Al;
    let al_id = al.id() as usize;
    let m = mg.material(al.id()).expect("al");
    let ne = m.n_e();
    let base = m.electron_base();

    let x0_cm = srtc_rs::physics::geometry::common::radiation_length_g_cm2(al) / al.density_g_cm3();

    eprintln!("\n# Electron σ_transport vs Highland G₁ (Al, X₀={x0_cm:.3} cm)");
    eprintln!(
        "{:>9} | {:>12} {:>12} {:>8} | {:>10}",
        "E_MeV", "σ_tr[1/cm]", "G1_Hi[1/cm]", "σ_tr/G1", "μ̄_wg"
    );
    // Sample a spread of electron energies (every ~15th group).
    for g in (0..ne).step_by(15) {
        let gi = base + g;
        let e = xs.energy_of_group(gi);
        if e <= 0.0 {
            continue;
        }
        let sig_tr = xs.sigma_total(gi, al_id); // returns sigma_transport
        let etot = e + 0.511;
        let pc = (etot * etot - 0.511 * 0.511).max(0.0).sqrt();
        let beta = if etot > 0.0 { pc / etot } else { 0.0 };
        let g1_hi = if x0_cm > 0.0 && beta > 0.0 && pc > 0.0 {
            (13.6 / (beta * pc)).powi(2) / x0_cm
        } else {
            0.0
        };
        let mub = xs.within_group_mu_bar(gi, al_id).unwrap_or(f64::NAN);
        eprintln!(
            "{e:>9.4} | {sig_tr:>12.4} {g1_hi:>12.4} {:>8.2} | {mub:>10.4}",
            if g1_hi > 0.0 {
                sig_tr / g1_hi
            } else {
                f64::NAN
            }
        );
    }
    eprintln!(
        "\nσ_tr/G1 ≫ 1 ⇒ the MG isotropic-scatter rate is far too strong → over-diffusion.\n\
         The fix would then be a DATA/rate correction (use G1_Highland-consistent scatter),\n\
         not a from-scratch angular-distribution rewrite."
    );
}
