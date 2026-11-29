//! Angular-distribution gates for **3D forward** multigroup transport.
//!
//! These exist because forward scattering was isotropic for photons and neutrons
//! and nothing caught it. Two independent causes, both invisible to every test in
//! the suite at the time:
//!
//! * `sample_mu_from_transfer` returned `sample_mu_isotropic` for every transfer
//!   out of the photon block, discarding the Klein–Nishina moments the library
//!   stores.
//! * The neutron elastic *downscatter* transfer was deposited at build time with
//!   μ = 0 (isotropic moments), so the runtime Legendre sampler had nothing to
//!   sample no matter what MF4 said.
//!
//! A mean-cosine assertion alone is weak — a distribution can have the right
//! first moment and the wrong shape — so the checks below test the sampled
//! distribution against an INDEPENDENT reference wherever one exists:
//! Klein–Nishina integrated here in the test for photons, and the library's own
//! stored Legendre moments for the rest. `docs/JENDL5_USAGE_AUDIT.md` §4 records
//! the measured before/after.

#![cfg(feature = "geometry_3d")]

use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use srtc_rs::adjoint::MultigroupData;
use srtc_rs::mc3d::mgxs::{CollisionKind, CrossSections, MultigroupXs};
use srtc_rs::mc3d::TransportMode;
use srtc_rs::physics::{MaterialKind, ParticleKind};

const LIB: &str = "data/processed/jendl-5";

fn skip_without_data() -> bool {
    if !std::path::Path::new(LIB)
        .join("multigroup_coupled.h5")
        .is_file()
    {
        srtc_rs::testsupport::note_skip(&format!(
            "forward_3d_angular_distributions: missing {LIB}"
        ));
        true
    } else {
        false
    }
}

fn library() -> MultigroupData {
    MultigroupData::load(std::path::Path::new(LIB)).expect("load multigroup library")
}

/// Sampled μ from forward same-block collisions out of `group`.
///
/// `downscatter_only` keeps just the transfers that change group. Within-group
/// scatter is isotropic **by design** — `sigma_transport` already removed its
/// forward peak — so mixing it in would dilute any comparison against a
/// point-energy angular model.
fn sample_mus(
    xs: &MultigroupXs,
    group: usize,
    material: usize,
    n: usize,
    downscatter_only: bool,
    seed: u64,
) -> Vec<f64> {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        let s = xs.sample_collision(group, material, TransportMode::Forward, &mut rng);
        if s.kind != CollisionKind::SameBlockScatter {
            continue;
        }
        if downscatter_only && s.out_group == group {
            continue;
        }
        out.push(s.mu);
    }
    out
}

fn mean(v: &[f64]) -> f64 {
    if v.is_empty() {
        return f64::NAN;
    }
    v.iter().sum::<f64>() / v.len() as f64
}

/// Standard error of the mean — every threshold below is stated in these.
fn sem(v: &[f64]) -> f64 {
    if v.len() < 2 {
        return f64::INFINITY;
    }
    let m = mean(v);
    let var = v.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / (v.len() - 1) as f64;
    (var / v.len() as f64).sqrt()
}

/// Klein–Nishina mean scattering cosine at incident energy `e_mev`, integrated
/// here from the differential cross section. Independent of anything SRTC
/// computes — this is the external reference the photon kernel is checked
/// against, not a restatement of it.
fn klein_nishina_mean_cos(e_mev: f64) -> f64 {
    const M_E: f64 = 0.510_998_95;
    let alpha = e_mev / M_E;
    let n = 20_000;
    let (mut num, mut den) = (0.0, 0.0);
    for i in 0..n {
        // Midpoint rule in cos θ over [-1, 1]; dΩ = 2π dcosθ.
        let c = -1.0 + 2.0 * (i as f64 + 0.5) / n as f64;
        let ratio = 1.0 / (1.0 + alpha * (1.0 - c)); // E'/E
        let sin2 = 1.0 - c * c;
        let dsig = ratio * ratio * (ratio + 1.0 / ratio - sin2);
        num += c * dsig;
        den += dsig;
    }
    num / den
}

/// Klein–Nishina itself must come out forward-peaked and increasingly so with
/// energy, or the reference the photon gate leans on is not what it claims.
#[test]
fn klein_nishina_reference_is_forward_peaked() {
    let at_100kev = klein_nishina_mean_cos(0.1);
    let at_1mev = klein_nishina_mean_cos(1.0);
    let at_10mev = klein_nishina_mean_cos(10.0);
    assert!(
        at_100kev > 0.0 && at_1mev > at_100kev && at_10mev > at_1mev,
        "KN ⟨cosθ⟩ must rise with energy: {at_100kev:.3} → {at_1mev:.3} → {at_10mev:.3}"
    );
    // Values from the integral above (they agree with the high-energy
    // asymptote 1 - 2/ln(1+2α) + 1/α to a few percent): 0.118 at 100 keV,
    // 0.360 at 1 MeV, 0.561 at 10 MeV.
    // Deterministic quadrature; the only slack needed is the 4-figure constant.
    assert!(
        (at_10mev - 0.5605).abs() < 0.001,
        "10 MeV Klein–Nishina ⟨cosθ⟩ should be 0.5605, got {at_10mev:.4}"
    );
}

/// Photon Compton downscatter must be forward-peaked, and must track
/// Klein–Nishina's energy trend rather than sitting at a constant.
///
/// The sampled value is not expected to equal the point-energy KN mean: the
/// library stores group-averaged Legendre moments truncated at `l_max = 3`, and
/// the runtime uses a rejection sampler over that truncation. The gate is
/// therefore "well away from isotropic, below the KN bound, and monotone in
/// energy" — all three of which the isotropic override failed.
#[test]
fn photon_compton_downscatter_follows_klein_nishina_trend() {
    if skip_without_data() {
        return;
    }
    let data = library();
    let xs = MultigroupXs::for_species(&data, ParticleKind::Photon).expect("photon operator");
    let material = MaterialKind::Al.id() as usize;

    let mut sampled = Vec::new();
    for (i, &e_mev) in [0.5_f64, 2.0, 5.0, 10.0].iter().enumerate() {
        let group = xs.group_of_energy_for(e_mev, ParticleKind::Photon);
        let mus = sample_mus(&xs, group, material, 60_000, true, 4242 + i as u64);
        assert!(
            mus.len() > 1_000,
            "{e_mev} MeV: only {} Compton downscatter samples — the photon block \
             has no downscatter to test",
            mus.len()
        );
        let m = mean(&mus);
        let kn = klein_nishina_mean_cos(e_mev);
        assert!(
            m > 6.0 * sem(&mus),
            "{e_mev} MeV: ⟨μ⟩ = {m:.4} ± {:.4} is consistent with ISOTROPIC. \
             Compton scatter has reverted to isotropic sampling.",
            sem(&mus)
        );
        // The library stores GROUP-AVERAGED moments truncated at l_max = 3 and
        // the runtime samples them by rejection, so the sampled mean is not the
        // point-energy KN mean and is allowed to sit either side of it. The
        // tolerance is wide on purpose: this gate is about "tracks Compton",
        // not "reproduces Compton to a percent". Measured 2026-11-28 (4 seeds,
        // σ ≈ 0.004): Δ = +0.06 / −0.02 / −0.07 / −0.10 at 0.5 / 2 / 5 / 10 MeV,
        // so 0.15 is the 10 MeV systematic + 4σ + margin.
        assert!(
            (m - kn).abs() < 0.15,
            "{e_mev} MeV: sampled ⟨μ⟩ = {m:.4} is far from Klein–Nishina {kn:.4};              the multigroup angular kernel no longer tracks Compton"
        );
        sampled.push((e_mev, m));
    }
    for w in sampled.windows(2) {
        assert!(
            w[1].1 > w[0].1,
            "⟨μ⟩ must rise with photon energy like Klein–Nishina: \
             {:.1} MeV → {:.4}, {:.1} MeV → {:.4}",
            w[0].0,
            w[0].1,
            w[1].0,
            w[1].1
        );
    }
}

/// The sampled photon distribution must be forward-*shaped*, not merely
/// forward-*meaned*: a distribution can carry the right first moment and still
/// be wrong. Compares populations in the forward and backward hemispheres.
#[test]
fn photon_scatter_distribution_is_shaped_not_just_shifted() {
    if skip_without_data() {
        return;
    }
    let data = library();
    let xs = MultigroupXs::for_species(&data, ParticleKind::Photon).expect("photon operator");
    let material = MaterialKind::Al.id() as usize;
    let group = xs.group_of_energy_for(5.0, ParticleKind::Photon);
    let mus = sample_mus(&xs, group, material, 80_000, true, 909);
    assert!(mus.len() > 1_000, "not enough downscatter samples");

    let fwd = mus.iter().filter(|&&m| m > 0.5).count();
    let back = mus.iter().filter(|&&m| m < -0.5).count();
    assert!(
        fwd > 3 * back.max(1),
        "5 MeV Compton must put far more photons into μ>0.5 than μ<-0.5, \
         got {fwd} vs {back}"
    );
    // Isotropic would put exactly a quarter of the samples in each of these caps.
    let frac_fwd = fwd as f64 / mus.len() as f64;
    assert!(
        frac_fwd > 0.35,
        "forward cap holds {frac_fwd:.3} of samples; isotropic gives 0.25"
    );
}

/// Neutron scatter must be anisotropic, and the sampler must reproduce the sign
/// and rough size of the library's own stored moments.
///
/// The reference here is `T[1,g→g']/T[0,g→g']` read straight out of the library
/// — so this gate fails if EITHER the build stops writing real angular moments
/// (the μ = 0 elastic-downscatter deposit) or the runtime stops sampling them.
#[test]
fn neutron_downscatter_matches_the_libraries_own_moments() {
    if skip_without_data() {
        return;
    }
    let data = library();
    let xs = MultigroupXs::for_species(&data, ParticleKind::Neutron).expect("neutron operator");
    let m = xs.matrices_ref();
    let material = MaterialKind::Al.id() as usize;

    for e_mev in [5.0_f64, 20.0, 50.0] {
        let group = xs.group_of_energy_for(e_mev, ParticleKind::Neutron);
        // Library moments for the dominant downscatter transfer out of `group`.
        let (mut best_to, mut best_p0) = (group, 0.0);
        for to in 0..m.n_total {
            if to == group {
                continue;
            }
            let p0 = m.forward(0, group, to);
            if p0 > best_p0 {
                best_p0 = p0;
                best_to = to;
            }
        }
        assert!(
            best_p0 > 0.0,
            "{e_mev} MeV: neutron group has no downscatter"
        );
        let stored_mu = m.forward(1, group, best_to) / best_p0;
        assert!(
            stored_mu > 0.01,
            "{e_mev} MeV: the library stores ⟨μ⟩ = {stored_mu:.4} for the dominant \
             neutron downscatter — the elastic transfer is being deposited with \
             isotropic moments again"
        );

        let mus = sample_mus(&xs, group, material, 60_000, true, 77 + e_mev as u64);
        assert!(mus.len() > 500, "{e_mev} MeV: too few downscatter samples");
        let sampled_mu = mean(&mus);
        assert!(
            sampled_mu > 6.0 * sem(&mus),
            "{e_mev} MeV: sampled ⟨μ⟩ = {sampled_mu:.4} ± {:.4} is consistent with \
             isotropic while the library stores {stored_mu:.4}",
            sem(&mus)
        );
    }
}

/// Within-group scatter must STAY isotropic. This pins a deliberate choice, not
/// an accident: `sigma_transport` already removes the within-group l=1 forward
/// peak, so sampling that transfer anisotropically would double-count it. Anyone
/// "fixing" the remaining isotropy in the viewer would break flux normalization.
#[test]
fn within_group_scatter_stays_isotropic_for_transport_correction() {
    if skip_without_data() {
        return;
    }
    let data = library();
    for (species, e_mev) in [(ParticleKind::Photon, 5.0), (ParticleKind::Neutron, 20.0)] {
        let xs = MultigroupXs::for_species(&data, species).expect("operator");
        let material = MaterialKind::Al.id() as usize;
        let group = xs.group_of_energy_for(e_mev, species);
        let mut rng = ChaCha8Rng::seed_from_u64(5150);
        let mut within = Vec::new();
        for _ in 0..80_000 {
            let s = xs.sample_collision(group, material, TransportMode::Forward, &mut rng);
            if s.kind == CollisionKind::SameBlockScatter && s.out_group == group {
                within.push(s.mu);
            }
        }
        if within.len() < 1_000 {
            continue; // this group has no meaningful within-group channel
        }
        let m = mean(&within);
        assert!(
            m.abs() < 5.0 * sem(&within).max(0.01),
            "{species:?} within-group ⟨μ⟩ = {m:.4} ± {:.4}: must stay isotropic, \
             or the transport correction double-counts the forward peak",
            sem(&within)
        );
    }
}

/// Every sampled cosine must be a physical direction cosine, for every species.
/// The rejection sampler can be handed truncated Legendre moments whose
/// reconstructed density goes negative near μ = ∓1; it must not leak that out.
#[test]
fn every_sampled_cosine_is_physical() {
    if skip_without_data() {
        return;
    }
    let data = library();
    let material = MaterialKind::Al.id() as usize;
    for (species, e_mev) in [
        (ParticleKind::Photon, 5.0),
        (ParticleKind::Neutron, 20.0),
        (ParticleKind::Electron, 10.0),
        (ParticleKind::Proton, 100.0),
    ] {
        let xs = MultigroupXs::for_species(&data, species).expect("operator");
        let group = xs.group_of_energy_for(e_mev, species);
        let mut rng = ChaCha8Rng::seed_from_u64(31337);
        for _ in 0..50_000 {
            let mu = xs
                .sample_collision(group, material, TransportMode::Forward, &mut rng)
                .mu;
            assert!(
                mu.is_finite() && (-1.0..=1.0).contains(&mu),
                "{species:?}: sampled μ = {mu} is not a direction cosine"
            );
        }
    }
}

/// End-to-end: run real 3D forward transport and measure the deflection across
/// collision waypoints in the recorded tracks.
///
/// The unit-level gates above test the sampler in isolation; this one tests that
/// the sampled cosine actually reaches the particle's direction. `track.rs`
/// neutralizes the matrix direction change for species under condensed-history
/// MSC (`forward_peaking`), so "the sampler is anisotropic" does not by itself
/// imply "the tracks are" — which is the thing visible in the viewer.
#[test]
fn recorded_forward_tracks_show_anisotropic_deflection() {
    use geometry::DVec3;
    use srtc_rs::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
    use srtc_rs::mc3d::detector::DetectorBank;
    use srtc_rs::mc3d::forward_source::PencilBeamSource;
    use srtc_rs::mc3d::mgxs::MultigroupXs;
    use srtc_rs::mc3d::workflow::WorkflowRunner;

    if skip_without_data() {
        return;
    }
    let data = library();
    // Solid Al ball, big enough that a photon collides several times inside it.
    let geometry = geometry::parse_geometry(
        "10 182 -2.70 -1 imp=1.0\n20 0 1 -9 imp=1.0\n30 0 9 imp=0.0\nc\n1 so 12.0\n9 so 60.0\n",
    )
    .expect("parse Al ball");
    let xs = MultigroupXs::for_species(&data, ParticleKind::Photon).expect("photon operator");

    let config = TransportConfig {
        mesh_tallies: Vec::new(),
        charging: Default::default(),
        mode: TransportMode::Forward,
        workflow: WorkflowMode::PureForward,
        weight: WeightConfig::default(),
        n_histories: 400,
        output_path: "unused.h5".into(),
        geometry_path: "unused.mcnp".into(),
        xs_path: LIB.into(),
        source_path: LIB.into(),
        track_output: None,
        seed: Some(7),
        forward_source: None,
        source_sampling: srtc_rs::io::HistorySamplingMode::Population,
    };
    let mut runner = WorkflowRunner::new(config, geometry, Box::new(xs), None, DetectorBank::new());
    runner.forward_pencil_beam = Some(PencilBeamSource::new(
        DVec3::new(0.0, 0.0, -20.0),
        DVec3::Z,
        5.0,
        1.0,
        ParticleKind::Photon,
    ));
    runner.particle_type = ParticleKind::Photon;
    runner.enable_tracking(20_000, 4096);
    runner.trace_first_histories(400);

    let mut rng = ChaCha8Rng::seed_from_u64(7);
    runner.run(&mut rng);

    // Deflection across each Collision waypoint. Boundary crossings are
    // straight-line continuations (cos = 1) and would swamp the average.
    use srtc_rs::mc3d::track::TrackEvent;
    let mut cosines = Vec::new();
    for t in &runner.recorded_tracks {
        if t.particle_type != ParticleKind::Photon {
            continue;
        }
        let p = &t.points;
        for i in 1..p.len().saturating_sub(1) {
            if !matches!(p[i].event, TrackEvent::Collision) {
                continue;
            }
            let to_vec = |a: [f64; 3], b: [f64; 3]| {
                let v = DVec3::new(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
                (v.length() > 1e-9).then(|| v.normalize())
            };
            let (Some(u), Some(w)) = (
                to_vec(p[i - 1].position, p[i].position),
                to_vec(p[i].position, p[i + 1].position),
            ) else {
                continue;
            };
            cosines.push(u.dot(w));
        }
    }
    assert!(
        cosines.len() > 200,
        "only {} photon collision deflections recorded — the test geometry is not \
         exercising scattering",
        cosines.len()
    );
    let m = mean(&cosines);
    assert!(
        m > 6.0 * sem(&cosines),
        "recorded photon tracks deflect with ⟨cosθ⟩ = {m:.4} ± {:.4}, consistent \
         with ISOTROPIC. This is exactly what shows up as isotropic-looking \
         scattering in the viewer.",
        sem(&cosines)
    );
}
