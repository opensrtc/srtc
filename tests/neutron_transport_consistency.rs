//! The 3D Monte Carlo must reproduce its OWN neutron cross sections.
//!
//! These tests compare what the tracker does with what the multigroup library
//! it reads says should happen — no external reference code. A transport
//! that samples the collision rate, the scatter/absorb split, the secondary
//! multiplicity or the outgoing-group distribution differently from the
//! operator fails here whatever the physics data are. (Against PHITS the
//! scattered neutron field behind 10 cm of iron read a near-constant
//! 0.17–0.5 of PHITS from 1 keV to 90 MeV, 2026-12-06 — a ratio error, not a
//! data one, and nothing in the suite compared the transport with its own
//! cross sections.)
//!
//! **Infinite medium.** An isotropic point source deep inside a sphere of
//! iron far larger than a neutron's slowing-down length. With no leakage, the
//! volume-integrated group flux Φ_g [cm per source] obeys the P0 balance of
//! the operator itself,
//!
//! ```text
//!   ρ σ_t,g Φ_g = S_g + Σ_g' ρ T₀[g'→g] Φ_g'
//! ```
//!
//! (a transport correction shifts σ_t and the within-group T₀ alike and
//! cancels here). The tracker's track-length tally must converge to that
//! solution group by group.

#![cfg(feature = "geometry_3d")]

use std::path::Path;

const DATA_DIR: &str = "data/processed/jendl-5";
const IRON: u16 = 271;
const RHO_FE: f64 = 7.874;
/// Far beyond the slowing-down length of a 14 MeV neutron to 1 keV in iron
/// (tens of cm): leakage is negligible.
const RADIUS_CM: f64 = 400.0;

fn histories() -> usize {
    std::env::var("SRTC_NEUTRON_CONSISTENCY_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(20_000)
}

struct Operator {
    /// Neutron block offset in the coupled vector and its size.
    n0: usize,
    nn: usize,
    /// Photon block offset and size.
    g0: usize,
    ng: usize,
    bounds_g_mev: Vec<f64>,
    n_total: usize,
    sigma_total: Vec<f64>,
    t0: Vec<f64>,
    bounds_mev: Vec<f64>,
}

impl Operator {
    fn t0(&self, from: usize, to: usize) -> f64 {
        self.t0[from * self.n_total + to]
    }

    fn load() -> Option<Self> {
        let mg = srtc_rs::adjoint::MultigroupData::load(Path::new(DATA_DIR)).ok()?;
        let m = mg.material(IRON)?;
        let n0 = m.n_e() + m.n_g() + m.n_h();
        let nn = m.n_n();
        let n_total = m.n_total;
        Some(Self {
            n0,
            nn,
            g0: m.n_e(),
            ng: m.n_g(),
            bounds_g_mev: m.group_bounds_g.iter().map(|e| e / 1.0e6).collect(),
            n_total,
            sigma_total: m.sigma_total.clone(),
            t0: m.t_forward[..n_total * n_total].to_vec(),
            bounds_mev: m.group_bounds_neutron.iter().map(|e| e / 1.0e6).collect(),
        })
    }

    fn group_of(&self, e_mev: f64) -> usize {
        (0..self.nn)
            .find(|&g| e_mev <= self.bounds_mev[g] && e_mev > self.bounds_mev[g + 1])
            .expect("source energy on the neutron mesh")
    }

    /// Deterministic infinite-medium Φ_g (neutron block, P0), unit source in
    /// group `gs`. Gauss–Seidel; converges in a sweep or two (downscatter).
    fn infinite_medium(&self, gs: usize) -> Vec<f64> {
        let mut phi = vec![0.0; self.nn];
        for _ in 0..200 {
            let mut change = 0.0_f64;
            for g in 0..self.nn {
                let to = self.n0 + g;
                let mut src = if g == gs { 1.0 } else { 0.0 };
                for gp in 0..self.nn {
                    if gp != g {
                        src += RHO_FE * self.t0(self.n0 + gp, to) * phi[gp];
                    }
                }
                let removal = RHO_FE * (self.sigma_total[to] - self.t0(to, to));
                let new = if removal > 0.0 { src / removal } else { 0.0 };
                change = change.max((new - phi[g]).abs() / new.abs().max(1e-300));
                phi[g] = new;
            }
            if change < 1e-12 {
                break;
            }
        }
        phi
    }
}

impl Operator {
    /// The photon field the operator's own neutron field drives: n→γ
    /// production plus γ→γ scatter, P0, infinite medium. Photons the matrix
    /// does not carry (annihilation, bremsstrahlung of the secondary
    /// electrons) are absent — compare above 1 MeV only.
    fn infinite_medium_photons(&self, phi_n: &[f64]) -> Vec<f64> {
        let mut phi = vec![0.0; self.ng];
        for _ in 0..200 {
            let mut change = 0.0_f64;
            for g in 0..self.ng {
                let to = self.g0 + g;
                let mut src = 0.0;
                for (gn, f) in phi_n.iter().enumerate() {
                    src += RHO_FE * self.t0(self.n0 + gn, to) * f;
                }
                for gp in 0..self.ng {
                    if gp != g {
                        src += RHO_FE * self.t0(self.g0 + gp, to) * phi[gp];
                    }
                }
                let removal = RHO_FE * (self.sigma_total[to] - self.t0(to, to));
                let new = if removal > 0.0 { src / removal } else { 0.0 };
                change = change.max((new - phi[g]).abs() / new.abs().max(1e-300));
                phi[g] = new;
            }
            if change < 1e-12 {
                break;
            }
        }
        phi
    }
}

/// MC volume-integrated neutron flux per group [cm per source], and the
/// photon flux likewise.
fn run_mc_both(op: &Operator, e_mev: f64, n: usize) -> Option<(Vec<f64>, Vec<f64>)> {
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;
    use srtc_rs::adjoint::MultigroupData;
    use srtc_rs::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
    use srtc_rs::mc3d::detector::{DetectorBank, VolumetricDetector};
    use srtc_rs::mc3d::forward_source::IsotropicPointSource;
    use srtc_rs::mc3d::mgxs::{CrossSections, MultigroupXs};
    use srtc_rs::mc3d::workflow::WorkflowRunner;
    use srtc_rs::mc3d::{ParticleType, TransportMode};
    use srtc_rs::physics::PhysicsTables;

    let deck = format!(
        "c infinite-medium iron\n1 so {RADIUS_CM}\n99 so {}\nc cells\n10 {IRON} -{RHO_FE} -1 imp=1.0\n30 0 1 -99 imp=1.0\n100 0 99 imp=0.0\nFC1 NAME fe TYPE VOLUME region_id=0\n",
        RADIUS_CM + 10.0
    );
    let geometry = geometry::parse_geometry(&deck).ok()?;
    let mg = MultigroupData::load(Path::new(DATA_DIR)).ok()?;
    let xs = MultigroupXs::for_coupled_all(&mg).ok()?;
    let stopping = PhysicsTables::load(Path::new(DATA_DIR)).ok();
    let n_groups = xs.n_groups();
    let volume = 4.0 / 3.0 * std::f64::consts::PI * RADIUS_CM.powi(3);
    let mut det = VolumetricDetector::new(1, "fe".to_string(), 0, n_groups);
    det.region_volume = volume;
    det.region_mass = volume * RHO_FE;
    let mut bank = DetectorBank::new();
    bank.volumetric_detectors.push(det);
    let config = TransportConfig {
        mode: TransportMode::Forward,
        workflow: WorkflowMode::PureForward,
        weight: WeightConfig {
            weight_diagnostics: false,
            ..WeightConfig::default()
        },
        n_histories: n,
        output_path: "unused.h5".into(),
        geometry_path: "unused.mcnp".into(),
        xs_path: DATA_DIR.into(),
        source_path: DATA_DIR.into(),
        track_output: None,
        seed: None,
        forward_source: None,
        source_sampling: srtc_rs::io::HistorySamplingMode::Population,
        mesh_tallies: Vec::new(),
        charging: Default::default(),
        displacement_damage: Default::default(),
    };
    let mut runner = WorkflowRunner::new(config, geometry, Box::new(xs), stopping, bank);
    runner.forward_isotropic_point = Some(IsotropicPointSource::new(
        geometry::DVec3::ZERO,
        e_mev,
        1.0,
        ParticleType::Neutron,
    ));
    runner.particle_type = ParticleType::Neutron;
    let mut rng = ChaCha8Rng::seed_from_u64(7);
    runner.run(&mut rng);
    let flux = &runner.detectors.volumetric_detectors[0].flux;
    let per = |base: usize, len: usize| -> Vec<f64> {
        (0..len)
            .map(|g| flux[base + g] * volume / n as f64)
            .collect()
    };
    let protons: f64 = per(op.g0 + op.ng, op.n0 - op.g0 - op.ng).iter().sum();
    LAST_MC_PROTONS.with(|c| c.set(protons));
    Some((per(op.n0, op.nn), per(op.g0, op.ng)))
}

thread_local! {
    static LAST_MC_PROTONS: std::cell::Cell<f64> = const { std::cell::Cell::new(0.0) };
}

/// Broad lethargy bands so the per-band MC error is ≲ 1–2% at the default
/// history count.
const BANDS: [(f64, f64); 9] = [
    // Thermal (one group, 1e-5 – 0.1 eV) and epithermal: the neutron mesh
    // reaches thermal since 2026-12, so slowing-down and capture there are
    // checked too.
    (1.0e-11, 1.0e-7),
    (1.0e-7, 1.0e-3),
    (1.0e-3, 1.0e-2),
    (1.0e-2, 0.1),
    (0.1, 1.0),
    (1.0, 5.0),
    (5.0, 20.0),
    (20.0, 60.0),
    (60.0, 200.0),
];

fn band_sum(bounds: &[f64], v: &[f64], lo: f64, hi: f64) -> f64 {
    (0..v.len())
        .filter(|&g| {
            let mid = (bounds[g] * bounds[g + 1]).sqrt();
            mid >= lo && mid < hi
        })
        .map(|g| v[g])
        .sum()
}

/// The MC neutron flux from a source at `e_mev` against the operator's own
/// infinite-medium solution, band by band (bands holding < 2% of the flux
/// are reported, not gated: their MC error is larger than the band).
/// `run` names the run in the record: two tests make the 14 MeV one.
fn check_neutrons(run: &str, e_mev: f64, n: usize) -> Option<(Operator, Vec<f64>, Vec<f64>)> {
    if !Path::new(DATA_DIR).join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("multigroup library ({DATA_DIR}) unavailable"));
        return None;
    }
    let op = Operator::load().expect("iron in the library");
    let det = op.infinite_medium(op.group_of(e_mev));
    let (mc, mc_g) = run_mc_both(&op, e_mev, n).expect("MC run");
    let total: f64 = det.iter().sum();
    // Zero on a charged-particle library (no iron neutron data below ~230 MeV),
    // where every band would be passed over.
    assert!(
        total > 0.0,
        "{e_mev} MeV: the library has no neutron cross section to check"
    );
    let mut failures = Vec::new();
    let mut gated_flux = 0.0;
    for (lo, hi) in BANDS {
        let (d, m) = (
            band_sum(&op.bounds_mev, &det, lo, hi),
            band_sum(&op.bounds_mev, &mc, lo, hi),
        );
        if d <= 0.0 {
            continue;
        }
        let r = m / d;
        let gated = d >= 0.02 * total;
        if gated {
            gated_flux += d;
        }
        eprintln!(
            "{e_mev} MeV source | {lo:>7} - {hi:<5} MeV: operator Φ {d:.4e} cm  MC {m:.4e} cm  MC/operator {r:.3}{}",
            if gated { "" } else { "  (not gated)" }
        );
        if gated {
            let (least, most) = srtc_rs::testsupport::record_comparison(
                &format!("infinite iron, {run}, {lo:?}-{hi:?} MeV neutron flux: MC / own operator"),
                m,
                d,
                0.95,
                1.05,
            );
            if !(least..=most).contains(&r) {
                failures.push(format!(
                    "{lo}-{hi} MeV {r:.3} (limits {least:.3}-{most:.3})"
                ));
            }
        }
    }
    assert!(
        gated_flux > 0.9 * total,
        "{e_mev} MeV: the gated bands hold only {:.2} of the flux",
        gated_flux / total
    );
    let mt: f64 = mc.iter().sum();
    eprintln!(
        "{e_mev} MeV source | total: operator {total:.4e} MC {mt:.4e} ratio {:.3}",
        mt / total
    );
    assert!(
        failures.is_empty(),
        "{e_mev} MeV: MC neutron flux departs from its own operator: {}",
        failures.join("; ")
    );
    Some((op, det, mc_g))
}

/// Below the inelastic thresholds of iron's main isotope (0.847 MeV) a 1 MeV
/// neutron only scatters elastically (and off Fe-57's low levels) and is
/// captured: the collision rate and the elastic energy transfer alone.
#[test]
fn iron_infinite_medium_1_mev_matches_the_operator() {
    check_neutrons("1 MeV neutron source", 1.0, histories() / 2);
}

/// 14 MeV: (n,n′) continuum and (n,2n) — the multiplicity σ_s/σ_t > 1 that
/// the forward tracker's implicit capture clamped to 1 until 2026-12-06
/// (MC/operator 0.81 below 5 MeV).
#[test]
fn iron_infinite_medium_14_mev_matches_the_operator() {
    check_neutrons("14 MeV neutron source", 14.0, histories());
}

/// 100 MeV: the MT5 cascade, ν ≈ 2.5 neutrons per reaction.
#[test]
fn iron_infinite_medium_100_mev_matches_the_operator() {
    check_neutrons("100 MeV neutron source", 100.0, histories() / 2);
}

/// The photons the neutron field makes: the tracker's n→γ production and
/// γ transport against the operator's own coupled balance, above 1 MeV.
#[test]
fn iron_infinite_medium_14_mev_photons_match_the_operator() {
    let Some((op, det_n, mc_g)) = check_neutrons(
        "14 MeV neutron source of the photon test",
        14.0,
        histories(),
    ) else {
        return;
    };
    let det_g = op.infinite_medium_photons(&det_n);
    let mut failures = Vec::new();
    for (lo, hi, most) in [(1.0, 3.0, 1.12), (3.0, 10.0, 1.07)] {
        let (d, m) = (
            band_sum(&op.bounds_g_mev, &det_g, lo, hi),
            band_sum(&op.bounds_g_mev, &mc_g, lo, hi),
        );
        let r = m / d;
        eprintln!(
            "photons {lo} - {hi} MeV: operator Φ {d:.4e} cm  MC {m:.4e} cm  MC/operator {r:.3}"
        );
        // 1–3 MeV reads 1.06 at 80 000 histories (open, a few per cent high),
        // 3–10 MeV 1.00; the seed-to-seed spread at the gate's 20 000 is about
        // 0.02.
        let (least, most) = srtc_rs::testsupport::record_comparison(
            &format!(
                "infinite iron, 14 MeV neutron source, {lo:?}-{hi:?} MeV photon flux: \
                 MC / own operator"
            ),
            m,
            d,
            0.93,
            most,
        );
        if !(least..=most).contains(&r) {
            failures.push(format!(
                "{lo}-{hi} MeV {r:.3} (limits {least:.3}-{most:.3})"
            ));
        }
    }
    assert!(
        failures.is_empty(),
        "MC photon flux departs from its own operator: {}",
        failures.join("; ")
    );
}

/// Diagnostic (not gated): MC/operator total at the source energies in
/// `SRTC_NEUTRON_SCAN_E` (comma-separated MeV), to bracket a departure.
#[test]
#[ignore = "diagnostic scan; set SRTC_NEUTRON_SCAN_E"]
fn scan_source_energies() {
    let Ok(list) = std::env::var("SRTC_NEUTRON_SCAN_E") else {
        return;
    };
    let op = Operator::load().expect("iron in the library");
    for e in list.split(',').filter_map(|s| s.trim().parse::<f64>().ok()) {
        let det = op.infinite_medium(op.group_of(e));
        let (mc, _) = run_mc_both(&op, e, histories()).expect("MC");
        let (d, m): (f64, f64) = (det.iter().sum(), mc.iter().sum());
        let mp = LAST_MC_PROTONS.with(|c| c.get());
        if std::env::var("SRTC_NEUTRON_SCAN_GROUPS").is_ok() {
            for g in 0..op.nn {
                if det[g] > 1e-3 * d && op.bounds_mev[g + 1] > scan_floor() {
                    eprintln!(
                        "  g{g:3} {:7.2}-{:7.2} MeV operator {:.4e} MC {:.4e} ratio {:.3}",
                        op.bounds_mev[g + 1],
                        op.bounds_mev[g],
                        det[g],
                        mc[g],
                        mc[g] / det[g]
                    );
                }
            }
        }
        eprintln!("SCAN {e:>6} MeV: operator {d:.4e} MC {m:.4e} ratio {:.3}  MC proton track length {mp:.4e} cm", m / d);
    }
}

/// Lowest group edge [MeV] the diagnostic scan prints (`SRTC_NEUTRON_SCAN_FLOOR`).
fn scan_floor() -> f64 {
    std::env::var("SRTC_NEUTRON_SCAN_FLOOR")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(5.0)
}

/// The tracker's per-group collision rates against the operator's own arrays,
/// exactly (no Monte Carlo): in every neutron group of iron the flight
/// cross section is σ_t less the within-group correction the scatter side
/// subtracts, and the fraction of collisions that leave the group as a
/// neutron equals the operator's `(Σ_to T₀ − T₀[g,g]) / (σ_t − T₀[g,g])`.
///
/// Where the within-group P1 moment is negative (backward elastic at an
/// iron resonance) the stored σ_tr exceeds σ_t; until 2026-12-06 the tracker
/// flew on it while the scatter side took no correction, and in those groups
/// lost 3% of the neutrons per collision (infinite iron below 100 keV:
/// 0.95–0.97 of the operator, worse on CI's library).
#[test]
fn tracker_neutron_rates_equal_the_operator() {
    use srtc_rs::mc3d::mgxs::{CrossSections, MultigroupXs};
    use srtc_rs::mc3d::TransportMode;
    if !Path::new(DATA_DIR).join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("multigroup library ({DATA_DIR}) unavailable"));
        return;
    }
    let op = Operator::load().expect("iron");
    let mg = srtc_rs::adjoint::MultigroupData::load(Path::new(DATA_DIR)).unwrap();
    let xs = MultigroupXs::for_coupled_all(&mg).unwrap();
    let m = mg.material(IRON).unwrap();
    let mut bad = Vec::new();
    let mut checked = 0usize;
    for g in 0..op.nn {
        let from = op.n0 + g;
        let st = m.sigma_total[from];
        let self_el = op.t0(from, from);
        if st <= 0.0 || st - self_el <= 0.0 {
            continue;
        }
        checked += 1;
        let delta = (st - m.sigma_transport[from]).max(0.0);
        let flight = xs.sigma_total(from, IRON as usize) / RHO_FE;
        let scatter = xs.sigma_scatter(from, IRON as usize, TransportMode::Forward) / RHO_FE;
        let self_mc = (self_el - delta).max(0.0);
        let row: f64 = (0..op.nn).map(|t| op.t0(from, op.n0 + t)).sum();
        let op_leave = (row - self_el) / (st - self_el);
        let mc_leave = (scatter - self_mc) / (flight - self_mc);
        if flight > st * (1.0 + 1e-12) || (mc_leave - op_leave).abs() > 1e-9 * op_leave.max(1.0) {
            bad.push(format!(
                "g{g}: flight {flight:.5e} vs σ_t {st:.5e}, leave {mc_leave:.6} vs {op_leave:.6}"
            ));
        }
    }
    // Iron has a cross section in every group of a library with neutron data; a
    // charged-particle library has one above ~230 MeV only.
    assert_eq!(checked, op.nn, "neutron groups with a cross section");
    assert!(
        bad.is_empty(),
        "tracker rates depart from the operator: {}",
        bad.join("; ")
    );
}
