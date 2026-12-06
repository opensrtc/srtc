//! Low-energy neutron transport gate: SRTC 3D forward vs PHITS, by energy band.
//!
//! 100 MeV neutron pencil into a 10 cm iron sphere, cell flux in a 1 cm Si
//! sphere at its centre (`tests/comparisons/forward3d_phits_neutron/`, PHITS
//! 3.33 with evaluated neutron data to 200 MeV, `dmax(2)=200`; the PHITS
//! tallies are committed, the test never runs PHITS). About four mean free
//! paths of iron, so what reaches the centre is mostly the SCATTERED field:
//! the (n,n′) / (n,2n) cascade slowing down through the MeV range into the
//! keV range. It is the check the integrated flux cannot be — the
//! unscattered 100 MeV line carries ~85% of the total and hid a scattered
//! field at 0.34–0.72 of PHITS band by band (0.01 below 100 keV) while the
//! total read 0.83 (2026-12-06: the multigroup operator moved every sub-20
//! MeV non-elastic neutron one group down).
//!
//! **Every band is gated.** A transport error of that size in any band of
//! the neutron field fails here; do not widen a band to pass a change without
//! finding out which reaction moved it. Secondary protons and photons are
//! gated by their own bands below.
//!
//! The SRTC flux vector is per coupled group (electron | photon | proton |
//! neutron | …); the PHITS `[T-Track] unit=2` rows are a differential flux
//! per MeV, integrated over each band here.

#![cfg(feature = "geometry_3d")]

use std::path::Path;

const CASE_DIR: &str = "tests/comparisons/forward3d_phits_neutron";
const DATA_DIR: &str = "data/processed/jendl-5";
const IRON: u16 = 271;

fn histories() -> usize {
    std::env::var("SRTC_REF_PHITS_N_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(100_000)
}

/// `[T-Track] axis=eng unit=2` rows (`e_lo e_hi value rel_err`, per MeV).
fn phits_rows(species: &str) -> Option<Vec<(f64, f64, f64, f64)>> {
    let text = std::fs::read_to_string(Path::new(CASE_DIR).join(format!("track_si_{species}.out"))).ok()?;
    let rows: Vec<_> = text
        .lines()
        .filter_map(|line| {
            let f: Vec<&str> = line.split_whitespace().collect();
            if f.len() != 4 {
                return None;
            }
            let v: Vec<f64> = f.iter().filter_map(|x| x.parse().ok()).collect();
            (v.len() == 4 && v[1] > v[0] && v[2] >= 0.0).then(|| (v[0], v[1], v[2], v[3]))
        })
        .collect();
    (!rows.is_empty()).then_some(rows)
}

/// PHITS flux in [lo, hi) MeV (bins assigned by their geometric centre) and
/// its relative standard error.
fn phits_band(rows: &[(f64, f64, f64, f64)], lo: f64, hi: f64) -> (f64, f64) {
    let (mut sum, mut var) = (0.0, 0.0);
    for &(a, b, v, err) in rows {
        let c = (a * b).sqrt();
        if c >= lo && c < hi {
            let x = v * (b - a);
            sum += x;
            var += (x * err) * (x * err);
        }
    }
    (sum, if sum > 0.0 { var.sqrt() / sum } else { 0.0 })
}

struct Srtc {
    /// (midpoint MeV, flux per source) per group, per species.
    neutron: Vec<(f64, f64)>,
    proton: Vec<(f64, f64)>,
    photon: Vec<(f64, f64)>,
}

impl Srtc {
    fn band(groups: &[(f64, f64)], lo: f64, hi: f64) -> f64 {
        groups
            .iter()
            .filter(|(e, _)| *e >= lo && *e < hi)
            .map(|(_, f)| f)
            .sum()
    }
}

fn run_srtc() -> Option<Srtc> {
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;
    use srtc_rs::adjoint::MultigroupData;
    use srtc_rs::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
    use srtc_rs::mc3d::detector::{DetectorBank, VolumetricDetector};
    use srtc_rs::mc3d::forward_source::PencilBeamSource;
    use srtc_rs::mc3d::mgxs::{CrossSections, MultigroupXs};
    use srtc_rs::mc3d::workflow::WorkflowRunner;
    use srtc_rs::mc3d::{ParticleType, TransportMode};
    use srtc_rs::physics::PhysicsTables;

    let geometry = geometry::parse_geometry_file(&Path::new(CASE_DIR).join("geom.mcnp")).ok()?;
    let mg = MultigroupData::load(Path::new(DATA_DIR)).ok()?;
    let m = mg.material(IRON)?;
    let structures = [
        MultigroupData::electron_structure(m),
        MultigroupData::photon_structure(m),
        MultigroupData::hadron_structure(m),
        MultigroupData::neutron_structure(m),
    ];
    let xs = MultigroupXs::for_coupled_all(&mg).ok()?;
    let stopping = PhysicsTables::load(Path::new(DATA_DIR)).ok();

    let n_groups = xs.n_groups();
    let mut det = VolumetricDetector::new(1, "si_sphere".to_string(), 0, n_groups);
    let v = geometry.region_volume(0, 200_000)?;
    let rho = geometry
        .regions
        .first()
        .map(|r| xs.material_density_g_cm3(r.material_id))?;
    det.region_volume = v.volume_cm3;
    det.region_mass = v.volume_cm3 * rho;
    let mut bank = DetectorBank::new();
    bank.volumetric_detectors.push(det);

    let n = histories();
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
    };
    let mut runner = WorkflowRunner::new(config, geometry, Box::new(xs), stopping, bank);
    runner.forward_pencil_beam = Some(PencilBeamSource::new(
        geometry::DVec3::new(0.0, 0.0, -30.0),
        geometry::DVec3::Z,
        100.0,
        1.0,
        ParticleType::Neutron,
    ));
    runner.particle_type = ParticleType::Neutron;
    let mut rng = ChaCha8Rng::seed_from_u64(1);
    runner.run(&mut rng);

    let flux = &runner.detectors.volumetric_detectors[0].flux;
    let mut offset = 0;
    let mut blocks = Vec::new();
    for gs in &structures {
        let groups: Vec<(f64, f64)> = (0..gs.n_groups())
            .map(|g| (gs.midpoint_energy(g) / 1.0e6, flux[offset + g] / n as f64))
            .collect();
        offset += gs.n_groups();
        blocks.push(groups);
    }
    let neutron = blocks.pop()?;
    let proton = blocks.pop()?;
    let photon = blocks.pop()?;
    Some(Srtc {
        neutron,
        proton,
        photon,
    })
}

fn skip_without_inputs() -> bool {
    if phits_rows("neutron").is_none() {
        srtc_rs::testsupport::note_skip(&format!("PHITS tallies missing under {CASE_DIR}"));
        return true;
    }
    if !Path::new(DATA_DIR).join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("multigroup library ({DATA_DIR}) unavailable"));
        return true;
    }
    false
}

/// `(label, lo MeV, hi MeV, band low, band high)`. The 97–103 MeV band is the
/// unscattered beam line (PHITS bins it 97.9–108 MeV, centre 103), so the
/// scattered bands stop at 90 MeV.
const NEUTRON_BANDS: [(&str, f64, f64, f64, f64); 6] = [
    ("1-100 keV", 1.0e-3, 0.1, 0.75, 1.33),
    ("0.1-1 MeV", 0.1, 1.0, 0.80, 1.25),
    ("1-10 MeV", 1.0, 10.0, 0.80, 1.25),
    ("10-20 MeV", 10.0, 20.0, 0.80, 1.25),
    ("20-50 MeV", 20.0, 50.0, 0.80, 1.25),
    ("50-90 MeV", 50.0, 90.0, 0.80, 1.25),
];

#[test]
fn neutron_field_behind_10cm_iron_matches_phits_band_by_band() {
    if skip_without_inputs() {
        return;
    }
    let ph = phits_rows("neutron").unwrap();
    let s = run_srtc().expect("SRTC run");
    let mut failures = Vec::new();
    for (label, lo, hi, band_lo, band_hi) in NEUTRON_BANDS {
        let (p, p_err) = phits_band(&ph, lo, hi);
        let r = Srtc::band(&s.neutron, lo, hi) / p;
        eprintln!("neutron {label:>10}: SRTC/PHITS {r:.3} (PHITS ±{:.1}%)", 100.0 * p_err);
        if !(band_lo..=band_hi).contains(&r) {
            failures.push(format!("{label} {r:.3} outside {band_lo}-{band_hi}"));
        }
    }
    assert!(failures.is_empty(), "neutron field off PHITS: {}", failures.join("; "));
}

/// Secondary protons (Fe (n,p) / (n,np) / MT5) and photons, total flux in
/// the Si sphere.
const SECONDARY_BANDS: [(&str, f64, f64); 2] = [("proton", 0.70, 1.43), ("photon", 0.70, 1.43)];

#[test]
fn secondary_protons_and_photons_behind_10cm_iron_match_phits() {
    if skip_without_inputs() {
        return;
    }
    let s = run_srtc().expect("SRTC run");
    let mut failures = Vec::new();
    for (species, band_lo, band_hi) in SECONDARY_BANDS {
        let ph = phits_rows(species).unwrap();
        let (p, _) = phits_band(&ph, 1.0e-3, 1.0e3);
        let groups = if species == "proton" { &s.proton } else { &s.photon };
        let r = Srtc::band(groups, 1.0e-3, 1.0e3) / p;
        eprintln!("{species:>7} total: SRTC/PHITS {r:.3}");
        if !(band_lo..=band_hi).contains(&r) {
            failures.push(format!("{species} {r:.3} outside {band_lo}-{band_hi}"));
        }
    }
    assert!(failures.is_empty(), "secondaries off PHITS: {}", failures.join("; "));
}
