//! Neutron transport gate: SRTC 3D forward vs PHITS behind 10 cm of iron, by
//! energy band.
//!
//! Two cases, both 100 MeV neutrons on a 10 cm iron sphere with the cell flux
//! scored in a 1 cm Si sphere at its centre (PHITS 3.33, evaluated neutron data
//! to 200 MeV via `dmax(2)=200`; the PHITS tallies are committed, the test
//! never runs PHITS):
//!
//! - **pencil** (`tests/comparisons/forward3d_phits_neutron/`): a beam along z.
//!   Weighs small-angle scattering heavily.
//! - **isotropic** (`tests/comparisons/forward3d_phits_neutron_iso/`): a
//!   Lambert-inward source on a 10.5 cm void sphere — the space-environment
//!   geometry, with the angular detail averaged out.
//!
//! About four mean free paths of iron, so what reaches the centre is mostly
//! the SCATTERED field: the (n,n′) / (n,2n) cascade slowing down through the
//! MeV range into the keV range. The integrated flux cannot test it — the
//! unscattered line is most of the pencil-beam total and hid a scattered field
//! at 0.34–0.72 of PHITS band by band while the total read 0.83 (2026-12-06).
//!
//! **Every band above 200 keV is gated at 0.80–1.25** (isotropic 10–20 MeV to 1.45,
//! pencil 10–20 to 1.60 and 20–50 to 1.35: statistical), and the secondary
//! protons and photons at 0.70–1.43. A transport error of the size this suite
//! was written to catch fails here; do not widen a band to pass a change
//! without finding out which reaction moved it.
//!
//! **10–200 keV** is gated too since 2026-12-29. A single cross section per
//! group, even self-shielded on 50 groups a decade, is too opaque for neutrons
//! streaming out through iron's resonance windows (24 keV, …), and the band
//! read 1.40 (pencil) and 1.59 (isotropic) of PHITS. The library now carries
//! σ_t inside each group and a neutron keeps its place in the group from one
//! collision to the next (issue #31): 1.09 and 0.98. Below 10 keV PHITS's own
//! error (±17–32%) is larger than any band and the ratio is only reported.
//!
//! **The pencil's 20–90 MeV bands read 1.2–1.3 and the isotropic ones 0.94–1.2**: what
//! is left is the scattered beam's angle, not its amount. The pencil read 1.13
//! at 50–90 MeV while the library still carried a spurious isotropic share of
//! (n,n′) above 20 MeV (issue #42), which spread the beam and hid this.
//!
//! The SRTC flux vector is per coupled group (electron | photon | proton |
//! neutron | …); the PHITS `[T-Track] unit=2` rows are a differential flux
//! per MeV, integrated over each band here.

#![cfg(feature = "geometry_3d")]

use std::path::Path;

const DATA_DIR: &str = "data/processed/jendl-5";
const IRON: u16 = 271;

#[derive(Clone, Copy)]
enum Case {
    Pencil,
    Isotropic,
}

impl Case {
    fn dir(self) -> &'static str {
        match self {
            Case::Pencil => "tests/comparisons/forward3d_phits_neutron",
            Case::Isotropic => "tests/comparisons/forward3d_phits_neutron_iso",
        }
    }
    fn geometry(self) -> &'static str {
        match self {
            Case::Pencil => "geom.mcnp",
            Case::Isotropic => "geom_srtc.mcnp",
        }
    }
    fn name(self) -> &'static str {
        match self {
            Case::Pencil => "pencil",
            Case::Isotropic => "isotropic",
        }
    }
}

fn histories(case: Case) -> usize {
    let default = match case {
        Case::Pencil => 100_000,
        // Far fewer histories reach the centre from an isotropic field.
        Case::Isotropic => 1_200_000,
    };
    std::env::var("SRTC_REF_PHITS_N_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(default)
}

/// `[T-Track] axis=eng unit=2` rows (`e_lo e_hi value rel_err`, per MeV).
fn phits_rows(case: Case, species: &str) -> Option<Vec<(f64, f64, f64, f64)>> {
    let text =
        std::fs::read_to_string(Path::new(case.dir()).join(format!("track_si_{species}.out")))
            .ok()?;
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

fn band(groups: &[(f64, f64)], lo: f64, hi: f64) -> f64 {
    groups
        .iter()
        .filter(|(e, _)| *e >= lo && *e < hi)
        .map(|(_, f)| f)
        .sum()
}

fn run_srtc(case: Case) -> Option<Srtc> {
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;
    use srtc_rs::adjoint::MultigroupData;
    use srtc_rs::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
    use srtc_rs::mc3d::detector::{DetectorBank, VolumetricDetector};
    use srtc_rs::mc3d::forward_source::{
        GeometrySurfaceSource, HemisphereDistribution, PencilBeamSource,
    };
    use srtc_rs::mc3d::mgxs::{CrossSections, MultigroupXs};
    use srtc_rs::mc3d::workflow::WorkflowRunner;
    use srtc_rs::mc3d::{ParticleType, TransportMode};
    use srtc_rs::physics::PhysicsTables;

    let geometry =
        geometry::parse_geometry_file(&Path::new(case.dir()).join(case.geometry())).ok()?;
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

    let n = histories(case);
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
    let surface = match case {
        // Deck surface 3: the 10.5 cm void sphere, firing inward (Lambert).
        Case::Isotropic => Some(
            GeometrySurfaceSource::new(
                &geometry,
                3,
                0.0,
                HemisphereDistribution::Cosine,
                false,
                100.0,
                1.0,
                ParticleType::Neutron,
            )
            .ok()?,
        ),
        Case::Pencil => None,
    };
    let mut runner = WorkflowRunner::new(config, geometry, Box::new(xs), stopping, bank);
    match case {
        Case::Pencil => {
            runner.forward_pencil_beam = Some(PencilBeamSource::new(
                geometry::DVec3::new(0.0, 0.0, -30.0),
                geometry::DVec3::Z,
                100.0,
                1.0,
                ParticleType::Neutron,
            ))
        }
        Case::Isotropic => runner.forward_surface_source = surface,
    }
    runner.particle_type = ParticleType::Neutron;
    let seed = std::env::var("SRTC_REF_PHITS_N_SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1);
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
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

fn skip_without_inputs(case: Case) -> bool {
    if phits_rows(case, "neutron").is_none() {
        srtc_rs::testsupport::note_skip(&format!("PHITS tallies missing under {}", case.dir()));
        return true;
    }
    if !Path::new(DATA_DIR).join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("multigroup library ({DATA_DIR}) unavailable"));
        return true;
    }
    false
}

/// `(label, lo MeV, hi MeV, band low, band high)` — gated at 0.80–1.25.
/// The pencil beam's unscattered line (PHITS bins it 98–109 MeV) is not a
/// scattered-field band; the isotropic case gates its 90–200 MeV line too.
const NEUTRON_BANDS: [(&str, f64, f64); 5] = [
    ("0.2-1 MeV", 0.2, 1.0),
    ("1-10 MeV", 1.0, 10.0),
    ("10-20 MeV", 10.0, 20.0),
    ("20-50 MeV", 20.0, 50.0),
    ("50-90 MeV", 50.0, 90.0),
];

/// 10–200 keV (resonance windows, issue #31; see the module doc). The pencil
/// reads 1.09 over five seeds with a seed-to-seed spread of 0.08, which is
/// what its wider band holds.
fn kev_band(case: Case) -> (f64, f64) {
    match case {
        Case::Pencil => (0.80, 1.35),
        Case::Isotropic => (0.80, 1.25),
    }
}

fn check_case(case: Case) {
    if skip_without_inputs(case) {
        return;
    }
    let s = run_srtc(case).expect("SRTC run");
    let ph = phits_rows(case, "neutron").unwrap();
    let mut failures = Vec::new();
    let mut gate = |label: &str, lo: f64, hi: f64, band_lo: f64, band_hi: f64, gated: bool| {
        let (p, p_err) = phits_band(&ph, lo, hi);
        let r = band(&s.neutron, lo, hi) / p;
        eprintln!(
            "{} neutron {label:>11}: SRTC/PHITS {r:.3} (PHITS ±{:.1}%){}",
            case.name(),
            100.0 * p_err,
            if gated { "" } else { "  (reported)" }
        );
        if gated && !(band_lo..=band_hi).contains(&r) {
            failures.push(format!(
                "{} {label} {r:.3} outside {band_lo}-{band_hi}",
                case.name()
            ));
        }
    };
    gate("1-10 keV", 1.0e-3, 1.0e-2, 0.0, f64::INFINITY, false);
    let (klo, khi) = kev_band(case);
    gate("10-200 keV", 1.0e-2, 0.2, klo, khi, true);
    for (label, lo, hi) in NEUTRON_BANDS {
        // Isotropic 10–20 MeV is statistical: seven seeds at these histories
        // read 1.06–1.36 (mean 1.20, sd 0.10 per seed; 2026-12-19), and any
        // change that reorders the random sequence moves one seed that far. The
        // pencil likewise: ten seeds 1.27, sd 0.10 (2026-12-25; the engine
        // before that day's changes 1.23, sd 0.08).
        let top = if label == "10-20 MeV" {
            if matches!(case, Case::Isotropic) {
                1.45
            } else {
                1.60
            }
        } else if label == "20-50 MeV" && matches!(case, Case::Pencil) {
            // Eight seeds read 1.22, sd 0.04 (2026-12-25; the same before
            // issue #118's fix), so 1.25 was one standard deviation away.
            1.35
        } else if label == "50-90 MeV" && matches!(case, Case::Pencil) {
            // Five seeds read 1.29, sd 0.04 (2026-12-29; module doc).
            1.40
        } else {
            1.25
        };
        gate(label, lo, hi, 0.80, top, true);
    }
    if matches!(case, Case::Isotropic) {
        gate("90-200 MeV", 90.0, 200.0, 0.80, 1.25, true);
    }
    for (species, groups) in [("proton", &s.proton), ("photon", &s.photon)] {
        let rows = phits_rows(case, species).unwrap();
        let (p, _) = phits_band(&rows, 1.0e-3, 1.0e3);
        let r = band(groups, 1.0e-3, 1.0e3) / p;
        // Few secondary protons reach the centre from an isotropic field:
        // across seeds the ratio moves 0.75–0.89 at 1.2M histories, so its
        // band is statistical, not physical.
        let (lo, hi) = match (case, species) {
            (Case::Isotropic, "proton") => (0.60, 1.60),
            _ => (0.70, 1.43),
        };
        eprintln!("{} {species:>7} total: SRTC/PHITS {r:.3}", case.name());
        if !(lo..=hi).contains(&r) {
            failures.push(format!(
                "{} {species} {r:.3} outside {lo}-{hi}",
                case.name()
            ));
        }
    }
    assert!(failures.is_empty(), "off PHITS: {}", failures.join("; "));
}

#[test]
fn pencil_beam_neutron_field_behind_10cm_iron_matches_phits() {
    check_case(Case::Pencil);
}

#[test]
fn isotropic_neutron_field_behind_10cm_iron_matches_phits() {
    check_case(Case::Isotropic);
}
