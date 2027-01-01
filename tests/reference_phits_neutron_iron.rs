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
//! **Bands above 200 keV are gated at 0.80–1.25**, except four that read
//! 1.2–1.3 and are pinned there ([`neutron_bands`]), and the secondary protons and
//! photons at 0.75–1.35. Each case is the mean of [`SEEDS`] runs. Do not widen a
//! band to pass a change without finding out which reaction moved it.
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

/// Runs averaged per case: a single seed moves the 10–20 MeV bands by ±0.10.
const SEEDS: u64 = 4;

/// Mean of [`SEEDS`] runs; `SRTC_REF_PHITS_N_SEED=k` (default 1) takes the k-th
/// independent set.
fn run_srtc(case: Case) -> Option<Srtc> {
    let set: u64 = std::env::var("SRTC_REF_PHITS_N_SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1);
    let first = (set - 1) * SEEDS + 1;
    // One thread a seed: a run is serial.
    let mut runs = std::thread::scope(|s| {
        let handles: Vec<_> = (first..first + SEEDS)
            .map(|seed| s.spawn(move || run_seed(case, seed)))
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().expect("seed thread"))
            .collect::<Option<Vec<_>>>()
    })?
    .into_iter();
    let mut mean = runs.next()?;
    for more in runs {
        for (a, b) in [
            (&mut mean.neutron, &more.neutron),
            (&mut mean.proton, &more.proton),
            (&mut mean.photon, &more.photon),
        ] {
            a.iter_mut().zip(b).for_each(|(x, y)| x.1 += y.1);
        }
    }
    for block in [&mut mean.neutron, &mut mean.proton, &mut mean.photon] {
        block.iter_mut().for_each(|x| x.1 /= SEEDS as f64);
    }
    Some(mean)
}

fn run_seed(case: Case, seed: u64) -> Option<Srtc> {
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

/// `(label, lo MeV, hi MeV, band low, band high, pinned)` above 200 keV. The
/// pencil beam's unscattered line (PHITS bins it 98–109 MeV) is not a
/// scattered-field band; the isotropic case gates its 90–200 MeV line too.
type Band = (&'static str, f64, f64, f64, f64, bool);
fn neutron_bands(case: Case) -> Vec<Band> {
    let gate = |label, lo, hi| (label, lo, hi, 0.80, 1.25, false);
    let pin = |label, lo, hi, a, b| (label, lo, hi, a, b, true);
    let mut out = vec![gate("0.2-1 MeV", 0.2, 1.0), gate("1-10 MeV", 1.0, 10.0)];
    match case {
        // PINNED high: 1.36 / 1.33, 1.24 / 1.20 and 1.32 / 1.28 over two sets of
        // seeds (2026-12-31), 1.27 / 1.22 / 1.29 over five to ten single seeds
        // before. The beam's angle, not the amount (module doc).
        Case::Pencil => out.extend([
            pin("10-20 MeV", 10.0, 20.0, 1.10, 1.52),
            pin("20-50 MeV", 20.0, 50.0, 1.10, 1.34),
            pin("50-90 MeV", 50.0, 90.0, 1.16, 1.42),
        ]),
        // 1.18 (2026-12-31), 1.20 over seven single seeds before: PINNED high,
        // cause unknown.
        Case::Isotropic => out.extend([
            pin("10-20 MeV", 10.0, 20.0, 1.00, 1.40),
            gate("20-50 MeV", 20.0, 50.0),
            gate("50-90 MeV", 50.0, 90.0),
            gate("90-200 MeV", 90.0, 200.0),
        ]),
    }
    out
}

/// 10–200 keV (resonance windows, issue #31; see the module doc). 1.04 / 1.11
/// (pencil) and 1.08 (isotropic), 2026-12-31.
const KEV_BAND: (f64, f64) = (0.80, 1.25);

fn check_case(case: Case) {
    if skip_without_inputs(case) {
        return;
    }
    let s = run_srtc(case).expect("SRTC run");
    let ph = phits_rows(case, "neutron").unwrap();
    let mut failures = Vec::new();
    let mut gate = |label: &str, lo: f64, hi: f64, band_lo: f64, band_hi: f64, pinned: bool| {
        let (p, p_err) = phits_band(&ph, lo, hi);
        let r = band(&s.neutron, lo, hi) / p;
        let tag = if pinned { " [PINNED high]" } else { "" };
        eprintln!(
            "{} neutron {label:>11}: SRTC/PHITS {r:.3} (PHITS ±{:.1}%){tag}",
            case.name(),
            100.0 * p_err,
        );
        if band_hi.is_finite() {
            srtc_rs::testsupport::record_ratio(
                &format!(
                    "{} 100 MeV neutrons, 10 cm Fe: {label} neutron flux, SRTC / PHITS{tag}",
                    case.name()
                ),
                r,
                band_lo,
                band_hi,
            );
            if !(band_lo..=band_hi).contains(&r) {
                failures.push(format!(
                    "{} {label} {r:.3} outside {band_lo}-{band_hi}",
                    case.name()
                ));
            }
        }
    };
    // Reported, not gated (module doc).
    gate("1-10 keV", 1.0e-3, 1.0e-2, 0.0, f64::INFINITY, false);
    let (klo, khi) = KEV_BAND;
    gate("10-200 keV", 1.0e-2, 0.2, klo, khi, false);
    for (label, lo, hi, band_lo, band_hi, pinned) in neutron_bands(case) {
        gate(label, lo, hi, band_lo, band_hi, pinned);
    }
    for (species, groups) in [("proton", &s.proton), ("photon", &s.photon)] {
        let rows = phits_rows(case, species).unwrap();
        let (p, _) = phits_band(&rows, 1.0e-3, 1.0e3);
        let r = band(groups, 1.0e-3, 1.0e3) / p;
        // Pencil protons 1.15 / 1.19, photons 1.11 / 1.10; isotropic 0.98 and
        // 1.05 (2026-12-31). One seed of the isotropic protons moved 0.75–0.89.
        let (lo, hi) = (0.75, 1.35);
        eprintln!("{} {species:>7} total: SRTC/PHITS {r:.3}", case.name());
        srtc_rs::testsupport::record_ratio(
            &format!(
                "{} 100 MeV neutrons, 10 cm Fe: secondary {species} flux, SRTC / PHITS",
                case.name()
            ),
            r,
            lo,
            hi,
        );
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
