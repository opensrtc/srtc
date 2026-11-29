//! Helium in the multigroup 3D stack (multigroup schema 2).
//!
//! Until 2026-11-28 an alpha or ³He source in `srtc mc3d`, surface coupling or
//! a viewer job was placed in the PROTON block and transported as a proton: no
//! z², proton stopping, a range ~16× too long for a 100 MeV alpha in Al. These
//! gates pin the helium blocks against the two independent references the
//! repository has:
//!
//! * the ASTAR CSDA range (`PhysicsTables::csda_range_g_cm2`, the same alpha
//!   curve both stacks stop helium on), and
//! * the 1D continuous-energy forward MC (`TransportEngine`, straight-ahead
//!   slab, thin Al detector), whose helium nuclear physics is the same Geant4
//!   ion table the multigroup block is collapsed from.
//!
//! plus forward/adjoint reciprocity for an alpha source.

#![cfg(feature = "geometry_3d")]

use std::path::Path;

use geometry::DVec3;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::io::{
    GeometryConfig, HistorySamplingMode, PhysicsConfig, ScoringConfig, ShieldLayer,
    SimulationConfig, SourceConfig, SpectrumPoint, TransportConfig as Transport1d,
    TransportGeometry,
};
use srtc_rs::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
use srtc_rs::mc3d::detector::DetectorBank;
use srtc_rs::mc3d::forward_source::PencilBeamSource;
use srtc_rs::mc3d::mesh_tally::{MeshScore, MeshTally, MeshTallySpec};
use srtc_rs::mc3d::mgxs::MultigroupXs;
use srtc_rs::mc3d::slab::{build_shield_slab_geometry_with_mode, SiDetectorMode};
use srtc_rs::mc3d::workflow::WorkflowRunner;
use srtc_rs::mc3d::{ParticleType, TransportMode};
use srtc_rs::physics::{MaterialKind, ParticleKind, PhysicsTables};
use srtc_rs::transport::{RunRequest, TransportEngine};

const DATA: &str = "data/processed/jendl-5";
const AL_RHO: f64 = 2.699;

fn libraries() -> Option<(MultigroupData, PhysicsTables)> {
    let dir = Path::new(DATA);
    if !dir.join("multigroup_coupled.h5").is_file() || !dir.join("em_stopping.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("physics libraries ({DATA}) unavailable"));
        return None;
    }
    let mg = MultigroupData::load(dir).expect("multigroup");
    if !mg.materials[0].has_helium() {
        srtc_rs::testsupport::note_skip(
            "multigroup library has no helium blocks (schema 1) — rebuild with \
             `srtc data build-multigroup`",
        );
        return None;
    }
    let tables = PhysicsTables::load(dir).expect("pointwise tables");
    Some((mg, tables))
}

/// `usize` from the environment (diagnostic overrides), else `d`.
fn envu(k: &str, d: usize) -> usize {
    std::env::var(k)
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(d)
}

fn jobs() -> usize {
    std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1)
        .min(32)
}

fn config(n_histories: usize, mode: TransportMode, workflow: WorkflowMode) -> TransportConfig {
    TransportConfig {
        mesh_tallies: Vec::new(),
        charging: Default::default(),
        mode,
        workflow,
        weight: WeightConfig::default(),
        n_histories,
        output_path: "unused.h5".into(),
        geometry_path: "unused.mcnp".into(),
        xs_path: DATA.into(),
        source_path: DATA.into(),
        track_output: None,
        seed: None,
        forward_source: None,
        source_sampling: HistorySamplingMode::Population,
    }
}

/// 3D forward depth-dose [MeV/g per source] of a mono `particle` pencil beam
/// normally incident on an Al slab `t_cm` thick, in `n` equal z bins of a
/// 2 × 2 cm column on the beam axis. Returns (bin centres [g/cm²], dose).
fn depth_dose_3d(
    mg: &MultigroupData,
    tables: &PhysicsTables,
    particle: ParticleType,
    e0: f64,
    t_cm: f64,
    n: usize,
    histories: usize,
    seed: u64,
) -> (Vec<f64>, Vec<f64>) {
    depth_dose_3d_w(mg, tables, particle, e0, t_cm, n, histories, seed, 1.0)
}

/// [`depth_dose_3d`] scored in a column of half-width `half_width` [cm]. A
/// column wide enough to hold every secondary is the laterally integrated
/// pencil dose — the broad-beam depth dose, which is what the 1D slab MC
/// computes.
#[allow(clippy::too_many_arguments)]
fn depth_dose_3d_w(
    mg: &MultigroupData,
    tables: &PhysicsTables,
    particle: ParticleType,
    e0: f64,
    t_cm: f64,
    n: usize,
    histories: usize,
    seed: u64,
    half_width: f64,
) -> (Vec<f64>, Vec<f64>) {
    let (geometry, _) =
        build_shield_slab_geometry_with_mode(t_cm, 1.0e-3, 5.0, SiDetectorMode::Thin);
    let xs = MultigroupXs::for_species(mg, particle).expect("xs");
    let spec = MeshTallySpec {
        name: "depth".into(),
        origin: [-half_width, -half_width, 0.0],
        size: [2.0 * half_width, 2.0 * half_width, t_cm],
        bins: [1, 1, n],
        score: vec![MeshScore::Dose],
        particles: Vec::new(),
    };
    let mesh = MeshTally::new(&spec, &geometry, &xs).expect("mesh");
    let mut bank = DetectorBank::new();
    bank.mesh_tallies.push(mesh);
    let mut runner = WorkflowRunner::new(
        config(histories, TransportMode::Forward, WorkflowMode::PureForward),
        geometry,
        Box::new(xs),
        Some(tables.clone()),
        bank,
    );
    runner.n_jobs = jobs();
    runner.forward_pencil_beam = Some(PencilBeamSource::new(
        DVec3::new(0.0, 0.0, -0.5),
        DVec3::Z,
        e0,
        1.0,
        particle,
    ));
    runner.particle_type = particle;
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    runner.run(&mut rng);
    let mesh = &mut runner.detectors.mesh_tallies[0];
    mesh.histories = histories as u64;
    let (dose, _) = mesh.per_source(MeshScore::Dose);
    let dz = t_cm / n as f64;
    let depth = (0..n).map(|i| (i as f64 + 0.5) * dz * AL_RHO).collect();
    (depth, dose)
}

/// A mono line at `e0` resolvable by the group quadrature (±0.5%), with
/// explicit zero ends so nothing outside it is sampled.
fn mono_line(e0: f64) -> Vec<SpectrumPoint> {
    let w = 5.0e-3 * e0;
    let phi = 1.0 / (2.0 * w);
    vec![
        SpectrumPoint {
            energy_mev: (e0 - w) * (1.0 - 1e-9),
            value: 0.0,
        },
        SpectrumPoint {
            energy_mev: e0 - w,
            value: phi,
        },
        SpectrumPoint {
            energy_mev: e0 + w,
            value: phi,
        },
        SpectrumPoint {
            energy_mev: (e0 + w) * (1.0 + 1e-9),
            value: 0.0,
        },
    ]
}

/// 1D forward MC dose [rad/day, arbitrary normalisation] of a mono `particle`
/// source in a thin Al detector behind each Al depth, straight-ahead slab,
/// ions transported to the same 0.1 MeV/n floor the 3D engine uses (the
/// CREME96 10 MeV/n LET cut would remove the Bragg peak).
fn depth_dose_1d_for(
    particle: ParticleKind,
    e0: f64,
    depths_g_cm2: &[f64],
    det_cm: f64,
    histories: u64,
) -> Vec<f64> {
    let mut densities = std::collections::HashMap::new();
    densities.insert("AL".to_string(), AL_RHO);
    let config = SimulationConfig {
        source: SourceConfig {
            particle,
            spectrum_csv: "inline".to_string(),
            spectrum_unit: "per_cm2_mev_interval".to_string(),
            spectrum_form: "differential".to_string(),
            spectrum_interpolation: "log_linear".to_string(),
            inline_spectrum: mono_line(e0),
            spectra: Vec::new(),
        },
        geometry: GeometryConfig {
            shield_material: MaterialKind::Al,
            detector_material: MaterialKind::Al,
            detector_thickness_cm: det_cm,
            layers: Vec::<ShieldLayer>::new(),
            material_densities: densities,
            detector_material_name: "AL".to_string(),
        },
        scoring: ScoringConfig {
            detector_area_cm2: 1.0,
            detector_mass_kg: None,
            ..Default::default()
        },
        physics: PhysicsConfig {
            data_dir: DATA.to_string(),
            provider: "jendl".to_string(),
            stopping_mode: "total".to_string(),
            allow_effective_charge_scaling: false,
        },
        transport: Transport1d {
            geometry: TransportGeometry::StraightAhead,
            ion_min_energy_mev_per_nucleon: 0.1,
            separate_hi_secondary_tally: false,
            ..Transport1d::default()
        },
        energy_groups: Default::default(),
        raytrace: None,
        raytrace_curves: Default::default(),
        raytrace_spectra: Default::default(),
        mcnp_geometry: None,
    };
    let engine = TransportEngine::new(config).expect("1D engine");
    depths_g_cm2
        .iter()
        .map(|&d| {
            engine
                .run(RunRequest::new(
                    d,
                    histories,
                    HistorySamplingMode::Population,
                    7,
                ))
                .expect("1D run")
                .dose_rad_day
        })
        .collect()
}

/// Depth [same unit as `depth`] where the dose falls through `frac` × its
/// maximum on the distal edge (linear interpolation).
fn distal(depth: &[f64], dose: &[f64], frac: f64) -> f64 {
    let (imax, dmax) = dose
        .iter()
        .copied()
        .enumerate()
        .fold((0, 0.0), |a, (i, d)| if d > a.1 { (i, d) } else { a });
    let level = frac * dmax;
    for i in imax..dose.len() - 1 {
        if dose[i] >= level && dose[i + 1] < level {
            let t = (dose[i] - level) / (dose[i] - dose[i + 1]);
            return depth[i] + t * (depth[i + 1] - depth[i]);
        }
    }
    depth[dose.len() - 1]
}

/// Mean of `dose` over the depths in `[lo, hi]`.
fn mean_over(depth: &[f64], dose: &[f64], lo: f64, hi: f64) -> f64 {
    let v: Vec<f64> = depth
        .iter()
        .zip(dose)
        .filter(|(z, _)| **z >= lo && **z <= hi)
        .map(|(_, d)| *d)
        .collect();
    v.iter().sum::<f64>() / v.len().max(1) as f64
}

struct Curve {
    r_csda: f64,
    r80_3d: f64,
    r80_1d: f64,
    /// 3D/1D dose ratio, each normalised to its own entrance plateau, at
    /// 0.5 and 0.8 of the CSDA range.
    shape_mid: f64,
    shape_deep: f64,
}

fn bragg_curve(mg: &MultigroupData, tables: &PhysicsTables, e0: f64, hist3: usize) -> Curve {
    bragg_curve_for(
        mg,
        tables,
        ParticleKind::Alpha,
        ParticleType::Alpha,
        e0,
        hist3,
    )
}

/// [`bragg_curve`] for any light-ion species (`kind` for the 1D engine and the
/// range table, `ptype` for the 3D tracker — the same enum, kept explicit).
fn bragg_curve_for(
    mg: &MultigroupData,
    tables: &PhysicsTables,
    kind: ParticleKind,
    ptype: ParticleType,
    e0: f64,
    hist3: usize,
) -> Curve {
    let r_csda = tables
        .csda_range_g_cm2(kind, MaterialKind::Al, e0)
        .expect("CSDA range");
    let t_cm = 1.25 * r_csda / AL_RHO;
    let (z3, d3) = depth_dose_3d(mg, tables, ptype, e0, t_cm, 250, hist3, 11);
    // 1D: depths across the curve, denser around the peak.
    let mut depths: Vec<f64> = (0..20).map(|i| r_csda * (0.05 + 0.04 * i as f64)).collect();
    depths.extend((0..24).map(|i| r_csda * (0.86 + 0.01 * i as f64)));
    let det_cm = 0.002 * r_csda / AL_RHO;
    let d1 = depth_dose_1d_for(kind, e0, &depths, det_cm, 1_500);
    // 1D depth is the detector's front face; score at its middle.
    let z1: Vec<f64> = depths.iter().map(|d| d + 0.5 * det_cm * AL_RHO).collect();

    let n3 = mean_over(&z3, &d3, 0.1 * r_csda, 0.3 * r_csda);
    let n1 = mean_over(&z1, &d1, 0.1 * r_csda, 0.3 * r_csda);
    let at = |z: &[f64], d: &[f64], x: f64| -> f64 {
        mean_over(z, d, (x - 0.03) * r_csda, (x + 0.03) * r_csda)
    };
    for (z, d) in z3.iter().zip(&d3).step_by(10) {
        eprintln!("  3D  {z:8.4} g/cm2  {:.4}", d / n3);
    }
    for (z, d) in z1.iter().zip(&d1) {
        eprintln!("  1D  {z:8.4} g/cm2  {:.4}", d / n1);
    }
    Curve {
        r_csda,
        r80_3d: distal(&z3, &d3, 0.8),
        r80_1d: distal(&z1, &d1, 0.8),
        shape_mid: (at(&z3, &d3, 0.5) / n3) / (at(&z1, &d1, 0.5) / n1),
        shape_deep: (at(&z3, &d3, 0.8) / n3) / (at(&z1, &d1, 0.8) / n1),
    }
}

/// Record and gate one Bragg-curve comparison. Range bands are ±3%: the task
/// is "within a few %" of ASTAR, and the measured offsets are < 1% (below).
fn check_curve(label: &str, c: &Curve, mid_tol: f64, deep_tol: f64) {
    use srtc_rs::testsupport::{record_comparison, record_ratio};
    eprintln!(
        "{label}: R_CSDA {:.4} g/cm2, R80 3D {:.4} ({:.4}), 1D {:.4} ({:.4}); \
         shape 3D/1D @0.5R {:.4} @0.8R {:.4}",
        c.r_csda,
        c.r80_3d,
        c.r80_3d / c.r_csda,
        c.r80_1d,
        c.r80_1d / c.r_csda,
        c.shape_mid,
        c.shape_deep
    );
    record_comparison(
        &format!("{label} R80 3D vs ASTAR CSDA"),
        c.r80_3d,
        c.r_csda,
        0.97,
        1.03,
    );
    record_comparison(
        &format!("{label} R80 3D vs 1D"),
        c.r80_3d,
        c.r80_1d,
        0.97,
        1.03,
    );
    record_ratio(
        &format!("{label} shape 3D/1D @0.5R"),
        c.shape_mid,
        1.0 - mid_tol,
        1.0 + mid_tol,
    );
    record_ratio(
        &format!("{label} shape 3D/1D @0.8R"),
        c.shape_deep,
        1.0 - deep_tol,
        1.0 + deep_tol,
    );
    assert!(
        (c.r80_3d / c.r_csda - 1.0).abs() < 0.03,
        "{label}: 3D R80 {:.4} vs ASTAR CSDA {:.4} g/cm2",
        c.r80_3d,
        c.r_csda
    );
    assert!(
        (c.r80_3d / c.r80_1d - 1.0).abs() < 0.03,
        "{label}: 3D R80 {:.4} vs 1D R80 {:.4} g/cm2",
        c.r80_3d,
        c.r80_1d
    );
    assert!(
        (c.shape_mid - 1.0).abs() < mid_tol,
        "{label}: shape @0.5R {}",
        c.shape_mid
    );
    assert!(
        (c.shape_deep - 1.0).abs() < deep_tol,
        "{label}: shape @0.8R {}",
        c.shape_deep
    );
}

/// Mono 100 MeV alpha (25 MeV/n) into aluminium: the 3D Bragg peak must sit at
/// the ASTAR CSDA range and the depth-dose shape must follow the 1D forward.
/// Transported in the proton block (the pre-helium-block behaviour) the same
/// pencil reached R80 = 3.30 g/cm² against ASTAR's 0.865.
///
/// Measured 2026-11-28 (seed 11 / 7): R80/CSDA 1.004 (3D), 1.007 (1D); shape
/// 3D/1D 1.005 @0.5R, 1.030 @0.8R (the 3D has no energy straggling, so its
/// curve steepens later). The 3D is a single deterministic-CSD history set:
/// R80 moves < 0.1% between seeds; the shape is a few-tenths-% statistic.
#[test]
fn alpha_100mev_bragg_peak_in_aluminium_matches_astar_and_1d() {
    let Some((mg, tables)) = libraries() else {
        return;
    };
    let c = bragg_curve(&mg, &tables, 100.0, 4_000);
    check_curve("alpha 100 MeV Al", &c, 0.05, 0.06);
}

/// Mono 400 MeV alpha (100 MeV/n): a ~10 g/cm² range, where nuclear removal
/// takes ~20% of the alphas before the peak — the ion-table removal and the
/// production into the proton / neutron blocks must keep the shape on the 1D.
///
/// Measured 2026-11-28: R80/CSDA 1.007 (3D), 1.009 (1D); shape 1.001 @0.5R,
/// 0.979 @0.8R (1D points at 1 500 histories carry ~2% scatter each).
#[test]
fn alpha_400mev_depth_dose_with_nuclear_removal_matches_1d() {
    let Some((mg, tables)) = libraries() else {
        return;
    };
    let c = bragg_curve(&mg, &tables, 400.0, 2_000);
    check_curve("alpha 400 MeV Al", &c, 0.06, 0.08);
}

/// A flat alpha spectrum over `[lo, hi]` MeV with zero ends.
fn flat_band(lo: f64, hi: f64) -> Vec<SpectrumPoint> {
    vec![
        SpectrumPoint {
            energy_mev: lo * (1.0 - 1e-9),
            value: 0.0,
        },
        SpectrumPoint {
            energy_mev: lo,
            value: 1.0,
        },
        SpectrumPoint {
            energy_mev: hi,
            value: 1.0,
        },
        SpectrumPoint {
            energy_mev: hi * (1.0 + 1e-9),
            value: 0.0,
        },
    ]
}

/// Forward ↔ adjoint reciprocity for an ALPHA source: the same multigroup
/// operator run both ways on the Al-shell / Si-centre sphere must give the
/// same absolute dose. Exercises the helium block's transpose — reverse CSD on
/// ASTAR stopping with the energy-measure weight, the transposed ion-table
/// production (an adjoint proton or neutron born at the detector climbing
/// back into the alpha block), and the alpha source fold.
#[test]
fn alpha_source_forward_adjoint_reciprocity() {
    use srtc_rs::mc3d::spherical_forward_run::solid_si_sphere_forward_mm;
    use srtc_rs::mc3d::spherical_run::spherical_adjoint_dose_mm;
    let Some((mg, tables)) = libraries() else {
        return;
    };
    // Diagnostic override: another library directory (e.g. a schema-2 copy).
    let alt = std::env::var("SRTC_HE_DATA").ok();
    let (mg, tables) = match &alt {
        Some(d) => (
            MultigroupData::load(Path::new(d)).expect("multigroup"),
            PhysicsTables::load(Path::new(d)).expect("pointwise"),
        ),
        None => (mg, tables),
    };
    let data = Path::new(alt.as_deref().unwrap_or(DATA));
    // Diagnostic: the same 20-150 MeV/n band for another species
    // (`SRTC_HE_PARTICLE=proton|deuteron|...`) — separates what is alpha-
    // specific from what the CSD machinery shares.
    let species: ParticleType = std::env::var("SRTC_HE_PARTICLE")
        .ok()
        .map(|v| v.parse().expect("particle"))
        .unwrap_or(ParticleType::Alpha);
    let a_sp = species.mass_number();
    let band = flat_band(20.0 * a_sp, 150.0 * a_sp);
    let seed0: u64 = std::env::var("SRTC_HE_SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(21);
    let hist_a: usize = std::env::var("SRTC_HE_HIST_A")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(128_000);
    let envf = |k: &str, d: f64| -> f64 {
        std::env::var(k)
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(d)
    };
    let si_r = envf("SRTC_HE_SI_R", 0.05);
    let det = envf("SRTC_HE_DET", 0.01);
    let hist_f = envf("SRTC_HE_HIST_F", 16_000.0) as usize;
    for &(mm, seed) in &[(1.0f64, seed0), (5.0, seed0 + 1)] {
        let fwd = solid_si_sphere_forward_mm(
            mm,
            si_r,
            &band,
            species,
            &mg,
            &tables,
            data,
            hist_f,
            seed,
            false,
            None,
            HistorySamplingMode::FixedPerBin,
        )
        .expect("forward");
        let adj =
            spherical_adjoint_dose_mm(mm, &band, species, &mg, &tables, data, det, hist_a, seed)
                .expect("adjoint");
        let ratio = adj.dose_rad_day / fwd.dose_rad_day;
        eprintln!(
            "{species} 20-150 MeV/n, {mm} mm Al: fwd {:.4e} ± {:.1e}, adj {:.4e} ± {:.1e} rad/day, adj/fwd {ratio:.4}",
            fwd.dose_rad_day, fwd.dose_std_rad, adj.dose_rad_day, adj.dose_std_rad
        );
        assert!(fwd.dose_rad_day > 0.0 && adj.dose_rad_day > 0.0);
        // Measured 2026-11-28 (schema 3, forward 16-32 000/bin): with ADJOINT
        // histories 16 000 / 64 000 / 128 000 / 256 000 adj/fwd reads
        // 0.914 / 0.988 / 0.957 / 0.955 at 1 mm and 1.064 / 1.073 / 1.077 /
        // 1.087 at 5 mm. The old 16 000-history gate's ~0.92 at 1 mm was
        // the heavy-tailed adjoint under-sampled (low by ~4-5%), not a
        // transport defect. The converged residual, -4% / +9%, has the sign
        // and most of the size of the PROTON's on the same 20-150 MeV/n band
        // and code path (128 000 adjoint histories: 0.928 / 1.038) — the
        // shared operator-split CSD transpose (docs/adjoint-multigroup.md
        // §1); the alpha's extra ~+5% at 5 mm is open (~2σ of the forward
        // there). Not alpha-specific either way: the light-ion
        // multiple scattering (SRTC_P_CHMS=0: 0.980 / 1.127 at 64 000), the
        // expected-value hadron branch (SRTC_ADJ_HADRON_BRANCH_FIX=0: within
        // 2%) and the Si detector size (r = 0.01 cm: 0.92 / 1.10 at 16 000)
        // all leave it in place. Band = converged value ± ~3σ.
        let (lo, hi) = if mm < 2.0 { (0.90, 1.03) } else { (0.96, 1.20) };
        if species == ParticleType::Alpha {
            srtc_rs::testsupport::record_comparison(
                &format!("alpha 80-600 MeV {mm} mm Al adjoint vs forward"),
                adj.dose_rad_day,
                fwd.dose_rad_day,
                lo,
                hi,
            );
        }
        assert!((lo..hi).contains(&ratio), "{mm} mm: adj/fwd {ratio}");
    }
}

/// ³He has its own block: its 3D range is the ASTAR alpha curve read at equal
/// velocity (`PhysicsTables` integrates the same rule), not the alpha's and
/// not a proton's.
#[test]
fn he3_100mev_range_matches_velocity_scaled_astar() {
    let Some((mg, tables)) = libraries() else {
        return;
    };
    let e0 = 100.0;
    let r_he3 = tables
        .csda_range_g_cm2(ParticleKind::He3, MaterialKind::Al, e0)
        .expect("He-3 range");
    let r_alpha = tables
        .csda_range_g_cm2(ParticleKind::Alpha, MaterialKind::Al, e0)
        .expect("alpha range");
    let t_cm = 1.25 * r_he3 / AL_RHO;
    let (z, d) = depth_dose_3d(&mg, &tables, ParticleType::He3, e0, t_cm, 250, 2_000, 31);
    let r80 = distal(&z, &d, 0.8);
    eprintln!(
        "He-3 100 MeV Al: R80 3D {r80:.4}, CSDA {r_he3:.4} ({:.4}); alpha CSDA {r_alpha:.4}",
        r80 / r_he3
    );
    // Measured 2026-11-28: 1.007.
    srtc_rs::testsupport::record_comparison(
        "He-3 100 MeV Al R80 3D vs CSDA",
        r80,
        r_he3,
        0.97,
        1.03,
    );
    assert!((r80 / r_he3 - 1.0).abs() < 0.03, "R80 {r80} vs {r_he3}");
    // At equal ENERGY a ³He is faster than an alpha and outranges it
    // (R_He3(E) = (m_He3/m_α)·R_α(E·m_α/m_He3)); a proton-block or alpha-block
    // transport would land on neither.
    assert!(
        (r80 / r_alpha - 1.0).abs() > 0.15,
        "³He R80 {r80} indistinguishable from the alpha's {r_alpha}"
    );
}

/// A merged environment (the surface-coupled / viewer path: proton + alpha +
/// ³He fluences added into one coupled source vector) keeps each species in
/// its own block, and a forward birth in a helium group is a helium ion — not
/// a particle of the run's declared primary species.
#[test]
fn merged_environment_routes_helium_into_helium_blocks() {
    use srtc_rs::mc3d::forward_source::SphericalExteriorSource;
    use srtc_rs::mc3d::source::SourceSpectrum;
    let Some((mg, _tables)) = libraries() else {
        return;
    };
    let m = mg.material(MaterialKind::Al.id()).expect("Al");
    let band = flat_band(80.0, 600.0);
    let mut src = SourceSpectrum::from_irene_fluence(m, &band, ParticleType::Proton, Some(0), 1.0);
    src.add_species(m, &band, ParticleType::Alpha, 1.0);
    src.add_species(m, &band, ParticleType::He3, 1.0);
    let sum = |lo: usize, hi: usize| src.current[lo..hi].iter().sum::<f64>();
    let (p, a, h) = (
        sum(m.hadron_base(), m.neutron_base()),
        sum(m.alpha_base(), m.he3_base()),
        sum(m.he3_base(), m.he3_end()),
    );
    // Same fluence in each: each block integrates it over its own mesh.
    assert!(p > 0.0 && a > 0.0 && h > 0.0, "p {p} α {a} ³He {h}");
    assert!((a / p - 1.0).abs() < 0.05 && (h / p - 1.0).abs() < 0.05);

    let xs = MultigroupXs::for_coupled_all_light_ions(&mg, true).expect("xs");
    let exterior = SphericalExteriorSource::new(10.0, src.clone(), ParticleType::Proton);
    let mut rng = ChaCha8Rng::seed_from_u64(5);
    let g_alpha = (m.alpha_base()..m.he3_base())
        .find(|&g| src.current[g] > 0.0)
        .expect("alpha group");
    let g_he3 = (m.he3_base()..m.he3_end())
        .find(|&g| src.current[g] > 0.0)
        .expect("³He group");
    let g_p = (m.hadron_base()..m.neutron_base())
        .find(|&g| src.current[g] > 0.0)
        .expect("proton group");
    let born = |g: usize, rng: &mut ChaCha8Rng| {
        exterior
            .sample_particle_in_group(&xs, g, 1.0, rng)
            .expect("birth")
    };
    let pa = born(g_alpha, &mut rng);
    assert_eq!(pa.particle_type, ParticleType::Alpha);
    assert!(
        (80.0..600.0 * 1.2).contains(&pa.energy),
        "α birth {} MeV",
        pa.energy
    );
    assert_eq!(born(g_he3, &mut rng).particle_type, ParticleType::He3);
    assert_eq!(born(g_p, &mut rng).particle_type, ParticleType::Proton);
}

/// An ADJOINT run with no light-ion source must not see the light-ion blocks:
/// the transposed α→p / α→n columns would only convert adjoint protons into
/// adjoint alphas that fold against nothing — draining the proton's own
/// continuation (+20% raytrace/adjoint at 22 g/cm² in the truck gate before
/// the exclusion). With a light-ion source the columns are live. FORWARD the
/// light-ion columns are always part of the operator (schema 3: p → α / ³He /
/// d / t production is real physics, and nothing else reaches those groups),
/// so the forward proton row is the same either way.
#[test]
fn helium_columns_are_live_only_with_a_helium_source() {
    let Some((mg, _tables)) = libraries() else {
        return;
    };
    let m = mg.material(MaterialKind::Al.id()).expect("Al");
    let al = MaterialKind::Al.id() as usize;
    let g = m.hadron_base() + 30;
    let plain = MultigroupXs::for_species(&mg, ParticleType::Proton).expect("xs");
    let live = MultigroupXs::for_species(&mg, ParticleType::Proton)
        .expect("xs")
        .with_light_ions(true);
    let (_, cross_plain) = plain.reactive_macroscopic_cm1(g, al, TransportMode::Adjoint);
    let (_, cross_live) = live.reactive_macroscopic_cm1(g, al, TransportMode::Adjoint);
    assert!(
        cross_live > cross_plain,
        "transposed α→p production must appear only with helium live: {cross_live} vs {cross_plain}"
    );
    let fwd_plain = plain.reactive_macroscopic_cm1(g, al, TransportMode::Forward);
    let fwd_live = live.reactive_macroscopic_cm1(g, al, TransportMode::Forward);
    assert_eq!(
        fwd_plain, fwd_live,
        "the forward proton row must not depend on the adjoint light-ion switch"
    );
}

// ---------------------------------------------------------------------------
// Deuterons, tritons, the distal tail, multiple scattering, p → light ions and
// the refusal of z > 2 sources (multigroup schema 3, 2026-11-28).
// ---------------------------------------------------------------------------

fn libraries_schema3() -> Option<(MultigroupData, PhysicsTables)> {
    let (mg, tables) = libraries()?;
    if !mg.materials[0].has_hydrogen_ions() {
        srtc_rs::testsupport::note_skip(
            "multigroup library has no deuteron / triton blocks (schema < 3) — rebuild with \
             `srtc data build-multigroup`",
        );
        return None;
    }
    Some((mg, tables))
}

/// Mono 100 MeV deuteron (50 MeV/n) and 150 MeV triton (50 MeV/n) into
/// aluminium: each has its own block (schema 3) and slows down on the PSTAR
/// proton curve at equal E/A, so its 3D R80 must sit at that PSTAR-scaled
/// CSDA range (`PhysicsTables` integrates the same rule, R_d(E) = 2·R_p(E/2))
/// and the shape must follow the 1D forward MC. Transported in the proton
/// block (before schema 3) a 100 MeV deuteron ranged out like a 100 MeV
/// proton: 2.4× too deep.
///
/// Measured 2026-11-28 (seeds 11 / 7): see the asserted bands below and
/// docs/VALIDATION.md.
#[test]
fn deuteron_and_triton_bragg_peaks_match_pstar_scaled_csda_and_1d() {
    let Some((mg, tables)) = libraries_schema3() else {
        return;
    };
    for (kind, ptype, e0, label) in [
        (
            ParticleKind::Deuteron,
            ParticleType::Deuteron,
            100.0,
            "deuteron 100 MeV Al",
        ),
        (
            ParticleKind::Triton,
            ParticleType::Triton,
            150.0,
            "triton 150 MeV Al",
        ),
    ] {
        let c = bragg_curve_for(&mg, &tables, kind, ptype, e0, 2_000);
        let r_p = tables
            .csda_range_g_cm2(ParticleKind::Proton, MaterialKind::Al, 50.0)
            .expect("PSTAR range");
        let a = kind.mass_number();
        eprintln!(
            "{label}: PSTAR-scaled CSDA A·R_p(E/A) = {:.4} g/cm2 (table {:.4})",
            a * r_p,
            c.r_csda
        );
        assert!(
            (c.r_csda / (a * r_p) - 1.0).abs() < 0.01,
            "{label}: range table is not the PSTAR curve at equal E/A"
        );
        check_curve(label, &c, 0.06, 0.08);
    }
}

/// The distal tail behind a 400 MeV alpha Bragg peak: what is left past the
/// primaries' range is dose from the reaction products — p, n, d, t, ³He, α
/// and γ, all transported, plus the slow remnants deposited at the reaction
/// sites. Before schema 3 deuterons and tritons had no block and their energy
/// left the problem: the 3D tail read 0.1–0.3 of the 1D MC's.
///
/// Measured 2026-11-28 (3D 12 000 histories, 1D 20 000, seeds 13 / 14 / 15):
/// 3D/1D 0.64 / 0.68 / 0.66 over 1.05–1.32 R, flat in depth within the noise.
/// The remaining third is open (product angles are the ion tables'
/// kinematic approximation; the 3D drops light-ion reactions below
/// 10 MeV/n, ~0.5–1% of reactions). The band catches a return to the
/// pre-schema-3 0.1–0.3.
#[test]
fn alpha_distal_tail_follows_the_1d_with_deuteron_and_triton_blocks() {
    let Some((mg, tables)) = libraries_schema3() else {
        return;
    };
    let e0 = 400.0;
    let r_csda = tables
        .csda_range_g_cm2(ParticleKind::Alpha, MaterialKind::Al, e0)
        .expect("ASTAR range");
    let t_cm = 1.4 * r_csda / AL_RHO;
    // Laterally integrated (60 × 60 cm column): the products leave the beam
    // axis with their emission angles, the 1D slab MC is a broad beam.
    let (z3, d3) = depth_dose_3d_w(
        &mg,
        &tables,
        ParticleType::Alpha,
        e0,
        t_cm,
        140,
        envu("SRTC_HE_TAIL_H3", 12_000),
        envu("SRTC_HE_TAIL_SEED", 13) as u64,
        30.0,
    );
    let mut depths: Vec<f64> = vec![0.15 * r_csda, 0.2 * r_csda, 0.25 * r_csda];
    depths.extend((0..7).map(|i| r_csda * (1.06 + 0.04 * i as f64)));
    let det_cm = 0.004 * r_csda / AL_RHO;
    let d1 = depth_dose_1d_for(
        ParticleKind::Alpha,
        e0,
        &depths,
        det_cm,
        envu("SRTC_HE_TAIL_H1", 20_000) as u64,
    );
    let z1: Vec<f64> = depths.iter().map(|d| d + 0.5 * det_cm * AL_RHO).collect();
    let n3 = mean_over(&z3, &d3, 0.1 * r_csda, 0.3 * r_csda);
    let n1 = mean_over(&z1, &d1, 0.1 * r_csda, 0.3 * r_csda);
    let tail3 = mean_over(&z3, &d3, 1.05 * r_csda, 1.32 * r_csda) / n3;
    let tail1 = mean_over(&z1, &d1, 1.05 * r_csda, 1.32 * r_csda) / n1;
    for (z, d) in z1.iter().zip(&d1).skip(3) {
        let d3_at = mean_over(&z3, &d3, z - 0.02 * r_csda, z + 0.02 * r_csda) / n3;
        eprintln!(
            "  tail {:.3} R: 3D {:.4e}  1D {:.4e}  3D/1D {:.3}",
            z / r_csda,
            d3_at,
            d / n1,
            d3_at / (d / n1)
        );
    }
    let ratio = tail3 / tail1;
    eprintln!(
        "alpha 400 MeV Al distal tail (1.05-1.32 R, plateau-normalised): 3D {tail3:.4e}, \
         1D {tail1:.4e}, 3D/1D {ratio:.3}"
    );
    srtc_rs::testsupport::record_ratio(
        "alpha 400 MeV Al distal tail 3D/1D (1.05-1.32 R)",
        ratio,
        0.5,
        1.2,
    );
    assert!((0.5..1.2).contains(&ratio), "tail 3D/1D {ratio}");
}

/// Track `n` mono `particle`s of `e0` through an Al slab `t_cm` thick (normal
/// incidence) with the production tracker, and return the projected exit
/// angles θx [rad] and the lateral exit displacements x [cm] of the ones that
/// leave as the same species without a nuclear reaction (energy above 0.8 E0),
/// plus their mean exit energy.
fn slab_exit_spread(
    mg: &MultigroupData,
    tables: &PhysicsTables,
    particle: ParticleType,
    e0: f64,
    t_cm: f64,
    n: usize,
) -> (Vec<f64>, Vec<f64>, f64) {
    use srtc_rs::mc3d::particle::Particle;
    use srtc_rs::mc3d::track::{track_particle_3d, TrackOptions};
    let (geometry, _) =
        build_shield_slab_geometry_with_mode(t_cm, 1.0e-3, 5.0, SiDetectorMode::Thin);
    let xs = MultigroupXs::for_species(mg, particle).expect("xs");
    let weight = WeightConfig::default();
    let opts = TrackOptions::default();
    let mut rng = ChaCha8Rng::seed_from_u64(17);
    let (mut thx, mut xs_out, mut e_sum) = (Vec::new(), Vec::new(), 0.0);
    for _ in 0..n {
        let mut p = Particle::new(
            DVec3::new(0.0, 0.0, -0.5),
            DVec3::Z,
            e0,
            particle,
            TransportMode::Forward,
            1.0,
        );
        let mut bank = DetectorBank::new();
        let _ = track_particle_3d(
            &mut p,
            &geometry,
            &xs,
            Some(tables),
            &weight,
            &mut bank,
            None,
            None,
            &opts,
            &mut rng,
        );
        if p.particle_type != particle || p.weight <= 0.0 || p.energy < 0.8 * e0 {
            continue;
        }
        if p.direction.z <= 0.0 || p.position.z <= t_cm {
            continue;
        }
        // Back-project from where the history ended (in vacuum, straight) to
        // the slab's exit plane.
        let back = (p.position.z - t_cm) / p.direction.z;
        let x_exit = p.position.x - p.direction.x * back;
        thx.push((p.direction.x / p.direction.z).atan());
        xs_out.push(x_exit);
        e_sum += p.energy;
    }
    let m = thx.len().max(1) as f64;
    (thx, xs_out, e_sum / m)
}

/// Highland θ₀ [rad] (PDG form) for an ion of mass `m`, charge `z` and kinetic
/// energy `e` through `x_over_x0` radiation lengths.
fn highland_theta0(m: f64, z: f64, e: f64, x_over_x0: f64) -> f64 {
    let etot = e + m;
    let pc = (etot * etot - m * m).sqrt();
    let beta = pc / etot;
    13.6 / (beta * pc)
        * z
        * x_over_x0.sqrt()
        * (1.0 + 0.038 * (x_over_x0 * z * z / (beta * beta)).ln())
}

/// Light ions get multiple Coulomb scattering: a 400 MeV alpha through 1 mm
/// of Al and a 200 MeV deuteron through 2 mm leave with the closed-form
/// Highland projected width θ₀ (at the mean energy in the slab) and the
/// lateral displacement width θ₀·x/√3. Before this the helium block had no
/// angular deflection at all (θ₀ = 0 bar nuclear reactions).
#[test]
fn light_ion_lateral_spread_matches_highland_in_a_thin_slab() {
    let Some((mg, tables)) = libraries_schema3() else {
        return;
    };
    use srtc_data::multigroup::helium::{ALPHA_MASS_MEV, DEUTERON_MASS_MEV};
    let x0_al = srtc_rs::physics::geometry::common::radiation_length_g_cm2(MaterialKind::Al);
    for (ptype, m, z, e0, t_cm, label) in [
        (
            ParticleType::Alpha,
            ALPHA_MASS_MEV,
            2.0,
            400.0,
            0.1,
            "alpha 400 MeV, 1 mm Al",
        ),
        (
            ParticleType::Deuteron,
            DEUTERON_MASS_MEV,
            1.0,
            200.0,
            0.2,
            "deuteron 200 MeV, 2 mm Al",
        ),
    ] {
        let (thx, xs_out, e_exit) = slab_exit_spread(&mg, &tables, ptype, e0, t_cm, 20_000);
        let n = thx.len() as f64;
        let rms = |v: &[f64]| {
            let mean = v.iter().sum::<f64>() / v.len() as f64;
            (v.iter().map(|a| (a - mean).powi(2)).sum::<f64>() / v.len() as f64).sqrt()
        };
        let (s_theta, s_x) = (rms(&thx), rms(&xs_out));
        let x_over_x0 = t_cm * AL_RHO / x0_al;
        let theta0 = highland_theta0(m, z, 0.5 * (e0 + e_exit), x_over_x0);
        let sx_ref = theta0 * t_cm / 3f64.sqrt();
        eprintln!(
            "{label}: {n} exits, E_exit {e_exit:.1} MeV; θx rms {:.4} mrad vs Highland {:.4} \
             ({:.3}); x rms {:.3} µm vs θ₀x/√3 {:.3} ({:.3})",
            1e3 * s_theta,
            1e3 * theta0,
            s_theta / theta0,
            1e4 * s_x,
            1e4 * sx_ref,
            s_x / sx_ref
        );
        assert!(n > 15_000.0, "{label}: too few exits {n}");
        srtc_rs::testsupport::record_comparison(
            &format!("{label} projected angle rms vs Highland"),
            s_theta,
            theta0,
            0.95,
            1.05,
        );
        srtc_rs::testsupport::record_comparison(
            &format!("{label} lateral displacement rms vs Highland θ0·x/√3"),
            s_x,
            sx_ref,
            0.9,
            1.1,
        );
        assert!(
            (s_theta / theta0 - 1.0).abs() < 0.05,
            "{label}: θ {s_theta} vs {theta0}"
        );
        assert!(
            (s_x / sx_ref - 1.0).abs() < 0.10,
            "{label}: x {s_x} vs {sx_ref}"
        );
    }
}

/// Proton → alpha production (schema 3, JENDL-5 Al-27 MF6 MT5 ZAP 2004): a
/// 150 MeV proton pencil in Al deposits alpha dose at the rate the library's
/// p → α production predicts. Alphas from a proton reaction are short-ranged
/// (an evaporation alpha of ~10 MeV stops in ~50 µm), so in a 2 × 2 cm column
/// the alpha dose per source proton near the entrance is the library's alpha
/// energy production `Σ_g' T(p→α g')·E_g'` [MeV cm²/g] over the column's
/// area. Before schema 3 the proton block made no alphas at all.
#[test]
fn proton_beam_makes_alphas_at_the_library_rate() {
    let Some((mg, tables)) = libraries_schema3() else {
        return;
    };
    let m = mg.material(MaterialKind::Al.id()).expect("Al");
    let xs = MultigroupXs::for_species(&mg, ParticleType::Proton).expect("xs");
    let e0 = 150.0;
    let g = xs.group_of_energy_for(e0, ParticleType::Proton);
    let energies = m.group_energies();
    let prod: f64 = (m.alpha_base()..m.he3_base())
        .map(|to| m.forward(0, g, to) * energies[to] / 1.0e6)
        .sum();
    assert!(prod > 0.0, "no p → α production in the library");
    // 0.5 cm of Al (1.35 g/cm²) in 5 bins; the proton loses ~10 MeV there.
    let t_cm = 0.5;
    let (geometry, _) =
        build_shield_slab_geometry_with_mode(t_cm, 1.0e-3, 5.0, SiDetectorMode::Thin);
    let spec = MeshTallySpec {
        name: "alpha".into(),
        origin: [-1.0, -1.0, 0.0],
        size: [2.0, 2.0, t_cm],
        bins: [1, 1, 5],
        score: vec![MeshScore::Dose],
        particles: vec!["alpha".into()],
    };
    let mesh = MeshTally::new(&spec, &geometry, &xs).expect("mesh");
    let mut bank = DetectorBank::new();
    bank.mesh_tallies.push(mesh);
    let histories = 400_000;
    let mut runner = WorkflowRunner::new(
        config(histories, TransportMode::Forward, WorkflowMode::PureForward),
        geometry,
        Box::new(xs),
        Some(tables.clone()),
        bank,
    );
    runner.n_jobs = jobs();
    runner.forward_pencil_beam = Some(PencilBeamSource::new(
        DVec3::new(0.0, 0.0, -0.5),
        DVec3::Z,
        e0,
        1.0,
        ParticleType::Proton,
    ));
    runner.particle_type = ParticleType::Proton;
    let mut rng = ChaCha8Rng::seed_from_u64(23);
    runner.run(&mut rng);
    let mesh = &mut runner.detectors.mesh_tallies[0];
    mesh.histories = histories as u64;
    let (dose, err) = mesh.per_source(MeshScore::Dose);
    // Skip the first bin (alphas made in it partly build up from zero
    // forward-emitted ones) and average the rest.
    let measured = dose[1..].iter().sum::<f64>() / 4.0;
    let expected = prod / 4.0;
    let ratio = measured / expected;
    eprintln!(
        "p 150 MeV Al: alpha dose {measured:.4e} MeV/g/src (bins {:?}, err {:?}), library \
         production/area {expected:.4e}, ratio {ratio:.3}",
        dose, err
    );
    srtc_rs::testsupport::record_comparison(
        "p 150 MeV Al alpha dose vs library p→α production",
        measured,
        expected,
        0.8,
        1.15,
    );
    assert!((0.8..1.15).contains(&ratio), "alpha dose ratio {ratio}");
}

/// z > 2 ions have no 3D transport: `srtc mc3d` refuses such a source with a
/// message that points at the 1D engine — never transports it as a proton
/// (it did, through the proton block, until 2026-11-28).
#[test]
fn heavy_ion_source_is_refused_by_srtc_mc3d() {
    let Some((_mg, _tables)) = libraries_schema3() else {
        return;
    };
    let root = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let lib = root.join(DATA);
    let dir = std::env::temp_dir().join(format!("srtc_hi_refuse_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(
        dir.join("g.mcnp"),
        "1 SO 1\n2 SO 5\n10 182 -2.6989 -1 imp=1.0\n20 0 1 -2 imp=1.0\n30 0 2 imp=0.0\n\
         FC1 NAME=ball TYPE VOLUME region_id=0\n",
    )
    .unwrap();
    std::fs::write(
        dir.join("s.csv"),
        "#Energy (MeV),Fluence (per cm2 per MeV)\n1000,1\n2000,1\n",
    )
    .unwrap();
    for (particle, must) in [("ion:6:12", "no heavy-ion"), ("ion:26:56", "1D engine")] {
        let cfg = dir.join("c.toml");
        std::fs::write(
            &cfg,
            format!(
                "mode = \"forward\"\nworkflow = \"pure_forward\"\nn_histories = 10\n\
                 output_path = \"{d}/o.h5\"\ngeometry_path = \"{d}/g.mcnp\"\n\
                 xs_path = \"{lib}\"\nsource_path = \"{lib}\"\n\
                 [forward_source]\nregion_id = 1\nparticle = \"{particle}\"\n\
                 fluence_file = \"{d}/s.csv\"\n",
                d = dir.display(),
                lib = lib.display(),
            ),
        )
        .unwrap();
        let out = std::process::Command::new(env!("CARGO_BIN_EXE_srtc"))
            .args(["mc3d", "--allow-stale-data", "--config"])
            .arg(&cfg)
            .output()
            .expect("run srtc mc3d");
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success(), "{particle} was accepted:\n{err}");
        assert!(err.contains(must), "{particle}: {err}");
    }
}

/// The z ≥ 3 fragments a light-ion reaction leaves are deposited at the
/// reaction site (`nuclear_local_mev`). Justification, from the library's own
/// stopping (z²·S_p(E/A), which at these energies OVER-states the charge and
/// so under-states the range — the residual nucleus is quoted against a
/// SRIM-scale ~1 MeV/µm in docs/physics-references.md): a light target
/// fragment at the generous end, a 15 MeV ⁷Li, stops in tens of µm of Al, far
/// below every geometry and tally scale the 3D stack is used at; and the
/// library's per-reaction remnant energy is a few MeV.
#[test]
fn light_ion_slow_remnants_range_out_locally() {
    let Some((mg, tables)) = libraries_schema3() else {
        return;
    };
    let li7 = ParticleKind::HeavyIon { z: 3, a: 7 };
    let r_li = tables
        .csda_range_g_cm2(li7, MaterialKind::Al, 15.0)
        .expect("Li-7 range")
        / AL_RHO;
    eprintln!("15 MeV Li-7 CSDA range in Al: {:.1} µm", r_li * 1e4);
    assert!(r_li < 60.0e-4, "Li-7 range {r_li} cm");
    let m = mg.material(MaterialKind::Al.id()).expect("Al");
    let e = m.group_energies();
    for g in (m.alpha_base()..m.triton_end()).step_by(10) {
        let loc = m.nuclear_local(g);
        // ≤ ~20 MeV per reaction through 2 GeV/n.
        assert!(
            (0.0..25.0).contains(&loc),
            "group {g} ({:.3e} eV): {loc} MeV",
            e[g]
        );
    }
    // ~100 MeV α (25 MeV/n): a few MeV per reaction. ~23 MeV α (below the
    // tables' 10 MeV/n first point): no reaction, so nothing to deposit.
    assert!(m.nuclear_local(m.alpha_base() + 30) > 1.0);
    assert_eq!(m.nuclear_local(m.alpha_base() + 40), 0.0);
    assert_eq!(m.nuclear_local(m.hadron_base() + 40), 0.0);
}

/// Diagnostic (ignored): the alpha forward ↔ adjoint comparison split by the
/// DEPOSITING species — forward from the volumetric detector's per-group dose,
/// adjoint by restricting the response to one block at a time. Env:
/// `SRTC_HE_DIAG_MM` (default 5), `SRTC_HE_HIST_A` (16 000), `SRTC_HE_SEED`.
#[test]
#[ignore]
fn alpha_reciprocity_by_species_diagnostic() {
    use srtc_rs::mc3d::spherical_forward_run::solid_si_sphere_forward_mm;
    use srtc_rs::mc3d::spherical_run::{
        particle_response_with_local_kerma, run_adjoint_with_response,
    };
    let Some((mg, tables)) = libraries_schema3() else {
        return;
    };
    let env = |k: &str, d: f64| -> f64 {
        std::env::var(k)
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(d)
    };
    let mm = env("SRTC_HE_DIAG_MM", 5.0);
    let seed = env("SRTC_HE_SEED", 22.0) as u64;
    let hist_a = env("SRTC_HE_HIST_A", 16_000.0) as usize;
    let hist_f = env("SRTC_HE_HIST_F", 8_000.0) as usize;
    let lo = env("SRTC_HE_LO", 80.0);
    let hi = env("SRTC_HE_HI", 600.0);
    let data = Path::new(DATA);
    let band = flat_band(lo, hi);
    let m = mg.material(MaterialKind::Al.id()).expect("Al");
    let blocks = [
        ("electron", 0, m.n_e()),
        ("photon", m.photon_base(), m.photon_base() + m.n_g()),
        ("proton", m.hadron_base(), m.neutron_base()),
        ("neutron", m.neutron_base(), m.neutron_end()),
        ("alpha", m.alpha_base(), m.he3_base()),
        ("he3", m.he3_base(), m.he3_end()),
        ("deuteron", m.deuteron_base(), m.triton_base()),
        ("triton", m.triton_base(), m.triton_end()),
    ];
    let fwd = solid_si_sphere_forward_mm(
        mm,
        0.05,
        &band,
        ParticleType::Alpha,
        &mg,
        &tables,
        data,
        hist_f,
        seed,
        false,
        None,
        HistorySamplingMode::FixedPerBin,
    )
    .expect("forward");
    let tot_g: f64 = fwd.dose_mev_per_kg_by_group.iter().sum();
    eprintln!(
        "forward {mm} mm: {:.4e} ± {:.1e} rad/day",
        fwd.dose_rad_day, fwd.dose_std_rad
    );
    let thickness_cm = mm / 10.0;
    let full = particle_response_with_local_kerma(
        &mg,
        m,
        &tables,
        MaterialKind::Si,
        ParticleType::Alpha,
        MaterialKind::Si.density_g_cm3() * 0.01,
    );
    let mut adj_sum = 0.0;
    for (name, lo_g, hi_g) in blocks {
        let f_share = fwd.dose_mev_per_kg_by_group[lo_g..hi_g].iter().sum::<f64>() / tot_g;
        let mut r = vec![0.0; full.len()];
        r[lo_g..hi_g].copy_from_slice(&full[lo_g..hi_g]);
        let only = std::env::var("SRTC_HE_ONLY").unwrap_or_default();
        if r.iter().all(|v| *v == 0.0) || (!only.is_empty() && !only.split(',').any(|o| o == name))
        {
            eprintln!(
                "  {name:9}: fwd {:.4e}  (skipped)",
                f_share * fwd.dose_rad_day
            );
            continue;
        }
        let a = run_adjoint_with_response(
            MaterialKind::Al,
            thickness_cm,
            &band,
            ParticleType::Alpha,
            &mg,
            &tables,
            data,
            r,
            hist_a,
            seed,
        )
        .expect("adjoint");
        adj_sum += a.dose_rad_day;
        eprintln!(
            "  {name:9}: fwd {:.4e}   adj {:.4e} ± {:.1e}   adj/fwd {:.3}",
            f_share * fwd.dose_rad_day,
            a.dose_rad_day,
            a.dose_std_rad,
            a.dose_rad_day / (f_share * fwd.dose_rad_day)
        );
    }
    eprintln!(
        "total: fwd {:.4e} adj {:.4e} adj/fwd {:.3}",
        fwd.dose_rad_day,
        adj_sum,
        adj_sum / fwd.dose_rad_day
    );
}
