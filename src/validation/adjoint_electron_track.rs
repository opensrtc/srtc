//! Single adjoint-electron track dump — for SRTC-vs-Geant4 adjoint comparison.
//!
//! Launches ONE reverse (adjoint) electron from the detector back through the Al
//! shield toward the source, recording every waypoint so the three ingredients of
//! the reverse walk can be inspected side-by-side against the Geant4 adjoint app
//! (`geant4/sphere_dose_adjoint`, run with `/tracking/verbose`):
//!
//! - **CSD approximation** — kinetic energy vs. path (the reverse energy *gain*);
//! - **scattering physics** — the deflection cosine relative to the source axis;
//! - **scoring** — where/when the track registers an `AdjointScore` at the source.
//!
//! This is a debugging harness (the proton-adjoint approach), not a tally.
#![cfg(feature = "geometry_3d")]

use anyhow::Result;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;

use crate::adjoint::MultigroupData;
use crate::io::SpectrumPoint;
use crate::mc3d::config::WeightConfig;
use crate::mc3d::detector::DetectorBank;
use crate::mc3d::mgxs::MultigroupXs;
use crate::mc3d::particle::Particle;
use crate::mc3d::slab::build_shield_slab_geometry_backed;
use crate::mc3d::source::SourceSpectrum;
use crate::mc3d::track::{track_particle_3d, TrackEvent, TrackOptions};
use crate::mc3d::{DVec3, ParticleType, TransportMode};
use crate::physics::PhysicsTables;

/// One recorded step of an adjoint-electron track.
#[derive(Debug, Clone)]
pub struct AdjStep {
    pub i: usize,
    /// Full position, so the straight-line displacement (and hence the detour
    /// ratio the Geant4 comparison turns on) is recoverable — z alone is not
    /// enough once the walk leaves the axis.
    pub x_mm: f64,
    pub y_mm: f64,
    pub z_mm: f64,
    pub path_mm: f64,
    pub energy_mev: f64,
    pub de_mev: f64,
    /// Deflection cosine of this segment relative to the source axis (−z).
    pub cos_to_source: f64,
    pub weight: f64,
    pub event: String,
    pub score: f64,
}

/// Track a single adjoint electron born at the detector (energy `e_seed_mev`,
/// aimed at the source along −z) through `shield_mm` of Al toward the mono source
/// at `source_mev`. Returns the recorded track.
pub fn dump_adjoint_electron_track(
    e_seed_mev: f64,
    source_mev: f64,
    shield_mm: f64,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    seed: u64,
) -> Result<Vec<AdjStep>> {
    let mono = [SpectrumPoint {
        energy_mev: source_mev,
        value: 1.0,
    }];
    dump_adjoint_electron_track_with_source(e_seed_mev, &mono, shield_mm, mg, tables, seed)
}

/// As [`dump_adjoint_electron_track`], with the source region carrying an
/// arbitrary spectrum instead of one line.
///
/// The distinction is not cosmetic. An adjoint history scores `weight × J(group
/// of its arrival energy)` (`adjoint_score_at_source`), so against a mono line
/// only a walk that arrives in that one group registers at all — and a walk
/// seeded at 0.3 MeV gaining ~0.5 MeV/mm overshoots it within two steps. That
/// makes a mono source measure group-matching luck, not transport. A band wide
/// enough to cover where the walks actually arrive turns the score fraction back
/// into the transport observable it is meant to be.
pub fn dump_adjoint_electron_track_with_source(
    e_seed_mev: f64,
    source_points: &[SpectrumPoint],
    shield_mm: f64,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    seed: u64,
) -> Result<Vec<AdjStep>> {
    dump_adjoint_electron_track_backed(e_seed_mev, source_points, shield_mm, 0.0, mg, tables, seed)
}

/// As [`dump_adjoint_electron_track_with_source`], with `backing_mm` of the same
/// shield material behind the detector.
///
/// Without it the slab kills any reverse history that turns around and crosses
/// the detector plane, which is a property of the harness rather than of the
/// transport — see [`build_shield_slab_geometry_backed`]. Zero reproduces the
/// original geometry exactly.
pub fn dump_adjoint_electron_track_backed(
    e_seed_mev: f64,
    source_points: &[SpectrumPoint],
    shield_mm: f64,
    backing_mm: f64,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    seed: u64,
) -> Result<Vec<AdjStep>> {
    let shield_cm = shield_mm / 10.0;
    let (geometry, layout) = build_shield_slab_geometry_backed(
        shield_cm,
        1e-3,
        5.0,
        backing_mm / 10.0,
        crate::physics::MaterialKind::Al,
    );
    let xs = MultigroupXs::for_species(mg, ParticleType::Electron)?;
    let al_m = mg.material(crate::physics::MaterialKind::Al.id()).unwrap();

    let source = SourceSpectrum::from_irene_fluence(
        al_m,
        source_points,
        ParticleType::Electron,
        Some(layout.source_region),
        1.0,
    );

    let opts = TrackOptions {
        record_tracks: true,
        max_track_points: 8192,
        max_collisions: 4000,
        electron_chms: crate::mc3d::track::electron_chms_enabled(),
        disable_electron_csd: std::env::var("SRTC_DISABLE_E_CSD")
            .map(|v| v == "1")
            .unwrap_or(false),
        ..TrackOptions::default()
    };
    let wc = WeightConfig::default();

    let mut p = Particle::new(
        layout.detector_position,
        DVec3::new(0.0, 0.0, -1.0), // toward the source (−z)
        e_seed_mev,
        ParticleType::Electron,
        TransportMode::Adjoint,
        1.0,
    );
    p.adjoint_detector_id = Some(1);

    let mut bank = DetectorBank::new();
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let res = track_particle_3d(
        &mut p,
        &geometry,
        &xs,
        Some(tables),
        &wc,
        &mut bank,
        Some(&source),
        None,
        &opts,
        &mut rng,
    );

    let mut out = Vec::new();
    let (mut path, mut prev_pos, mut prev_e) = (0.0, layout.detector_position, e_seed_mev);
    for (i, w) in res.waypoints.iter().enumerate() {
        let pos = DVec3::new(w.position[0], w.position[1], w.position[2]);
        let d = pos - prev_pos;
        let seg = d.length();
        path += seg;
        let cos_to_source = if seg > 1e-12 { -d.z / seg } else { 1.0 };
        let (event, score) = match &w.event {
            TrackEvent::AdjointScore { score, .. } => ("AdjointScore".to_string(), *score),
            e => (
                format!("{e:?}")
                    .split_whitespace()
                    .next()
                    .unwrap()
                    .to_string(),
                0.0,
            ),
        };
        out.push(AdjStep {
            i,
            x_mm: pos.x * 10.0,
            y_mm: pos.y * 10.0,
            z_mm: pos.z * 10.0,
            path_mm: path * 10.0,
            energy_mev: w.energy,
            de_mev: w.energy - prev_e,
            cos_to_source,
            weight: w.weight,
            event,
            score,
        });
        prev_pos = pos;
        prev_e = w.energy;
    }
    Ok(out)
}

/// One adjoint history reduced to the quantities the SRTC↔Geant4 comparison
/// turns on (`docs/ADJOINT_ELECTRON_SINGLE_TRACK.md`): how fast the reverse walk
/// gains energy, how straight it stays, and whether it ever reaches the source.
#[derive(Debug, Clone)]
pub struct AdjTrackSummary {
    pub track: usize,
    pub seed: u64,
    /// Did the reverse walk leave the shield at all (reach the source side)?
    /// Distinct from `scored`: a history can exit and still not register.
    pub escaped_shield: bool,
    /// Did it reach the source region and score?
    pub scored: bool,
    pub score: f64,
    pub n_steps: usize,
    pub path_mm: f64,
    /// Straight-line detector→end distance.
    pub displacement_mm: f64,
    /// `path / displacement`: 1.0 is a straight line. Geant4's adjoint electron
    /// runs ≈1.04 through 2 mm Al; SRTC's wandering off is the open bug.
    pub detour: f64,
    pub e_start_mev: f64,
    pub e_end_mev: f64,
    /// Mean reverse energy gain per unit path — the CSD ingredient, which
    /// already matched Geant4 (~0.5 MeV/mm) when the tracks were first compared.
    pub gain_mev_per_mm: f64,
}

/// Reduce one history, measuring only the part of the walk that is **inside the
/// shield**.
///
/// A history that leaves the shield then flies to the world boundary adds tens
/// of mm of straight vacuum path. Left in, that path dominates: it pulls the
/// detour ratio toward 1.0 (a long straight leg) and divides the energy gain by
/// a length over which no energy was gained — measured 0.04 MeV/mm against 0.44
/// for the same walk. Both are exactly the quantities the Geant4 comparison
/// turns on, and Geant4's own tracks stop at the shield exit, so the SRTC side
/// has to as well.
///
/// `exit_z_mm` is the shield's source-side face (z = 0 in this harness's slab).
pub fn summarize_track_in_shield(
    track: usize,
    seed: u64,
    all_steps: &[AdjStep],
    exit_z_mm: f64,
) -> AdjTrackSummary {
    // Keep everything up to and including the first step at/behind the exit face.
    let cut = all_steps
        .iter()
        .position(|s| s.z_mm <= exit_z_mm + 1e-9)
        .map(|i| i + 1)
        .unwrap_or(all_steps.len());
    let escaped_shield =
        cut < all_steps.len() || all_steps.last().is_some_and(|s| s.z_mm <= exit_z_mm + 1e-9);
    let steps = &all_steps[..cut];
    let mut summary = summarize_track(track, seed, steps);
    summary.escaped_shield = escaped_shield;
    // Scoring is a property of the whole history, not of the in-shield part.
    summary.scored = all_steps.iter().any(|s| s.event == "AdjointScore");
    summary.score = all_steps.iter().map(|s| s.score).sum();
    summary
}

pub fn summarize_track(track: usize, seed: u64, steps: &[AdjStep]) -> AdjTrackSummary {
    let last = steps.last();
    let path_mm = last.map(|s| s.path_mm).unwrap_or(0.0);
    let (x0, y0, z0) = steps
        .first()
        .map(|s| (s.x_mm, s.y_mm, s.z_mm))
        .unwrap_or((0.0, 0.0, 0.0));
    let displacement_mm = last
        .map(|s| ((s.x_mm - x0).powi(2) + (s.y_mm - y0).powi(2) + (s.z_mm - z0).powi(2)).sqrt())
        .unwrap_or(0.0);
    let e_start = steps.first().map(|s| s.energy_mev).unwrap_or(0.0);
    let e_end = last.map(|s| s.energy_mev).unwrap_or(0.0);
    let scored = steps.iter().any(|s| s.event == "AdjointScore");
    AdjTrackSummary {
        track,
        seed,
        escaped_shield: false,
        scored,
        score: steps.iter().map(|s| s.score).sum(),
        n_steps: steps.len(),
        path_mm,
        displacement_mm,
        // A track that never moved is straight by definition, not infinitely bent.
        detour: if displacement_mm > 1e-9 {
            path_mm / displacement_mm
        } else {
            1.0
        },
        e_start_mev: e_start,
        e_end_mev: e_end,
        gain_mev_per_mm: if path_mm > 1e-9 {
            (e_end - e_start) / path_mm
        } else {
            0.0
        },
    }
}

/// JSON for one history — the schema the Geant4 side emits too, so
/// `scripts/adjoint_track_diff.py` can put the two walks side by side without
/// either engine's text format in the way. Hand-written rather than serde: this
/// is one flat object and the crate does not otherwise serialize these types.
pub fn track_to_json(
    engine: &str,
    summary: &AdjTrackSummary,
    steps: &[AdjStep],
    seed_mev: f64,
    source_mev: f64,
    shield_mm: f64,
    with_steps: bool,
) -> String {
    let mut s = String::new();
    s.push_str(&format!(
        r#"{{"engine":"{engine}","track":{},"seed":{},"particle":"electron","seed_mev":{:.6},"source_mev":{:.6},"shield_mm":{:.6},"escaped_shield":{},"scored":{},"score":{:.6e},"n_steps":{},"path_mm":{:.6},"displacement_mm":{:.6},"detour":{:.6},"e_start_mev":{:.6},"e_end_mev":{:.6},"gain_mev_per_mm":{:.6}"#,
        summary.track, summary.seed, seed_mev, source_mev, shield_mm,
        summary.escaped_shield, summary.scored, summary.score, summary.n_steps, summary.path_mm,
        summary.displacement_mm, summary.detour, summary.e_start_mev,
        summary.e_end_mev, summary.gain_mev_per_mm,
    ));
    if with_steps {
        s.push_str(r#","steps":["#);
        for (k, st) in steps.iter().enumerate() {
            if k > 0 {
                s.push(',');
            }
            s.push_str(&format!(
                r#"{{"i":{},"x_mm":{:.6},"y_mm":{:.6},"z_mm":{:.6},"e_mev":{:.6},"de_mev":{:.6},"path_mm":{:.6},"cos_to_source":{:.6},"weight":{:.6e},"event":"{}","score":{:.6e}}}"#,
                st.i, st.x_mm, st.y_mm, st.z_mm, st.energy_mev, st.de_mev,
                st.path_mm, st.cos_to_source, st.weight, st.event, st.score,
            ));
        }
        s.push(']');
    }
    s.push('}');
    s
}

/// Population statistics over a batch of single histories — what turns the
/// track dump from an anecdote into a measurement. The score fraction is the
/// one that maps onto the dose deficit: the reverse walk under-delivers arrival
/// flux precisely because histories wander off and never reach the source.
#[derive(Debug, Clone)]
pub struct AdjTrackStats {
    pub n: usize,
    pub escaped: usize,
    pub scored: usize,
    pub score_fraction: f64,
    pub mean_detour: f64,
    pub mean_gain_mev_per_mm: f64,
    pub mean_path_mm: f64,
    pub mean_steps: f64,
}

pub fn summarize_batch(summaries: &[AdjTrackSummary]) -> AdjTrackStats {
    let n = summaries.len().max(1);
    let mean = |f: &dyn Fn(&AdjTrackSummary) -> f64| -> f64 {
        summaries.iter().map(f).sum::<f64>() / n as f64
    };
    AdjTrackStats {
        n: summaries.len(),
        escaped: summaries.iter().filter(|s| s.escaped_shield).count(),
        scored: summaries.iter().filter(|s| s.scored).count(),
        score_fraction: summaries.iter().filter(|s| s.scored).count() as f64 / n as f64,
        mean_detour: mean(&|s| s.detour),
        mean_gain_mev_per_mm: mean(&|s| s.gain_mev_per_mm),
        mean_path_mm: mean(&|s| s.path_mm),
        mean_steps: mean(&|s| s.n_steps as f64),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;

    fn step(i: usize, x: f64, z: f64, e: f64, path: f64, event: &str) -> AdjStep {
        AdjStep {
            i,
            x_mm: x,
            y_mm: 0.0,
            z_mm: z,
            path_mm: path,
            energy_mev: e,
            de_mev: 0.0,
            cos_to_source: 1.0,
            weight: 1.0,
            event: event.to_string(),
            score: if event == "AdjointScore" { 2.5 } else { 0.0 },
        }
    }

    /// The three ingredients have to come out of a track independently — a
    /// straight walk and a wandering one of the same path length must differ in
    /// `detour` alone, or the SRTC↔Geant4 table cannot separate scattering from
    /// energy gain.
    #[test]
    fn detour_measures_wandering_not_path_length() {
        let straight = vec![
            step(0, 0.0, 0.0, 1.0, 0.0, "Source"),
            step(1, 0.0, 2.0, 2.0, 2.0, "Death"),
        ];
        // Same 2 mm of path, but it doubles back: half the displacement.
        let wandering = vec![
            step(0, 0.0, 0.0, 1.0, 0.0, "Source"),
            step(1, 0.0, 1.5, 1.5, 1.5, "Collision"),
            step(2, 0.0, 1.0, 2.0, 2.0, "Death"),
        ];
        let a = summarize_track(0, 7, &straight);
        let b = summarize_track(1, 7, &wandering);
        assert!((a.detour - 1.0).abs() < 1e-9, "{a:?}");
        assert!((b.detour - 2.0).abs() < 1e-9, "{b:?}");
        assert!((a.path_mm - b.path_mm).abs() < 1e-9, "same path length");
        assert!(
            (a.gain_mev_per_mm - b.gain_mev_per_mm).abs() < 1e-9,
            "same energy gain"
        );
    }

    #[test]
    fn a_track_that_reaches_the_source_is_marked_scored() {
        let scored = vec![
            step(0, 0.0, 0.0, 1.0, 0.0, "Source"),
            step(1, 0.0, 2.0, 2.0, 2.0, "AdjointScore"),
        ];
        let s = summarize_track(0, 1, &scored);
        assert!(s.scored);
        assert!((s.score - 2.5).abs() < 1e-9);
        let stats = summarize_batch(&[
            s,
            summarize_track(
                1,
                2,
                &[
                    step(0, 0.0, 0.0, 1.0, 0.0, "Source"),
                    step(1, 0.0, 1.0, 1.2, 1.0, "Death"),
                ],
            ),
        ]);
        assert_eq!(stats.scored, 1);
        assert!((stats.score_fraction - 0.5).abs() < 1e-9);
    }

    /// The JSON is the contract with the Geant4 side; the differ reads these
    /// keys by name.
    #[test]
    fn json_carries_the_fields_the_differ_reads() {
        let steps = vec![
            step(0, 0.0, 0.0, 1.0, 0.0, "Source"),
            step(1, 0.5, 2.0, 2.0, 2.1, "AdjointScore"),
        ];
        let j = track_to_json(
            "srtc",
            &summarize_track(3, 9, &steps),
            &steps,
            1.0,
            2.0,
            2.0,
            true,
        );
        for key in [
            "\"engine\":\"srtc\"",
            "\"track\":3",
            "\"seed\":9",
            "\"scored\":true",
            "\"detour\":",
            "\"gain_mev_per_mm\":",
            "\"e_start_mev\":",
            "\"steps\":[",
            "\"x_mm\":",
            "\"cos_to_source\":",
        ] {
            assert!(j.contains(key), "missing {key} in {j}");
        }
        // --summary-only drops the per-step array and nothing else.
        let brief = track_to_json(
            "srtc",
            &summarize_track(3, 9, &steps),
            &steps,
            1.0,
            2.0,
            2.0,
            false,
        );
        assert!(!brief.contains("\"steps\""));
        assert!(brief.contains("\"detour\":"));
    }

    #[test]
    #[ignore = "diagnostic: writes tracks, asserts nothing; run explicitly"]
    fn adjoint_electron_single_tracks() {
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries unavailable");
            return;
        }
        let dd = Path::new("data/processed/jendl-5");
        let mg = MultigroupData::load(dd).expect("mg");
        let tables = PhysicsTables::load(dd).expect("tables");
        let mode = if crate::mc3d::track::electron_chms_enabled() {
            "CH-MS"
        } else if std::env::var("SRTC_DISABLE_E_CSD")
            .map(|v| v == "1")
            .unwrap_or(false)
        {
            "matrix-CSD"
        } else {
            "op-split"
        };
        // Seed the adjoint electron below the 1 MeV source and let it gain energy
        // back through 2 mm Al; it should score when it reaches ~1 MeV at the source.
        for e_seed in [0.3_f64, 1.0, 2.0] {
            let steps =
                dump_adjoint_electron_track(e_seed, 1.0, 2.0, &mg, &tables, 42).expect("track");
            eprintln!(
                "\n=== SRTC adjoint e- [{}]  seed={:.2} MeV  source=1.0 MeV  2 mm Al ===",
                mode, e_seed
            );
            eprintln!("  i   z(mm)  path(mm)   E(MeV)     dE     cosSrc   weight    event");
            for s in &steps {
                eprintln!(
                    "{:3} {:7.3} {:8.3} {:8.4} {:8.4} {:8.3} {:9.3e}  {}{}",
                    s.i,
                    s.z_mm,
                    s.path_mm,
                    s.energy_mev,
                    s.de_mev,
                    s.cos_to_source,
                    s.weight,
                    s.event,
                    if s.score != 0.0 {
                        format!(" score={:.3e}", s.score)
                    } else {
                        String::new()
                    }
                );
            }
        }
    }
}
