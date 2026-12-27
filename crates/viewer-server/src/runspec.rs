//! Assemble the deck / config that each run consumes — the written inputs are the
//! source of truth. Geometry is emitted once (base deck verbatim + GUI shapes) via
//! [`crate::deck::emit_deck`] and referenced by both the raytrace deck and the mc3d
//! adjoint config.

use std::fmt::Write as _;
use std::path::Path;

use anyhow::Result;
use serde::Deserialize;

use crate::deck::emit_deck_with_detectors;
use crate::scene::PointDetector;
use crate::shapes::UserShape;

/// The dose-response detector both run paths score, as a thickness in cm.
///
/// One constant because the two paths are read side by side in the GUI: the
/// Run panel's raytrace dose and the Adjoint tab's dose get compared directly,
/// and until this was shared they scored *different detectors* — the raytrace
/// deck (and the 1D `dose-depth-curve` deck it mirrors, `dose_depth_deck` in
/// src/main.rs) wrote `THICKNESS_CM=0.01`, while the adjoint spec defaulted to
/// a flat `detector_areal_g_cm2 = 0.1`, i.e. 0.043 cm of silicon — 4.3× thicker.
///
/// The response is `min(S·ρt, E)/ρt`, so the mismatch is invisible for
/// penetrating particles (S does not depend on thickness) and shows up only for
/// particles that stop inside the detector — which is exactly the regime where
/// the two estimates are most worth comparing. Measured on a 1 g/cm² Al sphere
/// it moved the adjoint electron dose by 1.10×.
pub const DETECTOR_THICKNESS_CM: f64 = 0.01;

/// That detector's areal density for a response material of the given density.
/// The adjoint config states areal density directly where the deck paths state
/// a thickness and let the material table supply ρ; this is the conversion, so
/// both describe the same physical detector for any response material.
/// Silicon's density, as written into every generated deck's `MATERIAL NAME=SI`
/// card — the fallback response density when a material cannot be resolved.
pub const SILICON_DENSITY_G_CM3: f64 = 2.33;

pub fn detector_areal_g_cm2(response_density_g_cm3: f64) -> f64 {
    DETECTOR_THICKNESS_CM * response_density_g_cm3
}

/// A source spectrum point (differential flux vs energy).
#[derive(Debug, Clone, Deserialize)]
pub struct SpectrumPoint {
    pub energy_mev: f64,
    pub value: f64,
}

/// One source species in a raytrace run.
///
/// Heavy ions carry `z`/`a` and emit `SPECTRUM PARTICLE=ION Z=.. A=..`; named
/// particles emit `SPECTRUM PARTICLE=<name>`. Energies are total MeV per particle
/// either way, matching what the deck parser and both transport engines expect.
#[derive(Debug, Clone, Deserialize)]
pub struct RaytraceSource {
    /// "proton" | "electron" | "ion"
    pub particle: String,
    #[serde(default)]
    pub z: Option<u32>,
    #[serde(default)]
    pub a: Option<u32>,
    pub spectrum: Vec<SpectrumPoint>,
}

/// Inputs for a raytrace-dose run.
#[derive(Debug, Clone, Deserialize)]
pub struct RaytraceSpec {
    /// "proton" | "electron" — the primary species, and what names the run.
    pub particle: String,
    #[serde(default)]
    pub spectrum: Vec<SpectrumPoint>,
    /// Additional species transported in the SAME run, each as its own SPECTRUM
    /// block. The deck parser and `DeterministicEngine::build` already accept many
    /// sources, so a whole GCR environment (~28 species) rides one job instead of
    /// the one-job-per-species fan-out the UI used for proton/electron.
    #[serde(default)]
    pub extra_sources: Vec<RaytraceSource>,
    /// Absolute path to the dose-depth curve CSV. Optional when the
    /// deterministic transport runs (the curve is then only a cross-check).
    #[serde(default)]
    pub curve_path: Option<String>,
    pub detector: [f64; 3],
    #[serde(default = "default_detector_material")]
    pub detector_material: String,
    #[serde(default = "default_n_azimuth")]
    pub n_azimuth: usize,
    #[serde(default = "default_n_polar")]
    pub n_polar: usize,
    #[serde(default)]
    pub depth_in_mm: bool,
    /// Absolute path to a spectrum-vs-depth dir (`<particle>_<d>gcm2.csv`). When
    /// set, the raytrace also emits interpolated per-particle spectra.
    #[serde(default)]
    pub spectra_dir: Option<String>,
    /// Deterministic per-ray spectrum transport (default on). Needs `data_dir`.
    #[serde(default = "default_deterministic")]
    pub deterministic: bool,
    /// Absolute path to the physics data dir (`PHYSICS DATA_DIR=`), required
    /// by the deterministic transport.
    #[serde(default)]
    pub data_dir: Option<String>,
    /// Heavy-ion tracking cut [MeV/nucleon]: ions slower than this are neither
    /// transported nor scored into the LET spectrum. Defaults to CREME96's
    /// 10 MeV/u — see `TransportConfig::ion_min_energy_mev_per_nucleon`.
    #[serde(default = "default_ion_min_energy")]
    pub ion_min_energy_mev_per_nucleon: f64,
}

fn default_ion_min_energy() -> f64 {
    10.0
}

fn default_deterministic() -> bool {
    true
}

fn default_detector_material() -> String {
    "SI".to_string()
}
fn default_n_azimuth() -> usize {
    72
}
fn default_n_polar() -> usize {
    36
}

/// Inputs for an adjoint Monte Carlo run.
#[derive(Debug, Clone, Deserialize)]
pub struct AdjointSpec {
    /// Transport neutrons (off by default, `[weight] adjoint_neutrons`).
    #[serde(default)]
    pub neutrons: bool,
    #[serde(default = "default_histories")]
    pub n_histories: usize,
    pub surface_detector_id: usize,
    pub volume_detector_id: usize,
    #[serde(default = "default_forward_per_adjoint")]
    pub forward_per_adjoint: usize,
    /// Two-step surface coupling: the region to score in.
    ///
    /// ONE selection, because there is only one thing to choose. The coupling
    /// surface is this region's own boundary — adjoint particles leave that
    /// surface for the world sphere, where they are folded against the
    /// environment, and the flux this yields is then transported forward back
    /// through the same region. A second, independent surface would be a
    /// different scheme; here the surface and the volume are two views of one
    /// part, and asking for both invites picking a pair that cannot work.
    ///
    /// When set, the run emits `workflow = "surface_coupled"` with generated
    /// `TYPE SURFACE` and `TYPE VOLUME` cards. Absent, the run falls back to the
    /// legacy point-sourced `adjoint_surface_forward`.
    #[serde(default)]
    pub scoring_region_id: Option<usize>,
    /// Record forward and adjoint tracks for the 3D overlay.
    ///
    /// VESTIGIAL: accepted for wire compatibility and acted on by nothing. The
    /// viewer's track recording goes through `ForwardTracksSpec` /
    /// `Forward3dSpec`, which have their own `record_tracks`. Remove once it is
    /// confirmed no client sends it here (see docs/OPEN_SOURCE_RELEASE_PLAN.md).
    #[serde(default)]
    #[allow(dead_code)]
    pub record_tracks: bool,
    /// Environments the reverse leg folds against. Several may share one run:
    /// the coupled multigroup source vector is indexed by the coupled group and
    /// the species blocks are disjoint, so they merge by addition and a single
    /// pass transports every species the environment supplies.
    #[serde(default)]
    pub environments: Vec<AdjointEnvironment>,
    /// Void region the environment enters from; auto-resolved when omitted.
    #[serde(default)]
    pub source_region: Option<usize>,
}

/// One species' environment for the reverse leg.
#[derive(Debug, Clone, Deserialize)]
pub struct AdjointEnvironment {
    /// "proton" | "electron".
    pub particle: String,
    pub spectrum: Vec<SpectrumPoint>,
}

fn default_histories() -> usize {
    200
}
fn default_forward_per_adjoint() -> usize {
    2
}

/// Write `geometry.mcnp` (base + shapes) into `dir` and return the raytrace deck text.
pub fn build_raytrace_deck(
    dir: &Path,
    base_text: Option<&str>,
    shapes: &[UserShape],
    detectors: &[PointDetector],
    spec: &RaytraceSpec,
    omit_deck_points: bool,
) -> Result<String> {
    write_geometry(dir, base_text, shapes, detectors, omit_deck_points)?;

    let mut s = String::new();
    writeln!(s, "# raytrace deck assembled by the SRTC web viewer")?;
    writeln!(s)?;
    writeln!(s, "SPECTRUM PARTICLE={}", spec.particle.to_uppercase())?;
    if spec.spectrum.len() >= 2 {
        for p in &spec.spectrum {
            writeln!(s, "  {:.6e} {:.6e}", p.energy_mev, p.value)?;
        }
    } else {
        // Fallback mono line so the deck parses; curve mode dose is depth-driven.
        writeln!(s, "  100.0 1.0")?;
        writeln!(s, "  100.1 1.0")?;
    }
    writeln!(s, "END_SPECTRUM")?;
    writeln!(s)?;
    // Extra species (heavy ions, or a second light species) as further blocks.
    for source in &spec.extra_sources {
        if source.spectrum.len() < 2 {
            continue;
        }
        match (source.z, source.a) {
            (Some(z), Some(a)) if z >= 1 => {
                writeln!(s, "SPECTRUM PARTICLE=ION Z={z} A={a}")?;
            }
            _ => writeln!(s, "SPECTRUM PARTICLE={}", source.particle.to_uppercase())?,
        }
        for p in &source.spectrum {
            writeln!(s, "  {:.6e} {:.6e}", p.energy_mev, p.value)?;
        }
        writeln!(s, "END_SPECTRUM")?;
        writeln!(s)?;
    }
    writeln!(s, "MATERIAL NAME=SI DENSITY_G_CM3=2.33")?;
    writeln!(s, "MATERIAL NAME=AL DENSITY_G_CM3=2.699")?;
    writeln!(
        s,
        "DETECTOR MATERIAL={} THICKNESS_CM={} X={} Y={} Z={}",
        spec.detector_material,
        DETECTOR_THICKNESS_CM,
        spec.detector[0],
        spec.detector[1],
        spec.detector[2]
    )?;
    writeln!(s, "SHIELD MATERIAL=AL THICKNESS_G_CM2=1.0")?;
    if spec.deterministic {
        let data_dir = spec.data_dir.as_deref().unwrap_or("data/processed");
        writeln!(s, "PHYSICS DATA_DIR={data_dir}")?;
    }
    writeln!(s, "MCNP_GEOMETRY FILE=geometry.mcnp")?;
    let depth_flag = if spec.depth_in_mm {
        " DEPTH_IN_MM=1"
    } else {
        ""
    };
    let det_flag = if spec.deterministic {
        " DETERMINISTIC=1"
    } else {
        ""
    };
    let curve_flag = if let Some(curve_path) = spec.curve_path.as_deref() {
        writeln!(s, "RAYTRACE_CURVE NAME=C FILE={curve_path}")?;
        // Log-log, as the rays panel reads the same file: dose falls by decades
        // between depths, and a straight line there read 10% high at 1 mm.
        " CURVE=C INTERP=LOG"
    } else {
        ""
    };
    if let Some(dir) = spec.spectra_dir.as_deref() {
        writeln!(s, "RAYTRACE_SPECTRUM NAME=S FILE={dir}")?;
    }
    writeln!(
        s,
        "RAYTRACE N_AZIMUTH={} N_POLAR={} GEOMETRY=MCNP{curve_flag} DETECTOR_X={} DETECTOR_Y={} DETECTOR_Z={}{}{}",
        spec.n_azimuth, spec.n_polar, spec.detector[0], spec.detector[1], spec.detector[2], depth_flag, det_flag
    )?;
    // Heavy-ion tracking cut. Emitted only when ions are actually present, so a
    // proton/electron-only deck is byte-identical to what it was before.
    let has_ions = spec
        .extra_sources
        .iter()
        .any(|src| src.z.is_some_and(|z| z >= 1));
    if has_ions {
        writeln!(
            s,
            "TRANSPORT METHOD=RAYTRACE ION_EMIN_MEV_PER_NUCLEON={}",
            spec.ion_min_energy_mev_per_nucleon
        )?;
    } else {
        writeln!(s, "TRANSPORT METHOD=RAYTRACE")?;
    }

    let path = dir.join("raytrace.deck");
    std::fs::write(&path, &s)?;
    Ok(s)
}

/// Refuse an environment species the 3D multigroup stack has no block for:
/// anything but electron, photon, proton, neutron, alpha / He-4, He-3,
/// deuteron and triton. Heavy ions (z > 2, `ion:Z:A`) belong to the 1D engine
/// (the raytrace / dose-depth heavy-ion environment), and are never sent to
/// `srtc mc3d` to be transported as protons.
pub fn ensure_3d_species(particle: &str) -> Result<()> {
    let p = particle.trim().to_ascii_lowercase();
    // `ion:Z:A` (the srtc spelling of a nucleus): only p, d, t, ³He and ⁴He
    // have a block.
    let light_ion_za = p
        .strip_prefix("ion:")
        .is_some_and(|za| matches!(za, "1:1" | "1:2" | "1:3" | "2:3" | "2:4"));
    let ok = light_ion_za
        || matches!(
            p.as_str(),
            "electron"
                | "e-"
                | "photon"
                | "gamma"
                | "proton"
                | "p"
                | "neutron"
                | "n"
                | "alpha"
                | "he4"
                | "he3"
                | "deuteron"
                | "d"
                | "triton"
                | "t"
        );
    if ok {
        return Ok(());
    }
    anyhow::bail!(
        "environment species '{particle}' cannot be transported by the 3D adjoint/forward MC: \
         it has e, γ, p, n, α, ³He, d and t blocks and no heavy-ion (z > 2) transport. Run heavy \
         ions through the raytrace heavy-ion environment (the 1D engine) instead"
    )
}

/// Write `geometry.mcnp` + `config.toml` for an adjoint mc3d run into `dir`.
pub fn build_adjoint_config(
    dir: &Path,
    base_text: Option<&str>,
    shapes: &[UserShape],
    detectors: &[PointDetector],
    data_dir: &str,
    spec: &AdjointSpec,
    omit_deck_points: bool,
) -> Result<String> {
    // The 3D multigroup stack transports e, γ, p, n and the light ions (α, ³He,
    // d, t) — nothing heavier. A z > 2 environment is refused here, before a
    // job exists, with the path that does transport it; `srtc mc3d` refuses it
    // too (never transporting an ion as a proton), but only once the run starts.
    for env in &spec.environments {
        ensure_3d_species(&env.particle)?;
    }
    // Surface and volume detector cards, both generated from the ONE region the
    // user picked. Only point detectors used to be emitted, so the
    // surface->volume mode's dropdowns were empty for any scene the viewer built
    // and the run was permanently blocked behind "No adjoint surface selected".
    //
    // The surface is resolved from the region rather than taken from the client:
    // it is the region's own boundary by construction, so there is nothing for a
    // caller to get wrong, and a region with no single boundary (a union of
    // bodies) is refused here rather than silently coupling on one of its parts.
    let build = crate::scene::cached_geometry_build(base_text, None, shapes)?;
    let coupling_surface_id = match spec.scoring_region_id {
        Some(rid) => {
            let region = build.geometry.regions.get(rid).ok_or_else(|| {
                anyhow::anyhow!(
                    "scoring region {rid} is not in this geometry ({} regions)",
                    build.geometry.regions.len()
                )
            })?;
            let sid = crate::scene::bounding_surface_id(&region.tree).ok_or_else(|| {
                anyhow::anyhow!(
                    "region '{}' has no single bounding surface, so there is nothing to \
                     collect the boundary flux on. It is built from a union of bodies; \
                     score in one of them instead.",
                    region.name
                )
            })?;
            Some(sid)
        }
        None => None,
    };
    let surface_detectors: Vec<crate::scene::SurfaceDetector> = coupling_surface_id
        .map(|surface_id| {
            vec![crate::scene::SurfaceDetector {
                surface_id,
                name: Some("scoring_surface".into()),
            }]
        })
        .unwrap_or_default();
    let volume_detectors: Vec<crate::scene::VolumeDetector> = spec
        .scoring_region_id
        .map(|region_id| {
            vec![crate::scene::VolumeDetector {
                region_id,
                name: Some("scoring_volume".into()),
            }]
        })
        .unwrap_or_default();
    let geom_text = crate::deck::emit_deck_with_all_detectors_and_surfaces(
        base_text,
        shapes,
        detectors,
        &volume_detectors,
        &surface_detectors,
        omit_deck_points,
    )?;

    // The environment needs a region to enter from, and the reverse leg needs
    // somewhere to go: every stage-1 history is launched OUTWARD from the
    // scoring volume's surface toward the world sphere, so without a void
    // outside the assembly all of them are born in unclaimed space and killed
    // before their first step. A GUI-authored deck has no world at all, so this
    // is the normal case, not the edge one.
    let (geom_text, auto_space) = crate::deck::ensure_space_region(&geom_text)?;
    std::fs::write(dir.join("geometry.mcnp"), &geom_text)?;
    // One fluence file per species. They share the source region and merge into
    // one coupled source vector, so a proton AND an electron environment run in
    // a single pass rather than as two runs summed afterwards.
    let envs: Vec<(&AdjointEnvironment, String)> = spec
        .environments
        .iter()
        .enumerate()
        .map(|(i, e)| {
            (
                e,
                if i == 0 {
                    "source.csv".to_string()
                } else {
                    format!("source_{}.csv", e.particle)
                },
            )
        })
        .collect();
    for (env, file) in &envs {
        write_irene_fluence_as(dir, &env.spectrum, file)?;
    }

    // Detector ids are assigned in emission order by `emit_deck_with_*`: deck
    // detectors first, then GUI points, then volumes, then surfaces. Re-parsing
    // the emitted deck is how the config learns the ids rather than predicting
    // them — the prediction is exactly the kind of thing that silently drifts
    // when the emitter's order changes.
    let emitted = geometry::parse_geometry(&geom_text)
        .map_err(|e| anyhow::anyhow!("re-parsing the emitted deck: {e}"))?;
    let surface_det_id = emitted
        .detectors
        .iter()
        .find(|d| matches!(d.kind, geometry::DetectorKind::Surface { .. }))
        .map(|d| d.id);
    let volume_det_id = emitted
        .detectors
        .iter()
        .find(|d| matches!(d.kind, geometry::DetectorKind::Volume { .. }))
        .map(|d| d.id);

    let importances: Vec<String> = emitted
        .regions
        .iter()
        .map(|r| {
            if r.is_world {
                "0.0".to_string()
            } else {
                format!("{:.1}", r.importance.max(1.0))
            }
        })
        .collect();

    let source_region = spec.source_region.or(auto_space);
    let coupled = spec.scoring_region_id.is_some()
        && surface_det_id.is_some()
        && volume_det_id.is_some()
        && source_region.is_some()
        && !envs.is_empty();
    if spec.scoring_region_id.is_some() && source_region.is_none() {
        anyhow::bail!(
            "no source region: the reverse leg has to reach the environment, but the deck \
             has a world and no void for it to enter from. Add a void cell between the \
             assembly and the world, or pick a source region explicitly."
        );
    }
    let (workflow, sid, vid) = if coupled {
        (
            "surface_coupled",
            surface_det_id.unwrap(),
            volume_det_id.unwrap(),
        )
    } else {
        (
            "adjoint_surface_forward",
            spec.surface_detector_id,
            spec.volume_detector_id,
        )
    };

    let toml = format!(
        r#"# adjoint MC config assembled by the SRTC web viewer
mode = "adjoint"
workflow = "{workflow}"
n_histories = {n}

output_path = "results.h5"
geometry_path = "geometry.mcnp"
xs_path = "{data}"
source_path = "{data}"

[workflow_params]
surface_detector_id = {sid}
volume_detector_id = {vid}
surface_source_path = "boundary_flux.h5"
forward_per_adjoint = {fpa}
reuse_surface_source = false

{source_block}
[weight]
region_importances = [{imps}]
{neutrons}weight_diagnostics = false
detector_response_material = "silicon"
"#,
        neutrons = neutrons_line(spec.neutrons),
        n = spec.n_histories,
        data = data_dir,
        fpa = spec.forward_per_adjoint,
        imps = importances.join(", "),
        source_block = match (source_region, envs.first()) {
            (Some(src), Some((first, first_file))) => {
                let mut b = format!(
                    "\n[forward_source]\nregion_id = {src}\nparticle = \"{}\"\nfluence_file = \"{first_file}\"\n",
                    first.particle,
                );
                for (env, file) in envs.iter().skip(1) {
                    b.push_str(&format!(
                        "\n[[forward_source.extra]]\nparticle = \"{}\"\nfluence_file = \"{file}\"\n",
                        env.particle,
                    ));
                }
                b
            }
            _ => String::new(),
        },
    );

    std::fs::write(dir.join("config.toml"), &toml)?;
    Ok(toml)
}

/// Inputs for a forward particle-track run (`pure_forward`), used to trace the paths
/// of protons/electrons/photons launched into the geometry from a source region.
#[derive(Debug, Clone, Deserialize)]
pub struct ForwardTracksSpec {
    /// `Some(false)`: leave out the neutrons the run makes, for the spectrum
    /// pass of an adjoint run without neutrons. `None` / `Some(true)`: keep them.
    #[serde(default)]
    pub neutrons: Option<bool>,
    /// "proton" | "electron" | "photon"
    pub particle: String,
    #[serde(default)]
    pub spectrum: Vec<SpectrumPoint>,
    /// Source region; omitted → resolved automatically like the adjoint run
    /// (outermost void, or an appended space region).
    #[serde(default)]
    pub region_id: Option<usize>,
    #[serde(default = "default_forward_histories")]
    pub n_histories: usize,
    /// GUI-authored point detectors to include alongside the base deck's detectors.
    #[serde(default)]
    pub detectors: Vec<PointDetector>,
    /// Internal-charging analysis: lower energy cut [MeV] on the electron integral.
    /// `Some` enables the `[charging]` section, so the tally carries a per-detector
    /// current density; `None` leaves it out entirely.
    #[serde(default)]
    pub charging_emin_mev: Option<f64>,
    /// Window the arriving fluence is averaged over [days]. 1.0 for a per-day flux
    /// source; the real mission duration for a time-integrated fluence one. Only
    /// read when `charging_emin_mev` is set.
    #[serde(default)]
    pub charging_averaging_days: Option<f64>,
}

fn default_forward_histories() -> usize {
    100
}

/// Refuse a source spectrum a run cannot mean anything with, saying which
/// species and why.
///
/// The 3D routes used to replace an empty or one-point spectrum with an
/// invented flat one (1, 10, 100 MeV at fluence 1) and report the resulting
/// dose as the user's; unsorted energies gave a dose of 1e-134 or 0, and a
/// spectrum whose positive points were too few failed later as "needs at least
/// two points" for a table that had two.
pub fn check_source_spectrum(spectrum: &[SpectrumPoint], species: &str) -> Result<()> {
    let what = format!("the {species} source spectrum");
    if spectrum.len() < 2 {
        anyhow::bail!("{what} needs at least 2 points, got {}", spectrum.len());
    }
    for (i, p) in spectrum.iter().enumerate() {
        if !p.energy_mev.is_finite() || !p.value.is_finite() {
            anyhow::bail!("{what} has a non-numeric entry at row {}", i + 1);
        }
        if p.energy_mev <= 0.0 {
            anyhow::bail!(
                "{what} has a non-positive energy at row {} ({} MeV)",
                i + 1,
                p.energy_mev
            );
        }
        if p.value < 0.0 {
            anyhow::bail!("{what} has a negative value at row {} ({})", i + 1, p.value);
        }
        if i > 0 && p.energy_mev <= spectrum[i - 1].energy_mev {
            anyhow::bail!(
                "{what} must be sorted by increasing energy with no repeats: row {} ({} MeV) \
                 does not follow row {} ({} MeV)",
                i + 1,
                p.energy_mev,
                i,
                spectrum[i - 1].energy_mev
            );
        }
    }
    if spectrum.iter().filter(|p| p.value > 0.0).count() < 2 {
        anyhow::bail!("{what} needs at least 2 points with a positive value");
    }
    Ok(())
}

/// Write an IRENE-format fluence file (`source.csv`) from a spectrum: an
/// `Energy levels (MeV):` header + one data row whose first 4 fields
/// (datetime,posx,posy,posz) are skipped, then one fluence per energy.
fn write_irene_fluence(dir: &Path, spectrum: &[SpectrumPoint]) -> Result<()> {
    write_irene_fluence_as(dir, spectrum, "source.csv")
}

/// As [`write_irene_fluence`], to a named file — one per species when several
/// environments share a run.
fn write_irene_fluence_as(dir: &Path, spectrum: &[SpectrumPoint], name: &str) -> Result<()> {
    let species = name
        .strip_prefix("source_")
        .and_then(|n| n.strip_suffix(".csv"))
        .unwrap_or("environment");
    check_source_spectrum(spectrum, species)?;
    let energies: Vec<String> = spectrum
        .iter()
        .map(|p| format!("{:.6}", p.energy_mev))
        .collect();
    let fluences: Vec<String> = spectrum
        .iter()
        .map(|p| format!("{:.6e}", p.value))
        .collect();
    let mut csv = String::new();
    writeln!(csv, "# Energy levels (MeV): {}", energies.join(" "))?;
    writeln!(csv, "# datetime(mjd),posx,posy,posz,fluence…")?;
    writeln!(csv, "57024.0,0.0,0.0,0.0,{}", fluences.join(","))?;
    std::fs::write(dir.join(name), csv)?;
    Ok(())
}

/// Translate the viewer geometry into Geant4 adjoint-app environment variables
/// (Part 3 Phase C). The dominant (largest-extent) CSG shape becomes the G4
/// `Shielding` volume — Box → `SHIELD_HX/HY/HZ`, Cylinder → `SHIELD_ROUT/HALFH`,
/// Sphere → `SHIELD_RADIUS`. Falls back to a spherical shield of `shield_mm` when no
/// usable shape is present. Deck coordinates (cm) are converted to mm (×10). Also
/// sets `G4_TALLY_OUT` so the app writes the viewer-format tally.json.
pub fn geant4_geometry_env(
    shapes: &[UserShape],
    shield_mm: f64,
    tally_out: &str,
) -> Vec<(String, String)> {
    let mut env: Vec<(String, String)> = vec![("G4_TALLY_OUT".into(), tally_out.into())];
    // Heuristic: the shield is the largest-extent shape (detectors are points).
    let shield = shapes.iter().max_by(|a, b| {
        extent(a)
            .partial_cmp(&extent(b))
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    match shield {
        Some(UserShape::Box { size, .. }) => {
            env.push(("GEOMETRY".into(), "box".into()));
            env.push(("SHIELD_HX_MM".into(), (size[0] * 0.5 * 10.0).to_string()));
            env.push(("SHIELD_HY_MM".into(), (size[1] * 0.5 * 10.0).to_string()));
            env.push(("SHIELD_HZ_MM".into(), (size[2] * 0.5 * 10.0).to_string()));
        }
        Some(UserShape::Cylinder { axis, radius, .. }) => {
            let h = (axis[0].powi(2) + axis[1].powi(2) + axis[2].powi(2)).sqrt();
            env.push(("GEOMETRY".into(), "cylinder".into()));
            env.push(("SHIELD_ROUT_MM".into(), (radius * 10.0).to_string()));
            env.push(("SHIELD_HALFH_MM".into(), (h * 0.5 * 10.0).to_string()));
        }
        Some(UserShape::Sphere { radius, .. }) => {
            env.push(("GEOMETRY".into(), "sphere".into()));
            env.push(("SHIELD_RADIUS_MM".into(), (radius * 10.0).to_string()));
        }
        // The Geant4 adjoint app only knows primitive shields; mesh parts fall
        // back to the default spherical shield (as does an empty scene).
        Some(UserShape::MeshPart { .. }) | None => {
            env.push(("GEOMETRY".into(), "sphere".into()));
            env.push(("SHIELD_RADIUS_MM".into(), shield_mm.to_string()));
        }
    }
    env
}

/// Geant4 adjoint **detector** env: a thin Si slab matching `areal_g_cm2` (the SRTC/
/// Shield2Dose convention, default 0.1 g/cm²). A thin detector scores dose ∝ dE/dx
/// (thin-detector / CPE) rather than a compact sphere's stopping over-count, which is
/// what makes the Geant4 absolute dose agree with Shield2Dose (verified ~5–9% across
/// depths). Box half-thickness hz = areal/ρ_Si /2; small lateral extent so it fits the
/// shallowest shield.
pub fn geant4_detector_env(areal_g_cm2: f64) -> Vec<(String, String)> {
    const SI_DENSITY_G_CM3: f64 = 2.33;
    let hz_mm = (areal_g_cm2 / SI_DENSITY_G_CM3) * 10.0 / 2.0; // cm→mm, half-thickness
    vec![
        ("DET_GEOMETRY".into(), "box".into()),
        ("DET_HX_MM".into(), "0.3".into()),
        ("DET_HY_MM".into(), "0.3".into()),
        ("DET_HZ_MM".into(), format!("{hz_mm:.6}")),
    ]
}

/// Write the Geant4 adjoint macro (`adjoint.mac`) into `dir` for `n_histories`
/// reverse events. `particle` selects the adjoint source species —
/// `electron` → adj e⁻, `photon`/`gamma` → adj γ, `proton` → adj proton (the app's
/// `G4AdjointProton` + `G4AdjointhIonisationModel`, enabled via `UseProtonIonisation`).
/// `shield_mm` sets the messenger `SetShieldingThickness` so the macro is
/// self-consistent with the `SHIELD_RADIUS_MM` env the sphere geometry reads
/// (`geant4_geometry_env`); for box/cylinder the env half-extents still override it.
/// Returns the macro filename.
///
/// When `spectrum` has ≥2 points it is written to `adjoint_spectrum.dat` and the
/// adjoint result is normalised to it (`SetFileSpectrumForAdjointSim`) — this is what
/// puts the Geant4 dose on the same absolute basis as SRTC for the same environment.
/// With no spectrum it falls back to a placeholder exponential. Proton adjoint covers
/// ionisation energy loss only (no hadronic/nuclear adjoint) — the dominant channel
/// for protons ranging out in Al/Si.
pub fn write_geant4_adjoint_macro(
    dir: &Path,
    n_histories: usize,
    particle: &str,
    shield_mm: f64,
    spectrum: &[SpectrumPoint],
) -> Result<String> {
    let is_proton = particle == "proton";
    // Adjoint source species token for the spectrum-normalisation commands.
    let p = match particle {
        "gamma" | "photon" => "gamma",
        "proton" => "proton",
        _ => "e-",
    };
    let use_pi = if is_proton { "true" } else { "false" };

    // Prefer the REAL environment spectrum (tabulated) over the placeholder
    // exponential. When ≥2 points are given, write it to a file the adjoint app reads
    // via SetFileSpectrumForAdjointSim and normalises to its integral fluence — this
    // is what makes the Geant4 dose match SRTC for the same environment.
    let mut source_line = String::new();
    let e_max;
    if spectrum.len() >= 2 {
        // Sort by energy and write "E_MeV  diff_flux".
        let mut pts: Vec<&SpectrumPoint> = spectrum.iter().filter(|q| q.energy_mev > 0.0).collect();
        pts.sort_by(|a, b| {
            a.energy_mev
                .partial_cmp(&b.energy_mev)
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        let mut s = String::from("# E_MeV  diff_flux (SRTC environment spectrum)\n");
        for q in &pts {
            let _ = writeln!(s, "{:.6e} {:.6e}", q.energy_mev, q.value.max(0.0));
        }
        std::fs::write(dir.join("adjoint_spectrum.dat"), s)?;
        // Omnidirectional integral fluence Φ = ∫ f(E) dE (trapezoid) — the absolute
        // normalisation passed to the app (per cm²).
        let mut omni = 0.0;
        for w in pts.windows(2) {
            omni += 0.5
                * (w[0].value.max(0.0) + w[1].value.max(0.0))
                * (w[1].energy_mev - w[0].energy_mev);
        }
        // Source energy ceiling = top of the spectrum (with a small margin), floored to
        // the species-appropriate minimum so protons still get enough range.
        let spec_max = pts.last().map(|q| q.energy_mev).unwrap_or(10.0) * 1.05;
        e_max = spec_max.max(if is_proton { 50.0 } else { 5.0 });
        let _ = write!(
            source_line,
            "/RMC01/analysis/SetFileSpectrumForAdjointSim {p} adjoint_spectrum.dat {omni:.6e}"
        );
    } else {
        // Fallback: placeholder exponential (E0 species-appropriate) when no spectrum
        // was supplied. Protons need a hard E0 or exp(-30/1)≈0 underflows the dose.
        e_max = if is_proton { 300.0 } else { 10.0 };
        let e0 = if is_proton { 100.0 } else { 1.0 };
        let _ = write!(
            source_line,
            "/RMC01/analysis/SetExponentialSpectrumForAdjointSim {p} 1. cm-2 {e0} 1e-3 {e_max} MeV"
        );
    }

    let mac = format!(
        "/RMC01/geometry/SetSensitiveVolumeHeight 1. mm\n\
         /RMC01/geometry/SetSensitiveVolumeRadius 1. mm\n\
         /RMC01/geometry/SetShieldingThickness {shield_mm} mm\n\
         /adjoint_physics/UseProtonIonisation {use_pi}\n\
         /adjoint_physics/UseBremsstrahlung true\n\
         /adjoint_physics/UseCompton true\n\
         /adjoint_physics/UseMS true\n\
         /adjoint_physics/UsePEEffect true\n\
         /adjoint_physics/SetEminForAdjointModels 1. keV\n\
         /adjoint_physics/SetEmaxForAdjointModels {e_max} MeV\n\
         /run/initialize\n\
         /run/setCut 1.000e-02 mm\n\
         /adjoint/DefineExtSourceOnExtSurfaceOfAVolume Shielding\n\
         /adjoint/SetExtSourceEmax {e_max} MeV\n\
         /adjoint/DefineAdjSourceOnExtSurfaceOfAVolume SensitiveVolume\n\
         /adjoint/SetAdjSourceEmin 1. keV\n\
         /adjoint/SetAdjSourceEmax {e_max} MeV\n\
         {source_line}\n\
         /RMC01/analysis/SetExpectedPrecisionOfResults 1.\n\
         /run/verbose 0\n\
         /tracking/verbose 0\n\
         /adjoint/start_run {n_histories}\n"
    );
    std::fs::write(dir.join("adjoint.mac"), mac)?;
    Ok("adjoint.mac".to_string())
}

fn extent(s: &UserShape) -> f64 {
    match s {
        UserShape::Box { size, .. } => size[0].max(size[1]).max(size[2]),
        UserShape::Cylinder { radius, axis, .. } => {
            radius.max((axis[0].powi(2) + axis[1].powi(2) + axis[2].powi(2)).sqrt())
        }
        UserShape::Sphere { radius, .. } => *radius,
        // Meshes never win the "dominant shield" heuristic for the Geant4
        // primitive-shield mapping; they are handled by SRTC engines only.
        UserShape::MeshPart { .. } => 0.0,
    }
}

/// Inputs for a pure-adjoint point-detector run: dose at a point detector from the
/// environment through a (spherical) shield, scored with a material dose response.
#[derive(Debug, Clone, Deserialize)]
pub struct PureAdjointSpec {
    /// Transport neutrons (off by default, `[weight] adjoint_neutrons`).
    #[serde(default)]
    pub neutrons: bool,
    /// "proton" | "electron"
    pub particle: String,
    #[serde(default)]
    pub spectrum: Vec<SpectrumPoint>,
    /// Void region the environment source lives in (e.g. surrounding space).
    /// Omitted → resolved automatically (outermost void, or a space region
    /// appended to the run deck when the geometry has none).
    #[serde(default)]
    pub source_region: Option<usize>,
    /// Dose-response material for the point detector (currently "silicon").
    #[serde(default = "default_response_material")]
    pub response_material: String,
    #[serde(default = "default_areal")]
    pub detector_areal_g_cm2: f64,
    // VESTIGIAL, all three: part of the request shape and acted on by nothing.
    // `shield_mm` has no serde default, so it is still *required* of a client and
    // cannot simply be deleted without a wire-compatibility decision. Resolve
    // together (see docs/OPEN_SOURCE_RELEASE_PLAN.md).
    /// Shield thickness [mm]. Nothing reads it: the adjoint transports the
    /// shield's scattering and takes no exit correction.
    #[allow(dead_code)]
    pub shield_mm: f64,
    /// Inner (detector cavity) region id.
    #[serde(default)]
    #[allow(dead_code)]
    pub inner_region: usize,
    /// Shield region id.
    #[serde(default = "default_shield_region")]
    #[allow(dead_code)]
    pub shield_region: usize,
    #[serde(default = "default_pa_histories")]
    pub n_histories: usize,
    /// Birth the adjoint at this point-detector id (batch: one run per detector).
    #[serde(default)]
    pub point_detector_id: Option<usize>,
    /// Birth per particle type + energy bin (full Si response, coupled XS) so the score
    /// bins into per-species dose. Off = validated single-species block.
    #[serde(default)]
    pub full_species: bool,
    /// Displacement-damage (NIEL) curves [MeV·cm²/g]. A curve with ≥ 2 points
    /// turns on the `[displacement_damage]` fold for that species: the cell is
    /// the response material at the detector's areal thickness, and the tally
    /// carries its displacement-damage dose from the same adjoint histories.
    #[serde(default)]
    pub niel_proton: Vec<SpectrumPoint>,
    #[serde(default)]
    pub niel_electron: Vec<SpectrumPoint>,
}

fn default_response_material() -> String {
    "silicon".to_string()
}
/// Silicon at the shared detector thickness — the response material every
/// caller that omits one gets. Not a flat 0.1: see [`DETECTOR_THICKNESS_CM`].
fn default_areal() -> f64 {
    detector_areal_g_cm2(SILICON_DENSITY_G_CM3)
}
fn default_shield_region() -> usize {
    1
}
fn default_pa_histories() -> usize {
    4000
}

/// Write `geometry.mcnp` + `source.csv` + `config.toml` for a pure-adjoint point run.
pub fn build_pure_adjoint_config(
    dir: &Path,
    base_text: Option<&str>,
    shapes: &[UserShape],
    detectors: &[PointDetector],
    data_dir: &str,
    spec: &PureAdjointSpec,
    omit_deck_points: bool,
) -> Result<()> {
    let deck = AdjointDeck::new(base_text, shapes, detectors, omit_deck_points)?;
    write_pure_adjoint_run(dir, &deck, data_dir, spec)
}

/// The run deck of a pure-adjoint point run, worked out once for however many
/// (detector, environment) runs use it.
pub struct AdjointDeck {
    text: String,
    /// Space region appended to a deck that had none.
    auto_space: Option<usize>,
    /// `region_importances` of the config, joined.
    importances: String,
}

impl AdjointDeck {
    pub fn new(
        base_text: Option<&str>,
        shapes: &[UserShape],
        detectors: &[PointDetector],
        omit_deck_points: bool,
    ) -> Result<Self> {
        let deck = emit_deck_with_detectors(base_text, shapes, detectors, omit_deck_points)?;
        let (text, auto_space) = crate::deck::ensure_space_region(&deck)?;
        let geometry = geometry::parse_geometry(&text)
            .map_err(|e| anyhow::anyhow!("parse adjoint run deck: {e}"))?;
        let importances: Vec<String> = geometry
            .regions
            .iter()
            .map(|r| {
                if r.is_world {
                    "0.0".to_string()
                } else {
                    format!("{:.1}", r.importance.max(1.0))
                }
            })
            .collect();
        Ok(Self {
            text,
            auto_space,
            importances: importances.join(", "),
        })
    }
}

/// One run of an [`AdjointDeck`]: `geometry.mcnp`, `source.csv` and `config.toml`.
pub fn write_pure_adjoint_run(
    dir: &Path,
    deck: &AdjointDeck,
    data_dir: &str,
    spec: &PureAdjointSpec,
) -> Result<()> {
    ensure_3d_species(&spec.particle)?;
    std::fs::write(dir.join("geometry.mcnp"), &deck.text)?;
    write_irene_fluence(dir, &spec.spectrum)?;

    // The environment must have a region to enter from. Users shouldn't need to
    // define it: use the deck's outermost void, or append an auto-sized space
    // sphere (plus imp=0 world) to the RUN deck when the geometry has none.
    let source_region = spec.source_region.or(deck.auto_space).ok_or_else(|| {
        anyhow::anyhow!(
            "no source region: the deck has a world but no void region for the \
             environment to enter from — add a void cell between the assembly and \
             the world, or pick a source region explicitly"
        )
    })?;

    let toml = format!(
        r#"# pure-adjoint point-detector run assembled by the SRTC web viewer
mode = "adjoint"
workflow = "pure_adjoint"
# n_histories is per detector-response energy bin (per adjoint source group).
n_histories = {n}
source_sampling = "fixed_per_bin"

output_path = "results.h5"
geometry_path = "geometry.mcnp"
xs_path = "{data}"
source_path = "{data}"

[forward_source]
region_id = {src}
particle = "{particle}"
fluence_file = "source.csv"
transport_geometry = "spherical_4pi"

[weight]
detector_response_material = "{resp}"
detector_areal_g_cm2 = {areal}
region_importances = [{imps}]
adjoint_full_species = {full}
{neutrons}{det_id}weight_diagnostics = false
{damage}"#,
        damage = displacement_damage_section(dir, spec)?,
        neutrons = neutrons_line(spec.neutrons),
        n = spec.n_histories,
        data = data_dir,
        src = source_region,
        particle = spec.particle,
        resp = spec.response_material,
        areal = fmt_f(spec.detector_areal_g_cm2),
        imps = deck.importances,
        full = spec.full_species,
        det_id = spec
            .point_detector_id
            .map(|id| format!("adjoint_point_detector_id = {id}\n"))
            .unwrap_or_default(),
    );
    std::fs::write(dir.join("config.toml"), &toml)?;

    Ok(())
}

/// The `[weight]` line that turns neutrons on in an adjoint run. Nothing when
/// off: that is the engine's default, and a neutron source still turns them on.
fn neutrons_line(on: bool) -> &'static str {
    if on {
        "adjoint_neutrons = true\n"
    } else {
        ""
    }
}

/// The `[displacement_damage]` section of a pure-adjoint config, with the NIEL
/// curves written beside it. Empty when the request carries no curve.
fn displacement_damage_section(dir: &Path, spec: &PureAdjointSpec) -> Result<String> {
    let mut lines = Vec::new();
    let mut particles = Vec::new();
    for (name, curve) in [
        ("proton", &spec.niel_proton),
        ("electron", &spec.niel_electron),
    ] {
        let points: Vec<&SpectrumPoint> = curve
            .iter()
            .filter(|p| p.energy_mev > 0.0 && p.value > 0.0)
            .collect();
        if points.len() < 2 {
            continue;
        }
        let mut text = String::from("energy_MeV,niel_MeV_cm2_per_g\n");
        for p in points {
            text.push_str(&format!("{:e},{:e}\n", p.energy_mev, p.value));
        }
        let file = format!("niel_{name}.csv");
        std::fs::write(dir.join(&file), text)?;
        lines.push(format!("niel_{name}_csv = \"{file}\""));
        particles.push(format!("\"{name}\""));
    }
    if particles.is_empty() {
        return Ok(String::new());
    }
    Ok(format!(
        "\n[displacement_damage]\nmaterials = [\"{}\"]\nparticles = [{}]\n{}\n",
        spec.response_material,
        particles.join(", "),
        lines.join("\n")
    ))
}

fn fmt_f(v: f64) -> String {
    let s = format!("{v}");
    if s.contains('.') || s.contains('e') {
        s
    } else {
        format!("{s}.0")
    }
}

/// Write `geometry.mcnp` + `source.csv` (IRENE fluence) + `config.toml` (pure_forward).
/// A Forward 3D run: a beam or region source, volumetric F4/F6 detectors bound
/// to shapes, and an optional Cartesian mesh tally written as VTK.
///
/// Deliberately separate from [`ForwardTracksSpec`], which exists to produce
/// particle tracks for the viewer's 3D display from an environment spectrum.
#[derive(Debug, Clone, Deserialize)]
pub struct Forward3dSpec {
    /// "point" | "pencil" | "surface" | "region"
    #[serde(default = "default_source_kind")]
    pub source_kind: String,
    /// "proton" | "electron" | "photon" | "neutron"
    pub particle: String,
    /// Monoenergetic birth energy [MeV] for the beam kinds.
    #[serde(default)]
    pub energy_mev: Option<f64>,
    #[serde(default)]
    pub position: Option<[f64; 3]>,
    #[serde(default)]
    pub direction: Option<[f64; 3]>,
    #[serde(default)]
    pub surface_id: Option<usize>,
    #[serde(default)]
    pub radius_cm: Option<f64>,
    #[serde(default)]
    pub hemisphere: Option<String>,
    /// Environment spectrum for `source_kind = "region"`.
    #[serde(default)]
    pub spectrum: Vec<SpectrumPoint>,
    #[serde(default)]
    pub region_id: Option<usize>,
    #[serde(default)]
    pub spatial_sigma_cm: Option<f64>,
    #[serde(default)]
    pub energy_sigma_mev: Option<f64>,
    #[serde(default)]
    pub angular_sigma_deg: Option<f64>,
    #[serde(default = "default_forward3d_histories")]
    pub n_histories: usize,
    #[serde(default)]
    pub seed: Option<u64>,
    /// Scoring cells, each bound to a region in the model.
    #[serde(default)]
    pub volume_detectors: Vec<crate::scene::VolumeDetector>,
    /// Optional mesh tally; omitted → no VTK output.
    #[serde(default)]
    pub mesh: Option<MeshSpec>,
}

/// `[[mesh_tally]]` as the GUI sends it.
#[derive(Debug, Clone, Deserialize)]
pub struct MeshSpec {
    #[serde(default = "default_mesh_name")]
    pub name: String,
    pub origin: [f64; 3],
    pub size: [f64; 3],
    pub bins: [usize; 3],
    /// Subset of ["flux", "dose"].
    #[serde(default)]
    pub score: Vec<String>,
    /// Species filter; empty means all.
    #[serde(default)]
    pub particles: Vec<String>,
}

fn default_source_kind() -> String {
    "point".to_string()
}

fn default_mesh_name() -> String {
    "mesh".to_string()
}

fn default_forward3d_histories() -> usize {
    20_000
}

/// Assemble a Forward 3D run into `dir`.
///
/// Writes `geometry.mcnp` (base deck + GUI shapes + detectors) and
/// **`forward3d.toml`** — deliberately not `config.toml`, so `results::classify`
/// can tell a forward run from an adjoint one by filename alone (it stats the
/// directory and never opens a file).
pub fn build_forward_3d_config(
    dir: &Path,
    base_text: Option<&str>,
    shapes: &[UserShape],
    detectors: &[PointDetector],
    data_dir: &str,
    spec: &Forward3dSpec,
    omit_deck_points: bool,
) -> Result<String> {
    ensure_3d_species(&spec.particle)?;
    let geom = crate::deck::emit_deck_with_all_detectors(
        base_text,
        shapes,
        detectors,
        &spec.volume_detectors,
        omit_deck_points,
    )?;
    std::fs::write(dir.join("geometry.mcnp"), &geom)?;

    if spec.volume_detectors.is_empty() {
        anyhow::bail!(
            "a Forward 3D run needs at least one volumetric detector — pick a shape \
             to score in (F4 flux / F6 dose are cell tallies)"
        );
    }

    let kind = spec.source_kind.trim().to_ascii_lowercase();
    let mut source = String::from("[forward_source]\n");
    source.push_str(&format!("kind = \"{kind}\"\n"));
    source.push_str(&format!("particle = \"{}\"\n", spec.particle));

    match kind.as_str() {
        "region" => {
            write_irene_fluence(dir, &spec.spectrum)?;
            let geom_path = dir.join("geometry.mcnp");
            let deck_text = std::fs::read_to_string(&geom_path)?;
            let (deck_text, auto_space) = crate::deck::ensure_space_region(&deck_text)?;
            std::fs::write(&geom_path, &deck_text)?;
            let region_id = spec.region_id.or(auto_space).ok_or_else(|| {
                anyhow::anyhow!(
                    "no source region: the deck has a world but no void region for the \
                     environment to enter from — add a void cell or pick a source region"
                )
            })?;
            source.push_str(&format!("region_id = {region_id}\n"));
            source.push_str("fluence_file = \"source.csv\"\n");
        }
        "point" | "pencil" | "surface" => {
            let e = spec
                .energy_mev
                .ok_or_else(|| anyhow::anyhow!("source kind \"{kind}\" needs an energy (MeV)"))?;
            source.push_str(&format!("energy_mev = {e}\n"));
            if matches!(kind.as_str(), "point" | "pencil") {
                let p = spec.position.unwrap_or([0.0, 0.0, 0.0]);
                // A beam starts wherever the user put it — routinely outside the
                // parts, and by default 20 cm back on -z. A GUI-authored deck has
                // no world at all and an auto-sized one is only as big as the
                // geometry, so without this the primary is born in unclaimed space
                // and killed at birth: no tracks, zero dose, no error. Make sure a
                // void region exists AND that it reaches the source point.
                let geom_path = dir.join("geometry.mcnp");
                let deck_text = std::fs::read_to_string(&geom_path)?;
                let (deck_text, _) = crate::deck::ensure_space_region_enclosing(&deck_text, &[p])?;
                std::fs::write(&geom_path, &deck_text)?;
                source.push_str(&format!("position = [{}, {}, {}]\n", p[0], p[1], p[2]));
            }
            if kind == "pencil" {
                let d = spec
                    .direction
                    .ok_or_else(|| anyhow::anyhow!("a pencil beam needs a direction vector"))?;
                source.push_str(&format!("direction = [{}, {}, {}]\n", d[0], d[1], d[2]));
            }
            if kind == "surface" {
                let sid = spec
                    .surface_id
                    .ok_or_else(|| anyhow::anyhow!("a surface source needs a surface id"))?;
                source.push_str(&format!("surface_id = {sid}\n"));
                if let Some(r) = spec.radius_cm {
                    source.push_str(&format!("radius_cm = {r}\n"));
                }
                if let Some(h) = &spec.hemisphere {
                    source.push_str(&format!("hemisphere = \"{h}\"\n"));
                }
            }
        }
        other => {
            anyhow::bail!("unknown source kind '{other}' (use point, pencil, surface or region)")
        }
    }

    let sigmas = [
        ("spatial_sigma_cm", spec.spatial_sigma_cm),
        ("energy_sigma_mev", spec.energy_sigma_mev),
        ("angular_sigma_deg", spec.angular_sigma_deg),
    ];
    if sigmas.iter().any(|(_, v)| v.is_some_and(|s| s > 0.0)) {
        source.push_str("\n[forward_source.spread]\n");
        for (name, v) in sigmas {
            if let Some(s) = v.filter(|s| *s > 0.0) {
                source.push_str(&format!("{name} = {s}\n"));
            }
        }
    }

    let mut mesh_toml = String::new();
    if let Some(m) = &spec.mesh {
        let scores: Vec<String> = if m.score.is_empty() {
            vec!["flux".into()]
        } else {
            m.score.clone()
        };
        mesh_toml.push_str("\n[[mesh_tally]]\n");
        mesh_toml.push_str(&format!("name = \"{}\"\n", m.name));
        mesh_toml.push_str(&format!(
            "origin = [{}, {}, {}]\n",
            m.origin[0], m.origin[1], m.origin[2]
        ));
        mesh_toml.push_str(&format!(
            "size = [{}, {}, {}]\n",
            m.size[0], m.size[1], m.size[2]
        ));
        mesh_toml.push_str(&format!(
            "bins = [{}, {}, {}]\n",
            m.bins[0], m.bins[1], m.bins[2]
        ));
        mesh_toml.push_str(&format!(
            "score = [{}]\n",
            scores
                .iter()
                .map(|s| format!("\"{s}\""))
                .collect::<Vec<_>>()
                .join(", ")
        ));
        if !m.particles.is_empty() {
            mesh_toml.push_str(&format!(
                "particles = [{}]\n",
                m.particles
                    .iter()
                    .map(|s| format!("\"{s}\""))
                    .collect::<Vec<_>>()
                    .join(", ")
            ));
        }
    }

    let seed_line = match spec.seed {
        Some(s) => format!("seed = {s}\n"),
        None => String::new(),
    };

    let toml = format!(
        r#"# Forward 3D run assembled by the SRTC web viewer.
# Flux and dose are per source particle: 1/cm^2/source and MeV/g/source.
mode = "forward"
workflow = "pure_forward"
n_histories = {n}
{seed_line}
output_path = "results.h5"
geometry_path = "geometry.mcnp"
xs_path = "{data}"
source_path = "{data}"

{source}{mesh_toml}
[weight]
weight_diagnostics = false
"#,
        n = spec.n_histories,
        data = data_dir,
    );
    std::fs::write(dir.join("forward3d.toml"), &toml)?;
    Ok(toml)
}

pub fn build_forward_config(
    dir: &Path,
    base_text: Option<&str>,
    shapes: &[UserShape],
    data_dir: &str,
    spec: &ForwardTracksSpec,
    omit_deck_points: bool,
) -> Result<String> {
    ensure_3d_species(&spec.particle)?;
    write_geometry(dir, base_text, shapes, &spec.detectors, omit_deck_points)?;
    write_irene_fluence(dir, &spec.spectrum)?;

    // Same auto space-region resolution as the pure-adjoint run.
    let geom_path = dir.join("geometry.mcnp");
    let deck_text = std::fs::read_to_string(&geom_path)?;
    let (deck_text, auto_space) = crate::deck::ensure_space_region(&deck_text)?;
    std::fs::write(&geom_path, &deck_text)?;
    let region_id = spec.region_id.or(auto_space).ok_or_else(|| {
        anyhow::anyhow!(
            "no source region: the deck has a world but no void region for the \
             environment to enter from — add a void cell or pick a source region"
        )
    })?;

    let toml = format!(
        r#"# forward particle-track run assembled by the SRTC web viewer
mode = "forward"
workflow = "pure_forward"
n_histories = {n}

output_path = "results.h5"
geometry_path = "geometry.mcnp"
xs_path = "{data}"
source_path = "{data}"

[forward_source]
region_id = {region}
particle = "{particle}"
fluence_file = "source.csv"

[weight]
{neutrons}weight_diagnostics = false
{charging}"#,
        neutrons = if spec.neutrons == Some(false) {
            "forward_neutrons = false\n"
        } else {
            ""
        },
        n = spec.n_histories,
        data = data_dir,
        region = region_id,
        particle = spec.particle,
        // Omitted entirely when off, so a deck read back by a human says nothing
        // about an analysis that was not run. `{:?}` rather than `{}` so a
        // whole-number cut writes `1.0`, not `1` — TOML happily coerces the integer
        // today, but the config field is an f64 and the emitted file should say so.
        charging = match spec.charging_emin_mev {
            Some(emin) => format!(
                "\n[charging]\nenabled = true\nemin_mev = {:?}\naveraging_days = {:?}\n",
                emin.max(0.0),
                // A non-positive window would make srtc drop the block entirely;
                // fall back to the per-day convention rather than emitting a value
                // that silently produces no answer.
                spec.charging_averaging_days
                    .filter(|d| *d > 0.0)
                    .unwrap_or(1.0),
            ),
            None => String::new(),
        },
    );
    std::fs::write(dir.join("config.toml"), &toml)?;
    Ok(toml)
}

fn write_geometry(
    dir: &Path,
    base_text: Option<&str>,
    shapes: &[UserShape],
    detectors: &[PointDetector],
    omit_deck_points: bool,
) -> Result<()> {
    let geom = emit_deck_with_detectors(base_text, shapes, detectors, omit_deck_points)?;
    std::fs::write(dir.join("geometry.mcnp"), geom)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn source_spectra_are_checked_not_replaced() {
        let pts = |v: &[(f64, f64)]| -> Vec<SpectrumPoint> {
            v.iter()
                .map(|&(energy_mev, value)| SpectrumPoint { energy_mev, value })
                .collect()
        };
        let err = |v: &[(f64, f64)]| {
            check_source_spectrum(&pts(v), "proton")
                .unwrap_err()
                .to_string()
        };
        assert!(check_source_spectrum(&pts(&[(1.0, 1e6), (10.0, 1e5)]), "proton").is_ok());
        assert!(
            check_source_spectrum(&pts(&[(1.0, 0.0), (10.0, 1e5), (100.0, 1.0)]), "proton").is_ok()
        );
        assert!(err(&[]).contains("needs at least 2 points, got 0"));
        assert!(err(&[(1.0, 1.0)]).contains("got 1"));
        assert!(err(&[(-1.0, 5.0), (10.0, 3.0)]).contains("non-positive energy at row 1"));
        assert!(err(&[(1.0, 5.0), (10.0, -3.0)]).contains("negative value at row 2"));
        assert!(err(&[(10.0, 5.0), (1.0, 3.0)]).contains("sorted by increasing energy"));
        assert!(err(&[(1.0, 5.0), (1.0, 3.0)]).contains("no repeats"));
        assert!(err(&[(1.0, 0.0), (10.0, 3.0)]).contains("positive value"));
        assert!(err(&[(1.0, f64::NAN), (10.0, 3.0)]).contains("non-numeric"));

        // The writer no longer invents a flat 1 / 10 / 100 MeV spectrum.
        let dir = tempfile::tempdir().unwrap();
        assert!(write_irene_fluence(dir.path(), &[]).is_err());
        assert!(!dir.path().join("source.csv").exists());
    }

    const DECK: &str = "1 SO 5\n2 SO 10\n10 1 -1.0 -1 imp=1.0\n20 0 1 -2 imp=1.0\n30 0 2 imp=0.0\n";

    /// The `[displacement_damage]` section appears only when a NIEL curve is
    /// sent, names the response material as the cell, lists exactly the
    /// species that have a curve, and points at curve files that exist. `srtc`
    /// rejects an unknown key there (`deny_unknown_fields`), so the keys are
    /// checked against the ones `DisplacementDamageConfig` declares.
    #[test]
    fn displacement_damage_section_is_opt_in_and_well_formed() {
        let dir = tempfile::tempdir().unwrap();
        let curve = vec![
            SpectrumPoint {
                energy_mev: 0.1,
                value: 0.3,
            },
            SpectrumPoint {
                energy_mev: 100.0,
                value: 0.002,
            },
        ];
        let mut spec: PureAdjointSpec = serde_json::from_value(serde_json::json!({
            "particle": "proton",
            "spectrum": [
                {"energy_mev": 1.0, "value": 1.0e6},
                {"energy_mev": 100.0, "value": 1.0e3}
            ],
            "response_material": "gallium_arsenide",
            "shield_mm": 1.0
        }))
        .unwrap();
        let build = |spec: &PureAdjointSpec| {
            build_pure_adjoint_config(dir.path(), Some(DECK), &[], &[], "data", spec, false)
                .unwrap();
            std::fs::read_to_string(dir.path().join("config.toml")).unwrap()
        };
        let off = build(&spec);
        assert!(!off.contains("[displacement_damage]"));
        // The adjoint transports the shield's scattering. Sending it a shield
        // thickness turned on a correction for the same loss a second time.
        assert!(!off.contains("shield_mm"), "{off}");

        spec.niel_proton = curve;
        let on = build(&spec);
        let parsed: toml::Table = on.parse().expect("config parses");
        let table = parsed["displacement_damage"]
            .as_table()
            .expect("[displacement_damage] table");
        for key in table.keys() {
            assert!(
                [
                    "materials",
                    "detector_areal_g_cm2",
                    "niel_proton_csv",
                    "niel_electron_csv",
                    "particles"
                ]
                .contains(&key.as_str()),
                "unknown key {key}"
            );
        }
        assert_eq!(
            table["materials"].as_array().unwrap()[0].as_str(),
            Some("gallium_arsenide")
        );
        // Only the proton curve was sent: electrons are not folded.
        let particles: Vec<&str> = table["particles"]
            .as_array()
            .unwrap()
            .iter()
            .filter_map(|v| v.as_str())
            .collect();
        assert_eq!(particles, ["proton"]);
        assert!(!table.contains_key("niel_electron_csv"));
        let csv = dir.path().join(table["niel_proton_csv"].as_str().unwrap());
        let text = std::fs::read_to_string(csv).unwrap();
        assert_eq!(text.lines().count(), 3, "{text}");
        // Still its own table, after [weight].
        assert!(on.contains("weight_diagnostics = false\n\n[displacement_damage]"));
    }

    /// The `[charging]` section is emitted only when asked for, and the config it
    /// lands in still parses. `srtc` rejects an unknown key in that table
    /// (`deny_unknown_fields`), so a typo here is a run that fails at launch — and
    /// this crate cannot catch it by construction, since it deliberately does not
    /// depend on srtc-rs.
    #[test]
    fn charging_section_is_opt_in_and_well_formed() {
        let dir = std::env::temp_dir().join(format!("srtc_chg_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let spectrum = vec![
            SpectrumPoint {
                energy_mev: 0.1,
                value: 1.0e6,
            },
            SpectrumPoint {
                energy_mev: 5.0,
                value: 1.0e3,
            },
        ];
        let base = ForwardTracksSpec {
            neutrons: None,
            particle: "electron".into(),
            spectrum,
            region_id: None,
            n_histories: 1000,
            detectors: vec![],
            charging_emin_mev: None,
            charging_averaging_days: None,
        };

        let off = build_forward_config(&dir, Some(DECK), &[], "/data", &base, false).unwrap();
        assert!(
            !off.contains("[charging]"),
            "charging must not appear unless requested"
        );
        off.parse::<toml::Table>()
            .expect("config without charging must parse");

        let on_spec = ForwardTracksSpec {
            charging_emin_mev: Some(0.25),
            ..base
        };
        let on = build_forward_config(&dir, Some(DECK), &[], "/data", &on_spec, false).unwrap();
        let parsed: toml::Table = on.parse().expect("config with charging must parse");
        let table = parsed["charging"].as_table().expect("[charging] table");
        assert_eq!(table["enabled"].as_bool(), Some(true));
        assert_eq!(table["emin_mev"].as_float(), Some(0.25));

        // Unset window ⇒ the per-day flux convention, never a value srtc would reject.
        assert_eq!(table["averaging_days"].as_float(), Some(1.0));

        // A whole-number cut must still be written as a float, not `emin_mev = 1`.
        let whole = ForwardTracksSpec {
            charging_emin_mev: Some(1.0),
            charging_averaging_days: Some(1825.0),
            ..on_spec
        };
        let on1 = build_forward_config(&dir, Some(DECK), &[], "/data", &whole, false).unwrap();
        assert!(
            on1.contains("emin_mev = 1.0"),
            "whole-number cut lost its decimal:\n{on1}"
        );
        let parsed1: toml::Table = on1.parse().unwrap();
        assert_eq!(parsed1["charging"]["emin_mev"].as_float(), Some(1.0));
        assert_eq!(
            parsed1["charging"]["averaging_days"].as_float(),
            Some(1825.0)
        );

        // A window srtc would refuse must never reach it.
        for bad in [0.0, -5.0] {
            let s = ForwardTracksSpec {
                charging_emin_mev: Some(0.1),
                charging_averaging_days: Some(bad),
                ..whole.clone()
            };
            let cfg = build_forward_config(&dir, Some(DECK), &[], "/data", &s, false).unwrap();
            let parsed: toml::Table = cfg.parse().unwrap();
            assert_eq!(
                parsed["charging"]["averaging_days"].as_float(),
                Some(1.0),
                "a non-positive window must fall back, not pass through"
            );
        }
        // The section must be its own table, not swallowed into [weight] above it.
        assert!(
            on.contains("weight_diagnostics = false\n\n[charging]"),
            "charging table ran into the preceding one:\n{on}"
        );
        std::fs::remove_dir_all(&dir).ok();
    }

    /// A beam is born wherever the user puts it — a GUI-authored deck has no
    /// world at all, so without an enclosing void the primary lands in unclaimed
    /// space and `track.rs` kills it at birth: no tracks, zero dose, no error.
    #[test]
    fn forward_3d_beam_origin_lands_inside_a_region() {
        use geometry::parse_geometry;
        let dir = std::env::temp_dir().join(format!("srtc_f3d_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        // What the viewer emits for one 4 cm GUI box: a single cell, no world.
        let gui_deck = "1 RPP -2 2 -2 2 -2 2\n1 182 -2.7 -1 imp=1.0 $ block\n";
        let spec = Forward3dSpec {
            source_kind: "pencil".into(),
            particle: "proton".into(),
            energy_mev: Some(100.0),
            position: Some([0.0, 0.0, -20.0]),
            direction: Some([0.0, 0.0, 1.0]),
            surface_id: None,
            radius_cm: None,
            hemisphere: None,
            spectrum: vec![],
            region_id: None,
            spatial_sigma_cm: None,
            energy_sigma_mev: None,
            angular_sigma_deg: None,
            n_histories: 10,
            seed: Some(1),
            volume_detectors: vec![crate::scene::VolumeDetector {
                region_id: 0,
                name: Some("block".into()),
            }],
            mesh: None,
        };
        build_forward_3d_config(&dir, Some(gui_deck), &[], &[], "/data", &spec, false).unwrap();
        let deck = std::fs::read_to_string(dir.join("geometry.mcnp")).unwrap();
        let g = parse_geometry(&deck).unwrap();
        let origin = glam::DVec3::new(0.0, 0.0, -20.0);
        let claimed = g
            .regions
            .iter()
            .enumerate()
            .find(|(_, r)| !r.is_world && r.tree.contains(origin, &g.surfaces));
        assert!(
            claimed.is_some(),
            "beam origin 20 cm out on -z is claimed by no transportable region:\n{deck}"
        );
    }

    /// ONE selection produces BOTH cards: the coupling surface is the scoring
    /// region's own boundary, resolved server-side, so there is no pair for a
    /// caller to get wrong. (Region 0 is the sphere; its bounding surface is
    /// surface 1 — index 0 being the parser's placeholder.)
    #[test]
    fn surface_coupled_deck_carries_both_detector_cards() {
        let dir = std::env::temp_dir().join(format!("srtc_sc_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let shapes = vec![crate::shapes::UserShape::Sphere {
            center: [0.0, 0.0, 0.0],
            radius: 3.0,
            thickness: 0.0,
            material_id: 13,
            density: 2.7,
            name: Some("shell".into()),
            overlap_priority: 0,
            void: false,
        }];
        let spec = AdjointSpec {
            neutrons: false,
            n_histories: 500,
            surface_detector_id: 0,
            volume_detector_id: 0,
            forward_per_adjoint: 2,
            // Surface 1 is the sphere's own outer surface (index 0 is the
            // parser's placeholder), i.e. what the scene reports as the part's
            // `bounding_surface_id`.
            scoring_region_id: Some(0),
            record_tracks: false,
            environments: vec![AdjointEnvironment {
                particle: "proton".into(),
                spectrum: vec![
                    SpectrumPoint {
                        energy_mev: 1.0,
                        value: 1.0,
                    },
                    SpectrumPoint {
                        energy_mev: 100.0,
                        value: 0.1,
                    },
                ],
            }],
            source_region: None,
        };
        let toml = build_adjoint_config(&dir, None, &shapes, &[], "/data", &spec, false).unwrap();
        let deck = std::fs::read_to_string(dir.join("geometry.mcnp")).unwrap();
        assert!(
            deck.contains("TYPE SURFACE surf_id=1"),
            "no coupling-surface card emitted:\n{deck}"
        );
        assert!(
            deck.contains("TYPE VOLUME region_id=0"),
            "no scoring-volume card emitted:\n{deck}"
        );
        // Both cards name the SAME part — the surface bounds the volume.
        assert!(
            deck.contains("TYPE SURFACE surf_id=1") && deck.contains("TYPE VOLUME region_id=0"),
            "the surface and the volume are not the same part:\n{deck}"
        );
        assert!(
            toml.contains("workflow = \"surface_coupled\""),
            "a coupling surface was given but the run is not the coupled workflow:\n{toml}"
        );

        // The ids in the config must be the ones the deck actually assigned —
        // they are read back from the emitted deck rather than predicted, so a
        // change in emission order cannot silently point them at nothing.
        let g = geometry::parse_geometry(&deck).unwrap();
        let sid = g
            .detectors
            .iter()
            .find(|d| matches!(d.kind, geometry::DetectorKind::Surface { .. }))
            .expect("surface detector missing from the parsed deck")
            .id;
        let vid = g
            .detectors
            .iter()
            .find(|d| matches!(d.kind, geometry::DetectorKind::Volume { .. }))
            .expect("volume detector missing from the parsed deck")
            .id;
        assert!(
            toml.contains(&format!("surface_detector_id = {sid}")),
            "{toml}"
        );
        assert!(
            toml.contains(&format!("volume_detector_id = {vid}")),
            "{toml}"
        );
    }

    /// Several environments share ONE run: their coupled blocks are disjoint, so
    /// a proton and an electron environment merge into one source vector rather
    /// than needing a run per species summed afterwards.
    #[test]
    fn several_environments_share_one_coupled_run() {
        let dir = std::env::temp_dir().join(format!("srtc_sc_multi_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let shapes = vec![crate::shapes::UserShape::Sphere {
            center: [0.0, 0.0, 0.0],
            radius: 3.0,
            thickness: 0.5,
            material_id: 13,
            density: 2.7,
            name: Some("shell".into()),
            overlap_priority: 0,
            void: false,
        }];
        let env = |p: &str, scale: f64| AdjointEnvironment {
            particle: p.into(),
            spectrum: vec![
                SpectrumPoint {
                    energy_mev: 1.0,
                    value: scale,
                },
                SpectrumPoint {
                    energy_mev: 100.0,
                    value: scale * 0.1,
                },
            ],
        };
        let spec = AdjointSpec {
            neutrons: false,
            n_histories: 500,
            surface_detector_id: 0,
            volume_detector_id: 0,
            forward_per_adjoint: 2,
            scoring_region_id: Some(0),
            record_tracks: false,
            environments: vec![env("proton", 1.0), env("electron", 2.0)],
            source_region: None,
        };
        let toml = build_adjoint_config(&dir, None, &shapes, &[], "/data", &spec, false).unwrap();
        assert!(toml.contains("particle = \"proton\""), "{toml}");
        assert!(
            toml.contains("[[forward_source.extra]]") && toml.contains("particle = \"electron\""),
            "the second environment did not reach the config:\n{toml}"
        );
        // One fluence file per species, distinctly named.
        assert!(dir.join("source.csv").is_file(), "no primary fluence file");
        assert!(
            dir.join("source_electron.csv").is_file(),
            "no fluence file for the second species"
        );
        let a = std::fs::read_to_string(dir.join("source.csv")).unwrap();
        let b = std::fs::read_to_string(dir.join("source_electron.csv")).unwrap();
        assert_ne!(a, b, "both species were written the same fluence");
    }

    /// Helium environments go through as their own species: `srtc mc3d` routes
    /// `alpha` / `he3` into the multigroup helium blocks (schema 2), and refuses
    /// them — rather than transporting them as protons — against an older
    /// library. The viewer must pass the species name through untouched.
    #[test]
    fn helium_environments_reach_the_config_as_helium() {
        let dir = std::env::temp_dir().join(format!("srtc_sc_helium_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let shapes = vec![crate::shapes::UserShape::Sphere {
            center: [0.0, 0.0, 0.0],
            radius: 3.0,
            thickness: 0.5,
            material_id: 13,
            density: 2.7,
            name: Some("shell".into()),
            overlap_priority: 0,
            void: false,
        }];
        let env = |p: &str| AdjointEnvironment {
            particle: p.into(),
            spectrum: vec![
                SpectrumPoint {
                    energy_mev: 40.0,
                    value: 1.0,
                },
                SpectrumPoint {
                    energy_mev: 4000.0,
                    value: 1.0e-3,
                },
            ],
        };
        let spec = AdjointSpec {
            neutrons: false,
            n_histories: 500,
            surface_detector_id: 0,
            volume_detector_id: 0,
            forward_per_adjoint: 2,
            scoring_region_id: Some(0),
            record_tracks: false,
            environments: vec![env("proton"), env("alpha"), env("he3")],
            source_region: None,
        };
        let toml = build_adjoint_config(&dir, None, &shapes, &[], "/data", &spec, false).unwrap();
        assert!(toml.contains("particle = \"alpha\""), "{toml}");
        assert!(toml.contains("particle = \"he3\""), "{toml}");
        assert!(dir.join("source_alpha.csv").is_file());
        assert!(dir.join("source_he3.csv").is_file());
    }

    /// Deuteron and triton environments pass through as their own species
    /// (multigroup schema 3 blocks); a z > 2 environment is refused before a
    /// job is written, pointing at the 1D heavy-ion path — never sent on to be
    /// transported as protons.
    #[test]
    fn deuteron_triton_pass_and_heavy_ions_are_refused() {
        for ok in [
            "deuteron", "triton", "d", "t", "alpha", "he3", "proton", "ion:1:2", "ion:2:4",
        ] {
            ensure_3d_species(ok).unwrap_or_else(|e| panic!("{ok}: {e}"));
        }
        for bad in ["ion:26:56", "ion:2:6", "ion", "carbon", "fe56"] {
            let err = ensure_3d_species(bad).unwrap_err().to_string();
            assert!(err.contains("heavy-ion"), "{bad}: {err}");
        }
        let dir = std::env::temp_dir().join(format!("srtc_sc_dt_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let shapes = vec![crate::shapes::UserShape::Sphere {
            center: [0.0, 0.0, 0.0],
            radius: 3.0,
            thickness: 0.5,
            material_id: 13,
            density: 2.7,
            name: Some("shell".into()),
            overlap_priority: 0,
            void: false,
        }];
        let env = |p: &str| AdjointEnvironment {
            particle: p.into(),
            spectrum: vec![
                SpectrumPoint {
                    energy_mev: 40.0,
                    value: 1.0,
                },
                SpectrumPoint {
                    energy_mev: 4000.0,
                    value: 1.0e-3,
                },
            ],
        };
        let spec = |envs: Vec<AdjointEnvironment>| AdjointSpec {
            neutrons: false,
            n_histories: 500,
            surface_detector_id: 0,
            volume_detector_id: 0,
            forward_per_adjoint: 2,
            scoring_region_id: Some(0),
            record_tracks: false,
            environments: envs,
            source_region: None,
        };
        let toml = build_adjoint_config(
            &dir,
            None,
            &shapes,
            &[],
            "/data",
            &spec(vec![env("proton"), env("deuteron"), env("triton")]),
            false,
        )
        .unwrap();
        assert!(toml.contains("particle = \"deuteron\""), "{toml}");
        assert!(toml.contains("particle = \"triton\""), "{toml}");
        let err = build_adjoint_config(
            &dir,
            None,
            &shapes,
            &[],
            "/data",
            &spec(vec![env("proton"), env("ion:26:56")]),
            false,
        )
        .unwrap_err()
        .to_string();
        assert!(err.contains("heavy-ion"), "{err}");
    }

    /// Without a coupling surface the run stays on the legacy workflow, so an
    /// existing deck that already carries its own FC cards keeps working.
    #[test]
    fn no_coupling_surface_keeps_the_legacy_workflow() {
        let dir = std::env::temp_dir().join(format!("srtc_sc_legacy_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let spec = AdjointSpec {
            neutrons: false,
            n_histories: 500,
            surface_detector_id: 2,
            volume_detector_id: 3,
            forward_per_adjoint: 2,
            scoring_region_id: None,
            record_tracks: false,
            environments: vec![],
            source_region: None,
        };
        let toml = build_adjoint_config(&dir, Some(DECK), &[], &[], "/data", &spec, false).unwrap();
        assert!(
            toml.contains("workflow = \"adjoint_surface_forward\""),
            "{toml}"
        );
        assert!(toml.contains("surface_detector_id = 2"), "{toml}");
    }

    /// The raytrace deck and the adjoint config must describe the SAME detector.
    /// The GUI shows their doses side by side, and they used to disagree by
    /// 4.3× in thickness — invisible for penetrating particles, a real offset
    /// for anything that stops in the detector.
    #[test]
    fn both_run_paths_score_the_same_detector() {
        let dir = std::env::temp_dir().join(format!("srtc_det_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let spec = RaytraceSpec {
            particle: "electron".into(),
            spectrum: vec![],
            extra_sources: vec![],
            curve_path: None,
            detector: [0.0, 0.0, 0.0],
            detector_material: "silicon".into(),
            n_azimuth: 72,
            n_polar: 36,
            depth_in_mm: false,
            spectra_dir: None,
            deterministic: true,
            data_dir: None,
            ion_min_energy_mev_per_nucleon: 10.0,
        };
        let deck = build_raytrace_deck(&dir, Some(DECK), &[], &[], &spec, false).unwrap();
        assert!(
            deck.contains(&format!("THICKNESS_CM={DETECTOR_THICKNESS_CM}")),
            "raytrace deck detector card: {deck}"
        );
        // The adjoint states the same slab as an areal density.
        assert_eq!(
            default_areal(),
            DETECTOR_THICKNESS_CM * SILICON_DENSITY_G_CM3
        );
        assert!(
            (default_areal() - 0.0233).abs() < 1e-9,
            "{}",
            default_areal()
        );
    }

    #[test]
    fn raytrace_deck_has_expected_cards() {
        let dir = std::env::temp_dir().join(format!("srtc_rt_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let spec = RaytraceSpec {
            particle: "proton".into(),
            spectrum: vec![],
            extra_sources: vec![],
            curve_path: Some("/curves/ap9_proton_al.csv".into()),
            detector: [0.0, 0.0, 0.0],
            detector_material: "SI".into(),
            n_azimuth: 72,
            n_polar: 36,
            depth_in_mm: false,
            spectra_dir: None,
            deterministic: false,
            data_dir: None,
            ion_min_energy_mev_per_nucleon: 10.0,
        };
        let deck = build_raytrace_deck(&dir, Some(DECK), &[], &[], &spec, false).unwrap();
        assert!(deck.contains("GEOMETRY=MCNP"));
        assert!(deck.contains("MCNP_GEOMETRY FILE=geometry.mcnp"));
        assert!(deck.contains("RAYTRACE_CURVE NAME=C FILE=/curves/ap9_proton_al.csv"));
        assert!(deck.contains(" CURVE=C INTERP=LOG "));
        assert!(!deck.contains("DETERMINISTIC=1"));
        assert!(dir.join("geometry.mcnp").is_file());
    }

    #[test]
    fn deterministic_raytrace_deck_needs_no_curve() {
        let dir = std::env::temp_dir().join(format!("srtc_rt_det_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let spec = RaytraceSpec {
            particle: "proton".into(),
            spectrum: vec![
                SpectrumPoint {
                    energy_mev: 1.0,
                    value: 1.0e6,
                },
                SpectrumPoint {
                    energy_mev: 100.0,
                    value: 1.0e3,
                },
            ],
            extra_sources: vec![],
            curve_path: None,
            detector: [0.0, 0.0, 0.0],
            detector_material: "SI".into(),
            n_azimuth: 72,
            n_polar: 36,
            depth_in_mm: false,
            spectra_dir: None,
            deterministic: true,
            data_dir: Some("/data/processed".into()),
            ion_min_energy_mev_per_nucleon: 10.0,
        };
        let deck = build_raytrace_deck(&dir, Some(DECK), &[], &[], &spec, false).unwrap();
        assert!(deck.contains("DETERMINISTIC=1"));
        assert!(deck.contains("PHYSICS DATA_DIR=/data/processed"));
        assert!(!deck.contains("RAYTRACE_CURVE"));
        assert!(!deck.contains(" CURVE=C"));
    }

    /// A heavy-ion environment rides one deck: one SPECTRUM block per species,
    /// ions carrying Z/A. The deck parser and `DeterministicEngine::build` both
    /// accept many sources, so a GCR run does not need a job per species.
    #[test]
    fn raytrace_deck_emits_one_spectrum_block_per_species() {
        let dir = std::env::temp_dir().join(format!("srtc_rt_ion_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let pts = || {
            vec![
                SpectrumPoint {
                    energy_mev: 1.0e3,
                    value: 1.0e-3,
                },
                SpectrumPoint {
                    energy_mev: 1.0e5,
                    value: 1.0e-6,
                },
            ]
        };
        let spec = RaytraceSpec {
            particle: "proton".into(),
            spectrum: pts(),
            extra_sources: vec![
                RaytraceSource {
                    particle: "ion".into(),
                    z: Some(26),
                    a: Some(56),
                    spectrum: pts(),
                },
                RaytraceSource {
                    particle: "ion".into(),
                    z: Some(2),
                    a: Some(4),
                    spectrum: pts(),
                },
                // The second light species of a combined launch: its own block
                // in the same deck, so the fan is traced once for both.
                RaytraceSource {
                    particle: "electron".into(),
                    z: None,
                    a: None,
                    spectrum: pts(),
                },
                // Too few points to transport — must be skipped, not emitted empty.
                RaytraceSource {
                    particle: "ion".into(),
                    z: Some(8),
                    a: Some(16),
                    spectrum: vec![SpectrumPoint {
                        energy_mev: 1.0,
                        value: 1.0,
                    }],
                },
            ],
            curve_path: None,
            detector: [0.0, 0.0, 0.0],
            detector_material: "SI".into(),
            n_azimuth: 72,
            n_polar: 36,
            depth_in_mm: false,
            spectra_dir: None,
            deterministic: true,
            data_dir: Some("/data/processed".into()),
            ion_min_energy_mev_per_nucleon: 10.0,
        };
        let deck = build_raytrace_deck(&dir, Some(DECK), &[], &[], &spec, false).unwrap();
        assert!(deck.contains("SPECTRUM PARTICLE=PROTON"));
        assert!(deck.contains("SPECTRUM PARTICLE=ION Z=26 A=56"));
        assert!(deck.contains("SPECTRUM PARTICLE=ION Z=2 A=4"));
        assert!(
            !deck.contains("Z=8"),
            "a single-point spectrum cannot be transported and must be skipped"
        );
        assert!(deck.contains("SPECTRUM PARTICLE=ELECTRON"));
        assert_eq!(
            deck.matches("END_SPECTRUM").count(),
            4,
            "expected proton + electron + 2 transportable ions"
        );
    }

    #[test]
    fn adjoint_config_has_detectors_and_importances() {
        let dir = std::env::temp_dir().join(format!("srtc_adj_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let spec = AdjointSpec {
            neutrons: false,
            n_histories: 200,
            surface_detector_id: 2,
            volume_detector_id: 1,
            forward_per_adjoint: 2,
            scoring_region_id: None,
            record_tracks: false,
            environments: vec![],
            source_region: None,
        };
        let toml = build_adjoint_config(
            &dir,
            Some(DECK),
            &[],
            &[],
            "data/processed/jendl-5",
            &spec,
            false,
        )
        .unwrap();
        assert!(toml.contains("mode = \"adjoint\""));
        assert!(toml.contains("surface_detector_id = 2"));
        assert!(toml.contains("region_importances = [1.0, 1.0, 0.0]"));
        assert!(dir.join("config.toml").is_file());
    }
}

#[cfg(test)]
mod g4_tests {
    use super::*;
    use crate::shapes::UserShape;

    fn env_map(e: &[(String, String)]) -> std::collections::HashMap<String, String> {
        e.iter().cloned().collect()
    }

    #[test]
    fn geant4_env_translates_shapes() {
        // Box shield (cm) -> half-extents in mm.
        let boxsh = vec![UserShape::Box {
            center: [0.0; 3],
            size: [1.0, 2.0, 0.4],
            thickness: 0.0,
            material_id: 13,
            rotation: None,
            density: 0.0,
            name: None,
            overlap_priority: 0,
            void: false,
        }];
        let m = env_map(&geant4_geometry_env(&boxsh, 2.0, "t.json"));
        assert_eq!(m["GEOMETRY"], "box");
        assert_eq!(m["SHIELD_HZ_MM"], "2"); // 0.4 cm / 2 * 10 = 2 mm
        assert_eq!(m["G4_TALLY_OUT"], "t.json");

        // Sphere.
        let sph = vec![UserShape::Sphere {
            center: [0.0; 3],
            radius: 0.3,
            thickness: 0.0,
            material_id: 13,
            density: 0.0,
            name: None,
            overlap_priority: 0,
            void: false,
        }];
        let m = env_map(&geant4_geometry_env(&sph, 2.0, "t.json"));
        assert_eq!(m["GEOMETRY"], "sphere");
        assert_eq!(m["SHIELD_RADIUS_MM"], "3"); // 0.3 cm * 10

        // No shapes -> spherical fallback of shield_mm.
        let m = env_map(&geant4_geometry_env(&[], 5.0, "t.json"));
        assert_eq!(m["GEOMETRY"], "sphere");
        assert_eq!(m["SHIELD_RADIUS_MM"], "5");
    }

    /// Neutrons go into a run only when ticked, in both adjoint routes, and the
    /// spectrum pass that belongs to a run without them leaves them out too.
    #[test]
    fn neutrons_are_written_only_when_asked_for() {
        assert_eq!(neutrons_line(false), "");
        let on: toml::Value = toml::from_str(&format!("[weight]\n{}", neutrons_line(true)))
            .expect("a config line of its own");
        assert_eq!(on["weight"]["adjoint_neutrons"].as_bool(), Some(true));

        let deck = "c\n1 SO 1\n2 SO 10\n3 SO 20\n1 182 -2.7 1 -2 imp=1\n\
                    2 0 -1 imp=1\n3 0 2 -3 imp=1\n4 0 3 imp=0\nFC1 TYPE POINT 0 0 0\n";
        let spectrum = serde_json::json!([
            {"energy_mev": 1.0, "value": 1.0}, {"energy_mev": 100.0, "value": 1.0}
        ]);
        let weight = |dir: &Path| -> toml::Value {
            let t = std::fs::read_to_string(dir.join("config.toml")).unwrap();
            toml::from_str::<toml::Value>(&t).unwrap()["weight"].clone()
        };
        for on in [false, true] {
            let dir =
                std::env::temp_dir().join(format!("srtc-neutron-line-{}-{on}", std::process::id()));
            std::fs::create_dir_all(&dir).unwrap();
            let point: PureAdjointSpec = serde_json::from_value(serde_json::json!({
                "neutrons": on, "particle": "proton", "spectrum": spectrum,
                "response_material": "silicon", "shield_mm": 1.0,
            }))
            .unwrap();
            build_pure_adjoint_config(&dir, Some(deck), &[], &[], "data", &point, false).unwrap();
            let w = weight(&dir);
            assert_eq!(
                w.get("adjoint_neutrons").and_then(|v| v.as_bool()),
                on.then_some(true)
            );
            let pass: ForwardTracksSpec = serde_json::from_value(serde_json::json!({
                "neutrons": on, "particle": "proton", "spectrum": spectrum,
            }))
            .unwrap();
            build_forward_config(&dir, Some(deck), &[], "data", &pass, false).unwrap();
            let w = weight(&dir);
            assert_eq!(
                w.get("forward_neutrons").and_then(|v| v.as_bool()),
                (!on).then_some(false)
            );
        }
    }
}
