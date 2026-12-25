//! Machine-readable sibling of the `detector-report` text file.
//!
//! The text report is laid out for people. Scripts (the `srtc` Python package)
//! need the same run without parsing prose, and they need the one thing the
//! text report rounds away: the raw adjoint score per birth group. With the
//! score and the response it was born with, a reader can recover the detector
//! fluence (`score[g] / response[g]`) and fold any other response over the same
//! histories — no second transport run.
//!
//! The layout is versioned by [`SCHEMA`]. Add fields freely; bump the number
//! only when an existing field changes meaning.

use std::path::Path;

use serde::Serialize;

/// Schema identifier written to (and checked by readers of) the JSON file.
pub const SCHEMA: &str = "srtc.detector_report/1";

#[derive(Debug, Serialize)]
pub struct JsonGroups {
    pub n: usize,
    /// Group centre energies [MeV], index for index with every per-group array.
    pub energy_mev: Vec<f64>,
    pub lower_mev: Vec<f64>,
    pub upper_mev: Vec<f64>,
    /// Half-open `[start, end)` group ranges of each species block.
    pub blocks: std::collections::BTreeMap<String, [usize; 2]>,
}

#[derive(Debug, Serialize)]
pub struct JsonResponse {
    pub material: String,
    pub areal_g_cm2: f64,
    /// Born response per group [MeV·cm²/g]: dose per unit fluence.
    pub mev_cm2_per_g: Vec<f64>,
}

#[derive(Debug, Serialize)]
pub struct JsonDetector {
    pub id: usize,
    pub name: String,
    pub position_cm: [f64; 3],
}

#[derive(Debug, Serialize)]
pub struct JsonSource {
    pub label: String,
    pub particle: String,
    pub region_id: usize,
}

/// One (detector, source) adjoint pass.
#[derive(Debug, Serialize)]
pub struct JsonScore {
    /// Index into `detectors`.
    pub detector: usize,
    /// Index into `sources`.
    pub source: usize,
    pub seed: u64,
    /// Adjoint score per birth group [MeV/g per source time unit]. Sum ×
    /// `rad_per_mev_per_g` is the dose; the fluence is
    /// `(score[g] + photon_made[g]) / response[g]`.
    pub score_mev_per_g: Vec<f64>,
    /// Variance of each `score_mev_per_g[g]` [(MeV/g)²]; groups are independent,
    /// so the variance of any fold over them is a weighted sum of these.
    pub score_var: Vec<f64>,
    /// Electrons that photons set moving, same unit: in the fluence but not in
    /// the dose, where the photon kerma already holds their energy.
    pub photon_made_mev_per_g: Vec<f64>,
    /// Variance of each `photon_made_mev_per_g[g]`.
    pub photon_made_var: Vec<f64>,
}

#[derive(Debug, Serialize)]
pub struct JsonReport {
    pub schema: &'static str,
    pub srtc_version: String,
    pub srtc_commit: String,
    pub config: String,
    pub seed: u64,
    pub n_histories: usize,
    /// Whether neutrons were transported. If not, the neutron block of every
    /// score and of the response is 0: not calculated, rather than no dose.
    pub adjoint_neutrons: bool,
    /// Caveats about this run, for people.
    pub warnings: Vec<String>,
    /// Shielding seen from each detector and whether neutrons matter behind it.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub neutron_advice: Option<serde_json::Value>,
    /// Multiply a score in MeV/g by this to get rad.
    pub rad_per_mev_per_g: f64,
    pub groups: JsonGroups,
    pub response: JsonResponse,
    pub detectors: Vec<JsonDetector>,
    pub sources: Vec<JsonSource>,
    pub scores: Vec<JsonScore>,
}

impl JsonReport {
    pub fn write(&self, path: &Path) -> anyhow::Result<()> {
        if let Some(parent) = path.parent() {
            std::fs::create_dir_all(parent).ok();
        }
        let file = std::io::BufWriter::new(std::fs::File::create(path)?);
        serde_json::to_writer(file, self)?;
        Ok(())
    }
}

/// Group mesh of the coupled layout (e, γ, hadron, neutron blocks, in that
/// order), in MeV. Groups past the neutron block (light ions) are reported with
/// their centre energy and zero-width bounds: the adjoint does not birth there.
pub fn groups_of(m: &srtc_data::MultigroupMatrices) -> JsonGroups {
    use crate::adjoint::MultigroupData;
    let energy_mev: Vec<f64> = m.group_energies().iter().map(|e| e / 1.0e6).collect();
    let mut lower = Vec::with_capacity(energy_mev.len());
    let mut upper = Vec::with_capacity(energy_mev.len());
    let mut blocks = std::collections::BTreeMap::new();
    let mut start = 0usize;
    for (name, gs, n) in [
        ("electron", MultigroupData::electron_structure(m), m.n_e()),
        ("photon", MultigroupData::photon_structure(m), m.n_g()),
        ("proton", MultigroupData::hadron_structure(m), m.n_h()),
        ("neutron", MultigroupData::neutron_structure(m), m.n_n()),
    ] {
        for g in 0..n {
            let (a, b) = gs.group_bounds(g);
            lower.push(a.min(b) / 1.0e6);
            upper.push(a.max(b) / 1.0e6);
        }
        blocks.insert(name.to_string(), [start, start + n]);
        start += n;
    }
    for e in energy_mev.iter().skip(lower.len()) {
        lower.push(*e);
        upper.push(*e);
    }
    JsonGroups {
        n: energy_mev.len(),
        energy_mev,
        lower_mev: lower,
        upper_mev: upper,
        blocks,
    }
}
