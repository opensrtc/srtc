use anyhow::Result;
use rand::Rng;
use serde::Deserialize;
use std::collections::HashMap;
use std::path::Path;

use crate::physics::interpolate::interpolate_logx_linear_y_sorted;
use crate::physics::types::{deserialize_material, MaterialKind};

use super::mechanisms::{compton, pair_production, photoelectric};
use super::PhotonProcess;

#[derive(Debug, Clone, Deserialize)]
pub struct PhotonInteractionRow {
    #[serde(deserialize_with = "deserialize_material")]
    pub material: MaterialKind,
    #[serde(rename = "energy_MeV")]
    pub energy_mev: f64,
    #[serde(rename = "photoelectric_cm2_g")]
    pub photoelectric_cm2_g: f64,
    #[serde(rename = "compton_cm2_g")]
    pub compton_cm2_g: f64,
    #[serde(rename = "pair_cm2_g")]
    pub pair_cm2_g: f64,
    #[serde(rename = "total_cm2_g")]
    pub total_cm2_g: f64,
}

#[derive(Debug, Clone, Default)]
pub struct PhotonTables {
    curves: HashMap<MaterialKind, PhotonCurves>,
}

#[derive(Debug, Clone, Default)]
struct PhotonCurves {
    total: Vec<(f64, f64)>,
    photoelectric: Vec<(f64, f64)>,
    compton: Vec<(f64, f64)>,
    pair: Vec<(f64, f64)>,
}

impl PhotonTables {
    pub fn from_bundle(rows: &[srtc_data::types::PhotonRow]) -> Result<Self> {
        let mut curves: HashMap<MaterialKind, PhotonCurves> = HashMap::new();
        for row in rows {
            // Skip curves for materials this process doesn't know (user-defined
            // materials synthesized by a session with SRTC_USER_MATERIALS_DIR set).
            let Ok(material) = MaterialKind::from_id(row.material_id) else {
                continue;
            };
            let entry = curves.entry(material).or_default();
            entry.total.push((row.energy_mev, row.total_cm2_g));
            entry
                .photoelectric
                .push((row.energy_mev, row.photoelectric_cm2_g));
            entry.compton.push((row.energy_mev, row.compton_cm2_g));
            entry.pair.push((row.energy_mev, row.pair_cm2_g));
        }
        for curve in curves.values_mut() {
            curve.total.sort_by(|a, b| a.0.total_cmp(&b.0));
            curve.photoelectric.sort_by(|a, b| a.0.total_cmp(&b.0));
            curve.compton.sort_by(|a, b| a.0.total_cmp(&b.0));
            curve.pair.sort_by(|a, b| a.0.total_cmp(&b.0));
        }
        Ok(Self { curves })
    }

    pub fn load_optional(data_dir: &Path) -> Result<Self> {
        let bundle = srtc_data::load_libraries(data_dir)?;
        Self::from_bundle(&bundle.photons)
    }

    pub fn total_cm2_g(&self, material: MaterialKind, energy_mev: f64) -> Option<f64> {
        self.curves
            .get(&material)
            .and_then(|curve| interpolate_logx_linear_y_sorted(&curve.total, energy_mev))
    }

    pub fn partials_cm2_g(
        &self,
        material: MaterialKind,
        energy_mev: f64,
    ) -> Option<(f64, f64, f64)> {
        let curve = self.curves.get(&material)?;
        let photoelectric =
            interpolate_logx_linear_y_sorted(&curve.photoelectric, energy_mev).unwrap_or(0.0);
        let compton = interpolate_logx_linear_y_sorted(&curve.compton, energy_mev).unwrap_or(0.0);
        let pair = interpolate_logx_linear_y_sorted(&curve.pair, energy_mev).unwrap_or(0.0);
        Some((photoelectric.max(0.0), compton.max(0.0), pair.max(0.0)))
    }

    pub fn sample_process<R: Rng>(
        &self,
        material: MaterialKind,
        energy_mev: f64,
        rng: &mut R,
    ) -> Option<PhotonProcess> {
        let (photoelectric, compton, pair) = self.partials_cm2_g(material, energy_mev)?;
        let pair = if energy_mev >= pair_production::THRESHOLD_MEV {
            pair
        } else {
            0.0
        };
        let total = photoelectric + compton + pair;
        if total <= 0.0 {
            return None;
        }
        let pick = rng.gen::<f64>() * total;
        if pick < photoelectric {
            Some(PhotonProcess::Photoelectric)
        } else if pick < photoelectric + compton {
            Some(PhotonProcess::Compton)
        } else {
            Some(PhotonProcess::PairProduction)
        }
    }

    pub fn expected_edep_mev(&self, material: MaterialKind, energy_mev: f64) -> f64 {
        let Some((photoelectric, compton, pair)) = self.partials_cm2_g(material, energy_mev) else {
            return 0.0;
        };
        let pair = if energy_mev >= pair_production::THRESHOLD_MEV {
            pair
        } else {
            0.0
        };
        let total = photoelectric + compton + pair;
        if total <= 0.0 {
            return 0.0;
        }
        (photoelectric * photoelectric::expected_edep_mev(energy_mev)
            + compton * compton::expected_edep_mev(energy_mev)
            + pair * pair_production::expected_edep_mev(energy_mev))
            / total
    }
}
