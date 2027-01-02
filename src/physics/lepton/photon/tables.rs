use anyhow::{ensure, Context, Result};
use rand::Rng;
use serde::Deserialize;
use std::collections::HashMap;
use std::path::Path;

use crate::physics::interpolate::interpolate_nodes;
use crate::physics::tables::MaterialScope;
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
    /// Per material, rows of `[E, ln E, total, photoelectric, compton, pair]`
    /// sorted by energy. The cross sections share one grid, so a lookup is one
    /// search and reads two neighbouring rows.
    curves: HashMap<MaterialKind, Vec<[f64; 6]>>,
    scope: MaterialScope,
}

impl PhotonTables {
    /// Read `em_photon.h5`, the materials in `scope`. Materials this process
    /// does not know (user-defined ones synthesized by a session with
    /// `SRTC_USER_MATERIALS_DIR` set) are skipped.
    pub fn load(path: &Path, scope: &MaterialScope) -> Result<Self> {
        let file = hdf5::File::open(path).with_context(|| format!("opening {}", path.display()))?;
        let materials = file.group("materials")?;
        let mut curves = HashMap::new();
        for name in materials.member_names()? {
            let Ok(material) = MaterialKind::from_id(name.parse()?) else {
                continue;
            };
            if !scope.holds(material) {
                continue;
            }
            let group = materials.group(&name)?;
            let energy: Vec<f64> = group.dataset("energy_mev")?.read_raw()?;
            let column = |name: &str| -> Result<Vec<f64>> {
                let values: Vec<f64> = group.dataset(name)?.read_raw()?;
                ensure!(
                    values.len() == energy.len(),
                    "{name}: {} values for {} energies",
                    values.len(),
                    energy.len()
                );
                Ok(values)
            };
            let total = column("total_cm2_g")?;
            let photoelectric = column("photoelectric_cm2_g")?;
            let compton = column("compton_cm2_g")?;
            let pair = column("pair_cm2_g")?;
            let mut rows: Vec<[f64; 6]> = energy
                .iter()
                .enumerate()
                .map(|(i, &e)| [e, e.ln(), total[i], photoelectric[i], compton[i], pair[i]])
                .collect();
            rows.sort_by(|a, b| a[0].total_cmp(&b[0]));
            if !rows.is_empty() {
                curves.insert(material, rows);
            }
        }
        Ok(Self {
            curves,
            scope: scope.clone(),
        })
    }

    fn rows(&self, material: MaterialKind) -> Option<&[[f64; 6]]> {
        let rows = self.curves.get(&material.library());
        if rows.is_none() {
            self.scope.assert_holds(material);
        }
        rows.map(Vec::as_slice)
    }

    pub fn total_cm2_g(&self, material: MaterialKind, energy_mev: f64) -> Option<f64> {
        interpolate_nodes(
            self.rows(material)?,
            energy_mev,
            || energy_mev.ln(),
            |r| r[2],
        )
    }

    /// `(photoelectric, compton, pair)`.
    pub fn partials_cm2_g(
        &self,
        material: MaterialKind,
        energy_mev: f64,
    ) -> Option<(f64, f64, f64)> {
        let [photoelectric, compton, pair] = interpolate_nodes(
            self.rows(material)?,
            energy_mev,
            || energy_mev.ln(),
            |r| [r[3], r[4], r[5]],
        )
        .unwrap_or([0.0; 3]);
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
