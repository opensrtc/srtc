//! Whether an adjoint run's detectors sit behind enough shielding for neutrons
//! to matter, and what to tell the user about it.
//!
//! The 3D adjoint leaves neutrons out unless asked
//! ([`super::adjoint_species::resolve_adjoint_neutrons`]). This looks at the
//! shielding around each scored detector and says when that choice is likely to
//! cost dose. It never changes the run: a cutoff that switched physics would put
//! two near-identical designs on different physics, and most libraries carry no
//! neutron data.
//!
//! The thickness is the 10th percentile over a 4π ray fan, not the mean: dose
//! comes in through the thin directions, so a detector with an open side needs
//! no neutrons however thick the rest is. The limits come from aluminium
//! spheres (docs/adjoint-multigroup.md, "Neutrons are off by default"). The web
//! viewer applies the same ones before a run (`web/src/neutronAdvice.ts`).

use geometry::{DVec3, Geometry};

/// Thin-side shielding [g/cm²] above which neutrons may matter.
pub const MAY_MATTER_G_CM2: f64 = 20.0;
/// Thin-side shielding [g/cm²] above which neutrons are recommended.
pub const RECOMMENDED_G_CM2: f64 = 50.0;
/// Below this, the neutrons-on bias in hydrogen-rich shields is under ~2%.
const HYDROGEN_BIAS_G_CM2: f64 = 5.0;
/// A material counts as hydrogen-rich above this hydrogen weight fraction
/// (polyethylene 0.14, water 0.11, epoxies ~0.07; concrete ~0.01).
const HYDROGEN_RICH_WEIGHT: f64 = 0.05;
/// Share of the shielding that has to be hydrogen-rich to be worth saying.
const HYDROGEN_SHARE: f64 = 0.1;
const N_RAYS: usize = 400;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Level {
    None,
    MayMatter,
    Recommended,
}

impl Level {
    pub fn of(thin_g_cm2: f64) -> Self {
        if thin_g_cm2 >= RECOMMENDED_G_CM2 {
            Self::Recommended
        } else if thin_g_cm2 >= MAY_MATTER_G_CM2 {
            Self::MayMatter
        } else {
            Self::None
        }
    }

    fn key(self) -> &'static str {
        match self {
            Self::None => "none",
            Self::MayMatter => "may_matter",
            Self::Recommended => "recommended",
        }
    }
}

/// Shielding seen from one detector.
#[derive(Debug, Clone)]
pub struct Shielding {
    pub detector_id: usize,
    pub name: String,
    /// 10th percentile over directions [g/cm²].
    pub p10_g_cm2: f64,
    pub min_g_cm2: f64,
    pub mean_g_cm2: f64,
    /// Share of the mean areal density in hydrogen-rich materials.
    pub hydrogen_rich: f64,
}

fn hydrogen_rich(material_id: usize) -> bool {
    u16::try_from(material_id)
        .ok()
        .and_then(|id| crate::physics::MaterialKind::from_id(id).ok())
        .is_some_and(|m| {
            m.elements()
                .iter()
                .filter(|e| e.z == 1)
                .map(|e| e.weight_fraction)
                .sum::<f64>()
                > HYDROGEN_RICH_WEIGHT
        })
}

/// Measure the shielding round a detector from `points` (one for a point
/// detector, a few inside the region for a volume; their rays are pooled).
pub fn measure(
    geometry: &Geometry,
    detector_id: usize,
    name: &str,
    points: &[DVec3],
    density: &(impl Fn(usize) -> f64 + Sync),
) -> Option<Shielding> {
    let dirs = geometry::fibonacci_sphere(N_RAYS);
    let mut totals = Vec::with_capacity(points.len() * dirs.len());
    let mut hydrogen = 0.0;
    for &p in points {
        for path in geometry.slant_depths_from_point(p, &dirs, density, 256) {
            totals.push(path.total_areal_density_g_cm2());
            hydrogen += path
                .segments
                .iter()
                .filter(|s| s.areal_density_g_cm2 > 0.0 && hydrogen_rich(s.material_id))
                .map(|s| s.areal_density_g_cm2)
                .sum::<f64>();
        }
    }
    if totals.is_empty() {
        return None;
    }
    totals.sort_by(f64::total_cmp);
    let sum: f64 = totals.iter().sum();
    Some(Shielding {
        detector_id,
        name: name.to_string(),
        p10_g_cm2: totals[(totals.len() - 1) / 10],
        min_g_cm2: totals[0],
        mean_g_cm2: sum / totals.len() as f64,
        hydrogen_rich: if sum > 0.0 { hydrogen / sum } else { 0.0 },
    })
}

/// "FC1, FC2 and 3 more".
fn names(list: &[&Shielding]) -> String {
    const SHOWN: usize = 4;
    let shown: Vec<&str> = list.iter().take(SHOWN).map(|s| s.name.as_str()).collect();
    match list.len().saturating_sub(SHOWN) {
        0 => shown.join(", "),
        more => format!("{} and {more} more", shown.join(", ")),
    }
}

/// What to tell the user, most important first. `library_has_neutrons` only
/// changes the remedy.
pub fn warnings(
    detectors: &[Shielding],
    neutrons: bool,
    library_has_neutrons: bool,
) -> Vec<String> {
    let mut out = Vec::new();
    let total = detectors.len();
    let of = |n: usize| {
        if total == 1 {
            "the detector is".to_string()
        } else {
            format!("{n} of {total} detectors are")
        }
    };
    if neutrons {
        let wet: Vec<&Shielding> = detectors
            .iter()
            .filter(|d| d.hydrogen_rich >= HYDROGEN_SHARE && d.p10_g_cm2 >= HYDROGEN_BIAS_G_CM2)
            .collect();
        if !wet.is_empty() {
            out.push(format!(
                "Neutrons were transported, and {} behind hydrogen-rich shielding ({}). With \
                 neutrons on, the dose is known to read low there: by about 2%, 6% and 14% \
                 behind 5, 20 and 50 g/cm² of polyethylene.",
                of(wet.len()),
                names(&wet)
            ));
        }
        return out;
    }
    let remedy = if library_has_neutrons {
        "Run again with neutrons to include it."
    } else {
        "This physics library has no neutron data; build the full one with \
         ./scripts/fetch_physics_data.sh --neutrons to include it."
    };
    for (level, limit, cost) in [
        (
            Level::Recommended,
            RECOMMENDED_G_CM2,
            "Neutrons probably carry about 10% or more of the dose there (20-40% behind 100 g/cm² \
             of aluminium).",
        ),
        (
            Level::MayMatter,
            MAY_MATTER_G_CM2,
            "Neutrons may carry about 2-10% of the dose there.",
        ),
    ] {
        let hit: Vec<&Shielding> = detectors
            .iter()
            .filter(|d| Level::of(d.p10_g_cm2) == level)
            .collect();
        if hit.is_empty() {
            continue;
        }
        let wet = if hit.iter().any(|d| d.hydrogen_rich >= HYDROGEN_SHARE) {
            " Part of that shielding is hydrogen-rich, where the neutron share is uncertain."
        } else {
            ""
        };
        out.push(format!(
            "Neutrons were not transported, and {} behind more than {limit:.0} g/cm² in 90% of \
             directions ({}). {cost}{wet} {remedy}",
            of(hit.len()),
            names(&hit)
        ));
    }
    out
}

/// The `neutron_advice` block of a result.
pub fn to_json(detectors: &[Shielding]) -> serde_json::Value {
    serde_json::json!({
        "may_matter_g_cm2": MAY_MATTER_G_CM2,
        "recommended_g_cm2": RECOMMENDED_G_CM2,
        "detectors": detectors.iter().map(|d| serde_json::json!({
            "detector_id": d.detector_id,
            "name": d.name,
            "p10_g_cm2": d.p10_g_cm2,
            "min_g_cm2": d.min_g_cm2,
            "mean_g_cm2": d.mean_g_cm2,
            "hydrogen_rich_share": d.hydrogen_rich,
            "level": Level::of(d.p10_g_cm2).key(),
        })).collect::<Vec<_>>(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn shell(id: usize, p10: f64, hydrogen_rich: f64) -> Shielding {
        Shielding {
            detector_id: id,
            name: format!("det{id}"),
            p10_g_cm2: p10,
            min_g_cm2: p10,
            mean_g_cm2: p10,
            hydrogen_rich,
        }
    }

    /// An aluminium sphere with an open cone: the thin side decides, once it
    /// is more than a tenth of the sky; a smaller hole does not.
    #[test]
    fn the_thin_side_decides_not_the_average() {
        let deck = |cone: f64| {
            format!(
                "c\n1 SO 0.5\n2 SO 10.5\n3 SO 20\n4 KZ 0 {cone}\n5 PZ 0\n\
                 10 0 -1 imp=1.0\n20 182 -2.6989 1 -2 (4:-5) imp=1.0\n\
                 25 0 1 -2 -4 5 imp=1.0\n30 0 2 -3 imp=1.0\n40 0 3 imp=0.0\n"
            )
        };
        let al = |id: usize| if id == 182 { 2.6989 } else { 0.0 };
        let thin = |cone: f64| {
            let g = geometry::parse_geometry(&deck(cone)).expect("deck");
            measure(&g, 1, "d", &[DVec3::ZERO], &al).unwrap()
        };
        // Slope = tan of the half-angle; sky fraction (1 − cos θ)/2.
        let open = thin(1.732); // 60°: a quarter of the sky
        assert!(open.p10_g_cm2 < 1e-9 && open.mean_g_cm2 > 15.0, "{open:?}");
        let pinhole = thin(0.1); // 6°: 0.3%
        assert!((pinhole.p10_g_cm2 - 26.989).abs() < 1e-3, "{pinhole:?}");
        assert!(pinhole.min_g_cm2 < 1e-9);
        assert_eq!(pinhole.hydrogen_rich, 0.0);
    }

    #[test]
    fn levels_change_at_20_and_50() {
        assert_eq!(Level::of(19.99), Level::None);
        assert_eq!(Level::of(20.0), Level::MayMatter);
        assert_eq!(Level::of(49.99), Level::MayMatter);
        assert_eq!(Level::of(50.0), Level::Recommended);
    }

    #[test]
    fn warnings_count_name_and_order_the_detectors() {
        assert!(warnings(&[shell(1, 5.0, 0.0)], false, true).is_empty());
        let w = warnings(
            &[shell(1, 5.0, 0.0), shell(2, 30.0, 0.0), shell(3, 80.0, 0.0)],
            false,
            true,
        );
        assert_eq!(w.len(), 2);
        assert!(w[0].contains("1 of 3") && w[0].contains("50 g/cm²") && w[0].contains("det3"));
        assert!(w[1].contains("20 g/cm²") && w[1].contains("det2") && !w[1].contains("det3"));
        assert!(w[0].contains("Run again with neutrons"));
        // No data: say how to get it, not to do what will be refused.
        let w = warnings(&[shell(1, 30.0, 0.0)], false, false);
        assert!(w[0].contains("--neutrons") && !w[0].contains("Run again"));
        // On: nothing, except where neutrons-on is known to be biased.
        assert!(warnings(&[shell(1, 80.0, 0.0)], true, true).is_empty());
        assert!(warnings(&[shell(1, 30.0, 0.9)], true, true)[0].contains("read low"));
        assert!(warnings(&[shell(1, 30.0, 0.9)], false, true)[0].contains("uncertain"));
    }

    #[test]
    fn polyethylene_and_water_are_hydrogen_rich_metals_are_not() {
        for (slug, rich) in [
            ("polyethylene_non_borated", true),
            ("water_liquid", true),
            ("aluminum", false),
            ("tungsten", false),
        ] {
            let m: crate::physics::MaterialKind = slug.parse().expect(slug);
            assert_eq!(hydrogen_rich(m.id() as usize), rich, "{slug}");
        }
    }
}
