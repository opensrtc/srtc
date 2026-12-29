//! No run starts until every cell of its deck has a material.
//!
//! A cell whose material number nothing knows used to be traced as empty space,
//! without a word: a board missing its material definition read 4.7 times the
//! dose. Void is material 0, and only that; anything else must resolve. Every
//! command that transports through a deck calls [`require_cell_materials`]
//! before it does anything slow.

use anyhow::{bail, Result};
use geometry::{Geometry, Region};

use crate::mc3d::mgxs::VOID_MATERIAL;
use crate::physics::MaterialKind;

/// How many cells a message names before it only counts the rest.
const NAMED: usize = 20;

fn label(region: &Region) -> String {
    region.name.replace('_', " ")
}

fn list(mut items: Vec<String>, separator: &str) -> String {
    if items.len() > NAMED {
        let more = items.len() - NAMED;
        items.truncate(NAMED);
        items.push(format!("and {more} more"));
    }
    items.join(separator)
}

/// The materials a deck's cells are made of, ascending, void left out.
pub fn material_ids(geometry: &Geometry) -> Vec<u16> {
    let mut ids: Vec<u16> = geometry
        .regions
        .iter()
        .filter(|r| r.material_id != VOID_MATERIAL)
        .filter_map(|r| u16::try_from(r.material_id).ok())
        .collect();
    ids.sort_unstable();
    ids.dedup();
    ids
}

fn known(material_id: usize) -> bool {
    u16::try_from(material_id).is_ok_and(|id| MaterialKind::from_id(id).is_ok())
}

/// Refuse a deck with a cell of an unknown material, naming every such cell,
/// and print a warning that lists the cells the deck leaves void on purpose.
///
/// `also_known` accepts material numbers the command itself gives a meaning,
/// such as a deck's `MATERIAL_MAP`.
pub fn require_cell_materials(
    geometry: &Geometry,
    also_known: impl Fn(usize) -> bool,
) -> Result<()> {
    let unknown: Vec<String> = geometry
        .regions
        .iter()
        .filter(|r| !r.is_world && r.material_id != VOID_MATERIAL)
        .filter(|r| !known(r.material_id) && !also_known(r.material_id))
        .map(|r| format!("{}: material {}", label(r), r.material_id))
        .collect();
    if !unknown.is_empty() {
        bail!(
            "{} cell(s) use a material number that is not defined:\n  {}\nEvery cell needs a \
             material before a run can start. A material of your own is defined in the directory \
             SRTC_USER_MATERIALS_DIR names{}. For empty space write material 0.",
            unknown.len(),
            list(unknown, "\n  "),
            match std::env::var("SRTC_USER_MATERIALS_DIR") {
                Ok(dir) if !dir.is_empty() => format!(" ({dir})"),
                _ => " (not set)".to_string(),
            }
        );
    }
    if let Some(text) = void_warning(geometry) {
        eprintln!("{text}");
    }
    Ok(())
}

/// The warning for cells a deck sets to void, or `None` if there are none but
/// the space around the model.
pub fn void_warning(geometry: &Geometry) -> Option<String> {
    let space = surrounding_space(geometry);
    let void: Vec<String> = geometry
        .regions
        .iter()
        .filter(|r| r.material_id == VOID_MATERIAL && !r.is_world && !space.contains(&r.id))
        .map(label)
        .collect();
    (!void.is_empty()).then(|| {
        format!(
            "srtc: warning: {} cell(s) are void and will be crossed as empty space: {}. \
             Give them a material if they should be solid.",
            void.len(),
            list(void, ", ")
        )
    })
}

/// Void cells that lie around the whole model rather than inside it: those met
/// first, looking in from most directions. They are where the environment is,
/// so they are not worth a warning.
fn surrounding_space(geometry: &Geometry) -> Vec<usize> {
    const DIRECTIONS: usize = 64;
    const STEPS: usize = 200;
    let is_space = |r: &Region| r.material_id == VOID_MATERIAL && !r.is_world;
    let mut seen = vec![0usize; geometry.regions.len()];
    if let Ok((center, radius, ..)) =
        crate::mc3d::adjoint_species::material_bounding_sphere(geometry)
    {
        let golden = std::f64::consts::PI * (3.0 - 5.0f64.sqrt());
        for i in 0..DIRECTIONS {
            let z = 1.0 - 2.0 * (i as f64 + 0.5) / DIRECTIONS as f64;
            let r = (1.0 - z * z).sqrt();
            let phi = golden * i as f64;
            let d = glam::DVec3::new(r * phi.cos(), r * phi.sin(), z);
            let far = [30.0, 10.0, 5.0, 3.0, 2.0, 1.5].into_iter();
            let near = (0..STEPS).map(|k| 1.0 - k as f64 / STEPS as f64);
            let mut met = Vec::new();
            for scale in far.chain(near) {
                let Some(id) = geometry.which_region(center + d * (radius * scale)) else {
                    continue;
                };
                match geometry.regions.get(id) {
                    Some(region) if is_space(region) => {
                        if !met.contains(&id) {
                            met.push(id);
                        }
                    }
                    Some(region) if !region.is_world => break,
                    _ => {}
                }
            }
            for id in met {
                seen[id] += 1;
            }
        }
    }
    let found: Vec<usize> = (0..seen.len())
        .filter(|&id| 2 * seen[id] >= DIRECTIONS)
        .collect();
    if !found.is_empty() {
        return found;
    }
    // An unbounded material: the space is the deck's last void cell.
    let last = geometry.regions.iter().rev().find(|r| is_space(r));
    last.map(|r| r.id).into_iter().collect()
}

/// A whole-number density this far from the material's own is not a rounded one.
const ROUNDED: f64 = 0.10;

/// Refuse a cell card that has probably lost its density: `1 182 -2 3 imp=1`
/// reads as 2 g/cm³ and a region of surface 3 alone. Refused when the density is
/// a whole number, a surface has that number, and the material's own density is
/// far from it: decks do round, and write water as `-1`.
///
/// `resolve` gives a cell's material from its number, since a deck may number
/// materials itself (`MCNP_MATERIAL`).
pub fn require_written_densities(
    deck_text: &str,
    geometry: &Geometry,
    resolve: impl Fn(usize) -> Option<MaterialKind>,
) -> Result<()> {
    let suspects = geometry::cells_with_density_like_a_surface(deck_text);
    let mut lost = Vec::new();
    for region in &geometry.regions {
        let Some(token) = suspects.get(&region.name) else {
            continue;
        };
        let Some(material) = resolve(region.material_id) else {
            continue;
        };
        let own = material.density_g_cm3();
        let written = crate::cell_density::cell_density_g_cm3(region.density, material, own)?;
        if (written / own - 1.0).abs() > ROUNDED {
            lost.push(format!(
                "{}: '{token}' was read as the density of {material} ({own} g/cm³), but it is \
                 also a surface of this deck",
                label(region)
            ));
        }
    }
    if lost.is_empty() {
        return Ok(());
    }
    bail!(
        "{} cell card(s) seem to have no density:\n  {}\nWrite the density after the material \
         number, negative for g/cm³. If the number is the density, write it with a decimal \
         point, such as -2.0.",
        lost.len(),
        list(lost, "\n  ")
    )
}

/// [`require_written_densities`] for a deck that numbers materials as SRTC does,
/// which is every deck of the 3D Monte Carlo.
pub fn require_own_written_densities(deck_text: &str, geometry: &Geometry) -> Result<()> {
    require_written_densities(deck_text, geometry, |id| {
        MaterialKind::from_id(u16::try_from(id).ok()?).ok()
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn own(id: usize) -> Option<MaterialKind> {
        MaterialKind::from_id(id as u16).ok()
    }

    const SPHERES: &str = "1 SO 1\n2 SO 2\n3 SO 3\n4 SO 9\n";

    fn parse(cells: &str) -> (String, Geometry) {
        let text = format!("{cells}{SPHERES}");
        let g = geometry::parse_geometry(&text).unwrap();
        (text, g)
    }

    #[test]
    fn every_unknown_material_is_named() {
        let (_, g) = parse(
            "10 411 -2.5 -1 imp=1\n11 182 -2.6989 1 -2 imp=1\n12 65718 -2.6989 2 -3 imp=1\n\
             20 0 3 -4 imp=1\n30 0 4 imp=0\n",
        );
        // 65718 is 182 + 65536: it must not wrap round to aluminium.
        let err = require_cell_materials(&g, |_| false)
            .unwrap_err()
            .to_string();
        assert!(err.contains("2 cell(s)"), "{err}");
        assert!(err.contains("cell 10: material 411") && err.contains("cell 12: material 65718"));
        assert!(!err.contains("cell 11"), "{err}");
        let err = require_cell_materials(&g, |id| id == 411)
            .unwrap_err()
            .to_string();
        assert!(!err.contains("cell 10"), "{err}");
    }

    #[test]
    fn a_void_cavity_is_warned_about_and_the_space_outside_is_not() {
        let (_, g) = parse(
            "10 0 -1 imp=1\n11 182 -2.6989 1 -2 imp=1\n20 0 2 -3 imp=1\n21 0 3 -4 imp=1\n\
             30 0 4 imp=0\n",
        );
        require_cell_materials(&g, |_| false).unwrap();
        let text = void_warning(&g).unwrap();
        assert!(
            text.contains("1 cell(s)") && text.contains("cell 10."),
            "{text}"
        );
        // A cavity open to one side is seen from few directions: still named.
        let (_, cup) = parse(
            "10 0 -1 imp=1\n11 182 -2.6989 1 -2 -5 imp=1\n20 0 2 -4 imp=1\n\
             21 0 1 -2 5 imp=1\n30 0 4 imp=0\n5 PZ 0.9\n",
        );
        let text = void_warning(&cup).unwrap();
        assert!(
            text.contains("cell 10") && !text.contains("cell 20"),
            "{text}"
        );
        let (_, solid) = parse("11 182 -2.6989 -2 imp=1\n20 0 2 -4 imp=1\n30 0 4 imp=0\n");
        assert_eq!(void_warning(&solid), None);
    }

    #[test]
    fn a_surface_number_in_place_of_the_density_is_refused() {
        let space = "20 0 2 -4 imp=1\n30 0 4 imp=0\n";
        let (text, g) = parse(&format!(
            "10 182 -2 1 imp=1\n11 182 -2.6989 -1 imp=1\n{space}"
        ));
        let err = require_written_densities(&text, &g, own)
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("cell 10: '-2'") && !err.contains("cell 11"),
            "{err}"
        );
        // Said outright, or about right for the material (11 is water): a density.
        let (text, g) = parse(&format!(
            "10 182 -2.0 1 -2 imp=1\n11 11 -1 -1 imp=1\n{space}"
        ));
        require_written_densities(&text, &g, own).unwrap();
        // The deck's own numbering: material 1 is water here.
        let (text, g) = parse(&format!("10 1 -1 -1 imp=1\n{space}"));
        require_written_densities(&text, &g, |_| own(11)).unwrap();
    }
}
