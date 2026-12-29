//! The density an MCNP cell card gives its cell.
//!
//! A cell card carries its own density: negative is g/cm³, positive is
//! atoms/(barn·cm). It overrides the material's density (the compendium's, or a
//! `MATERIAL … DENSITY_G_CM3=` card), so one material can appear as a solid
//! part and as a foam in the same deck.

use anyhow::{bail, Result};
use geometry::{CellDensity, Geometry};

use crate::physics::MaterialKind;

/// Mass density [g/cm³] of a cell of `material`: the cell card's when it has
/// one, otherwise `material_g_cm3`.
pub fn cell_density_g_cm3(
    cell: Option<CellDensity>,
    material: MaterialKind,
    material_g_cm3: f64,
) -> Result<f64> {
    let Some(cell) = cell else {
        return Ok(material_g_cm3);
    };
    // The compendium's atom densities are those of the compendium's own mass
    // density, so an atom density scales from that pair.
    match cell.mass_g_cm3(material.density_g_cm3(), material.atom_density_atoms_b_cm()) {
        Some(rho) => Ok(rho),
        None => bail!(
            "material {material} has no composition to convert an atom density of {} \
             atoms/b-cm with; give the cell a mass density (a negative number, in g/cm³)",
            cell.card_value()
        ),
    }
}

/// Give every cell whose card has its own density a material of that density
/// ([`MaterialKind::at_density`]), so the 3D Monte Carlo transports it, and
/// scores in it, at the density of the deck. Call it once the library has been
/// checked and loaded: that goes by the materials' own ids.
pub fn apply_cell_densities(geometry: &mut Geometry) -> Result<()> {
    for region in &mut geometry.regions {
        if region.is_void || region.is_world || region.material_id == 0 {
            continue;
        }
        let Some(material) = u16::try_from(region.material_id)
            .ok()
            .and_then(|id| MaterialKind::from_id(id).ok())
        else {
            continue;
        };
        let rho = cell_density_g_cm3(region.density, material, material.density_g_cm3())?;
        region.material_id = usize::from(material.at_density(rho)?.id());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const AL: &str = "1 SO 1\n2 SO 2\n";

    fn deck(density: &str) -> Geometry {
        let id = MaterialKind::Al.id();
        geometry::parse_geometry(&format!(
            "10 {id} {density} -1 imp=1.0\n20 0 1 -2 imp=1.0\n30 0 2 imp=0.0\n{AL}"
        ))
        .unwrap()
    }

    #[test]
    fn a_negative_entry_is_a_mass_density() {
        let g = deck("-1.25");
        let rho = cell_density_g_cm3(g.regions[0].density, MaterialKind::Al, 2.6989).unwrap();
        assert_eq!(rho, 1.25);
    }

    #[test]
    fn a_positive_entry_is_an_atom_density() {
        // Aluminium: 2.6989 g/cm³ × 0.602214 / 26.9815 g/mol = 0.060238 atoms/b-cm.
        let g = deck("0.060238");
        let rho = cell_density_g_cm3(g.regions[0].density, MaterialKind::Al, 2.6989).unwrap();
        assert!((rho / 2.6989 - 1.0).abs() < 1e-4, "{rho}");
        // Half the atoms, half the mass.
        let g = deck("0.030119");
        let rho = cell_density_g_cm3(g.regions[0].density, MaterialKind::Al, 2.6989).unwrap();
        assert!((rho / 1.34945 - 1.0).abs() < 1e-4, "{rho}");
    }

    #[test]
    fn a_cell_without_a_density_is_at_its_materials() {
        assert_eq!(
            cell_density_g_cm3(None, MaterialKind::Al, 2.5).unwrap(),
            2.5
        );
    }

    #[test]
    fn a_cell_gets_a_material_of_its_own_density() {
        let id = MaterialKind::Al.id() as usize;
        let mut solid = deck("-2.6989");
        apply_cell_densities(&mut solid).unwrap();
        assert_eq!(solid.regions[0].material_id, id);

        let mut foam = deck("-1.0");
        apply_cell_densities(&mut foam).unwrap();
        let kind = MaterialKind::from_id(foam.regions[0].material_id as u16).unwrap();
        assert_eq!(
            (kind.density_g_cm3(), kind.library()),
            (1.0, MaterialKind::Al)
        );
        assert_eq!(kind.to_string(), "Al");
        let atoms = kind.atom_density_atoms_b_cm() / MaterialKind::Al.atom_density_atoms_b_cm();
        assert!((atoms * 2.6989 - 1.0).abs() < 1e-9, "{atoms}");
        // Void stays void, and a second deck reuses the variant.
        assert_eq!(foam.regions[1].material_id, 0);
        let mut again = deck("-1.0");
        apply_cell_densities(&mut again).unwrap();
        assert_eq!(again.regions[0].material_id, foam.regions[0].material_id);
    }
}
