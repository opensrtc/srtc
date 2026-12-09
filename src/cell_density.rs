//! The density an MCNP cell card gives its cell.
//!
//! A cell card carries its own density: negative is g/cm³, positive is
//! atoms/(barn·cm). It overrides the material's density (the compendium's, or a
//! `MATERIAL … DENSITY_G_CM3=` card), so one material can appear as a solid
//! part and as a foam in the same deck.

use anyhow::{bail, Result};
use geometry::{CellDensity, Geometry, Region};

use crate::physics::MaterialKind;

/// Largest relative difference between a cell's density and its material's
/// that the 3D Monte Carlo accepts. It transports every material at the
/// material's own density, so a cell outside this band would be run at the
/// wrong density.
pub const MC3D_DENSITY_TOLERANCE: f64 = 5.0e-3;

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

/// Refuse a geometry the 3D Monte Carlo would transport at the wrong density:
/// a cell whose own density differs from its material's by more than
/// [`MC3D_DENSITY_TOLERANCE`].
pub fn require_material_densities(geometry: &Geometry) -> Result<()> {
    let mut wrong = Vec::new();
    for region in &geometry.regions {
        if let Some(line) = mismatch(region)? {
            wrong.push(line);
        }
    }
    if wrong.is_empty() {
        return Ok(());
    }
    bail!(
        "the 3D Monte Carlo transports every material at the material's own density, and \
         these cells ask for a different one:\n  {}\nGive each cell its material's density, \
         or define a material with the density you need. (`srtc raytrace` does use the \
         cell's density.)",
        wrong.join("\n  ")
    )
}

fn mismatch(region: &Region) -> Result<Option<String>> {
    if region.is_void || region.is_world || region.material_id == 0 {
        return Ok(None);
    }
    let (Some(cell), Ok(id)) = (region.density, u16::try_from(region.material_id)) else {
        return Ok(None);
    };
    let Ok(material) = MaterialKind::from_id(id) else {
        return Ok(None);
    };
    let material_rho = material.density_g_cm3();
    let cell_rho = cell_density_g_cm3(Some(cell), material, material_rho)?;
    if (cell_rho / material_rho - 1.0).abs() <= MC3D_DENSITY_TOLERANCE {
        return Ok(None);
    }
    let written = match cell {
        CellDensity::Mass(_) => String::new(),
        CellDensity::Atoms(n) => format!(" (written as {n} atoms/b-cm)"),
    };
    Ok(Some(format!(
        "{}: {cell_rho:.6} g/cm³{written}, but {material} is {material_rho:.6} g/cm³",
        region.name.replace('_', " ")
    )))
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
    fn the_3d_engine_accepts_a_cell_at_its_materials_density() {
        require_material_densities(&deck("-2.6989")).unwrap();
        require_material_densities(&deck("-2.70")).unwrap();
        require_material_densities(&deck("0.060238")).unwrap();
    }

    #[test]
    fn the_3d_engine_refuses_a_cell_at_another_density() {
        let err = require_material_densities(&deck("-1.0"))
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("cell 10") && err.contains("1.000000 g/cm³"),
            "{err}"
        );
        // A positive entry is an atom density: 0.12 atoms/b-cm is twice solid.
        let err = require_material_densities(&deck("0.12"))
            .unwrap_err()
            .to_string();
        assert!(err.contains("atoms/b-cm"), "{err}");
    }
}
