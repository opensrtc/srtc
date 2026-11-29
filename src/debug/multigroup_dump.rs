use std::fs::File;
use std::io::Write;
use std::path::Path;

use anyhow::{Context, Result};

use crate::adjoint::MultigroupData;
use srtc_data::MultigroupMatrices;

pub fn write_multigroup_cross_sections(
    mg: &MultigroupData,
    material_ids: &[u16],
    debug_dir: &Path,
) -> Result<()> {
    let out = debug_dir.join("multigroup");
    std::fs::create_dir_all(&out)?;

    for &material_id in material_ids {
        let Some(m) = mg.material(material_id) else {
            eprintln!(
                "srtc debug: no multigroup data for material id {material_id}; skipping dump"
            );
            continue;
        };
        write_block(
            &out,
            m,
            "electron",
            m.electron_base(),
            m.n_e(),
            &m.group_bounds_e,
        )?;
        write_block(
            &out,
            m,
            "photon",
            m.photon_base(),
            m.n_g(),
            &m.group_bounds_g,
        )?;
        write_block(
            &out,
            m,
            "hadron",
            m.hadron_base(),
            m.n_h(),
            &m.group_bounds_hadron,
        )?;
    }
    Ok(())
}

fn write_block(
    out: &Path,
    m: &MultigroupMatrices,
    label: &str,
    base: usize,
    n_groups: usize,
    bounds: &[f64],
) -> Result<()> {
    let mat = m.material_id;
    write_matrix_file(
        &out.join(format!("material_{mat}_{label}_forward.csv")),
        m,
        base,
        n_groups,
        bounds,
        false,
    )?;
    write_matrix_file(
        &out.join(format!("material_{mat}_{label}_adjoint.csv")),
        m,
        base,
        n_groups,
        bounds,
        true,
    )?;
    Ok(())
}

fn write_matrix_file(
    path: &Path,
    m: &MultigroupMatrices,
    base: usize,
    n_groups: usize,
    bounds: &[f64],
    adjoint: bool,
) -> Result<()> {
    let mut file = File::create(path).with_context(|| format!("creating {}", path.display()))?;
    writeln!(
        file,
        "group,e_low_mev,e_high_mev,sigma_total_cm2_g,sigma_transport_cm2_g,transfer_l0_out,transfer_l1_out"
    )?;
    for g in 0..n_groups {
        let idx = base + g;
        let lo = bounds[g + 1] / 1.0e6;
        let hi = bounds[g] / 1.0e6;
        let l0 = transfer_row_sum(m, idx, 0, adjoint);
        let l1 = if m.l_max >= 1 {
            transfer_row_sum(m, idx, 1, adjoint)
        } else {
            0.0
        };
        writeln!(
            file,
            "{g},{lo:.6e},{hi:.6e},{:.6e},{:.6e},{l0:.6e},{l1:.6e}",
            m.sigma_total[idx], m.sigma_transport[idx],
        )?;
    }
    Ok(())
}

fn transfer_row_sum(m: &MultigroupMatrices, from: usize, l: usize, adjoint: bool) -> f64 {
    let mut sum = 0.0;
    for to in 0..m.n_total {
        sum += if adjoint {
            m.adjoint(l, from, to)
        } else {
            m.forward(l, from, to)
        };
    }
    sum
}
