//! `MultigroupWriter`: the streaming writer the library build uses, and its
//! `copy_from` merge path (HDF5 object copy, chunks as stored). Both must give a
//! file that reads back exactly as the all-at-once writer's does — the build
//! relies on that to carry materials into a rebuilt library without decoding
//! them. Synthetic matrices, so no evaluated data is needed.

use srtc_data::hdf5::{read_multigroup_coupled, write_multigroup_coupled, MultigroupWriter};
use srtc_data::types::MultigroupMatrices;

fn material(id: u16, seed: f64) -> MultigroupMatrices {
    let (n_e, n_g, n_h) = (3usize, 2usize, 2usize);
    let bounds = |n: usize, top: f64| {
        (0..=n)
            .map(|i| top / 10f64.powi(i as i32))
            .collect::<Vec<_>>()
    };
    let n_total = n_e + n_g + 6 * n_h; // e | γ | p | n | α | ³He | d | t
    let l_max = 1;
    let t_forward: Vec<f64> = (0..(l_max + 1) * n_total * n_total)
        .map(|k| {
            if k % 7 == 0 {
                seed + k as f64 * 1e-3
            } else {
                0.0
            }
        })
        .collect();
    MultigroupMatrices {
        material_id: id,
        l_max,
        n_total,
        group_bounds_e: bounds(n_e, 1e7),
        group_bounds_g: bounds(n_g, 1e7),
        group_bounds_hadron: bounds(n_h, 1e8),
        group_bounds_neutron: bounds(n_h, 1e8),
        group_bounds_alpha: bounds(n_h, 4e8),
        group_bounds_he3: bounds(n_h, 3e8),
        group_bounds_deuteron: bounds(n_h, 2e8),
        group_bounds_triton: bounds(n_h, 3e8),
        schema_version: srtc_data::types::MULTIGROUP_SCHEMA_VERSION,
        t_forward,
        t_adjoint: Vec::new(),
        sigma_total: (0..n_total).map(|g| seed + g as f64).collect(),
        sigma_transport: (0..n_total).map(|g| seed + 0.5 * g as f64).collect(),
        annihilation_gamma: vec![seed * 2.0; n_g],
        nuclear_local_mev: vec![0.25; n_h],
        proton_near: vec![seed; 4 * n_h],
        photoelectric_binding: vec![seed * 3.0; n_g],
        fluorescence_gamma: vec![0.0, 1.0, seed],
        neutron_fine_total: vec![1.0, seed],
    }
}

/// Every field, by name, so that one added later is compared too.
fn same(what: &str, a: &[MultigroupMatrices], b: &[MultigroupMatrices]) {
    assert_eq!(a.len(), b.len(), "{what}");
    for (x, y) in a.iter().zip(b) {
        let (x, y) = (
            serde_json::to_value(x).unwrap(),
            serde_json::to_value(y).unwrap(),
        );
        let (x, y) = (x.as_object().unwrap(), y.as_object().unwrap());
        assert_eq!(x.len(), y.len());
        for (field, value) in x {
            assert_eq!(
                value, &y[field],
                "{what}: material {}, {field}",
                x["material_id"]
            );
        }
    }
}

#[test]
fn streamed_and_copied_materials_read_back_as_the_batch_writer_writes_them() {
    let dir = tempfile::tempdir().unwrap();
    let all = vec![material(1, 1.0), material(5, 2.0), material(9, 3.0)];

    let reference = dir.path().join("reference.h5");
    write_multigroup_coupled(&reference, &all).unwrap();
    let expected = read_multigroup_coupled(&reference).unwrap();
    // The reader fills `t_adjoint` itself: the transpose of `t_forward`.
    let mut complete = all.clone();
    for m in &mut complete {
        let n = m.n_total;
        m.t_adjoint = (0..m.t_forward.len())
            .map(|k| {
                let (l, from, to) = (k / (n * n), k / n % n, k % n);
                m.t_forward[l * n * n + to * n + from]
            })
            .collect();
    }
    same("batch writer", &expected, &complete);

    // Build one material, carry the other two over from the reference file.
    let merged = dir.path().join("merged.h5");
    {
        let w = MultigroupWriter::create(&merged).unwrap();
        w.write(&all[1]).unwrap();
        assert_eq!(w.copy_from(&reference, &[1, 9]).unwrap(), vec![1, 9]);
    }
    same(
        "streamed and copied",
        &read_multigroup_coupled(&merged).unwrap(),
        &expected,
    );

    // A material the source does not hold is an error, never a silent gap.
    let w = MultigroupWriter::create(&dir.path().join("bad.h5")).unwrap();
    let err = w.copy_from(&reference, &[2]).unwrap_err();
    assert!(format!("{err:#}").contains("material 2"), "{err:#}");
}
