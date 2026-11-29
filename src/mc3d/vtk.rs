//! VTK ImageData (`.vti`) writer for Cartesian mesh tallies.
//!
//! ImageData is the natural VTK type for a uniform grid: ParaView derives every
//! voxel position from `Origin` + `Spacing` + `WholeExtent`, so only the values
//! are written. Scores live in `CellData` (not `PointData`) because a mesh tally
//! is a cell average, not a nodal sample — putting them in `PointData` would
//! make ParaView interpolate between voxel centres and quietly smooth the map.
//!
//! `WholeExtent` counts **points**, so an `nx × ny × nz` voxel mesh spans
//! `0..nx` in each axis: one more point than cells per axis.
//!
//! Written as ASCII rather than base64/appended-binary: it is diffable, it makes
//! the format checkable in a unit test without a VTK dependency, and a mesh
//! large enough for the size to matter wants a different container anyway. No
//! crate dependency — the format is a handful of tags.

use std::fmt::Write as _;
use std::path::Path;

use super::mesh_tally::{MeshScore, MeshTally};

/// One named per-voxel array.
pub struct VtkArray<'a> {
    pub name: &'a str,
    pub values: &'a [f64],
}

/// Serialize a uniform grid to VTK ImageData XML.
///
/// `bins` is the voxel count per axis; `values` in each array must have
/// `bins[0]*bins[1]*bins[2]` entries in x-fastest, then y, then z order — the
/// order VTK expects and the order [`MeshTally`] accumulates in.
pub fn image_data_xml(
    origin: [f64; 3],
    spacing: [f64; 3],
    bins: [usize; 3],
    arrays: &[VtkArray<'_>],
) -> anyhow::Result<String> {
    let n = bins[0] * bins[1] * bins[2];
    for a in arrays {
        if a.values.len() != n {
            anyhow::bail!(
                "VTK array '{}' has {} values but the mesh has {n} voxels",
                a.name,
                a.values.len()
            );
        }
    }

    let mut s = String::new();
    writeln!(s, r#"<?xml version="1.0"?>"#)?;
    writeln!(
        s,
        r#"<VTKFile type="ImageData" version="1.0" byte_order="LittleEndian">"#
    )?;
    // WholeExtent is in POINTS, so nx cells span 0..nx.
    writeln!(
        s,
        r#"  <ImageData WholeExtent="0 {} 0 {} 0 {}" Origin="{} {} {}" Spacing="{} {} {}">"#,
        bins[0],
        bins[1],
        bins[2],
        origin[0],
        origin[1],
        origin[2],
        spacing[0],
        spacing[1],
        spacing[2]
    )?;
    writeln!(
        s,
        r#"    <Piece Extent="0 {} 0 {} 0 {}">"#,
        bins[0], bins[1], bins[2]
    )?;
    let scalars = arrays.first().map(|a| a.name).unwrap_or("");
    writeln!(s, r#"      <CellData Scalars="{scalars}">"#)?;
    for a in arrays {
        writeln!(
            s,
            r#"        <DataArray type="Float64" Name="{}" format="ascii">"#,
            a.name
        )?;
        // Wrap so the file stays readable and diffable.
        for chunk in a.values.chunks(6) {
            s.push_str("          ");
            for (i, v) in chunk.iter().enumerate() {
                if i > 0 {
                    s.push(' ');
                }
                write!(s, "{v:.6e}")?;
            }
            s.push('\n');
        }
        writeln!(s, "        </DataArray>")?;
    }
    writeln!(s, "      </CellData>")?;
    writeln!(s, "    </Piece>")?;
    writeln!(s, "  </ImageData>")?;
    writeln!(s, "</VTKFile>")?;
    Ok(s)
}

/// Write a mesh tally to `<dir>/<name>.vti`, one array per requested score plus
/// its relative error. Returns the path written.
pub fn write_mesh_tally(dir: &Path, tally: &MeshTally) -> anyhow::Result<std::path::PathBuf> {
    std::fs::create_dir_all(dir)
        .map_err(|e| anyhow::anyhow!("creating VTK output dir {}: {e}", dir.display()))?;

    // Own the buffers so the borrowed VtkArray slices outlive the call.
    let mut owned: Vec<(String, Vec<f64>)> = Vec::new();
    for score in &tally.scores {
        let (mean, rel_err) = tally.per_source(*score);
        let base = match score {
            MeshScore::Flux => "flux_per_source",
            MeshScore::Dose => "dose_per_source",
        };
        owned.push((base.to_string(), mean));
        owned.push((format!("{base}_rel_err"), rel_err));
    }
    let arrays: Vec<VtkArray<'_>> = owned
        .iter()
        .map(|(name, values)| VtkArray {
            name: name.as_str(),
            values,
        })
        .collect();

    let xml = image_data_xml(tally.origin, tally.spacing, tally.bins, &arrays)?;
    let path = dir.join(format!("{}.vti", tally.name));
    std::fs::write(&path, xml).map_err(|e| anyhow::anyhow!("writing {}: {e}", path.display()))?;
    Ok(path)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn image_data_has_point_extents_and_cell_arrays() {
        let v = vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0];
        let xml = image_data_xml(
            [-1.0, -2.0, -3.0],
            [0.5, 0.5, 0.5],
            [2, 2, 2],
            &[VtkArray {
                name: "flux",
                values: &v,
            }],
        )
        .expect("xml");

        // 2 cells per axis ⇒ extent 0..2 in POINTS.
        assert!(xml.contains(r#"WholeExtent="0 2 0 2 0 2""#), "{xml}");
        assert!(xml.contains(r#"Origin="-1 -2 -3""#), "{xml}");
        assert!(xml.contains(r#"Spacing="0.5 0.5 0.5""#), "{xml}");
        // Cell data, not point data — a tally is a cell average.
        assert!(xml.contains(r#"<CellData Scalars="flux">"#), "{xml}");
        assert!(!xml.contains("<PointData"), "{xml}");
        assert!(xml.contains(r#"Name="flux""#), "{xml}");
        assert!(xml.contains("8.000000e0"), "{xml}");
    }

    #[test]
    fn array_length_mismatch_is_rejected() {
        let v = vec![1.0, 2.0];
        let err = image_data_xml(
            [0.0; 3],
            [1.0; 3],
            [2, 2, 2],
            &[VtkArray {
                name: "f",
                values: &v,
            }],
        )
        .unwrap_err()
        .to_string();
        assert!(
            err.contains("2 values") && err.contains("8 voxels"),
            "{err}"
        );
    }

    /// The file must be well-formed XML; ParaView will not open it otherwise.
    #[test]
    fn output_is_well_formed_xml() {
        let v: Vec<f64> = (0..27).map(|i| i as f64).collect();
        let xml = image_data_xml(
            [0.0; 3],
            [1.0; 3],
            [3, 3, 3],
            &[
                VtkArray {
                    name: "flux_per_source",
                    values: &v,
                },
                VtkArray {
                    name: "flux_per_source_rel_err",
                    values: &v,
                },
            ],
        )
        .expect("xml");
        // Tag balance is a cheap proxy for well-formedness without an XML dep.
        for tag in ["VTKFile", "ImageData", "Piece", "CellData"] {
            assert_eq!(
                xml.matches(&format!("<{tag}")).count(),
                xml.matches(&format!("</{tag}>")).count(),
                "unbalanced <{tag}> in:\n{xml}"
            );
        }
        assert_eq!(xml.matches("<DataArray").count(), 2);
        assert_eq!(xml.matches("</DataArray>").count(), 2);
    }
}
