//! GDML export (docs/STEP_IMPORT_PLAN.md §6): one `<tessellated>` solid per
//! prototype part, one `<physvol>` per assembly instance, inside a
//! `G4_Galactic` world box. Geant4 loads the result directly
//! (`G4GDMLParser`); materials are referenced by NIST name (`G4_Al`, …) which
//! the Geant4 reader resolves from its database — no `<materials>` section
//! needed.
//!
//! Lengths are emitted in mm (Geant4-native); artifacts are cm, so ×10.

use std::collections::HashMap;
use std::fmt::Write as _;
use std::path::Path;

use anyhow::{anyhow, bail, Context, Result};

use crate::artifact::{self, InstanceRecord};
use crate::mesh::IndexedMesh;

pub struct GdmlOptions {
    /// Part id or part name → NIST material name (e.g. `plate` → `G4_Al`).
    pub materials: HashMap<String, String>,
    pub default_material: String,
    /// World box margin as a fraction of the model extent per axis.
    pub world_margin_frac: f64,
}

impl Default for GdmlOptions {
    fn default() -> Self {
        GdmlOptions {
            materials: HashMap::new(),
            default_material: "G4_Al".to_string(),
            world_margin_frac: 0.2,
        }
    }
}

/// GDML names must be XML NCNames; keep them boring and unique.
fn xml_name(raw: &str, taken: &mut HashMap<String, usize>) -> String {
    let mut base: String = raw
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '_' || c == '-' {
                c
            } else {
                '_'
            }
        })
        .collect();
    if base.is_empty() || base.starts_with(|c: char| c.is_ascii_digit() || c == '-') {
        base.insert(0, 'n');
    }
    let n = taken.entry(base.clone()).or_insert(0);
    *n += 1;
    if *n == 1 {
        base
    } else {
        format!("{base}_{n}")
    }
}

fn fmt_mm(v_cm: f64) -> String {
    // mm with enough digits to round-trip f32-scale tessellations exactly.
    format!("{:.9}", v_cm * 10.0)
        .trim_end_matches('0')
        .trim_end_matches('.')
        .to_string()
}

/// Boundary-edge count (quick closedness check for the export warning).
fn boundary_edges(mesh: &IndexedMesh) -> usize {
    let mut edges: HashMap<(u32, u32), u32> = HashMap::new();
    for t in &mesh.triangles {
        for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            *edges.entry((a.min(b), a.max(b))).or_default() += 1;
        }
    }
    edges.values().filter(|&&n| n != 2).count()
}

/// Extract GDML rotation angles (degrees) for an active child→parent rotation
/// `r` (row-major 3x3).
///
/// Convention chain: the Geant4 GDML reader builds `Rg` by
/// `rotateX(x); rotateY(y); rotateZ(z)` (CLHEP: `Rg = Rz·Ry·Rx`) and places
/// the daughter with `G4Transform3D(Rg.inverse(), position)`, i.e.
/// `p_mother = Rg⁻¹·p_daughter + t`. We need `Rg⁻¹ = R`, so decompose
/// `M = Rᵀ = Rz(c)·Ry(b)·Rx(a)`.
pub fn rotation_to_gdml_deg(r: [[f64; 3]; 3]) -> [f64; 3] {
    // M = transpose(r)
    let m = |i: usize, j: usize| r[j][i];
    let sy = -m(2, 0);
    let b = sy.clamp(-1.0, 1.0).asin();
    let (a, c) = if sy.abs() < 1.0 - 1e-12 {
        (m(2, 1).atan2(m(2, 2)), m(1, 0).atan2(m(0, 0)))
    } else {
        // Gimbal lock: fold everything into a.
        ((-m(1, 2)).atan2(m(1, 1)), 0.0)
    };
    [a.to_degrees(), b.to_degrees(), c.to_degrees()]
}

fn rows_to_mat(t: &[f64; 12]) -> ([[f64; 3]; 3], [f64; 3]) {
    (
        [[t[0], t[1], t[2]], [t[4], t[5], t[6]], [t[8], t[9], t[10]]],
        [t[3], t[7], t[11]],
    )
}

fn is_identity(m: [[f64; 3]; 3]) -> bool {
    let mut d = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            d += (m[i][j] - if i == j { 1.0 } else { 0.0 }).abs();
        }
    }
    d < 1e-12
}

/// Loaded artifact ready to export: parts (id, name, mesh) + instances.
pub struct Exportable {
    pub parts: Vec<(String, String, IndexedMesh)>,
    pub instances: Vec<InstanceRecord>,
    /// Whether `instances` is the artifact's own `/instances` table. False for
    /// a flat artifact, whose instances are made up here (one per part, in
    /// place) and cannot be selected by index in the artifact.
    pub placed: bool,
}

/// Read an artifact dir (or a `geometry.h5` path). Flat artifacts (no
/// `/instances`) synthesize one identity instance per part.
pub fn load(input: &Path) -> Result<Exportable> {
    let h5 = if input.is_dir() {
        input.join("geometry.h5")
    } else {
        input.to_path_buf()
    };
    let parts =
        artifact::read_geometry_h5(&h5).with_context(|| format!("reading {}", h5.display()))?;
    if parts.is_empty() {
        bail!("{} holds no parts", h5.display());
    }
    let mut instances = artifact::read_instances(&h5)?;
    let placed = !instances.is_empty();
    if !placed {
        instances = (0..parts.len())
            .map(|i| InstanceRecord {
                path: parts[i].1.clone(),
                prototype: i as u32,
                transform: [
                    1.0, 0.0, 0.0, 0.0, //
                    0.0, 1.0, 0.0, 0.0, //
                    0.0, 0.0, 1.0, 0.0,
                ],
                // Synthesised identity placement for a non-assembly artifact:
                // there is no CAD hierarchy above these parts to record.
                chain: Vec::new(),
            })
            .collect();
    }
    Ok(Exportable {
        parts,
        instances,
        placed,
    })
}

/// Write a single self-contained GDML file. Returns per-part warnings.
pub fn export_gdml(exp: &Exportable, opts: &GdmlOptions, out: &Path) -> Result<Vec<String>> {
    let mut warnings = Vec::new();
    let mut taken = HashMap::new();

    // Stable names: solids/volumes per prototype, keyed by part id.
    let names: Vec<String> = exp
        .parts
        .iter()
        .map(|(_, name, _)| xml_name(name, &mut taken))
        .collect();

    let material_for = |id: &str, name: &str| -> String {
        opts.materials
            .get(id)
            .or_else(|| opts.materials.get(name))
            .unwrap_or(&opts.default_material)
            .clone()
    };

    // World AABB over transformed instances (cm).
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for inst in &exp.instances {
        let (r, t) = rows_to_mat(&inst.transform);
        let mesh = &exp.parts[inst.prototype as usize].2;
        for v in &mesh.vertices {
            for k in 0..3 {
                let p = r[k][0] * v[0] + r[k][1] * v[1] + r[k][2] * v[2] + t[k];
                lo[k] = lo[k].min(p);
                hi[k] = hi[k].max(p);
            }
        }
    }
    if !lo.iter().chain(hi.iter()).all(|v| v.is_finite()) {
        bail!("cannot bound the model (no vertices?)");
    }
    let center = [
        0.5 * (lo[0] + hi[0]),
        0.5 * (lo[1] + hi[1]),
        0.5 * (lo[2] + hi[2]),
    ];
    let extent: Vec<f64> = (0..3)
        .map(|k| (hi[k] - lo[k]).max(1e-3) * (1.0 + 2.0 * opts.world_margin_frac))
        .collect();

    let mut s = String::new();
    writeln!(
        s,
        r#"<?xml version="1.0" encoding="UTF-8" standalone="no" ?>"#
    )?;
    writeln!(
        s,
        r#"<gdml xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" xsi:noNamespaceSchemaLocation="http://service-spi.web.cern.ch/service-spi/app/releases/GDML/schema/gdml.xsd">"#
    )?;

    // <define>: tessellation vertices, one position per welded vertex.
    writeln!(s, "  <define>")?;
    for ((_, _, mesh), name) in exp.parts.iter().zip(&names) {
        for (i, v) in mesh.vertices.iter().enumerate() {
            writeln!(
                s,
                r#"    <position name="{name}_v{i}" unit="mm" x="{}" y="{}" z="{}"/>"#,
                fmt_mm(v[0]),
                fmt_mm(v[1]),
                fmt_mm(v[2]),
            )?;
        }
    }
    writeln!(s, "  </define>")?;

    // <solids>: tessellated prototypes + world box.
    writeln!(s, "  <solids>")?;
    for ((id, pname, mesh), name) in exp.parts.iter().zip(&names) {
        let open = boundary_edges(mesh);
        if open > 0 {
            warnings.push(format!(
                "part {id} ('{pname}') is not closed ({open} defect edges); \
                 G4TessellatedSolid may reject or mistrack it — consider repairing or --degraded bbox at import"
            ));
        }
        writeln!(s, r#"    <tessellated name="{name}_solid">"#)?;
        for t in &mesh.triangles {
            writeln!(
                s,
                r#"      <triangular vertex1="{name}_v{}" vertex2="{name}_v{}" vertex3="{name}_v{}" type="ABSOLUTE"/>"#,
                t[0], t[1], t[2],
            )?;
        }
        writeln!(s, "    </tessellated>")?;
    }
    writeln!(
        s,
        r#"    <box name="world_solid" x="{}" y="{}" z="{}" lunit="mm"/>"#,
        fmt_mm(extent[0]),
        fmt_mm(extent[1]),
        fmt_mm(extent[2]),
    )?;
    writeln!(s, "  </solids>")?;

    // <structure>: logical volume per prototype, then the world with physvols.
    writeln!(s, "  <structure>")?;
    for ((id, pname, _), name) in exp.parts.iter().zip(&names) {
        writeln!(s, r#"    <volume name="{name}_log">"#)?;
        writeln!(
            s,
            r#"      <materialref ref="{}"/>"#,
            material_for(id, pname)
        )?;
        writeln!(s, r#"      <solidref ref="{name}_solid"/>"#)?;
        writeln!(s, "    </volume>")?;
    }
    writeln!(s, r#"    <volume name="world_log">"#)?;
    writeln!(s, r#"      <materialref ref="G4_Galactic"/>"#)?;
    writeln!(s, r#"      <solidref ref="world_solid"/>"#)?;
    for (k, inst) in exp.instances.iter().enumerate() {
        let (r, t) = rows_to_mat(&inst.transform);
        let name = xml_name(&format!("{}_{k}", inst.path), &mut taken);
        writeln!(s, r#"      <physvol name="{name}">"#)?;
        writeln!(
            s,
            r#"        <volumeref ref="{}_log"/>"#,
            names[inst.prototype as usize]
        )?;
        // Positions are relative to the world center (world solid is centered).
        writeln!(
            s,
            r#"        <position unit="mm" x="{}" y="{}" z="{}"/>"#,
            fmt_mm(t[0] - center[0]),
            fmt_mm(t[1] - center[1]),
            fmt_mm(t[2] - center[2]),
        )?;
        if !is_identity(r) {
            let [ax, ay, az] = rotation_to_gdml_deg(r);
            writeln!(
                s,
                r#"        <rotation unit="deg" x="{ax:.9}" y="{ay:.9}" z="{az:.9}"/>"#
            )?;
        }
        writeln!(s, "      </physvol>")?;
    }
    writeln!(s, "    </volume>")?;
    writeln!(s, "  </structure>")?;
    writeln!(s, r#"  <setup name="Default" version="1.0">"#)?;
    writeln!(s, r#"    <world ref="world_log"/>"#)?;
    writeln!(s, "  </setup>")?;
    writeln!(s, "</gdml>")?;

    std::fs::write(out, &s).with_context(|| format!("writing {}", out.display()))?;
    Ok(warnings)
}

/// Binary STL per part (mm), for Geant4's CADMesh path and general interchange.
pub fn export_stl_bundle(exp: &Exportable, out_dir: &Path) -> Result<Vec<String>> {
    std::fs::create_dir_all(out_dir)?;
    let mut written = Vec::new();
    let mut taken = HashMap::new();
    for (id, name, mesh) in &exp.parts {
        let fname = format!("{}_{}.stl", id, xml_name(name, &mut taken));
        let path = out_dir.join(&fname);
        let mut buf: Vec<u8> = Vec::with_capacity(84 + 50 * mesh.triangles.len());
        let mut header = [0u8; 80];
        let tag = format!("srtc-cad {} ({name}) mm", id);
        header[..tag.len().min(80)].copy_from_slice(&tag.as_bytes()[..tag.len().min(80)]);
        buf.extend_from_slice(&header);
        buf.extend_from_slice(&(mesh.triangles.len() as u32).to_le_bytes());
        for t in &mesh.triangles {
            let (a, b, c) = (
                mesh.vertices[t[0] as usize],
                mesh.vertices[t[1] as usize],
                mesh.vertices[t[2] as usize],
            );
            let e1 = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
            let e2 = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
            let mut n = [
                e1[1] * e2[2] - e1[2] * e2[1],
                e1[2] * e2[0] - e1[0] * e2[2],
                e1[0] * e2[1] - e1[1] * e2[0],
            ];
            let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            if len > 0.0 {
                n = [n[0] / len, n[1] / len, n[2] / len];
            }
            for v in n {
                buf.extend_from_slice(&(v as f32).to_le_bytes());
            }
            for p in [a, b, c] {
                for v in p {
                    buf.extend_from_slice(&((v * 10.0) as f32).to_le_bytes());
                }
            }
            buf.extend_from_slice(&0u16.to_le_bytes());
        }
        std::fs::write(&path, &buf).with_context(|| format!("writing {}", path.display()))?;
        written.push(fname);
    }
    Ok(written)
}

pub fn parse_material_flag(flag: &str) -> Result<(String, String)> {
    flag.split_once('=')
        .map(|(k, v)| (k.to_string(), v.to_string()))
        .ok_or_else(|| anyhow!("--material expects <part-id-or-name>=<G4 material>, got '{flag}'"))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mat_mul(a: [[f64; 3]; 3], b: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
        let mut out = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    out[i][j] += a[i][k] * b[k][j];
                }
            }
        }
        out
    }

    fn rx(a: f64) -> [[f64; 3]; 3] {
        let (s, c) = a.sin_cos();
        [[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]]
    }
    fn ry(a: f64) -> [[f64; 3]; 3] {
        let (s, c) = a.sin_cos();
        [[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]]
    }
    fn rz(a: f64) -> [[f64; 3]; 3] {
        let (s, c) = a.sin_cos();
        [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]]
    }

    /// Reader-side reconstruction: Rg = Rz(c)·Ry(b)·Rx(a); placement uses Rg⁻¹.
    fn reader_matrix(angles_deg: [f64; 3]) -> [[f64; 3]; 3] {
        let [a, b, c] = angles_deg.map(f64::to_radians);
        let rg = mat_mul(rz(c), mat_mul(ry(b), rx(a)));
        // transpose = inverse for rotations
        let mut inv = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                inv[i][j] = rg[j][i];
            }
        }
        inv
    }

    #[test]
    fn rotation_roundtrips_through_gdml_convention() {
        // A batch of arbitrary rotations, including axis-aligned and near-gimbal.
        let cases: Vec<[[f64; 3]; 3]> = vec![
            rx(0.3),
            ry(-1.2),
            rz(2.9),
            mat_mul(rz(0.7), mat_mul(ry(0.4), rx(-1.1))),
            mat_mul(rx(1.9), mat_mul(rz(-0.6), ry(0.2))),
            ry(std::f64::consts::FRAC_PI_2), // gimbal
        ];
        for r in cases {
            let angles = rotation_to_gdml_deg(r);
            let back = reader_matrix(angles);
            for i in 0..3 {
                for j in 0..3 {
                    assert!(
                        (back[i][j] - r[i][j]).abs() < 1e-9,
                        "mismatch at [{i}][{j}]: {back:?} vs {r:?} (angles {angles:?})"
                    );
                }
            }
        }
    }

    #[test]
    fn xml_names_are_sane_and_unique() {
        let mut taken = HashMap::new();
        assert_eq!(xml_name("l-bracket", &mut taken), "l-bracket");
        assert_eq!(xml_name("l-bracket", &mut taken), "l-bracket_2");
        assert_eq!(
            xml_name("as1/rod assembly/rod", &mut taken),
            "as1_rod_assembly_rod"
        );
        assert_eq!(xml_name("0weird", &mut taken), "n0weird");
    }
}
