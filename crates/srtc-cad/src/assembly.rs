//! Assembly structure from a Part-21 index (docs/STEP_IMPORT_PLAN.md §3).
//!
//! Builds the product tree (PRODUCT_DEFINITION nodes, NEXT_ASSEMBLY_USAGE_
//! OCCURRENCE edges with per-occurrence rigid transforms), flattens it into
//! leaf-part instances, and extracts self-contained per-part STEP files by
//! taking the reference closure of each leaf's SHAPE_DEFINITION_REPRESENTATION.

use std::collections::{HashMap, HashSet, VecDeque};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::{anyhow, bail, Context, Result};
use glam::{DMat3, DVec3};

use crate::part21::{parse_record, parse_simple, read_record, Part21Index, Value};

/// Rigid placement: `p_parent = rot * p_child + trans`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Placement {
    pub rot: DMat3,
    pub trans: DVec3,
}

impl Placement {
    pub const IDENTITY: Placement = Placement {
        rot: DMat3::IDENTITY,
        trans: DVec3::ZERO,
    };

    pub fn compose(&self, child: &Placement) -> Placement {
        Placement {
            rot: self.rot * child.rot,
            trans: self.rot * child.trans + self.trans,
        }
    }

    pub fn inverse(&self) -> Placement {
        let inv = self.rot.transpose(); // rigid: R⁻¹ = Rᵀ
        Placement {
            rot: inv,
            trans: -(inv * self.trans),
        }
    }

    /// Row-major 3x4 `[r00 r01 r02 tx | r10 … ty | r20 … tz]`.
    pub fn to_rows_3x4(&self) -> [f64; 12] {
        let c = [self.rot.x_axis, self.rot.y_axis, self.rot.z_axis];
        [
            c[0].x,
            c[1].x,
            c[2].x,
            self.trans.x,
            c[0].y,
            c[1].y,
            c[2].y,
            self.trans.y,
            c[0].z,
            c[1].z,
            c[2].z,
            self.trans.z,
        ]
    }
}

#[derive(Debug)]
pub struct ProductNode {
    /// PRODUCT_DEFINITION entity id.
    pub pd: u32,
    pub name: String,
    /// SHAPE_DEFINITION_REPRESENTATION for this PD, if any.
    pub sdr: Option<u32>,
    /// Child occurrences: (child PD, occurrence name, transform into this node).
    pub children: Vec<(u32, String, Placement)>,
}

#[derive(Debug)]
pub struct AssemblyGraph {
    pub nodes: HashMap<u32, ProductNode>,
    pub roots: Vec<u32>,
    /// File length unit in cm (1 mm = 0.1).
    pub unit_cm: f64,
}

/// One level of an occurrence's assembly chain: the node's name and the rigid
/// placement it contributes, expressed in ITS PARENT's frame.
///
/// Composing every level in order reproduces [`FlatInstance::transform`]; the
/// invariant is asserted in `chain_composes_back_to_the_flattened_transform`.
#[derive(Debug, Clone)]
pub struct ChainLevel {
    pub name: String,
    pub placement: Placement,
}

/// A flattened leaf-part occurrence. `transform` is in file units; scale
/// translations by [`AssemblyGraph::unit_cm`] when emitting cm artifacts.
#[derive(Debug, Clone)]
pub struct FlatInstance {
    pub proto_pd: u32,
    /// Slash-joined occurrence path, e.g. `as1/rod-assembly/rod`.
    pub path: String,
    pub transform: Placement,
    /// Per-level placements, root first, one entry per component of `path`.
    ///
    /// The viewer shows these as an editable transform chain. Composing them away
    /// into `transform` alone — which is all this struct used to carry — is
    /// irreversible: the sub-assembly a part hangs from, and what that level
    /// contributes, cannot be recovered from the product. Real assemblies nest 5
    /// deep (the Scania 8x4 has 240 occurrences at depth 4 and 37 at depth 5).
    pub chain: Vec<ChainLevel>,
}

pub fn is_assembly(index: &Part21Index) -> bool {
    !index.ids_of("NEXT_ASSEMBLY_USAGE_OCCURRENCE").is_empty()
}

/// Arguments of the single leg named `type_name` in a (possibly complex) record.
fn leg_args(
    file: &mut File,
    index: &Part21Index,
    id: u32,
    type_name: &str,
) -> Result<Option<Vec<Value>>> {
    let span = *index
        .entities
        .get(&id)
        .ok_or_else(|| anyhow!("dangling reference #{id}"))?;
    let record = read_record(file, span)?;
    let legs = parse_record(&record)?;
    Ok(legs
        .into_iter()
        .find(|(n, _)| n == type_name)
        .map(|(_, a)| a))
}

fn simple_args(file: &mut File, index: &Part21Index, id: u32) -> Result<(String, Vec<Value>)> {
    let span = *index
        .entities
        .get(&id)
        .ok_or_else(|| anyhow!("dangling reference #{id}"))?;
    let record = read_record(file, span)?;
    parse_simple(&record)
}

/// CARTESIAN_POINT / DIRECTION → DVec3.
fn vec3_of(file: &mut File, index: &Part21Index, id: u32) -> Result<DVec3> {
    let (_, args) = simple_args(file, index, id)?;
    let Some(Value::List(coords)) = args.get(1) else {
        bail!("entity #{id}: expected coordinate list");
    };
    let mut v = [0.0; 3];
    for (i, c) in coords.iter().take(3).enumerate() {
        v[i] = c
            .as_num()
            .ok_or_else(|| anyhow!("entity #{id}: bad coordinate"))?;
    }
    Ok(DVec3::from_array(v))
}

/// AXIS2_PLACEMENT_3D → placement frame (local → global).
fn a2p3d_frame(file: &mut File, index: &Part21Index, id: u32) -> Result<Placement> {
    let (name, args) = simple_args(file, index, id)?;
    if name != "AXIS2_PLACEMENT_3D" {
        bail!("entity #{id}: expected AXIS2_PLACEMENT_3D, got {name}");
    }
    let loc = match args.get(1).and_then(Value::as_ref_id) {
        Some(p) => vec3_of(file, index, p)?,
        None => DVec3::ZERO,
    };
    let z = match args.get(2).and_then(Value::as_ref_id) {
        Some(d) => vec3_of(file, index, d)?.normalize(),
        None => DVec3::Z,
    };
    let x_hint = match args.get(3).and_then(Value::as_ref_id) {
        Some(d) => vec3_of(file, index, d)?,
        None => {
            // Default reference direction per ISO 10303-42: any direction not
            // parallel to z; conventionally derived from global X.
            if z.x.abs() < 0.9 {
                DVec3::X
            } else {
                DVec3::Y
            }
        }
    };
    let x = (x_hint - z * x_hint.dot(z)).normalize();
    let y = z.cross(x);
    Ok(Placement {
        rot: DMat3::from_cols(x, y, z),
        trans: loc,
    })
}

/// Length unit in cm from the file's unit contexts; defaults to mm (0.1 cm).
fn detect_unit_cm(file: &mut File, index: &Part21Index) -> f64 {
    for &id in index.ids_of("LENGTH_UNIT") {
        let Ok(record) = read_record(file, index.entities[&id]) else {
            continue;
        };
        let Ok(legs) = parse_record(&record) else {
            continue;
        };
        if !legs.iter().any(|(n, _)| n == "LENGTH_UNIT") {
            continue;
        }
        if let Some((_, si)) = legs.iter().find(|(n, _)| n == "SI_UNIT") {
            let prefix = si.first().and_then(|v| match v {
                Value::Enum(e) => Some(e.as_str()),
                _ => None,
            });
            let unit = si.get(1).and_then(|v| match v {
                Value::Enum(e) => Some(e.as_str()),
                _ => None,
            });
            if unit == Some("METRE") {
                return match prefix {
                    Some("MILLI") => 0.1,
                    Some("CENTI") => 1.0,
                    Some("MICRO") => 1.0e-4,
                    None => 100.0,
                    _ => 0.1,
                };
            }
        }
        if let Some((_, cbu)) = legs.iter().find(|(n, _)| n == "CONVERSION_BASED_UNIT") {
            if cbu
                .first()
                .and_then(Value::as_str)
                .is_some_and(|n| n.to_ascii_uppercase().contains("INCH"))
            {
                return 2.54;
            }
        }
    }
    0.1
}

pub fn build(path: &Path, index: &Part21Index) -> Result<AssemblyGraph> {
    let mut file = File::open(path).with_context(|| format!("opening {}", path.display()))?;

    // PRODUCT_DEFINITION → node (name comes from PD → formation → PRODUCT).
    let mut nodes: HashMap<u32, ProductNode> = HashMap::new();
    for &pd in index.ids_of("PRODUCT_DEFINITION") {
        let (kind, args) = simple_args(&mut file, index, pd)?;
        if kind != "PRODUCT_DEFINITION" {
            continue; // e.g. PRODUCT_DEFINITION_CONTEXT matched by watch prefix — not possible with exact match, defensive
        }
        let name = args
            .get(2)
            .and_then(Value::as_ref_id)
            .and_then(|formation| simple_args(&mut file, index, formation).ok())
            .and_then(|(_, fargs)| fargs.get(2).and_then(Value::as_ref_id))
            .and_then(|product| simple_args(&mut file, index, product).ok())
            .and_then(|(_, pargs)| pargs.first().and_then(|v| v.as_str().map(str::to_owned)))
            .unwrap_or_else(|| format!("pd_{pd}"));
        nodes.insert(
            pd,
            ProductNode {
                pd,
                name,
                sdr: None,
                children: Vec::new(),
            },
        );
    }

    // SHAPE_DEFINITION_REPRESENTATION: definition (PRODUCT_DEFINITION_SHAPE → PD).
    for &sdr in index.ids_of("SHAPE_DEFINITION_REPRESENTATION") {
        let (_, args) = simple_args(&mut file, index, sdr)?;
        let Some(pds) = args.first().and_then(Value::as_ref_id) else {
            continue;
        };
        let (_, pds_args) = simple_args(&mut file, index, pds)?;
        if let Some(pd) = pds_args.get(2).and_then(Value::as_ref_id) {
            if let Some(node) = nodes.get_mut(&pd) {
                node.sdr = Some(sdr);
            }
        }
    }

    // Per-occurrence transforms: CDSR → { RR(rep1, rep2) + RRWT(transformation) ,
    // PDS → NAUO }. Convention (matches OCCT's reading of ISO 10303-44): rep_1
    // is the child's representation, rep_2 the parent's, and the IDT maps
    // item_1's frame onto item_2's — the child is placed into the parent by
    // F(item2) ∘ F(item1)⁻¹.
    let mut nauo_transform: HashMap<u32, Placement> = HashMap::new();
    for &cdsr in index.ids_of("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") {
        let Some(args) = leg_args(
            &mut file,
            index,
            cdsr,
            "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION",
        )?
        else {
            continue;
        };
        let (Some(rel), Some(pds)) = (
            args.first().and_then(Value::as_ref_id),
            args.get(1).and_then(Value::as_ref_id),
        ) else {
            continue;
        };
        let (_, pds_args) = simple_args(&mut file, index, pds)?;
        let Some(nauo) = pds_args.get(2).and_then(Value::as_ref_id) else {
            continue;
        };
        let Some(rrwt) = leg_args(
            &mut file,
            index,
            rel,
            "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION",
        )?
        else {
            continue; // plain SRR: identity placement
        };
        let Some(idt) = rrwt.first().and_then(Value::as_ref_id) else {
            continue;
        };
        let (_, idt_args) = simple_args(&mut file, index, idt)?;
        let (Some(item1), Some(item2)) = (
            idt_args.get(2).and_then(Value::as_ref_id),
            idt_args.get(3).and_then(Value::as_ref_id),
        ) else {
            continue;
        };
        let f1 = a2p3d_frame(&mut file, index, item1)?;
        let f2 = a2p3d_frame(&mut file, index, item2)?;
        nauo_transform.insert(nauo, f2.compose(&f1.inverse()));
    }

    // NAUO edges: relating (parent) ← related (child).
    let mut is_child: HashSet<u32> = HashSet::new();
    for &nauo in index.ids_of("NEXT_ASSEMBLY_USAGE_OCCURRENCE") {
        let (_, args) = simple_args(&mut file, index, nauo)?;
        let occurrence_name = args
            .first()
            .and_then(|v| v.as_str().map(str::to_owned))
            .unwrap_or_default();
        let (Some(parent), Some(child)) = (
            args.get(3).and_then(Value::as_ref_id),
            args.get(4).and_then(Value::as_ref_id),
        ) else {
            bail!("NAUO #{nauo}: missing product definition references");
        };
        let placement = nauo_transform
            .get(&nauo)
            .copied()
            .unwrap_or(Placement::IDENTITY);
        is_child.insert(child);
        nodes
            .get_mut(&parent)
            .ok_or_else(|| anyhow!("NAUO #{nauo}: unknown parent PD #{parent}"))?
            .children
            .push((child, occurrence_name, placement));
    }

    let mut roots: Vec<u32> = nodes
        .keys()
        .copied()
        .filter(|pd| !is_child.contains(pd))
        .collect();
    roots.sort();

    let unit_cm = detect_unit_cm(&mut file, index);
    Ok(AssemblyGraph {
        nodes,
        roots,
        unit_cm,
    })
}

impl AssemblyGraph {
    /// Leaf PDs (no children, with geometry), sorted for stable prototype ids.
    pub fn leaf_prototypes(&self) -> Vec<u32> {
        let mut leaves: Vec<u32> = self
            .nodes
            .values()
            .filter(|n| n.children.is_empty() && n.sdr.is_some())
            .map(|n| n.pd)
            .collect();
        leaves.sort();
        leaves
    }

    /// Depth-first flatten of every root into leaf instances (file units).
    pub fn flatten(&self) -> Vec<FlatInstance> {
        let mut out = Vec::new();
        for &root in &self.roots {
            let name = self.nodes[&root].name.clone();
            // The root contributes identity: it IS the frame everything composes into.
            let chain = vec![ChainLevel {
                name: name.clone(),
                placement: Placement::IDENTITY,
            }];
            self.flatten_into(root, &name, Placement::IDENTITY, chain, &mut out, 0);
        }
        out
    }

    fn flatten_into(
        &self,
        pd: u32,
        path: &str,
        acc: Placement,
        chain: Vec<ChainLevel>,
        out: &mut Vec<FlatInstance>,
        depth: usize,
    ) {
        if depth > 64 {
            return; // cyclic NAUO graph — refuse to recurse forever
        }
        let node = &self.nodes[&pd];
        if node.children.is_empty() {
            if node.sdr.is_some() {
                out.push(FlatInstance {
                    proto_pd: pd,
                    path: path.to_string(),
                    transform: acc,
                    chain,
                });
            }
            return;
        }
        for (child, _occ, placement) in &node.children {
            let child_name = &self.nodes[child].name;
            let child_path = format!("{path}/{child_name}");
            let mut child_chain = chain.clone();
            child_chain.push(ChainLevel {
                name: child_name.clone(),
                placement: *placement,
            });
            self.flatten_into(
                *child,
                &child_path,
                acc.compose(placement),
                child_chain,
                out,
                depth + 1,
            );
        }
    }
}

/// Write a self-contained STEP file containing the reference closure of `sdr`
/// (a leaf part's SHAPE_DEFINITION_REPRESENTATION), copying records verbatim.
pub fn extract_part_step(
    source: &Path,
    index: &Part21Index,
    sdr: u32,
    part_name: &str,
    out_path: &Path,
) -> Result<()> {
    let mut file = File::open(source)?;

    // Geometry attachments that point AT the part's representation rather than
    // being referenced by it: some exporters (ST-Developer / CONFIG_CONTROL_
    // DESIGN) give the SDR a bare placement-only SHAPE_REPRESENTATION and hang
    // the actual B-rep off a SHAPE_REPRESENTATION_RELATIONSHIP. A plain
    // downward closure never reaches it, so collect candidate SRRs up front and
    // pull in any whose reps intersect the closure. SRRs owned by a
    // CONTEXT_DEPENDENT_SHAPE_REPRESENTATION are assembly placements linking
    // parent and child representations — following those would drag sibling
    // geometry into every part, so they are excluded.
    let mut cdsr_rels: HashSet<u32> = HashSet::new();
    for &cdsr in index.ids_of("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") {
        if let Ok((_, args)) = simple_args(&mut file, index, cdsr) {
            if let Some(rel) = args.first().and_then(Value::as_ref_id) {
                cdsr_rels.insert(rel);
            }
        }
    }
    // (id, rep_1, rep_2) of each candidate geometry-attachment SRR.
    let mut attachments: Vec<(u32, Option<u32>, Option<u32>)> = Vec::new();
    for &id in index.ids_of("SHAPE_REPRESENTATION_RELATIONSHIP") {
        if cdsr_rels.contains(&id) {
            continue;
        }
        if let Ok(Some(args)) = leg_args(&mut file, index, id, "SHAPE_REPRESENTATION_RELATIONSHIP")
        {
            attachments.push((
                id,
                args.get(2).and_then(Value::as_ref_id),
                args.get(3).and_then(Value::as_ref_id),
            ));
        }
    }

    let mut closure: HashSet<u32> = HashSet::new();
    let mut queue: VecDeque<u32> = VecDeque::from([sdr]);
    let mut used_attachment = vec![false; attachments.len()];
    loop {
        while let Some(id) = queue.pop_front() {
            if !closure.insert(id) {
                continue;
            }
            for &r in index.refs(id) {
                if !closure.contains(&r) {
                    queue.push_back(r);
                }
            }
        }
        // Fixpoint over attachments: an SRR can chain to a representation that
        // itself has further attachments.
        let mut grew = false;
        for (i, &(id, r1, r2)) in attachments.iter().enumerate() {
            if used_attachment[i] {
                continue;
            }
            let touches = r1.is_some_and(|r| closure.contains(&r))
                || r2.is_some_and(|r| closure.contains(&r));
            if touches {
                used_attachment[i] = true;
                queue.push_back(id);
                grew = true;
            }
        }
        if !grew {
            break;
        }
    }
    let mut ids: Vec<u32> = closure.into_iter().collect();
    ids.sort();

    let schema = index
        .file_schema()
        .unwrap_or("FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));");
    let out = File::create(out_path).with_context(|| format!("creating {}", out_path.display()))?;
    let mut w = BufWriter::new(out);
    writeln!(w, "ISO-10303-21;")?;
    writeln!(w, "HEADER;")?;
    writeln!(w, "FILE_DESCRIPTION((''),'2;1');")?;
    writeln!(
        w,
        "FILE_NAME('{}','',(''),(''),'srtc-cad part extraction','','');",
        part_name.replace('\'', "''")
    )?;
    writeln!(w, "{schema}")?;
    writeln!(w, "ENDSEC;")?;
    writeln!(w, "DATA;")?;
    for id in ids {
        let record = read_record(&mut file, index.entities[&id])?;
        writeln!(w, "{record}")?;
    }
    writeln!(w, "ENDSEC;")?;
    writeln!(w, "END-ISO-10303-21;")?;
    Ok(())
}

#[cfg(test)]
mod chain_tests {
    use super::*;

    fn placement(tx: f64, deg_z: f64) -> Placement {
        let r = deg_z.to_radians();
        Placement {
            rot: DMat3::from_cols(
                DVec3::new(r.cos(), r.sin(), 0.0),
                DVec3::new(-r.sin(), r.cos(), 0.0),
                DVec3::Z,
            ),
            trans: DVec3::new(tx, 0.0, 0.0),
        }
    }

    /// A three-level assembly: root → sub (rotated + shifted) → leaf (shifted).
    fn graph() -> AssemblyGraph {
        let mut nodes = HashMap::new();
        nodes.insert(
            1,
            ProductNode {
                pd: 1,
                name: "root".into(),
                sdr: None,
                children: vec![(2, "occ-sub".into(), placement(10.0, 90.0))],
            },
        );
        nodes.insert(
            2,
            ProductNode {
                pd: 2,
                name: "sub".into(),
                sdr: None,
                children: vec![(3, "occ-leaf".into(), placement(5.0, 0.0))],
            },
        );
        nodes.insert(
            3,
            ProductNode {
                pd: 3,
                name: "leaf".into(),
                sdr: Some(99),
                children: vec![],
            },
        );
        AssemblyGraph {
            nodes,
            roots: vec![1],
            unit_cm: 1.0,
        }
    }

    /// The chain must reproduce the composed transform exactly. This is the
    /// invariant everything downstream leans on: the viewer edits levels and
    /// recomposes, so a chain that does not multiply back to `transform` would
    /// move parts the moment anyone opened the transform panel.
    #[test]
    fn chain_composes_back_to_the_flattened_transform() {
        let flat = graph().flatten();
        assert_eq!(flat.len(), 1);
        let inst = &flat[0];
        assert_eq!(inst.path, "root/sub/leaf");

        let names: Vec<&str> = inst.chain.iter().map(|l| l.name.as_str()).collect();
        assert_eq!(
            names,
            ["root", "sub", "leaf"],
            "one level per path component"
        );

        let composed = inst
            .chain
            .iter()
            .fold(Placement::IDENTITY, |acc, l| acc.compose(&l.placement));
        let (a, b) = (composed.to_rows_3x4(), inst.transform.to_rows_3x4());
        for k in 0..12 {
            assert!(
                (a[k] - b[k]).abs() < 1e-12,
                "chain != transform at {k}: {} vs {}",
                a[k],
                b[k]
            );
        }
    }

    /// The root contributes identity, and a rotated intermediate level must NOT be
    /// reducible to a translation — the case a translate-only group tree cannot
    /// represent, and the reason the viewer's groups need rotation.
    #[test]
    fn intermediate_levels_carry_rotation() {
        let flat = graph().flatten();
        let chain = &flat[0].chain;
        assert_eq!(chain[0].placement, Placement::IDENTITY, "root is the frame");
        assert!(
            chain[1].placement.rot != DMat3::IDENTITY,
            "the sub-assembly's rotation must survive into the chain"
        );
        // 90° about Z then +5 in the child's x ⇒ the leaf lands on +y of the sub.
        let t = flat[0].transform.trans;
        assert!(
            (t.x - 10.0).abs() < 1e-12 && (t.y - 5.0).abs() < 1e-12,
            "got {t:?}"
        );
    }
}
