//! MCNP6-subset geometry parser.
//!
//! Supports the cell/surface/detector card subset described in the spec. Section
//! boundaries are detected by card *content* (this deck style separates sections
//! with `c` comment lines rather than blank lines), so cards may appear in any
//! order. The parser never panics; malformed input yields a [`ParseError`].
//!
//! Card parameters follow MCNP except where [`Surface`] documents otherwise:
//! `KX/KY/KZ apex t` take the slope `t` (MCNP's entry is `t²`) and have both
//! sheets; `TX/TY/TZ R r` are origin-centred circular tori (MCNP: centre plus
//! A, B, C). Lengths are cm.

use std::collections::HashMap;
use std::path::Path;

use glam::DVec3;
use thiserror::Error;

use crate::detector::Detector;
use crate::geometry::Geometry;
use crate::region::{CellDensity, Region, RegionNode, Sense};
use crate::surface::Surface;

#[derive(Debug, Error)]
pub enum ParseError {
    #[error("unsupported surface type '{0}'")]
    UnsupportedSurface(String),
    #[error("surface {id} ({kind}): expected {expected} parameters, got {got}")]
    SurfaceParams {
        id: usize,
        kind: String,
        expected: usize,
        got: usize,
    },
    #[error("invalid number '{0}'")]
    BadNumber(String),
    #[error("syntax error: {0}")]
    Syntax(String),
    #[error("region expression for cell {0} references unknown cell")]
    UnknownCell(usize),
    #[error("io error: {0}")]
    Io(String),
    #[error("mesh surface: {0}")]
    Mesh(String),
}

const SURFACE_KEYWORDS: &[&str] = &[
    "PX", "PY", "PZ", "P", "SO", "S", "CX", "CY", "CZ", "KX", "KY", "KZ", "GQ", "TX", "TY", "TZ",
    "RPP", "RCC", "SPH", "BOX", "MESH",
];

fn is_surface_keyword(tok: &str) -> bool {
    SURFACE_KEYWORDS.contains(&tok.to_ascii_uppercase().as_str())
}

/// Distinguish a surface card from a cell card by content. A cell card's second
/// field is an integer material id; a surface card's mnemonic is non-numeric
/// (possibly after an integer transform id, which is rare in this subset).
fn is_surface_card(tokens: &[&str]) -> bool {
    if tokens.len() < 2 {
        return false;
    }
    if tokens[1].parse::<i64>().is_err() {
        return true; // second field is an alphabetic mnemonic
    }
    tokens.iter().skip(1).any(|t| is_surface_keyword(t))
}

/// Parse a geometry from an MCNP-subset deck file. `MESH` card file paths are
/// resolved relative to the deck's directory and loaded (requires the
/// `mesh_hdf5` feature; without it a deck containing `MESH` cards is an error).
pub fn parse_geometry_file(path: &Path) -> Result<Geometry, ParseError> {
    let text = std::fs::read_to_string(path).map_err(|e| ParseError::Io(e.to_string()))?;
    let mut geometry = parse_geometry(&text)?;
    let base_dir = path.parent().unwrap_or_else(|| Path::new("."));
    resolve_mesh_refs(&mut geometry, base_dir)?;
    Ok(geometry)
}

/// Replace every [`Surface::MeshRef`] with a loaded [`Surface::Mesh`],
/// resolving relative artifact paths against `base_dir`.
#[cfg(feature = "mesh_hdf5")]
pub fn resolve_mesh_refs(geometry: &mut Geometry, base_dir: &Path) -> Result<(), ParseError> {
    let mut surfaces = Vec::new();
    let mut requests = Vec::new();
    for (i, surface) in geometry.surfaces.iter().enumerate() {
        if let Surface::MeshRef {
            file,
            part,
            instance,
            scale,
            rotate,
            offset,
        } = surface
        {
            surfaces.push(i);
            requests.push(crate::mesh_io::MeshRequest {
                path: base_dir.join(&**file),
                part: part.as_deref(),
                instance: instance.as_deref(),
                scale: *scale,
                rotate: *rotate,
                offset_cm: *offset,
            });
        }
    }
    let loaded =
        crate::mesh_io::load_trimeshes(&requests).map_err(|e| ParseError::Mesh(e.to_string()))?;
    for (i, mesh) in surfaces.into_iter().zip(loaded) {
        geometry.surfaces[i] = Surface::Mesh(std::sync::Arc::new(mesh));
    }
    geometry.invalidate_accel();
    Ok(())
}

/// Without `mesh_hdf5` there is no loader: reject decks that need one instead
/// of silently tracking through an inert placeholder.
#[cfg(not(feature = "mesh_hdf5"))]
pub fn resolve_mesh_refs(geometry: &mut Geometry, _base_dir: &Path) -> Result<(), ParseError> {
    for surface in &geometry.surfaces {
        if let Surface::MeshRef { file, .. } = surface {
            return Err(ParseError::Mesh(format!(
                "deck references mesh '{file}' but this build lacks the geometry/mesh_hdf5 feature"
            )));
        }
    }
    Ok(())
}

/// Cells whose density is written as a whole number that is also a surface of
/// the deck, by region name (`cell_7`) with the density as written. A card that
/// lost its density looks like this: its first surface is read in its place.
/// Whether it did takes the material's density, which this crate does not hold.
pub fn cells_with_density_like_a_surface(input: &str) -> HashMap<String, String> {
    let mut surfaces = std::collections::HashSet::new();
    let mut whole = Vec::new();
    for raw_line in input.lines() {
        let line = strip_comment(raw_line);
        let tokens: Vec<&str> = line.split_whitespace().collect();
        let Some(id) = tokens.first().and_then(|t| t.parse::<usize>().ok()) else {
            continue;
        };
        if is_surface_card(&tokens) {
            surfaces.insert(id as u64);
        } else if tokens.len() > 3 && tokens[1].parse::<usize>().is_ok_and(|m| m != 0) {
            if let Ok(n) = tokens[2].parse::<i64>() {
                whole.push((id, n.unsigned_abs(), tokens[2].to_string()));
            }
        }
    }
    // The last card with a number wins, as in `parse_geometry`.
    whole
        .into_iter()
        .filter(|(_, n, _)| surfaces.contains(n))
        .map(|(id, _, token)| (format!("cell_{id}"), token))
        .collect()
}

/// Parse a geometry from an in-memory MCNP-subset deck.
pub fn parse_geometry(input: &str) -> Result<Geometry, ParseError> {
    let mut surfaces_by_id: HashMap<usize, Surface> = HashMap::new();
    let mut max_surface_id = 0usize;
    let mut cell_order: Vec<usize> = Vec::new();
    let mut cells: HashMap<usize, RawCell> = HashMap::new();
    let mut detectors: Vec<Detector> = Vec::new();

    for raw_line in input.lines() {
        let line = strip_comment(raw_line);
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let tokens: Vec<&str> = trimmed.split_whitespace().collect();
        let first = tokens[0];

        if is_comment_line(first) {
            continue;
        }

        if let Some(id) = detector_card_id(first) {
            detectors.push(parse_detector(id, &tokens)?);
            continue;
        }

        let Ok(card_id) = first.parse::<usize>() else {
            // Data card (mode, m1, ...) or continuation; ignored.
            continue;
        };

        if is_surface_card(&tokens) {
            let surface = parse_surface(card_id, &tokens)?;
            surfaces_by_id.insert(card_id, surface);
            max_surface_id = max_surface_id.max(card_id);
        } else {
            let cell = parse_cell(card_id, &tokens)?;
            if !cells.contains_key(&card_id) {
                cell_order.push(card_id);
            }
            cells.insert(card_id, cell);
        }
    }

    // Build the id-indexed surfaces vec (index 0 placeholder).
    let mut surfaces: Vec<Surface> = vec![Surface::Pz(f64::INFINITY); max_surface_id + 1];
    for (id, surface) in surfaces_by_id {
        surfaces[id] = surface;
    }

    let raw_exprs: HashMap<usize, String> = cells
        .iter()
        .map(|(id, c)| (*id, c.region_expr.clone()))
        .collect();

    let mut regions = Vec::with_capacity(cell_order.len());
    for (index, mcnp_id) in cell_order.iter().enumerate() {
        let cell = &cells[mcnp_id];
        let tree = parse_region_expr(&cell.region_expr, &raw_exprs, *mcnp_id, 0)?;
        regions.push(Region {
            id: index,
            name: format!("cell_{mcnp_id}"),
            material_id: cell.material_id,
            density: cell.density,
            importance: cell.importance,
            is_void: cell.material_id == 0 && !cell.is_world,
            is_world: cell.is_world,
            tree,
        });
    }

    Ok(Geometry::new(surfaces, regions, detectors))
}

struct RawCell {
    material_id: usize,
    density: Option<CellDensity>,
    importance: f64,
    is_world: bool,
    region_expr: String,
}

fn strip_comment(line: &str) -> String {
    // `$` begins an inline comment in MCNP.
    match line.split_once('$') {
        Some((head, _)) => head.to_string(),
        None => line.to_string(),
    }
}

fn is_comment_line(first: &str) -> bool {
    first.eq_ignore_ascii_case("c")
}

fn detector_card_id(first: &str) -> Option<usize> {
    let upper = first.to_ascii_uppercase();
    let rest = upper.strip_prefix("FC")?;
    rest.parse::<usize>().ok()
}

fn parse_f64(tok: &str) -> Result<f64, ParseError> {
    tok.parse::<f64>()
        .map_err(|_| ParseError::BadNumber(tok.to_string()))
}

fn parse_surface(id: usize, tokens: &[&str]) -> Result<Surface, ParseError> {
    // tokens: [id, <transforms...>, MNEMONIC, params...]. The mnemonic is the
    // first non-numeric field after the id; any preceding integers are transforms.
    let type_offset = tokens[1..]
        .iter()
        .position(|t| t.parse::<f64>().is_err())
        .ok_or_else(|| ParseError::Syntax(format!("surface {id}: no surface type")))?;
    let kw_index = type_offset + 1;
    let kind = tokens[kw_index].to_ascii_uppercase();
    if !is_surface_keyword(&kind) {
        return Err(ParseError::UnsupportedSurface(kind));
    }
    // MESH takes key=value string params, not the numeric list below:
    //   <id> MESH file=<geometry.h5> [part=<p0000|name>] [instance=<k|path>]
    //                                [scale=<f>] [rotate=<rx,ry,rz>] [offset=<x,y,z>]
    if kind == "MESH" {
        let mut file: Option<String> = None;
        let mut part: Option<String> = None;
        let mut instance: Option<String> = None;
        let mut scale = 1.0f64;
        let mut rotate: Option<[f64; 3]> = None;
        let mut offset = [0.0f64; 3];
        for tok in &tokens[kw_index + 1..] {
            let Some((key, value)) = tok.split_once('=') else {
                return Err(ParseError::Syntax(format!(
                    "surface {id}: MESH expects key=value params, got '{tok}'"
                )));
            };
            match key.to_ascii_lowercase().as_str() {
                "file" => file = Some(value.to_string()),
                "part" => part = Some(value.to_string()),
                "instance" => instance = Some(value.to_string()),
                "scale" => scale = parse_f64(value)?,
                "rotate" => {
                    let parts: Vec<&str> = value.split(',').collect();
                    if parts.len() != 3 {
                        return Err(ParseError::Syntax(format!(
                            "surface {id}: rotate expects rx,ry,rz in degrees"
                        )));
                    }
                    let mut r = [0.0f64; 3];
                    for (k, v) in parts.iter().enumerate() {
                        r[k] = parse_f64(v)?;
                    }
                    // Store None for an all-zero rotation so a round-trip through
                    // the emitter drops the param rather than growing every card.
                    rotate = r.iter().any(|a| *a != 0.0).then_some(r);
                }
                "offset" => {
                    let parts: Vec<&str> = value.split(',').collect();
                    if parts.len() != 3 {
                        return Err(ParseError::Syntax(format!(
                            "surface {id}: offset expects x,y,z"
                        )));
                    }
                    for (k, v) in parts.iter().enumerate() {
                        offset[k] = parse_f64(v)?;
                    }
                }
                other => {
                    return Err(ParseError::Syntax(format!(
                        "surface {id}: unknown MESH param '{other}'"
                    )))
                }
            }
        }
        let file = file.ok_or_else(|| {
            ParseError::Syntax(format!("surface {id}: MESH requires file=<geometry.h5>"))
        })?;
        return Ok(Surface::MeshRef {
            file,
            part,
            instance,
            scale,
            rotate,
            offset,
        });
    }
    let params: Vec<f64> = tokens[kw_index + 1..]
        .iter()
        .map(|t| parse_f64(t))
        .collect::<Result<_, _>>()?;

    let need = |n: usize| -> Result<(), ParseError> {
        if params.len() < n {
            Err(ParseError::SurfaceParams {
                id,
                kind: kind.clone(),
                expected: n,
                got: params.len(),
            })
        } else {
            Ok(())
        }
    };

    let p = |i: usize| params[i];

    let surface = match kind.as_str() {
        "PX" => {
            need(1)?;
            Surface::Px(p(0))
        }
        "PY" => {
            need(1)?;
            Surface::Py(p(0))
        }
        "PZ" => {
            need(1)?;
            Surface::Pz(p(0))
        }
        "P" => {
            need(4)?;
            Surface::P {
                a: p(0),
                b: p(1),
                c: p(2),
                d: p(3),
            }
        }
        "SO" => {
            need(1)?;
            Surface::So(p(0))
        }
        "S" => {
            need(4)?;
            Surface::S {
                cx: p(0),
                cy: p(1),
                cz: p(2),
                r: p(3),
            }
        }
        "CX" => {
            need(1)?;
            Surface::Cx(p(0))
        }
        "CY" => {
            need(1)?;
            Surface::Cy(p(0))
        }
        "CZ" => {
            need(1)?;
            Surface::Cz(p(0))
        }
        "KX" => {
            need(2)?;
            Surface::Kx {
                apex: p(0),
                t: p(1),
            }
        }
        "KY" => {
            need(2)?;
            Surface::Ky {
                apex: p(0),
                t: p(1),
            }
        }
        "KZ" => {
            need(2)?;
            Surface::Kz {
                apex: p(0),
                t: p(1),
            }
        }
        "GQ" => {
            need(10)?;
            Surface::Gq {
                a: p(0),
                b: p(1),
                c: p(2),
                d: p(3),
                e: p(4),
                f: p(5),
                g: p(6),
                h: p(7),
                j: p(8),
                k: p(9),
            }
        }
        "TX" => {
            need(2)?;
            Surface::Tx {
                major: p(0),
                minor: p(1),
            }
        }
        "TY" => {
            need(2)?;
            Surface::Ty {
                major: p(0),
                minor: p(1),
            }
        }
        "TZ" => {
            need(2)?;
            Surface::Tz {
                major: p(0),
                minor: p(1),
            }
        }
        "RPP" => {
            need(6)?;
            Surface::Rpp {
                xmin: p(0),
                xmax: p(1),
                ymin: p(2),
                ymax: p(3),
                zmin: p(4),
                zmax: p(5),
            }
        }
        "RCC" => {
            need(7)?;
            Surface::Rcc {
                vx: p(0),
                vy: p(1),
                vz: p(2),
                hx: p(3),
                hy: p(4),
                hz: p(5),
                r: p(6),
            }
        }
        "SPH" => {
            need(4)?;
            Surface::Sph {
                cx: p(0),
                cy: p(1),
                cz: p(2),
                r: p(3),
            }
        }
        "BOX" => {
            need(12)?;
            Surface::BoxMb {
                v: [p(0), p(1), p(2)],
                a1: [p(3), p(4), p(5)],
                a2: [p(6), p(7), p(8)],
                a3: [p(9), p(10), p(11)],
            }
        }
        other => return Err(ParseError::UnsupportedSurface(other.to_string())),
    };
    Ok(surface)
}

fn parse_cell(id: usize, tokens: &[&str]) -> Result<RawCell, ParseError> {
    if tokens.len() < 3 {
        return Err(ParseError::Syntax(format!("cell {id}: too few fields")));
    }
    let material_id = tokens[1]
        .parse::<usize>()
        .map_err(|_| ParseError::Syntax(format!("cell {id}: bad material id '{}'", tokens[1])))?;

    // Density field is present only for non-void materials: negative is
    // g/cm³, positive is atoms/(barn·cm).
    let rest_start = if material_id != 0 { 3 } else { 2 };
    if tokens.len() < rest_start {
        return Err(ParseError::Syntax(format!("cell {id}: missing region")));
    }
    let density = if material_id != 0 {
        let value = tokens[2]
            .parse::<f64>()
            .ok()
            .and_then(CellDensity::from_card);
        let value = value.ok_or_else(|| {
            ParseError::Syntax(format!(
                "cell {id}: bad density '{}' (negative is g/cm³, positive is atoms/b-cm)",
                tokens[2]
            ))
        })?;
        if matches!(value, CellDensity::Atoms(n) if n > CellDensity::MAX_ATOMS_B_CM) {
            return Err(ParseError::Syntax(format!(
                "cell {id}: density {d} is positive, which means atoms/b-cm, and no material \
                 is that dense. For {d} g/cm³ write -{d}. (SRTC before 0.1.7 wrote g/cm³ \
                 without the minus sign.)",
                d = tokens[2]
            )));
        }
        Some(value)
    } else {
        None
    };

    let mut importance = 1.0;
    let mut is_world = false;
    let mut expr_tokens: Vec<&str> = Vec::new();
    for tok in &tokens[rest_start..] {
        if let Some(value) = importance_value(tok) {
            importance = value;
            is_world = value == 0.0;
            break; // importance always trails the region expression
        }
        expr_tokens.push(tok);
    }

    if expr_tokens.is_empty() {
        return Err(ParseError::Syntax(if material_id != 0 {
            format!(
                "cell {id}: no region after the density '{}'; is the density missing? \
                 (a cell card is: number, material, density, region)",
                tokens[2]
            )
        } else {
            format!("cell {id}: empty region")
        }));
    }

    Ok(RawCell {
        material_id,
        density,
        importance,
        is_world,
        region_expr: expr_tokens.join(" "),
    })
}

/// Parse an `imp:...=value` token, returning the numeric value if present.
fn importance_value(tok: &str) -> Option<f64> {
    if !tok.to_ascii_lowercase().starts_with("imp") {
        return None;
    }
    let (_, value) = tok.split_once('=')?;
    value.trim().parse::<f64>().ok()
}

fn parse_detector(id: usize, tokens: &[&str]) -> Result<Detector, ParseError> {
    // FC<id> TYPE <type> <params...>
    let type_idx = tokens
        .iter()
        .position(|t| t.eq_ignore_ascii_case("TYPE"))
        .ok_or_else(|| ParseError::Syntax(format!("FC{id}: missing TYPE keyword")))?;
    let dtype = tokens
        .get(type_idx + 1)
        .ok_or_else(|| ParseError::Syntax(format!("FC{id}: missing detector type")))?
        .to_ascii_uppercase();
    let rest = &tokens[type_idx + 2..];
    // Optional `NAME <label>` before TYPE gives the detector a human-readable name
    // (used in results/exports); otherwise it falls back to `FC<id>`.
    let name = tokens
        .iter()
        .position(|t| t.eq_ignore_ascii_case("NAME"))
        .and_then(|i| tokens.get(i + 1))
        .filter(|_| tokens.iter().position(|t| t.eq_ignore_ascii_case("NAME")) < Some(type_idx))
        .map(|s| s.to_string())
        .unwrap_or_else(|| format!("FC{id}"));

    match dtype.as_str() {
        "POINT" => {
            // Two accepted spellings: `pos=x,y,z` (matching the `key=value` style
            // SURFACE/VOLUME use) and three bare tokens `x y z`.
            let pos_at = rest.iter().position(|t| {
                t.split_once('=')
                    .is_some_and(|(k, _)| k.eq_ignore_ascii_case("pos"))
            });
            let pos = if let Some(i) = pos_at {
                // `pos=0,0,1` tokenizes as one token, but `pos=0, 0, 1` splits on
                // the spaces — so glue everything from `pos=` onward back together
                // before splitting on commas.
                let mut joined = String::new();
                for (n, tok) in rest[i..].iter().enumerate() {
                    joined.push_str(if n == 0 { &tok[4..] } else { tok });
                }
                let parts: Vec<&str> = joined.split(',').map(str::trim).collect();
                if parts.len() != 3 {
                    return Err(ParseError::Syntax(format!(
                        "FC{id}: POINT pos= needs x,y,z (got {} from {joined:?})",
                        parts.len()
                    )));
                }
                DVec3::new(
                    parse_f64(parts[0])?,
                    parse_f64(parts[1])?,
                    parse_f64(parts[2])?,
                )
            } else {
                if rest.len() < 3 {
                    return Err(ParseError::Syntax(format!(
                        "FC{id}: POINT needs `pos=x,y,z` or three bare `x y z` (got {})",
                        rest.len()
                    )));
                }
                DVec3::new(
                    parse_f64(rest[0])?,
                    parse_f64(rest[1])?,
                    parse_f64(rest[2])?,
                )
            };
            Ok(Detector::point(id, name, pos))
        }
        "SURFACE" => {
            let surface_id = key_value_usize(rest, "surf_id")
                .ok_or_else(|| ParseError::Syntax(format!("FC{id}: SURFACE needs surf_id=N")))?;
            Ok(Detector::surface(id, name, surface_id))
        }
        "VOLUME" => {
            let region_id = key_value_usize(rest, "region_id")
                .ok_or_else(|| ParseError::Syntax(format!("FC{id}: VOLUME needs region_id=N")))?;
            Ok(Detector::volume(id, name, region_id))
        }
        other => Err(ParseError::Syntax(format!(
            "FC{id}: unknown detector type '{other}'"
        ))),
    }
}

fn key_value_usize(tokens: &[&str], key: &str) -> Option<usize> {
    for tok in tokens {
        if let Some((k, v)) = tok.split_once('=') {
            if k.eq_ignore_ascii_case(key) {
                return v.trim().parse::<usize>().ok();
            }
        }
    }
    None
}

// ── Region expression parser ─────────────────────────────────────────────────

const MAX_EXPR_DEPTH: usize = 64;

fn parse_region_expr(
    expr: &str,
    cells: &HashMap<usize, String>,
    cell_id: usize,
    depth: usize,
) -> Result<RegionNode, ParseError> {
    if depth > MAX_EXPR_DEPTH {
        return Err(ParseError::Syntax(format!(
            "cell {cell_id}: region expression too deeply nested"
        )));
    }
    let tokens = tokenize_expr(expr);
    let mut parser = ExprParser {
        tokens: &tokens,
        pos: 0,
        cells,
        cell_id,
        depth,
    };
    let node = parser.parse_union()?;
    if parser.pos != parser.tokens.len() {
        return Err(ParseError::Syntax(format!(
            "cell {cell_id}: trailing tokens in region expression"
        )));
    }
    Ok(node)
}

fn tokenize_expr(expr: &str) -> Vec<String> {
    let mut spaced = String::with_capacity(expr.len() * 2);
    for ch in expr.chars() {
        if matches!(ch, '(' | ')' | ':' | '#') {
            spaced.push(' ');
            spaced.push(ch);
            spaced.push(' ');
        } else {
            spaced.push(ch);
        }
    }
    spaced.split_whitespace().map(|s| s.to_string()).collect()
}

struct ExprParser<'a> {
    tokens: &'a [String],
    pos: usize,
    cells: &'a HashMap<usize, String>,
    cell_id: usize,
    depth: usize,
}

impl<'a> ExprParser<'a> {
    fn peek(&self) -> Option<&'a str> {
        self.tokens.get(self.pos).map(|s| s.as_str())
    }

    fn advance(&mut self) -> Option<&'a str> {
        let t = self.tokens.get(self.pos).map(|s| s.as_str());
        if t.is_some() {
            self.pos += 1;
        }
        t
    }

    fn parse_union(&mut self) -> Result<RegionNode, ParseError> {
        let mut terms = vec![self.parse_intersection()?];
        while self.peek() == Some(":") {
            self.advance();
            terms.push(self.parse_intersection()?);
        }
        Ok(if terms.len() == 1 {
            terms.pop().unwrap()
        } else {
            RegionNode::Union(terms)
        })
    }

    fn parse_intersection(&mut self) -> Result<RegionNode, ParseError> {
        let mut factors = vec![self.parse_factor()?];
        while let Some(tok) = self.peek() {
            if tok == ":" || tok == ")" {
                break;
            }
            factors.push(self.parse_factor()?);
        }
        Ok(if factors.len() == 1 {
            factors.pop().unwrap()
        } else {
            RegionNode::Intersection(factors)
        })
    }

    fn parse_factor(&mut self) -> Result<RegionNode, ParseError> {
        match self.peek() {
            Some("#") => {
                self.advance();
                if self.peek() == Some("(") {
                    self.advance();
                    let inner = self.parse_union()?;
                    self.expect(")")?;
                    Ok(RegionNode::Complement(Box::new(inner)))
                } else {
                    let tok = self
                        .advance()
                        .ok_or_else(|| self.err("expected cell id after '#'"))?;
                    let id: usize = tok
                        .parse()
                        .map_err(|_| self.err(&format!("invalid cell id '{tok}' after '#'")))?;
                    let raw = self
                        .cells
                        .get(&id)
                        .ok_or(ParseError::UnknownCell(self.cell_id))?;
                    let inner = parse_region_expr(raw, self.cells, id, self.depth + 1)?;
                    Ok(RegionNode::Complement(Box::new(inner)))
                }
            }
            Some("(") => {
                self.advance();
                let inner = self.parse_union()?;
                self.expect(")")?;
                Ok(inner)
            }
            Some(tok) => {
                let node = self.parse_halfspace(tok)?;
                self.advance();
                Ok(node)
            }
            None => Err(self.err("unexpected end of region expression")),
        }
    }

    fn parse_halfspace(&self, tok: &str) -> Result<RegionNode, ParseError> {
        let (sense, digits) = match tok.strip_prefix('-') {
            Some(rest) => (Sense::Negative, rest),
            None => (Sense::Positive, tok.strip_prefix('+').unwrap_or(tok)),
        };
        let surface_id: usize = digits
            .parse()
            .map_err(|_| self.err(&format!("invalid surface reference '{tok}'")))?;
        Ok(RegionNode::Halfspace { surface_id, sense })
    }

    fn expect(&mut self, tok: &str) -> Result<(), ParseError> {
        if self.advance() == Some(tok) {
            Ok(())
        } else {
            Err(self.err(&format!("expected '{tok}'")))
        }
    }

    fn err(&self, msg: &str) -> ParseError {
        ParseError::Syntax(format!("cell {}: {msg}", self.cell_id))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::DetectorKind;

    const DECK: &str = include_str!("../test_case.mcnp");

    #[test]
    fn parses_reference_deck() {
        let g = parse_geometry(DECK).expect("parse");
        assert_eq!(g.regions.len(), 4);
        assert_eq!(g.detectors.len(), 3);
        // surfaces: index 0 placeholder + 3 spheres
        assert_eq!(g.surfaces.len(), 4);
    }

    #[test]
    fn unknown_surface_is_reported_not_panicked() {
        let deck = "1 0 -1 imp:p,e=0\nc\n1 ZZZ 1.0\n";
        match parse_geometry(deck) {
            Err(ParseError::UnsupportedSurface(kind)) => assert_eq!(kind, "ZZZ"),
            other => panic!("expected UnsupportedSurface, got {other:?}"),
        }
    }

    #[test]
    fn malformed_input_does_not_panic() {
        let _ = parse_geometry("garbage !!! ??? \n 1 2\n");
        let _ = parse_geometry("");
        let _ = parse_geometry("1 1 -1.0");
    }

    /// `FC<id> TYPE POINT` accepts both `pos=x,y,z` (the `key=value` style
    /// SURFACE/VOLUME use, and what every deck in the repo is written in) and
    /// three bare tokens. Only the bare form used to parse, which left both
    /// `examples/mc3d_forward/*.mcnp` unloadable.
    #[test]
    fn point_detector_accepts_pos_key_and_bare_tokens() {
        let deck = |fc: &str| format!("1 0 -1 imp:p,e=0\nc\n1 so 10.0\nc\n{fc}\n");

        for card in [
            "FC1 TYPE POINT pos=0,0,1.005",
            "FC1 TYPE POINT pos=0, 0, 1.005",
            "FC1 TYPE POINT 0 0 1.005",
        ] {
            let g = parse_geometry(&deck(card)).unwrap_or_else(|e| panic!("{card:?}: {e:?}"));
            assert_eq!(g.detectors.len(), 1, "{card:?}");
            match g.detectors[0].kind {
                DetectorKind::Point { position } => {
                    assert!(
                        (position - DVec3::new(0.0, 0.0, 1.005)).length() < 1e-12,
                        "{card:?} gave {position:?}"
                    );
                }
                ref other => panic!("{card:?}: expected a point detector, got {other:?}"),
            }
        }
    }

    #[test]
    fn point_detector_rejects_wrong_arity() {
        let deck = "1 0 -1 imp:p,e=0\nc\n1 so 10.0\nc\nFC1 TYPE POINT pos=0,1\n";
        assert!(parse_geometry(deck).is_err());
        let deck = "1 0 -1 imp:p,e=0\nc\n1 so 10.0\nc\nFC1 TYPE POINT 0 1\n";
        assert!(parse_geometry(deck).is_err());
    }
}
