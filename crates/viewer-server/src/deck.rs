//! Emit an MCNP-subset deck for the base geometry plus GUI-authored shapes.
//!
//! The base deck text is preserved verbatim; new surface and cell cards for the
//! user shapes are appended. Re-loading the emitted deck reproduces the same
//! geometry (shapes become real cells). Only geometry is emitted — source,
//! physics, and scoring stay in the original deck/config.

use anyhow::{bail, Result};
use geometry::parse_geometry;
use geometry::region::{RegionNode, Sense};
use geometry::Surface;

use crate::shapes::{append_shapes, empty_geometry, overlap_order, UserShape};

/// Build a deck string from an optional base deck plus `shapes`.
#[cfg_attr(not(test), allow(dead_code))] // reached only from this module's tests
pub fn emit_deck(base_text: Option<&str>, shapes: &[UserShape]) -> Result<String> {
    emit_deck_with_detectors(base_text, shapes, &[], false)
}

/// Build a deck from base + shapes + GUI-authored point detectors (`FC<id> TYPE POINT`).
///
/// When `omit_deck_points` is set, point-detector cards parsed from `base_text` are
/// dropped from the emitted deck — the viewer then owns *all* point detectors (it
/// imports the deck's into its editable list and re-supplies them via `detectors`), so
/// they can be moved/renamed without editing the deck by hand. Surface/volume detector
/// cards are always preserved.
pub fn emit_deck_with_detectors(
    base_text: Option<&str>,
    shapes: &[UserShape],
    detectors: &[crate::scene::PointDetector],
    omit_deck_points: bool,
) -> Result<String> {
    emit_deck_with_all_detectors(base_text, shapes, detectors, &[], omit_deck_points)
}

/// As [`emit_deck_with_detectors`], plus volumetric detectors bound to regions.
pub fn emit_deck_with_all_detectors(
    base_text: Option<&str>,
    shapes: &[UserShape],
    detectors: &[crate::scene::PointDetector],
    volume_detectors: &[crate::scene::VolumeDetector],
    omit_deck_points: bool,
) -> Result<String> {
    emit_deck_with_all_detectors_and_surfaces(
        base_text,
        shapes,
        detectors,
        volume_detectors,
        &[],
        omit_deck_points,
    )
}

/// As [`emit_deck_with_all_detectors`], plus surface-crossing detectors.
///
/// Surface cards come last, so a caller can find the id it was given by looking
/// for the sole `TYPE SURFACE` detector in the re-parsed deck.
pub fn emit_deck_with_all_detectors_and_surfaces(
    base_text: Option<&str>,
    shapes: &[UserShape],
    detectors: &[crate::scene::PointDetector],
    volume_detectors: &[crate::scene::VolumeDetector],
    surface_detectors: &[crate::scene::SurfaceDetector],
    omit_deck_points: bool,
) -> Result<String> {
    let mut geometry = match base_text {
        Some(t) => parse_geometry(t).map_err(|e| anyhow::anyhow!("parse geometry: {e}"))?,
        None => empty_geometry(),
    };
    let mut next_det = geometry.detectors.iter().map(|d| d.id).max().unwrap_or(0) + 1;
    let base_surfaces = geometry.surfaces.len();
    let base_regions = geometry.regions.len();
    let metas = append_shapes(&mut geometry, shapes);

    // Meshes loaded once, for the bounding boxes the cuts and the world need.
    let bounds = resolved_for_bounds(&geometry);

    let next_cell = base_text
        .map(max_cell_number)
        .unwrap_or(0)
        .max(base_regions)
        + 1;
    let cuts = overlap_cuts(&bounds, base_regions, shapes, volume_detectors);
    let cut_expr = |rid: usize| -> String {
        cuts[rid]
            .iter()
            .map(|w| format!(" #{}", next_cell + (w - base_regions)))
            .collect()
    };
    // Base cells the shapes cut into, by the cell number on their card.
    let base_cuts: std::collections::HashMap<usize, String> = (0..base_regions)
        .filter(|&rid| !cuts[rid].is_empty())
        .filter_map(|rid| {
            let cell = crate::scene::parse_cell_number(&geometry.regions[rid].name)?;
            Some((cell, cut_expr(rid)))
        })
        .collect();

    let mut out = String::new();
    match base_text {
        Some(t) => {
            for line in t.lines() {
                if omit_deck_points && is_point_detector_card(line) {
                    continue;
                }
                out.push_str(&cut_cell_card(line, &base_cuts));
                out.push('\n');
            }
        }
        None => out.push_str("c SRTC geometry authored in the web viewer\n"),
    }

    if metas.is_empty()
        && detectors.is_empty()
        && volume_detectors.is_empty()
        && surface_detectors.is_empty()
    {
        return Ok(auto_size_world(&bounds, out));
    }

    out.push_str("c ---------------------------------------------------------------\n");
    out.push_str("c geometry added in the SRTC web viewer\n");
    out.push_str("c ---------------------------------------------------------------\n");

    if !metas.is_empty() {
        out.push_str("c new surfaces\n");
        for id in base_surfaces..geometry.surfaces.len() {
            out.push_str(&surface_card(id, &geometry.surfaces[id])?);
            out.push('\n');
        }
    }

    out.push_str("c new cells\n");
    for (region_id, meta) in (base_regions..geometry.regions.len()).zip(metas.iter()) {
        let next_cell = next_cell + (region_id - base_regions);
        let region = &geometry.regions[region_id];
        let expr = region_expr(&region.tree) + &cut_expr(region_id);
        let card = if meta.material_id == 0 {
            format!("{next_cell} 0 {expr} imp=1.0 $ {}\n", region.name)
        } else {
            format!(
                "{next_cell} {} -{} {expr} imp=1.0 $ {}\n",
                meta.material_id,
                fmt_num(meta.density),
                region.name,
            )
        };
        out.push_str(&card);
    }

    if !detectors.is_empty() {
        out.push_str("c new detectors\n");
        for pd in detectors {
            // A GUI name (spaces → underscores so it stays a single token) is emitted as
            // `NAME <label>` before TYPE; the parser reads it back for results/exports.
            let name_tok = pd
                .name
                .as_deref()
                .map(|s| s.trim())
                .filter(|s| !s.is_empty())
                .map(|s| format!("NAME {} ", s.replace(char::is_whitespace, "_")))
                .unwrap_or_default();
            out.push_str(&format!(
                "FC{next_det} {name_tok}TYPE POINT {} {} {}\n",
                fmt_num(pd.x),
                fmt_num(pd.y),
                fmt_num(pd.z),
            ));
            next_det += 1;
        }
    }

    if !volume_detectors.is_empty() {
        out.push_str("c volumetric detectors (F4 flux / F6 dose)\n");
        for vd in volume_detectors {
            let name_tok = vd
                .name
                .as_deref()
                .map(|s| s.trim())
                .filter(|s| !s.is_empty())
                .map(|s| format!("NAME {} ", s.replace(char::is_whitespace, "_")))
                .unwrap_or_default();
            out.push_str(&format!(
                "FC{next_det} {name_tok}TYPE VOLUME region_id={}\n",
                vd.region_id
            ));
            next_det += 1;
        }
    }

    if !surface_detectors.is_empty() {
        out.push_str("c surface-crossing detectors (coupling surfaces)\n");
        for sd in surface_detectors {
            let name_tok = sd
                .name
                .as_deref()
                .map(|s| s.trim())
                .filter(|s| !s.is_empty())
                .map(|s| format!("NAME {} ", s.replace(char::is_whitespace, "_")))
                .unwrap_or_default();
            out.push_str(&format!(
                "FC{next_det} {name_tok}TYPE SURFACE surf_id={}\n",
                sd.surface_id
            ));
            next_det += 1;
        }
    }

    Ok(auto_size_world(&bounds, out))
}

/// For each region, the shapes to subtract from its cell so that every overlap
/// goes to the region that owns it.
///
/// Overlapping cells are ambiguous in CSG, and `which_region` settles them by
/// first match, so a cell needs a cut only where its owner is listed AFTER it.
/// Without the cuts the deck order decides alone: a shield added inside a base
/// deck's cell, or its surrounding void, was transported as that cell, and a
/// detector ball inside a shield ball scored exactly 0.0, both with nothing in
/// the run reporting a problem.
///
/// Ownership is [`overlap_order`], except that a shape scored as a volume
/// detector comes before everything: its whole point is to sit inside something.
///
/// Only cells whose bounding boxes meet are cut (an unknown box counts as
/// meeting). A `#N` never leads back to its own cell: it always names a shape
/// that ranks higher, and a shape never refers to a base cell.
fn overlap_cuts(
    bounds: &geometry::Geometry,
    base_regions: usize,
    shapes: &[UserShape],
    volume_detectors: &[crate::scene::VolumeDetector],
) -> Vec<Vec<usize>> {
    let n = bounds.regions.len();
    let mut order = overlap_order(n, shapes);
    let scored =
        |id: usize| id >= base_regions && volume_detectors.iter().any(|d| d.region_id == id);
    order.sort_by_key(|&id| !scored(id)); // stable
    let mut rank = vec![0usize; n];
    for (r, &id) in order.iter().enumerate() {
        rank[id] = r;
    }
    let boxes: Vec<Option<geometry::Aabb>> = (0..n)
        .map(|id| {
            bounds
                .region_aabb(id)
                .filter(|a| a.is_valid() && a.min.iter().chain(a.max.iter()).all(|v| v.is_finite()))
        })
        .collect();
    let meet = |a: usize, b: usize| match (&boxes[a], &boxes[b]) {
        (Some(a), Some(b)) => (0..3).all(|k| a.min[k] < b.max[k] && b.min[k] < a.max[k]),
        _ => true,
    };
    // The usual world, "outside this surface", is resized to hold every shape
    // (`auto_size_world`), so nothing can reach into it.
    let plain_world = |id: usize| {
        let r = &bounds.regions[id];
        r.is_world && matches!(r.tree, RegionNode::Halfspace { .. })
    };
    (0..n)
        .map(|cell| {
            if plain_world(cell) {
                return Vec::new();
            }
            (base_regions.max(cell + 1)..n)
                .filter(|&owner| rank[owner] < rank[cell] && meet(cell, owner))
                .collect()
        })
        .collect()
}

/// `line` with its cell's cut (` #31 #32`) added to the region expression, or
/// unchanged when it is not the card of a cell in `cuts`.
fn cut_cell_card<'a>(
    line: &'a str,
    cuts: &std::collections::HashMap<usize, String>,
) -> std::borrow::Cow<'a, str> {
    let (main, comment) = match line.split_once('$') {
        Some((m, c)) => (m, Some(c)),
        None => (line, None),
    };
    let toks: Vec<&str> = main.split_whitespace().collect();
    // As in `set_cell_material`: a cell card's second token is a material id.
    let cut = match (toks.first(), toks.get(1)) {
        (Some(id), Some(mat)) if mat.parse::<usize>().is_ok() => {
            id.parse().ok().and_then(|id: usize| cuts.get(&id))
        }
        _ => None,
    };
    let Some(cut) = cut else {
        return line.into();
    };
    let start = if toks[1].parse() == Ok(0usize) { 2 } else { 3 }.min(toks.len());
    let end = toks[start..]
        .iter()
        .position(|t| t.to_ascii_lowercase().starts_with("imp"))
        .map_or(toks.len(), |i| start + i);
    let mut expr = toks[start..end].join(" ");
    if expr.contains(':') {
        expr = format!("({expr})");
    }
    let mut card = format!("{} {expr}{cut}", toks[..start].join(" "));
    for t in &toks[end..] {
        card.push(' ');
        card.push_str(t);
    }
    if let Some(c) = comment {
        card.push_str(" $");
        card.push_str(c);
    }
    card.into()
}

/// Copy of the geometry with mesh references loaded, for world auto-sizing
/// only — the emitted surface cards must stay unresolved `MESH` references.
/// Resolution failures are tolerated (the world falls back to default sizing).
fn resolved_for_bounds(geometry: &geometry::Geometry) -> geometry::Geometry {
    let mut g = geometry.clone();
    if geometry::resolve_mesh_refs(&mut g, std::path::Path::new(".")).is_err() {
        return geometry.clone();
    }
    g
}

/// True if `line` is a point-detector card: `FC<id> [NAME ..] TYPE POINT ...`.
/// (Surface/volume detector cards — `TYPE SURFACE|VOLUME` — return false.)
fn is_point_detector_card(line: &str) -> bool {
    let mut toks = line.split_whitespace();
    let Some(first) = toks.next() else {
        return false;
    };
    if first.len() < 3 || !first[..2].eq_ignore_ascii_case("FC") {
        return false;
    }
    if !first[2..].chars().all(|c| c.is_ascii_digit()) {
        return false;
    }
    let upper: Vec<String> = line
        .split_whitespace()
        .map(|s| s.to_ascii_uppercase())
        .collect();
    upper
        .iter()
        .position(|t| t == "TYPE")
        .and_then(|i| upper.get(i + 1))
        .map(|t| t == "POINT")
        .unwrap_or(false)
}

/// First surface id referenced anywhere in a region tree (the world's bounding surface).
fn first_surface_id(node: &geometry::RegionNode) -> Option<usize> {
    match node {
        geometry::RegionNode::Halfspace { surface_id, .. } => Some(*surface_id),
        geometry::RegionNode::Intersection(cs) | geometry::RegionNode::Union(cs) => {
            cs.iter().find_map(first_surface_id)
        }
        geometry::RegionNode::Complement(c) => first_surface_id(c),
    }
}

/// True if `line` is the surface card for surface `sid` (first token == sid, and the
/// second token is a surface mnemonic — alphabetic — distinguishing it from a cell
/// card, whose second token is a numeric material id).
fn is_surface_card_for(line: &str, sid: usize) -> bool {
    let mut toks = line.split_whitespace();
    let first = toks.next().and_then(|t| t.parse::<usize>().ok());
    let second_alpha = toks
        .next()
        .and_then(|t| t.chars().next())
        .map(|c| c.is_ascii_alphabetic())
        .unwrap_or(false);
    first == Some(sid) && second_alpha
}

/// Auto-size + recenter the world boundary surface to enclose the whole assembly
/// with a diameter of at least twice the assembly's major dimension, centered on the
/// assembly bounding box. Prevents tracks being killed before they traverse all
/// geometry, and contains builds that extend into negative coordinates (the fixed,
/// origin-centered default world does neither). No-op when nothing is bounded or the
/// world's surface can't be identified.
fn auto_size_world(geometry: &geometry::Geometry, deck: String) -> String {
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    let mut any = false;
    for id in 0..geometry.regions.len() {
        if geometry.regions[id].is_world {
            continue;
        }
        let Some(a) = geometry.region_aabb(id) else {
            continue;
        };
        if !a.is_valid() || !a.min.iter().chain(a.max.iter()).all(|v| v.is_finite()) {
            continue;
        }
        any = true;
        for k in 0..3 {
            min[k] = min[k].min(a.min[k]);
            max[k] = max[k].max(a.max[k]);
        }
    }
    if !any {
        return deck;
    }
    let center = [
        0.5 * (min[0] + max[0]),
        0.5 * (min[1] + max[1]),
        0.5 * (min[2] + max[2]),
    ];
    // Major dimension = largest axis extent. World sphere radius = major, so the
    // world diameter is 2×major (≥ "twice the major dimension"); the bbox half-diagonal
    // (≤ 0.87·major) is comfortably inside, leaving ≥ major/2 of void margin per side.
    let major = (0..3).map(|k| max[k] - min[k]).fold(0.0_f64, f64::max);
    let radius = major.max(1.0);
    let Some(world) = geometry.regions.iter().find(|r| r.is_world) else {
        return deck;
    };
    let Some(sid) = first_surface_id(&world.tree) else {
        return deck;
    };
    let new_card = format!(
        "{sid} SPH {} {} {} {}",
        fmt_num(center[0]),
        fmt_num(center[1]),
        fmt_num(center[2]),
        fmt_num(radius),
    );
    let mut replaced = false;
    let mut out: Vec<String> = deck
        .lines()
        .map(|l| {
            if !replaced && is_surface_card_for(l, sid) {
                replaced = true;
                format!("{new_card}  $ auto-sized world (>=2x major dim)")
            } else {
                l.to_string()
            }
        })
        .collect();
    // If the world surface wasn't a plain card in the base text, append an override.
    if !replaced {
        return deck;
    }
    out.push(String::new());
    out.join("\n")
}

/// Guarantee the deck has a "space" region for an adjoint environment source
/// to enter from, so the user never has to define one:
///   - a void non-world region already exists → return its region index
///     (last = outermost by the viewer's convention);
///   - no void and no world (typical GUI-authored deck) → append a bounding
///     "space" sphere cell (void, excluding every existing cell) plus an
///     `imp=0` world cell outside it, and return the space region's index;
///   - a world exists but no void gap → no safe automatic choice; `None`.
/// Returns the (possibly augmented) deck text and the space region index
/// (parser region order == cell-card order, so appended cells index from
/// the current region count).
pub(crate) fn ensure_space_region(deck: &str) -> Result<(String, Option<usize>)> {
    ensure_space_region_enclosing(deck, &[])
}

/// As [`ensure_space_region`], but the appended world sphere is also grown until
/// it contains every point in `enclose` (with margin).
///
/// A forward beam is born at a point the user picks in the run form, which is
/// routinely well outside the parts — the default pencil source sits 20 cm back
/// on -z while a GUI scene's auto world is only as large as the geometry. A
/// particle born where no region claims it is killed at birth (`which_region`
/// returns None in `track.rs`), so the run silently produced no tracks and zero
/// dose. Sizing the world around the source keeps that from being a trap.
pub(crate) fn ensure_space_region_enclosing(
    deck: &str,
    enclose: &[[f64; 3]],
) -> Result<(String, Option<usize>)> {
    let geometry = parse_geometry(deck)
        .map_err(|e| anyhow::anyhow!("parse geometry for space region: {e}"))?;
    if let Some((idx, _)) = geometry
        .regions
        .iter()
        .enumerate()
        .rev()
        .find(|(_, r)| r.is_void && !r.is_world)
    {
        return Ok((deck.to_string(), Some(idx)));
    }
    if geometry.regions.iter().any(|r| r.is_world) {
        return Ok((deck.to_string(), None));
    }
    if geometry.regions.is_empty() {
        return Ok((deck.to_string(), None));
    }

    // Bounding box of everything (same sizing rule as `auto_size_world`).
    let resolved = resolved_for_bounds(&geometry);
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    let mut any = false;
    for id in 0..resolved.regions.len() {
        let Some(a) = resolved.region_aabb(id) else {
            continue;
        };
        if !a.is_valid() || !a.min.iter().chain(a.max.iter()).all(|v| v.is_finite()) {
            continue;
        }
        any = true;
        for k in 0..3 {
            min[k] = min[k].min(a.min[k]);
            max[k] = max[k].max(a.max[k]);
        }
    }
    if !any {
        return Ok((deck.to_string(), None));
    }
    let center = [
        0.5 * (min[0] + max[0]),
        0.5 * (min[1] + max[1]),
        0.5 * (min[2] + max[2]),
    ];
    // Hull sphere: tight bound of the assembly (bbox half-diagonal + margin).
    // The interior/space split matters physically: the environment source J(E)
    // applies ONLY outside the hull. Interior cavities and inter-part gaps get
    // their own void cell — mc3d kills particles at unclaimed points, and
    // letting the space cell claim a detector cavity would score the
    // UNSHIELDED environment right at the detector.
    let half_diag = 0.5 * ((0..3).map(|k| (max[k] - min[k]).powi(2)).sum::<f64>()).sqrt();
    let r_hull = (half_diag * 1.05).max(0.5);
    let mut r_world = (2.0 * r_hull).max(1.0);
    // Grow past any point that must live inside the world (e.g. a beam origin).
    for p in enclose {
        let d = ((0..3).map(|k| (p[k] - center[k]).powi(2)).sum::<f64>()).sqrt();
        r_world = r_world.max(d * 1.25 + 1.0);
    }

    // Next free surface/cell numbers + the existing cell ids to exclude, scanned
    // straight from the card text (first token = number; second token alphabetic
    // for surfaces, numeric material id for cells).
    let mut max_num = 0usize;
    let mut cell_ids: Vec<usize> = Vec::new();
    for line in deck.lines() {
        let mut toks = line.split_whitespace();
        let Some(first) = toks.next().and_then(|t| t.parse::<usize>().ok()) else {
            continue;
        };
        max_num = max_num.max(first);
        let second = toks.next().unwrap_or("");
        if second.parse::<usize>().is_ok() {
            cell_ids.push(first);
        }
    }
    let s_hull = max_num + 1;
    let s_world = max_num + 2;
    let c_inner = max_num + 3;
    let c_space = max_num + 4;
    let c_world = max_num + 5;
    let excludes: String = cell_ids.iter().map(|c| format!(" #{c}")).collect();

    let cxyz = format!(
        "{} {} {}",
        fmt_num(center[0]),
        fmt_num(center[1]),
        fmt_num(center[2]),
    );
    let mut out = deck.to_string();
    if !out.ends_with('\n') {
        out.push('\n');
    }
    out.push_str("c --- interior void + space + world appended for the adjoint run (auto) ---\n");
    out.push_str(&format!("{s_hull} SPH {cxyz} {}\n", fmt_num(r_hull)));
    out.push_str(&format!("{s_world} SPH {cxyz} {}\n", fmt_num(r_world)));
    out.push_str(&format!(
        "{c_inner} 0 -{s_hull}{excludes} imp=1 $ interior void (auto)\n"
    ));
    out.push_str(&format!(
        "{c_space} 0 -{s_world} {s_hull} imp=1 $ space (auto)\n"
    ));
    out.push_str(&format!("{c_world} 0 {s_world} imp=0 $ world (auto)\n"));

    // Cells append in order interior/space/world → the SPACE region index is
    // the pre-existing count + 1. Re-parse to make sure the result is valid.
    let check = parse_geometry(&out)
        .map_err(|e| anyhow::anyhow!("auto space region produced an invalid deck: {e}"))?;
    let idx = geometry.regions.len() + 1;
    if check.regions.get(idx).map(|r| r.is_void && !r.is_world) != Some(true) {
        anyhow::bail!("auto space region landed at an unexpected index");
    }
    Ok((out, Some(idx)))
}

/// MCNP surface card for a surface numbered `n`.
pub(crate) fn surface_card(n: usize, surface: &Surface) -> Result<String> {
    Ok(match surface {
        Surface::Rpp {
            xmin,
            xmax,
            ymin,
            ymax,
            zmin,
            zmax,
        } => format!(
            "{n} RPP {} {} {} {} {} {}",
            fmt_num(*xmin),
            fmt_num(*xmax),
            fmt_num(*ymin),
            fmt_num(*ymax),
            fmt_num(*zmin),
            fmt_num(*zmax),
        ),
        Surface::Rcc {
            vx,
            vy,
            vz,
            hx,
            hy,
            hz,
            r,
        } => format!(
            "{n} RCC {} {} {} {} {} {} {}",
            fmt_num(*vx),
            fmt_num(*vy),
            fmt_num(*vz),
            fmt_num(*hx),
            fmt_num(*hy),
            fmt_num(*hz),
            fmt_num(*r),
        ),
        Surface::Sph { cx, cy, cz, r } | Surface::S { cx, cy, cz, r } => format!(
            "{n} SPH {} {} {} {}",
            fmt_num(*cx),
            fmt_num(*cy),
            fmt_num(*cz),
            fmt_num(*r),
        ),
        Surface::So(r) => format!("{n} SO {}", fmt_num(*r)),
        Surface::BoxMb { v, a1, a2, a3 } => {
            let trip =
                |x: &[f64; 3]| format!("{} {} {}", fmt_num(x[0]), fmt_num(x[1]), fmt_num(x[2]));
            format!("{n} BOX {} {} {} {}", trip(v), trip(a1), trip(a2), trip(a3))
        }
        Surface::MeshRef {
            file,
            part,
            instance,
            scale,
            rotate,
            offset,
        } => {
            let mut card = format!("{n} MESH file={file}");
            if let Some(p) = part {
                card.push_str(&format!(" part={p}"));
            }
            if let Some(i) = instance {
                card.push_str(&format!(" instance={i}"));
            }
            if *scale != 1.0 {
                card.push_str(&format!(" scale={}", fmt_num(*scale)));
            }
            // Emitted before offset so the card reads in application order.
            if let Some(r) = rotate.filter(|r| r.iter().any(|a| *a != 0.0)) {
                card.push_str(&format!(
                    " rotate={},{},{}",
                    fmt_num(r[0]),
                    fmt_num(r[1]),
                    fmt_num(r[2])
                ));
            }
            if *offset != [0.0; 3] {
                card.push_str(&format!(
                    " offset={},{},{}",
                    fmt_num(offset[0]),
                    fmt_num(offset[1]),
                    fmt_num(offset[2])
                ));
            }
            card
        }
        other => bail!("cannot emit deck for surface {other:?}"),
    })
}

/// MCNP region expression for a CSG node (intersection = juxtaposition,
/// union = `:`, complement = `#`, halfspace = signed surface number).
pub(crate) fn region_expr(node: &RegionNode) -> String {
    match node {
        RegionNode::Halfspace { surface_id, sense } => match sense {
            Sense::Negative => format!("-{surface_id}"),
            Sense::Positive => format!("{surface_id}"),
        },
        RegionNode::Intersection(children) => children
            .iter()
            .map(wrap_child)
            .collect::<Vec<_>>()
            .join(" "),
        RegionNode::Union(children) => children
            .iter()
            .map(wrap_child)
            .collect::<Vec<_>>()
            .join(" : "),
        RegionNode::Complement(child) => format!("#({})", region_expr(child)),
    }
}

/// Parenthesise a union nested inside another operator so precedence is preserved.
fn wrap_child(node: &RegionNode) -> String {
    match node {
        RegionNode::Union(_) => format!("({})", region_expr(node)),
        _ => region_expr(node),
    }
}

/// Largest cell number in a deck (cards whose second field is an integer material).
fn max_cell_number(text: &str) -> usize {
    let mut max = 0usize;
    for raw in text.lines() {
        let line = raw.split('$').next().unwrap_or("").trim();
        if line.is_empty() {
            continue;
        }
        let tokens: Vec<&str> = line.split_whitespace().collect();
        let first = tokens[0];
        if first.eq_ignore_ascii_case("c") || first.to_ascii_uppercase().starts_with("FC") {
            continue;
        }
        if tokens.len() >= 2 {
            if let (Ok(id), Ok(_material)) = (tokens[0].parse::<usize>(), tokens[1].parse::<i64>())
            {
                max = max.max(id);
            }
        }
    }
    max
}

/// Compact number formatting: integers without a trailing `.0`, else trimmed.
fn fmt_num(v: f64) -> String {
    if v == v.trunc() && v.abs() < 1e15 {
        format!("{}", v as i64)
    } else {
        let s = format!("{v:.6}");
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

/// Rewrite the material id + density of one MCNP cell card in `deck_text`, leaving the
/// geometry, importance, and `$` comment intact. Used to reassign a base-deck cell's
/// material from the viewer (the modified deck text becomes the new source of truth).
///
/// A cell card is `CELL MAT [DENSITY] <geometry…>`; a surface card (`1 SO 1.0`) has a
/// mnemonic where the material would be, so it is left untouched. Material `0` is void
/// (no density token); a non-void material carries a density.
pub fn set_cell_material(deck_text: &str, cell: usize, material_id: usize, density: f64) -> String {
    let ends_nl = deck_text.ends_with('\n');
    let out: Vec<String> = deck_text
        .lines()
        .map(|line| {
            let (main, comment) = match line.split_once('$') {
                Some((m, c)) => (m, Some(c)),
                None => (line, None),
            };
            let toks: Vec<&str> = main.split_whitespace().collect();
            // Cell card iff it starts with our cell number and the 2nd token is an
            // integer material id (surface cards have a mnemonic like `SO`/`PX` there).
            let is_target = toks.len() >= 2
                && toks[0].parse::<usize>() == Ok(cell)
                && toks[1].parse::<i64>().is_ok();
            if !is_target {
                return line.to_string();
            }
            let old_mat: i64 = toks[1].parse().unwrap_or(-1);
            let geom_start = if old_mat == 0 { 2 } else { 3 };
            let mut s = String::new();
            s.push_str(toks[0]);
            s.push(' ');
            s.push_str(&material_id.to_string());
            if material_id != 0 {
                // Negative: a mass density in g/cm³ (positive would be atoms/b-cm).
                s.push_str(" -");
                s.push_str(&fmt_num(density.abs()));
            }
            for g in &toks[geom_start.min(toks.len())..] {
                s.push(' ');
                s.push_str(g);
            }
            if let Some(c) = comment {
                s.push_str(" $");
                s.push_str(c);
            }
            s
        })
        .collect();
    let mut joined = out.join("\n");
    if ends_nl {
        joined.push('\n');
    }
    joined
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A volume detector inside another shape must win the containment test.
    ///
    /// Regression for a run that scored exactly zero: two concentric spheres,
    /// the inner one a Si volume detector, emitted as `-1` and `-2` with no
    /// exclusion. `which_region` takes the first match, so every point in the
    /// detector resolved to the outer shield, the detector had no volume, and
    /// the dose came back 0.0 with no error anywhere.
    #[test]
    fn a_volume_detector_is_cut_out_of_the_shape_enclosing_it() {
        let shapes = vec![
            UserShape::Sphere {
                center: [0.0, 0.0, 0.0],
                radius: 0.4,
                thickness: 0.0,
                material_id: 182,
                density: 2.6989,
                name: Some("shield".into()),
                overlap_priority: 0,
                void: false,
            },
            UserShape::Sphere {
                center: [0.0, 0.0, 0.0],
                radius: 0.1,
                thickness: 0.0,
                material_id: 88,
                density: 2.33,
                name: Some("det".into()),
                overlap_priority: 0,
                void: false,
            },
        ];
        // The detector is the second GUI shape, so region index 1.
        let vds = [crate::scene::VolumeDetector {
            region_id: 1,
            name: Some("scoring".into()),
        }];
        let deck = emit_deck_with_all_detectors(None, &shapes, &[], &vds, false).expect("emit");

        let shield_line = deck
            .lines()
            .find(|l| l.contains("$ shield"))
            .expect("shield cell");
        assert!(
            shield_line.contains("#2"),
            "the enclosing shape must exclude the detector cell: {shield_line}"
        );
        let det_line = deck
            .lines()
            .find(|l| l.contains("$ det"))
            .expect("det cell");
        assert!(
            !det_line.contains('#'),
            "nothing is subtracted from the detector itself: {det_line}"
        );

        // The point of the exercise: containment now resolves to the detector.
        let g = parse_geometry(&deck).expect("re-parse");
        let inside = geometry::DVec3::new(0.0, 0.0, 0.05);
        let region = g.which_region(inside).expect("a region at the centre");
        assert_eq!(
            g.regions[region].material_id, 88,
            "a point inside the detector resolved to {} (material {}), not the detector",
            g.regions[region].name, g.regions[region].material_id
        );
    }

    fn ball(x: f64, radius: f64, material_id: usize, overlap_priority: i32) -> UserShape {
        UserShape::Sphere {
            center: [x, 0.0, 0.0],
            radius,
            thickness: 0.0,
            material_id,
            density: 2.0,
            name: None,
            overlap_priority,
            void: false,
        }
    }

    /// Material a run finds at `x` on the x axis.
    fn material_at(deck: &str, x: f64) -> usize {
        let g = parse_geometry(deck).expect("re-parse");
        let id = g
            .which_region(geometry::DVec3::new(x, 0.0, 0.0))
            .expect("a region");
        g.regions[id].material_id
    }

    #[test]
    fn the_run_deck_gives_an_overlap_to_the_shape_the_user_chose() {
        // Three balls in a row: 0-1 share x = 0.75, 1-2 share x = 2.25.
        let deck = |p: [i32; 3]| {
            let shapes = [
                ball(0.0, 1.0, 11, p[0]),
                ball(1.5, 1.0, 12, p[1]),
                ball(3.0, 1.0, 13, p[2]),
            ];
            emit_deck(None, &shapes).unwrap()
        };
        for (p, left, right) in [
            ([0, 0, 0], 11, 12),
            ([0, 1, 0], 12, 12),
            ([1, 0, 1], 11, 13),
            ([0, 1, 2], 12, 13),
        ] {
            let d = deck(p);
            assert_eq!(material_at(&d, 0.75), left, "{p:?}\n{d}");
            assert_eq!(material_at(&d, 2.25), right, "{p:?}\n{d}");
            // Nothing is lost outside the shared volumes.
            for (x, m) in [(0.0, 11), (1.5, 12), (3.0, 13)] {
                assert_eq!(material_at(&d, x), m, "{p:?}\n{d}");
            }
        }
    }

    /// A shield added inside a base deck's cell, or the void around it, used to
    /// be transported as that cell: the deck's cells come first.
    #[test]
    fn an_added_shape_replaces_the_base_cell_it_sits_in() {
        // Cell 20 is written with a union and a cell complement on purpose.
        let base = "1 SO 5\n2 SO 10\n3 SO 4\n10 1 -2.7 -1 imp=1.0 $ core\n\
                    20 0 -3 : -2 #10 imp=1.0\n30 0 2 imp=0.0\n";
        for x in [0.0, 5.0, 7.0] {
            let d = emit_deck(Some(base), &[ball(x, 1.0, 74, 0)]).unwrap();
            for dx in [-0.9, 0.0, 0.9] {
                assert_eq!(material_at(&d, x + dx), 74, "x = {x}\n{d}");
            }
            assert_eq!(material_at(&d, -4.5), 1, "the core keeps the rest\n{d}");
            assert_eq!(material_at(&d, -8.0), 0, "the void keeps the rest\n{d}");
            assert!(d.contains("$ core"), "comments survive\n{d}");
        }
    }

    #[test]
    fn a_base_cell_the_shapes_do_not_reach_keeps_its_card() {
        let base = "1 SO 1\n2 SO 50\n10 1 -2.7 -1 imp=1.0\n20 0 1 -2 imp=1.0\n30 0 2 imp=0.0\n";
        let d = emit_deck(Some(base), &[ball(20.0, 1.0, 74, 0)]).unwrap();
        assert!(d.contains("\n10 1 -2.7 -1 imp=1.0\n"), "{d}");
        assert!(d.contains("\n20 0 1 -2 #31 imp=1.0\n"), "{d}");
        assert!(d.contains("\n30 0 2 imp=0.0\n"), "{d}");
    }

    /// Without a volume detector nothing is subtracted — the emitter must not
    /// start rewriting geometry for every scene that has nested shapes.
    #[test]
    fn shapes_are_untouched_when_no_volume_detector_is_bound() {
        let shapes = vec![
            UserShape::Sphere {
                center: [0.0, 0.0, 0.0],
                radius: 0.4,
                thickness: 0.0,
                material_id: 182,
                density: 2.6989,
                name: Some("outer".into()),
                overlap_priority: 0,
                void: false,
            },
            UserShape::Sphere {
                center: [0.0, 0.0, 0.0],
                radius: 0.1,
                thickness: 0.0,
                material_id: 88,
                density: 2.33,
                name: Some("inner".into()),
                overlap_priority: 0,
                void: false,
            },
        ];
        let deck = emit_deck_with_all_detectors(None, &shapes, &[], &[], false).expect("emit");
        for line in deck
            .lines()
            .filter(|l| l.contains("$ outer") || l.contains("$ inner"))
        {
            assert!(!line.contains('#'), "unexpected subtraction: {line}");
        }
    }

    #[test]
    fn space_region_appended_for_worldless_gui_deck() {
        // Same shape a GUI-only scene emits: one shell cell, no void, no world.
        let deck = "c gui deck\n1 SPH 0 0 0 3\n2 SPH 0 0 0 2.8\n1 182 -2.7 -1 2 imp=1.0 $ shell\n";
        let (out, idx) = ensure_space_region(deck).unwrap();
        assert_eq!(idx, Some(2), "space follows shell + interior void");
        let g = parse_geometry(&out).unwrap();
        assert_eq!(g.regions.len(), 4, "shell + interior void + space + world");
        let interior = &g.regions[1];
        let space = &g.regions[2];
        assert!(interior.is_void && !interior.is_world);
        assert!(space.is_void && !space.is_world);
        assert!(g.regions[3].is_world);
        use glam::DVec3;
        // Detector cavity (inside the shell) is INTERIOR void, never space —
        // the environment source must not exist unshielded at the detector.
        let cavity = DVec3::new(0.0, 0.0, 0.0);
        assert!(interior.tree.contains(cavity, &g.surfaces));
        assert!(!space.tree.contains(cavity, &g.surfaces));
        // The shell wall belongs to the shell cell only.
        let wall = DVec3::new(2.9, 0.0, 0.0);
        assert!(!interior.tree.contains(wall, &g.surfaces));
        assert!(!space.tree.contains(wall, &g.surfaces));
        // Outside the hull (bbox half-diagonal ≈ 5.46) but inside the world
        // sphere IS space.
        let outside = DVec3::new(6.0, 0.0, 0.0);
        assert!(space.tree.contains(outside, &g.surfaces));
        assert!(!interior.tree.contains(outside, &g.surfaces));
    }

    #[test]
    fn space_region_reuses_existing_void() {
        // Cavity (void) + shell + world: the outermost void is the source region.
        let deck = "1 SPH 0 0 0 2.8\n2 SPH 0 0 0 3\n3 SPH 0 0 0 10\n\
             1 0 -1 imp=1\n2 182 -2.7 -2 1 imp=1\n3 0 -3 2 imp=1\n4 0 3 imp=0\n";
        let (out, idx) = ensure_space_region(deck).unwrap();
        assert_eq!(out, deck, "deck untouched");
        assert_eq!(idx, Some(2), "outermost void (cell 3) is region index 2");
    }

    const BASE: &str = "\
c base concentric spheres
1 SO 5
2 SO 10
10 1 -2.7 -1 imp=1.0
20 0 1 -2 imp=1.0
30 0 2 imp=0.0
";

    const BASE_WITH_POINT: &str = "\
c base concentric spheres with a point detector
1 SO 5
2 SO 10
10 1 -2.7 -1 imp=1.0
20 0 1 -2 imp=1.0
30 0 2 imp=0.0
FC1 TYPE POINT 0 0 0
";

    #[test]
    fn set_cell_material_rewrites_only_target_cell() {
        // void cell 20 → material 182 @ 2.699; surfaces & comment preserved; card 10 & the
        // `2 SO 10` surface (shares no cell id) untouched.
        let deck =
            "1 SO 5\n2 SO 10\n10 1 -2.7 -1 imp=1.0\n20 0 1 -2 imp=1.0 $ shell\n30 0 2 imp=0.0\n";
        let out = set_cell_material(deck, 20, 182, 2.699);
        assert!(
            out.contains("20 182 -2.699 1 -2 imp=1.0 $ shell"),
            "got:\n{out}"
        );
        assert!(out.contains("10 1 -2.7 -1 imp=1.0"));
        assert!(out.contains("2 SO 10"));
        // Reassign a material cell to void drops the density token.
        let void = set_cell_material(&out, 10, 0, 0.0);
        assert!(void.contains("10 0 -1 imp=1.0"), "got:\n{void}");
    }

    #[test]
    fn appends_solid_and_hollow_shapes() {
        let shapes = vec![
            UserShape::Sphere {
                center: [20.0, 0.0, 0.0],
                radius: 8.0,
                thickness: 0.0,
                material_id: 3,
                density: 1.0,
                name: Some("ball".into()),
                overlap_priority: 0,
                void: false,
            },
            UserShape::Box {
                center: [0.0, 0.0, 0.0],
                size: [10.0, 10.0, 10.0],
                rotation: None,
                thickness: 1.0,
                material_id: 5,
                density: 2.7,
                name: None,
                overlap_priority: 0,
                void: false,
            },
        ];
        let deck = emit_deck(Some(BASE), &shapes).unwrap();
        // Base preserved.
        assert!(deck.contains("c base concentric spheres"));
        // New surfaces use numbers above the base max (3 = next after 1,2).
        assert!(deck.contains("3 SPH 20 0 0 8"));
        assert!(deck.contains("RPP -5 5 -5 5 -5 5")); // outer box
        assert!(deck.contains("RPP -4 4 -4 4 -4 4")); // inner (hollow) box
                                                      // New cell numbers start above 30.
        assert!(deck.contains("31 3 -1 -3 imp=1.0"));
        // Hollow box cell = inside outer AND outside inner: "-outer inner".
        assert!(deck.contains("32 5 -2.7 -4 5 imp=1.0") || deck.contains("32 5 -2.7 -4 5 "));
    }

    #[test]
    fn auto_sizes_and_recenters_world_for_negative_geometry() {
        // A box far into negative x, well beyond the fixed SO 10 world.
        let shapes = vec![UserShape::Box {
            center: [-30.0, 0.0, 0.0],
            size: [20.0, 20.0, 20.0],
            rotation: None,
            thickness: 0.0,
            material_id: 5,
            density: 2.7,
            name: None,
            overlap_priority: 0,
            void: false,
        }];
        let deck = emit_deck(Some(BASE), &shapes).unwrap();
        // World surface 2 (was `SO 10` at origin) becomes an auto-sized, recentered SPH.
        assert!(deck.contains("2 SPH"), "world not auto-sized:\n{deck}");
        assert!(
            !deck.contains("2 SO 10"),
            "fixed world still present:\n{deck}"
        );
        // The emitted deck parses and the world now CONTAINS the negative-coord shape
        // (a point in the box is NOT in the kill/world region).
        let g = parse_geometry(&deck).unwrap();
        use glam::DVec3;
        let world = g.regions.iter().find(|r| r.is_world).unwrap();
        assert!(
            !world
                .tree
                .contains(DVec3::new(-38.0, 0.0, 0.0), &g.surfaces),
            "shape at negative x falls outside the world (would be killed)"
        );
    }

    #[test]
    fn round_trips_through_the_parser() {
        let shapes = vec![UserShape::Sphere {
            center: [0.0, 0.0, 0.0],
            radius: 8.0,
            thickness: 2.0,
            material_id: 3,
            density: 1.0,
            name: Some("shell".into()),
            overlap_priority: 0,
            void: false,
        }];
        let deck = emit_deck(Some(BASE), &shapes).unwrap();
        // The emitted deck must parse, with the extra region present.
        let g = parse_geometry(&deck).unwrap();
        assert_eq!(g.regions.len(), 4); // 3 base + 1 shape
        let shell = g.regions.last().unwrap();
        // Hollow shell membership preserved after round-trip.
        use glam::DVec3;
        assert!(!shell.tree.contains(DVec3::ZERO, &g.surfaces));
        assert!(shell.tree.contains(DVec3::new(7.0, 0.0, 0.0), &g.surfaces));
    }

    #[test]
    fn rotated_box_round_trips_as_box_card() {
        let shapes = vec![UserShape::Box {
            center: [0.0, 0.0, 0.0],
            size: [4.0, 4.0, 4.0],
            rotation: Some([0.0, 0.0, 45.0]),
            thickness: 0.0,
            material_id: 5,
            density: 2.7,
            name: Some("tilted".into()),
            overlap_priority: 0,
            void: false,
        }];
        let deck = emit_deck(Some(BASE), &shapes).unwrap();
        assert!(deck.contains("BOX "), "no BOX card emitted:\n{deck}");
        let g = parse_geometry(&deck).unwrap();
        let tilted = g.regions.last().unwrap();
        use glam::DVec3;
        // Diamond cross-section: unrotated corner out, rotated vertex direction in.
        assert!(tilted.tree.contains(DVec3::ZERO, &g.surfaces));
        assert!(!tilted.tree.contains(DVec3::new(2.2, 2.2, 0.0), &g.surfaces));
        assert!(tilted.tree.contains(DVec3::new(2.5, 0.0, 0.0), &g.surfaces));
        // `shell` here was a copy-paste leftover from a neighbouring test, which
        // meant this whole test target had not compiled for some time — the fast
        // tier does not build -p viewer-server. The region under test is `tilted`.
        assert!(!tilted.tree.contains(DVec3::new(9.0, 0.0, 0.0), &g.surfaces));
    }

    #[test]
    fn from_scratch_has_header_and_shape() {
        let shapes = vec![UserShape::Box {
            center: [0.0, 0.0, 0.0],
            size: [2.0, 2.0, 2.0],
            rotation: None,
            thickness: 0.0,
            material_id: 1,
            density: 1.0,
            name: None,
            overlap_priority: 0,
            void: false,
        }];
        let deck = emit_deck(None, &shapes).unwrap();
        assert!(deck.contains("authored in the web viewer"));
        let g = parse_geometry(&deck).unwrap();
        assert_eq!(g.regions.len(), 1);
    }

    #[test]
    fn emits_user_point_detector_card() {
        use crate::scene::PointDetector;
        // BASE has no detectors, so the first GUI detector is FC1 and must round-trip.
        let deck = emit_deck_with_detectors(
            Some(BASE),
            &[],
            &[PointDetector {
                x: 1.0,
                y: 2.0,
                z: 3.0,
                name: None,
            }],
            false,
        )
        .unwrap();
        assert!(deck.contains("FC1 TYPE POINT 1 2 3"), "deck:\n{deck}");
        let g = parse_geometry(&deck).unwrap();
        assert!(g.detectors.iter().any(|d| d.id == 1));
    }

    #[test]
    fn omit_deck_points_drops_deck_fc_and_reemits_supplied() {
        use crate::scene::PointDetector;
        // Omitting drops the deck's own point card; the supplied (edited) detector is
        // re-emitted in its place.
        let deck = emit_deck_with_detectors(
            Some(BASE_WITH_POINT),
            &[],
            &[PointDetector {
                x: 9.0,
                y: 0.0,
                z: 0.0,
                name: None,
            }],
            true,
        )
        .unwrap();
        assert!(
            !deck.contains("TYPE POINT 0 0 0"),
            "deck kept the deck point card:\n{deck}"
        );
        assert!(
            deck.contains("TYPE POINT 9 0 0"),
            "deck missing the supplied detector:\n{deck}"
        );
        // Sanity: without the flag the deck's own point card is preserved.
        let kept = emit_deck_with_detectors(Some(BASE_WITH_POINT), &[], &[], false).unwrap();
        assert!(kept.contains("TYPE POINT 0 0 0"), "deck:\n{kept}");
    }
}
