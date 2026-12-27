// Finding parts by what they are: name, material, CAD import state, visibility.
//
// A large imported assembly is hundreds of rows in a tree, and the things a
// user wants to act on are rarely one folder: "every part made of aluminium",
// "everything whose name contains BRACKET", "the parts the import could not
// close". This is the logic behind the navigator's filter bar; it is pure so
// it can be tested without a scene.
import type { StepImportSummary, StepPartSummary, UserShape } from "./api";
import type { ShapeRow } from "./tree";
import { isUnassigned } from "./voidMaterial";

export type PartOutcome = StepPartSummary["outcome"];

/// What the CAD import recorded about the part a `mesh_part` shape places.
export interface PartInfo {
  /// File the part came from, as uploaded.
  sourceFile: string;
  /// The part's id inside the import (the prototype).
  partId: string;
  /// The part's own name in the CAD file.
  partName: string;
  outcome: PartOutcome;
  warnings: string[];
  watertight: boolean;
  triangles: number;
  volumeCm3: number;
  /// How many times the import places this part.
  instances: number;
}

export const OUTCOME_HINT: Record<PartOutcome, string> = {
  clean: "valid B-rep, watertight mesh",
  healed: "repaired (sewing / hole filling) and now watertight",
  degraded: "not watertight — tracked with tolerant winding-number containment",
  fallback: "unrepairable; replaced by its bounding box",
  failed: "no usable mesh produced",
};

/// A part the import could not bring in as the closed solid the file describes.
export const isNonConforming = (o: PartOutcome): boolean => o !== "clean" && o !== "healed";

const geoDirOf = (file: string) => file.replace(/\/geometry\.h5$/, "");

/// Index of every import's parts, keyed for `partInfoFor`.
export type ImportIndex = Map<string, StepImportSummary>;

export function indexImports(imports: StepImportSummary[]): ImportIndex {
  return new Map(imports.map((i) => [i.geo_dir, i]));
}

/// The import record behind a shape, or null for a CSG shape and for a mesh
/// whose import is no longer on the server. Nothing is stored on the shape: the
/// link is its artifact path plus its part (or instance) id, so a project saved
/// before this existed resolves the same way.
export function partInfoFor(shape: UserShape, imports: ImportIndex): PartInfo | null {
  if (shape.kind !== "mesh_part") return null;
  const imp = imports.get(geoDirOf(shape.file));
  if (!imp) return null;
  const list = imp.instance_list ?? [];
  const partId =
    shape.part ?? (shape.instance !== undefined ? list[Number(shape.instance)]?.prototype : undefined);
  const part = imp.parts.find((p) => p.id === partId);
  if (!part) return null;
  return {
    sourceFile: imp.source_file.split("/").pop() ?? imp.source_file,
    partId: part.id,
    partName: part.name,
    outcome: part.outcome,
    warnings: part.warnings,
    watertight: part.watertight,
    triangles: part.triangles,
    volumeCm3: part.volume_cm3,
    instances: Math.max(1, list.filter((i) => i.prototype === part.id).length),
  };
}

export interface PartFilter {
  /// Matched against the part's name and the folders above it. Plain text is a
  /// case-insensitive "contains"; `/…/` is a regular expression.
  text: string;
  /// A material id, "unassigned" (no material yet), "void" (empty on purpose), or "any".
  material: "any" | "unassigned" | "void" | number;
  /// "ok" = clean or healed, "issues" = everything else the import flagged,
  /// one outcome by name, or "csg" for shapes that are not imported CAD.
  state: "any" | "ok" | "issues" | PartOutcome | "csg";
  visibility: "any" | "visible" | "hidden";
}

export const EMPTY_FILTER: PartFilter = { text: "", material: "any", state: "any", visibility: "any" };

export const filterIsEmpty = (f: PartFilter): boolean =>
  f.text.trim() === "" && f.material === "any" && f.state === "any" && f.visibility === "any";

/// A filterable part: its tree row plus what the scene and the import know.
export interface PartRow extends ShapeRow {
  info: PartInfo | null;
  hidden: boolean;
}

/// The text test of a filter. An invalid regular expression matches nothing and
/// is reported, rather than throwing while the user is still typing it.
export function textMatcher(text: string): { test: (s: string) => boolean; error?: string } {
  const t = text.trim();
  if (t === "") return { test: () => true };
  const re = /^\/(.+)\/([a-z]*)$/.exec(t);
  if (re) {
    try {
      const rx = new RegExp(re[1], re[2].includes("i") ? re[2] : re[2] + "i");
      return { test: (s) => rx.test(s) };
    } catch (e) {
      return { test: () => false, error: e instanceof Error ? e.message : String(e) };
    }
  }
  const needle = t.toLowerCase();
  return { test: (s) => s.toLowerCase().includes(needle) };
}

export function displayName(row: ShapeRow): string {
  return row.shape.name ?? (row.shape.kind === "mesh_part" ? `STEP ${row.shape.part ?? "part"}` : row.shape.kind);
}

/// Ids of the rows a filter matches, in tree order.
export function matchParts(rows: PartRow[], f: PartFilter): string[] {
  const text = textMatcher(f.text);
  return rows
    .filter((r) => {
      if (f.text.trim() !== "") {
        const name = displayName(r);
        const hay = [name, r.folderPath ? `${r.folderPath}/${name}` : "", r.info?.partName ?? ""];
        if (!hay.some((h) => h !== "" && text.test(h))) return false;
      }
      if (f.material !== "any" && materialKey(r.shape) !== f.material) return false;
      if (f.state !== "any") {
        const o = r.info?.outcome;
        if (f.state === "csg") {
          if (r.shape.kind === "mesh_part") return false;
        } else if (o === undefined) return false;
        else if (f.state === "ok" ? isNonConforming(o) : f.state === "issues" ? !isNonConforming(o) : o !== f.state)
          return false;
      }
      if (f.visibility !== "any" && (f.visibility === "hidden") !== r.hidden) return false;
      return true;
    })
    .map((r) => r.id);
}

type MaterialKey = number | "unassigned" | "void";

const materialKey = (s: ShapeRow["shape"]): MaterialKey =>
  isUnassigned(s) ? "unassigned" : s.void ? "void" : s.material_id;

/// Materials in use, most-used first, for the filter's material list.
export function materialsInUse(rows: ShapeRow[]): { id: MaterialKey; count: number }[] {
  const n = new Map<MaterialKey, number>();
  for (const r of rows) n.set(materialKey(r.shape), (n.get(materialKey(r.shape)) ?? 0) + 1);
  const order = (id: MaterialKey) => (typeof id === "number" ? id : 0);
  return [...n.entries()]
    .map(([id, count]) => ({ id, count }))
    .sort((a, b) => b.count - a.count || order(a.id) - order(b.id));
}

/// Next selection after a click on `id`: a plain click selects it alone, ctrl /
/// cmd toggles it, shift extends from the last-clicked row through `order`.
export function clickSelection(
  current: ReadonlySet<string>,
  id: string,
  mods: { toggle: boolean; range: boolean },
  order: string[],
  anchor: string | null,
): Set<string> {
  if (mods.range && anchor && anchor !== id) {
    const a = order.indexOf(anchor);
    const b = order.indexOf(id);
    if (a >= 0 && b >= 0) {
      const next = new Set(mods.toggle ? current : []);
      for (const x of order.slice(Math.min(a, b), Math.max(a, b) + 1)) next.add(x);
      return next;
    }
  }
  if (mods.toggle) {
    const next = new Set(current);
    if (next.has(id)) next.delete(id);
    else next.add(id);
    return next;
  }
  return new Set([id]);
}
