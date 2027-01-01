import { describe, expect, it } from "vitest";
import type { StepImportSummary, UserShape } from "./api";
import {
  clickSelection,
  EMPTY_FILTER,
  indexImports,
  matchParts,
  materialsInUse,
  partInfoFor,
  textMatcher,
  type PartRow,
} from "./partFilter";
import {
  emptyRoot,
  flattenTree,
  moveShapesToNewGroup,
  removeNodes,
  shapeRows,
  updateShapes,
  type GroupNode,
} from "./tree";

const imp: StepImportSummary = {
  geo_dir: "step/abc",
  source_file: "/up/bus.step",
  created_unix: 0,
  totals: { parts: 3, clean: 1, healed: 0, degraded: 1, failed: 1 },
  parts: [
    { id: "p0", name: "BRACKET_L", outcome: "clean", triangles: 12, watertight: true, volume_cm3: 2, warnings: [] },
    { id: "p1", name: "COVER", outcome: "degraded", triangles: 40, watertight: false, volume_cm3: 5, warnings: ["open edge"] },
    { id: "p2", name: "GASKET", outcome: "failed", triangles: 0, watertight: false, volume_cm3: 0, warnings: [] },
  ],
  instances: 3,
  instance_list: [
    { path: "bus/BRACKET_L", prototype: "p0" },
    { path: "bus/BRACKET_L", prototype: "p0" },
    { path: "bus/COVER", prototype: "p1" },
  ],
};
type Mesh = Extract<UserShape, { kind: "mesh_part" }>;
const mesh = (part: string, name: string, material_id = 0): Mesh => ({
  kind: "mesh_part",
  file: "step/abc/geometry.h5",
  part,
  offset: [0, 0, 0],
  material_id,
  density: 1,
  name,
});
const box: UserShape = { kind: "box", center: [0, 0, 0], size: [1, 1, 1], thickness: 0, material_id: 13, density: 2.7, name: "plate" };

const root: GroupNode = {
  ...emptyRoot(),
  children: [
    { kind: "shape", id: "s-box", shape: box },
    {
      kind: "group",
      id: "g-bus",
      name: "bus",
      translate: [10, 0, 0],
      children: [
        { kind: "shape", id: "s-a", shape: mesh("p0", "BRACKET_L", 13) },
        { kind: "shape", id: "s-b", shape: mesh("p1", "COVER") },
        { kind: "shape", id: "s-c", shape: mesh("p2", "GASKET") },
      ],
    },
  ],
};
const idx = indexImports([imp]);
const rows = (hidden: string[] = []): PartRow[] =>
  shapeRows(root).map((r) => ({ ...r, info: partInfoFor(r.shape, idx), hidden: hidden.includes(r.id) }));

describe("partInfoFor", () => {
  it("resolves a mesh shape to its import record, by part or by instance index", () => {
    expect(partInfoFor(mesh("p0", "x"), idx)).toMatchObject({
      sourceFile: "bus.step",
      outcome: "clean",
      instances: 2,
      volumeCm3: 2,
    });
    const byInstance: Mesh = { ...mesh("", "x"), part: undefined, instance: "2" };
    expect(partInfoFor(byInstance, idx)?.partName).toBe("COVER");
  });
  it("has nothing for a CSG shape or an import that is gone", () => {
    expect(partInfoFor(box, idx)).toBeNull();
    expect(partInfoFor({ ...mesh("p0", "x"), file: "step/zzz/geometry.h5" }, idx)).toBeNull();
  });
});

describe("matchParts", () => {
  it("matches a name fragment, case-insensitively, including the folder path", () => {
    expect(matchParts(rows(), { ...EMPTY_FILTER, text: "bracket" })).toEqual(["s-a"]);
    expect(matchParts(rows(), { ...EMPTY_FILTER, text: "bus/" })).toEqual(["s-a", "s-b", "s-c"]);
    expect(matchParts(rows(), { ...EMPTY_FILTER, text: "/^(cover|gasket)$/" })).toEqual(["s-b", "s-c"]);
  });
  it("filters by material, including unassigned", () => {
    expect(matchParts(rows(), { ...EMPTY_FILTER, material: 13 })).toEqual(["s-box", "s-a"]);
    expect(matchParts(rows(), { ...EMPTY_FILTER, material: "unassigned" })).toEqual(["s-b", "s-c"]);
  });
  it("filters by import state", () => {
    expect(matchParts(rows(), { ...EMPTY_FILTER, state: "issues" })).toEqual(["s-b", "s-c"]);
    expect(matchParts(rows(), { ...EMPTY_FILTER, state: "ok" })).toEqual(["s-a"]);
    expect(matchParts(rows(), { ...EMPTY_FILTER, state: "failed" })).toEqual(["s-c"]);
    expect(matchParts(rows(), { ...EMPTY_FILTER, state: "csg" })).toEqual(["s-box"]);
  });
  it("combines conditions, and filters on visibility", () => {
    expect(matchParts(rows(["s-b"]), { ...EMPTY_FILTER, visibility: "hidden" })).toEqual(["s-b"]);
    expect(matchParts(rows(["s-b"]), { ...EMPTY_FILTER, state: "issues", visibility: "visible" })).toEqual(["s-c"]);
  });
  it("an unfinished regular expression matches nothing and says why", () => {
    const m = textMatcher("/(/");
    expect(m.error).toBeTruthy();
    expect(matchParts(rows(), { ...EMPTY_FILTER, text: "/(/" })).toEqual([]);
  });
  it("lists the materials in use, most used first", () => {
    expect(materialsInUse(rows())).toEqual([
      { id: "unassigned", count: 2 },
      { id: 13, count: 2 },
    ]);
    // Unequal counts, with the rarer one first in the list.
    const keyed = (id: number | "unassigned") => rows().filter((r) => materialsInUse([r])[0].id === id);
    expect(materialsInUse([keyed("unassigned")[0], ...keyed(13)])).toEqual([
      { id: 13, count: 2 },
      { id: "unassigned", count: 1 },
    ]);
  });
});

describe("clickSelection", () => {
  const order = ["a", "b", "c", "d"];
  it("selects one, toggles with ctrl, extends with shift", () => {
    expect([...clickSelection(new Set(["a"]), "c", { toggle: false, range: false }, order, "a")]).toEqual(["c"]);
    expect([...clickSelection(new Set(["a"]), "c", { toggle: true, range: false }, order, "a")]).toEqual(["a", "c"]);
    expect([...clickSelection(new Set(["a", "c"]), "c", { toggle: true, range: false }, order, "a")]).toEqual(["a"]);
    expect([...clickSelection(new Set(["b"]), "d", { toggle: false, range: true }, order, "b")]).toEqual(["b", "c", "d"]);
  });
});

describe("bulk tree edits", () => {
  const ids = new Set(["s-a", "s-b"]);
  it("edits a set of shapes in one pass", () => {
    const next = updateShapes(root, ids, (s) => ({ ...s, material_id: 26 }));
    expect(shapeRows(next).map((r) => r.shape.material_id)).toEqual([13, 26, 26, 0]);
  });
  it("removes a set of shapes and keeps the folder", () => {
    const next = removeNodes(root, ids);
    expect(shapeRows(next).map((r) => r.id)).toEqual(["s-box", "s-c"]);
    expect(next.children.some((c) => c.id === "g-bus")).toBe(true);
  });
  it("moves shapes to a new folder without moving them in the world", () => {
    const before = flattenTree(root);
    const next = moveShapesToNewGroup(root, ids, "picked");
    const rowsAfter = shapeRows(next);
    expect(rowsAfter.filter((r) => r.folderPath === "picked").map((r) => r.id)).toEqual(["s-a", "s-b"]);
    const after = flattenTree(next);
    const offsetOf = (list: UserShape[], name: string) => {
      const s = list.find((x) => x.name === name);
      return s && s.kind === "mesh_part" ? s.offset : null;
    };
    expect(offsetOf(after, "BRACKET_L")).toEqual(offsetOf(before, "BRACKET_L"));
    expect(offsetOf(after, "BRACKET_L")).toEqual([10, 0, 0]);
  });
});
