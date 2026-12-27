import { describe, expect, it } from "vitest";
import { EMPTY_FILTER, matchParts, type PartRow } from "./partFilter";
import { deckMaterialWarnings, runProblems } from "./runValidation";
import { isUnassigned, pickedMaterial, pickerValue } from "./voidMaterial";
import type { SceneModel } from "./api";

const part = (name: string, extra: object) => ({ name, material_id: 0, density: 0, ...extra });

describe("void is a choice", () => {
  it("is not the same as no material", () => {
    const fresh = part("lid", {});
    expect(isUnassigned(fresh)).toBe(true);
    expect(pickerValue(fresh)).toBeUndefined();
    const hole = { ...fresh, ...pickedMaterial(0, 1.0) };
    expect(isUnassigned(hole)).toBe(false);
    expect(pickerValue(hole)).toBe(0);
    // Giving it a material afterwards clears the choice.
    const solid = { ...hole, ...pickedMaterial(182, 2.7) };
    expect(solid).toMatchObject({ material_id: 182, density: 2.7 });
    expect(solid.void).toBeUndefined();
  });

  const scene = {
    detectors: [{ kind: "point", id: 1, name: "d", position: [0, 0, 0], material_id: 0 }],
    regions: [],
  } as unknown as SceneModel;
  const problems = (shapes: ReturnType<typeof part>[]) =>
    runProblems({
      scene,
      shapes,
      selectedIds: new Set([1]),
      detectorMaterials: { 1: { id: 88, name: "Silicon", slug: "silicon" } },
    });

  it("lets a void part run, with a warning, and stops an unassigned one", () => {
    const hole = part("hole", { void: true });
    expect(problems([hole])).toEqual([]);
    expect(deckMaterialWarnings(scene, [hole, part("lid", {})])).toEqual([
      expect.stringContaining('Part "hole" is void'),
    ]);
    expect(problems([hole, part("lid", {})])).toEqual([expect.stringContaining('"lid" has no material')]);
  });

  it("is told apart by the part filter", () => {
    const row = (id: string, extra: object) =>
      ({ id, folderPath: "", info: null, hidden: false, shape: { kind: "sphere", ...part(id, extra) } }) as unknown as PartRow;
    const rows = [row("hole", { void: true }), row("lid", {}), row("wall", { material_id: 182 })];
    expect(matchParts(rows, { ...EMPTY_FILTER, material: "unassigned" })).toEqual(["lid"]);
    expect(matchParts(rows, { ...EMPTY_FILTER, material: "void" })).toEqual(["hole"]);
    expect(matchParts(rows, { ...EMPTY_FILTER, material: 182 })).toEqual(["wall"]);
  });
});
