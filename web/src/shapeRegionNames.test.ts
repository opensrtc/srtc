import { describe, expect, it } from "vitest";
import type { UserShape } from "./api";
import { shapeRegionNames } from "./tree";

const box = (name?: string): UserShape => ({
  kind: "box",
  center: [0, 0, 0],
  size: [1, 1, 1],
  thickness: 0,
  material_id: 1,
  density: 2.7,
  name,
});

describe("shapeRegionNames", () => {
  it("gives an unnamed shape the backend's shape_N name, by flatten position", () => {
    // A box added without a name is region `shape_1` in the scene. Matching it
    // against `undefined` is what reported "1 region(s) in the 3D view are not
    // in this tree — shape_1" for the only shape in the model.
    expect(shapeRegionNames([box()])).toEqual(["shape_1"]);
    expect(shapeRegionNames([box("lid"), box(), box()])).toEqual(["lid", "shape_2", "shape_3"]);
  });

  it("keeps a shape's own name", () => {
    expect(shapeRegionNames([box("chassis")])).toEqual(["chassis"]);
  });
});
