import { describe, expect, it } from "vitest";
import type { IntegrityModel, OverlapView, UserShape } from "./api";
import { chooseOwner, cutAwayEntirely, openSurfaces, overlapOrder, shortNames } from "./overlaps";

const shapes = (...priorities: (number | undefined)[]): UserShape[] =>
  priorities.map((overlap_priority) => ({
    kind: "sphere",
    center: [0, 0, 0],
    radius: 1,
    thickness: 0,
    material_id: 1,
    density: 2.7,
    overlap_priority,
  }));

/** The server's answer for these shapes: region = shape + 3 deck cells. */
const overlapsOf = (list: UserShape[], pairs: [number, number][]): OverlapView[] => {
  const order = overlapOrder(list);
  return pairs.map(([a, b]) => ({
    region_a: a + 3,
    region_b: b + 3,
    name_a: `s${a}`,
    name_b: `s${b}`,
    overlap_cm3: 1,
    owner: (order.indexOf(a) < order.indexOf(b) ? a : b) + 3,
    shape_a: a,
    shape_b: b,
    same_material: false,
  }));
};

const owners = (list: UserShape[], pairs: [number, number][]) =>
  overlapsOf(list, pairs).map((o) => o.owner - 3);

const choose = (list: UserShape[], pairs: [number, number][], w: number, l: number): UserShape[] => {
  const changed = chooseOwner(list, overlapsOf(list, pairs), w, l);
  return list.map((s, i) => (changed.has(i) ? { ...s, overlap_priority: changed.get(i) } : s));
};

describe("chooseOwner", () => {
  it("gives the overlap to the chosen part, and back again", () => {
    const pairs: [number, number][] = [[0, 1]];
    const a = shapes(undefined, undefined);
    expect(owners(a, pairs)).toEqual([0]);
    const b = choose(a, pairs, 1, 0);
    expect(owners(b, pairs)).toEqual([1]);
    expect(owners(choose(b, pairs, 0, 1), pairs)).toEqual([0]);
  });

  it("leaves every other overlap with its owner", () => {
    const pairs: [number, number][] = [[0, 1], [1, 2], [2, 3], [0, 3]];
    let list = shapes(0, 0, 0, 0);
    list = choose(list, pairs, 2, 1);
    expect(owners(list, pairs)).toEqual([0, 2, 2, 0]);
    list = choose(list, pairs, 3, 2);
    expect(owners(list, pairs)).toEqual([0, 2, 3, 0]);
  });

  it("keeps the new choice when the choices form a circle", () => {
    const pairs: [number, number][] = [[0, 1], [1, 2], [0, 2]];
    const list = choose(shapes(0, 0, 0), pairs, 2, 0); // 0 over 1, 1 over 2, now 2 over 0
    expect(owners(list, pairs)[2]).toBe(2);
  });

  it("ignores overlaps with cells of the loaded deck", () => {
    const list = shapes(0, 0);
    const deck: OverlapView = { ...overlapsOf(list, [[0, 1]])[0], region_a: 0, shape_a: null, owner: 4 };
    expect(chooseOwner(list, [deck, ...overlapsOf(list, [[0, 1]])], 1, 0)).toEqual(new Map([[1, 1]]));
  });
});

describe("shortNames", () => {
  it("drops the shared path only when the names stay different", () => {
    expect(shortNames("A/g/body_1", "A/g/body_2")).toEqual(["body_1", "body_2"]);
    expect(shortNames("A/x/bolt", "A/y/bolt")).toEqual(["A/x/bolt", "A/y/bolt"]);
  });
});

describe("overlap warnings", () => {
  // Two CAD bodies as measured: the second lies inside the first, whose
  // surface has holes (it encloses 8.9 cm³ but samples as 25.9).
  const model = (owner: number, meshVolume: number): IntegrityModel => {
    const row = (region_id: number, volume_cm3: number, mesh_volume_cm3: number) => ({
      region_id,
      name: `b${region_id}`,
      material_id: 1,
      material_name: "m",
      density_g_cm3: 1,
      volume_cm3,
      mass_g: volume_cm3,
      mesh_volume_cm3,
    });
    const o = { ...overlapsOf(shapes(0, 0), [[0, 1]])[0], owner, overlap_cm3: 3.38 };
    return {
      regions: owner === 3 ? [row(3, 25.88, meshVolume)] : [row(3, 22.5, meshVolume), row(4, 3.38, 3.38)],
      overlaps: [o],
      has_overlaps: true,
      total_mass_g: 1,
      samples: 1,
      raytrace_mass_g: 1,
      raytrace_n_rays: 1,
      raytrace_origin: [0, 0, 0],
      raytrace_per_octant_g: [],
    };
  };

  it("says when the part that gives way disappears", () => {
    const inside = model(3, 25.9);
    expect(cutAwayEntirely(inside, inside.overlaps[0])).toBe(true);
    const kept = model(4, 25.9);
    expect(cutAwayEntirely(kept, kept.overlaps[0])).toBe(false);
  });

  it("finds the part whose surface does not close, and no other", () => {
    for (const owner of [3, 4]) {
      const bad = model(owner, 8.9);
      expect(openSurfaces(bad, bad.overlaps[0])).toEqual([3]);
      // A sound part that is merely cut keeps its import volume: no warning.
      const good = model(owner, 25.9);
      expect(openSurfaces(good, good.overlaps[0])).toEqual([]);
    }
  });
});
