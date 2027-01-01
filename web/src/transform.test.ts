import { describe, expect, it } from "vitest";
import {
  applyFrame,
  composeEuler,
  composeFrame,
  eulerToMat,
  Frame,
  IDENTITY_FRAME,
  matApply,
  matToEuler,
  V3,
} from "./transform";
import { flattenTree, GroupNode, TreeNode } from "./tree";
import { UserShape } from "./api";

const close = (a: number[], b: number[], tol = 1e-9) => {
  expect(a.length).toBe(b.length);
  a.forEach((v, i) => expect(Math.abs(v - b[i])).toBeLessThan(tol));
};

describe("euler <-> matrix", () => {
  it("matches the Rust R = Rz·Ry·Rx convention", () => {
    // 90° about Z sends +x to +y. If the convention were transposed it would
    // send +x to -y, and every rotated part would land mirrored across the axis.
    const m = eulerToMat([0, 0, 90]);
    close(
      [m[0] * 1 + m[1] * 0 + m[2] * 0, m[3] * 1 + m[4] * 0 + m[5] * 0, m[6] * 1 + m[7] * 0 + m[8] * 0],
      [0, 1, 0],
    );
    // X first, then Z: +x stays and goes to +y, +y goes by +z to +z, +z goes by
    // -y to +x. Rx·Ry·Rz would send +x to +z.
    const two = eulerToMat([90, 0, 90]);
    close(matApply(two, [1, 0, 0]), [0, 1, 0]);
    close(matApply(two, [0, 1, 0]), [0, 0, 1]);
    close(matApply(two, [0, 0, 1]), [1, 0, 0]);
  });

  it("round-trips a general rotation", () => {
    const original: V3 = [17, -34, 121];
    close(matToEuler(eulerToMat(original)), original, 1e-9);
  });

  it("round-trips through gimbal lock", () => {
    // ry = 90° collapses x and z onto one axis; the split is arbitrary, but the
    // MATRIX must still come back identical — that is what geometry depends on.
    const m = eulerToMat([30, 90, 45]);
    close(eulerToMat(matToEuler(m)), m, 1e-9);
  });
});

describe("frame composition", () => {
  it("rotates the child's translation into the parent", () => {
    const parent: Frame = { rot: eulerToMat([0, 0, 90]), trans: [0, 0, 0] };
    const child: Frame = { rot: null, trans: [10, 0, 0] };
    close(composeFrame(parent, child).trans, [0, 10, 0]);
  });

  it("keeps rotation-free composition on the pure-addition path", () => {
    const f = composeFrame({ rot: null, trans: [1, 2, 3] }, { rot: null, trans: [4, 5, 6] });
    expect(f.rot).toBeNull();
    expect(f.trans).toEqual([5, 7, 9]);
  });

  it("composeEuler drops a rotation that cancels to nothing", () => {
    const f: Frame = { rot: eulerToMat([0, 0, -90]), trans: [0, 0, 0] };
    expect(composeEuler(f, [0, 0, 90])).toBeUndefined();
  });
});

// --- the invariant that protects every existing project ---------------------

const box = (center: V3, name: string): UserShape => ({
  kind: "box",
  center,
  size: [1, 1, 1],
  thickness: 0,
  material_id: 1,
  density: 2.7,
  name,
});

const group = (id: string, translate: V3, children: TreeNode[], rotate?: V3): GroupNode => ({
  kind: "group",
  id,
  name: id,
  translate,
  ...(rotate ? { rotate } : {}),
  children,
});

describe("flattenTree", () => {
  /// Nested translate-only groups are what every project saved before rotations
  /// existed looks like. Flattening them must produce EXACTLY the old numbers —
  /// not numbers that round to them — or reopening a project silently moves the
  /// model. `placeShape` keeps a literal copy of the old code path for this.
  it("is exact for translate-only trees", () => {
    const tree = group("root", [0, 0, 0], [
      group("a", [1.1, 2.2, 3.3], [
        group("b", [0.7, -0.4, 10.5], [{ kind: "shape", id: "s1", shape: box([0.05, 0, -1], "s1") }]),
        { kind: "shape", id: "s2", shape: box([1, 1, 1], "s2") },
      ]),
    ]);
    const out = flattenTree(tree);
    expect(out).toHaveLength(2);
    // Exact float equality: 1.1 + 0.7 + 0.05 evaluated in the same order as before.
    expect((out[0] as { center: V3 }).center).toEqual([1.1 + 0.7 + 0.05, 2.2 - 0.4 + 0, 3.3 + 10.5 - 1]);
    expect((out[1] as { center: V3 }).center).toEqual([1.1 + 1, 2.2 + 1, 3.3 + 1]);
    // A translate-only tree must not invent a rotation field.
    expect((out[0] as { rotation?: V3 }).rotation).toBeUndefined();
  });

  it("rotates a child group's contents about the parent origin", () => {
    const tree = group("root", [0, 0, 0], [
      group("spun", [0, 0, 0], [{ kind: "shape", id: "s", shape: box([10, 0, 0], "s") }], [0, 0, 90]),
    ]);
    const out = flattenTree(tree);
    close((out[0] as { center: V3 }).center, [0, 10, 0]);
    close((out[0] as { rotation: V3 }).rotation, [0, 0, 90]);
  });

  it("composes rotation through two levels and carries translation with it", () => {
    // Outer rotates 90° about Z and sits at +5x; inner sits at +10x within it.
    const tree = group("root", [0, 0, 0], [
      group("outer", [5, 0, 0], [
        group("inner", [10, 0, 0], [{ kind: "shape", id: "s", shape: box([0, 0, 0], "s") }]),
      ], [0, 0, 90]),
    ]);
    close((flattenTree(tree)[0] as { center: V3 }).center, [5, 10, 0]);
  });

  it("applies the outer rotation last when the two axes differ", () => {
    // Inner: 90° about X takes (0, 2, 0) to (0, 0, 2), then +10x. Outer: 90° about
    // Z takes (10, 0, 2) to (0, 10, 2), then +5x. The other order gives (5, 0, 12).
    const tree = group("root", [0, 0, 0], [
      group("outer", [5, 0, 0], [
        group("inner", [10, 0, 0], [
          { kind: "shape", id: "s", shape: box([0, 2, 0], "s") },
        ], [90, 0, 0]),
      ], [0, 0, 90]),
    ]);
    const out = flattenTree(tree)[0] as { center: V3; rotation?: V3 };
    close(out.center, [5, 10, 2]);
    close(out.rotation ?? [0, 0, 0], [90, 0, 90]);
  });

  it("rotates a cylinder's axis as a direction, not a point", () => {
    const tree = group("root", [0, 0, 0], [
      group("spun", [0, 0, 5], [
        {
          kind: "shape",
          id: "c",
          shape: {
            kind: "cylinder",
            base: [1, 0, 0],
            axis: [1, 0, 0],
            radius: 1,
            thickness: 0,
            material_id: 1,
            density: 2.7,
          },
        },
      ], [0, 0, 90]),
    ]);
    const out = flattenTree(tree)[0] as { base: V3; axis: V3 };
    close(out.base, [0, 1, 5]);
    // The axis must NOT pick up the group's +5z translation.
    close(out.axis, [0, 1, 0]);
  });

  it("folds a group rotation into a mesh part's placement", () => {
    const tree = group("root", [0, 0, 0], [
      group("spun", [0, 0, 0], [
        {
          kind: "shape",
          id: "m",
          shape: {
            kind: "mesh_part",
            file: "a.geo/geometry.h5",
            offset: [10, 0, 0],
            material_id: 1,
            density: 2.7,
          },
        },
      ], [0, 0, 90]),
    ]);
    const out = flattenTree(tree)[0] as { offset: V3; rotation: V3 };
    close(out.offset, [0, 10, 0]);
    close(out.rotation, [0, 0, 90]);
  });

  it("applyFrame through an identity frame is the identity", () => {
    expect(applyFrame(IDENTITY_FRAME, [1, 2, 3])).toEqual([1, 2, 3]);
  });
});

// --- P4: the assembly tree must reproduce the artifact's composed transform ---

import { addAssemblyNestedFromPaths, emptyRoot } from "./tree";

/// Row-major 3×4 for a rotation about Z plus a translation.
const level = (name: string, degZ: number, t: V3) => {
  const m = eulerToMat([0, 0, degZ]);
  return {
    name,
    transform_cm: [m[0], m[1], m[2], t[0], m[3], m[4], m[5], t[1], m[6], m[7], m[8], t[2]],
  };
};

const meshPart = (): UserShape => ({
  kind: "mesh_part",
  file: "a.geo/geometry.h5",
  part: "p0000",
  offset: [0, 0, 0],
  material_id: 1,
  density: 2.7,
});

describe("assembly chain → group tree", () => {
  /// The composition of the rebuilt group levels must equal the composed
  /// transform srtc-cad stored for that occurrence. If it does not, importing an
  /// assembly moves every part in it — the whole risk of this phase.
  it("reproduces the composed placement", () => {
    const chain = [
      level("asm", 0, [0, 0, 0]),
      level("outer", 90, [5, 0, 0]),
      level("leaf", 0, [10, 0, 0]),
    ];
    const tree = addAssemblyNestedFromPaths(emptyRoot(), "root", "asm", [
      { path: "asm/outer/leaf", shape: meshPart(), chain },
    ]);

    // Reference: compose the chain directly, the way the artifact's transform was.
    let ref: Frame = IDENTITY_FRAME;
    for (const l of chain) {
      const f = { rot: eulerToMat(matToEuler(frameOf3x4(l.transform_cm))), trans: trans3x4(l.transform_cm) };
      ref = composeFrame(ref, f);
    }

    const flat = flattenTree(tree)[0] as { offset: V3; rotation?: V3 };
    // By hand: +10x turned to +10y by the outer level, which sits at +5x.
    close(flat.offset, [5, 10, 0]);
    close(flat.rotation ?? [0, 0, 0], [0, 0, 90]);
    close(flat.offset, applyFrame(ref, [0, 0, 0]));
    close(flat.rotation ?? [0, 0, 0], matToEuler(ref.rot!));
  });

  /// Two occurrences of the same sub-assembly NAME at different placements must
  /// stay separate folders. Matching on name alone silently discards one of the
  /// two placements — the Scania 8x4 has exactly this ("Eixo Dianteiro" twice).
  it("keeps same-named sub-assemblies with different placements apart", () => {
    const mk = (deg: number) => [
      level("asm", 0, [0, 0, 0]),
      level("axle", deg, [0, 0, 0]),
      level("wheel", 0, [1, 0, 0]),
    ];
    const tree = addAssemblyNestedFromPaths(emptyRoot(), "root", "asm", [
      { path: "asm/axle/wheel", shape: meshPart(), chain: mk(0) },
      { path: "asm/axle/wheel", shape: meshPart(), chain: mk(90) },
    ]);
    const out = flattenTree(tree) as { offset: V3 }[];
    expect(out).toHaveLength(2);
    close(out[0].offset, [1, 0, 0]);
    close(out[1].offset, [0, 1, 0]);
  });

  /// A pre-v3 artifact has no chain: folders stay at the origin and the leaf
  /// keeps whatever selector it was given, so old imports place exactly as before.
  it("falls back to flat folders without a chain", () => {
    const tree = addAssemblyNestedFromPaths(emptyRoot(), "root", "asm", [
      { path: "asm/outer/leaf", shape: { ...(meshPart() as Extract<UserShape, { kind: "mesh_part" }>), instance: "3" } },
    ]);
    const out = flattenTree(tree)[0] as { offset: V3; instance?: string };
    expect(out.offset).toEqual([0, 0, 0]);
    expect(out.instance).toBe("3");
  });
});

function frameFrom(m: number[]) {
  return [m[0], m[1], m[2], m[4], m[5], m[6], m[8], m[9], m[10]] as unknown as ReturnType<
    typeof eulerToMat
  >;
}
function frameOf3x4(m: number[]) {
  return frameFrom(m);
}
function trans3x4(m: number[]): V3 {
  return [m[3], m[7], m[11]];
}

// --- P5: the chain the info panel renders ------------------------------------

import { chainRows } from "./TransformChain";
import { nodePath, setGroupRotate } from "./tree";

describe("chainRows", () => {
  const tree = group("root", [0, 0, 0], [
    group("outer", [5, 0, 0], [
      group("inner", [10, 0, 0], [{ kind: "shape", id: "leaf", shape: box([1, 0, 0], "part") }]),
    ], [0, 0, 90]),
  ]);

  it("reports each level's own placement and the running world total", () => {
    const rows = chainRows(nodePath(tree, "leaf")!);
    expect(rows.map((r) => r.name)).toEqual(["root", "outer", "inner", "part"]);

    // Own placements are in the PARENT's frame — unrotated, as authored.
    expect(rows[1].translate).toEqual([5, 0, 0]);
    expect(rows[2].translate).toEqual([10, 0, 0]);
    expect(rows[1].rotate).toEqual([0, 0, 90]);

    // The world column accumulates: outer's 90° about Z sends inner's +10x to +10y.
    close(rows[1].world.trans, [5, 0, 0]);
    close(rows[2].world.trans, [5, 10, 0]);
    close(rows[3].world.trans, [5, 11, 0]);
  });

  it("agrees with flattenTree on the final world position", () => {
    const rows = chainRows(nodePath(tree, "leaf")!);
    const flat = flattenTree(tree)[0] as { center: V3 };
    close(rows[rows.length - 1].world.trans, flat.center);
  });

  it("setGroupRotate stores an all-zero rotation as absent", () => {
    const spun = setGroupRotate(tree, "outer", [0, 0, 0]);
    const outer = nodePath(spun, "outer")!.pop() as GroupNode;
    expect(outer.rotate).toBeUndefined();
  });
});

// --- P6: project save/load compatibility -------------------------------------

describe("project round-trip", () => {
  /// A project saved before rotations existed has no `rotate` key anywhere.
  /// Loading it must reproduce the original geometry EXACTLY — JSON round-trip
  /// included — or every old project shifts the moment it is reopened.
  it("loads a rotation-free tree unchanged", () => {
    const legacy = {
      kind: "group",
      id: "root",
      name: "model",
      translate: [1.1, 2.2, 3.3],
      children: [
        {
          kind: "group",
          id: "g",
          name: "g",
          translate: [0.7, -0.4, 10.5],
          children: [{ kind: "shape", id: "s", shape: box([0.05, 0, -1], "s") }],
        },
      ],
    };
    const revived = JSON.parse(JSON.stringify(legacy)) as GroupNode;
    const out = flattenTree(revived)[0] as { center: V3; rotation?: V3 };
    expect(out.center).toEqual([1.1 + 0.7 + 0.05, 2.2 - 0.4 + 0, 3.3 + 10.5 - 1]);
    expect(out.rotation).toBeUndefined();
  });

  /// Rotations must survive the JSON hop; a dropped `rotate` would place parts
  /// by translation alone and look plausible while being wrong.
  it("preserves group rotation across a JSON round-trip", () => {
    const tree = group("root", [0, 0, 0], [
      group("spun", [0, 0, 0], [{ kind: "shape", id: "s", shape: box([10, 0, 0], "s") }], [0, 0, 90]),
    ]);
    const revived = JSON.parse(JSON.stringify(tree)) as GroupNode;
    close((flattenTree(revived)[0] as { center: V3 }).center, [0, 10, 0]);
  });

  /// setGroupRotate clearing a rotation must remove the key, not store zeros —
  /// otherwise a project that no longer uses rotation still claims version 3 and
  /// stays unreadable by older viewers for no reason.
  it("clearing a rotation removes the key entirely", () => {
    const tree = group("root", [0, 0, 0], [
      group("spun", [0, 0, 0], [{ kind: "shape", id: "s", shape: box([1, 0, 0], "s") }], [0, 0, 90]),
    ]);
    const cleared = setGroupRotate(tree, "spun", [0, 0, 0]);
    expect(JSON.stringify(cleared)).not.toContain("rotate");
  });
});
