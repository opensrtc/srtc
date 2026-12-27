// Geometry hierarchy: shapes nested into groups (CAD-style sub-assemblies). Groups
// carry a translation applied to all descendants, so a whole assembly can be moved
// as a unit. The tree is flattened to absolute `UserShape[]` for the backend.

import { UserShape } from "./api";
import {
  applyFrame,
  applyFrameDir,
  eulerToMat,
  composeEuler,
  composeFrame,
  Frame,
  IDENTITY_FRAME,
  isNoRotation,
  matToEuler,
  frameFrom3x4,
} from "./transform";
import { pickedMaterial } from "./voidMaterial";

export type ShapeNode = { kind: "shape"; id: string; shape: UserShape };
export type GroupNode = {
  kind: "group";
  id: string;
  name: string;
  translate: [number, number, number];
  /// Euler degrees about the fixed world axes (X → Y → Z), applied about this
  /// group's own origin and before `translate` — the same rigid-placement form
  /// one level of a CAD assembly chain takes, so an imported sub-assembly level
  /// maps onto a group without conversion.
  ///
  /// Optional, and absent means "no rotation" rather than zeros: projects saved
  /// before rotations existed deserialize unchanged and keep the pure-translation
  /// arithmetic path (see `frameOf`).
  rotate?: [number, number, number];
  children: TreeNode[];
};
export type TreeNode = ShapeNode | GroupNode;

let counter = 0;
export function newId(prefix: string): string {
  counter += 1;
  return `${prefix}-${Date.now().toString(36)}-${counter}`;
}

export function emptyRoot(): GroupNode {
  return { kind: "group", id: "root", name: "model", translate: [0, 0, 0], children: [] };
}

export type V3 = [number, number, number];
export const add3 = (a: V3, b: V3): V3 => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
export const sub3 = (a: V3, b: V3): V3 => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];

/// A group's own placement. Rotation-free groups yield `rot: null`, which keeps
/// `composeFrame` on the plain add-translations branch.
export function frameOf(g: GroupNode): Frame {
  return {
    rot: isNoRotation(g.rotate) ? null : eulerToMat(g.rotate as V3),
    trans: g.translate,
  };
}

// Apply accumulated group placements → absolute UserShapes.
export function flattenTree(node: TreeNode, frame: Frame = IDENTITY_FRAME): UserShape[] {
  if (node.kind === "shape") return [placeShape(node.shape, frame)];
  const f = composeFrame(frame, frameOf(node));
  return node.children.flatMap((c) => flattenTree(c, f));
}

// Cumulative frame from the root to a group (for detectors nested in that group, so
// their coords are relative to it). Null when the group is not found.
export function groupFrame(node: TreeNode, id: string, acc: Frame = IDENTITY_FRAME): Frame | null {
  if (node.kind !== "group") return null;
  const here = composeFrame(acc, frameOf(node));
  if (node.id === id) return here;
  for (const c of node.children) {
    if (c.kind === "group") {
      const r = groupFrame(c, id, here);
      if (r) return r;
    }
  }
  return null;
}

// Translation component of `groupFrame`. Returns null when the group is not found.
export function groupOffset(node: TreeNode, id: string): V3 | null {
  return groupFrame(node, id)?.trans ?? null;
}

// Cumulative ANCESTOR group translation down to any node — a group (same result
// as `groupOffset`) or a shape leaf (the offset contributed by its enclosing
// groups only, not the shape's own local position — the same "ancestor offset"
// `flattenTree` adds on top of a shape's own center/offset). Returns null when
// `id` isn't found. Used to display/attach relative to a STEP-imported part,
// which — unlike a group — has no `.translate` of its own to read.
export function ancestorFrame(
  node: TreeNode,
  id: string,
  acc: Frame = IDENTITY_FRAME,
): Frame | null {
  if (node.id === id) return acc;
  if (node.kind !== "group") return null;
  const here = composeFrame(acc, frameOf(node));
  for (const c of node.children) {
    const r = ancestorFrame(c, id, here);
    if (r) return r;
  }
  return null;
}

// Translation component of `ancestorFrame`.
export function ancestorOffset(node: TreeNode, id: string): V3 | null {
  return ancestorFrame(node, id)?.trans ?? null;
}

/// Bake an accumulated frame into a shape's own placement.
///
/// The `rot === null` branch is byte-for-byte the previous translate-only
/// implementation, not an equivalent rewrite of it. Every project saved before
/// group rotations existed takes that branch, so flattening cannot perturb
/// existing geometry by even one ulp.
function placeShape(s: UserShape, f: Frame): UserShape {
  if (!f.rot) {
    const o = f.trans;
    if (o[0] === 0 && o[1] === 0 && o[2] === 0) return s;
    if (s.kind === "cylinder") return { ...s, base: add3(s.base, o) };
    if (s.kind === "mesh_part") return { ...s, offset: add3(s.offset, o) };
    return { ...s, center: add3(s.center, o) };
  }
  switch (s.kind) {
    case "cylinder":
      // A cylinder is oriented by its axis vector, so the rotation goes there;
      // the axis is a direction and must not pick up the translation.
      return { ...s, base: applyFrame(f, s.base), axis: applyFrameDir(f, s.axis) };
    case "mesh_part":
      // v = R_g·(R_own·(M·v_local) + offset) + t_g
      //   = (R_g·R_own)·(M·v_local) + (R_g·offset + t_g)
      return { ...s, offset: applyFrame(f, s.offset), rotation: composeEuler(f, s.rotation) };
    case "box":
      return { ...s, center: applyFrame(f, s.center), rotation: composeEuler(f, s.rotation) };
    default:
      // Spheres have no orientation to carry.
      return { ...s, center: applyFrame(f, s.center) };
  }
}

export function countShapes(node: TreeNode): number {
  return node.kind === "shape" ? 1 : node.children.reduce((n, c) => n + countShapes(c), 0);
}

// Shape-node ids in the same DFS order as `flattenTree`, so the i-th id lines up with the
// i-th flattened shape (and thus the i-th GUI-shape region appended to the scene).
export function flattenNodeIds(node: TreeNode): string[] {
  if (node.kind === "shape") return [node.id];
  return node.children.flatMap(flattenNodeIds);
}

// --- immutable tree edits ---------------------------------------------------

// Find a group by id and replace it (applied top-down so nested groups update too).
function updateGroup(node: GroupNode, id: string, fn: (g: GroupNode) => GroupNode): GroupNode {
  const self = node.id === id ? fn(node) : node;
  return {
    ...self,
    children: self.children.map((c) => (c.kind === "group" ? updateGroup(c, id, fn) : c)),
  };
}

export function addShapeToGroup(root: GroupNode, groupId: string, shape: UserShape): GroupNode {
  return updateGroup(root, groupId, (g) => ({
    ...g,
    children: [...g.children, { kind: "shape", id: newId("shape"), shape }],
  }));
}

// Add a named group pre-populated with shapes (whole-assembly placement).
export function addGroupWithShapes(
  root: GroupNode,
  parentId: string,
  name: string,
  shapes: UserShape[],
): GroupNode {
  return updateGroup(root, parentId, (g) => ({
    ...g,
    children: [
      ...g.children,
      {
        kind: "group",
        id: newId("group"),
        name,
        translate: [0, 0, 0],
        children: shapes.map((shape) => ({ kind: "shape", id: newId("shape"), shape })),
      },
    ],
  }));
}

export function addSubGroup(root: GroupNode, parentId: string, name: string): GroupNode {
  return updateGroup(root, parentId, (g) => ({
    ...g,
    children: [
      ...g.children,
      { kind: "group", id: newId("group"), name, translate: [0, 0, 0], children: [] },
    ],
  }));
}

export function removeNode(root: GroupNode, id: string): GroupNode {
  const children = root.children
    .filter((c) => c.id !== id)
    .map((c) => (c.kind === "group" ? removeNode(c, id) : c));
  return { ...root, children };
}

export function setGroupTranslate(root: GroupNode, id: string, translate: V3): GroupNode {
  return updateGroup(root, id, (g) => ({ ...g, translate }));
}

/// Set (or clear) a group's own rotation. An all-zero rotation is stored as
/// absent, keeping the group on the pure-translation arithmetic path.
export function setGroupRotate(root: GroupNode, id: string, rotate: V3): GroupNode {
  return updateGroup(root, id, (g) => {
    const next = { ...g } as GroupNode;
    if (isNoRotation(rotate)) delete next.rotate;
    else next.rotate = rotate;
    return next;
  });
}

/// Nodes from the root down to `id`, inclusive — the transform chain the info
/// panel shows. Null when `id` is not in the tree.
export function nodePath(node: TreeNode, id: string, acc: TreeNode[] = []): TreeNode[] | null {
  const here = [...acc, node];
  if (node.id === id) return here;
  if (node.kind !== "group") return null;
  for (const c of node.children) {
    const r = nodePath(c, id, here);
    if (r) return r;
  }
  return null;
}

/// The tree node backing a scene region: user shapes occupy the trailing
/// `flattenNodeIds(tree).length` regions, in that order.
export function nodeIdForRegion(tree: GroupNode, regionCount: number, regionId: number): string | null {
  const ids = flattenNodeIds(tree);
  const first = regionCount - ids.length;
  const i = regionId - first;
  return i >= 0 && i < ids.length ? ids[i] : null;
}

/// A shape's position (relative to its parent group): box/sphere center, cyl
/// base, or a mesh part's placement offset.
export function shapePosition(s: UserShape): V3 {
  if (s.kind === "cylinder") return s.base;
  if (s.kind === "mesh_part") return s.offset;
  return s.center;
}

/// The name the backend gives the region built from each shape, in flatten
/// order: the shape's own name, else `shape_<n+1>` (`viewer-server/src/shapes.rs`).
/// Anything matching a scene region to a tree shape by name must use this, not
/// `shape.name`: a shape added without a name has none on this side.
export function shapeRegionNames(shapes: UserShape[]): string[] {
  return shapes.map((s, i) => s.name ?? `shape_${i + 1}`);
}

// Update the N-th shape in depth-first (flatten) order — the backend names shape
// regions `shape_<n+1>`, so a clicked shape region maps back to the tree this way.
export function updateNthShape(
  root: GroupNode,
  index: number,
  fn: (s: UserShape) => UserShape,
): GroupNode {
  let seen = 0;
  const walk = (n: TreeNode): TreeNode => {
    if (n.kind === "shape") {
      const here = seen === index;
      seen += 1;
      return here ? { kind: "shape", id: n.id, shape: fn(n.shape) } : n;
    }
    return { ...n, children: n.children.map(walk) };
  };
  return walk(root) as GroupNode;
}

// Replace one shape (by node id) with an edited version — dimension / rotation /
// wall edits from the part properties panel.
export function updateShapeById(
  root: GroupNode,
  id: string,
  fn: (s: UserShape) => UserShape,
): GroupNode {
  const walk = (n: TreeNode): TreeNode => {
    if (n.kind === "shape") {
      return n.id === id ? { kind: "shape", id: n.id, shape: fn(n.shape) } : n;
    }
    return { ...n, children: n.children.map(walk) };
  };
  return walk(root) as GroupNode;
}

export function setShapePosition(root: GroupNode, id: string, pos: V3): GroupNode {
  const upd = (n: TreeNode): TreeNode => {
    if (n.kind === "shape") {
      if (n.id !== id) return n;
      const s = n.shape;
      const shape: UserShape =
        s.kind === "cylinder"
          ? { ...s, base: pos }
          : s.kind === "mesh_part"
            ? { ...s, offset: pos }
            : { ...s, center: pos };
      return { kind: "shape", id: n.id, shape };
    }
    return { ...n, children: n.children.map(upd) };
  };
  return upd(root) as GroupNode;
}

export function renameNode(root: GroupNode, id: string, name: string): GroupNode {
  const self = root.id === id ? { ...root, name } : root;
  return {
    ...self,
    children: self.children.map((c) =>
      c.kind === "group" ? renameNode(c, id, name) : c.id === id ? { ...c, shape: { ...c.shape, name } } : c,
    ),
  };
}

// Detach a node (returns [nodeRemoved, treeWithout]).
function detach(root: GroupNode, id: string): [TreeNode | null, GroupNode] {
  let found: TreeNode | null = null;
  const walk = (g: GroupNode): GroupNode => {
    const kept: TreeNode[] = [];
    for (const c of g.children) {
      if (c.id === id) {
        found = c;
        continue;
      }
      kept.push(c.kind === "group" ? walk(c) : c);
    }
    return { ...g, children: kept };
  };
  const without = walk(root);
  return [found, without];
}

// Is `maybeAncestor` an ancestor of (or equal to) `id`? Prevents moving a group into itself.
function isAncestor(node: TreeNode, maybeAncestorId: string, id: string): boolean {
  if (node.kind !== "group") return false;
  if (node.id === maybeAncestorId) return containsId(node, id);
  return node.children.some((c) => isAncestor(c, maybeAncestorId, id));
}
function containsId(node: TreeNode, id: string): boolean {
  if (node.id === id) return true;
  return node.kind === "group" && node.children.some((c) => containsId(c, id));
}

export function moveNode(root: GroupNode, id: string, targetGroupId: string): GroupNode {
  if (id === targetGroupId || isAncestor(root, id, targetGroupId)) return root; // no self/descendant moves
  const [node, without] = detach(root, id);
  if (!node) return root;
  return updateGroup(without, targetGroupId, (g) => ({ ...g, children: [...g.children, node] }));
}

// All groups (id + name) for "move to" menus.
export function listGroups(node: GroupNode, depth = 0): { id: string; name: string; depth: number }[] {
  const here = { id: node.id, name: node.name, depth };
  const kids = node.children
    .filter((c): c is GroupNode => c.kind === "group")
    .flatMap((c) => listGroups(c, depth + 1));
  return [here, ...kids];
}

// All shapes (id + display name) for "attach detector to this part" menus.
export function listShapes(node: TreeNode, depth = 0): { id: string; name: string; depth: number }[] {
  if (node.kind === "shape") {
    return [{ id: node.id, name: node.shape.name ?? node.shape.kind, depth }];
  }
  return node.children.flatMap((c) => listShapes(c, depth + 1));
}

// --- bulk subtree operations (geometry explorer) -----------------------------

// The subtree rooted at `id` (the node itself when it's a shape).
export function findNode(node: TreeNode, id: string): TreeNode | null {
  if (node.id === id) return node;
  if (node.kind !== "group") return null;
  for (const c of node.children) {
    const r = findNode(c, id);
    if (r) return r;
  }
  return null;
}

// Shape-node ids contained in the subtree rooted at `id` (for bulk visibility /
// color, which act on the scene regions mapped from these nodes).
export function subtreeShapeIds(root: GroupNode, id: string): string[] {
  const n = findNode(root, id);
  return n ? flattenNodeIds(n) : [];
}

// Assign a material (and its density) to every shape in the subtree rooted at `id`.
export function setMaterialInSubtree(
  root: GroupNode,
  id: string,
  materialId: number,
  density: number,
): GroupNode {
  const inSub = new Set(subtreeShapeIds(root, id));
  const walk = (n: TreeNode): TreeNode => {
    if (n.kind === "shape") {
      return inSub.has(n.id)
        ? { ...n, shape: { ...n.shape, ...pickedMaterial(materialId, density) } }
        : n;
    }
    return { ...n, children: n.children.map(walk) };
  };
  return walk(root) as GroupNode;
}

// --- nested STEP assemblies ---------------------------------------------------

/// One occurrence to place: its slash path, the shape to create, and (schema v3
/// artifacts only) the per-level assembly chain, root first.
export interface AssemblyPart {
  path: string;
  shape: UserShape;
  chain?: { name: string; transform_cm: number[] }[];
}

/// Key a folder by BOTH its name and its placement.
///
/// Occurrence paths are not unique: the Scania 8x4 lists `Scania 6x4/Eixo
/// Dianteiro` twice, as two differently-placed axles. Matching folders on name
/// alone — which is all the pre-chain implementation could do — collapses them
/// into one, and once folders carry transforms that silently discards one of the
/// two placements.
function folderKey(name: string, level?: { transform_cm: number[] }): string {
  if (!level) return name;
  return `${name}|${level.transform_cm.map((v) => v.toFixed(9)).join(",")}`;
}

function placementOf(level: { transform_cm: number[] }): {
  translate: V3;
  rotate?: V3;
} {
  const f = frameFrom3x4(level.transform_cm);
  const euler = f.rot ? matToEuler(f.rot) : undefined;
  return {
    translate: f.trans,
    ...(euler && !isNoRotation(euler) ? { rotate: euler } : {}),
  };
}

// Build nested groups from slash-joined occurrence paths (`as1/rod-assembly/rod`):
// every path prefix becomes a sub-assembly folder, the leaf becomes the part shape.
// Single-level paths degenerate to the old flat placement.
//
// With a v3 `chain`, each folder additionally carries THAT LEVEL's rigid placement
// and the leaf carries only its own, so the sub-assembly hierarchy becomes real
// and movable: dragging a level moves everything under it. Composing the levels
// reproduces the artifact's composed transform exactly (asserted in
// transform.test.ts), which is why the leaf must then select its prototype with
// `part=` rather than `instance=` — the latter would apply the whole composed
// transform a second time.
export function addAssemblyNestedFromPaths(
  root: GroupNode,
  parentId: string,
  assemblyName: string,
  parts: AssemblyPart[],
): GroupNode {
  const asm: GroupNode = {
    kind: "group",
    id: newId("group"),
    name: assemblyName,
    translate: [0, 0, 0],
    children: [],
  };
  // Insert each part under its folder chain (creating folders on demand).
  const folderFor = (
    parent: GroupNode,
    segs: string[],
    levels?: { name: string; transform_cm: number[] }[],
  ): GroupNode => {
    if (segs.length === 0) return parent;
    const [head, ...rest] = segs;
    const level = levels?.[0];
    const key = folderKey(head, level);
    let child = parent.children.find(
      (c): c is GroupNode => c.kind === "group" && folderKey(c.name, levelOf(c)) === key,
    );
    if (!child) {
      child = {
        kind: "group",
        id: newId("group"),
        name: head,
        translate: [0, 0, 0],
        ...(level ? placementOf(level) : {}),
        children: [],
      };
      parent.children.push(child);
    }
    return folderFor(child, rest, levels?.slice(1));
  };
  // A folder's own placement, re-expressed as a chain level for key comparison.
  const levelOf = (g: GroupNode): { transform_cm: number[] } | undefined => {
    if (isNoRotation(g.rotate) && g.translate.every((v) => v === 0)) return undefined;
    const m = eulerToMat(isNoRotation(g.rotate) ? [0, 0, 0] : (g.rotate as V3));
    return {
      transform_cm: [
        m[0], m[1], m[2], g.translate[0],
        m[3], m[4], m[5], g.translate[1],
        m[6], m[7], m[8], g.translate[2],
      ],
    };
  };
  for (const p of parts) {
    const segs = p.path.split("/").filter((s) => s.length > 0);
    // Drop the root segment when it just repeats the assembly name.
    const dropRoot = segs.length > 1 && segs[0] === assemblyName;
    const names = dropRoot ? segs.slice(1) : segs;
    // chain[0] is the root level and maps to `asm` itself, so folder levels line
    // up with `names` after dropping it the same way.
    const levels = p.chain && p.chain.length === segs.length
      ? (dropRoot ? p.chain.slice(1) : p.chain)
      : undefined;
    const folderNames = names.slice(0, -1);
    const leafName = names[names.length - 1] ?? p.path;
    const leafLevel = levels?.[levels.length - 1];
    const folder = folderFor(asm, folderNames, levels);
    const placed = leafLevel
      ? {
          ...p.shape,
          ...(p.shape.kind === "mesh_part"
            ? { offset: placementOf(leafLevel).translate, rotation: placementOf(leafLevel).rotate }
            : {}),
        }
      : p.shape;
    folder.children.push({
      kind: "shape",
      id: newId("shape"),
      shape: { ...placed, name: placed.name ?? leafName },
    });
  }
  return updateGroupExported(root, parentId, (g) => ({ ...g, children: [...g.children, asm] }));
}

// `updateGroup` is module-private above; re-expose for the nested-assembly insert.
function updateGroupExported(node: GroupNode, id: string, fn: (g: GroupNode) => GroupNode): GroupNode {
  const self = node.id === id ? fn(node) : node;
  return {
    ...self,
    children: self.children.map((c) => (c.kind === "group" ? updateGroupExported(c, id, fn) : c)),
  };
}

// ── Operations on a SET of shapes (filter results, multi-selection) ──────────

/// One shape of the tree with where it sits: the row a filter is run against.
export interface ShapeRow {
  id: string;
  shape: UserShape;
  /// Names of the folders above it, root excluded: "as1/rod-assembly".
  folderPath: string;
}

export function shapeRows(root: GroupNode): ShapeRow[] {
  const out: ShapeRow[] = [];
  const walk = (g: GroupNode, path: string) => {
    for (const c of g.children) {
      if (c.kind === "shape") out.push({ id: c.id, shape: c.shape, folderPath: path });
      else walk(c, path ? `${path}/${c.name}` : c.name);
    }
  };
  walk(root, "");
  return out;
}

/// Apply `fn` to every shape whose id is in `ids`, in one pass and one new tree
/// (so a bulk edit is one scene rebuild, not one per part).
export function updateShapes(
  root: GroupNode,
  ids: ReadonlySet<string>,
  fn: (s: UserShape) => UserShape,
): GroupNode {
  const walk = (g: GroupNode): GroupNode => ({
    ...g,
    children: g.children.map((c) =>
      c.kind === "group" ? walk(c) : ids.has(c.id) ? { ...c, shape: fn(c.shape) } : c,
    ),
  });
  return walk(root);
}

/// Every shape passed through `fn` with its node id, in one new tree.
export function mapShapes(root: GroupNode, fn: (id: string, s: UserShape) => UserShape): GroupNode {
  return {
    ...root,
    children: root.children.map((c) =>
      c.kind === "group" ? mapShapes(c, fn) : { ...c, shape: fn(c.id, c.shape) },
    ),
  };
}

/// Remove every node whose id is in `ids`. Folders left empty stay: they are
/// the user's structure, and an empty folder is harmless.
export function removeNodes(root: GroupNode, ids: ReadonlySet<string>): GroupNode {
  const walk = (g: GroupNode): GroupNode => ({
    ...g,
    children: g.children.filter((c) => !ids.has(c.id)).map((c) => (c.kind === "group" ? walk(c) : c)),
  });
  return walk(root);
}

/// Move the shapes in `ids` into a new folder under the root, each keeping its
/// place in the world: a shape leaves the frames of the folders it sat in, so
/// those frames are baked into it first.
export function moveShapesToNewGroup(root: GroupNode, ids: ReadonlySet<string>, name: string): GroupNode {
  const moved: TreeNode[] = [];
  const collect = (g: GroupNode, frame: Frame) => {
    const here = composeFrame(frame, frameOf(g));
    for (const c of g.children) {
      if (c.kind === "group") collect(c, here);
      else if (ids.has(c.id)) moved.push({ ...c, shape: placeShape(c.shape, here) });
    }
  };
  // The root's own frame still applies to the new folder, so start beneath it.
  for (const c of root.children) {
    if (c.kind === "group") collect(c, IDENTITY_FRAME);
    else if (ids.has(c.id)) moved.push(c);
  }
  if (moved.length === 0) return root;
  const stripped = removeNodes(root, ids);
  return {
    ...stripped,
    children: [
      ...stripped.children,
      { kind: "group", id: newId("group"), name, translate: [0, 0, 0], children: moved },
    ],
  };
}
