// Choosing which of two overlapping parts keeps the volume they share.
//
// The rule itself is the server's (`viewer-server/src/shapes.rs::overlap_order`):
// higher `overlap_priority` first, then tree order. This file only turns "keep
// this part here" into priorities, without disturbing the other overlaps.

import type { IntegrityModel, OverlapView, UserShape } from "./api";

/** Shape positions, the one that keeps an overlap first. */
export function overlapOrder(shapes: UserShape[]): number[] {
  const priority = (i: number) => shapes[i].overlap_priority ?? 0;
  return shapes.map((_, i) => i).sort((a, b) => priority(b) - priority(a) || a - b);
}

/**
 * Priorities (by shape position) that make `winner` keep what it shares with
 * `loser`, for the shapes whose priority has to change.
 *
 * Every other overlap keeps its owner whenever that is possible. It is not when
 * the choices would go round in a circle (A over B, B over C, C over A); then
 * the new choice stands and an older one in the circle gives way.
 */
export function chooseOwner(
  shapes: UserShape[],
  overlaps: OverlapView[],
  winner: number,
  loser: number,
): Map<number, number> {
  const above = new Map<number, Set<number>>(); // shape → those that must precede it
  const add = (first: number, second: number) => {
    if (!above.has(first)) above.set(first, new Set());
    if (!above.has(second)) above.set(second, new Set());
    above.get(second)!.add(first);
  };
  for (const o of overlaps) {
    if (o.shape_a == null || o.shape_b == null) continue;
    const pair = [o.shape_a, o.shape_b];
    if (pair.includes(winner) && pair.includes(loser)) continue;
    if (o.owner === o.region_a) add(o.shape_a, o.shape_b);
    else add(o.shape_b, o.shape_a);
  }
  add(winner, loser);

  let left = overlapOrder(shapes).filter((i) => above.has(i));
  const order: number[] = [];
  while (left.length > 0) {
    const free = (i: number) => left.every((j) => !above.get(i)!.has(j));
    // In a circle nothing is free: let the winner go first, which drops an
    // older choice rather than the one just made.
    const next = left.find(free) ?? (left.includes(winner) ? winner : left[0]);
    order.push(next);
    left = left.filter((i) => i !== next);
  }

  // Number from the bottom up, raising the priority only where tree order alone
  // would put the pair the wrong way round.
  const changed = new Map<number, number>();
  let p = 0;
  for (let k = order.length - 1; k >= 0; k--) {
    if (k < order.length - 1 && order[k] > order[k + 1]) p += 1;
    if ((shapes[order[k]].overlap_priority ?? 0) !== p) changed.set(order[k], p);
  }
  return changed;
}

/** The two parts' names, cut to the last path segment where that still tells
 *  them apart ("FullAssembly/group_71/body_1017" → "body_1017"). */
export function shortNames(a: string, b: string): [string, string] {
  const last = (s: string) => s.split("/").pop() || s;
  return last(a) === last(b) ? [a, b] : [last(a), last(b)];
}

/** Whether the part that gives way in `o` has nothing left once cut. */
export function cutAwayEntirely(model: IntegrityModel, o: OverlapView): boolean {
  const cut = o.owner === o.region_a ? o.region_b : o.region_a;
  // The mass table lists only regions that still own some volume.
  return !model.regions.some((r) => r.region_id === cut);
}

/** Of the two parts of `o`, those whose imported surface does not close: the
 *  volume it encloses and the volume found by sampling points disagree. An
 *  overlap with such a part may come from the bad surface, not the design. */
export function openSurfaces(model: IntegrityModel, o: OverlapView): number[] {
  return [o.region_a, o.region_b].filter((id) => {
    const row = model.regions.find((r) => r.region_id === id);
    const mesh = row?.mesh_volume_cm3;
    if (row == null || mesh == null) return false;
    const lost = model.overlaps
      .filter((x) => x.owner !== id && (x.region_a === id || x.region_b === id))
      .reduce((v, x) => v + x.overlap_cm3, 0);
    // `lost` counts a volume shared by three parts twice, so the part's whole
    // volume lies between the two sums; sampling noise needs a wide margin.
    return mesh < 0.7 * row.volume_cm3 || mesh > 1.3 * (row.volume_cm3 + lost);
  });
}
