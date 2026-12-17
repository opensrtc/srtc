// Which detector the 3D overlays (traced rays, adjoint tracks) are showing, and
// what each overlay has for it.
//
// Rays and adjoint tracks are both per detector: a ray fan is cast from one
// point, and a point-adjoint history is born at one detector. Before this
// module the viewer held ONE ray fan and ONE pooled track list, so selecting a
// different detector changed nothing (rays) or showed every detector's tracks
// piled together (adjoint). Pure functions here so the rules are testable.
import type { RaysModel, Track } from "./api";

export interface PointDetectorRef {
  id: number;
  name: string;
  position: [number, number, number];
}

/// The detector the overlays follow: the selected one when it is a point
/// detector, else the first point detector (the same default "Trace rays"
/// always used), else none.
export function activeDetector(
  points: PointDetectorRef[],
  selected: number | null,
): PointDetectorRef | null {
  return points.find((d) => d.id === selected) ?? points[0] ?? null;
}

/// Step through the point detectors in scene order, wrapping at either end.
export function stepDetector(
  points: PointDetectorRef[],
  current: number | null,
  step: 1 | -1,
): number | null {
  if (points.length === 0) return null;
  const i = points.findIndex((d) => d.id === current);
  if (i < 0) return points[step === 1 ? 0 : points.length - 1].id;
  return points[(i + step + points.length) % points.length].id;
}

/// Ray fans from one "Trace rays", one per point detector, plus the fan cast
/// from the scene centre when there was no point detector to trace from.
export interface RaySet {
  byDetector: Map<number, RaysModel>;
  /// Only when the scene had no point detector at trace time.
  centre: RaysModel | null;
}

export const EMPTY_RAY_SET: RaySet = { byDetector: new Map(), centre: null };

export function raySetIsEmpty(s: RaySet): boolean {
  return s.byDetector.size === 0 && s.centre === null;
}

export type RaysFor =
  | { kind: "none" }
  /// A fan to draw. `moved`: the detector has moved since it was traced, so
  /// the fan shows where it WAS (drawn, but flagged, rather than hidden).
  | { kind: "rays"; model: RaysModel; moved: boolean }
  /// The active detector was not traced (added after the trace).
  | { kind: "untraced"; detector: PointDetectorRef };

export function raysFor(set: RaySet, active: PointDetectorRef | null): RaysFor {
  if (active) {
    const model = set.byDetector.get(active.id);
    if (!model) {
      return raySetIsEmpty(set) ? { kind: "none" } : { kind: "untraced", detector: active };
    }
    const moved = model.origin.some((v, k) => Math.abs(v - active.position[k]) > 1e-9);
    return { kind: "rays", model, moved };
  }
  return set.centre ? { kind: "rays", model: set.centre, moved: false } : { kind: "none" };
}

/// The detector ids the retained tracks belong to, ascending. Tracks without
/// one (forward runs, a surface-coupled run's two legs) belong to no detector.
export function trackDetectorIds(tracks: Track[]): number[] {
  const ids = new Set<number>();
  for (const t of tracks) if (t.detector_id != null) ids.add(t.detector_id);
  return [...ids].sort((a, b) => a - b);
}

/// The tracks to draw for `detector`: its own, plus every track that belongs
/// to no detector. `all` draws every detector's tracks together (the old view).
/// A detector the run did not include gets only the detector-less tracks —
/// never another detector's, which would be mistaken for its own.
export function tracksForDetector(
  tracks: Track[],
  detector: number | null,
  all: boolean,
): Track[] {
  if (all) return tracks;
  return tracks.filter((t) => t.detector_id == null || t.detector_id === detector);
}
