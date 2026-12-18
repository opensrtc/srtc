import { describe, expect, it } from "vitest";
import type { RaysModel, Track } from "./api";
import {
  activeDetector,
  EMPTY_RAY_SET,
  raysFor,
  stepDetector,
  trackDetectorIds,
  tracksForDetector,
  type PointDetectorRef,
} from "./detectorView";
import { addTrackBatch, EMPTY_TRACK_BUFFER, flattenTracks } from "./trackBuffer";

const det = (id: number, x = id): PointDetectorRef => ({
  id,
  name: `d${id}`,
  position: [x, 0, 0],
});
const points = [det(2), det(5), det(9)];

const fan = (origin: [number, number, number]): RaysModel => ({
  origin,
  rays: [],
  min_g_cm2: 0,
  max_g_cm2: 1,
  p10_g_cm2: 0.1,
  mass_g: 1,
});

const track = (detector_id?: number | null, ty = "proton"): Track => ({
  particle_type: ty,
  points: [
    [0, 0, 0],
    [1, 0, 0],
  ],
  detector_id,
});

describe("active detector and stepping", () => {
  it("follows the selection, else the first point detector", () => {
    expect(activeDetector(points, 5)?.id).toBe(5);
    expect(activeDetector(points, null)?.id).toBe(2);
    // A volume detector (not in the point list) selected: first point detector.
    expect(activeDetector(points, 40)?.id).toBe(2);
    expect(activeDetector([], 5)).toBeNull();
  });

  it("steps in scene order and wraps both ways", () => {
    expect(stepDetector(points, 2, 1)).toBe(5);
    expect(stepDetector(points, 9, 1)).toBe(2);
    expect(stepDetector(points, 2, -1)).toBe(9);
    expect(stepDetector(points, null, 1)).toBe(2);
    expect(stepDetector(points, null, -1)).toBe(9);
    expect(stepDetector([], 2, 1)).toBeNull();
  });
});

describe("rays per detector", () => {
  const set = {
    byDetector: new Map([
      [2, fan([2, 0, 0])],
      [5, fan([5, 0, 0])],
    ]),
    centre: null,
  };

  it("shows the active detector's own fan", () => {
    const r = raysFor(set, det(5));
    expect(r.kind).toBe("rays");
    if (r.kind === "rays") {
      expect(r.model.origin[0]).toBe(5);
      expect(r.moved).toBe(false);
    }
  });

  it("flags a fan whose detector has moved since the trace", () => {
    const r = raysFor(set, det(5, 6));
    expect(r.kind === "rays" && r.moved).toBe(true);
  });

  it("never shows another detector's fan for an untraced one", () => {
    expect(raysFor(set, det(9)).kind).toBe("untraced");
    expect(raysFor(EMPTY_RAY_SET, det(9)).kind).toBe("none");
  });

  it("uses the scene-centre fan when there is no point detector", () => {
    const r = raysFor({ byDetector: new Map(), centre: fan([0, 0, 0]) }, null);
    expect(r.kind).toBe("rays");
  });
});

describe("tracks per detector", () => {
  const tracks = [track(2), track(2), track(5), track(null), track(undefined)];

  it("lists the detectors that have tracks", () => {
    expect(trackDetectorIds(tracks)).toEqual([2, 5]);
  });

  it("draws one detector's tracks plus the detector-less ones", () => {
    expect(tracksForDetector(tracks, 2, false)).toHaveLength(4);
    expect(tracksForDetector(tracks, 5, false)).toHaveLength(3);
    // A detector the run did not include: only detector-less tracks.
    expect(tracksForDetector(tracks, 9, false)).toHaveLength(2);
    expect(tracksForDetector(tracks, 9, true)).toHaveLength(5);
  });

  it("caps retained tracks per detector, not across them", () => {
    const many = (id: number, n: number) => Array.from({ length: n }, () => track(id));
    let buf = addTrackBatch(EMPTY_TRACK_BUFFER, { runId: "r" }, [...many(2, 10), ...many(5, 10)]);
    const flat = flattenTracks(buf, 4);
    expect(trackDetectorIds(flat)).toEqual([2, 5]);
    expect(flat.filter((t) => t.detector_id === 2)).toHaveLength(4);
    expect(flat.filter((t) => t.detector_id === 5)).toHaveLength(4);
    // The total cap still bounds the sum, newest kept.
    buf = addTrackBatch(buf, { runId: "r", batchId: "b2" }, many(9, 3));
    const capped = flattenTracks(buf, 4, 5);
    expect(capped).toHaveLength(5);
    expect(capped.filter((t) => t.detector_id === 9)).toHaveLength(3);
  });
});
