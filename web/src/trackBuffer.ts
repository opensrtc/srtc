import type { Track } from "./api";

// Hard backstop on the number of particle tracks retained for the 3D overlay.
// Each track carries up to ~300 points, and TracksView rebuilds two Float32Arrays
// sized to the retained total on every change — an unbounded track list grows
// browser memory (and rebuild cost) without limit. Oldest tracks drop first.
export const MAX_RETAINED_TRACKS = 2000;

// The cap above applies per DETECTOR: a point-adjoint run births histories at
// each chosen detector, and the viewer shows one detector's tracks at a time,
// so a single shared cap let the last detectors push the first ones out
// entirely. This bounds the total across detectors.
export const MAX_RETAINED_TRACKS_TOTAL = 20000;

export interface TrackBatchKey {
  /// One logical run (one click of "Run adjoint MC" / "Run dose"). A batch with a
  /// NEW runId replaces everything retained from the previous run.
  runId: string;
  /// One flush within the run; defaults to `runId`. Re-delivering the same batch
  /// (e.g. JobRunner re-polling its persisted job id after a tab remount)
  /// replaces that batch instead of appending a duplicate copy. Distinct
  /// batchIds within one run accumulate.
  batchId?: string;
}

interface TrackBatch {
  batchId: string;
  tracks: Track[];
}

export interface TrackRunBuffer {
  runId: string | null;
  /// Insertion order = oldest first (the order batches arrived within the run).
  batches: TrackBatch[];
}

export const EMPTY_TRACK_BUFFER: TrackRunBuffer = { runId: null, batches: [] };

// Pure: fold one arriving batch into the buffer. A different runId starts the
// buffer over (per-run replacement); the same (runId, batchId) pair overwrites
// itself (idempotent re-delivery); a new batchId under the current runId appends.
export function addTrackBatch(
  prev: TrackRunBuffer,
  key: TrackBatchKey,
  tracks: Track[],
): TrackRunBuffer {
  const batchId = key.batchId ?? key.runId;
  const kept =
    key.runId === prev.runId ? prev.batches.filter((b) => b.batchId !== batchId) : [];
  return { runId: key.runId, batches: [...kept, { batchId, tracks }] };
}

// Pure: flatten the buffer to the retained track list, keeping at most `cap`
// tracks per detector (tracks with no detector form one group) and `totalCap`
// overall, dropping oldest first in each case.
export function flattenTracks(
  buf: TrackRunBuffer,
  cap: number = MAX_RETAINED_TRACKS,
  totalCap: number = MAX_RETAINED_TRACKS_TOTAL,
): Track[] {
  const all: Track[] = [];
  for (const b of buf.batches) all.push(...b.tracks);
  // Walk newest first, so what each group keeps is its newest `cap`.
  const seen = new Map<number | null, number>();
  const keep: Track[] = [];
  for (let i = all.length - 1; i >= 0 && keep.length < totalCap; i--) {
    const key = all[i].detector_id ?? null;
    const n = seen.get(key) ?? 0;
    if (n >= cap) continue;
    seen.set(key, n + 1);
    keep.push(all[i]);
  }
  return keep.reverse();
}
