import type { Track } from "./api";

// Hard backstop on the number of particle tracks retained for the 3D overlay.
// Each track carries up to ~300 points, and TracksView rebuilds two Float32Arrays
// sized to the retained total on every change — an unbounded track list grows
// browser memory (and rebuild cost) without limit. Oldest tracks drop first.
export const MAX_RETAINED_TRACKS = 2000;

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

// Pure: flatten the buffer to the retained track list, dropping oldest tracks
// beyond `cap`.
export function flattenTracks(
  buf: TrackRunBuffer,
  cap: number = MAX_RETAINED_TRACKS,
): Track[] {
  const all: Track[] = [];
  for (const b of buf.batches) all.push(...b.tracks);
  return all.length > cap ? all.slice(all.length - cap) : all;
}
