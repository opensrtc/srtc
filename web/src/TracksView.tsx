import { useEffect, useMemo, useRef } from "react";
import * as THREE from "three";
import type { Track } from "./api";
import { particleColor } from "./colormap";

interface Props {
  tracks: Track[];
  visible: Record<string, boolean>;
  // When set, only show adjoint tracks that reached the source (contributed dose).
  escapedOnly?: boolean;
}

/// Pack a set of tracks into one position+color buffer pair.
///
/// Sized up front (two 3-float verts per segment) so large track batches fill one
/// typed buffer directly instead of growing a boxed number[] via push() and then
/// copying it into a Float32Array — that path doubled peak memory during rebuilds.
function buildGeometry(tracks: Track[]): THREE.BufferGeometry | null {
  let nSegments = 0;
  for (const t of tracks) nSegments += Math.max(t.points.length - 1, 0);
  if (nSegments === 0) return null;

  const positions = new Float32Array(nSegments * 6);
  const colors = new Float32Array(nSegments * 6);
  let o = 0;
  for (const t of tracks) {
    const c = new THREE.Color(particleColor(t.particle_type));
    for (let i = 0; i + 1 < t.points.length; i++) {
      const a = t.points[i];
      const b = t.points[i + 1];
      positions[o] = a[0];
      positions[o + 1] = a[1];
      positions[o + 2] = a[2];
      positions[o + 3] = b[0];
      positions[o + 4] = b[1];
      positions[o + 5] = b[2];
      colors[o] = c.r;
      colors[o + 1] = c.g;
      colors[o + 2] = c.b;
      colors[o + 3] = c.r;
      colors[o + 4] = c.g;
      colors[o + 5] = c.b;
      o += 6;
    }
  }
  const g = new THREE.BufferGeometry();
  g.setAttribute("position", new THREE.Float32BufferAttribute(positions, 3));
  g.setAttribute("color", new THREE.Float32BufferAttribute(colors, 3));
  return g;
}

// Render recorded particle tracks as line segments, colored by particle type.
//
// Reverse (adjoint) and forward tracks are drawn as two separate batches so a
// surface-coupled run can be read: it produces BOTH legs — reverse transport out
// to the environment, then the forward restart back in — and merged into one
// buffer they are indistinguishable, which is precisely what makes them useless
// for debugging the coupling. Reverse renders dashed, forward solid.
export function TracksView({ tracks, visible, escapedOnly }: Props) {
  const { forward, reverse } = useMemo(() => {
    const fwd: Track[] = [];
    const rev: Track[] = [];
    for (const t of tracks) {
      if (visible[t.particle_type] === false) continue;
      // Escape filter only applies to adjoint tracks (those carrying the flag).
      if (escapedOnly && t.reached_source === false) continue;
      // `mode` is absent on batches from older runs; those are single-leg, and
      // `reached_source` being non-null is the adjoint tell.
      const isReverse =
        t.mode === "adjoint" || (t.mode === undefined && t.reached_source != null);
      (isReverse ? rev : fwd).push(t);
    }
    return { forward: buildGeometry(fwd), reverse: buildGeometry(rev) };
  }, [tracks, visible, escapedOnly]);

  // Dash lengths are cumulative distances along each segment, and nothing
  // computes them for you — a dashed material on a geometry without them draws
  // solid. It lives on the LineSegments object rather than the geometry, hence
  // the ref.
  const reverseRef = useRef<THREE.LineSegments>(null);
  useEffect(() => {
    if (reverse) reverseRef.current?.computeLineDistances();
  }, [reverse]);

  // `geometry={...}` is a manually-constructed object, not a JSX-owned one —
  // react-three-fiber only auto-disposes geometries it creates itself, so
  // without this the GPU buffer from the geometry this replaces (rebuilt on
  // every track batch, unmount, or filter change) is never freed.
  useEffect(() => () => forward?.dispose(), [forward]);
  useEffect(() => () => reverse?.dispose(), [reverse]);

  if (!forward && !reverse) return null;
  return (
    <group>
      {forward && (
        <lineSegments geometry={forward}>
          <lineBasicMaterial vertexColors transparent opacity={0.8} />
        </lineSegments>
      )}
      {reverse && (
        <lineSegments ref={reverseRef} geometry={reverse}>
          <lineDashedMaterial
            vertexColors
            transparent
            opacity={0.7}
            dashSize={0.15}
            gapSize={0.12}
          />
        </lineSegments>
      )}
    </group>
  );
}
