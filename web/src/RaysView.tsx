import { useEffect, useMemo } from "react";
import * as THREE from "three";
import type { RaysModel } from "./api";
import { damageColor } from "./colormap";
import { bandIndexFor } from "./rayBands";

export type RaysViewMode = "rays" | "bands";

interface Props {
  rays: RaysModel | null;
  threshold: number;
  sceneSize: number;
  /// "rays": continuous color + max-thickness filter. "bands": discrete
  /// thickness bands — only enabled bands are drawn, colored per band.
  mode?: RaysViewMode;
  nBands?: number;
  enabledBands?: boolean[];
}

/// Discrete band color: band centre on the same thin→thick gradient.
export function bandColor(index: number, nBands: number): THREE.Color {
  return damageColor((index + 0.5) / Math.max(nBands, 1));
}

// Draw the traced rays as line segments from the origin, colored by traversed areal
// density (thickness): thin = red (least shielding → most dose/damage), thick = blue.
export function RaysView({ rays, threshold, sceneSize, mode = "rays", nBands = 6, enabledBands }: Props) {
  const geom = useMemo(() => {
    if (!rays) return null;
    const [ox, oy, oz] = rays.origin;
    const positions: number[] = [];
    const colors: number[] = [];
    const denom = Math.max(rays.max_g_cm2 - rays.min_g_cm2, 1e-9);
    for (const r of rays.rays) {
      let c: THREE.Color;
      if (mode === "bands") {
        const bi = bandIndexFor(r.total_g_cm2, rays, nBands);
        if (enabledBands && !enabledBands[bi]) continue;
        c = bandColor(bi, nBands);
      } else {
        if (r.total_g_cm2 > threshold) continue;
        const t = (r.total_g_cm2 - rays.min_g_cm2) / denom; // 0 = thinnest (most dose)
        c = damageColor(t);
      }
      positions.push(
        ox,
        oy,
        oz,
        ox + r.dir[0] * r.length_cm,
        oy + r.dir[1] * r.length_cm,
        oz + r.dir[2] * r.length_cm,
      );
      colors.push(c.r, c.g, c.b, c.r, c.g, c.b);
    }
    if (positions.length === 0) return null;
    const g = new THREE.BufferGeometry();
    g.setAttribute("position", new THREE.Float32BufferAttribute(positions, 3));
    g.setAttribute("color", new THREE.Float32BufferAttribute(colors, 3));
    return g;
  }, [rays, threshold, mode, nBands, enabledBands]);

  // Manually-constructed geometry — react-three-fiber won't auto-dispose it
  // on replacement, and `threshold`/`mode`/`nBands` change on every slider
  // tick during interactive use, so each rebuild leaked its predecessor's
  // GPU buffer without this.
  useEffect(() => () => geom?.dispose(), [geom]);

  if (!rays) return null;
  const markerR = Math.max(sceneSize * 0.012, 0.15);
  return (
    <group>
      <mesh position={rays.origin}>
        <sphereGeometry args={[markerR, 16, 12]} />
        <meshBasicMaterial color="#ffd166" />
      </mesh>
      {geom && (
        <lineSegments geometry={geom}>
          <lineBasicMaterial vertexColors transparent opacity={0.65} />
        </lineSegments>
      )}
    </group>
  );
}
