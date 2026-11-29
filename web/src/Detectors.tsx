import { useMemo, useRef } from "react";
import * as THREE from "three";
import { useFrame, useThree } from "@react-three/fiber";
import type { DetectorView } from "./api";
import { materialColor } from "./color";

type PointDetector = Extract<DetectorView, { kind: "point" }>;

interface Props {
  detectors: DetectorView[];
  selectedDetector: number | null;
  onSelect: (id: number) => void;
}

// On-screen marker diameter, in CSS pixels — held constant regardless of zoom.
const MARKER_PX = 20;

// White asterisk on a transparent canvas, tinted per-detector via the sprite color.
// Three crossing strokes read as a "*" and are far less bulky than a sphere.
function makeAsteriskTexture(): THREE.CanvasTexture {
  const s = 128;
  const c = document.createElement("canvas");
  c.width = c.height = s;
  const ctx = c.getContext("2d")!;
  ctx.clearRect(0, 0, s, s);
  ctx.strokeStyle = "#ffffff";
  ctx.lineWidth = s * 0.1;
  ctx.lineCap = "round";
  const cx = s / 2;
  const cy = s / 2;
  const r = s * 0.42;
  // Six spokes (three lines through the centre) => a symmetric asterisk.
  for (let i = 0; i < 3; i++) {
    const a = Math.PI / 6 + (i * Math.PI) / 3;
    ctx.beginPath();
    ctx.moveTo(cx - Math.cos(a) * r, cy - Math.sin(a) * r);
    ctx.lineTo(cx + Math.cos(a) * r, cy + Math.sin(a) * r);
    ctx.stroke();
  }
  const tex = new THREE.CanvasTexture(c);
  tex.needsUpdate = true;
  return tex;
}

function DetectorMarker({
  detector,
  texture,
  active,
  onSelect,
}: {
  detector: PointDetector;
  texture: THREE.CanvasTexture;
  active: boolean;
  onSelect: (id: number) => void;
}) {
  const ref = useRef<THREE.Sprite>(null);
  const { camera, size } = useThree();

  // Tint the marker with the color of the material the detector sits in, so it matches
  // the region in the scene. Selection brightens that color toward white.
  const color = useMemo(() => {
    const base = materialColor(detector.material_id, detector.material_id === 0);
    return active ? base.clone().lerp(new THREE.Color(0xffffff), 0.6) : base;
  }, [detector.material_id, active]);
  const px = active ? MARKER_PX * 1.35 : MARKER_PX;

  // Rescale each frame so the sprite subtends a fixed number of screen pixels.
  // For a perspective camera the world height that fills `px` pixels grows
  // linearly with the camera distance, so zooming keeps the marker the same size.
  useFrame(() => {
    const sp = ref.current;
    if (!sp) return;
    const cam = camera as THREE.PerspectiveCamera;
    const dist = cam.position.distanceTo(sp.position);
    const worldPerPixel =
      (2 * Math.tan((cam.fov * Math.PI) / 360) * dist) / Math.max(size.height, 1);
    sp.scale.setScalar(worldPerPixel * px);
  });

  return (
    <sprite
      ref={ref}
      position={detector.position}
      renderOrder={999}
      onClick={(e) => {
        e.stopPropagation();
        onSelect(detector.id);
      }}
    >
      <spriteMaterial
        map={texture}
        color={color}
        transparent
        depthTest={false}
        depthWrite={false}
      />
    </sprite>
  );
}

// Point detectors render as constant-pixel-size asterisk markers; volume/surface
// detectors are listed but highlighted via their region (surface highlight is a later PR).
export function Detectors({ detectors, selectedDetector, onSelect }: Props) {
  const texture = useMemo(() => makeAsteriskTexture(), []);
  return (
    <group>
      {detectors.map((d) => {
        if (d.kind !== "point") return null;
        return (
          <DetectorMarker
            key={`det-${d.id}`}
            detector={d}
            texture={texture}
            active={selectedDetector === d.id}
            onSelect={onSelect}
          />
        );
      })}
    </group>
  );
}
