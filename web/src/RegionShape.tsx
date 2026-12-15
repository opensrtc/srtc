import { useEffect, useMemo } from "react";
import * as THREE from "three";
import type { RegionView } from "./api";
import { materialColor } from "./color";
import type { RenderMode } from "./ShapeContextMenu";

interface Props {
  region: RegionView;
  /// Shared BufferGeometries for `mesh_instance` renders (index = proto id).
  protoGeometries: THREE.BufferGeometry[];
  selected: boolean;
  mode: RenderMode;
  onSelect: (id: number, screen: [number, number], mods?: { toggle: boolean }) => void;
  /// A viewer part with no material yet. Drawn solid in a warning colour: as an
  /// ordinary void it was near-transparent, and a new CAD assembly is all void.
  unassigned?: boolean;
  /// False = clicks pass through to whatever is behind (the part filter's
  /// "3D picks these only").
  pickable?: boolean;
  /// Display tint overriding the material color (assembly bulk edits).
  colorOverride?: string;
}

// Build a BufferGeometry for a meshed (voxel) region.
function useMeshGeometry(region: RegionView): THREE.BufferGeometry | null {
  const geom = useMemo(() => {
    if (region.render.type !== "mesh") return null;
    const g = new THREE.BufferGeometry();
    g.setAttribute("position", new THREE.Float32BufferAttribute(region.render.positions, 3));
    g.setAttribute("normal", new THREE.Float32BufferAttribute(region.render.normals, 3));
    g.setIndex(region.render.indices);
    return g;
  }, [region]);
  // Manually-constructed geometry, assigned via the `geometry` prop rather
  // than as a JSX child — react-three-fiber only auto-disposes geometries it
  // owns, so without this every scene reload (any edit at all triggers one,
  // since the backend returns a fresh region array each time) leaked the
  // previous geometry's GPU buffer for every meshed region in the scene.
  useEffect(() => () => geom?.dispose(), [geom]);
  return geom;
}

// Orientation for an RCC cylinder: Three's cylinder is +Y aligned by default.
function cylinderTransform(base: number[], axis: number[]): {
  position: [number, number, number];
  quaternion: THREE.Quaternion;
  height: number;
} {
  const a = new THREE.Vector3(axis[0], axis[1], axis[2]);
  const height = a.length();
  const dir = height > 1e-9 ? a.clone().normalize() : new THREE.Vector3(0, 1, 0);
  const quaternion = new THREE.Quaternion().setFromUnitVectors(new THREE.Vector3(0, 1, 0), dir);
  const mid = new THREE.Vector3(base[0], base[1], base[2]).add(a.clone().multiplyScalar(0.5));
  return { position: [mid.x, mid.y, mid.z], quaternion, height };
}

const UNASSIGNED_COLOR = new THREE.Color(0xd9a441);
// A mesh that reports no intersection is invisible to the pointer, so the click
// lands on the next part behind it.
const NO_RAYCAST = () => null;

export function RegionShape({
  region,
  protoGeometries,
  selected,
  mode,
  onSelect,
  colorOverride,
  unassigned,
  pickable = true,
}: Props) {
  const meshGeom = useMeshGeometry(region);
  const instanceMatrix = useMemo(() => {
    if (region.render.type !== "mesh_instance") return null;
    const m = region.render.transform;
    const mat = new THREE.Matrix4();
    // Row-major 3×4 → Matrix4 (set() takes row-major).
    mat.set(m[0], m[1], m[2], m[3], m[4], m[5], m[6], m[7], m[8], m[9], m[10], m[11], 0, 0, 0, 1);
    return mat;
  }, [region]);
  if (region.render.type === "none" || region.is_world || mode === "hidden") return null;

  const color = colorOverride
    ? new THREE.Color(colorOverride)
    : unassigned
      ? UNASSIGNED_COLOR
      : materialColor(region.material_id, region.is_void);
  const wireframe = mode === "wireframe";
  const opacity = wireframe ? 0.9 : selected ? 0.95 : region.is_void && !unassigned ? 0.12 : 0.45;
  const material = (
    <meshStandardMaterial
      color={color}
      wireframe={wireframe}
      transparent={!wireframe}
      opacity={opacity}
      metalness={0.1}
      roughness={0.7}
      emissive={selected ? new THREE.Color(0x2a5a9a) : new THREE.Color(0x000000)}
      side={THREE.DoubleSide}
    />
  );

  const handleClick = (e: { stopPropagation: () => void; nativeEvent: MouseEvent }) => {
    e.stopPropagation();
    const n = e.nativeEvent;
    onSelect(region.id, [n.clientX, n.clientY], { toggle: n.ctrlKey || n.metaKey || n.shiftKey });
  };

  // Right-click opens the same menu as left-click — right-click is what users
  // reach for after using it on the part navigator, and OrbitControls otherwise
  // swallows the button entirely (it pans/rotates, and a click without drag did
  // nothing at all). preventDefault suppresses the browser's own menu.
  const handleContextMenu = (e: {
    stopPropagation: () => void;
    nativeEvent: MouseEvent;
  }) => {
    e.stopPropagation();
    e.nativeEvent.preventDefault();
    onSelect(region.id, [e.nativeEvent.clientX, e.nativeEvent.clientY]);
  };

  // Every mesh below binds both, so the menu is reachable on any render path
  // (primitive / instanced CAD prototype / voxel mesh).
  const pick = pickable
    ? { onClick: handleClick, onContextMenu: handleContextMenu }
    : { raycast: NO_RAYCAST };

  if (region.render.type === "primitive") {
    const p = region.render.primitive;
    if (p.kind === "box") {
      return (
        <mesh position={p.center} {...pick}>
          <boxGeometry args={[p.half[0] * 2, p.half[1] * 2, p.half[2] * 2]} />
          {material}
        </mesh>
      );
    }
    if (p.kind === "sphere") {
      return (
        <mesh position={p.center} {...pick}>
          <sphereGeometry args={[p.radius, 48, 32]} />
          {material}
        </mesh>
      );
    }
    // cylinder
    const t = cylinderTransform(p.base, p.axis);
    return (
      <mesh position={t.position} quaternion={t.quaternion} {...pick}>
        <cylinderGeometry args={[p.radius, p.radius, t.height, 48]} />
        {material}
      </mesh>
    );
  }

  // Shared-prototype instance: one geometry for all occurrences, opaque and
  // flat-shaded — translucent double-sided shading over millions of CAD
  // triangles is what made large assemblies crawl.
  if (region.render.type === "mesh_instance") {
    const geom = protoGeometries[region.render.proto];
    if (!geom || !instanceMatrix) return null;
    return (
      <mesh geometry={geom} matrix={instanceMatrix} matrixAutoUpdate={false} {...pick}>
        <meshStandardMaterial
          color={color}
          wireframe={wireframe}
          flatShading
          metalness={0.15}
          roughness={0.65}
          emissive={selected ? new THREE.Color(0x2a5a9a) : new THREE.Color(0x000000)}
          side={THREE.FrontSide}
        />
      </mesh>
    );
  }

  // mesh
  if (!meshGeom) return null;
  return (
    <mesh geometry={meshGeom} {...pick}>
      {material}
    </mesh>
  );
}
