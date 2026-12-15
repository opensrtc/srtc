import { useEffect, useMemo, useRef } from "react";
import * as THREE from "three";
import { Canvas } from "@react-three/fiber";
import { OrbitControls, GizmoHelper, GizmoViewport, Grid } from "@react-three/drei";
import type { RaysModel, SceneModel, Track } from "./api";
import { RegionShape } from "./RegionShape";
import { Detectors } from "./Detectors";
import { RaysView, RaysViewMode } from "./RaysView";
import { TracksView } from "./TracksView";
import { CameraRig, ViewRequest } from "./CameraRig";
import type { RenderMode } from "./ShapeContextMenu";

interface Props {
  scene: SceneModel | null;
  view: ViewRequest;
  rays: RaysModel | null;
  rayThreshold: number;
  rayMode: RaysViewMode;
  rayBandCount: number;
  rayEnabledBands: boolean[];
  tracks: Track[];
  trackVisible: Record<string, boolean>;
  escapedOnly: boolean;
  renderModes: Record<number, RenderMode>;
  /// Per-region display tints (assembly bulk color edits).
  colorOverrides: Record<number, string>;
  selectedRegion: number | null;
  /// Regions of the navigator's multi-selection, highlighted like the selected one.
  selectedRegions?: ReadonlySet<number>;
  /// Viewer parts with no material yet (drawn in the warning colour).
  unassignedRegions?: ReadonlySet<number>;
  /// When set, only these regions take clicks; the rest are passed through.
  pickableRegions?: ReadonlySet<number> | null;
  onSelectRegion: (id: number | null, screen?: [number, number], mods?: { toggle: boolean }) => void;
  selectedDetector: number | null;
  onSelectDetector: (id: number | null) => void;
  /// Left-drag interaction: "rotate" orbits, "pan" translates. The other stays on RMB.
  dragMode: "rotate" | "pan";
}

function centerAndSize(scene: SceneModel | null): {
  center: [number, number, number];
  size: number;
} {
  if (!scene) return { center: [0, 0, 0], size: 20 };
  const [min, max] = scene.bounds;
  const center: [number, number, number] = [
    (min[0] + max[0]) / 2,
    (min[1] + max[1]) / 2,
    (min[2] + max[2]) / 2,
  ];
  const size = Math.max(max[0] - min[0], max[1] - min[1], max[2] - min[2], 1);
  return { center, size };
}

export function Scene(props: Props) {
  const {
    scene,
    view,
    rays,
    rayThreshold,
    rayMode,
    rayBandCount,
    rayEnabledBands,
    tracks,
    trackVisible,
    escapedOnly,
    renderModes,
    colorOverrides,
    selectedRegion,
    selectedRegions,
    unassignedRegions,
    pickableRegions,
    onSelectRegion,
    selectedDetector,
    onSelectDetector,
    dragMode,
  } = props;
  const controlsRef = useRef<any>(null);
  const { center, size } = useMemo(() => centerAndSize(scene), [scene]);

  // One BufferGeometry per STEP prototype, shared by every placed instance
  // (mesh_instance render shapes reference these by index).
  // Keyed on the prototype ARRAY identity (not the whole scene): scene
  // refetches that reuse the previous protos array skip the GPU rebuild.
  const meshProtos = scene?.mesh_protos;
  const protoGeometries = useMemo(() => {
    const protos = meshProtos ?? [];
    return protos.map((p) => {
      const g = new THREE.BufferGeometry();
      g.setAttribute("position", new THREE.Float32BufferAttribute(p.positions, 3));
      g.setIndex(p.indices);
      g.computeVertexNormals();
      return g;
    });
  }, [meshProtos]);
  // Manually-constructed geometries shared by RegionShape via the `geometry`
  // prop — react-three-fiber won't auto-dispose these, so a new STEP scene
  // (a fresh `meshProtos` array) leaked every prototype geometry from the one
  // it replaced without this.
  useEffect(() => () => protoGeometries.forEach((g) => g.dispose()), [protoGeometries]);

  // Left mouse / one-finger drag does the active mode; the other stays on the right
  // button / two fingers so both gestures are always reachable. Scroll always zooms.
  const pan = dragMode === "pan";
  const mouseButtons = {
    LEFT: pan ? THREE.MOUSE.PAN : THREE.MOUSE.ROTATE,
    MIDDLE: THREE.MOUSE.DOLLY,
    RIGHT: pan ? THREE.MOUSE.ROTATE : THREE.MOUSE.PAN,
  };
  const touches = {
    ONE: pan ? THREE.TOUCH.PAN : THREE.TOUCH.ROTATE,
    TWO: pan ? THREE.TOUCH.DOLLY_ROTATE : THREE.TOUCH.DOLLY_PAN,
  };

  return (
    <Canvas
      camera={{ position: [size, size * 0.8, size], fov: 45 }}
      // "demand" instead of the default continuous 60fps loop: nothing here animates
      // on its own (the one exception, DetectorMarker's constant-pixel-size scaling,
      // only needs to update when the camera moves — OrbitControls already calls
      // invalidate() on every change, so it still redraws correctly). A long adjoint
      // run leaves this canvas mounted and rendering for minutes at 60fps for no
      // reason; capping dpr avoids full native-Retina-resolution framebuffers, which
      // is disproportionately expensive on Safari's WebGL/Metal backend.
      frameloop="demand"
      dpr={[1, 2]}
      onPointerMissed={() => {
        onSelectRegion(null);
        onSelectDetector(null);
      }}
    >
      <color attach="background" args={["#0d1117"]} />
      <ambientLight intensity={0.6} />
      <directionalLight position={[1, 2, 3]} intensity={0.8} />
      <directionalLight position={[-2, -1, -1]} intensity={0.3} />

      <Grid
        args={[size * 4, size * 4]}
        cellSize={size / 10}
        sectionSize={size}
        infiniteGrid
        fadeDistance={size * 6}
        position={[center[0], center[1] - size * 0.6, center[2]]}
        cellColor="#26313d"
        sectionColor="#3a4b5c"
      />

      {scene?.regions.map((r) => (
        <RegionShape
          key={r.id}
          region={r}
          protoGeometries={protoGeometries}
          selected={selectedRegion === r.id || (selectedRegions?.has(r.id) ?? false)}
          unassigned={unassignedRegions?.has(r.id)}
          pickable={!pickableRegions || pickableRegions.has(r.id)}
          mode={renderModes[r.id] ?? "solid"}
          colorOverride={colorOverrides[r.id]}
          onSelect={onSelectRegion}
        />
      ))}

      {scene && (
        <Detectors
          detectors={scene.detectors}
          selectedDetector={selectedDetector}
          onSelect={onSelectDetector}
        />
      )}

      <RaysView rays={rays} threshold={rayThreshold} sceneSize={size} mode={rayMode} nBands={rayBandCount} enabledBands={rayEnabledBands} />
      <TracksView tracks={tracks} visible={trackVisible} escapedOnly={escapedOnly} />

      <CameraRig center={center} size={size} view={view} controlsRef={controlsRef} />
      <OrbitControls
        ref={controlsRef}
        makeDefault
        target={center}
        enablePan
        mouseButtons={mouseButtons}
        touches={touches}
      />
      <GizmoHelper alignment="bottom-right" margin={[80, 80]}>
        <GizmoViewport axisColors={["#ff6b6b", "#7cd992", "#4ea1ff"]} labelColor="white" />
      </GizmoHelper>
    </Canvas>
  );
}
