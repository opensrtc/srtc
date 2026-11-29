import { useMemo } from "react";
import * as THREE from "three";
import { Canvas } from "@react-three/fiber";
import { OrbitControls, GizmoHelper, GizmoViewport, Grid } from "@react-three/drei";
import type { SceneModel } from "../api";
import type { RenderMode } from "../ShapeContextMenu";
import { RegionShape } from "../RegionShape";
import { Detectors } from "../Detectors";

// Read-only, manipulable 3D view for the exported report: the same region meshes and
// detector markers as the live viewer, with orbit/zoom. Clicking a region or detector
// selects it (the report shows its details/dose); clicking empty space clears.
export function ReportScene({
  scene,
  renderModes,
  selectedRegion,
  selectedDetector,
  onSelectRegion,
  onSelectDetector,
}: {
  scene: SceneModel;
  renderModes: Record<number, RenderMode>;
  selectedRegion: number | null;
  selectedDetector: number | null;
  onSelectRegion: (id: number | null) => void;
  onSelectDetector: (id: number | null) => void;
}) {
  const { center, size } = useMemo(() => {
    const [min, max] = scene.bounds;
    return {
      center: [
        (min[0] + max[0]) / 2,
        (min[1] + max[1]) / 2,
        (min[2] + max[2]) / 2,
      ] as [number, number, number],
      size: Math.max(max[0] - min[0], max[1] - min[1], max[2] - min[2], 1),
    };
  }, [scene]);

  const protoGeometries = useMemo(() => {
    const protos = scene.mesh_protos ?? [];
    return protos.map((p) => {
      const g = new THREE.BufferGeometry();
      g.setAttribute("position", new THREE.Float32BufferAttribute(p.positions, 3));
      g.setIndex(p.indices);
      g.computeVertexNormals();
      return g;
    });
  }, [scene]);

  return (
    <Canvas
      camera={{ position: [size, size * 0.8, size], fov: 45 }}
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
      {scene.regions.map((r) => (
        <RegionShape
          key={r.id}
          region={r}
          protoGeometries={protoGeometries}
          selected={selectedRegion === r.id}
          mode={renderModes[r.id] ?? "solid"}
          onSelect={(id) => {
            onSelectDetector(null);
            onSelectRegion(id);
          }}
        />
      ))}
      <Detectors
        detectors={scene.detectors}
        selectedDetector={selectedDetector}
        onSelect={(id) => {
          onSelectRegion(null);
          onSelectDetector(id);
        }}
      />
      <OrbitControls makeDefault target={center} />
      <GizmoHelper alignment="bottom-right" margin={[64, 64]}>
        <GizmoViewport axisColors={["#ff6b6b", "#7cd992", "#4ea1ff"]} labelColor="white" />
      </GizmoHelper>
    </Canvas>
  );
}
