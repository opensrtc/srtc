import { useEffect } from "react";
import { useThree } from "@react-three/fiber";
import * as THREE from "three";

export type ViewMode = "xy" | "xz" | "yz" | "iso";

export interface ViewRequest {
  mode: ViewMode;
  nonce: number;
  /// When set, orbit/zoom onto this point (e.g. a selected detector) instead of the scene
  /// center. `focusSize` gives the zoom framing radius.
  focus?: [number, number, number];
  focusSize?: number;
}

interface Props {
  center: [number, number, number];
  size: number;
  view: ViewRequest;
  controlsRef: React.MutableRefObject<any>;
}

// Moves the camera to standard views (xy/xz/yz/iso) whenever `view.nonce` changes.
export function CameraRig({ center, size, view, controlsRef }: Props) {
  const camera = useThree((s) => s.camera);

  useEffect(() => {
    const focus = view.focus ?? center;
    const c = new THREE.Vector3(focus[0], focus[1], focus[2]);
    const framing = view.focus ? (view.focusSize ?? size * 0.35) : size;
    const dist = Math.max(framing * 1.8, 0.2);
    let pos: THREE.Vector3;
    let up = new THREE.Vector3(0, 1, 0);
    switch (view.mode) {
      case "xy": // look down -Z
        pos = c.clone().add(new THREE.Vector3(0, 0, dist));
        up = new THREE.Vector3(0, 1, 0);
        break;
      case "xz": // look down -Y
        pos = c.clone().add(new THREE.Vector3(0, dist, 0));
        up = new THREE.Vector3(0, 0, 1);
        break;
      case "yz": // look down -X
        pos = c.clone().add(new THREE.Vector3(dist, 0, 0));
        up = new THREE.Vector3(0, 0, 1);
        break;
      default: // iso
        pos = c.clone().add(new THREE.Vector3(1, 0.8, 1).normalize().multiplyScalar(dist));
        up = new THREE.Vector3(0, 1, 0);
    }
    camera.up.copy(up);
    camera.position.copy(pos);
    camera.near = Math.max(dist / 1000, 0.01);
    camera.far = dist * 100;
    camera.updateProjectionMatrix();
    camera.lookAt(c);
    const controls = controlsRef.current;
    if (controls) {
      controls.target.copy(c);
      controls.update();
    }
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [view.nonce]);

  return null;
}
