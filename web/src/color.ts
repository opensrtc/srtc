import * as THREE from "three";

// Deterministic, readable color per material id (golden-angle hue rotation).
export function materialColor(materialId: number, isVoid: boolean): THREE.Color {
  if (isVoid) return new THREE.Color(0.4, 0.45, 0.5);
  const hue = (materialId * 137.508) % 360;
  return new THREE.Color().setHSL(hue / 360, 0.55, 0.55);
}
