import * as THREE from "three";

// Ray "damage" colormap. `t` in [0,1]: 0 = thinnest ray (least shielding → MOST dose
// / damage) = hot red; 1 = thickest ray (well shielded → least dose) = cool blue.
export function damageColor(t: number): THREE.Color {
  const c = Math.min(Math.max(t, 0), 1);
  return new THREE.Color().setHSL(c * 0.66, 0.9, 0.55); // 0=red .33=green .66=blue
}

// CSS gradient matching `damageColor` (left = thin/red = most dose, right = thick/blue).
export const DAMAGE_GRADIENT =
  "linear-gradient(to right, hsl(0,90%,55%), hsl(60,90%,55%), hsl(120,90%,55%), hsl(180,90%,55%), hsl(240,90%,55%))";

// Distinct colors per particle type for track visualization: electrons red,
// protons blue, photons green, neutrons yellow.
export function particleColor(type: string): string {
  switch (type) {
    case "electron":
      return "#ff6b6b"; // red
    case "proton":
      return "#4ea1ff"; // blue
    case "photon":
      return "#7cd992"; // green
    case "neutron":
      return "#ffd166"; // yellow
    case "rustino":
      return "#e0e0e0"; // white — a zero-interaction straight ray
    default:
      return "#c0a0ff"; // other
  }
}
