// Void as a choice, kept apart from "no material yet".
//
// Both are material 0 in a deck, so a part says which it is: `void: true` means
// the user made it empty space. Without it, material 0 is a part nobody has
// given a material, and a run is refused.
import type { MaterialEntry } from "./api";

/// The picker's entry for empty space. It takes the place of compendium id 0
/// (B-110 plastic), which no 3D deck can name: 0 is void there.
export const VOID_ENTRY: MaterialEntry = {
  id: 0,
  name: "Void (empty space)",
  slug: "void",
  density_g_cm3: 0,
  prebuilt: true,
  adjoint_ready: true,
};

/// The fields a part takes when `materialId` is picked for it; 0 is void.
export function pickedMaterial(materialId: number, density: number) {
  return materialId === 0
    ? { material_id: 0, density: 0, void: true }
    : { material_id: materialId, density, void: undefined };
}

export const isUnassigned = (s: { material_id: number; void?: boolean }): boolean =>
  !s.material_id && !s.void;

/// What a material picker shows for a part: nothing until something was picked.
export const pickerValue = (s: { material_id: number; void?: boolean }): number | undefined =>
  isUnassigned(s) ? undefined : s.material_id;
