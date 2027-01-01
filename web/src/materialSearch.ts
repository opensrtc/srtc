import type { MaterialEntry } from "./api";
import { VOID_ENTRY } from "./voidMaterial";

/// The picker's list for `query`, best match first: Enter takes the first one.
/// An exact name, then names that start with the text, then the rest (#172);
/// within each, materials the library holds come first, then by name.
export function searchMaterials(choices: MaterialEntry[], query: string): MaterialEntry[] {
  const q = query.trim().toLowerCase();
  const match = (m: MaterialEntry) => {
    const name = m.name.toLowerCase();
    return !q || name === q ? 0 : name.startsWith(q) ? 1 : 2;
  };
  const fidelity = (m: MaterialEntry) =>
    m === VOID_ENTRY ? -1 : m.prebuilt ? 0 : m.adjoint_ready ? 1 : 2;
  return choices
    .filter((m) => m.name.toLowerCase().includes(q) || m.slug.toLowerCase().includes(q))
    .sort(
      (a, b) =>
        match(a) - match(b) || fidelity(a) - fidelity(b) || a.name.localeCompare(b.name),
    )
    .slice(0, 60);
}
