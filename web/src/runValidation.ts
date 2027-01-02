// Pre-run validation shared by the Raytrace and Adjoint MC tabs.
//
// A physics run is only meaningful when there is a detector with an assigned
// dose-response material, sitting inside geometry that is itself made of real
// materials. Unassigned geometry (material 0 = void) contributes no areal density,
// so folding a dose-depth curve through it silently produces bad numbers — the very
// confusion this gate exists to prevent.

import { MaterialEntry, RaysModel, SceneModel } from "./api";
import { isUnassigned } from "./voidMaterial";
import { noProtonText } from "./materialGate";

/** Detector id → assigned dose-response material (App's `detectorMaterials`). */
export type DetectorMaterialMap = Record<number, { id: number; name: string; slug: string }>;

/** A user shape's material; 0 is void if `void` is set, else no material yet. */
export interface HasMaterialId {
  material_id: number;
  void?: boolean;
  name?: string;
}

export interface ValidationInput {
  scene: SceneModel | null;
  /** GUI-authored shapes (flattened tree). */
  shapes: HasMaterialId[];
  /** Point-detector ids selected for the run. */
  selectedIds: Set<number>;
  detectorMaterials: DetectorMaterialMap;
}

// Synchronous, scene-only checks. Returns one human-readable problem per issue
// (empty array = ready to run, modulo the async shielding check below).
export function runProblems({
  scene,
  shapes,
  selectedIds,
  detectorMaterials,
}: ValidationInput): string[] {
  const problems: string[] = [];

  const pointDetectors =
    scene?.detectors.filter((d) => d.kind === "point") ?? [];

  // 1. At least one point detector must exist and be selected.
  if (pointDetectors.length === 0) {
    problems.push("No detector — add a point detector on the Detectors tab.");
  } else if (selectedIds.size === 0) {
    problems.push("No detector selected — check at least one detector below.");
  }

  // 2. Every selected detector must have an assigned dose-response material.
  for (const d of pointDetectors) {
    if (selectedIds.has(d.id) && !detectorMaterials[d.id]) {
      problems.push(
        `Detector "${d.name}" has no material — assign one on the Detectors tab.`,
      );
    }
  }

  // 3. Every GUI-authored geometry must have a material assigned (id 0 = void).
  // Imported assemblies place hundreds of void parts at once — aggregate past a
  // handful so the problem list stays readable and points at the bulk fix.
  const unassigned = shapes
    .map((s, i) => ({ s, i }))
    .filter(({ s }) => isUnassigned(s));
  if (unassigned.length > 5) {
    problems.push(
      `${unassigned.length} parts have no material (imported parts start without one) — ` +
        `select the assembly folder in the parts tree and use its material select to ` +
        `bulk-assign, or click individual parts in the 3D view.`,
    );
  } else {
    for (const { s, i } of unassigned) {
      const label = s.name?.trim() || `shape ${i + 1}`;
      problems.push(`Geometry "${label}" has no material — assign one before running.`);
    }
  }

  return problems;
}

// The linear workflow as explicit steps: geometry → materials → detectors →
// environment. Each step owns the blocking problems it can fix; the readiness
// strip renders them as a numbered stepper (a step with no problems is "done").
// `runProblems` (above) stays the flat gate the run tabs use.
export interface WorkflowStep {
  id: "geometry" | "materials" | "detectors" | "environment";
  label: string;
  problems: string[];
}

export function workflowSteps(
  { scene, shapes, selectedIds, detectorMaterials }: ValidationInput,
  materials: MaterialEntry[],
  hasSpectrum: boolean,
): WorkflowStep[] {
  const geometry: string[] = [];
  const materialProblems: string[] = [];
  const detectors: string[] = [];
  const environment: string[] = [];

  const deckCells = (scene?.regions ?? []).filter((r) => r.cell !== null && !r.is_world);
  if (shapes.length === 0 && deckCells.length === 0) {
    geometry.push("No geometry — insert a shape (1 Geometry) or load a deck (File ▸ Load).");
  }

  shapes.forEach((s, i) => {
    if (isUnassigned(s)) {
      const label = s.name?.trim() || `shape ${i + 1}`;
      materialProblems.push(`Geometry "${label}" has no material — assign one in the part navigator.`);
    }
  });
  materialProblems.push(...adjointMaterialProblems(shapes, materials).problems);

  const pointDetectors = scene?.detectors.filter((d) => d.kind === "point") ?? [];
  if (pointDetectors.length === 0) {
    detectors.push("No detector — add a point detector on the Detectors tab.");
  } else if (selectedIds.size === 0) {
    detectors.push("No detector selected — check at least one detector.");
  }
  for (const d of pointDetectors) {
    if (selectedIds.has(d.id) && !detectorMaterials[d.id]) {
      detectors.push(`Detector "${d.name}" has no material — assign one on the Detectors tab.`);
    }
  }

  if (!hasSpectrum) {
    environment.push(
      "No source spectrum — set a proton/electron spectrum on the Environment tab.",
    );
  }

  return [
    { id: "geometry", label: "Geometry", problems: geometry },
    { id: "materials", label: "Materials", problems: materialProblems },
    { id: "detectors", label: "Detectors", problems: detectors },
    { id: "environment", label: "Environment", problems: environment },
  ];
}

// Adjoint-specific material fidelity checks.
//
// Nothing blocks HERE. A material without physics data is refused by the server when
// the run is sent, and the build offered in place (materialGate.ts); this says so ahead.
//
// User materials used to block for a real reason: `em_stopping.h5` carries NIST
// stopping curves for compendium ids 0-410 only, so a user material built with an
// empty table and got ZERO ionization slowdown. That gap is closed — the build now
// synthesizes stopping from the material's elemental composition by Bragg additivity
// (`srtc-data/src/multigroup/bragg.rs`), validated against NIST to within 10% for
// electrons above 100 keV and 15% for protons above 1 MeV. Below ~1 MeV the proton
// branch runs low (see the module docs); that is flagged here rather than hidden,
// because it is the one band where a synthesized material is materially worse than
// a pre-built one.
export function adjointMaterialProblems(
  shapes: HasMaterialId[],
  materials: MaterialEntry[],
): { problems: string[]; warnings: string[]; notes: string[] } {
  const problems: string[] = [];
  const warnings: string[] = [];
  const toBuild: string[] = [];
  const synthesized: string[] = [];
  const seen = new Set<number>();
  for (const s of shapes) {
    if (!s.material_id || seen.has(s.material_id)) continue;
    seen.add(s.material_id);
    const m = materials.find((x) => x.id === s.material_id);
    if (!m) continue;
    if (m.no_proton_data?.length) warnings.push(`${m.name}: ${noProtonText(m.no_proton_data)}`);
    if (m.adjoint_ready && m.prebuilt) continue;
    toBuild.push(m.name);
    if (m.user) synthesized.push(m.name);
  }
  const notes: string[] = [];
  if (toBuild.length > 0) {
    notes.push(
      `No physics data yet for: ${toBuild.join(", ")}. Run offers to build it first, which takes several minutes.`,
    );
  }
  if (synthesized.length > 0) {
    warnings.push(
      `${synthesized.join(", ")}: stopping power is synthesized from the elemental composition (Bragg additivity), not tabulated NIST data — within ~10% for electrons and ~15% for protons above 1 MeV, but low below 1 MeV.`,
    );
  }
  return { problems, warnings, notes };
}

/// Everything the scene is made of, for the material checks: the shapes added in the
/// viewer and the cells of a loaded deck.
export function sceneMaterials(scene: SceneModel | null, shapes: HasMaterialId[]): HasMaterialId[] {
  const cells = (scene?.regions ?? []).filter((r) => r.cell !== null && !r.is_world);
  return [...shapes, ...cells];
}

// Non-blocking heads-up for **loaded-deck** cells that carry no material (material 0 =
// void). Unlike an unassigned GUI shape, a deck cell is explicitly void by the author's
// choice — often legitimate empty space (the source/space region) — so this warns rather
// than blocks. The world/kill (graveyard) region is always void by design and excluded.
// GUI shapes have no cell number: one the user made void is warned about here too, and
// one without a material is handled by `runProblems` (blocking).
export function deckMaterialWarnings(scene: SceneModel | null, shapes: HasMaterialId[]): string[] {
  const warnings = shapes
    .map((s, i) => ({ s, label: s.name?.trim() || `shape ${i + 1}` }))
    .filter(({ s }) => s.void && !s.material_id)
    .map(({ label }) => `Part "${label}" is void — the run crosses it as empty space.`);
  if (warnings.length > 5) {
    warnings.splice(0, warnings.length, `${warnings.length} parts are void — the run crosses them as empty space.`);
  }
  if (!scene) return warnings;
  for (const r of scene.regions) {
    if (r.is_world || r.cell == null) continue;
    if (r.material_id === 0) {
      warnings.push(`Deck cell ${r.cell} "${r.name}" has no material (void) — assign one if it should be solid.`);
    }
  }
  return warnings;
}

/// Said after a raytrace whose electron dose came through layers of light and heavy
/// materials (`mixed_shield_dose_share` of the result, above 0.1).
export function mixedShieldWarning(detector: string, share: number): string {
  return (
    `Detector "${detector}": ${Math.round(100 * share)}% of the dose is electrons through layers of light and heavy ` +
    "materials. The raytrace does not see the order of layers and can read 0.7 to 1.8 times the right dose there. " +
    "Use the adjoint for this detector."
  );
}

// Async shielding check, evaluated per detector at run time (needs a 4π ray cast).
// `rays` comes from the existing `/api/geometry/rays` endpoint (traceRays).
//   - blocking: no material in ANY direction (detector sits in open vacuum).
//   - warning : some direction has zero material (detector not fully enclosed).
export interface ShieldingVerdict {
  blocked: string | null;
  warning: string | null;
}

export function shieldingVerdict(detectorName: string, rays: RaysModel): ShieldingVerdict {
  if (!(rays.max_g_cm2 > 0)) {
    return {
      blocked: `Detector "${detectorName}" has no shielding mass around it — enclose it in geometry.`,
      warning: null,
    };
  }
  if (!(rays.min_g_cm2 > 0)) {
    return {
      blocked: null,
      warning: `Detector "${detectorName}" is not fully enclosed (some directions see no material).`,
    };
  }
  return { blocked: null, warning: null };
}
