import { useMemo, useState } from "react";
import type { MaterialEntry, SceneModel } from "./api";
import type { DockPanel } from "./MenuBar";
import {
  adjointMaterialProblems,
  deckMaterialWarnings,
  sceneMaterials,
  DetectorMaterialMap,
  HasMaterialId,
  WorkflowStep,
  workflowSteps,
} from "./runValidation";

interface Props {
  scene: SceneModel | null;
  shapes: HasMaterialId[];
  detectorMaterials: DetectorMaterialMap;
  materials: MaterialEntry[];
  /** ≥2-point proton or electron spectrum is set (Environment step). */
  hasSpectrum: boolean;
  onOpenPanel: (p: DockPanel) => void;
}

/// Which dock panel advances a given step (null = fix it in the always-visible
/// part navigator on the left).
const STEP_PANEL: Record<WorkflowStep["id"], DockPanel | null> = {
  geometry: "insert-shape",
  materials: null,
  detectors: "detectors",
  environment: "environment",
};

// Persistent stepper under the top menu — the linear-workflow backbone. The
// numbered steps mirror the menu entries (1 Geometry … 4 Environment, then
// 5 Run); a completed step shows a check, an incomplete one shows how many
// selections are missing and expands to the list, each item opening the panel
// that fixes it. "▶ 5 Run" lights up when every step is done and opens the
// consolidated Run panel.
export function ReadinessStrip({
  scene,
  shapes,
  detectorMaterials,
  materials,
  hasSpectrum,
  onOpenPanel,
}: Props) {
  const [open, setOpen] = useState<WorkflowStep["id"] | "warn" | null>(null);

  const { steps, warnings } = useMemo(() => {
    // The strip treats every existing point detector as in-play; the run
    // tabs keep their precise per-selection gates.
    const allPoint = new Set(
      (scene?.detectors ?? []).filter((d) => d.kind === "point").map((d) => d.id),
    );
    return {
      steps: workflowSteps(
        { scene, shapes, selectedIds: allPoint, detectorMaterials },
        materials,
        hasSpectrum,
      ),
      warnings: (() => {
        const mat = adjointMaterialProblems(sceneMaterials(scene, shapes), materials);
        return [...deckMaterialWarnings(scene, shapes), ...mat.warnings, ...mat.notes];
      })(),
    };
  }, [scene, shapes, detectorMaterials, materials, hasSpectrum]);

  if (!scene) return null;

  const allDone = steps.every((s) => s.problems.length === 0);
  const openStep = steps.find((s) => s.id === open);

  return (
    <div className="readiness overlay">
      {steps.map((s, i) => {
        const done = s.problems.length === 0;
        return (
          <button
            key={s.id}
            className={`chip ${done ? "chip-ok" : "chip-block"}`}
            title={
              done
                ? `${s.label}: complete`
                : `${s.label}: ${s.problems.length} missing — click for the list`
            }
            onClick={() => {
              if (done) {
                const panel = STEP_PANEL[s.id];
                if (panel) onOpenPanel(panel);
                setOpen(null);
              } else {
                setOpen(open === s.id ? null : s.id);
              }
            }}
          >
            {i + 1} {s.label} {done ? "✓" : `— ${s.problems.length}`}
          </button>
        );
      })}
      <button
        className={`chip ${allDone ? "chip-run" : ""}`}
        title={
          allDone
            ? "All steps complete — open the Run panel"
            : "Complete the steps to the left, then run"
        }
        onClick={() => {
          onOpenPanel("run");
          setOpen(null);
        }}
      >
        ▶ 5 Run
      </button>
      {warnings.length > 0 && (
        <button
          className="chip chip-warn"
          title="Non-blocking heads-up"
          onClick={() => setOpen(open === "warn" ? null : "warn")}
        >
          {warnings.length} warning{warnings.length > 1 ? "s" : ""}
        </button>
      )}

      {openStep && openStep.problems.length > 0 && (
        <div className="readiness-list">
          {openStep.problems.map((p, i) => {
            const panel = STEP_PANEL[openStep.id];
            return (
              <button
                key={i}
                className="readiness-item"
                title={panel ? "open the panel that fixes this" : "fix in the part navigator (left)"}
                onClick={() => panel && onOpenPanel(panel)}
              >
                {p}
              </button>
            );
          })}
        </div>
      )}
      {open === "warn" && warnings.length > 0 && (
        <div className="readiness-list">
          {warnings.map((w, i) => (
            <div key={i} className="readiness-item readiness-warn">
              {w}
            </div>
          ))}
        </div>
      )}
    </div>
  );
}
