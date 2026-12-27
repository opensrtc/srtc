import { useCallback, useEffect, useRef, useState } from "react";
import {
  getJob,
  listStepImports,
  startStepImport,
  StepImportSummary,
  StepPartSummary,
  uploadStep,
  UserShape,
} from "./api";
import { CollapsibleSection } from "./CollapsibleSection";
import { MaterialSelect } from "./MaterialSelect";
import type { MaterialEntry } from "./api";
import { isNonConforming, OUTCOME_HINT } from "./partFilter";
import { pickedMaterial, pickerValue } from "./voidMaterial";

interface Props {
  onAdd: (shape: UserShape) => void;
  /// Full compendium list for the per-part material picker.
  materials: MaterialEntry[];
  onNewMaterial?: (assign: (m: MaterialEntry) => void) => void;
  /// Place a whole assembly: all instances as one named group (flat).
  onAddAssembly: (name: string, shapes: UserShape[]) => void;
  /// Place a whole assembly with its STEP structure: occurrence paths become
  /// nested sub-assembly folders in the geometry tree.
  onAddAssemblyNested?: (name: string, parts: { path: string; shape: UserShape }[]) => void;
  /// The server's import list changed (a conversion finished): whoever keeps an
  /// index of imports for the part inspector should re-read it.
  onImportsChanged?: () => void;
}

// Upload a STEP file, convert it with srtc-cad (as a backend job), then offer
// the imported parts — with their repair outcomes — for placement in the scene.
export function StepImportPanel({ onAdd, materials, onNewMaterial, onAddAssembly, onAddAssemblyNested, onImportsChanged }: Props) {
  const [imports, setImports] = useState<StepImportSummary[]>([]);
  const [phase, setPhase] = useState<"idle" | "uploading" | "importing">("idle");
  const [log, setLog] = useState("");
  // Parts imported vs remaining, parsed from srtc-cad's "[import] …" lines.
  const [progress, setProgress] = useState<{ stage: string; done: number; total: number } | null>(
    null,
  );
  const [error, setError] = useState<string | null>(null);
  // Per-part material choice, keyed `${geo_dir}:${part_id}`.
  const [mats, setMats] = useState<Record<string, { id: number; density: number }>>({});
  // Per-import "show all parts" toggle (default: only parts with issues).
  const [showAll, setShowAll] = useState<Record<string, boolean>>({});
  // Parts the user has left out of "Add assembly", keyed like `mats`. A part
  // with no entry is included unless the import failed on it: there is no mesh
  // to place for a failed part, so it starts left out.
  const [excluded, setExcluded] = useState<Record<string, boolean>>({});
  const fileInput = useRef<HTMLInputElement | null>(null);
  const timer = useRef<number | null>(null);
  // Imports that already existed on the server when this session started —
  // hidden so each session starts fresh (re-upload to use a file again).
  const preexisting = useRef<Set<string> | null>(null);

  const refresh = useCallback(() => {
    listStepImports()
      .then((all) => {
        if (preexisting.current === null) {
          preexisting.current = new Set(all.map((i) => i.geo_dir));
        }
        const stale = preexisting.current;
        setImports(all.filter((i) => !stale.has(i.geo_dir)));
      })
      .catch(() => {});
  }, []);
  useEffect(() => {
    refresh();
    return () => {
      if (timer.current) window.clearTimeout(timer.current);
    };
  }, [refresh]);

  const pollJob = useCallback(
    (id: string) => {
      const tick = async () => {
        try {
          const snap = await getJob(id);
          const tail = snap.log_tail ?? "";
          setLog(tail);
          const marks = [...tail.matchAll(/\[import\] (extract|part) (\d+)\/(\d+)/g)];
          const last = marks[marks.length - 1];
          setProgress(last ? { stage: last[1], done: +last[2], total: +last[3] } : null);
          if (snap.status === "running") {
            timer.current = window.setTimeout(tick, 1000);
          } else {
            setPhase("idle");
            if (snap.status === "failed") {
              setError(snap.error ?? "import failed");
            }
            refresh();
            onImportsChanged?.();
          }
        } catch (e) {
          setPhase("idle");
          setError(e instanceof Error ? e.message : String(e));
        }
      };
      tick();
    },
    [refresh, onImportsChanged],
  );

  const importFile = useCallback(
    async (file: File) => {
      setError(null);
      setLog("");
      setProgress(null);
      try {
        setPhase("uploading");
        const up = await uploadStep(file);
        setPhase("importing");
        const { job_id } = await startStepImport({ path: up.path });
        pollJob(job_id);
      } catch (e) {
        setPhase("idle");
        setError(e instanceof Error ? e.message : String(e));
      }
    },
    [pollJob],
  );

  // Imported parts start UNASSIGNED (material 0, `void` unset) — the run is blocked until the
  // user picks a real material, so a STEP part can't silently trace as the wrong material.
  const matFor = (key: string) =>
    key in mats ? pickedMaterial(mats[key].id, mats[key].density) : { material_id: 0, density: 0, void: undefined };

  const addPart = (imp: StepImportSummary, part: StepPartSummary) => {
    const key = `${imp.geo_dir}:${part.id}`;
    const m = matFor(key);
    onAdd({
      kind: "mesh_part",
      file: `${imp.geo_dir}/geometry.h5`,
      part: part.id,
      offset: [0, 0, 0],
      ...m,
      name: part.name,
    });
  };

  const isExcluded = (imp: StepImportSummary, part: StepPartSummary) =>
    excluded[`${imp.geo_dir}:${part.id}`] ?? part.outcome === "failed";
  const setPartsExcluded = (imp: StepImportSummary, parts: StepPartSummary[], value: boolean) =>
    setExcluded((prev) => {
      const next = { ...prev };
      for (const p of parts) next[`${imp.geo_dir}:${p.id}`] = value;
      return next;
    });
  /// Instances "Add assembly" would place: those whose part is not left out.
  const keptInstances = (imp: StepImportSummary) => {
    const out = new Set(imp.parts.filter((p) => isExcluded(imp, p)).map((p) => p.id));
    return (imp.instance_list ?? []).filter((i) => !out.has(i.prototype)).length;
  };

  const shortSource = (p: string) => p.split("/").pop() ?? p;

  // One MeshPart per stored occurrence, each with its instance transform and
  // the material currently chosen for its prototype.
  const addAssembly = (imp: StepImportSummary) => {
    const insts = imp.instance_list ?? [];
    // A v3 artifact carries each occurrence's per-level chain, so the tree can
    // rebuild the sub-assembly levels as real groups. The leaf then selects its
    // prototype by `part` and carries only its own level's placement — using
    // `instance` as well would apply the fully composed transform a second time.
    // Older artifacts have no chain and keep the flat `instance=` placement.
    const chained = insts.length > 0 && insts.every((i) => (i.chain?.length ?? 0) > 0);
    const shapes: UserShape[] = insts.map((inst, k) => {
      const m = matFor(`${imp.geo_dir}:${inst.prototype}`);
      return {
        kind: "mesh_part",
        file: `${imp.geo_dir}/geometry.h5`,
        ...(chained ? { part: inst.prototype } : { instance: String(k) }),
        offset: [0, 0, 0],
        ...m,
        name: inst.path,
      };
    });
    const name = shortSource(imp.source_file).replace(/\.(step|stp|igs|iges)$/i, "");
    // Left-out parts are dropped AFTER the shapes are built: an older artifact
    // places by `instance=<k>`, an index into the import's full instance list,
    // so the kept instances must keep the numbers they had.
    const left = new Set(imp.parts.filter((p) => isExcluded(imp, p)).map((p) => p.id));
    const keep = insts.map((inst) => !left.has(inst.prototype));
    if (onAddAssemblyNested) {
      // Preserve the STEP product structure: each occurrence path (e.g.
      // `as1/rod-assembly/rod`) becomes a folder chain in the tree.
      onAddAssemblyNested(
        name,
        insts
          .map((inst, k) => ({
            path: inst.path,
            shape: shapes[k],
            chain: chained ? inst.chain : undefined,
          }))
          .filter((_, k) => keep[k]),
      );
    } else {
      onAddAssembly(
        name,
        shapes.filter((_, k) => keep[k]),
      );
    }
  };

  return (
    <CollapsibleSection title="Import STEP" defaultOpen={false}>
      <div className="row">
        <input
          ref={fileInput}
          type="file"
          accept=".step,.stp,.igs,.iges"
          style={{ display: "none" }}
          onChange={(e) => {
            const f = e.target.files?.[0];
            if (f) importFile(f);
            e.target.value = "";
          }}
        />
        <button
          className="add"
          disabled={phase !== "idle"}
          onClick={() => fileInput.current?.click()}
          title="Upload a STEP (.step/.stp) or IGES (.igs/.iges) file and convert it to transport meshes (srtc-cad)"
        >
          {phase === "uploading"
            ? "Uploading…"
            : phase === "importing"
              ? "Converting…"
              : "⤒ Upload STEP / IGES"}
        </button>
      </div>
      {phase === "importing" && progress && (
        <div className="step-progress">
          <div className="step-progress-label">
            {progress.stage === "extract" ? "Extracting" : "Converting"} part {progress.done} of{" "}
            {progress.total}
            {progress.stage === "part" && progress.done < progress.total
              ? ` — ${progress.total - progress.done} remaining`
              : ""}
          </div>
          <div className="step-progress-track">
            <div
              className="step-progress-fill"
              style={{ width: `${(100 * progress.done) / Math.max(progress.total, 1)}%` }}
            />
          </div>
        </div>
      )}
      {phase === "importing" && log && (
        <pre className="joblog" style={{ maxHeight: "6em", overflow: "auto" }}>
          {log}
        </pre>
      )}
      {error && <div className="error">{error}</div>}

      {imports.map((imp) => {
        const okParts = imp.parts.filter((p) => p.outcome === "clean" || p.outcome === "healed");
        const problemParts = imp.parts.filter((p) => isNonConforming(p.outcome));
        const nInst = imp.instance_list?.length ?? 0;
        const nKept = keptInstances(imp);
        const problemsOut = problemParts.filter((p) => isExcluded(imp, p)).length;
        const expanded = showAll[imp.geo_dir] ?? false;
        const listed = expanded ? imp.parts : problemParts;
        return (
        <div key={imp.geo_dir} className="step-import">
          <div
            className="builder-head step-import-head"
            title={`${imp.source_file}\n${imp.totals.parts} part(s), ${imp.instances} instance(s)`}
          >
            <span>
              {shortSource(imp.source_file)}
              {imp.instances > 0 ? ` — ${imp.instances} instances` : ""}
              <span className="step-part-meta step-total-vol">
                Σ V = {imp.parts.reduce((s, p) => s + (p.volume_cm3 || 0), 0).toFixed(2)} cm³
              </span>
            </span>
            {(imp.instance_list?.length ?? 0) > 0 && (
              <button
                className="add"
                title="Place the assembly's instances (each with its stored transform) as one movable group, without the parts left out below. Parts start unassigned; assign materials from the assembly folder or the part filter in the navigator."
                disabled={nKept === 0}
                onClick={() => addAssembly(imp)}
              >
                + Add assembly{nKept < nInst ? ` (${nKept} of ${nInst})` : ""}
              </button>
            )}
          </div>
          <div className="step-part-meta step-import-summary">
            <span>
              {okParts.length} part(s) imported OK
              {problemParts.length > 0 ? ` · ${problemParts.length} with issues (listed)` : ""}
            </span>
            <button
              className="linklike"
              onClick={() => setShowAll((prev) => ({ ...prev, [imp.geo_dir]: !expanded }))}
            >
              {expanded ? "show issues only" : "show all parts"}
            </button>
          </div>
          {problemParts.length > 0 && nInst > 0 && (
            <div className="step-part-meta step-import-summary">
              <span>
                {problemsOut === 0
                  ? "all parts with issues will be added"
                  : `${problemsOut} of ${problemParts.length} with issues left out`}
              </span>
              <button
                className="linklike"
                title="Leave every part the import could not close (degraded, bounding-box fallback, failed) out of the assembly — or put them back"
                onClick={() =>
                  setPartsExcluded(imp, problemParts, problemsOut < problemParts.length)
                }
              >
                {problemsOut < problemParts.length ? "leave out all with issues" : "put them back"}
              </button>
            </div>
          )}
          <div className="step-part-meta step-import-hint">
            Parts are added unassigned and drawn amber until a material is set — use the
            assembly folder or the part filter in the navigator, or click a part in the 3D
            view. Runs stay blocked while any part is unassigned.
          </div>
          {listed.map((part) => {
            const key = `${imp.geo_dir}:${part.id}`;
            const m = matFor(key);
            const massG = part.volume_cm3 * m.density;
            const out = nInst > 0 && isExcluded(imp, part);
            return (
              <div className={`step-part-wrap${out ? " step-part-out" : ""}`} key={key}>
                <div className="row step-part">
                  <span
                    className={`outcome outcome-${part.outcome}`}
                    title={`${OUTCOME_HINT[part.outcome] ?? part.outcome}${
                      part.warnings.length ? "\n" + part.warnings.join("\n") : ""
                    }`}
                  >
                    {part.outcome === "clean" || part.outcome === "healed"
                      ? "●"
                      : part.outcome === "failed"
                        ? "✕"
                        : "▲"}
                  </span>
                  <span className="step-part-name" title={`${part.triangles} triangles`}>
                    {part.name}
                  </span>
                  <MaterialSelect
                    materials={materials}
                    value={pickerValue(m)}
                    allowVoid
                    onSelect={(sel) =>
                      setMats((prev) => ({
                        ...prev,
                        [key]: { id: sel.id, density: sel.density_g_cm3 },
                      }))
                    }
                    placeholder="(no material)"
                    onNew={onNewMaterial}
                  />
                  <button
                    className="add"
                    disabled={part.outcome === "failed"}
                    onClick={() => addPart(imp, part)}
                  >
                    + Add
                  </button>
                  {nInst > 0 && <button
                    className="mini step-part-x"
                    disabled={part.outcome === "failed"}
                    title={
                      part.outcome === "failed"
                        ? "nothing to place: the import produced no mesh for this part"
                        : out
                          ? "put this part back into the assembly"
                          : "leave this part out when the assembly is added"
                    }
                    onClick={() => setPartsExcluded(imp, [part], !out)}
                  >
                    {out ? "↺" : "✕"}
                  </button>}
                </div>
                <div className="step-part-meta">
                  <span title="Mesh volume (signed, divergence theorem)">
                    V = {part.volume_cm3.toFixed(3)} cm³
                  </span>
                  <span title={`${part.volume_cm3.toFixed(3)} cm³ × ${m.density} g/cm³`}>
                    ≈ {massG >= 1000 ? `${(massG / 1000).toFixed(3)} kg` : `${massG.toFixed(2)} g`}
                  </span>
                  {!part.watertight && (
                    <span
                      className="step-part-warn"
                      title="Mesh is not watertight; the enclosed volume is approximate"
                    >
                      ⚠ not watertight — volume approximate
                    </span>
                  )}
                </div>
              </div>
            );
          })}
        </div>
        );
      })}
    </CollapsibleSection>
  );
}
