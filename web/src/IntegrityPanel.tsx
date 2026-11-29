import { useCallback, useState } from "react";

import { checkIntegrity, type IntegrityModel, type UserShape } from "./api";
import { CollapsibleSection } from "./CollapsibleSection";

interface Props {
  base: { deck_text?: string; path?: string } | null;
  shapes: UserShape[];
  /** Region selected in the tree/scene, highlighted in the mass table. */
  selectedRegion: number | null;
  onSelectRegion: (id: number) => void;
}

const fmtMass = (g: number): string => {
  if (g >= 1000) return `${(g / 1000).toFixed(3)} kg`;
  if (g >= 1) return `${g.toFixed(2)} g`;
  return `${g.toExponential(2)} g`;
};
const fmtVol = (cc: number): string => (cc >= 1 ? cc.toFixed(2) : cc.toExponential(2));

// Order overlap-owner choices first so the backend's priority resolution honors
// them; unlisted regions fall back to the default (shapes win, then base cells).
function buildPriority(model: IntegrityModel, owners: Record<string, number>): number[] | undefined {
  const keys = Object.keys(owners);
  if (keys.length === 0) return undefined;
  const priority: number[] = [];
  const push = (id: number) => {
    if (!priority.includes(id)) priority.push(id);
  };
  for (const k of keys) push(owners[k]);
  for (const r of model.regions) push(r.region_id);
  return priority;
}

// Mass & overlap integrity check for the current geometry (deck + GUI shapes).
export function IntegrityPanel({ base, shapes, selectedRegion, onSelectRegion }: Props) {
  const [model, setModel] = useState<IntegrityModel | null>(null);
  const [busy, setBusy] = useState(false);
  const [err, setErr] = useState<string | null>(null);
  const [samples, setSamples] = useState(200_000);
  // Per-overlap owner override, keyed by "a-b" → region id kept.
  const [owners, setOwners] = useState<Record<string, number>>({});

  const run = useCallback(
    async (ownerOverride?: Record<string, number>) => {
      setBusy(true);
      setErr(null);
      try {
        const priority = model ? buildPriority(model, ownerOverride ?? owners) : undefined;
        const m = await checkIntegrity({ ...(base ?? {}), shapes, samples, priority });
        setModel(m);
      } catch (e) {
        setErr(e instanceof Error ? e.message : String(e));
      } finally {
        setBusy(false);
      }
    },
    [base, shapes, samples, model, owners],
  );

  const setOwner = useCallback(
    (key: string, regionId: number) => {
      const next = { ...owners, [key]: regionId };
      setOwners(next);
      void run(next);
    },
    [owners, run],
  );

  // Agreement between the two independent methods (import-quality signal).
  const agree =
    model && model.total_mass_g > 0
      ? Math.abs(model.raytrace_mass_g - model.total_mass_g) / model.total_mass_g
      : null;

  return (
    <CollapsibleSection title="Mass & overlaps" className="integrity">
      <div className="row">
        <button disabled={busy} onClick={() => run()}>
          {busy ? "Checking…" : "Check mass & overlaps"}
        </button>
        <label className="num">
          <span>samples</span>
          <input
            type="number"
            step={50_000}
            min={20_000}
            value={samples}
            onChange={(e) => setSamples(parseInt(e.target.value || "0", 10))}
          />
        </label>
      </div>

      {err && <div className="save-err">{err}</div>}

      {model && (
        <>
          {model.has_overlaps ? (
            <div className="integrity-warn">
              ⚠ {model.overlaps.length} overlapping region pair
              {model.overlaps.length > 1 ? "s" : ""} — volume is double-counted unless one
              region owns each overlap. Pick the owner to keep:
              <table className="integrity-table">
                <thead>
                  <tr>
                    <th>overlap</th>
                    <th>cm³</th>
                    <th>owner</th>
                  </tr>
                </thead>
                <tbody>
                  {model.overlaps.map((o) => {
                    const key = `${o.region_a}-${o.region_b}`;
                    const owner = owners[key] ?? o.region_a;
                    return (
                      <tr key={key}>
                        <td>
                          {o.name_a} ∩ {o.name_b}
                        </td>
                        <td>{fmtVol(o.overlap_cm3)}</td>
                        <td>
                          <select
                            value={owner}
                            onChange={(e) => setOwner(key, parseInt(e.target.value, 10))}
                          >
                            <option value={o.region_a}>{o.name_a}</option>
                            <option value={o.region_b}>{o.name_b}</option>
                          </select>
                        </td>
                      </tr>
                    );
                  })}
                </tbody>
              </table>
            </div>
          ) : (
            <div className="integrity-ok">✓ no overlaps detected</div>
          )}

          <table className="integrity-table masses">
            <thead>
              <tr>
                <th>region</th>
                <th>ρ</th>
                <th>vol cm³</th>
                <th>mass</th>
              </tr>
            </thead>
            <tbody>
              {model.regions.map((r) => (
                <tr
                  key={r.region_id}
                  className={r.region_id === selectedRegion ? "sel" : undefined}
                  onClick={() => onSelectRegion(r.region_id)}
                >
                  <td>
                    {r.name}
                    <span className="mat"> · {r.material_name}</span>
                  </td>
                  <td>{r.density_g_cm3.toFixed(2)}</td>
                  <td
                    title={
                      r.mesh_volume_cm3 != null
                        ? `sampled ${fmtVol(r.volume_cm3)} cm³ vs exact mesh (import) ${fmtVol(
                            r.mesh_volume_cm3,
                          )} cm³`
                        : undefined
                    }
                  >
                    {fmtVol(r.volume_cm3)}
                    {r.mesh_volume_cm3 != null && (
                      <span className="mat"> · mesh {fmtVol(r.mesh_volume_cm3)}</span>
                    )}
                  </td>
                  <td>{fmtMass(r.mass_g)}</td>
                </tr>
              ))}
              <tr className="total">
                <td colSpan={3}>Total (overlap-resolved)</td>
                <td>{fmtMass(model.total_mass_g)}</td>
              </tr>
              <tr className="raytrace">
                <td colSpan={3}>4π raytrace cross-check</td>
                <td>{fmtMass(model.raytrace_mass_g)}</td>
              </tr>
            </tbody>
          </table>

          <div className="rayhint">
            Volumetric mass is Monte-Carlo ({model.samples.toLocaleString()} samples), overlap-aware.
            The 4π raytrace is an independent r²-weighted estimate from an interior point;
            {agree != null && (
              <>
                {" "}
                the two agree to {(agree * 100).toFixed(1)}%
                {agree > 0.05 ? " — large gaps suggest a non-watertight mesh or off-center origin." : "."}
              </>
            )}{" "}
            Click a row to select that body. For STEP/mesh parts the row also shows the
            exact <b>mesh</b> (import) volume next to the sampled one — they should agree if
            the mesh is watertight, cross-checking the imported mass representation.
          </div>
        </>
      )}
    </CollapsibleSection>
  );
}
