import { useCallback, useEffect, useRef, useState } from "react";

import { checkIntegrity, type IntegrityModel, type OverlapView, type UserShape } from "./api";
import { CollapsibleSection } from "./CollapsibleSection";
import { chooseOwner, cutAwayEntirely, openSurfaces, shortNames } from "./overlaps";

interface Props {
  base: { deck_text?: string; path?: string } | null;
  shapes: UserShape[];
  /** Region selected in the tree/scene, highlighted in the mass table. */
  selectedRegion: number | null;
  onSelectRegion: (id: number) => void;
  /** Store new overlap priorities on the shapes, by position in `shapes`. */
  onSetOverlapPriorities: (priorities: Map<number, number>) => void;
}

const fmtMass = (g: number): string => {
  if (g >= 1000) return `${(g / 1000).toFixed(3)} kg`;
  if (g >= 1) return `${g.toFixed(2)} g`;
  return `${g.toExponential(2)} g`;
};
const fmtVol = (cc: number): string => (cc >= 1 ? cc.toFixed(2) : cc.toExponential(2));

/** One overlap: what is shared, who keeps it, and the buttons to change that. */
function OverlapRow({
  model,
  overlap: o,
  busy,
  onKeep,
  onSelectRegion,
}: {
  model: IntegrityModel;
  overlap: OverlapView;
  busy: boolean;
  onKeep: (winner: number, loser: number) => void;
  onSelectRegion: (id: number) => void;
}) {
  const [nameA, nameB] = shortNames(o.name_a, o.name_b);
  const parts = [
    { region: o.region_a, shape: o.shape_a, name: nameA, full: o.name_a },
    { region: o.region_b, shape: o.shape_b, name: nameB, full: o.name_b },
  ];
  const keeper = parts.find((p) => p.region === o.owner) ?? parts[0];
  const cut = parts.find((p) => p !== keeper)!;
  const gone = cutAwayEntirely(model, o);
  const openIds = openSurfaces(model, o);
  const open = parts.filter((p) => openIds.includes(p.region));
  const show = (p: (typeof parts)[number]) => (
    <button
      className="linklike"
      title={`Show ${p.full} in the 3D view`}
      onClick={() => onSelectRegion(p.region)}
    >
      {p.name}
    </button>
  );
  return (
    <li>
      <div>
        {show(parts[0])} and {show(parts[1])} share <b>{fmtVol(o.overlap_cm3)} cm³</b>
      </div>
      {o.shape_a != null && o.shape_b != null ? (
        <div className="overlap-keep" role="group" aria-label={`Part kept where ${nameA} and ${nameB} overlap`}>
          {parts.map((p) => {
            const kept = p === keeper;
            const other = p === parts[0] ? parts[1] : parts[0];
            return (
              <button
                key={p.region}
                className={kept ? "active" : undefined}
                aria-pressed={kept}
                disabled={busy}
                title={kept ? `${p.full} fills the shared volume` : `Let ${p.full} fill the shared volume`}
                onClick={() => !kept && onKeep(p.shape!, other.shape!)}
              >
                {kept ? `✓ ${p.name} kept` : `Keep ${p.name}`}
              </button>
            );
          })}
        </div>
      ) : null}
      <div className="overlap-note">
        {o.shape_a == null && o.shape_b == null
          ? `Both are cells of the loaded deck, which uses the first one listed: ${keeper.name}. Edit the deck to change this.`
          : o.shape_a == null || o.shape_b == null
            ? `${keeper.name} was added here, so it replaces the loaded deck's ${cut.name} there.`
            : gone
              ? ""
              : `${cut.name} is cut away where they meet.`}
        {o.same_material && " Both have the same material and density, so the dose is the same either way."}
      </div>
      {gone && (
        <div className="overlap-alert">
          {cut.name} lies entirely inside {keeper.name}, so it is removed from the model.
        </div>
      )}
      {open.length > 0 && (
        <div className="overlap-alert">
          {open.map((p) => p.name).join(" and ")} did not import as a closed solid, so this overlap
          may not be real. Repair the part in CAD and import it again, or delete it here.
        </div>
      )}
    </li>
  );
}

// Mass & overlap integrity check for the current geometry (deck + GUI shapes).
export function IntegrityPanel({
  base,
  shapes,
  selectedRegion,
  onSelectRegion,
  onSetOverlapPriorities,
}: Props) {
  const [model, setModel] = useState<IntegrityModel | null>(null);
  const [busy, setBusy] = useState(false);
  const [err, setErr] = useState<string | null>(null);
  const [samples, setSamples] = useState(200_000);
  // What the shown result was computed for; anything else means it is out of date.
  const [checked, setChecked] = useState<{ base: Props["base"]; shapes: UserShape[] } | null>(null);
  const stale = checked != null && (checked.base !== base || checked.shapes !== shapes);
  const recheck = useRef(false);

  const run = useCallback(async () => {
    setBusy(true);
    setErr(null);
    try {
      setModel(await checkIntegrity({ ...(base ?? {}), shapes, samples }));
      setChecked({ base, shapes });
    } catch (e) {
      setErr(e instanceof Error ? e.message : String(e));
    } finally {
      setBusy(false);
    }
  }, [base, shapes, samples]);

  // A choice is stored on the shapes, so the numbers follow once they arrive.
  const keep = (winner: number, loser: number) => {
    if (!model) return;
    recheck.current = true;
    onSetOverlapPriorities(chooseOwner(shapes, model.overlaps, winner, loser));
  };
  useEffect(() => {
    if (!recheck.current) return;
    recheck.current = false;
    void run();
  }, [shapes, run]);

  // Agreement between the two independent methods (import-quality signal).
  const agree =
    model && model.total_mass_g > 0
      ? Math.abs(model.raytrace_mass_g - model.total_mass_g) / model.total_mass_g
      : null;

  return (
    <CollapsibleSection title="Mass & overlaps" className="integrity">
      <div className="row">
        <button disabled={busy} onClick={() => void run()}>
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
          {stale && !busy && (
            <div className="integrity-stale">
              The geometry has changed since this check.{" "}
              <button className="linklike" onClick={() => void run()}>
                Check again
              </button>
            </div>
          )}
          {model.has_overlaps ? (
            <div className="integrity-warn">
              <b>
                ⚠{" "}
                {model.overlaps.length === 1
                  ? "2 parts overlap"
                  : `${model.overlaps.length} pairs of parts overlap`}
              </b>
              <p>
                Only one part can fill a shared space. Choose which one to keep there; the other is
                cut away. SRTC runs, the ray preview, the saved deck and the masses below all use
                your choice.
              </p>
              <ul className="overlap-list">
                {model.overlaps.map((o) => (
                  <OverlapRow
                    key={`${o.region_a}-${o.region_b}`}
                    model={model}
                    overlap={o}
                    busy={busy || stale}
                    onKeep={keep}
                    onSelectRegion={onSelectRegion}
                  />
                ))}
              </ul>
              <p>
                If the parts should not touch at all, move, resize or delete one of them, then check
                again.
              </p>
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
                <td colSpan={3}>Total (each overlap counted once)</td>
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
