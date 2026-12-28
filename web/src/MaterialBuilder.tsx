import { useEffect, useMemo, useState } from "react";
import {
  createMaterial,
  deleteMaterial,
  listElements,
  ElementInfo,
  MaterialEntry,
} from "./api";
import { NumField } from "./NumField";
import type { MaterialBuilds } from "./useMaterialGate";
import { noProtonText } from "./materialGate";

interface Props {
  /** Existing user materials (for the manage list). */
  userMaterials: MaterialEntry[];
  onCreated: (m: MaterialEntry) => void;
  /** Builds physics data, with its own progress dialog. */
  builds: MaterialBuilds;
  /** Re-fetch the material list (after delete). */
  onChanged: () => void;
  onClose: () => void;
}

// Standard 18-column periodic-table grid position for element Z (1–98).
// Lanthanides (57–71) and actinides (89–98) drop to detached rows 9/10.
function gridPos(z: number): { row: number; col: number } {
  if (z === 1) return { row: 1, col: 1 };
  if (z === 2) return { row: 1, col: 18 };
  if (z <= 18) {
    const period = z <= 10 ? 2 : 3;
    const offset = z - (period === 2 ? 2 : 10); // 1..8 within the period
    return { row: period, col: offset <= 2 ? offset : 10 + offset };
  }
  if (z <= 54) {
    const period = z <= 36 ? 4 : 5;
    const offset = z - (period === 4 ? 18 : 36); // 1..18
    return { row: period, col: offset };
  }
  if (z >= 57 && z <= 71) return { row: 9, col: z - 57 + 3 };
  if (z >= 89 && z <= 98) return { row: 10, col: z - 89 + 3 };
  if (z <= 86) {
    const offset = z < 57 ? z - 54 : z - 71 + 3; // Cs,Ba then Hf..Rn
    return { row: 6, col: offset };
  }
  return { row: 7, col: z - 86 }; // Fr, Ra
}

// Modal dialog: build a material by atom percent on a clickable periodic table,
// set density + name, and save it to the server-side user compendium. Also
// manages existing user materials (delete / build adjoint data).
export function MaterialBuilder({ userMaterials, builds, onCreated, onChanged, onClose }: Props) {
  const [elements, setElements] = useState<ElementInfo[]>([]);
  const [picked, setPicked] = useState<{ z: number; atom_pct: number }[]>([]);
  const [name, setName] = useState("");
  const [density, setDensity] = useState(1.0);
  const [error, setError] = useState<string | null>(null);
  const [saving, setSaving] = useState(false);

  useEffect(() => {
    listElements().then(setElements).catch(() => undefined);
  }, []);

  const byZ = useMemo(() => new Map(elements.map((e) => [e.z, e])), [elements]);
  const pctSum = picked.reduce((a, p) => a + p.atom_pct, 0);
  const meanA = pctSum
    ? picked.reduce((a, p) => a + (p.atom_pct / pctSum) * (byZ.get(p.z)?.atomic_mass_g_mol ?? 0), 0)
    : 0;

  const noProtons = picked
    .map((p) => byZ.get(p.z))
    .filter((e) => e?.proton_data === false)
    .map((e) => e!.symbol);

  const toggle = (z: number) => {
    setPicked((prev) =>
      prev.some((p) => p.z === z)
        ? prev.filter((p) => p.z !== z)
        : [...prev, { z, atom_pct: 100 }],
    );
  };

  const save = async () => {
    setError(null);
    setSaving(true);
    try {
      const entry = await createMaterial({
        name,
        density_g_cm3: density,
        elements: picked,
      });
      onCreated(entry);
    } catch (e) {
      setError(e instanceof Error ? e.message : String(e));
    } finally {
      setSaving(false);
    }
  };

  return (
    <div className="matbuilder-overlay" onMouseDown={(e) => e.target === e.currentTarget && onClose()}>
      <div className="matbuilder">
        <div className="popup-head">
          <span className="popup-title">New material — composition by atom %</span>
          <button className="rm" title="close" onClick={onClose}>
            ✕
          </button>
        </div>

        <div className="ptable">
          {elements.map((e) => {
            const pos = gridPos(e.z);
            const sel = picked.some((p) => p.z === e.z);
            return (
              <button
                key={e.z}
                className={`ptile${sel ? " selected" : ""}`}
                disabled={e.buildable === false}
                style={{ gridRow: pos.row, gridColumn: pos.col }}
                title={
                  `${e.name} (Z=${e.z}, A=${e.atomic_mass_g_mol})` +
                  (e.buildable === false
                    ? " — no nuclear data, so a material with it cannot be built"
                    : e.proton_data === false
                      ? " — no proton reaction data"
                      : "")
                }
                onClick={() => toggle(e.z)}
              >
                <span className="ptile-z">{e.z}</span>
                {e.symbol}
              </button>
            );
          })}
        </div>

        {picked.length > 0 && (
          <div className="matbuilder-rows">
            {picked.map((p) => {
              const info = byZ.get(p.z);
              const atomFrac = pctSum ? p.atom_pct / pctSum : 0;
              const weightFrac =
                meanA > 0 ? (atomFrac * (info?.atomic_mass_g_mol ?? 0)) / meanA : 0;
              return (
                <div key={p.z} className="matbuilder-row">
                  <span className="matbuilder-sym">{info?.symbol ?? p.z}</span>
                  <NumField
                    value={p.atom_pct}
                    min={1e-12}
                    onCommit={(v) =>
                      setPicked((prev) =>
                        prev.map((q) => (q.z === p.z ? { ...q, atom_pct: v } : q)),
                      )
                    }
                    title="atom percent (normalized on save)"
                  />
                  <span className="k">at%</span>
                  <span className="matbuilder-wt">→ {(weightFrac * 100).toFixed(2)} wt%</span>
                  <button className="rm" title="remove element" onClick={() => toggle(p.z)}>
                    ✕
                  </button>
                </div>
              );
            })}
            <div className="matbuilder-row matbuilder-summary">
              <span className="k">
                ⟨A⟩ = {meanA.toFixed(3)} g/mol
                {Math.abs(pctSum - 100) > 0.01 ? ` · Σ = ${pctSum.toFixed(2)}% (normalized on save)` : ""}
              </span>
            </div>
          </div>
        )}

        {noProtons.length > 0 && (
          <div className="dosewarning">
            ⚠ {noProtonText(noProtons)}
          </div>
        )}

        <div className="matbuilder-row">
          <span className="k">name</span>
          <input
            type="text"
            value={name}
            placeholder="e.g. Ti-6Al-4V"
            onChange={(e) => setName(e.target.value)}
          />
          <span className="k">density</span>
          <NumField value={density} min={1e-12} onCommit={setDensity} title="bulk density [g/cm³]" />
          <span className="k">g/cm³</span>
          <button
            className="add"
            disabled={saving || picked.length === 0 || !name.trim() || !(density > 0)}
            onClick={save}
          >
            Save material
          </button>
        </div>
        {error && <div className="matbuilder-error">{error}</div>}
        <div className="rayhint">
          A saved material needs its physics data built from the nuclear data of its elements
          before a run can use it. Build it below, or when a run asks for it; it takes several
          minutes. Greyed-out elements have no nuclear data, so no material with them can be built.
        </div>

        {userMaterials.length > 0 && (
          <>
            <div className="popup-section">your materials</div>
            {userMaterials.map((m) => (
              <div key={m.id} className="matbuilder-row">
                <span className="matbuilder-name">{m.name}</span>
                <span className="matselect-rho">{m.density_g_cm3.toFixed(3)} g/cm³</span>
                {m.adjoint_ready && m.prebuilt ? (
                  <span className="matbadge matbadge-adjoint">built</span>
                ) : builds.building.includes(m.name) ? (
                  <span className="matbadge matbadge-analytic">building…</span>
                ) : (
                  <button
                    className="mini"
                    title="build this material's physics data (1D and 3D) from the raw nuclear data; several minutes"
                    disabled={builds.building.length > 0}
                    onClick={() => builds.build([m])}
                  >
                    build data
                  </button>
                )}
                <button
                  className="rm"
                  title="delete this material"
                  onClick={async () => {
                    try {
                      await deleteMaterial(m.id);
                      onChanged();
                    } catch (e) {
                      setError(e instanceof Error ? e.message : String(e));
                    }
                  }}
                >
                  ✕
                </button>
              </div>
            ))}
          </>
        )}
      </div>
    </div>
  );
}
