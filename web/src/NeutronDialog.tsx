import { useEffect, useState } from "react";
import { neutronAdvice, type ShieldedPoint } from "./neutronAdvice";

interface Props {
  /** Measures the shielding at every scored point. */
  measure: () => Promise<ShieldedPoint[]>;
  /** False when the physics library has no neutron data. */
  available: boolean;
  /** Hydrogen-rich materials in the model, by name. */
  hydrogenRich: string[];
  /** The answer: include neutrons or not; null when the run was cancelled. */
  onDone: (neutrons: boolean | null) => void;
}

/** Asks, before an adjoint run, whether to transport neutrons. Never remembers
 *  the last answer: they are off unless this run needs them. */
export function NeutronDialog({ measure, available, hydrogenRich, onDone }: Props) {
  const [neutrons, setNeutrons] = useState(false);
  const [points, setPoints] = useState<ShieldedPoint[] | null>(null);
  const [failed, setFailed] = useState<string | null>(null);

  useEffect(() => {
    let live = true;
    measure()
      .then((p) => live && setPoints(p))
      .catch((e) => live && setFailed(e instanceof Error ? e.message : String(e)));
    return () => {
      live = false;
    };
    // Once per dialog: it is mounted for one run.
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  useEffect(() => {
    const onKey = (e: KeyboardEvent) => e.key === "Escape" && onDone(null);
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, [onDone]);

  const advice = points ? neutronAdvice(points) : null;
  const thins = (points ?? []).map((p) => p.thin);
  const range = thins.length
    ? Math.min(...thins) === Math.max(...thins)
      ? thins[0].toFixed(1)
      : `${Math.min(...thins).toFixed(1)}–${Math.max(...thins).toFixed(1)}`
    : null;

  return (
    <div
      className="matbuilder-overlay"
      onMouseDown={(e) => e.target === e.currentTarget && onDone(null)}
    >
      <div className="matbuilder neutron-dialog" role="dialog" aria-modal="true" aria-label="Run options">
        <div className="popup-head">
          <span className="popup-title">Include neutrons?</span>
          <button className="rm" title="cancel the run" onClick={() => onDone(null)}>
            ✕
          </button>
        </div>
        <p className="rayhint">
          Protons make neutrons in the shielding. They add run time and usually carry little of the
          dose, so they are left out unless you ask for them.
        </p>
        <div className="info-row" title="In 9 of 10 directions the shielding is at least this thick. Dose comes in through the thin side, so that is what decides.">
          <span className="k">shielding (thin side)</span>
          <span className="v">
            {range ? `${range} g/cm²` : failed ? "not measured" : points ? "no detector" : "measuring…"}
          </span>
        </div>
        {advice && (
          <div className={advice.level === "recommended" ? "dosewarning strong" : "dosewarning"}>
            ⚠ {advice.text}
          </div>
        )}
        {failed && <div className="dosewarning">⚠ The shielding could not be measured: {failed}</div>}
        {hydrogenRich.length > 0 && (
          <div className="dosewarning">
            ⚠ This model has hydrogen-rich material ({hydrogenRich.join(", ")}). The neutron share
            there is uncertain, and with neutrons on the dose behind it is known to read low (about 6%
            behind 20 g/cm² of polyethylene).
          </div>
        )}
        <label className="checkrow">
          <input
            type="checkbox"
            checked={neutrons}
            disabled={!available}
            onChange={(e) => setNeutrons(e.target.checked)}
          />
          <span>Include neutrons</span>
        </label>
        {!available && (
          <div className="rayhint">
            The physics library on this server has no neutron data. Build the full one with{" "}
            <code>./scripts/fetch_physics_data.sh --neutrons</code> to include them.
          </div>
        )}
        <div className="row" style={{ justifyContent: "flex-end", gap: 6, marginTop: 10 }}>
          <button onClick={() => onDone(null)}>Cancel</button>
          <button autoFocus onClick={() => onDone(neutrons)}>
            {neutrons ? "Run with neutrons" : "Run without neutrons"}
          </button>
        </div>
      </div>
    </div>
  );
}
