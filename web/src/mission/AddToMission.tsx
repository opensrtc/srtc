import { useState } from "react";

interface Props {
  /** Name of the applied profile, or null when none is. */
  active: string | null;
  onAdd: () => Promise<void>;
  /** What this tab contributes, for the button's tooltip. */
  what: string;
}

/**
 * "Add to mission" — write what is loaded now into the applied mission profile,
 * from the tab where it was just edited.
 *
 * A mission is a snapshot of the whole live environment, not a basket items are
 * put into one at a time, so this saves everything rather than just `what`. The
 * button exists because the association was otherwise invisible: you could load
 * a spectrum here and have no indication it belonged to the mission named in
 * the menu bar, nor any way to record it without remembering to reopen the
 * Mission panel.
 */
export function AddToMission({ active, onAdd, what }: Props) {
  const [busy, setBusy] = useState(false);
  return (
    <div className="row addmission" style={{ alignItems: "center", gap: 6 }}>
      <button
        className="chip"
        disabled={busy}
        title={
          active
            ? `Save ${what} — and everything else currently loaded — into the mission profile "${active}". A mission stores the whole environment, so this updates all of it.`
            : "No mission profile is applied. Opens the Mission panel so you can name and save one."
        }
        onClick={() => {
          setBusy(true);
          void onAdd().finally(() => setBusy(false));
        }}
      >
        {busy ? "Saving…" : active ? `Add to mission: ${active}` : "Add to a mission…"}
      </button>
      <span className="k">
        {active
          ? "updates the whole saved mission, not just this tab"
          : "no mission applied yet"}
      </span>
    </div>
  );
}

/**
 * Put the curves a run just made into the mission, so its raytraces offer them
 * whatever the loaded spectra become later.
 */
export function AddCurves({
  n,
  added,
  mission,
  onAdd,
}: {
  n: number;
  added: boolean;
  mission: string | null;
  onAdd: () => Promise<void>;
}) {
  const [busy, setBusy] = useState(false);
  const what = n === 1 ? "curve" : `${n} curves`;
  if (added) {
    return (
      <div className="save-ok">
        ✓ {what} in mission <b>{mission}</b>
      </div>
    );
  }
  return (
    <button
      disabled={busy}
      title={
        mission
          ? `Saves the ${what} and everything else loaded now into "${mission}"`
          : "No mission is applied: opens the Mission panel to name and save one with the curve in it"
      }
      onClick={() => {
        setBusy(true);
        void onAdd().finally(() => setBusy(false));
      }}
    >
      {busy ? "Saving…" : `Add ${what} to mission${mission ? `: ${mission}` : "…"}`}
    </button>
  );
}
