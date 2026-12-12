import { useState } from "react";
import type { DetectorDoseRow, DetectorSpectrumRow } from "./api";
import { exportDetectorOutputs } from "./api";

interface Props {
  dose: DetectorDoseRow[];
  /// Plain rows, or (Adjoint MC, whose per-detector spectra are fetched on
  /// demand rather than kept resident — see ResultsPopup) a provider that
  /// fetches every detector's spectrum only when the user actually exports,
  /// not eagerly just because the results panel is open.
  spectrum: DetectorSpectrumRow[] | (() => Promise<DetectorSpectrumRow[]>);
  /// Whether a spectrum export exists at all — can't be read off `spectrum`
  /// when it's a not-yet-called provider.
  hasSpectrum: boolean;
  defaultFolder: string;
  /// What the doses are doses of (mission, environment, time multiplier):
  /// written as `#` lines at the head of each file.
  notes?: string[];
}

// Writes a completed run's per-detector results to disk under a user-named
// folder, using standardized filenames (DetectorDose.txt, and
// DetectorSpectrum.txt when spectra were tallied) — a persistent,
// script-friendly counterpart to the in-browser results table. Shared between
// the Raytrace and Adjoint MC tabs.
export function OutputExport({ dose, spectrum, hasSpectrum, defaultFolder, notes }: Props) {
  const [folder, setFolder] = useState(defaultFolder);
  const [busy, setBusy] = useState(false);
  const [result, setResult] = useState<{ dir: string; files: string[] } | null>(null);
  const [error, setError] = useState<string | null>(null);

  if (dose.length === 0 && !hasSpectrum) return null;

  const save = async () => {
    setBusy(true);
    setError(null);
    setResult(null);
    try {
      const rows = typeof spectrum === "function" ? await spectrum() : spectrum;
      const r = await exportDetectorOutputs(folder, dose, rows, notes ?? []);
      setResult(r);
    } catch (e) {
      setError(e instanceof Error ? e.message : String(e));
    } finally {
      setBusy(false);
    }
  };

  return (
    <div style={{ marginTop: 8 }}>
      <div className="popup-section">save output files</div>
      <div className="row" style={{ alignItems: "center", gap: 6 }}>
        <label className="num" style={{ flex: 2, minWidth: 0 }}>
          <span>output folder</span>
          <input
            value={folder}
            onChange={(e) => setFolder(e.target.value)}
            placeholder="e.g. leo_600km_al_1mm"
            title="results are written to <outputs>/<this name>/DetectorDose.txt (+ DetectorSpectrum.txt)"
          />
        </label>
        <button disabled={busy || !folder.trim()} onClick={save} style={{ marginLeft: "auto" }}>
          {busy ? "Saving…" : "Save output files"}
        </button>
      </div>
      {result && (
        <div className="save-ok">
          Saved to <code>{result.dir}</code>
          <ul style={{ margin: "4px 0 0 18px", padding: 0 }}>
            {result.files.map((f) => (
              <li key={f}>
                <code>{f}</code>
              </li>
            ))}
          </ul>
        </div>
      )}
      {error && <div className="save-err">{error}</div>}
    </div>
  );
}
