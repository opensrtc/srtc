import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import type { HiEnvironment, HiSpecies } from "./api";
import { getHiEnvironment, listHiEnvironments, uploadHiEnvironment } from "./api";
import { colorForZ } from "./heavyIonSpectra";
import { HeavyIonViewer } from "./HeavyIonViewer";
import { NumField } from "./NumField";

export interface HeavyIonSelection {
  file: string;
  /** Species the user has enabled, in file order. */
  species: HiSpecies[];
  /** Heavy-ion tracking cut [MeV/nucleon]: ions slower than this are neither
   *  transported nor counted in a LET spectrum. A property of how the
   *  environment is treated, so it is set here and used by every consumer
   *  (1D Transport's curve, the Raytrace tab) rather than per-tab. */
  minEnergyMevPerNucleon: number;
}

/// CREME96's convention, and the energy below which an ion's residual range
/// stops mattering: Fe-56 at 10 MeV/u ranges ~0.03 g/cm².
export const DEFAULT_ION_MIN_MEV_PER_NUCLEON = 10;

/**
 * The part of this panel a mission profile owns, held by `App` rather than here.
 *
 * It is lifted because this panel unmounts every time the user switches dock
 * panels: kept local, the species selection and the tracking cut reset to the
 * server default on the next visit to the Environment tab, and the reset was
 * published upward — silently swapping the environment the Transport and
 * Raytrace tabs were about to use.
 *
 * `env` (the parsed file) stays local: it is re-fetched from `file`, so storing
 * it would only duplicate a large payload.
 */
export interface HeavyIonSettings {
  /** Bare filename, as `resolve_hi_environment` expects. Empty = none chosen. */
  file: string;
  /** Species name → enabled. Keys not present in the loaded file are ignored. */
  enabled: Record<string, boolean>;
  minEnergyMevPerNucleon: number;
}

export function emptyHeavyIonSettings(): HeavyIonSettings {
  return { file: "", enabled: {}, minEnergyMevPerNucleon: DEFAULT_ION_MIN_MEV_PER_NUCLEON };
}

interface Props {
  /** Lifted so the Raytrace tab can transport exactly what is shown here. */
  onChange: (sel: HeavyIonSelection | null) => void;
  settings: HeavyIonSettings;
  onSettingsChange: (patch: Partial<HeavyIonSettings>) => void;
}

/// Fe-peak and the abundant light species, the ones worth showing by default.
/// Everything else stays available behind the filter rather than crowding a
/// 28-series plot on load.
const DEFAULT_ON = new Set(["proton", "alpha", "C12", "O16", "Si28", "Fe56"]);

export function HeavyIonPanel({ onChange, settings, onSettingsChange }: Props) {
  const { file, enabled, minEnergyMevPerNucleon: minEnergy } = settings;
  const setEnabled = useCallback(
    (next: Record<string, boolean>) => onSettingsChange({ enabled: next }),
    [onSettingsChange],
  );
  const setMinEnergy = useCallback(
    (v: number) => onSettingsChange({ minEnergyMevPerNucleon: v }),
    [onSettingsChange],
  );
  // Read the live settings from inside the stable `load` callback without
  // making it depend on them — the startup effect below must run once per
  // mount, not on every keystroke.
  const settingsRef = useRef(settings);
  settingsRef.current = settings;
  const changeRef = useRef(onSettingsChange);
  changeRef.current = onSettingsChange;

  const [files, setFiles] = useState<string[]>([]);
  const [uploaded, setUploaded] = useState<string[]>([]);
  const [dir, setDir] = useState("");
  const [env, setEnv] = useState<HiEnvironment | null>(null);
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [filterOpen, setFilterOpen] = useState(false);
  const [expanded, setExpanded] = useState(false);
  const filterRef = useRef<HTMLDivElement>(null);
  const uploadRef = useRef<HTMLInputElement>(null);

  // Close the species dropdown on an outside click, like the menu bar's.
  useEffect(() => {
    if (!filterOpen) return;
    const onDown = (e: PointerEvent) => {
      if (filterRef.current && !filterRef.current.contains(e.target as Node)) setFilterOpen(false);
    };
    window.addEventListener("pointerdown", onDown);
    return () => window.removeEventListener("pointerdown", onDown);
  }, [filterOpen]);

  /**
   * Fetch the parsed environment for `name`.
   *
   * The species filter carries across files: a selection is kept whenever the
   * newly loaded file contains any of its species, and falls back to the
   * default set when it contains none of them. Carrying it is what lets a
   * mission profile name its species and have them survive the load; the
   * fallback is what stops a mission built against a different environment
   * from ending up with an empty selection, which publishes `null` upward and
   * drops the heavy-ion leg of the dose curve without saying so.
   */
  const load = useCallback(async (name: string) => {
    setBusy(true);
    setError(null);
    try {
      // withLet: the LET axis and the Raytrace tab both need it, and it is the
      // server's stopping tables that provide it.
      const e = await getHiEnvironment(name, true);
      setEnv(e);
      const carried = settingsRef.current.enabled;
      if (!e.species.some((s) => carried[s.name])) {
        changeRef.current({
          enabled: Object.fromEntries(e.species.map((s) => [s.name, DEFAULT_ON.has(s.name)])),
        });
      }
    } catch (err) {
      setError(err instanceof Error ? err.message : String(err));
      setEnv(null);
    } finally {
      setBusy(false);
    }
  }, []);

  const refreshList = useCallback(async () => {
    const r = await listHiEnvironments();
    setFiles(r.files);
    setUploaded(r.uploaded);
    setDir(r.dir);
    return r;
  }, []);

  // List what is available and, when nothing has been chosen yet, adopt the
  // server's default so heavy ions arrive populated like the AP9/AE9 proton and
  // electron spectra do rather than needing a selection first. A file already
  // chosen — by an earlier visit to this tab, or by a mission profile — is left
  // alone; the effect below is what loads it.
  useEffect(() => {
    let cancelled = false;
    refreshList()
      .then((r) => {
        if (cancelled || settingsRef.current.file || !r.default) return;
        changeRef.current({ file: r.default });
      })
      .catch((e) => setError(e instanceof Error ? e.message : String(e)));
    return () => {
      cancelled = true;
    };
  }, [refreshList]);

  // The single place a file is fetched: on mount, when the user picks one from
  // the dropdown, and when a mission profile applies one while this panel is
  // open. Keyed on the file we last *attempted* rather than on the loaded `env`
  // — a failed load clears `env`, and keying on that would re-fire this effect
  // and retry the same broken file forever.
  const attempted = useRef<string | null>(null);
  useEffect(() => {
    if (!file) {
      attempted.current = null;
      setEnv(null);
      return;
    }
    if (attempted.current === file) return;
    attempted.current = file;
    void load(file);
  }, [file, load]);

  const onUpload = async (e: React.ChangeEvent<HTMLInputElement>) => {
    const f = e.target.files?.[0];
    e.target.value = ""; // allow re-selecting the same file
    if (!f) return;
    setBusy(true);
    setError(null);
    try {
      const { file: stored } = await uploadHiEnvironment(f);
      await refreshList();
      onSettingsChange({ file: stored });
    } catch (err) {
      setError(err instanceof Error ? err.message : String(err));
    } finally {
      setBusy(false);
    }
  };

  const selected = useMemo(
    () => (env ? env.species.filter((s) => enabled[s.name]) : []),
    [env, enabled],
  );

  // Publish upward whenever the selection changes.
  useEffect(() => {
    onChange(
      env && selected.length > 0
        ? { file: env.file, species: selected, minEnergyMevPerNucleon: minEnergy }
        : null,
    );
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [env, selected, minEnergy]);

  const allOn = env ? env.species.every((s) => enabled[s.name]) : false;
  const setAll = (on: boolean) =>
    setEnabled(Object.fromEntries((env?.species ?? []).map((s) => [s.name, on])));

  return (
    <div className="detsection">
      <div className="rayhint">
        Heavy-ion (GCR) environment in <b>OLTARIS BON2020</b> or <b>CREME96</b> format —
        the format is detected from the file's content, not its name. Energies are total
        MeV per ion, converted from the file's per-nucleon axis. Selected species transport
        together with the proton/electron spectra on the Transport tab (dose + LET vs
        depth) and in one Raytrace run.
      </div>
      <div className="row" style={{ alignItems: "center", gap: 6 }}>
        <label className="num" style={{ flex: 1, minWidth: 0 }}>
          <span>environment file</span>
          <select
            value={file}
            onChange={(e) => onSettingsChange({ file: e.target.value })}
            title={dir}
          >
            <option value="">— none —</option>
            {uploaded.length > 0 && (
              <optgroup label="Uploaded">
                {uploaded.map((f) => (
                  <option key={`up:${f}`} value={f}>
                    {f}
                  </option>
                ))}
              </optgroup>
            )}
            <optgroup label="Shipped">
              {files.map((f) => (
                <option key={f} value={f}>
                  {f}
                </option>
              ))}
            </optgroup>
          </select>
        </label>
        <button
          onClick={() => uploadRef.current?.click()}
          disabled={busy}
          title="upload a heavy-ion environment file — OLTARIS BON2020 (.dat/.txt) or CREME96 (.flx/.txt); it is parsed server-side, unlike the two-column proton/electron CSVs"
        >
          Load file
        </button>
        <input
          ref={uploadRef}
          type="file"
          accept=".dat,.txt,.flx"
          style={{ display: "none" }}
          onChange={onUpload}
        />
        {busy && <span className="k">loading…</span>}
      </div>
      {error && <div className="save-err">{error}</div>}
      {env?.flux_note && (
        <div className="rayhint" title="the unit convention this file was read under">
          <b>{env.format === "creme96" ? "CREME96" : "OLTARIS"}</b> — {env.flux_note}
        </div>
      )}
      {env && (
        <>
          <div className="row" style={{ alignItems: "center", gap: 6, flexWrap: "wrap" }}>
            <div ref={filterRef} style={{ position: "relative" }}>
              <button className="chip" onClick={() => setFilterOpen((v) => !v)}>
                species ({selected.length}/{env.species.length}) ▾
              </button>
              {filterOpen && (
                <div
                  className="menubar-drop"
                  style={{ maxHeight: 260, overflowY: "auto", minWidth: 190, zIndex: 20 }}
                >
                  <label className="checkrow" style={{ borderBottom: "1px solid #333" }}>
                    <input
                      type="checkbox"
                      checked={allOn}
                      onChange={(e) => setAll(e.target.checked)}
                    />
                    <span>{allOn ? "none" : "all"}</span>
                  </label>
                  {env.species.map((s) => (
                    <label className="checkrow" key={s.name} title={`Z=${s.z} A=${s.a}`}>
                      <input
                        type="checkbox"
                        checked={!!enabled[s.name]}
                        onChange={(e) => setEnabled({ ...enabled, [s.name]: e.target.checked })}
                      />
                      <span style={{ color: colorForZ(s.z) }}>{s.name}</span>
                      <span className="k" style={{ marginLeft: "auto" }}>
                        {s.integral.toExponential(1)}
                      </span>
                    </label>
                  ))}
                </div>
              )}
            </div>
            <label className="num">
              <span>min energy [MeV/u]</span>
              <NumField
                value={minEnergy}
                min={0}
                onCommit={setMinEnergy}
                title="heavy-ion tracking cut: ions slower than this are neither transported nor counted in a LET spectrum. Their residual range is microscopic (Fe-56 at 10 MeV/u ranges ~0.03 g/cm²) but their LET is enormous, so without the cut they dominate the top of the LET spectrum with tracks that go nowhere. 10 MeV/u is the CREME96 convention."
                style={{ width: 72 }}
              />
            </label>
          </div>
          <button
            className="wide-btn"
            title="inspect the per-species flux against MeV/u or total MeV, transform it into a silicon LET spectrum, and drag the tracking cut to see what it removes"
            disabled={selected.length === 0}
            onClick={() => setExpanded(true)}
          >
            ⤢ inspect spectra ({selected.length} species)
          </button>
          {expanded && (
            <HeavyIonViewer
              env={env}
              enabled={enabled}
              setEnabled={setEnabled}
              minEnergy={minEnergy}
              setMinEnergy={setMinEnergy}
              onClose={() => setExpanded(false)}
            />
          )}
          <div className="rayhint">
            Transport is stopping power plus Tripathi/Kox attenuation — <b>fragments are not
            produced</b>, so heavy-ion flux at depth is a lower bound and light ions built up
            from fragmenting heavies are missing. LET is unrestricted (δ-rays counted at the
            track), so it is an upper bound for thin sensitive volumes. Ions below{" "}
            <b>{minEnergy} MeV/u</b> are dropped from transport and from the LET spectrum.
          </div>
        </>
      )}
    </div>
  );
}
