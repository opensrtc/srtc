import { useCallback, useEffect, useRef, useState } from "react";
import {
  deleteMissionProfile,
  getCurve,
  getMissionProfile,
  listMissionProfiles,
  renameMissionProfile,
  type MissionProfileSummary,
} from "../api";
import { CollapsibleSection } from "../CollapsibleSection";
import type { SpectrumTimeUnit } from "../spectrumUnits";
import { curveNameFor, type DoseDepthSettings } from "../TransportTab";
import { DurationField } from "./DurationField";
import { parseMission, type MissionProfile, type MissionResults } from "./missionTypes";

/** What the mission would contain if saved right now — the live state, named. */
export interface MissionContents {
  /** Display labels, one per loaded spectrum source. */
  protonSources: string[];
  electronSources: string[];
  heavyIon: { file: string; species: number } | null;
  niel: { on: boolean; proton: boolean; electron: boolean };
  charging: { on: boolean; eminMev: number };
  /** The mission's dose-depth curves on this server; `added` ones by hand. */
  curves: { name: string; added: boolean }[];
}

interface Props {
  /** Name of the profile currently applied, for the badge. */
  active: string | null;
  status: { ok: boolean; message: string } | null;
  setStatus: (s: { ok: boolean; message: string } | null) => void;
  /** Save the live environment + analyses as this mission and make it the applied
   *  one. Async: it reads the heavy-ion environment file back off the server so the
   *  profile carries it. */
  save: (name: string, description?: string, results?: MissionResults) => Promise<void>;
  apply: (m: MissionProfile, label: string) => Promise<void>;
  download: (name: string, description?: string, results?: MissionResults) => Promise<void>;
  upload: (file: File) => void;
  /** Mission duration, edited here because it describes the mission rather than
   *  any one analysis. */
  duration: { value: number; unit: SpectrumTimeUnit };
  onDurationChange: (patch: { value?: number; unit?: SpectrumTimeUnit }) => void;
  /** Read to find the curve an "include results" export should embed. */
  doseDepth: DoseDepthSettings;
  /** Everything currently loaded that a save would capture. */
  contents: MissionContents;
  onRemoveCurve: (curve: string) => void;
}

/**
 * What a save would capture, itemised.
 *
 * A mission is a snapshot of whatever is loaded — there is no separate "add to
 * the mission" collection to fall out of sync with the tabs. That is the right
 * model, but it is invisible without this: before it, the panel offered a Save
 * button and no way to see what the button was about to save.
 */
function MissionContentsBlock({
  contents,
  curve,
  onRemoveCurve,
}: {
  contents: MissionContents;
  /** The file the current dose-depth setup writes. */
  curve: string;
  onRemoveCurve: (curve: string) => void;
}) {
  const { protonSources, electronSources, heavyIon, niel, charging } = contents;
  const nSources = protonSources.length + electronSources.length;
  const row = (label: string, value: React.ReactNode, empty = false) => (
    <div className="mission-content-row">
      <span className="k">{label}</span>
      <span className={empty ? "k" : undefined}>{value}</span>
    </div>
  );
  return (
    <div className="detsection">
      <div className="k" style={{ marginBottom: 4 }}>
        in this mission — everything currently loaded
      </div>
      {nSources === 0 && !heavyIon && (
        <div className="rayhint">
          nothing loaded yet. Add spectra on the <b>Environment</b> tab and set the curve up
          on <b>1D Transport</b>; they become part of this mission automatically.
        </div>
      )}
      {row(
        "proton",
        protonSources.length > 0 ? protonSources.join(", ") : "none loaded",
        protonSources.length === 0,
      )}
      {row(
        "electron",
        electronSources.length > 0 ? electronSources.join(", ") : "none loaded",
        electronSources.length === 0,
      )}
      {row(
        "heavy ions",
        heavyIon ? `${heavyIon.file} · ${heavyIon.species} species` : "none selected",
        !heavyIon,
      )}
      {row(
        "damage (NIEL)",
        niel.on
          ? [niel.proton && "proton", niel.electron && "electron"].filter(Boolean).join(" + ") ||
            "on, no curves loaded"
          : "off",
        !niel.on,
      )}
      {row(
        "dose-depth curves",
        contents.curves.length > 0
          ? contents.curves.map((c) => (
              <div key={c.name}>
                {c.name}
                {c.added && (
                  <button
                    className="rm"
                    title="take this curve out of the mission (the file is kept)"
                    onClick={() => onRemoveCurve(c.name)}
                  >
                    ✕
                  </button>
                )}
              </div>
            ))
          : `${curve} (not made yet)`,
        contents.curves.length === 0,
      )}
      {row(
        "charging",
        charging.on ? `on, electrons above ${charging.eminMev} MeV` : "off",
        !charging.on,
      )}
    </div>
  );
}

function fmtWhen(iso: string): string {
  const d = new Date(iso);
  return Number.isNaN(d.getTime()) ? iso : d.toLocaleString();
}

/**
 * Saved mission profiles: a named environment (proton, electron and heavy-ion
 * spectra, NIEL curves) plus the analyses derived from it (dose-depth curve
 * configuration, internal charging, mission duration).
 *
 * Orthogonal to the project, which holds the spacecraft — geometry, detectors,
 * materials. One spacecraft, many missions.
 */
export function MissionPanel({
  active,
  status,
  setStatus,
  save,
  apply,
  download,
  upload,
  duration,
  onDurationChange,
  doseDepth,
  contents,
  onRemoveCurve,
}: Props) {
  const [profiles, setProfiles] = useState<MissionProfileSummary[]>([]);
  const [name, setName] = useState("");
  const [description, setDescription] = useState("");
  const [withResults, setWithResults] = useState(false);
  const [busy, setBusy] = useState(false);
  const fileRef = useRef<HTMLInputElement>(null);

  const refresh = useCallback(async () => {
    try {
      setProfiles(await listMissionProfiles());
    } catch (e) {
      setStatus({ ok: false, message: e instanceof Error ? e.message : String(e) });
    }
  }, [setStatus]);

  useEffect(() => {
    void refresh();
  }, [refresh]);

  // Pre-fill the name box with the applied profile, so "Save" over an existing
  // mission is the obvious action and re-typing the name is not.
  useEffect(() => {
    if (active) setName(active);
  }, [active]);

  /**
   * The curve the current dose-depth settings produced, if it has been
   * generated. Embedded for reference only — never written into the recipient's
   * curves directory, where it would be indistinguishable in the Raytrace
   * dropdown from a curve generated against their own geometry.
   */
  const collectResults = useCallback(async (): Promise<MissionResults | undefined> => {
    if (!withResults) return undefined;
    const curve = curveNameFor(doseDepth);
    try {
      const data = await getCurve(curve);
      return { doseDepth: { name: curve, x_label: data.x_label, series: data.series } };
    } catch {
      setStatus({
        ok: false,
        message:
          `no generated curve "${curve}" to embed — the mission was saved without results. ` +
          `Generate it on the 1D Transport tab first.`,
      });
      return undefined;
    }
  }, [withResults, doseDepth, setStatus]);

  const onSave = async () => {
    const trimmed = name.trim();
    if (!trimmed) return;
    // The server upserts on (user, name) rather than rejecting a duplicate, so
    // the confirmation has to happen here or a save silently destroys another
    // mission.
    if (
      profiles.some((p) => p.name === trimmed) &&
      !window.confirm(`Overwrite the saved mission "${trimmed}"?`)
    ) {
      return;
    }
    setBusy(true);
    try {
      const results = await collectResults();
      await save(trimmed, description.trim() || undefined, results);
      await refresh();
      setStatus({
        ok: true,
        message: `Saved "${trimmed}"${results ? " with its dose-depth curve" : ""}`,
      });
    } catch (e) {
      setStatus({ ok: false, message: e instanceof Error ? e.message : String(e) });
    } finally {
      setBusy(false);
    }
  };

  const onLoad = async (p: MissionProfileSummary) => {
    setBusy(true);
    try {
      const rec = await getMissionProfile(p.id);
      // Server-stored payloads get the same scrutiny as an imported file: the
      // column is opaque JSON, and an older build may have written it.
      await apply(parseMission(rec.data), p.name);
      setDescription(p.description ?? "");
    } catch (e) {
      setStatus({ ok: false, message: e instanceof Error ? e.message : String(e) });
    } finally {
      setBusy(false);
    }
  };

  const onRename = async (p: MissionProfileSummary) => {
    const next = window.prompt("New name for this mission profile", p.name);
    if (!next || next.trim() === p.name) return;
    setBusy(true);
    try {
      await renameMissionProfile(p.id, next.trim());
      await refresh();
      setStatus({ ok: true, message: `Renamed to "${next.trim()}"` });
    } catch (e) {
      setStatus({ ok: false, message: e instanceof Error ? e.message : String(e) });
    } finally {
      setBusy(false);
    }
  };

  const onDelete = async (p: MissionProfileSummary) => {
    if (!window.confirm(`Delete the mission profile "${p.name}"? This cannot be undone.`)) return;
    setBusy(true);
    try {
      await deleteMissionProfile(p.id);
      await refresh();
      setStatus({ ok: true, message: `Deleted "${p.name}"` });
    } catch (e) {
      setStatus({ ok: false, message: e instanceof Error ? e.message : String(e) });
    } finally {
      setBusy(false);
    }
  };

  const onDownload = async () => {
    const trimmed = name.trim() || "mission";
    setBusy(true);
    try {
      await download(trimmed, description.trim() || undefined, await collectResults());
    } finally {
      setBusy(false);
    }
  };

  const onFile = (e: React.ChangeEvent<HTMLInputElement>) => {
    const file = e.target.files?.[0];
    e.target.value = ""; // allow re-selecting the same file
    if (file) upload(file);
  };

  return (
    <CollapsibleSection title="Mission profile" className="tabpanel">
      <div className="rayhint">
        A mission profile is the <b>environment</b> — proton and electron spectra, the
        heavy-ion (GCR) environment, NIEL curves — plus the analyses derived from it: the
        dose-depth curve setup, internal charging, and the mission duration. Loading one
        fills in all of it. Geometry, detectors and materials are <b>not</b> included; they
        live in the project, so one spacecraft can be run against several missions.
      </div>

      {active && (
        <div className="save-ok">
          applied: <b>{active}</b>
        </div>
      )}

      <div className="row" style={{ alignItems: "flex-end", gap: 6, flexWrap: "wrap" }}>
        <span className="k">mission duration</span>
        <DurationField
          value={duration.value}
          unit={duration.unit}
          onChange={onDurationChange}
          showDays
        />
      </div>
      <div className="rayhint" style={{ marginTop: -2 }}>
        Every result of flux sources is shown over this span: mission dose, mission fluence
        spectra and displacement damage are the per-day result times it, with the average
        rate beside each. A fluence source is already a total and is <b>not</b> multiplied;
        for one, this is the charging averaging window. No rerun is needed after changing it.
      </div>

      <MissionContentsBlock
        contents={contents}
        curve={curveNameFor(doseDepth)}
        onRemoveCurve={onRemoveCurve}
      />

      <div className="row" style={{ gap: 6 }}>
        <label className="num" style={{ flex: 1, minWidth: 0 }}>
          <span>name</span>
          <input
            value={name}
            onChange={(e) => setName(e.target.value)}
            placeholder="e.g. leo_600km_5yr"
          />
        </label>
      </div>
      <div className="row" style={{ gap: 6 }}>
        <label className="num" style={{ flex: 1, minWidth: 0 }}>
          <span>description (optional)</span>
          <input
            value={description}
            onChange={(e) => setDescription(e.target.value)}
            placeholder="e.g. AP9/AE9 mean + BON2020 solar min"
          />
        </label>
      </div>
      <div className="row" style={{ alignItems: "center", gap: 6 }}>
        <label className="checkrow" style={{ margin: 0 }}>
          <input
            type="checkbox"
            checked={withResults}
            onChange={(e) => setWithResults(e.target.checked)}
          />
          <span title={`embeds the plotted series of ${curveNameFor(doseDepth)}`}>
            include the generated dose-depth curve
          </span>
        </label>
      </div>
      <div className="row" style={{ gap: 6 }}>
        <button disabled={busy || !name.trim()} onClick={onSave}>
          Save to server
        </button>
        <button disabled={busy} onClick={onDownload}>
          Export file
        </button>
        <button disabled={busy} onClick={() => fileRef.current?.click()}>
          Import file…
        </button>
        <input
          ref={fileRef}
          type="file"
          accept=".json"
          style={{ display: "none" }}
          onChange={onFile}
        />
      </div>

      {status && <div className={status.ok ? "save-ok" : "save-err"}>{status.message}</div>}

      <div className="detsection">
        <div className="k" style={{ marginBottom: 4 }}>
          saved missions ({profiles.length})
        </div>
        {profiles.length === 0 && (
          <div className="rayhint">
            none saved yet — set up the Environment and 1D Transport tabs, then save here.
          </div>
        )}
        {profiles.map((p) => (
          <div key={p.id} className="mission-row">
            <div className="mission-row-main">
              <span className="mission-row-name" title={p.description ?? undefined}>
                {p.name}
              </span>
              {p.description && <span className="k">{p.description}</span>}
              <span className="k">updated {fmtWhen(p.updated_at)}</span>
            </div>
            <div className="mission-row-actions">
              <button className="chip" disabled={busy} onClick={() => void onLoad(p)}>
                Load
              </button>
              <button className="chip" disabled={busy} onClick={() => void onRename(p)}>
                Rename
              </button>
              <button className="chip" disabled={busy} onClick={() => void onDelete(p)}>
                Delete
              </button>
            </div>
          </div>
        ))}
      </div>
    </CollapsibleSection>
  );
}
