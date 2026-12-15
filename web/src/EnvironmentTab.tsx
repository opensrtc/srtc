import { useRef, useState } from "react";
import type { SpectrumPoint } from "./api";
import { SpectrumViewer } from "./SpectrumViewer";
import { RawSpectrum } from "./spectra";
import { CollapsibleSection } from "./CollapsibleSection";
import { HeavyIonPanel, type HeavyIonSelection, type HeavyIonSettings } from "./HeavyIonPanel";
import { AddToMission } from "./mission/AddToMission";
import { NumField } from "./NumField";
import { parseDamageCsv } from "./niel";
import { SpectrumImportDialog } from "./SpectrumImportDialog";
import type {
  NormalizedSpectrumSource,
  Species,
  SpectrumSourceEntry,
  SpectrumSourceMeta,
  SpectrumTimeUnit,
} from "./spectrumUnits";
import { ENERGY_UNITS, fluxTimeScale, TIME_UNITS, type EnergyUnit } from "./spectrumUnits";
import { DELIMITER_LABELS, parseSpectrumFile } from "./spectrumImport";
export type { Species } from "./spectrumUnits";

interface Props {
  sources: Record<Species, SpectrumSourceEntry[]>;
  normalizedSources: Record<Species, NormalizedSpectrumSource[]>;
  onAddSource: (species: Species) => void;
  onRemoveSource: (species: Species, id: number) => void;
  onSourceMetaChange: (species: Species, id: number, patch: Partial<SpectrumSourceMeta>) => void;
  onLoadSourceFile: (
    species: Species,
    id: number,
    rawPoints: SpectrumPoint[],
    patch?: Partial<SpectrumSourceMeta>,
  ) => void;
  nielOn: boolean;
  setNielOn: (v: boolean) => void;
  nielProton: SpectrumPoint[];
  setNielProton: (p: SpectrumPoint[]) => void;
  nielElectron: SpectrumPoint[];
  setNielElectron: (p: SpectrumPoint[]) => void;
  /// Heavy-ion (GCR) environment selection, lifted to App so the Raytrace tab
  /// transports exactly the species shown here.
  onHeavyIonChange: (sel: HeavyIonSelection | null) => void;
  /// The mission-owned half of the heavy-ion panel (file, species filter,
  /// tracking cut) — held by App so it survives this tab unmounting.
  heavyIonSettings: HeavyIonSettings;
  onHeavyIonSettingsChange: (patch: Partial<HeavyIonSettings>) => void;
  /// Applied mission profile, and the action that writes the live environment
  /// into it — spectra are added here, so this is where the association has to
  /// be visible.
  activeMission: string | null;
  onAddToMission: () => Promise<void>;
}

// Parse a two-column (energy, value) spectrum file, auto-detecting the
// delimiter. The interactive path goes through `SpectrumImportDialog` (which
// lets the user override the delimiter and declare flux/fluence); this stays
// for non-interactive callers that just want the points.
export function parseSpectrumCsv(text: string): SpectrumPoint[] {
  return parseSpectrumFile(text, "auto").points;
}


// One uploaded spectrum source's editor: file loader + quantity/form/time-unit
// controls (each source keeps its own unit convention, so a plasma spectrum
// from different software converts correctly alongside a trapped-radiation one).
function SourceRow({
  species,
  index,
  meta,
  onRemove,
  onMetaChange,
  onLoadFile,
}: {
  species: Species;
  index: number;
  meta: SpectrumSourceMeta;
  onRemove: () => void;
  onMetaChange: (patch: Partial<SpectrumSourceMeta>) => void;
  onLoadFile: (rawPoints: SpectrumPoint[], patch?: Partial<SpectrumSourceMeta>) => void;
}) {
  const ref = useRef<HTMLInputElement>(null);
  // The file's raw text, held while the import dialog is open — nothing reaches
  // the source's state until the user confirms the delimiter and the
  // flux/fluence + differential/integral convention there.
  const [pending, setPending] = useState<{ name: string; text: string } | null>(null);
  const onFile = async (e: React.ChangeEvent<HTMLInputElement>) => {
    const file = e.target.files?.[0];
    e.target.value = ""; // allow re-selecting the same file
    if (!file) return;
    setPending({ name: file.name, text: await file.text() });
  };
  const scale = fluxTimeScale(meta.timeUnit, meta.timeMultiplier);
  const loaded = meta.rawPoints.length > 0;
  return (
    <div className="envspectrum">
      <div className="envrow">
        <span className="envlabel">
          {species} #{index + 1}
        </span>
        <button onClick={() => ref.current?.click()}>Load CSV</button>
        {loaded && (
          <span
            className="k"
            title={`${meta.sourceFileName ?? "uploaded spectrum"} — ${
              meta.rawPoints.length
            } points, ${DELIMITER_LABELS[meta.delimiter ?? "auto"]}`}
            style={{ overflow: "hidden", textOverflow: "ellipsis", whiteSpace: "nowrap" }}
          >
            {meta.sourceFileName ?? `${meta.rawPoints.length} pts`}
          </span>
        )}
        <button className="rm" title="remove this source" onClick={onRemove}>
          ✕
        </button>
        <input
          ref={ref}
          type="file"
          accept=".csv,.txt,.dat"
          style={{ display: "none" }}
          onChange={onFile}
        />
      </div>
      <div className="envrow" style={{ gap: 6 }}>
        <label className="num">
          <span>quantity</span>
          <select
            value={meta.quantity}
            onChange={(e) =>
              onMetaChange({ quantity: e.target.value as SpectrumSourceMeta["quantity"] })
            }
          >
            <option value="fluence">Fluence (already time-integrated)</option>
            <option value="flux">Flux (rate)</option>
          </select>
        </label>
        <label className="num">
          <span>form</span>
          <select
            value={meta.form}
            onChange={(e) => onMetaChange({ form: e.target.value as SpectrumSourceMeta["form"] })}
          >
            <option value="differential">Differential (/cm²/MeV)</option>
            <option value="integral">Integral (/cm²)</option>
          </select>
        </label>
        <label className="num">
          <span>energy</span>
          <select
            value={meta.energyUnit ?? "MeV"}
            title="unit of the file's energy column, and of the per-energy of a differential value; converted to MeV"
            onChange={(e) => onMetaChange({ energyUnit: e.target.value as EnergyUnit })}
          >
            {ENERGY_UNITS.map((u) => (
              <option key={u} value={u}>
                {u}
              </option>
            ))}
          </select>
        </label>
      </div>
      {meta.quantity === "flux" && (
        <div className="envrow" style={{ gap: 6, alignItems: "center" }}>
          <label className="num">
            <span>per</span>
            <NumField
              value={meta.timeMultiplier}
              min={1e-12}
              onCommit={(v) => onMetaChange({ timeMultiplier: v })}
              title="the flux value is a count per (multiplier × unit)"
              style={{ width: 64 }}
            />
          </label>
          <label className="num">
            <span>&nbsp;</span>
            <select
              value={meta.timeUnit}
              onChange={(e) => onMetaChange({ timeUnit: e.target.value as SpectrumTimeUnit })}
            >
              {TIME_UNITS.map((u) => (
                <option key={u} value={u}>
                  {u}
                </option>
              ))}
            </select>
          </label>
          <span className="k" title="scale factor applied to reach SRTC's per-day convention">
            × {scale.toExponential(3)} → /day
          </span>
        </div>
      )}
      {pending && (
        <SpectrumImportDialog
          species={species}
          fileName={pending.name}
          text={pending.text}
          initial={meta}
          onCancel={() => setPending(null)}
          onConfirm={(points, patch) => {
            onLoadFile(points, patch);
            setPending(null);
          }}
        />
      )}
    </div>
  );
}

// All spectrum sources for one species — as many as the user wants (e.g. a
// trapped-radiation source plus a plasma source from different software).
function SpeciesSources({
  species,
  sources,
  onAddSource,
  onRemoveSource,
  onSourceMetaChange,
  onLoadSourceFile,
}: {
  species: Species;
  sources: SpectrumSourceEntry[];
  onAddSource: (species: Species) => void;
  onRemoveSource: (species: Species, id: number) => void;
  onSourceMetaChange: (species: Species, id: number, patch: Partial<SpectrumSourceMeta>) => void;
  onLoadSourceFile: (
    species: Species,
    id: number,
    rawPoints: SpectrumPoint[],
    patch?: Partial<SpectrumSourceMeta>,
  ) => void;
}) {
  return (
    <div className="envspecies">
      {sources.map((s, i) => (
        <SourceRow
          key={s.id}
          species={species}
          index={i}
          meta={s.meta}
          onRemove={() => onRemoveSource(species, s.id)}
          onMetaChange={(patch) => onSourceMetaChange(species, s.id, patch)}
          onLoadFile={(pts, patch) => onLoadSourceFile(species, s.id, pts, patch)}
        />
      ))}
      {sources.length === 0 && <div className="rayhint">no {species} spectrum loaded yet</div>}
      <div className="row">
        <button className="chip" onClick={() => onAddSource(species)}>
          + add {species} source
        </button>
      </div>
    </div>
  );
}

// One-species displacement-damage (NIEL) CSV uploader — a detector-material
// response function, independent of how many spectrum sources feed a species.
function DamageUpload({
  label,
  points,
  onSet,
}: {
  label: string;
  points: SpectrumPoint[];
  onSet: (p: SpectrumPoint[]) => void;
}) {
  const ref = useRef<HTMLInputElement>(null);
  return (
    <div className="envrow">
      <span className="envlabel">{label}</span>
      <button onClick={() => ref.current?.click()}>Load CSV</button>
      {points.length > 0 && <span className="k">{points.length} pts</span>}
      {points.length > 0 && (
        <button className="rm" onClick={() => onSet([])}>
          ✕
        </button>
      )}
      <input
        ref={ref}
        type="file"
        accept=".csv,.txt"
        style={{ display: "none" }}
        onChange={async (e) => {
          const f = e.target.files?.[0];
          if (f) onSet(parseDamageCsv(await f.text()));
          if (ref.current) ref.current.value = "";
        }}
      />
    </div>
  );
}

// The 1D dose-depth curve generator that used to live here now sits on the
// Transport tab (`TransportTab.tsx`) — Environment describes the external
// environment, Transport pushes it through slabs. It still reads this tab's
// `normalizedSources` via App state.
//
// Removed with it: genDepthLadder, fmtDepth, parseDepthsText, sanitizeForPath
// and MaterialOptionGroups, all of which were only used by that generator.

// Fixed-order categorical palette (validated for CVD + normal-vision contrast
// on a dark surface — see the dataviz skill's reference palette), one distinct
// color per SOURCE rather than per species: once several proton/electron
// sources are loaded (e.g. trapped + plasma), same-species sources would
// otherwise be indistinguishable in the plot. Keyed by each source's stable
// `id` (never reused as sources are added/removed), so a given source keeps
// its color for its lifetime rather than repainting when siblings change.
const SERIES_PALETTE = [
  "#3987e5", // blue
  "#d95926", // orange
  "#199e70", // aqua
  "#c98500", // yellow
  "#d55181", // magenta
  "#008300", // green
  "#9085e9", // violet
  "#e66767", // red
];
function seriesColorForId(id: number): string {
  return SERIES_PALETTE[id % SERIES_PALETTE.length];
}

// The label used wherever a source is referenced (plot legends) — the
// uploaded file's name when known, else the species + ordinal.
function sourceLabel(species: Species, index: number, meta: SpectrumSourceMeta): string {
  return meta.sourceFileName ? `${species} (${meta.sourceFileName})` : `${species} #${index + 1}`;
}

export function EnvironmentTab({
  sources,
  normalizedSources,
  onAddSource,
  onRemoveSource,
  onSourceMetaChange,
  onLoadSourceFile,
  nielOn,
  setNielOn,
  nielProton,
  setNielProton,
  nielElectron,
  setNielElectron,
  onHeavyIonChange,
  heavyIonSettings,
  onHeavyIonSettingsChange,
  activeMission,
  onAddToMission,
}: Props) {
  const [viewer, setViewer] = useState(false);
  // Forces a full remount of the viewer (rather than an in-place uPlot update)
  // whenever the loaded spectra actually change — a source added/removed/
  // reloaded, or its endpoints moving, all change this. Belt-and-braces
  // against any plot-library-internal staleness on prop updates alone.
  const plotKey = (["proton", "electron"] as Species[])
    .flatMap((sp) =>
      normalizedSources[sp].map(
        (s) => `${sp}:${s.id}:${s.points.length}:${s.meta.sourceFileName ?? ""}`,
      ),
    )
    .join("|");

  const allSeries = (["proton", "electron"] as Species[]).flatMap((sp) =>
    normalizedSources[sp]
      .map((s, i) => ({
        label:
          sourceLabel(sp, i, s.meta) + (s.meta.quantity === "flux" ? " [flux, /day]" : " [fluence]"),
        color: seriesColorForId(s.id),
        points: s.points,
      }))
      .filter((s) => s.points.length > 1),
  );
  // The plot has one axis. Its time base is "/day" only when every plotted
  // source is a flux; a fluence source is a total and must not be drawn under
  // a per-day label. A mix has no single unit, so each curve names its own.
  const plotted = (["proton", "electron"] as Species[]).flatMap((sp) =>
    normalizedSources[sp].filter((s) => s.points.length > 1),
  );
  const envAllFlux = plotted.length > 0 && plotted.every((s) => s.meta.quantity === "flux");
  const envMixed = !envAllFlux && plotted.some((s) => s.meta.quantity === "flux");
  const envPerTime = envAllFlux ? "/day" : envMixed ? " (see each curve)" : "";
  const viewerSeries: RawSpectrum[] = allSeries.map((s) => ({
    label: s.label,
    color: s.color,
    energy: s.points.map((p) => p.energy_mev),
    value: s.points.map((p) => p.value),
  }));

  return (
    <CollapsibleSection title="Source environment" className="tabpanel">
      <p className="rayhint">
        Load any number of proton and electron spectra (energy, value CSV) — e.g. a
        trapped-radiation source plus a plasma source from different software — each in
        whatever convention it comes in (flux or fluence, differential or integral) and
        specify that below. A flux source is converted to a per-day differential flux; a
        fluence source is used as loaded, as a differential fluence. The dose-depth curve generator sums all of them; Adjoint MC samples each
        independently and combines the doses.
      </p>
      <SpeciesSources
        species="proton"
        sources={sources.proton}
        onAddSource={onAddSource}
        onRemoveSource={onRemoveSource}
        onSourceMetaChange={onSourceMetaChange}
        onLoadSourceFile={onLoadSourceFile}
      />
      <SpeciesSources
        species="electron"
        sources={sources.electron}
        onAddSource={onAddSource}
        onRemoveSource={onRemoveSource}
        onSourceMetaChange={onSourceMetaChange}
        onLoadSourceFile={onLoadSourceFile}
      />
      <div className="detsection">
        <label className="checkrow">
          <input type="checkbox" checked={nielOn} onChange={(e) => setNielOn(e.target.checked)} />
          <span>displacement damage (NIEL) curves</span>
        </label>
        {nielOn && (
          <>
            <div className="rayhint" style={{ marginTop: -2 }}>
              Upload a displacement-damage function per species (CSV: <b>energy [MeV], damage
              [MeV·g⁻¹ per particle]</b>) — a detector-material response, independent of how
              many spectrum sources feed each species above. Folded with the transported
              spectrum in Adjoint MC to give a displacement-damage dose in the results (also
              computable there directly from a detector's response material).
            </div>
            <DamageUpload label="proton" points={nielProton} onSet={setNielProton} />
            <DamageUpload label="electron" points={nielElectron} onSet={setNielElectron} />
          </>
        )}
      </div>
      <HeavyIonPanel
        onChange={onHeavyIonChange}
        settings={heavyIonSettings}
        onSettingsChange={onHeavyIonSettingsChange}
      />
      <AddToMission
        active={activeMission}
        onAdd={onAddToMission}
        what="these spectra and the heavy-ion environment"
      />
      {/* Plotting lives in the expanded viewer, not inline. A 232px-wide log–log
          plot of several overlapping spectra is unreadable, and keeping a live
          plot mounted under a side panel meant rebuilding it on every render of
          a tab whose job is form entry. */}
      <button
        className="wide-btn"
        title="expand into a large viewer with a legend, a differential ⇄ integral toggle and a per-source table"
        disabled={allSeries.length === 0}
        onClick={() => setViewer(true)}
      >
        ⤢ inspect proton / electron spectra
        {allSeries.length > 0 ? ` (${allSeries.length})` : ""}
      </button>
      {viewer && (
        <SpectrumViewer
          key={plotKey}
          title={`Source environment spectra${envMixed ? " — flux sources per day, fluence sources as loaded" : ""}`}
          series={viewerSeries}
          perTime={envPerTime}
          quantityWord={envMixed ? "flux or fluence" : undefined}
          onClose={() => setViewer(false)}
        />
      )}
    </CollapsibleSection>
  );
}
