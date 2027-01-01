import { useMemo, useState } from "react";
import type { SceneModel } from "../api";
import type { RenderMode } from "../ShapeContextMenu";
import { materialColor } from "../color";
import { SpectrumPlot } from "../SpectrumPlot";
import { spectrumUnit } from "../detectorTally";
import { differential, fluxBySpecies, GroupStructure, RawSpectrum } from "../spectra";
import { ReportScene } from "./ReportScene";
import type { ReportDetector, ReportRunInfo, ReportSummary } from "./runReport";

const MODES: RenderMode[] = ["solid", "wireframe", "hidden"];

// Per-region solid / wireframe / hidden controls (mirrors the main viewer), so hidden
// regions can be brought back even though they can't be clicked in 3D.
function LayersPanel({
  regions,
  modes,
  setMode,
}: {
  regions: SceneModel["regions"];
  modes: Record<number, RenderMode>;
  setMode: (id: number, m: RenderMode) => void;
}) {
  const rs = regions.filter((r) => !r.is_world);
  if (rs.length === 0) return null;
  return (
    <div className="layerspanel">
      <div className="layershead">regions</div>
      {rs.map((r) => {
        const mode = modes[r.id] ?? "solid";
        const col = materialColor(r.material_id, r.is_void).getHexString();
        return (
          <div className="layerrow" key={r.id}>
            <span className="swatch" style={{ background: `#${col}` }} />
            <span className="lname" title={r.name}>
              {r.is_void ? `${r.name} (void)` : r.material_name}
            </span>
            <span className="modebtns">
              {MODES.map((m) => (
                <button
                  key={m}
                  className={mode === m ? "active" : ""}
                  title={m}
                  onClick={() => setMode(r.id, m)}
                >
                  {m[0].toUpperCase()}
                </button>
              ))}
            </span>
          </div>
        );
      })}
    </div>
  );
}

interface AdjointDetector {
  detector_id: number;
  detector_name: string;
  detector_type: string;
  dose: number | null;
  dose_unc: number | null;
  flux?: number[];
  /// Dose split by the species that DEPOSITS it at the detector (coupled blocks
  /// of the adjoint spectrum) — see ResultsPopup for why this differs from the
  /// source-species split below.
  per_species?: Record<string, number>;
  /// One entry per independently-sampled environment source; rolled up by
  /// `species` to give the by-source-species split.
  per_source?: { label: string; species: string; dose: number; dose_unc?: number }[];
  niel?: { total: number; byParticle: Record<string, number> } | null;
}

/// Roll `per_source` up to a dose-per-source-species map (null when absent).
function bySourceSpecies(d: AdjointDetector): Record<string, number> | null {
  if (!d.per_source || d.per_source.length === 0) return null;
  const out: Record<string, number> = {};
  for (const s of d.per_source) out[s.species] = (out[s.species] ?? 0) + s.dose;
  return out;
}

/// "proton: 4.1e-2  ·  electron: 2.0e-3"
function speciesCell(m: Record<string, number> | null | undefined): string {
  if (!m) return "";
  return Object.entries(m)
    .map(([s, v]) => `${s}: ${Number(v).toExponential(2)}`)
    .join("  ·  ");
}

export interface ReportData {
  title: string;
  generated: string;
  /** Absent when the report was written without its geometry. */
  scene?: SceneModel;
  renderModes: Record<number, RenderMode>;
  /** The run history entry the report was written from. */
  run?: ReportRunInfo;
  /** Why the geometry is missing, when it was asked for and could not be loaded. */
  sceneNote?: string;
  /** Per-detector results, one block per run. When present they replace the
   *  older `adjoint` / `raytrace` tables below, which stay for reports written
   *  before 2026-12-17 (and still carry the shielding summary). */
  summaries?: ReportSummary[];
  adjoint?: { detectors: AdjointDetector[]; groups?: GroupStructure };
  /// How the adjoint figures above are stated. The viewer writes them as it
  /// shows them: a flux-sourced run as the total over the mission (see
  /// `missionScale` in spectrumUnits.ts). Absent in a report written before
  /// this existed, whose figures are per day.
  adjointShown?: {
    doseUnit: string;
    doseLabel: string;
    perTime: string;
    /// What the doses are doses of: mission, environment, time multiplier.
    basis: string[];
  };
  rays?: {
    n: number;
    origin: [number, number, number];
    min_g_cm2: number;
    max_g_cm2: number;
    p10_g_cm2: number;
    mass_g: number;
    total_dose_rad_day?: number;
    /// The same dose as shown in the viewer, with its unit and heading.
    dose_shown?: { value: number; unit: string; label: string };
  };
  raytrace?: {
    particle: string;
    /// Heading and fluence time base of the rows, which are already as shown.
    doseLabel?: string;
    perTime?: string;
    basis?: string[];
    rows: {
      name: string;
      dose: number;
      unit: string;
      meanDepth: number;
      nRays: number;
      spectra?: {
        particle: string;
        bin_low_MeV: number[];
        bin_high_MeV: number[];
        fluence: number[];
      }[];
    }[];
  };
}

const RT_PARTICLE_COLOR: Record<string, string> = {
  proton: "#ff6b6b",
  neutron: "#ffd166",
  electron: "#4ea1ff",
  photon: "#b085f5",
};

// Per-detector interpolated raytrace spectra (charging / SEE), one plot each.
function RaytraceSpectra({ data }: { data: ReportData }) {
  const rt = data.raytrace;
  const withSpectra = rt?.rows.filter((r) => r.spectra && r.spectra.length > 0) ?? [];
  if (withSpectra.length === 0) return null;
  return (
    <section className="card">
      <h2>
        Raytrace spectrum at detector (dN/dE [/cm²/MeV{rt?.perTime ?? ""}], interpolated at slant
        depth)
      </h2>
      <div className="plots">
        {withSpectra.map((r, i) => {
          const plot = (r.spectra ?? [])
            .map((s) => ({
              label: s.particle,
              color: RT_PARTICLE_COLOR[s.particle] ?? "#9aa7b4",
              points: s.bin_low_MeV
                // The rows are per bin (particles/cm² in the bin); dN/dE divides
                // the bin width out.
                .map((lo, k) => {
                  const hi = s.bin_high_MeV[k];
                  return [Math.sqrt(lo * hi), hi > lo ? s.fluence[k] / (hi - lo) : 0] as [number, number];
                })
                .filter(([e, v]) => e > 0 && v > 0),
            }))
            .filter((s) => s.points.length > 1);
          if (plot.length === 0) return null;
          return (
            <div key={i} className="plotcard">
              <div className="plottitle">{r.name}</div>
              <SpectrumPlot
                width={420}
                height={260}
                xLabel="Energy [MeV]"
                yLabel={`dN/dE [/cm²/MeV${rt?.perTime ?? ""}]`}
                series={plot}
              />
            </div>
          );
        })}
      </div>
    </section>
  );
}

function RaysSummary({ data }: { data: ReportData }) {
  const r = data.rays;
  if (!r) return null;
  return (
    <section className="card">
      <h2>Shielding distribution (4π ray cast)</h2>
      <table className="rtable">
        <tbody>
          <tr><td>rays</td><td>{r.n}</td></tr>
          <tr><td>origin [cm]</td><td>{r.origin.map((v) => v.toPrecision(3)).join(", ")}</td></tr>
          <tr><td>min shielding [g/cm²]</td><td>{r.min_g_cm2.toExponential(3)}</td></tr>
          <tr><td>10th percentile [g/cm²]</td><td>{r.p10_g_cm2.toExponential(3)}</td></tr>
          <tr><td>max shielding [g/cm²]</td><td>{r.max_g_cm2.toExponential(3)}</td></tr>
          <tr><td>model mass [g]</td><td>{r.mass_g.toExponential(3)}</td></tr>
          {r.dose_shown ? (
            <tr>
              <td>raytrace {r.dose_shown.label} [{r.dose_shown.unit}]</td>
              <td>{r.dose_shown.value.toExponential(3)}</td>
            </tr>
          ) : (
            r.total_dose_rad_day != null && (
              <tr><td>raytrace dose [rad/day]</td><td>{r.total_dose_rad_day.toExponential(3)}</td></tr>
            )
          )}
        </tbody>
      </table>
    </section>
  );
}

function DoseTables({ data }: { data: ReportData }) {
  const adj = data.adjoint;
  const rt = data.raytrace;
  const hasNiel = !!adj?.detectors.some((d) => d.niel);
  const shown = data.adjointShown;
  const u = shown?.doseUnit ?? "rad/day";
  const perTime = shown ? shown.perTime : "/day";
  return (
    <>
      {adj && adj.detectors.length > 0 && (
        <section className="card">
          <h2>Adjoint {shown?.doseLabel ?? "dose"} per detector</h2>
          {shown && shown.basis.length > 0 && (
            <ul className="basis">
              {shown.basis.map((l, i) => (
                <li key={i}>{l}</li>
              ))}
            </ul>
          )}
          <table className="rtable">
            <thead>
              <tr>
                <th>detector</th>
                <th>type</th>
                <th>
                  {shown?.doseLabel ?? "dose"} [{u}]
                </th>
                <th>± unc [{u}]</th>
                {hasNiel && <th>DDD [MeV/g{perTime}]</th>}
                <th title="Which environment species caused the dose, summed over everything it deposits through (including secondaries).">
                  by source species [{u}]
                </th>
                <th title="Which species deposits the energy at the detector. Differs from the source split wherever a cross-species channel carries the dose — (p,xn) neutrons, n→p recoils, bremsstrahlung.">
                  by depositing species [{u}]
                </th>
              </tr>
            </thead>
            <tbody>
              {adj.detectors.map((d) => (
                <tr key={d.detector_id}>
                  <td>{d.detector_name}</td>
                  <td>{d.detector_type}</td>
                  <td>{d.dose == null ? "n/a" : Number(d.dose).toExponential(3)}</td>
                  <td>{d.dose_unc == null ? "" : Number(d.dose_unc).toExponential(1)}</td>
                  {hasNiel && <td>{d.niel ? Number(d.niel.total).toExponential(3) : ""}</td>}
                  <td>{speciesCell(bySourceSpecies(d))}</td>
                  <td>{speciesCell(d.per_species)}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </section>
      )}
      {rt && rt.rows.length > 0 && (
        <section className="card">
          <h2>
            Raytrace {rt.doseLabel ?? "dose"} ({rt.particle})
          </h2>
          {rt.basis && rt.basis.length > 0 && (
            <ul className="basis">
              {rt.basis.map((l, i) => (
                <li key={i}>{l}</li>
              ))}
            </ul>
          )}
          <table className="rtable">
            <thead>
              <tr>
                <th>detector</th>
                <th>
                  {rt.doseLabel ?? "dose"} [{rt.rows[0]?.unit || "rad/day"}]
                </th>
                <th>mean depth [g/cm²]</th>
                <th>rays</th>
              </tr>
            </thead>
            <tbody>
              {rt.rows.map((r, i) => (
                <tr key={i}>
                  <td>{r.name}</td>
                  <td title={r.unit}>{r.dose.toExponential(3)}</td>
                  <td>{r.meanDepth.toFixed(2)}</td>
                  <td>{r.nRays}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </section>
      )}
    </>
  );
}

function Spectra({ data }: { data: ReportData }) {
  const adj = data.adjoint;
  if (!adj?.groups) return null;
  const groups = adj.groups;
  // One plot per detector that has a transported spectrum.
  const withFlux = adj.detectors.filter((d) => (d.flux ?? []).some((v) => v > 0));
  if (withFlux.length === 0) return null;
  return (
    <section className="card">
      <h2>Transported spectrum at detector (dN/dE)</h2>
      <div className="plots">
        {withFlux.map((d) => {
          const series: RawSpectrum[] = fluxBySpecies(d.flux as number[], groups);
          const plot = series.map((s) => ({ label: s.label, color: s.color, points: differential(s) }));
          return (
            <div key={d.detector_id} className="plotcard">
              <div className="plottitle">{d.detector_name}</div>
              <SpectrumPlot
                width={420}
                height={260}
                xLabel="Energy [MeV]"
                yLabel={spectrumUnit(d, data.adjointShown ? data.adjointShown.perTime : "/day")}
                series={plot}
              />
            </div>
          );
        })}
      </div>
    </section>
  );
}

const fmt = (v: number | null | undefined, digits = 3) =>
  v == null || !Number.isFinite(v) ? "n/a" : Number(v).toExponential(digits);

/// "proton 62% · electron 38%": a split as shares of the total, largest first.
function shares(m: Record<string, number> | undefined, total: number | null): string {
  if (!m) return "";
  const sum = total && total > 0 ? total : Object.values(m).reduce((a, b) => a + b, 0);
  const parts = Object.entries(m)
    .filter(([, v]) => v > 0)
    .sort((a, b) => b[1] - a[1]);
  if (parts.length === 0 || !(sum > 0)) return "";
  return parts
    .map(([k, v]) => {
      const pct = (100 * v) / sum;
      return `${k} ${pct >= 10 ? pct.toFixed(0) : pct >= 0.01 ? pct.toPrecision(2) : "<0.01"}%`;
    })
    .join(" · ");
}

/// Full split values, for a cell's tooltip.
function splitTitle(m: Record<string, number> | undefined, unit: string): string {
  if (!m) return "";
  return Object.entries(m)
    .map(([k, v]) => `${k}: ${v.toExponential(3)} ${unit}`)
    .join("\n");
}

function DetectorTable({ s }: { s: ReportSummary }) {
  const hasSource = s.detectors.some((d) => d.bySource && Object.keys(d.bySource).length > 1);
  const hasDeposit = s.detectors.some((d) => d.byDeposit);
  const hasParticle = s.detectors.some((d) => d.byParticle);
  const hasUnc = s.detectors.some((d) => d.unc != null);
  const hasDdd = s.detectors.some((d) => d.ddd != null);
  return (
    <table className="rtable summarytable">
      <thead>
        <tr>
          <th>detector</th>
          <th>
            {s.doseLabel} [{s.doseUnit}]
          </th>
          {hasUnc && <th title="One standard error of the Monte Carlo estimate, as a share of the dose.">± 1σ</th>}
          {hasSource && <th title="Which environment species caused the dose, secondaries included.">by source</th>}
          {hasDeposit && (
            <th title="Which species deposits the energy at the detector. Differs from the source split wherever a cross-species channel carries the dose: (p,xn) neutrons, bremsstrahlung.">
              by depositing species
            </th>
          )}
          {hasParticle && <th title="The raytrace's dose split by particle at the detector.">by particle</th>}
          {hasDdd && <th>DDD [MeV/g{s.perTime}]</th>}
        </tr>
      </thead>
      <tbody>
        {s.detectors.map((d) => (
          <tr key={d.name}>
            <td>
              <a href={`#det-${encodeURIComponent(s.heading)}-${encodeURIComponent(d.name)}`}>{d.name}</a>
            </td>
            <td className="num">{fmt(d.dose)}</td>
            {hasUnc && (
              <td className="num" title={d.unc != null ? `${d.unc.toExponential(2)} ${s.doseUnit}` : ""}>
                {d.unc != null && d.dose ? `${((100 * d.unc) / Math.abs(d.dose)).toFixed(1)}%` : "—"}
              </td>
            )}
            {hasSource && <td title={splitTitle(d.bySource, s.doseUnit)}>{shares(d.bySource, d.dose)}</td>}
            {hasDeposit && <td title={splitTitle(d.byDeposit, s.doseUnit)}>{shares(d.byDeposit, d.dose)}</td>}
            {hasParticle && <td title={splitTitle(d.byParticle, s.doseUnit)}>{shares(d.byParticle, d.dose)}</td>}
            {hasDdd && <td className="num">{d.ddd == null ? "" : fmt(d.ddd)}</td>}
          </tr>
        ))}
      </tbody>
    </table>
  );
}

function DetectorSpectrum({ s, d }: { s: ReportSummary; d: ReportDetector }) {
  return (
    <div className="plotcard" id={`det-${encodeURIComponent(s.heading)}-${encodeURIComponent(d.name)}`}>
      <div className="plottitle">
        {d.name}
        <span className="plotdose">
          {fmt(d.dose)} {s.doseUnit}
        </span>
      </div>
      {d.spectrum && d.spectrum.length > 0 ? (
        <SpectrumPlot width={420} height={240} xLabel="Energy [MeV]" yLabel={d.spectrumUnit ?? s.spectrumUnit} series={d.spectrum} />
      ) : (
        <div className="nospectrum">{d.spectrumNote ?? "No spectrum."}</div>
      )}
    </div>
  );
}

function SummaryBlock({ s }: { s: ReportSummary }) {
  return (
    <section className="card">
      <h2>{s.heading}</h2>
      {s.basis.length > 0 && (
        <ul className="basis">
          {s.basis.map((l, i) => (
            <li key={i}>{l}</li>
          ))}
        </ul>
      )}
      {s.warnings.map((w, i) => (
        <div className="rwarn" key={`w${i}`}>
          ⚠ {w}
        </div>
      ))}
      {s.notes.map((n, i) => (
        <div className="rnote" key={`n${i}`}>
          {n}
        </div>
      ))}
      {s.detectors.length === 0 ? (
        <p className="rhint">No detector results.</p>
      ) : (
        <>
          <DetectorTable s={s} />
          <h3>Transported spectrum at each detector</h3>
          <div className="plots">
            {s.detectors.map((d) => (
              <DetectorSpectrum key={d.name} s={s} d={d} />
            ))}
          </div>
        </>
      )}
    </section>
  );
}

function RunInfo({ data }: { data: ReportData }) {
  const r = data.run;
  if (!r) return null;
  return (
    <section className="card">
      <h2>Run</h2>
      <table className="rtable">
        <tbody>
          <tr>
            <td>type</td>
            <td>{r.kind}</td>
          </tr>
          <tr>
            <td>started</td>
            <td>{new Date(r.started).toLocaleString()}</td>
          </tr>
          <tr>
            <td>jobs</td>
            <td title={r.ids.join("\n")}>
              {r.ids.length === 1 ? r.ids[0] : `${r.ids.length} (${r.ids[0]} … ${r.ids[r.ids.length - 1]})`}
            </td>
          </tr>
        </tbody>
      </table>
      {r.sources.length > 0 && (
        <>
          <h3>Sources</h3>
          <pre className="sources">{r.sources.join("\n")}</pre>
        </>
      )}
    </section>
  );
}

// Floating details card for the clicked region or detector.
function InfoCard({
  data,
  scene,
  selRegion,
  selDetector,
  onClose,
}: {
  data: ReportData;
  scene: SceneModel;
  selRegion: number | null;
  selDetector: number | null;
  onClose: () => void;
}) {
  // material id → label, so a detector can show what medium it sits in.
  const matName = useMemo(() => {
    const m = new Map<number, string>();
    for (const r of scene.regions) if (!m.has(r.material_id)) m.set(r.material_id, r.material_name);
    return m;
  }, [scene]);

  if (selRegion != null) {
    const r = scene.regions.find((x) => x.id === selRegion);
    if (!r) return null;
    return (
      <div className="infocard">
        <div className="infohead">
          <b>{r.name}</b>
          <button onClick={onClose}>✕</button>
        </div>
        <div className="inforow"><span>material</span><span>{r.is_void ? "void" : r.material_name}</span></div>
        {!r.is_void && <div className="inforow"><span>density</span><span>{r.density_g_cm3.toPrecision(4)} g/cm³</span></div>}
        {r.is_world && <div className="inforow"><span>role</span><span>world boundary</span></div>}
      </div>
    );
  }

  if (selDetector != null) {
    const d = scene.detectors.find((x) => x.kind === "point" && x.id === selDetector) as
      | Extract<SceneModel["detectors"][number], { kind: "point" }>
      | undefined;
    if (!d) return null;
    // Per-detector summaries match by name: a history run's detector ids are
    // deck positions, not the scene's.
    const summed = (data.summaries ?? []).flatMap((s) =>
      s.detectors.filter((x) => x.name === d.name).map((x) => ({ s, x })),
    );
    const adj = summed.length > 0 ? undefined : data.adjoint?.detectors.find((x) => x.detector_id === d.id);
    const rt = summed.length > 0 ? undefined : data.raytrace?.rows.find((x) => x.name === d.name);
    return (
      <div className="infocard">
        <div className="infohead">
          <b>★ {d.name}</b>
          <button onClick={onClose}>✕</button>
        </div>
        <div className="inforow"><span>material</span><span>{matName.get(d.material_id) ?? `m${d.material_id}`}</span></div>
        <div className="inforow">
          <span>position</span>
          <span>{d.position.map((v) => v.toPrecision(3)).join(", ")} cm</span>
        </div>
        {summed.map(({ s, x }) => (
          <div key={s.heading}>
            <div className="inforow strong">
              <span>
                {s.heading}: {s.doseLabel} [{s.doseUnit}]
              </span>
              <span>
                {fmt(x.dose)}
                {x.unc != null ? ` ± ${x.unc.toExponential(1)}` : ""}
              </span>
            </div>
            {Object.entries(x.bySource ?? x.byParticle ?? {}).map(([k, v]) => (
              <div className="inforow sub" key={`${s.heading}-${k}`}>
                <span>{k}</span>
                <span>{v.toExponential(2)}</span>
              </div>
            ))}
          </div>
        ))}
        {adj && (
          <>
            <div className="inforow strong">
              <span>adjoint {data.adjointShown?.doseLabel ?? "dose"} [{data.adjointShown?.doseUnit ?? "rad/day"}]</span>
              <span>
                {adj.dose == null ? "n/a" : Number(adj.dose).toExponential(3)}
                {adj.dose_unc != null ? ` ± ${Number(adj.dose_unc).toExponential(1)}` : ""}
              </span>
            </div>
            {(() => {
              const src = bySourceSpecies(adj);
              return src ? (
                <>
                  <div className="inforow sub head">
                    <span>by source species</span>
                    <span />
                  </div>
                  {Object.entries(src).map(([s, v]) => (
                    <div className="inforow sub" key={`src-${s}`}>
                      <span>{s}</span>
                      <span>{Number(v).toExponential(2)}</span>
                    </div>
                  ))}
                </>
              ) : null;
            })()}
            {adj.per_species && (
              <>
                <div className="inforow sub head">
                  <span>by depositing species</span>
                  <span />
                </div>
                {Object.entries(adj.per_species).map(([s, v]) => (
                  <div className="inforow sub" key={`dep-${s}`}>
                    <span>{s}</span>
                    <span>{Number(v).toExponential(2)}</span>
                  </div>
                ))}
              </>
            )}
            {adj.niel && (
              <>
                <div className="inforow strong">
                  <span>NIEL [MeV/g{data.adjointShown ? data.adjointShown.perTime : "/day"}]</span>
                  <span>{Number(adj.niel.total).toExponential(3)}</span>
                </div>
                {Object.entries(adj.niel.byParticle).map(([s, v]) => (
                  <div className="inforow sub" key={`niel-${s}`}>
                    <span>{s}</span>
                    <span>{Number(v).toExponential(2)}</span>
                  </div>
                ))}
              </>
            )}
          </>
        )}
        {rt && (
          <div className="inforow strong">
            <span>raytrace dose</span>
            <span>
              {rt.dose.toExponential(3)} {rt.unit}
            </span>
          </div>
        )}
        {!adj && !rt && summed.length === 0 && <div className="inforow"><span>dose</span><span>no run results</span></div>}
      </div>
    );
  }
  return null;
}

function Geometry({ data, scene }: { data: ReportData; scene: SceneModel }) {
  const [selRegion, setSelRegion] = useState<number | null>(null);
  const [selDetector, setSelDetector] = useState<number | null>(null);
  const [renderModes, setRenderModes] = useState<Record<number, RenderMode>>(data.renderModes ?? {});
  const setMode = (id: number, m: RenderMode) => setRenderModes((prev) => ({ ...prev, [id]: m }));
  return (
    <section className="card">
      <h2>Geometry</h2>
      <div className="scenebox">
        <ReportScene
          scene={scene}
          renderModes={renderModes}
          selectedRegion={selRegion}
          selectedDetector={selDetector}
          onSelectRegion={setSelRegion}
          onSelectDetector={setSelDetector}
        />
        <InfoCard
          data={data}
          scene={scene}
          selRegion={selRegion}
          selDetector={selDetector}
          onClose={() => {
            setSelRegion(null);
            setSelDetector(null);
          }}
        />
        <LayersPanel regions={scene.regions} modes={renderModes} setMode={setMode} />
      </div>
      <p className="rhint">
        Drag to orbit · scroll to zoom. Click a region or detector for details; clicking a
        detector shows its dose. Toggle each region solid / wireframe / hidden at right.
      </p>
    </section>
  );
}

export function ReportApp({ data }: { data: ReportData }) {
  const summaries = data.summaries ?? [];
  return (
    <div className="report">
      <header className="rhead">
        <h1>{data.title}</h1>
        <span className="rgen">generated {new Date(data.generated).toLocaleString()}</span>
      </header>

      {summaries.map((s, i) => (
        <SummaryBlock key={i} s={s} />
      ))}

      {data.scene ? (
        <Geometry data={data} scene={data.scene} />
      ) : (
        data.sceneNote && (
          <section className="card">
            <h2>Geometry</h2>
            <p className="rhint">{data.sceneNote}</p>
          </section>
        )
      )}

      <RunInfo data={data} />
      <RaysSummary data={data} />
      {summaries.length === 0 && (
        <>
          <DoseTables data={data} />
          <Spectra data={data} />
          <RaytraceSpectra data={data} />
        </>
      )}
    </div>
  );
}
