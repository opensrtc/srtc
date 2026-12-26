import { useEffect, useMemo, useState } from "react";
import type {
  CurveData,
  CurveHeavyIons,
  CurveSpectrumData,
  CurveSpectrumFile,
} from "./api";
import {
  getCurve,
  getCurveHeavyIons,
  getCurveSpectrum,
  listCurveSpectra,
  listCurvesWithSources,
} from "./api";
import { colorForZ, LET_KEV_UM_PER_MEV_CM2_MG, LET_UNIT, letToMevCm2Mg } from "./heavyIonSpectra";
import { SpectrumPlot } from "./SpectrumPlot";
import { MissionNote } from "./SpectrumViewer";
import { curveIsRate, missionScaleForRate, type SpectrumTimeUnit } from "./spectrumUnits";

const PARTICLE_COLOR: Record<string, string> = {
  proton: "#ff6b6b",
  neutron: "#ffd166",
  electron: "#4ea1ff",
  photon: "#b085f5",
};
/** Displacement-damage columns of a curve file. */
const DAMAGE_PREFIX = "niel_";
// Distinct from every particle color above so the total always stands out
// from the per-particle contribution lines it sums.
const TOTAL_COLOR = "#f2f2f2";

// `label` is "dose (rad/day)" for the total column or "<particle> (rad/day)"
// for a per-particle contribution column (`dose_depth_curve` in src/main.rs).
function seriesColor(label: string, isTotal: boolean): string {
  if (isTotal) return TOTAL_COLOR;
  return PARTICLE_COLOR[label.split(" ")[0].toLowerCase()] ?? "#9aa7b4";
}

interface Props {
  curveName: string;
  /// Mission duration. A curve built from flux sources is a per-day rate on
  /// disk; it is shown as the total over the mission unless the user asks for
  /// the daily rate.
  duration: { value: number; unit: SpectrumTimeUnit };
  /** Shown under the title: what can be done with this curve. */
  action?: React.ReactNode;
  onClose: () => void;
}

// Large modal for inspecting a just-generated (or previously generated)
// dose-depth curve — plot + table of dose vs depth, plus (when the curve was
// built with "also spectrum vs depth") a picker over the per-depth
// proton/neutron or electron/photon spectra tallied alongside it.
export function CurveViewer({ curveName, duration, action, onClose }: Props) {
  const [curve, setCurve] = useState<CurveData | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [madeFrom, setMadeFrom] = useState("");
  const [table, setTable] = useState(false);
  const [files, setFiles] = useState<CurveSpectrumFile[]>([]);
  const [selected, setSelected] = useState<string>("");
  const [spectrum, setSpectrum] = useState<CurveSpectrumData | null>(null);
  const [attempt, setAttempt] = useState(0);
  const [elapsedS, setElapsedS] = useState(0);
  // Heavy-ion products of a curve generated with a GCR environment: the
  // per-(depth, species) summary and the silicon LET spectrum vs depth. Both
  // empty for a proton/electron-only curve, which is how this panel decides
  // not to render at all.
  const [ions, setIons] = useState<CurveHeavyIons | null>(null);
  const [letDepth, setLetDepth] = useState<number | null>(null);
  const [letIntegral, setLetIntegral] = useState(true);
  // Energy axis for the spectrum-vs-depth plot. Per-nucleon by default: heavy
  // ions arrive in the same section as the trapped species (as `ion_<name>`,
  // see the SPECTRA writer in src/main.rs) but tabulated in TOTAL MeV, which
  // puts Fe-56 a factor of 56 to the right of a proton of the same velocity.
  // On a per-nucleon axis they land on the same span and can be read against
  // each other.
  const [perNucleon, setPerNucleon] = useState(true);
  // The file holds per-day figures when its sources were fluxes. `k` is what
  // they are multiplied by to be shown: the mission duration in days, or 1 when
  // the curve is already a total or the user has picked the daily rate.
  const [perDay, setPerDay] = useState(false);
  const mission = useMemo(
    () => missionScaleForRate(curve ? curveIsRate(curve) : false, duration),
    [curve, duration],
  );
  const k = mission.applied && !perDay ? mission.factor : 1;
  // Time part of a unit after `k`. The heavy-ion section is per day on disk
  // whatever the light sources are; the rest is per day only for a rate curve.
  const ionPerTime = k === 1 ? "/day" : mission.perTime;
  const perTime = k === 1 ? (curve && curveIsRate(curve) ? "/day" : "") : mission.perTime;
  // A column label as shown: "dose (rad/day)" becomes "dose (rad over 7 years)".
  const shownLabel = (label: string) => (k === 1 ? label : label.replace("/day", mission.perTime));
  const isRate = k === 1 && !!curve && curveIsRate(curve);
  const ionIsRate = k === 1;

  // Ticking counter while the curve fetch is outstanding — proves the popup
  // is alive rather than frozen; the fetch itself is bounded (getCurve times
  // out after 20s) so "stuck loading forever" always resolves into an error.
  useEffect(() => {
    if (curve || error) return;
    const start = Date.now();
    setElapsedS(0);
    const id = setInterval(() => setElapsedS(Math.floor((Date.now() - start) / 1000)), 1000);
    return () => clearInterval(id);
  }, [curve, error, curveName, attempt]);

  useEffect(() => {
    setCurve(null);
    setError(null);
    setFiles([]);
    setSelected("");
    setSpectrum(null);
    getCurve(curveName)
      .then(setCurve)
      .catch((e) => setError(e instanceof Error ? e.message : String(e)));
    setMadeFrom("");
    listCurvesWithSources()
      .then((c) => setMadeFrom(c.sources[curveName]?.made_from || "not recorded"))
      .catch(() => {});
    listCurveSpectra(curveName)
      .then(setFiles)
      .catch(() => setFiles([]));
    setIons(null);
    setLetDepth(null);
    getCurveHeavyIons(curveName)
      .then((h) => setIons(h.species.length > 0 || h.let_spectra.length > 0 ? h : null))
      .catch(() => setIons(null));
  }, [curveName, attempt]);

  useEffect(() => {
    if (files.length > 0 && !selected) setSelected(files[0].file);
  }, [files, selected]);

  useEffect(() => {
    if (!selected) {
      setSpectrum(null);
      return;
    }
    getCurveSpectrum(curveName, selected)
      .then(setSpectrum)
      .catch(() => setSpectrum(null));
  }, [curveName, selected]);

  // series[0] is always the total; any further series are per-particle-type
  // contributions (only present when the curve combined >1 particle type).
  // The niel_* columns are displacement damage in MeV/g, a different quantity:
  // they get their own plot below.
  const doseSeries = useMemo(
    () =>
      (curve?.series ?? [])
        .map((s, i) => ({
          label: shownLabel(s.label),
          color: seriesColor(s.label, i === 0),
          width: i === 0 ? 3 : 2,
          points: s.points
            .filter(([, y]) => y > 0)
            .map(([x, y]) => [x, y * k] as [number, number]),
          isNiel: s.label.startsWith(DAMAGE_PREFIX),
        }))
        .filter((s) => !s.isNiel),
    [curve, k],
  );

  // Displacement damage. A particle that does none (all zeros) is left off.
  const damageSeries = useMemo(
    () =>
      (curve?.series ?? [])
        .filter((s) => s.label.startsWith(DAMAGE_PREFIX))
        .map((s) => {
          const particle = s.label.slice(DAMAGE_PREFIX.length).split(" ")[0];
          return {
            label: particle,
            color: seriesColor(particle, particle === "total"),
            width: particle === "total" ? 3 : 2,
            points: s.points
              .filter(([, y]) => y > 0)
              .map(([x, y]) => [x, y * k] as [number, number]),
          };
        })
        .filter((s) => s.points.length > 0),
    [curve, k],
  );
  const damageHasNeutrons = (curve?.series ?? []).some((s) =>
    s.label.startsWith(`${DAMAGE_PREFIX}neutron`),
  );

  const selectedInfo = files.find((f) => f.file === selected);

  // Mass number of the selected particle. The curve's own `# HI` section carries
  // (species, z, a) per row, so the ion's A is read from the data rather than
  // parsed out of the `ion_Fe56` label — which would have to special-case every
  // name that is not element+A (alpha, deuteron, triton, helion).
  const ionRow = useMemo(() => {
    const name = selectedInfo?.particle ?? "";
    if (!name.startsWith("ion_")) return null;
    const bare = name.slice(4);
    return (ions?.species ?? []).find((r) => r.species === bare) ?? null;
  }, [selectedInfo, ions]);
  const massNumber = ionRow?.a ?? 1;
  // Ions take the same Z-group palette the Environment tab's heavy-ion panel
  // uses, so a species keeps one color wherever it is drawn.
  const spectrumColor = ionRow
    ? colorForZ(ionRow.z)
    : (PARTICLE_COLOR[selectedInfo?.particle ?? ""] ?? "#9aa7b4");

  // Geometric-mean bin energy vs fluence — same convention as the Raytrace
  // tab's detector-spectrum plot.
  //
  // Per-nucleon is a change of variable, not a relabelled tick: with x = E/A the
  // density has to be multiplied by A for ∫ dN/dx dx to be unchanged. Skipping
  // that would draw Fe-56 a factor of 56 low, which is precisely the comparison
  // this axis exists to support.
  const spectrumPoints = useMemo<[number, number][]>(() => {
    if (!spectrum) return [];
    const a = perNucleon ? Math.max(1, massNumber) : 1;
    return spectrum.bin_low_MeV
      .map(
        (lo, i) =>
          [
            Math.sqrt(lo * spectrum.bin_high_MeV[i]) / a,
            spectrum.fluence[i] * a * k,
          ] as [number, number],
      )
      .filter(([e, v]) => e > 0 && v > 0);
  }, [spectrum, perNucleon, massNumber, k]);

  // Depths present in the LET section, and the one being shown (deepest-first
  // is not useful here — the shallowest is the reference, so default to the
  // first, which is the unshielded environment when the ladder starts at 0).
  const letDepths = useMemo(
    () => (ions?.let_spectra ?? []).map((l) => l.depth_g_cm2),
    [ions],
  );
  useEffect(() => {
    if (letDepth === null && letDepths.length > 0) setLetDepth(letDepths[0]);
  }, [letDepths, letDepth]);

  // LET spectrum at the selected depth. `integral` plots the flux ABOVE each
  // LET (the SEE convention — an event rate is an integral above a threshold);
  // `differential` plots the per-bin flux.
  //
  // The curve's `# LET` section is written in keV/µm; LET is DISPLAYED in
  // MeV·cm²/mg (mass stopping power — what device σ(LET) curves are published
  // against). The differential density picks up the same factor in the opposite
  // direction, so the area under the curve — the flux — is unchanged.
  const letPoints = useMemo<[number, number][]>(() => {
    const slice = (ions?.let_spectra ?? []).find((l) => l.depth_g_cm2 === letDepth);
    if (!slice) return [];
    return slice.bins
      .map(([lo, hi, flux, above]) => {
        const x = letToMevCm2Mg(Math.sqrt(lo * hi));
        const y = letIntegral
          ? above
          : (flux / Math.max(hi - lo, 1e-30)) * LET_KEV_UM_PER_MEV_CM2_MG;
        return [x, y * k] as [number, number];
      })
      .filter(([x, y]) => x > 0 && y > 0);
  }, [ions, letDepth, letIntegral, k]);

  // Per-species rows at the selected depth (or the first depth in the section),
  // heaviest contributor first — which ion actually carries the dose.
  const ionRows = useMemo(() => {
    const rows = (ions?.species ?? []).filter((r) => r.depth_g_cm2 === letDepth);
    return [...rows].sort((a, b) => b.dose_rad_day - a.dose_rad_day);
  }, [ions, letDepth]);

  return (
    <div className="overlay spectrum-backdrop" onClick={onClose}>
      <div className="spectrum-viewer" onClick={(e) => e.stopPropagation()}>
        <div className="popup-head">
          <span className="popup-title">Curve · {curveName}</span>
          {madeFrom && <span className="k">made from: {madeFrom}</span>}
          <div className="winbtns">
            {mission.applied && (
              <>
                <button
                  className={!perDay ? "chip active" : "chip"}
                  title={mission.title}
                  onClick={() => setPerDay(false)}
                >
                  mission total ({mission.span})
                </button>
                <button
                  className={perDay ? "chip active" : "chip"}
                  title="the per-day rate, as the curve file holds it"
                  onClick={() => setPerDay(true)}
                >
                  average rate (/day)
                </button>
              </>
            )}
            {curve && (
              <button className={table ? "chip active" : "chip"} onClick={() => setTable((t) => !t)}>
                {table ? "plot" : "table"}
              </button>
            )}
            <button className="rm" title="close" onClick={onClose}>
              ✕
            </button>
          </div>
        </div>

        {action}
        {mission.applied && <MissionNote mission={mission} what="mission dose and fluence" rate="per-day rate" />}

        {error && (
          <div className="save-err">
            {error}
            <button className="chip" style={{ marginLeft: 8 }} onClick={() => setAttempt((a) => a + 1)}>
              retry
            </button>
          </div>
        )}
        {!curve && !error && <div className="rayhint">Loading curve… ({elapsedS}s)</div>}

        {curve &&
          (!table ? (
            <SpectrumPlot
              width={780}
              height={files.length > 0 ? 340 : 460}
              xLabel={curve.x_label}
              yLabel={
                (k !== 1 ? "mission " : isRate ? "average " : "") +
                shownLabel(curve.series[0]?.label ?? "dose").replace(/^dose/, isRate ? "dose rate" : "dose") +
                // A fluence curve can still carry a heavy-ion column, which is
                // per day and outside the total.
                (!curveIsRate(curve) && curve.series.some((x) => /\/day/.test(x.label))
                  ? " — heavy ions separately, in rad/day"
                  : "")
              }
              logX={false}
              series={doseSeries}
            />
          ) : (
            <div className="spectrum-table-wrap">
              <div className="spectrum-table-scroll">
                <table className="spectrum-table">
                  <thead>
                    <tr>
                      <th>{curve.x_label}</th>
                      {curve.series.map((s) => (
                        <th key={s.label}>{shownLabel(s.label)}</th>
                      ))}
                    </tr>
                  </thead>
                  <tbody>
                    {(curve.series[0]?.points ?? []).map((row, i) => (
                      <tr key={i}>
                        <td>{row[0].toExponential(4)}</td>
                        {curve.series.map((s) => (
                          <td key={s.label}>{((s.points[i]?.[1] ?? 0) * k).toExponential(4)}</td>
                        ))}
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            </div>
          ))}

        {curve && !table && damageSeries.length > 0 && (
          <>
            <div className="popup-section">displacement damage vs depth</div>
            <SpectrumPlot
              width={780}
              height={300}
              xLabel={curve.x_label}
              yLabel={`${k !== 1 ? "mission " : isRate ? "average " : ""}damage [MeV/g${perTime}]`}
              logX={false}
              series={damageSeries}
            />
            <div className="rayhint">
              {damageHasNeutrons
                ? "Protons, electrons and the neutrons protons make in the shield."
                : "Protons and electrons only: this server's physics library has no neutron data, and behind more than about 20 g/cm² neutrons do most of the damage."}{" "}
              Heavy ions are not included.
            </div>
          </>
        )}

        {files.length > 0 && (
          <>
            <div className="popup-section">spectrum vs depth</div>
            <div className="row" style={{ alignItems: "center", gap: 6, flexWrap: "wrap" }}>
              <select value={selected} onChange={(e) => setSelected(e.target.value)}>
                {files.map((f) => (
                  <option key={f.file} value={f.file}>
                    {f.particle} @ {f.depth_g_cm2.toFixed(4)} g/cm²
                  </option>
                ))}
              </select>
              <label className="num">
                <span>x axis</span>
                <select
                  value={perNucleon ? "per_nuc" : "total"}
                  title="heavy ions are tabulated in total MeV per ion; per-nucleon puts them on the same span as the trapped proton and electron spectra"
                  onChange={(e) => setPerNucleon(e.target.value === "per_nuc")}
                >
                  <option value="per_nuc">Energy [MeV/u]</option>
                  <option value="total">Energy [MeV] total</option>
                </select>
              </label>
              {massNumber > 1 && <span className="k">A = {massNumber}</span>}
            </div>
            {perNucleon && (
              <div className="rayhint">
                Per-nucleon rescales both axes (x = E/A, dN/d(E/A) = A·dN/dE), so the
                integral flux is unchanged. Identical to total MeV for proton, neutron,
                electron and photon, which is what makes the ion curves directly
                comparable with them.
              </div>
            )}
            <SpectrumPlot
              width={780}
              height={280}
              xLabel={perNucleon ? "Energy [MeV/u]" : "Energy [MeV] (total per particle)"}
              yLabel={`${k !== 1 ? "mission fluence" : (ionRow ? ionIsRate : isRate) ? "average flux" : "fluence"} dN/dE [/cm²/${perNucleon ? "(MeV/u)" : "MeV"}${ionRow ? ionPerTime : perTime}]`}
              series={[
                {
                  label: selectedInfo
                    ? `${selectedInfo.particle} @ ${selectedInfo.depth_g_cm2.toFixed(4)} g/cm²`
                    : "spectrum",
                  color: spectrumColor,
                  points: spectrumPoints,
                },
              ]}
            />
          </>
        )}

        {ions && (
          <>
            <div className="popup-section">heavy ions (GCR) vs depth</div>
            {ions.source && <div className="rayhint">{ions.source}</div>}
            <div className="row" style={{ alignItems: "center", gap: 6, flexWrap: "wrap" }}>
              <label className="num">
                <span>depth</span>
                <select
                  value={letDepth ?? ""}
                  onChange={(e) => setLetDepth(Number(e.target.value))}
                >
                  {letDepths.map((d) => (
                    <option key={d} value={d}>
                      {d.toFixed(4)} g/cm²
                    </option>
                  ))}
                </select>
              </label>
              <label className="num">
                <span>LET spectrum</span>
                <select
                  value={letIntegral ? "integral" : "differential"}
                  title="integral flux above each LET is the SEE convention (an event rate is a rate above a threshold)"
                  onChange={(e) => setLetIntegral(e.target.value === "integral")}
                >
                  <option value="integral">Integral above</option>
                  <option value="differential">Differential</option>
                </select>
              </label>
            </div>
            <SpectrumPlot
              width={780}
              height={280}
              xLabel={`LET in Si [${LET_UNIT}]`}
              yLabel={
                letIntegral
                  ? `${ionIsRate ? "average flux" : "mission fluence"} above LET [/cm²${ionPerTime}]`
                  : `dN/dLET [/cm²/(${LET_UNIT})${ionPerTime}]`
              }
              series={[
                {
                  label: `LET @ ${(letDepth ?? 0).toFixed(4)} g/cm²`,
                  color: "#d95926",
                  points: letPoints,
                },
              ]}
            />
            {ionRows.length > 0 && (
              <div className="spectrum-table-wrap">
                <div className="spectrum-table-scroll">
                  <table className="spectrum-table">
                    <thead>
                      <tr>
                        <th>species</th>
                        <th>Z</th>
                        <th>
                          {ionIsRate ? "average flux" : "mission fluence"} [/cm²{ionPerTime}]
                        </th>
                        <th>
                          {ionIsRate ? "dose rate" : "mission dose"} [rad{ionPerTime}]
                        </th>
                        <th>mean LET [{LET_UNIT}]</th>
                      </tr>
                    </thead>
                    <tbody>
                      {ionRows.map((r) => (
                        <tr key={r.species}>
                          <td>{r.species}</td>
                          <td>{r.z}</td>
                          <td>{(r.integral_flux_per_cm2_day * k).toExponential(3)}</td>
                          <td>{(r.dose_rad_day * k).toExponential(3)}</td>
                          <td>{letToMevCm2Mg(r.mean_let_kev_um).toExponential(3)}</td>
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>
              </div>
            )}
          </>
        )}
      </div>
    </div>
  );
}
