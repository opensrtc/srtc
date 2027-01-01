import { useCallback, useMemo, useState } from "react";
import type { DetectorDoseRow, DetectorSpectrumRow } from "./api";
import { getJobSpectrum } from "./api";
import { countsCrossings, fluxTotalLabel, isAdjointWeight } from "./detectorTally";
import { DetectorSpectrumPanel, SpectrumProgress } from "./DetectorSpectrumPanel";
import { OutputExport } from "./OutputExport";
import { fluxBySpecies } from "./spectra";
import type { RunBasis } from "./runBasis";
import { RunBasisBlock } from "./RunBasisBlock";
import { UNRECORDED_DOSE_UNIT, UNRECORDED_NOTE } from "./unrecorded";

interface Detector {
  detector_id: number;
  detector_name: string;
  detector_type: string;
  dose: number | null;
  dose_unc: number | null;
  /// Group-summed track-length flux [1/cm^2/source] and its combined SEM — the
  /// F4 half of a volumetric tally, reported next to the F6 dose. For a surface
  /// detector, the number of particles crossing it instead. Absent for run
  /// kinds that produce no flux tally (Geant4, adjoint point-detector dose).
  flux_total?: number | null;
  flux_total_unc?: number | null;
  units?: { flux?: string } | null;
  /// Whether this detector's spectrum can be fetched on demand (via `jobId` +
  /// `GET /api/jobs/:id/spectrum`, or `pointSpectrumFetcher`) — the spectrum
  /// itself is never embedded in `result` (see DetectorSpectrumPanel).
  spectrum_available?: boolean;
  /// Dose split by the species that DEPOSITS it at the detector (the coupled
  /// blocks of the adjoint spectrum). Not the same as the environment species
  /// that caused it — cross-species channels ((p,xn), n→p recoil, capture γ,
  /// bremsstrahlung) move dose between the two splits. Absent for engines that
  /// return a scalar dose per run (Geant4).
  per_species?: Record<string, number>;
  /// Per-source dose breakdown (Adjoint MC point-detector mode samples each
  /// loaded spectrum source independently, then sums into `dose`) — a finer
  /// split than the by-source-species roll-up when a species has more than one
  /// source, and the only split available for the Geant4 engine.
  per_source?: { label: string; species: string; dose: number; dose_unc?: number }[];
  niel?: { total: number; unc?: number; byParticle: Record<string, number> } | null;
  /// Incident electron current density [pA/cm²] — the deep-dielectric charging
  /// driver, folded by `srtc` (src/charging.rs) from the transported electron
  /// spectrum. Present only when the charging toggle was on for the run.
  charging?: {
    current_pa_cm2: number;
    electron_fluence_per_cm2: number;
    averaging_days: number;
    emin_mev: number;
    groups_used: number;
    note: string;
  } | null;
}

interface Props {
  result: any;
  /// Missing for the surface→volume adjoint mode, which doesn't take a
  /// loaded environment spectrum — that mode's dose is always a plain rate.
  /** What the doses are doses of: mission, environment, time multiplier. */
  basis?: RunBasis;
  /// A forward 3D result: tallies are per source particle (dose in
  /// MeV/g/source), so no environment, time base or mission applies to them.
  perSource?: boolean;
  /// A run read back from history that did not record its sources: its figures
  /// are shown as the engine wrote them, with a unit that says both readings.
  unrecorded?: boolean;
  /// The job backing `result`, used to fetch spectra on demand via
  /// `GET /api/jobs/:id/spectrum`. Ignored when `pointSpectrumFetcher` is given.
  jobId?: string;
  /// Point-detector mode's spectrum isn't a cheap re-read of an already-computed
  /// result — it's an extra transport pass the caller runs on demand (see
  /// AdjointTab's runPoint). When given, this overrides the `jobId`-based fetch.
  pointSpectrumFetcher?: (
    detectorId: number,
    onProgress?: (p: SpectrumProgress) => void,
  ) => Promise<{ flux: number[] }>;
  onClose: () => void;
}

type View = "normal" | "min" | "max";

// Results panel: per-detector dose + the transported spectrum, broken down by particle
// species (electron / photon / proton) and computed from the run — no user input.
export function ResultsPopup({
  result,
  basis: basisProp,
  perSource,
  unrecorded,
  jobId,
  pointSpectrumFetcher,
  onClose,
}: Props) {
  const [view, setView] = useState<View>("normal");
  const basis = perSource ? undefined : basisProp;
  const detectors: Detector[] = result?.detectors ?? [];
  const groups = result?.groups ?? undefined;
  const big = view === "max";

  // How to fetch one detector's spectrum, on demand — the point-detector mode's
  // fetcher (an extra transport pass) if given, else a plain re-read of this
  // job's already-computed tally.json. Undefined when neither applies (e.g. no
  // job backs this result), in which case no spectrum panels are offered.
  const fetchSpectrum = useMemo(
    () => pointSpectrumFetcher ?? (jobId ? (id: number) => getJobSpectrum(jobId, id) : undefined),
    [pointSpectrumFetcher, jobId],
  );
  const spectrumDetectors = useMemo(
    () => detectors.filter((d) => d.spectrum_available && !isAdjointWeight(d)),
    [detectors],
  );

  // Dose rolled up by SOURCE (environment) species: one adjoint pass per
  // (detector × source), so summing `per_source` by species is exact. This is the
  // split that answers "how much of this detector's dose comes from environment
  // protons" — including the share those protons deposit through secondaries.
  const perSourceSpecies = useCallback((d: Detector): Record<string, number> | null => {
    if (!d.per_source || d.per_source.length === 0) return null;
    const out: Record<string, number> = {};
    for (const s of d.per_source) out[s.species] = (out[s.species] ?? 0) + s.dose;
    return out;
  }, []);

  // The engine's dose is per day for flux sources. What is shown is that times
  // the mission duration (see `missionScale`); `k` is the factor, 1 when the
  // result is already a total or no basis came with it.
  const k = basis?.scale.factor ?? 1;
  const perTime = basis ? basis.scale.perTime : perSource ? "/source" : unrecorded ? "" : "/day";
  const fluxLabel = (d: Detector) =>
    fluxTotalLabel(d, basis?.scale.spectrumWord ?? "flux", basis || countsCrossings(d) ? perTime : "/source");
  const doseUnit = useMemo(
    () =>
      basis
        ? { unit: basis.scale.doseUnit, title: basis.scale.title, label: basis.scale.doseLabel }
        : perSource
          ? { unit: "MeV/g/source", title: "dose per source particle", label: "dose" }
          : unrecorded
            ? { unit: UNRECORDED_DOSE_UNIT, title: UNRECORDED_NOTE, label: "dose" }
            : { unit: "rad/day", title: "", label: "dose rate" },
    [basis, perSource, unrecorded],
  );

  // Unit of ONE source's share. It is the result's unit except in a mixed run
  // (a fluence total plus one day of each flux), where every share keeps its
  // own basis: a flux source's share there is a day's dose, not a total.
  const mixedRun = !!basis && !basis.isRate && basis.sources.some((x) => x.quantity === "flux");
  const sourceUnit = useCallback(
    (species: string, label?: string): string => {
      if (!mixedRun || !basis) return doseUnit.unit;
      const mine = basis.sources.filter((x) => x.species === species && (label === undefined || x.file === label));
      if (mine.length === 0) return doseUnit.unit;
      if (mine.every((x) => x.quantity === "flux")) return "rad/day";
      if (mine.every((x) => x.quantity === "fluence")) return "rad";
      return "rad (a fluence plus one day of a flux)";
    },
    [mixedRun, basis, doseUnit.unit],
  );

  const exportDose: DetectorDoseRow[] = useMemo(
    () => [
      ...detectors
        .filter((d) => d.dose != null)
        .map((d) => ({ detector: d.detector_name, dose: Number(d.dose) * k, unit: doseUnit.unit })),
      // Both splits (Adjoint MC point-detector mode), kept alongside the detector
      // total. The `particle` column is prefixed so a reader can't mistake the
      // source-species rows for the depositing-species ones — they are different
      // decompositions of the same total and each sums to `dose` on its own.
      ...detectors.flatMap((d) =>
        (d.per_source ?? []).map((s) => ({
          detector: d.detector_name,
          particle: `source ${s.species} (${s.label})`,
          dose: s.dose * k,
          unit: sourceUnit(s.species, s.label),
        })),
      ),
      ...detectors.flatMap((d) =>
        Object.entries(d.per_species ?? {}).map(([sp, val]) => ({
          detector: d.detector_name,
          particle: `deposited ${sp}`,
          dose: val * k,
          unit: doseUnit.unit,
        })),
      ),
    ],
    [detectors, doseUnit, k, sourceUnit],
  );
  // Fetches every detector's spectrum only when the user actually exports — not
  // eagerly, and independent of which spectrum panels happen to be expanded.
  const exportSpectrum = useCallback(async (): Promise<DetectorSpectrumRow[]> => {
    if (!groups || !fetchSpectrum || spectrumDetectors.length === 0) return [];
    const rows: DetectorSpectrumRow[] = [];
    for (const d of spectrumDetectors) {
      const { flux } = await fetchSpectrum(d.detector_id);
      for (const s of fluxBySpecies(flux, groups)) {
        s.energy.forEach((e, i) => {
          const halfWidth = (s.width?.[i] ?? 0) / 2;
          rows.push({
            detector: d.detector_name,
            particle: s.label,
            bin_low_MeV: e - halfWidth,
            bin_high_MeV: e + halfWidth,
            fluence: s.value[i] * k,
            crossings: countsCrossings(d),
          });
        });
      }
    }
    return rows;
  }, [spectrumDetectors, groups, fetchSpectrum, k]);

  return (
    <div className={`overlay resultspopup${big ? " max" : ""}`}>
      <div className="popup-head">
        <span className="popup-title">Results</span>
        <div className="winbtns">
          <button
            className="rm"
            title={view === "min" ? "restore" : "minimize"}
            onClick={() => setView(view === "min" ? "normal" : "min")}
          >
            {view === "min" ? "▢" : "—"}
          </button>
          <button
            className="rm"
            title={big ? "restore" : "maximize"}
            onClick={() => setView(big ? "normal" : "max")}
          >
            {big ? "❐" : "⤢"}
          </button>
          <button className="rm" title="close" onClick={onClose}>
            ✕
          </button>
        </div>
      </div>
      {view !== "min" && (
        <>
          {/* Caveats the run itself raised — e.g. an adjoint electron dose behind a
              shield thick compared with the source's range, where SRTC's adjoint is
              known to under-report. Shown above the numbers, because the whole point
              is that the number below is not to be read on its own. */}
          {(result?.warnings ?? []).map((w: string, i: number) => (
            <div className="dosewarning" key={`warn-${i}`}>
              ⚠ {w}
            </div>
          ))}
          {typeof result?.adjoint_neutrons === "boolean" && (
            <div className="rayhint">Neutrons: {result.adjoint_neutrons ? "included" : "not included"}</div>
          )}
          {basis && <RunBasisBlock basis={basis} />}
          {unrecorded && !basis && !perSource && <div className="dosewarning">⚠ {UNRECORDED_NOTE}</div>}
          {detectors.length === 0 && <div className="rayhint">No detector results.</div>}
          {detectors.map((d) => (
            <div key={d.detector_id}>
              <div className="info-row" title={doseUnit.title}>
                <span className="k">
                  {d.detector_name} ({d.detector_type}) {doseUnit.label} [{doseUnit.unit}]
                </span>
                <span className="v">
                  {d.dose == null ? "n/a" : (Number(d.dose) * k).toExponential(3)}
                  {d.dose_unc != null ? ` ± ${(Number(d.dose_unc) * k).toExponential(1)}` : ""}
                </span>
              </div>
              {/* The rates behind a mission dose: per day, and in the flux's own time base. */}
              {d.dose != null &&
                basis?.figures(Number(d.dose)).map((f) => (
                  <div className="info-row" key={f.label} style={{ paddingLeft: 12 }} title={f.title}>
                    <span className="k">
                      {f.label} [{f.unit}]
                    </span>
                    <span className="v">{f.value.toExponential(3)}</span>
                  </div>
                ))}
              {/* A point detector has no track-length flux: a tally read back from
                  history carries a zero there, which is not a measured zero. */}
              {d.flux_total != null && d.detector_type !== "point" && !isAdjointWeight(d) && (
                <div className="info-row" title={fluxLabel(d).title}>
                  <span className="k">
                    {d.detector_name} ({d.detector_type}) {fluxLabel(d).text}
                  </span>
                  <span className="v">
                    {(Number(d.flux_total) * k).toExponential(3)}
                    {d.flux_total_unc != null
                      ? ` ± ${(Number(d.flux_total_unc) * k).toExponential(1)}`
                      : ""}
                  </span>
                </div>
              )}
              {/* Two DIFFERENT splits of the same total, shown side by side because
                  they answer different questions and routinely disagree: environment
                  protons on a high-Z shield deposit most of their dose as secondary
                  neutrons, so "proton" is large by source and small by deposition. */}
              {(() => {
                const bySrc = perSourceSpecies(d);
                if (!bySrc) return null;
                return (
                  <>
                    <div
                      className="popup-section"
                      title="Which environment species caused the dose — the sum over everything it deposits through, including secondaries."
                    >
                      by source species
                    </div>
                    {Object.entries(bySrc).map(([sp, val]) => {
                      const srcs = (d.per_source ?? []).filter((s) => s.species === sp);
                      return (
                        <div key={`srcsp-${sp}`}>
                          <div className="info-row" style={{ paddingLeft: 12 }} title={doseUnit.title}>
                            <span className="k">{sp}</span>
                            <span className="v">
                              {(Number(val) * k).toExponential(3)} {sourceUnit(sp)}
                            </span>
                          </div>
                          {/* Only when this species carries more than one loaded
                              spectrum — otherwise the label row just repeats the row above. */}
                          {srcs.length > 1 &&
                            srcs.map((s, i) => (
                              <div
                                className="info-row"
                                key={`src-${sp}-${i}`}
                                style={{ paddingLeft: 24 }}
                                title={`${doseUnit.title} — one of ${srcs.length} independently-sampled ${sp} sources summed above`}
                              >
                                <span className="k">{s.label}</span>
                                <span className="v">
                                  {(Number(s.dose) * k).toExponential(3)} {sourceUnit(sp, s.label)}
                                </span>
                              </div>
                            ))}
                        </div>
                      );
                    })}
                  </>
                );
              })()}
              {d.per_species && (
                <>
                  <div
                    className="popup-section"
                    title="Which species actually deposits the energy at the detector. A proton environment behind high-Z shielding deposits largely through secondary neutrons, an electron environment through bremsstrahlung photons."
                  >
                    by depositing species
                  </div>
                  {Object.entries(d.per_species).map(([sp, val]) => (
                    <div className="info-row" key={sp} style={{ paddingLeft: 12 }} title={doseUnit.title}>
                      <span className="k">{sp}</span>
                      <span className="v">
                        {(Number(val) * k).toExponential(3)} {doseUnit.unit}
                      </span>
                    </div>
                  ))}
                </>
              )}
              {d.charging && (
                <div className="info-row" title={d.charging.note}>
                  <span className="k">
                    internal charging (e⁻ &gt; {d.charging.emin_mev} MeV
                    {d.charging.averaging_days !== 1
                      ? `, avg over ${d.charging.averaging_days} d`
                      : ""}
                    )
                  </span>
                  <span className="v">
                    {Number(d.charging.current_pa_cm2).toExponential(3)} pA/cm²
                  </span>
                </div>
              )}
              {d.niel && (
                <>
                  <div className="info-row">
                    <span className="k">displacement damage (NIEL)</span>
                    <span className="v">
                      {(Number(d.niel.total) * k).toExponential(3)}
                      {d.niel.unc != null && d.niel.unc > 0
                        ? ` ± ${(Number(d.niel.unc) * k).toExponential(1)}`
                        : ""}{" "}
                      MeV/g{perTime}
                    </span>
                  </div>
                  {Object.entries(d.niel.byParticle).map(([sp, val]) => (
                    <div className="info-row" key={`niel-${sp}`} style={{ paddingLeft: 12 }}>
                      <span className="k">{sp}</span>
                      <span className="v">
                        {(Number(val) * k).toExponential(3)} MeV/g{perTime}
                      </span>
                    </div>
                  ))}
                </>
              )}
            </div>
          ))}

          {fetchSpectrum && spectrumDetectors.length > 0 ? (
            spectrumDetectors.map((d) => (
              <DetectorSpectrumPanel
                key={d.detector_id}
                detectorId={d.detector_id}
                detectorName={d.detector_name}
                crossings={countsCrossings(d)}
                groups={groups}
                big={big}
                fetchSpectrum={fetchSpectrum}
                scale={k}
                perTime={perTime}
                mission={basis?.scale}
              />
            ))
          ) : (
            <div className="rayhint">No spectrum available for this run.</div>
          )}

          <OutputExport
            dose={exportDose}
            spectrum={exportSpectrum}
            hasSpectrum={!!fetchSpectrum && spectrumDetectors.length > 0}
            defaultFolder="adjoint_run"
            notes={[
              ...(basis?.lines ?? []),
              `spectrum column PerCm2InBin: particles per cm² in each energy bin${perTime} (not per MeV)`,
              ...(spectrumDetectors.some(countsCrossings)
                ? [`spectrum column CountInBin: particles crossing the whole surface in each energy bin${perTime} (not per cm², not per MeV)`]
                : []),
            ]}
          />
        </>
      )}
    </div>
  );
}
