import { useRef, useState } from "react";
import { SpectrumPlot } from "./SpectrumPlot";
import { SpectrumViewer } from "./SpectrumViewer";
import { differential, fluxBySpecies, GroupStructure, RawSpectrum } from "./spectra";
import type { MissionScale } from "./spectrumUnits";

export interface SpectrumProgress {
  pct: number | null;
  label: string;
}

interface Props {
  detectorId: number;
  detectorName: string;
  /// A surface detector: `flux` counts particles crossing, not a fluence.
  crossings?: boolean;
  groups?: GroupStructure;
  big?: boolean;
  fetchSpectrum: (
    detectorId: number,
    onProgress?: (progress: SpectrumProgress) => void,
  ) => Promise<{ flux: number[] }>;
  /// Engine value → shown value: mission days for a flux-sourced run (see
  /// `missionScale`), 1 otherwise.
  scale?: number;
  /// Time part of the fluence unit after `scale`: "/day", "/source" or "".
  perTime?: string;
  /// The mission scale behind `scale`, when it is one: names the span in the
  /// labels and lets the expanded viewer switch to the average flux.
  mission?: MissionScale;
}

// One detector's transported spectrum, fetched only when the user expands this
// panel and dropped again on collapse. With several detectors in a run, pulling
// every spectrum into the browser up front — and for point-detector mode,
// running the extra transport pass for every one of them — wastes memory and
// compute on detectors nobody actually looks at.
export function DetectorSpectrumPanel({
  detectorId,
  detectorName,
  crossings = false,
  groups,
  big,
  fetchSpectrum,
  scale = 1,
  perTime = "",
  mission,
}: Props) {
  const word = crossings ? "particles crossing" : mission?.applied ? "mission fluence" : perTime === "/day" ? "flux" : "fluence";
  const [open, setOpen] = useState(false);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [flux, setFlux] = useState<number[] | null>(null);
  const [progress, setProgress] = useState<SpectrumProgress | null>(null);
  const [viewer, setViewer] = useState(false);
  // Bumped on every collapse/expand so a fetch that resolves after the panel
  // was closed (and possibly reopened) can't clobber newer state.
  const reqId = useRef(0);

  const toggle = () => {
    if (open) {
      setOpen(false);
      setFlux(null);
      setError(null);
      setProgress(null);
      setViewer(false);
      reqId.current++;
      return;
    }
    setOpen(true);
    setLoading(true);
    setError(null);
    const id = ++reqId.current;
    fetchSpectrum(detectorId, (p) => {
      if (reqId.current === id) setProgress(p);
    })
      .then((r) => {
        if (reqId.current !== id) return;
        setFlux(r.flux ?? []);
      })
      .catch((e) => {
        if (reqId.current !== id) return;
        setError(e instanceof Error ? e.message : String(e));
      })
      .finally(() => {
        if (reqId.current === id) setLoading(false);
      });
  };

  const speciesSeries: RawSpectrum[] =
    groups && flux
      ? fluxBySpecies(
          scale === 1 ? flux : flux.map((v) => v * scale),
          groups,
        )
      : [];
  const plotSeries = speciesSeries.map((s) => ({
    label: s.label,
    color: s.color,
    points: differential(s),
  }));

  return (
    <div className="spectrum-tab">
      <div className="collapsible-head" style={{ cursor: "pointer" }} onClick={toggle}>
        <span className="popup-section" style={{ margin: "6px 0 2px" }}>
          {detectorName} spectrum ({word} dN/dE{mission?.applied ? `, ${mission.span}` : ""})
        </span>
        <span className="mini">{open ? "▾" : "▸"}</span>
      </div>
      {open && (
        <>
          {loading && (
            <div className="rayhint">
              loading spectrum…
              {progress?.pct != null ? ` ${progress.pct}%` : ""}
              {progress?.label ? ` — ${progress.label}` : ""}
            </div>
          )}
          {!loading && error && <div className="rayhint">error: {error}</div>}
          {!loading && !error && plotSeries.length > 0 && (
            <>
              <div className="collapsible-head" style={{ justifyContent: "flex-end" }}>
                <button
                  className="mini"
                  title="expand"
                  onClick={(e) => {
                    e.stopPropagation();
                    setViewer(true);
                  }}
                >
                  ⤢
                </button>
              </div>
              <SpectrumPlot
                width={big ? 540 : 300}
                height={big ? 340 : 180}
                xLabel="Energy [MeV]"
                yLabel={`dN/dE [${crossings ? "" : "/cm²"}/MeV${mission?.applied ? "" : perTime}]`}
                series={plotSeries}
              />
            </>
          )}
          {!loading && !error && plotSeries.length === 0 && (
            <div className="rayhint">No spectrum available for this detector.</div>
          )}
        </>
      )}
      {viewer && (
        <SpectrumViewer
          title={`Transported spectrum at ${detectorName}`}
          series={mission?.applied && groups && flux ? fluxBySpecies(flux, groups) : speciesSeries}
          perTime={perTime}
          mission={mission}
          crossings={crossings}
          onClose={() => setViewer(false)}
        />
      )}
    </div>
  );
}
