import type { RaysModel } from "./api";
import { DAMAGE_GRADIENT } from "./colormap";
import { CollapsibleSection } from "./CollapsibleSection";
import { CurveSelect } from "./CurveSelect";
import type { CurveRecord } from "./curveSource";
import { DetectorStepper } from "./DetectorStepper";
import { computeBands } from "./rayBands";
import { bandColor, RaysViewMode } from "./RaysView";
import type { DoseDepthSettings } from "./TransportTab";
import type { MissionScale } from "./spectrumUnits";

interface Props {
  /// The fan shown: the active detector's (see detectorView.ts).
  rays: RaysModel | null;
  /// Whether any fan is loaded, for any detector (Clear / show apply to all).
  loaded: boolean;
  /// Present once rays are traced and the scene has point detectors.
  stepper?: { name: string; index: number; count: number; onStep: (s: 1 | -1) => void } | null;
  /// Why the active detector has no fan, or that it moved since the trace.
  notice?: string | null;
  busy: boolean;
  nRays: number;
  onNRays: (n: number) => void;
  onTrace: () => void;
  onClear: () => void;
  threshold: number;
  onThreshold: (t: number) => void;
  shownCount: number;
  mode: RaysViewMode;
  onMode: (m: RaysViewMode) => void;
  nBands: number;
  onNBands: (n: number) => void;
  enabledBands: boolean[];
  onEnabledBands: (b: boolean[]) => void;
  curves: string[];
  curveSources: Record<string, CurveRecord>;
  curve: string;
  onCurve: (c: string) => void;
  /** The applied mission's dose-depth settings — scopes the curve picker to it. */
  doseDepth: DoseDepthSettings;
  /** Curve dose → the dose shown: × mission days when the curve is a rate. */
  doseScale: MissionScale;
  /// Overlay drawing on/off (rays stay loaded).
  visible: boolean;
  onVisible: (v: boolean) => void;
}

// Controls for ray tracing + the max-traversed-thickness filter.
export function RaysPanel({
  rays,
  loaded,
  stepper,
  notice,
  busy,
  nRays,
  onNRays,
  onTrace,
  onClear,
  threshold,
  onThreshold,
  shownCount,
  mode,
  onMode,
  nBands,
  onNBands,
  enabledBands,
  onEnabledBands,
  curves,
  curveSources,
  curve,
  onCurve,
  doseDepth,
  doseScale,
  visible,
  onVisible,
}: Props) {
  const bands = rays && mode === "bands" ? computeBands(rays, nBands) : [];
  const haveDose = bands.some((b) => Number.isFinite(b.doseShare));
  return (
    <CollapsibleSection title="Rays (dose entry)" className="rayspanel">
      <div className="row">
        <label className="num">
          <span># rays</span>
          <input
            type="number"
            step={100}
            min={16}
            value={nRays}
            onChange={(e) => onNRays(parseInt(e.target.value || "0", 10))}
          />
        </label>
        <button disabled={busy} onClick={onTrace}>
          {busy ? "Tracing…" : "Trace"}
        </button>
        {loaded && (
          <button disabled={busy} onClick={onClear}>
            Clear
          </button>
        )}
        {loaded && (
          <label className="num" title="toggle drawing of the ray overlay (results stay loaded)">
            <input
              type="checkbox"
              checked={visible}
              onChange={(e) => onVisible(e.target.checked)}
            />
            <span>show</span>
          </label>
        )}
      </div>

      <div className="raycurve">
        <CurveSelect
          curves={curves}
          sources={curveSources}
          value={curve}
          onChange={onCurve}
          doseDepth={doseDepth}
          label="curve"
          noneLabel="(none — counts only)"
          title="dose-depth curve for per-ray dose (re-trace to apply)"
        />
      </div>

      {loaded && stepper && (
        <DetectorStepper
          {...stepper}
          title="rays are traced from every point detector; step through them, or select a detector in the scene"
        />
      )}
      {notice && <div className="rayhint">{notice}</div>}

      {rays && (
        <>
          <div className="row raysrow">
            <span className="k">view</span>
            <span className="v">
              <button
                className={mode === "rays" ? "mini active" : "mini"}
                onClick={() => onMode("rays")}
              >
                rays
              </button>{" "}
              <button
                className={mode === "bands" ? "mini active" : "mini"}
                onClick={() => onMode("bands")}
              >
                bands
              </button>
            </span>
          </div>
          <div className="row raysrow">
            <span className="k">ray mass</span>
            <span className="v" title="4π r²-weighted model mass from this cast">
              {rays.mass_g >= 1000
                ? `${(rays.mass_g / 1000).toFixed(3)} kg`
                : `${rays.mass_g.toFixed(1)} g`}{" "}
              <span style={{ color: "var(--muted)" }}>({rays.rays.length} rays)</span>
            </span>
          </div>
          {rays.total_dose_rad_day !== undefined && (
            <div className="row raysrow">
              <span className="k">raytrace {doseScale.doseLabel}</span>
              <span
                className="v"
                title={`4π mean of curve(traversed thickness). ${doseScale.title}`}
              >
                {(rays.total_dose_rad_day * doseScale.factor).toExponential(3)} {doseScale.doseUnit}
              </span>
            </div>
          )}

          {mode === "rays" && (
            <>
              <div className="row raysrow">
                <span className="k">max thickness</span>
                <span className="v">{threshold.toFixed(2)} g/cm²</span>
              </div>
              <input
                type="range"
                min={rays.min_g_cm2}
                max={rays.max_g_cm2}
                step={(rays.max_g_cm2 - rays.min_g_cm2) / 200 || 0.01}
                value={threshold}
                onChange={(e) => onThreshold(parseFloat(e.target.value))}
                className="rayslider"
              />
              <div className="raybar" style={{ background: DAMAGE_GRADIENT }} />
              <div className="raybar-labels">
                <span>{rays.min_g_cm2.toFixed(1)} · thin (most dose)</span>
                <span>thick · {rays.max_g_cm2.toFixed(1)} g/cm²</span>
              </div>
              <div className="rayhint">
                showing {shownCount} / {rays.rays.length} rays (≤ threshold). Color =
                traversed thickness: red rays reach the point through the least
                material, so they carry the most dose/damage.
              </div>
            </>
          )}

          {mode === "bands" && (
            <>
              <div className="row raysrow">
                <span className="k"># bands</span>
                <input
                  type="number"
                  min={2}
                  max={12}
                  value={nBands}
                  onChange={(e) => {
                    const n = Math.max(2, Math.min(12, parseInt(e.target.value || "6", 10)));
                    onNBands(n);
                    onEnabledBands(Array(n).fill(true));
                  }}
                  style={{ width: 52 }}
                />
              </div>
              <div className="bandlist">
                {bands.map((b) => {
                  const c = bandColor(b.index, nBands);
                  const css = `rgb(${Math.round(c.r * 255)},${Math.round(c.g * 255)},${Math.round(c.b * 255)})`;
                  const on = enabledBands[b.index] ?? true;
                  return (
                    <label key={b.index} className="bandrow" title="toggle this thickness band">
                      <input
                        type="checkbox"
                        checked={on}
                        onChange={(e) => {
                          const next = [...enabledBands];
                          while (next.length < nBands) next.push(true);
                          next[b.index] = e.target.checked;
                          onEnabledBands(next);
                        }}
                      />
                      <span className="bandswatch" style={{ background: css }} />
                      <span className="bandrange">
                        {b.lo.toFixed(2)}–{b.hi.toFixed(2)} g/cm²
                      </span>
                      <span className="bandcount">{b.count} rays</span>
                      <span className="banddose">
                        {Number.isFinite(b.doseShare)
                          ? `${(100 * b.doseShare).toFixed(1)}% dose`
                          : "—"}
                      </span>
                    </label>
                  );
                })}
              </div>
              <div className="rayhint">
                {haveDose
                  ? "Dose % = this band's share of the 4π raytrace dose (per-ray curve(thickness))."
                  : "Select a curve and re-trace to see each band's dose contribution."}
              </div>
            </>
          )}
        </>
      )}
    </CollapsibleSection>
  );
}
