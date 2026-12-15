import { useMemo, useState } from "react";
import type { SpectrumPoint } from "./api";
import { NumField } from "./NumField";
import { SpectrumPlot } from "./SpectrumPlot";
import {
  DELIMITER_LABELS,
  detectSpectrumUnits,
  parseSpectrumFile,
  parseSummary,
  validateSpectrum,
  type Delimiter,
} from "./spectrumImport";
import {
  ENERGY_UNITS,
  fluxTimeScale,
  normalizeSpectrum,
  type EnergyUnit,
  type SpectrumSourceMeta,
  type SpectrumTimeUnit,
  TIME_UNITS,
} from "./spectrumUnits";

const DELIMITERS: Delimiter[] = ["auto", "comma", "tab", "space", "semicolon", "whitespace"];

interface Props {
  species: string;
  fileName: string;
  /// Raw file text; re-parsed live as the delimiter changes.
  text: string;
  /// Starting convention — the source row's current meta, so re-loading a file
  /// into an existing source keeps what the user already declared.
  initial: SpectrumSourceMeta;
  onCancel: () => void;
  onConfirm: (points: SpectrumPoint[], patch: Partial<SpectrumSourceMeta>) => void;
}

/// Import prompt for a proton/electron spectrum file: the delimiter and the
/// file's units (flux or fluence, time base, differential or integral, energy
/// unit) are read from the file where it states them, shown with the text they
/// were read from, and can each be overridden; the user sees exactly what
/// parsed out of it, and only then commits it as a source.
///
/// The point is that every one of these is a silent-wrong-answer if guessed:
/// a space-delimited file read as comma-delimited yields nothing, a per-second
/// flux read as a per-day one is off by 86400, and an integral table read as
/// differential is off by the bin width at every energy.
export function SpectrumImportDialog({
  species,
  fileName,
  text,
  initial,
  onCancel,
  onConfirm,
}: Props) {
  // A new file is split by detection, not by whatever the last file needed.
  const [delimiter, setDelimiter] = useState<Delimiter>("auto");
  // What the file says about its own units. Where it says something, that is
  // the starting value; where it is silent, the source's current setting
  // stands. Every control below can still be changed by hand.
  const detected = useMemo(() => detectSpectrumUnits(text, fileName), [text, fileName]);
  const [quantity, setQuantity] = useState(detected.quantity ?? initial.quantity);
  const [form, setForm] = useState(detected.form ?? initial.form);
  const [timeUnit, setTimeUnit] = useState(detected.timeUnit ?? initial.timeUnit);
  // A detected time base is "per 1 second", not per whatever multiple the
  // previous file used.
  const [timeMultiplier, setTimeMultiplier] = useState(
    detected.timeUnit ? 1 : initial.timeMultiplier,
  );
  const [energyUnit, setEnergyUnit] = useState<EnergyUnit>(
    detected.energyUnit ?? initial.energyUnit ?? "MeV",
  );
  const [showSkipped, setShowSkipped] = useState(false);
  const applyDetected = () => {
    if (detected.quantity) setQuantity(detected.quantity);
    if (detected.form) setForm(detected.form);
    if (detected.timeUnit) {
      setTimeUnit(detected.timeUnit);
      setTimeMultiplier(1);
    }
    if (detected.energyUnit) setEnergyUnit(detected.energyUnit);
  };
  // True once any control has been moved off what the file states.
  const overridden =
    (detected.quantity !== undefined && detected.quantity !== quantity) ||
    (detected.form !== undefined && detected.form !== form) ||
    (detected.timeUnit !== undefined &&
      quantity === "flux" &&
      (detected.timeUnit !== timeUnit || timeMultiplier !== 1)) ||
    (detected.energyUnit !== undefined && detected.energyUnit !== energyUnit);
  const auto = (hit: boolean) => (hit ? " (detected)" : "");

  const parsed = useMemo(() => parseSpectrumFile(text, delimiter), [text, delimiter]);
  const issues = useMemo(
    () => validateSpectrum(parsed, quantity, form, energyUnit),
    [parsed, quantity, form, energyUnit],
  );
  // The same conversion the source will actually undergo — previewed here so a
  // wrong form/time base is visible as a shifted curve before it is committed.
  const preview = useMemo(
    () =>
      normalizeSpectrum({
        quantity,
        form,
        timeUnit,
        timeMultiplier,
        energyUnit,
        rawPoints: parsed.points,
      }),
    [parsed.points, quantity, form, timeUnit, timeMultiplier, energyUnit],
  );

  // The first lines of the file as it will be split, so a wrong delimiter shows
  // up as "1 column" rather than as a mysteriously empty result.
  const previewLines = useMemo(() => text.split(/\r?\n/).slice(0, 8), [text]);

  const blocked = issues.errors.length > 0;
  const scale = fluxTimeScale(timeUnit, timeMultiplier);

  return (
    <div
      className="matbuilder-overlay"
      onMouseDown={(e) => e.target === e.currentTarget && onCancel()}
    >
      <div className="matbuilder specimport">
        <div className="popup-head">
          <span className="popup-title">
            Import {species} spectrum — {fileName}
          </span>
          <button className="rm" title="cancel" onClick={onCancel}>
            ✕
          </button>
        </div>

        <div className="rayhint">
          How this file is written and what its values mean. SRTC's native convention
          is a <b>differential fluence rate per cm²·MeV·day</b>; whatever is set here is
          converted into it. Units the file states are filled in for you; change any
          of them if the file is wrong or says nothing.
        </div>

        <div className="specimport-detected">
          <div className="k" style={{ marginBottom: 2 }}>
            units read from the file
            {overridden && (
              <button className="chip" style={{ marginLeft: 8 }} onClick={applyDetected}>
                changed by hand · reset to detected
              </button>
            )}
          </div>
          {detected.evidence.length === 0 ? (
            <div className="specimport-warn">
              ⚠ The file states no units that could be read, so the settings below are
              the source's previous ones, not the file's. Check each of them.
            </div>
          ) : (
            detected.evidence.map((line, i) => <div key={`d${i}`}>✓ {line}</div>)
          )}
          {detected.evidence.length > 0 &&
            (
              [
                ["flux or fluence", detected.quantity],
                ["differential or integral", detected.form],
                ["the energy unit", detected.energyUnit],
              ] as const
            )
              .filter(([, hit]) => hit === undefined)
              .map(([what]) => (
                <div className="k" key={what}>
                  not stated: {what}; left as it was set, check it
                </div>
              ))}
          {detected.warnings.map((w, i) => (
            <div className="specimport-warn" key={`dw${i}`}>
              ⚠ {w}
            </div>
          ))}
        </div>

        <div className="row" style={{ gap: 6, flexWrap: "wrap" }}>
          <label className="num" style={{ flex: 1, minWidth: 150 }}>
            <span>column delimiter</span>
            <select value={delimiter} onChange={(e) => setDelimiter(e.target.value as Delimiter)}>
              {DELIMITERS.map((d) => (
                <option key={d} value={d}>
                  {DELIMITER_LABELS[d]}
                </option>
              ))}
            </select>
          </label>
          <label className="num" style={{ flex: 1, minWidth: 190 }}>
            <span>quantity{auto(detected.quantity === quantity)}</span>
            <select
              value={quantity}
              title="fluence is already time-integrated and is used as loaded; flux is a rate: when every source of a run is a flux, its results are multiplied by the mission duration"
              onChange={(e) => setQuantity(e.target.value as SpectrumSourceMeta["quantity"])}
            >
              <option value="fluence">Fluence (already time-integrated)</option>
              <option value="flux">Flux (rate)</option>
            </select>
          </label>
          <label className="num" style={{ flex: 1, minWidth: 190 }}>
            <span>form{auto(detected.form === form)}</span>
            <select
              value={form}
              title="differential is dN/dE per MeV; integral is the fluence above each energy (AE9/AP9 'integral flux')"
              onChange={(e) => setForm(e.target.value as SpectrumSourceMeta["form"])}
            >
              <option value="differential">Differential (/cm²/MeV)</option>
              <option value="integral">Integral — above each energy (/cm²)</option>
            </select>
          </label>
          <label className="num" style={{ flex: 1, minWidth: 120 }}>
            <span>energy unit{auto(detected.energyUnit === energyUnit)}</span>
            <select
              value={energyUnit}
              title="unit of the energy column, and of the per-energy of a differential value; converted to MeV"
              onChange={(e) => setEnergyUnit(e.target.value as EnergyUnit)}
            >
              {ENERGY_UNITS.map((u) => (
                <option key={u} value={u}>
                  {u}
                </option>
              ))}
            </select>
          </label>
        </div>

        {quantity === "flux" && (
          <div className="row" style={{ gap: 6, alignItems: "center", flexWrap: "wrap" }}>
            <span className="k">
              values are a count per
              {auto(detected.timeUnit === timeUnit && timeMultiplier === 1)}
            </span>
            <NumField
              value={timeMultiplier}
              min={1e-12}
              onCommit={setTimeMultiplier}
              title="the flux value is a count per (multiplier × unit)"
              style={{ width: 72 }}
            />
            <select
              value={timeUnit}
              onChange={(e) => setTimeUnit(e.target.value as SpectrumTimeUnit)}
            >
              {TIME_UNITS.map((u) => (
                <option key={u} value={u}>
                  {u}
                </option>
              ))}
            </select>
            <span className="k" title="scale factor applied to reach SRTC's per-day convention">
              × {scale.toExponential(3)} → /day
            </span>
          </div>
        )}

        <div className="row" style={{ gap: 10, alignItems: "flex-start", flexWrap: "wrap" }}>
          <div style={{ flex: 1, minWidth: 260 }}>
            <div className="k" style={{ marginBottom: 4 }}>
              first lines of {fileName} — split on {DELIMITER_LABELS[parsed.delimiter]}
              {delimiter === "auto" ? " (detected)" : ""}
            </div>
            <pre className="specimport-preview">
              {previewLines.map((l, i) => (
                <div key={i}>{l === "" ? " " : l}</div>
              ))}
            </pre>
            <div className="k">
              {parseSummary(parsed, energyUnit)} · {parsed.commentLines} header/comment line
              {parsed.commentLines === 1 ? "" : "s"} ·{" "}
              {parsed.skippedCount > 0 ? (
                <button className="chip" onClick={() => setShowSkipped((v) => !v)}>
                  {parsed.skippedCount} skipped {showSkipped ? "▴" : "▾"}
                </button>
              ) : (
                "0 skipped"
              )}
            </div>
            {showSkipped && (
              <div className="specimport-skipped">
                {parsed.skipped.map((s) => (
                  <div key={s.line}>
                    <span className="k">line {s.line}:</span> {s.text.slice(0, 60)}
                    {s.text.length > 60 ? "…" : ""} — {s.reason}
                  </div>
                ))}
                {parsed.skippedCount > parsed.skipped.length && (
                  <div className="k">
                    …and {parsed.skippedCount - parsed.skipped.length} more
                  </div>
                )}
              </div>
            )}
          </div>
          <div style={{ minWidth: 232 }}>
            <div className="k" style={{ marginBottom: 4 }}>
              as SRTC will read it (log–log)
            </div>
            <SpectrumPlot
              key={`${parsed.delimiter}:${form}:${quantity}:${energyUnit}:${parsed.points.length}`}
              width={232}
              height={170}
              xLabel="Energy [MeV]"
              yLabel={quantity === "flux" ? "flux dN/dE [/cm²/MeV/day]" : "fluence dN/dE [/cm²/MeV]"}
              series={[
                {
                  label: species,
                  color: "#3987e5",
                  points: preview.points.map((p) => [p.energy_mev, p.value] as [number, number]),
                },
              ]}
            />
          </div>
        </div>

        {issues.errors.map((e, i) => (
          <div className="save-err" key={`e${i}`}>
            {e}
          </div>
        ))}
        {preview.error && <div className="save-err">{preview.error}</div>}
        {issues.warnings.map((w, i) => (
          <div className="specimport-warn" key={`w${i}`}>
            ⚠ {w}
          </div>
        ))}

        <div className="row" style={{ gap: 6, alignItems: "center" }}>
          <span className="k">
            {blocked
              ? "fix the delimiter or pick another file"
              : `${preview.points.length} points will be loaded`}
          </span>
          <button style={{ marginLeft: "auto" }} onClick={onCancel}>
            Cancel
          </button>
          <button
            className="add"
            disabled={blocked}
            onClick={() =>
              onConfirm(parsed.points, {
                quantity,
                form,
                timeUnit,
                timeMultiplier,
                energyUnit,
                delimiter: parsed.delimiter,
                sourceFileName: fileName,
              })
            }
          >
            Load spectrum
          </button>
        </div>
      </div>
    </div>
  );
}
