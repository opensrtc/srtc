import { useMemo, useState } from "react";
import type { SpectrumPoint } from "./api";
import { NumField } from "./NumField";
import { SpectrumPlot } from "./SpectrumPlot";
import {
  DELIMITER_LABELS,
  parseSpectrumFile,
  parseSummary,
  validateSpectrum,
  type Delimiter,
} from "./spectrumImport";
import {
  fluxTimeScale,
  normalizeSpectrum,
  type SpectrumSourceMeta,
  type SpectrumTimeUnit,
} from "./spectrumUnits";

const TIME_UNITS: SpectrumTimeUnit[] = ["seconds", "minutes", "days", "months", "years"];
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

/// Import prompt for a proton/electron spectrum file: declare the delimiter and
/// the quantity/form the file is in, see exactly what parsed out of it, and only
/// then commit it as a source.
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
  const [delimiter, setDelimiter] = useState<Delimiter>(initial.delimiter ?? "auto");
  const [quantity, setQuantity] = useState(initial.quantity);
  const [form, setForm] = useState(initial.form);
  const [timeUnit, setTimeUnit] = useState(initial.timeUnit);
  const [timeMultiplier, setTimeMultiplier] = useState(initial.timeMultiplier);
  const [showSkipped, setShowSkipped] = useState(false);

  const parsed = useMemo(() => parseSpectrumFile(text, delimiter), [text, delimiter]);
  const issues = useMemo(
    () => validateSpectrum(parsed, quantity, form),
    [parsed, quantity, form],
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
        rawPoints: parsed.points,
      }),
    [parsed.points, quantity, form, timeUnit, timeMultiplier],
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
          Declare how this file is written and what its values mean. SRTC's native
          convention is a <b>differential fluence rate per cm²·MeV·day</b>; whatever you
          choose here is converted into it.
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
            <span>quantity</span>
            <select
              value={quantity}
              title="fluence is already time-integrated (dose comes out as rad); flux is a rate (rad/day)"
              onChange={(e) => setQuantity(e.target.value as SpectrumSourceMeta["quantity"])}
            >
              <option value="fluence">Fluence (already time-integrated)</option>
              <option value="flux">Flux (rate)</option>
            </select>
          </label>
          <label className="num" style={{ flex: 1, minWidth: 190 }}>
            <span>form</span>
            <select
              value={form}
              title="differential is dN/dE per MeV; integral is the fluence above each energy (AE9/AP9 'integral flux')"
              onChange={(e) => setForm(e.target.value as SpectrumSourceMeta["form"])}
            >
              <option value="differential">Differential (/cm²/MeV)</option>
              <option value="integral">Integral — above each energy (/cm²)</option>
            </select>
          </label>
        </div>

        {quantity === "flux" && (
          <div className="row" style={{ gap: 6, alignItems: "center", flexWrap: "wrap" }}>
            <span className="k">values are a count per</span>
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
              {parseSummary(parsed)} · {parsed.commentLines} header/comment line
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
              key={`${parsed.delimiter}:${form}:${quantity}:${parsed.points.length}`}
              width={232}
              height={170}
              xLabel="Energy [MeV]"
              yLabel="dN/dE [/cm²/MeV/day]"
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
