import { NumField } from "../NumField";
import {
  SECONDS_PER_UNIT,
  type SpectrumTimeUnit,
  TIME_UNITS,
} from "../spectrumUnits";
import { missionDurationDays } from "./useMission";


interface Props {
  value: number;
  unit: SpectrumTimeUnit;
  onChange: (patch: { value?: number; unit?: SpectrumTimeUnit }) => void;
  /** Label above the number box. */
  label?: string;
  /** Show the equivalent in days beside the control. Useful wherever the
   *  consumer of this number works in days (the charging window does). */
  showDays?: boolean;
  disabled?: boolean;
}

/**
 * How long the mission lasts, stated in whatever unit the user thinks in.
 *
 * The unit list is `SpectrumTimeUnit`, the same one a flux source's time base
 * uses, so "per year" on the Environment tab and "5 years" here mean the same
 * 365.25 days rather than two nearly-equal calendars.
 */
export function DurationField({
  value,
  unit,
  onChange,
  label = "mission duration",
  showDays = false,
  disabled = false,
}: Props) {
  const days = missionDurationDays(value, unit);
  return (
    <label className="num" style={{ flexDirection: "row", alignItems: "flex-end", gap: 4 }}>
      <span style={{ position: "absolute", clip: "rect(0 0 0 0)" }}>{label}</span>
      <NumField
        value={value}
        min={0}
        onCommit={(v) => onChange({ value: v })}
        style={{ width: 84 }}
        disabled={disabled}
        title="How long the mission lasts. Every result of flux sources (dose, transported spectra, displacement damage, dose-depth curves) is the per-day result times this, shown as the mission total with the average rate beside it. A fluence source is already a total and is not multiplied; for one, this is the averaging window of a charging current. Runs and saved files stay per day, so changing it needs no rerun."
      />
      <select
        value={unit}
        disabled={disabled}
        onChange={(e) => onChange({ unit: e.target.value as SpectrumTimeUnit })}
        title="calendar averages, matching a flux source's time base: 365.25-day year, and a month is a twelfth of it (30.4375 days)"
      >
        {TIME_UNITS.map((u) => (
          <option key={u} value={u}>
            {u}
          </option>
        ))}
      </select>
      {showDays && unit !== "days" && (
        <span className="k" title="what the charging window is actually averaged over">
          = {days >= 0.01 ? Number(days.toPrecision(6)) : days.toExponential(2)} days
        </span>
      )}
    </label>
  );
}

/** Compact "5 years (1826.25 days)" for a summary line. */
export function durationLabel(value: number, unit: SpectrumTimeUnit): string {
  const days = missionDurationDays(value, unit);
  const shown = days >= 0.01 ? Number(days.toPrecision(6)) : days.toExponential(2);
  const plural = value === 1 ? unit.replace(/s$/, "") : unit;
  return unit === "days" ? `${value} ${plural}` : `${value} ${plural} (${shown} days)`;
}

export { SECONDS_PER_UNIT };
