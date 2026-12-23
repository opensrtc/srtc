// The mission-owned settings: the environment's heavy-ion selection plus the
// analysis configuration derived from it (dose-depth curve, internal charging,
// mission duration).
//
// These live here rather than in the panels that edit them for one structural
// reason: `App` renders each dock panel as `{dockPanel === "x" && <X/>}`, so
// EnvironmentTab, TransportTab and AdjointTab **unmount on every tab switch**.
// Held locally, a species selection or a hand-built depth ladder was lost the
// moment the user looked at something else, and nothing could read them in
// order to save a profile. The spectra themselves (`sources`, `niel*`) stay in
// `App` where the project blob already keeps them.
import { useCallback, useEffect, useState } from "react";
import { emptyChargingSettings, type ChargingSettings } from "../AdjointTab";
import { emptyHeavyIonSettings, type HeavyIonSettings } from "../HeavyIonPanel";
import { emptyDoseDepthSettings, type DoseDepthSettings } from "../TransportTab";
import {
  SECONDS_PER_DAY,
  SECONDS_PER_UNIT,
  type SpectrumTimeUnit,
} from "../spectrumUnits";

export interface MissionSettings {
  /**
   * How long the mission lasts, in the unit the user actually stated it in.
   *
   * Stored as authored rather than pre-converted to days so "5 years" survives
   * a save/load as 5 years instead of 1826.2500001 days. `missionDurationDays`
   * is the single place it becomes a number of days.
   *
   * It supplies the averaging window for time-integrated (fluence) sources when
   * folding a charging current — see `docs/INTERNAL_CHARGING.md`. It
   * deliberately does NOT rescale any spectrum: a fluence's own accumulation
   * span is unstated, so scaling it would be a guess, and scaling a per-day
   * flux would be a physics change.
   */
  durationValue: number;
  durationUnit: SpectrumTimeUnit;
  heavyIon: HeavyIonSettings;
  doseDepth: DoseDepthSettings;
  /** Dose-depth curves added to the mission, by the name the server lists. */
  curves: string[];
  charging: ChargingSettings;
}

/// The duration in days: what a flux-sourced result is multiplied by to give the
/// mission total, and what charging is averaged over. Uses the same calendar
/// averages as a flux source's time base (365.25-day year, a month a twelfth of it),
/// so a mission stated in years and a spectrum stated per year agree.
export function missionDurationDays(value: number, unit: SpectrumTimeUnit): number {
  return (value * SECONDS_PER_UNIT[unit]) / SECONDS_PER_DAY;
}

/** What a saved record with no duration means: the default when it was written. */
export const LEGACY_DURATION = { value: 1, unit: "days" as SpectrumTimeUnit };

export function emptyMissionSettings(): MissionSettings {
  return {
    // Five years: a typical mission, and long enough that a mission dose is
    // visibly not the daily rate. A saved record that carries no duration was
    // written when this was 1 day and still reads as that (`LEGACY_DURATION`).
    durationValue: 5,
    durationUnit: "years",
    heavyIon: emptyHeavyIonSettings(),
    doseDepth: emptyDoseDepthSettings(),
    curves: [],
    charging: emptyChargingSettings(),
  };
}

const STORAGE_KEY = "srtc.mission";

/// Per-field keys this replaced. Read once, when `STORAGE_KEY` is absent, so an
/// existing user's charging setup survives the move; never written again.
/// `chargingDays` was always the mission duration in days, badly named.
const LEGACY = {
  on: "srtc.adjoint.charging",
  eminMev: "srtc.adjoint.chargingEmin",
  durationDays: "srtc.adjoint.chargingDays",
} as const;

function readLegacy<T>(key: string, fallback: T): T {
  try {
    const raw = localStorage.getItem(key);
    return raw !== null ? (JSON.parse(raw) as T) : fallback;
  } catch {
    return fallback;
  }
}

/// Drop the depth ladder an earlier build defaulted to (0 to 50 mm in ten even
/// steps, nothing between 0 and 5.6 mm) from a browser's saved settings, so the
/// current default replaces it. A ladder the user set in any way is kept.
export function withoutOldLadder(d: Partial<DoseDepthSettings>): Partial<DoseDepthSettings> {
  const old =
    d.depthUnit !== "g/cm²" &&
    d.spacing === "linear" &&
    d.depths?.length === 10 &&
    d.depths.every((v, i) => Math.abs(v - (50 * i) / 9) < 1e-3);
  if (!old) return d;
  const { depths: _d, depthMin: _a, depthMax: _b, numPoints: _n, spacing: _s, ...rest } = d;
  return rest;
}

/// Merge a stored object over the defaults one level deep, so a build that adds
/// a field reads an older browser's saved settings without losing it to
/// `undefined`.
function hydrate(stored: unknown): MissionSettings {
  const base = emptyMissionSettings();
  if (!stored || typeof stored !== "object") return base;
  const s = stored as Partial<MissionSettings> & { durationDays?: number };
  return {
    // `durationDays` is what an earlier build wrote; read it once as days.
    durationValue:
      typeof s.durationValue === "number"
        ? s.durationValue
        : typeof s.durationDays === "number"
          ? s.durationDays
          : LEGACY_DURATION.value,
    durationUnit:
      typeof s.durationValue === "number" && s.durationUnit ? s.durationUnit : "days",
    heavyIon: { ...base.heavyIon, ...(s.heavyIon ?? {}) },
    doseDepth: { ...base.doseDepth, ...withoutOldLadder(s.doseDepth ?? {}) },
    curves: s.curves ?? base.curves,
    charging: { ...base.charging, ...(s.charging ?? {}) },
  };
}

function initial(): MissionSettings {
  try {
    const raw = localStorage.getItem(STORAGE_KEY);
    if (raw !== null) return hydrate(JSON.parse(raw));
  } catch {
    // Fall through to the legacy read, then to defaults.
  }
  const base = emptyMissionSettings();
  const legacyDays = readLegacy<number | null>(LEGACY.durationDays, null);
  return {
    ...base,
    // A legacy key is a number of days; with none this is a first visit and the
    // default (in its own unit) stands.
    ...(legacyDays === null ? {} : { durationValue: legacyDays, durationUnit: "days" as const }),
    charging: {
      on: readLegacy(LEGACY.on, base.charging.on),
      eminMev: readLegacy(LEGACY.eminMev, base.charging.eminMev),
    },
  };
}

/**
 * Hold the mission settings, persisted to one `localStorage` key.
 *
 * One key rather than a key per field: after a refresh the three groups have to
 * come back as the single coherent mission they were saved as. Separate keys
 * let them drift apart — half the mission restored, half at defaults.
 */
export function useMissionSettings() {
  const [mission, setMission] = useState<MissionSettings>(initial);

  useEffect(() => {
    try {
      localStorage.setItem(STORAGE_KEY, JSON.stringify(mission));
    } catch {
      // Persistence is best-effort (quota, private browsing).
    }
  }, [mission]);

  const setHeavyIon = useCallback(
    (patch: Partial<HeavyIonSettings>) =>
      setMission((m) => ({ ...m, heavyIon: { ...m.heavyIon, ...patch } })),
    [],
  );
  const setDoseDepth = useCallback(
    (patch: Partial<DoseDepthSettings>) =>
      setMission((m) => ({ ...m, doseDepth: { ...m.doseDepth, ...patch } })),
    [],
  );
  const setCharging = useCallback(
    (patch: Partial<ChargingSettings>) =>
      setMission((m) => ({ ...m, charging: { ...m.charging, ...patch } })),
    [],
  );
  const setDuration = useCallback(
    (patch: { value?: number; unit?: SpectrumTimeUnit }) =>
      setMission((m) => ({
        ...m,
        durationValue: patch.value ?? m.durationValue,
        durationUnit: patch.unit ?? m.durationUnit,
      })),
    [],
  );

  return { mission, setMission, setHeavyIon, setDoseDepth, setCharging, setDuration };
}
