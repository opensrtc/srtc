// Thickness bands for the rays overlay: equal-width bins over [min, max] with
// per-band ray counts and (when a dose curve was applied) dose contribution.
import type { RaysModel } from "./api";

export interface ThicknessBand {
  index: number;
  lo: number;
  hi: number;
  count: number;
  /// Σ per-ray dose in this band (rad/day terms); NaN when no curve applied.
  dose: number;
  /// Fraction of the total dose carried by this band (0..1); NaN without a curve.
  doseShare: number;
}

export function bandIndexFor(total: number, model: RaysModel, nBands: number): number {
  const span = Math.max(model.max_g_cm2 - model.min_g_cm2, 1e-12);
  const t = (total - model.min_g_cm2) / span;
  return Math.min(Math.floor(t * nBands), nBands - 1);
}

export function computeBands(model: RaysModel, nBands: number): ThicknessBand[] {
  const span = Math.max(model.max_g_cm2 - model.min_g_cm2, 1e-12);
  const bands: ThicknessBand[] = Array.from({ length: nBands }, (_, i) => ({
    index: i,
    lo: model.min_g_cm2 + (span * i) / nBands,
    hi: model.min_g_cm2 + (span * (i + 1)) / nBands,
    count: 0,
    dose: 0,
    doseShare: NaN,
  }));
  let doseTotal = 0;
  let haveDose = false;
  for (const r of model.rays) {
    const b = bands[bandIndexFor(r.total_g_cm2, model, nBands)];
    b.count += 1;
    if (r.dose_rad_day !== undefined) {
      haveDose = true;
      b.dose += r.dose_rad_day;
      doseTotal += r.dose_rad_day;
    }
  }
  for (const b of bands) {
    b.doseShare = haveDose && doseTotal > 0 ? b.dose / doseTotal : NaN;
    if (!haveDose) b.dose = NaN;
  }
  return bands;
}
