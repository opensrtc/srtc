import type { SpectrumPoint } from "./api";
import { fluxBySpecies, GroupStructure } from "./spectra";

// A displacement-damage (NIEL) function: energy [MeV] → damage [MeV·g⁻¹ per particle].
// Parsed from a two-column CSV (energy, damage), skipping headers/non-numeric rows.
export function parseDamageCsv(text: string): SpectrumPoint[] {
  const pts: SpectrumPoint[] = [];
  for (const line of text.split(/\r?\n/)) {
    const parts = line.split(/[,\t\s]+/).filter(Boolean);
    if (parts.length < 2) continue;
    const e = parseFloat(parts[0]);
    const v = parseFloat(parts[1]);
    if (Number.isFinite(e) && Number.isFinite(v) && e > 0) pts.push({ energy_mev: e, value: v });
  }
  return pts.sort((a, b) => a.energy_mev - b.energy_mev);
}

// Interpolate a damage function at energy `e` (log–log where possible; clamped at the
// ends). `pts` must be sorted ascending by energy.
export function interpDamage(pts: SpectrumPoint[], e: number): number {
  if (pts.length === 0) return 0;
  if (e <= pts[0].energy_mev) return pts[0].value;
  if (e >= pts[pts.length - 1].energy_mev) return pts[pts.length - 1].value;
  let lo = 0;
  while (lo < pts.length - 1 && pts[lo + 1].energy_mev < e) lo++;
  const a = pts[lo];
  const b = pts[lo + 1];
  const t = (Math.log(e) - Math.log(a.energy_mev)) / (Math.log(b.energy_mev) - Math.log(a.energy_mev));
  if (a.value > 0 && b.value > 0) {
    return Math.exp(Math.log(a.value) + t * (Math.log(b.value) - Math.log(a.value)));
  }
  return a.value + t * (b.value - a.value); // linear fallback across a zero
}

export interface NielModifiers {
  enabled: boolean;
  proton: SpectrumPoint[];
  electron: SpectrumPoint[];
}

export interface NielResult {
  total: number;
  byParticle: Record<string, number>;
}

// Fold a detector's transported spectrum (per-group fluence, split by species) with the
// per-species damage functions → displacement-damage dose Σ_g fluence_g · D(E_g).
export function nielDose(
  flux: number[] | undefined,
  groups: GroupStructure | undefined,
  mods: NielModifiers,
): NielResult | null {
  if (!flux || !groups || !mods.enabled) return null;
  const dmg: Record<string, SpectrumPoint[]> = { proton: mods.proton, electron: mods.electron };
  const byParticle: Record<string, number> = {};
  let total = 0;
  for (const s of fluxBySpecies(flux, groups)) {
    const fn = dmg[s.label];
    if (!fn || fn.length < 2) continue;
    let d = 0;
    for (let i = 0; i < s.energy.length; i++) d += s.value[i] * interpDamage(fn, s.energy[i]);
    if (d > 0) {
      byParticle[s.label] = d;
      total += d;
    }
  }
  return Object.keys(byParticle).length > 0 ? { total, byParticle } : null;
}
