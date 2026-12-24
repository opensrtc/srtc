// Spectrum transforms shared by the input-environment and transported-results viewers.
//
// Two native forms:
//  - "differential": values are dN/dE (per MeV) — the loaded environment spectra.
//  - "grouped":      values are per-group fluence (already integrated over the bin) —
//                    the transported multigroup flux; `width` [MeV] gives dE per group.

export interface RawSpectrum {
  label: string;
  color: string;
  energy: number[]; // MeV
  value: number[]; // native (per-MeV differential, or per-group fluence)
  width?: number[]; // MeV per group (grouped form only)
  grouped?: boolean;
}

// Sort (energy, value, width) triples by ascending energy.
function sortByEnergy(s: RawSpectrum): { e: number[]; v: number[]; w: number[] } {
  const idx = s.energy.map((_, i) => i).sort((a, b) => s.energy[a] - s.energy[b]);
  return {
    e: idx.map((i) => s.energy[i]),
    v: idx.map((i) => s.value[i]),
    w: idx.map((i) => (s.width ? s.width[i] : 1)),
  };
}

// dN/dE vs E. For grouped input, divide the per-group fluence by the bin width.
export function differential(s: RawSpectrum): [number, number][] {
  const { e, v, w } = sortByEnergy(s);
  return e
    .map((energy, i) => [energy, s.grouped ? v[i] / (w[i] || 1e-30) : v[i]] as [number, number])
    .filter(([, y]) => y > 0 && Number.isFinite(y));
}

// Integral fluence above E: ∫_E^∞. Grouped: cumulative sum of per-group fluence from the
// top. Differential: trapezoidal cumulative from the top.
export function integral(s: RawSpectrum): [number, number][] {
  const { e, v } = sortByEnergy(s);
  const n = e.length;
  const cum = new Array<number>(n).fill(0);
  let acc = 0;
  for (let i = n - 1; i >= 0; i--) {
    if (s.grouped) {
      acc += v[i];
    } else if (i < n - 1) {
      acc += 0.5 * (v[i] + v[i + 1]) * (e[i + 1] - e[i]);
    }
    cum[i] = acc;
  }
  return e.map((energy, i) => [energy, cum[i]] as [number, number]).filter(([, y]) => y > 0);
}

// Split a combined multigroup flux vector into electron / photon / proton RawSpectra
// using the tally `groups` structure (order: electron, photon, hadron).
export interface GroupStructure {
  energy_mev: number[];
  width_mev: number[];
  n_electron: number;
  n_photon: number;
  n_hadron: number;
  n_neutron?: number;
  // Helium blocks (multigroup schema 2), after the neutron block; absent in
  // tallies from older libraries.
  n_alpha?: number;
  n_he3?: number;
  // Deuteron / triton blocks (multigroup schema 3), after ³He.
  n_deuteron?: number;
  n_triton?: number;
}

export function fluxBySpecies(flux: number[], groups: GroupStructure): RawSpectrum[] {
  const { energy_mev, width_mev, n_electron, n_photon, n_hadron } = groups;
  const n_neutron = groups.n_neutron ?? 0;
  const n_alpha = groups.n_alpha ?? 0;
  const n_he3 = groups.n_he3 ?? 0;
  const n_deuteron = groups.n_deuteron ?? 0;
  const n_triton = groups.n_triton ?? 0;
  const ions = n_electron + n_photon + n_hadron + n_neutron + n_alpha + n_he3;
  const block = (label: string, color: string, start: number, count: number): RawSpectrum => ({
    label,
    color,
    grouped: true,
    energy: energy_mev.slice(start, start + count),
    width: width_mev.slice(start, start + count),
    value: flux.slice(start, start + count),
  });
  const out: RawSpectrum[] = [
    block("electron", "#4ea1ff", 0, n_electron),
    block("photon", "#ffd166", n_electron, n_photon),
    block("proton", "#ff6b6b", n_electron + n_photon, n_hadron),
    block("neutron", "#7cd992", n_electron + n_photon + n_hadron, n_neutron),
    block("alpha", "#c792ea", n_electron + n_photon + n_hadron + n_neutron, n_alpha),
    block("he3", "#f78c6c", n_electron + n_photon + n_hadron + n_neutron + n_alpha, n_he3),
    block("deuteron", "#89ddff", ions, n_deuteron),
    block("triton", "#f07178", ions + n_deuteron, n_triton),
  ];
  // Drop species with no signal so the viewer isn't cluttered.
  return out.filter((s) => s.value.some((v) => v > 0));
}

// Split the adjoint per-group dose score into deposited dose by species (each coupled
// block sum). The adjoint_spectrum is already in dose units, so block sums are dose.
//
// NOTE ON WHAT THIS MEANS: the adjoint score is binned by BIRTH group — species ×
// energy AT THE DETECTOR (src/mc3d/workflow.rs) — so these blocks are the species that
// DEPOSITS the dose, not the environment species that caused it. The two differ
// wherever a cross-species channel carries the dose: a proton source deposits through
// secondary neutrons via (p,xn), a neutron source through recoil protons and capture
// γ, an electron source through bremsstrahlung photons (see
// `adjoint_species::adjoint_passes_for`). The source-species split is a separate
// quantity — one adjoint run per (detector × source), accumulated in `bySource` — and
// the results panel shows both, labelled.
export function depositedBySpecies(
  adjSpectrum: number[] | undefined,
  g:
    | {
        n_electron: number;
        n_photon: number;
        n_hadron: number;
        n_neutron?: number;
        n_alpha?: number;
        n_he3?: number;
        n_deuteron?: number;
        n_triton?: number;
      }
    | undefined,
  /** False when the run did not transport neutrons: then there is no neutron
   *  entry at all, because 0 would read as "no dose". */
  neutrons = true,
): Record<string, number> | null {
  if (!adjSpectrum || !g) return null;
  const { n_electron: ne, n_photon: ng, n_hadron: nh } = g;
  const nn = g.n_neutron ?? 0;
  const na = g.n_alpha ?? 0;
  const nh3 = g.n_he3 ?? 0;
  const sum = (a: number, b: number) =>
    adjSpectrum.slice(a, b).reduce((s, v) => s + (v || 0), 0);
  const out: Record<string, number> = {
    electron: sum(0, ne),
    photon: sum(ne, ne + ng),
    proton: sum(ne + ng, ne + ng + nh),
  };
  if (neutrons) out.neutron = sum(ne + ng + nh, ne + ng + nh + nn);
  // Helium blocks exist only in multigroup schema-2 libraries.
  const hb = ne + ng + nh + nn;
  if (na > 0) out.alpha = sum(hb, hb + na);
  if (nh3 > 0) out.he3 = sum(hb + na, hb + na + nh3);
  // Deuteron / triton blocks exist only in multigroup schema-3 libraries.
  const db = hb + na + nh3;
  const nd = g.n_deuteron ?? 0;
  const nt = g.n_triton ?? 0;
  if (nd > 0) out.deuteron = sum(db, db + nd);
  if (nt > 0) out.triton = sum(db + nd, db + nd + nt);
  return out;
}
