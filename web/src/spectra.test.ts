import { describe, expect, it } from "vitest";
import { fluxBySpecies } from "./spectra";

// e:2 γ:1 p:1 n:1 α:1 ³He:1 — the multigroup schema-2 order (helium after
// the neutron block). A schema-1 tally has no n_alpha / n_he3 keys.
const groups = {
  energy_mev: [1, 2, 3, 4, 5, 6, 7],
  width_mev: [1, 1, 1, 1, 1, 1, 1],
  n_electron: 2,
  n_photon: 1,
  n_hadron: 1,
  n_neutron: 1,
  n_alpha: 1,
  n_he3: 1,
};

describe("fluxBySpecies", () => {
  it("splits the helium blocks out after the neutron block", () => {
    const out = fluxBySpecies([1, 1, 2, 3, 4, 5, 6], groups);
    const by = Object.fromEntries(out.map((s) => [s.label, s.value]));
    expect(by.proton).toEqual([3]);
    expect(by.neutron).toEqual([4]);
    expect(by.alpha).toEqual([5]);
    expect(by.he3).toEqual([6]);
  });

  it("splits the deuteron and triton blocks out after ³He (schema 3)", () => {
    const g3 = {
      ...groups,
      energy_mev: [1, 2, 3, 4, 5, 6, 7, 8, 9],
      width_mev: [1, 1, 1, 1, 1, 1, 1, 1, 1],
      n_deuteron: 1,
      n_triton: 1,
    };
    const out = fluxBySpecies([1, 1, 2, 3, 4, 5, 6, 7, 8], g3);
    const by = Object.fromEntries(out.map((s) => [s.label, s.value]));
    expect(by.he3).toEqual([6]);
    expect(by.deuteron).toEqual([7]);
    expect(by.triton).toEqual([8]);
  });

  it("reads a schema-1 tally (no helium keys) as before", () => {
    const { n_alpha: _a, n_he3: _h, ...old } = groups;
    const out = fluxBySpecies([1, 1, 2, 3, 4], { ...old, energy_mev: [1, 2, 3, 4, 5] });
    expect(out.map((s) => s.label)).toEqual(["electron", "photon", "proton", "neutron"]);
  });
});
