// What a detector's `flux` array holds. A volume detector scores track length
// per volume, a fluence [/cm²]. A surface detector COUNTS the particles crossing
// it (both ways): no area is divided out, and it is not a fluence.

interface Tally {
  detector_type?: string;
  units?: { flux?: string } | null;
}

export function countsCrossings(d: Tally): boolean {
  return d.detector_type === "surface";
}

/// A surface crossed by ADJOINT histories collected their weight, which is
/// neither a flux nor a number of particles: nothing to show. `units` in
/// tally.json says so.
export function isAdjointWeight(d: Tally): boolean {
  return /^adjoint weight/.test(d.units?.flux ?? "");
}

/// Name, unit and tooltip of a detector's group-summed `flux`. `word` and
/// `perTime` come from the run's basis ("mission fluence", " over 5 years").
export function fluxTotalLabel(
  d: Tally,
  word: string,
  perTime: string,
): { text: string; title: string } {
  const basis = perTime === "/source" ? "per source particle" : "absolute in the environment's units";
  if (countsCrossings(d)) {
    return {
      text: `particles crossing the surface [count${perTime}]`,
      title:
        `Number of particles crossing the whole surface, summed over every energy group, ${basis}. ` +
        "Not divided by the area: not a flux or a fluence. In a surface-coupled run the particles that " +
        "enter are started just inside the surface, so these are the ones that leave.",
    };
  }
  return {
    text: `${word} [/cm²${perTime}]`,
    title: `Track-length flux summed over every energy group (the F4 analogue), ${basis}.`,
  };
}

/// Unit of a detector's dN/dE spectrum.
export function spectrumUnit(d: Tally, perTime: string): string {
  return countsCrossings(d) ? `crossings dN/dE [/MeV${perTime}]` : `dN/dE [/cm²/MeV${perTime}]`;
}
