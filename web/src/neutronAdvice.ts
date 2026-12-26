// Whether the shielding round the scored points is thick enough for neutrons to
// matter, for the dialog shown before an adjoint run.
//
// The same limits as the engine's `src/mc3d/neutron_advice.rs`, which writes the
// warnings that stay with a result; keep the two in step. The thickness is the
// 10th percentile over directions: dose comes in through the thin side, so a
// detector with an open side does not need neutrons however thick the rest is.

export const MAY_MATTER_G_CM2 = 20;
export const RECOMMENDED_G_CM2 = 50;

/** The same for a run that also scores displacement damage. */
export const DAMAGE_G_CM2 = 5;

export type NeutronLevel = "none" | "may_matter" | "recommended";

/** One scored point: a detector, or the middle of a scoring volume. */
export interface ShieldedPoint {
  name: string;
  /** 10th percentile of g/cm² over directions. */
  thin: number;
}

export function neutronLevel(thin: number): NeutronLevel {
  if (thin >= RECOMMENDED_G_CM2) return "recommended";
  if (thin >= MAY_MATTER_G_CM2) return "may_matter";
  return "none";
}

/** The dialog's message for a set of scored points; null when all are thin.
 *  `damage`: the run also scores displacement damage. */
export function neutronAdvice(
  points: ShieldedPoint[],
  damage = false,
): { level: NeutronLevel; text: string } | null {
  if (damage && points.some((p) => p.thin >= DAMAGE_G_CM2))
    return {
      level: "recommended",
      text:
        `This run scores displacement damage behind more than ${DAMAGE_G_CM2} g/cm². Neutrons made in the ` +
        `shield do about 10% of the damage behind 8 g/cm² of aluminium, 40% behind 27 and 75% behind 54: ` +
        `including them is recommended.`,
    };
  const over = points.filter((p) => p.thin >= MAY_MATTER_G_CM2);
  if (over.length === 0) return null;
  const strong = over.filter((p) => p.thin >= RECOMMENDED_G_CM2);
  const count = (n: number, limit: number) =>
    points.length === 1
      ? `${points[0].name} is behind more than ${limit} g/cm²`
      : `${n} of ${points.length} detectors ${n === 1 ? "is" : "are"} behind more than ${limit} g/cm²`;
  if (strong.length > 0)
    return {
      level: "recommended",
      text:
        `${count(strong.length, RECOMMENDED_G_CM2)}. Neutrons probably carry 1–13% of the dose ` +
        `there (10–20% behind 100 g/cm²), the more the harder the environment: including them is recommended.`,
    };
  return {
    level: "may_matter",
    text: `${count(over.length, MAY_MATTER_G_CM2)}. Neutrons may carry up to about 5% of the dose there.`,
  };
}

/** Whether a run makes any neutrons to include: only SRTC's own adjoint with a
 *  proton environment does. */
export function neutronsApply(species: string[], engine: "srtc" | "geant4"): boolean {
  return engine === "srtc" && species.includes("proton");
}
