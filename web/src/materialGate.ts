// Runs refused because a material has no physics data (409 `materials_not_built`).
//
// Every run request goes through `postRun`. When the server refuses one for this,
// the gate asks the user (MaterialGate.tsx draws the dialog), and if the material
// gets built the SAME request is sent again. The tabs need not know: no way of
// starting a run can skip it, and the server decides what is missing.

export interface MissingMaterial {
  id: number;
  name: string;
  slug: string;
  layers: string[];
  /** "changed": the library's data was built for another density or composition. */
  reason: "not_built" | "changed";
  /** Parts made of it, or "detector". */
  used_by: string[];
}

export interface NotBuilt {
  code: "materials_not_built";
  error: string;
  missing: MissingMaterial[];
  can_build: boolean;
  cannot_build_reason: string | null;
  /** What to type on a machine that can build it. */
  command: string;
}

/** A refused run, with what it needs. */
export class NotBuiltError extends Error {
  constructor(readonly info: NotBuilt) {
    super(info.error);
  }
}

/** The body of an error response as a `NotBuilt`, or null for any other error. */
export function parseNotBuilt(status: number, text: string): NotBuilt | null {
  if (status !== 409) return null;
  try {
    const b = JSON.parse(text);
    return b?.code === "materials_not_built" && Array.isArray(b.missing) ? (b as NotBuilt) : null;
  } catch {
    return null;
  }
}

/** Asks the user; true once the materials are built and the run should go ahead. */
export type Gate = (info: NotBuilt) => Promise<boolean>;

let gate: Gate | null = null;

/** Set by the mounted dialog; null takes it away. */
export function setMaterialGate(g: Gate | null) {
  gate = g;
}

/** Send a run request, letting the user build what it lacks and sending it again. */
export async function withMaterialGate<T>(send: () => Promise<T>): Promise<T> {
  for (;;) {
    try {
      return await send();
    } catch (e) {
      if (!(e instanceof NotBuiltError) || !gate) throw e;
      if (!(await gate(e.info))) {
        const names = e.info.missing.map((m) => m.name).join(", ");
        throw new Error(`Not run: ${names} ${e.info.missing.length > 1 ? "have" : "has"} no physics data yet.`);
      }
    }
  }
}

/** "wall, lid and 3 more" */
export function usedBy(parts: string[], shown = 3): string {
  const unique = [...new Set(parts)];
  const head = unique.slice(0, shown).join(", ");
  return unique.length > shown ? `${head} and ${unique.length - shown} more` : head;
}

/** Which of the two halves of the build the log has reached. */
export function buildStage(log: string): string {
  if (/build-multigroup: wrote/.test(log)) return "finishing";
  if (/build-material: build-multigroup/.test(log)) return "step 2 of 2: tables for the 3D engines";
  if (/another build is writing/.test(log) && !/build-material: process-run/.test(log)) {
    return "waiting for another build to finish";
  }
  return "step 1 of 2: reaction and stopping tables";
}

export function elapsed(ms: number): string {
  const s = Math.max(0, Math.floor(ms / 1000));
  return `${Math.floor(s / 60)}:${String(s % 60).padStart(2, "0")}`;
}

/** What is missing from a material with these elements. */
export function noProtonText(symbols: string[]): string {
  return (
    `There is no proton reaction data for ${symbols.join(", ")}: protons slow down in it, but their nuclear ` +
    `reactions on ${symbols.length > 1 ? "these elements are" : "this element are"} left out. That matters most in thick parts made mainly of ${
      symbols.length > 1 ? "them" : "it"
    }.`
  );
}
