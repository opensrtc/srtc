import { afterEach, describe, expect, it, vi } from "vitest";
import {
  buildStage,
  elapsed,
  NotBuiltError,
  parseNotBuilt,
  setMaterialGate,
  usedBy,
  withMaterialGate,
  type NotBuilt,
} from "./materialGate";

const refusal: NotBuilt = {
  code: "materials_not_built",
  error: "no physics data has been built for: Water, Liquid. Build it before running",
  missing: [
    { id: 11, name: "Water, Liquid", slug: "water_liquid", layers: ["pointwise"], reason: "not_built", used_by: ["tank"] },
  ],
  can_build: true,
  cannot_build_reason: null,
  command: "srtc data build-material --materials water_liquid",
};

afterEach(() => setMaterialGate(null));

describe("a run refused for want of physics data", () => {
  it("is told apart from other errors", () => {
    expect(parseNotBuilt(409, JSON.stringify(refusal))).toEqual(refusal);
    expect(parseNotBuilt(409, '{"error":"the library is stale"}')).toBeNull();
    expect(parseNotBuilt(422, JSON.stringify(refusal))).toBeNull();
    expect(parseNotBuilt(409, "<html>")).toBeNull();
  });

  it("is sent again once the material is built, as often as it takes", async () => {
    const send = vi
      .fn()
      .mockRejectedValueOnce(new NotBuiltError(refusal))
      .mockRejectedValueOnce(new NotBuiltError(refusal))
      .mockResolvedValue("job-1");
    const ask = vi.fn().mockResolvedValue(true);
    setMaterialGate(ask);
    await expect(withMaterialGate(send)).resolves.toBe("job-1");
    expect(send).toHaveBeenCalledTimes(3);
    expect(ask).toHaveBeenCalledWith(refusal);
  });

  it("does not run when the user declines", async () => {
    const send = vi.fn().mockRejectedValue(new NotBuiltError(refusal));
    setMaterialGate(async () => false);
    await expect(withMaterialGate(send)).rejects.toThrow("Not run: Water, Liquid has no physics data yet.");
    expect(send).toHaveBeenCalledTimes(1);
  });

  it("leaves other failures alone", async () => {
    const ask = vi.fn();
    setMaterialGate(ask);
    await expect(withMaterialGate(async () => Promise.reject(new Error("no spectrum")))).rejects.toThrow("no spectrum");
    expect(ask).not.toHaveBeenCalled();
  });
});

describe("what the dialog says", () => {
  it("shortens a long list of parts and names each once", () => {
    expect(usedBy(["lid", "lid", "wall"])).toBe("lid, wall");
    expect(usedBy(["a", "b", "c", "d", "e"])).toBe("a, b, c and 2 more");
  });
  it("follows the build through its log", () => {
    expect(buildStage("")).toContain("step 1 of 2");
    expect(buildStage("srtc: another build is writing /lib; waiting for it to finish")).toContain("waiting");
    expect(buildStage("build-material: process-run --materials x\nbuild-material: build-multigroup --materials x")).toContain("step 2 of 2");
  });
  it("counts minutes", () => {
    expect(elapsed(0)).toBe("0:00");
    expect(elapsed(605_400)).toBe("10:05");
  });
});
