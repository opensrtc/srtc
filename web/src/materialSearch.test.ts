import { describe, expect, it } from "vitest";
import type { MaterialEntry } from "./api";
import { searchMaterials } from "./materialSearch";

const mat = (id: number, name: string, prebuilt = true): MaterialEntry => ({
  id,
  name,
  slug: name.toLowerCase().replace(/[^a-z0-9]+/g, "-"),
  density_g_cm3: 1,
  prebuilt,
  adjoint_ready: prebuilt,
});

const materials = [
  mat(1, "Cadmium Zinc Telluride (CZT)"),
  mat(2, "Rubber, Silicon"),
  mat(3, "Silicon Carbide"),
  mat(4, "Silicon"),
  mat(5, "Zinc"),
  mat(6, "Zinc Oxide", false),
  mat(7, "Aluminum"),
];
const names = (q: string) => searchMaterials(materials, q).map((m) => m.name);

describe("searchMaterials", () => {
  it("puts the exact name first, then names starting with the text (#172)", () => {
    expect(names("silicon")).toEqual(["Silicon", "Silicon Carbide", "Rubber, Silicon"]);
    expect(names(" Zinc ")).toEqual(["Zinc", "Zinc Oxide", "Cadmium Zinc Telluride (CZT)"]);
  });

  it("finds an exact name the library does not hold before one it does", () => {
    const list = [mat(1, "Silicon Carbide"), mat(2, "Silicon", false)];
    expect(searchMaterials(list, "silicon")[0].name).toBe("Silicon");
  });

  it("keeps the old order without a search: in the library first, then by name", () => {
    expect(names("")).toEqual([
      "Aluminum",
      "Cadmium Zinc Telluride (CZT)",
      "Rubber, Silicon",
      "Silicon",
      "Silicon Carbide",
      "Zinc",
      "Zinc Oxide",
    ]);
  });
});
