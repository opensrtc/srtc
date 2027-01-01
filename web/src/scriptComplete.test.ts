import { describe, expect, it } from "vitest";
import {
  classOf,
  completionsAt,
  parameterNames,
  scriptScope,
  stringOffers,
  type ApiEntry,
  type PackageApi,
} from "./scriptComplete";

const fn = (sig: string, returns: string | null, kind: ApiEntry["kind"] = "function"): ApiEntry => ({
  kind,
  sig,
  returns,
  doc: "",
});

const api: PackageApi = {
  members: {
    Geometry: {
      kind: "class",
      sig: "(title: str | None = None)",
      returns: "Geometry",
      doc: "An ordered set of bodies and detectors.",
      members: {
        add: fn("(shape: Shape, material: str | int | None, name: str | None = None)", "Body", "method"),
        add_detectors: fn("(points, prefix: str = 'det')", "list[PointDetector]", "method"),
        world: { kind: "property", sig: "", returns: "Body | None", doc: "" },
      },
    },
    Body: { kind: "class", sig: "(shape)", returns: "Body", doc: "", members: { name: fn("", "str", "property") } },
    AdjointResult: {
      kind: "class",
      sig: "()",
      returns: "AdjointResult",
      doc: "",
      members: { dose: fn("(unit: str = 'rad')", "np.ndarray", "method") },
    },
    adjoint: fn("(geometry, sources, *, histories: int = 2000, seed: int = 1)", "AdjointResult"),
    points: { kind: "module", sig: "", returns: null, doc: "", members: { grid: fn("(lower, upper)", "np.ndarray") } },
  },
};

const labels = (before: string, code = before) => completionsAt(before, code, api)?.offers.map((o) => o.label);

describe("classOf", () => {
  it("reads a class out of a type text and nothing out of a container", () => {
    expect(classOf(api, "Body")).toBe(api.members.Body);
    expect(classOf(api, '"Body | None"')).toBe(api.members.Body);
    expect(classOf(api, "list[Body]")).toBeNull();
    expect(classOf(api, "np.ndarray")).toBeNull();
  });
});

describe("scriptScope", () => {
  it("follows imports, aliases and from-imports", () => {
    const scope = scriptScope("import srtc as s\nfrom srtc import Geometry as G, adjoint\nfrom srtc.points import grid\n", api);
    expect(scope.get("s")?.members).toBe(api.members);
    expect(scope.get("G")).toBe(api.members.Geometry);
    expect(scope.get("adjoint")).toBe(api.members.adjoint);
    expect(scope.get("grid")).toBe(api.members.points.members!.grid);
    expect(scope.has("srtc")).toBe(false);
  });

  it("types a variable from the call it was assigned from", () => {
    const scope = scriptScope(
      'import srtc\ngeo = srtc.Geometry("box")\nwalls = geo.add(shape, "aluminum")\nresult = srtc.adjoint(geo, env)\nw = geo.world\npts = geo.add_detectors(p)\n',
      api,
    );
    expect(scope.get("geo")).toBe(api.members.Geometry);
    expect(scope.get("walls")).toBe(api.members.Body);
    expect(scope.get("result")).toBe(api.members.AdjointResult);
    expect(scope.get("w")).toBe(api.members.Body);
    expect(scope.has("pts")).toBe(false);
  });

  it("forgets a name that is rebound to something it cannot follow", () => {
    const scope = scriptScope("import srtc\ngeo = srtc.Geometry()\ngeo = load_it()\n", api);
    expect(scope.has("geo")).toBe(false);
  });
});

describe("completionsAt", () => {
  it("lists the package after `srtc.` and a module's own names after it", () => {
    expect(labels("import srtc\nsrtc.")).toEqual(["adjoint", "AdjointResult", "Body", "Geometry", "points"]);
    expect(labels("import srtc\nsrtc.points.gr")).toEqual(["grid"]);
  });

  it("lists a variable's methods, replacing only what was typed after the dot", () => {
    const code = "import srtc\ngeo = srtc.Geometry()\ngeo.ad";
    const got = completionsAt(code, code, api)!;
    expect(got.replace).toBe(2);
    expect(got.offers.map((o) => o.label)).toEqual(["add", "add_detectors", "world"]);
    expect(got.offers[0].detail).toContain("shape: Shape");
    expect(got.offers[0].info).toContain("-> Body");
  });

  it("goes through a property to its class", () => {
    expect(labels("import srtc\ngeo = srtc.Geometry()\ngeo.world.")).toEqual(["name"]);
  });

  it("offers nothing after a name it knows nothing about", () => {
    expect(labels("import numpy as np\nnp.")).toBeUndefined();
  });

  it("offers a call's keyword arguments, less those already given", () => {
    const code = "import srtc\nr = srtc.adjoint(geo, env, seed=3, ";
    expect(labels(code)).toEqual(["geometry=", "sources=", "histories="]);
    expect(labels('import srtc\nr = srtc.adjoint(geo, env, histories=srtc.')).toContain("Geometry");
  });

  it("offers the script's own package names for a bare word", () => {
    const code = "import srtc\ngeo = srtc.Geometry()\nprint(g";
    expect(labels(code)).toEqual(["srtc", "geo"]);
  });
});

describe("parameterNames", () => {
  it("splits on top-level commas only", () => {
    expect(parameterNames("(a, b: tuple[int, int] = (1, 2), *, c: str = 'x, y', **kw)")).toEqual(["a", "b", "c"]);
    expect(parameterNames("()")).toEqual([]);
  });
});

describe("stringOffers", () => {
  const names = {
    materials: [{ slug: "aluminum", name: "Aluminum" }],
    detectors: ["chip_1"],
    parts: ["walls", "chip_1"],
  };

  it("offers the session's names once each, detectors first", () => {
    expect(stringOffers("a", "geo.add(box, ", names)?.offers.map((o) => o.label)).toEqual(["chip_1", "walls", "aluminum"]);
  });

  it("offers the server's variables inside os.environ", () => {
    expect(stringOffers("", "deck = os.environ[", names)?.offers[0].label).toBe("SRTC_VIEWER_DECK");
    expect(stringOffers("SR", "os.environ.get(", names)?.replace).toBe(2);
  });

  it("stays out of the way in an empty string, a path or a sentence", () => {
    expect(stringOffers("", "print(", names)).toBeNull();
    expect(stringOffers("out/dose", "open(", names)).toBeNull();
    expect(stringOffers("dose is", "print(", names)).toBeNull();
  });
});
