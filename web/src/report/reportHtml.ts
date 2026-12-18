// The exported report file: the single-file template built into dist/report.html
// (vite.report.config.ts) with the report's JSON in place of its placeholder.
// Shared by File → Export HTML report and the Results tab, so both write the
// same file and the Results tab's preview is that file.
import type { ReportData } from "./ReportApp";

const PLACEHOLDER = '"__SRTC_REPORT_DATA__"';

let template: Promise<string> | null = null;

/** The built template, fetched once per page. */
export function reportTemplate(): Promise<string> {
  if (!template) {
    const url = new URL("report.html", window.location.href).toString();
    template = fetch(url)
      .then((r) => {
        if (!r.ok) throw new Error("report template missing — rebuild the frontend (npm run build)");
        return r.text();
      })
      .then((t) => {
        if (!t.includes(PLACEHOLDER))
          throw new Error("report template not built (run npm run build so dist/report.html is inlined)");
        return t;
      });
    // A failed fetch is not cached: the next export tries again.
    template.catch(() => {
      template = null;
    });
  }
  return template;
}

const round = (digits: number) => (v: number) => (Number.isFinite(v) && v !== 0 ? Number(v.toPrecision(digits)) : v);
const roundPos = round(5);
const roundNormal = round(3);

/** The scene as the report stores it: mesh vertices to 5 significant figures
 *  and normals to 3, which no one can see at report scale. The engine's float
 *  text is ~11 characters a number, and the meshes are nearly all of a report's
 *  size (a voxelized region is ~10⁵ vertices). */
export function compactScene<S>(scene: S): S {
  const regions = (scene as any)?.regions;
  if (!Array.isArray(regions)) return scene;
  return {
    ...(scene as any),
    regions: regions.map((r: any) =>
      r?.render?.type === "mesh"
        ? {
            ...r,
            render: {
              ...r.render,
              positions: Array.isArray(r.render.positions) ? r.render.positions.map(roundPos) : r.render.positions,
              normals: Array.isArray(r.render.normals) ? r.render.normals.map(roundNormal) : r.render.normals,
            },
          }
        : r,
    ),
  };
}

/** Put `data` into `tmpl`. `<` is escaped so no string in the data can close
 *  the script element it sits in. */
export function injectReport(tmpl: string, data: ReportData): string {
  const stored = data.scene ? { ...data, scene: compactScene(data.scene) } : data;
  const json = JSON.stringify(stored).replace(/</g, "\\u003c");
  // A function replacement: a "$&" or "$1" inside the JSON is text, not a pattern.
  return tmpl.replace(PLACEHOLDER, () => json);
}

export async function reportHtml(data: ReportData): Promise<string> {
  return injectReport(await reportTemplate(), data);
}

/** "srtc_report_2026-12-17-10-31-05.html", or with a tag before the time. */
export function reportFileName(tag?: string, when = new Date()): string {
  const stamp = when.toISOString().slice(0, 19).replace(/[:T]/g, "-");
  const safe = tag ? `${tag.replace(/[^A-Za-z0-9._-]+/g, "_").slice(0, 60)}_` : "";
  return `srtc_report_${safe}${stamp}.html`;
}

export function downloadHtml(html: string, name: string): void {
  const blob = new Blob([html], { type: "text/html" });
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob);
  a.download = name;
  document.body.appendChild(a);
  a.click();
  a.remove();
  // Revoked after the click has been handled, not synchronously.
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}
