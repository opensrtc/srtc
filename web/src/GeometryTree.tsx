import { useRef } from "react";
import type { DetectorView, MaterialEntry, RegionView } from "./api";
import type { RenderMode } from "./ShapeContextMenu";
import { NumField } from "./NumField";
import { MaterialSelect } from "./MaterialSelect";

export interface DeckCellsPanel {
  cells: RegionView[];
  selectedId: number | null;
  onSelect: (id: number) => void;
}

// Visibility + stats controls surfaced in the tree, so a hidden shape/cell can always be
// shown again (a hidden region can't be clicked in the 3D viewport).
export interface RegionVisPanel {
  /// Scene region for a tree shape node id (undefined until the scene loads).
  regionForNode: (nodeId: string) => RegionView | undefined;
  mode: (regionId: number) => RenderMode;
  onToggleHidden: (regionId: number) => void;
  /// Select the region and open its stats/render popup.
  onShowStats: (region: RegionView) => void;
}

// Small "show/hide" + "stats" control pair for a region row in the tree.
function VisButtons({ region, vis }: { region: RegionView; vis: RegionVisPanel }) {
  const hidden = vis.mode(region.id) === "hidden";
  return (
    <>
      <button
        className="mini"
        title={hidden ? "show in viewport" : "hide in viewport"}
        onClick={() => vis.onToggleHidden(region.id)}
      >
        {hidden ? "◌" : "◉"}
      </button>
      <button className="mini" title="stats & render options" onClick={() => vis.onShowStats(region)}>
        ⓘ
      </button>
    </>
  );
}

export interface DetectorPanel {
  detectors: DetectorView[];
  userCount: number;
  selectedId: number | null;
  onSelect: (id: number) => void;
  onAddDetector: () => void;
  onRemoveDetector: (userIdx: number) => void;
  onEditDetector: (userIdx: number, pos: { x: number; y: number; z: number }) => void;
  onNameDetector: (userIdx: number, name: string) => void;
  onGroupDetector: (userIdx: number, groupId: string | undefined) => void;
  /// Relative user-detector data (coords are relative to `group` when nested).
  userData: { x: number; y: number; z: number; name?: string; group?: string }[];
  groups: { id: string; name: string }[];
  /// Shapes (parts), selectable as an alternate attach target alongside groups —
  /// a STEP part's position tracks the CAD assembly's own placement, so a
  /// detector attached to one follows it if the part is later moved.
  parts: { id: string; name: string }[];
  materials: MaterialEntry[];
  assigned: Record<number, { id: number; name: string }>;
  onAssign: (detId: number, materialId: number) => void;
  onNewMaterial?: (assign: (m: MaterialEntry) => void) => void;
  /// Standalone detector-list CSV (name, material, x, y, z) — independent of
  /// the full project save/load.
  onExportCsv: () => void;
  onImportCsv: (file: File) => void;
  /// A geometry rebuild triggered by an earlier edit is in flight — grey out
  /// the editors so the user doesn't edit from a stale baseline.
  busy?: boolean;
}


// Read-only listing of the cells parsed from the loaded input deck, so the tree
// reflects the whole geometry (not just GUI-authored shapes). Click to select in 3D.
export function DeckCellsSection({ panel, vis }: { panel: DeckCellsPanel; vis?: RegionVisPanel }) {
  if (panel.cells.length === 0) return null;
  return (
    <div className="detsection">
      <div className="popup-section">deck geometry</div>
      {panel.cells.map((c) => {
        const sel = panel.selectedId === c.id;
        const hidden = vis ? vis.mode(c.id) === "hidden" : false;
        return (
          <div
            className={`treeitem det${sel ? " selected" : ""}${hidden ? " hidden-region" : ""}`}
            key={c.id}
          >
            <span
              className="treelabel"
              onClick={() => panel.onSelect(c.id)}
              title="select this deck cell"
            >
              ▧ {c.name} <span className="k">({c.is_void ? "void" : c.material_name})</span>
            </span>
            {vis && <VisButtons region={c} vis={vis} />}
          </div>
        );
      })}
    </div>
  );
}

export function DetectorsSection({ panel }: { panel: DetectorPanel }) {
  const total = panel.detectors.length;
  const firstUser = total - panel.userCount; // detectors at/after this index are GUI-added
  const csvFileRef = useRef<HTMLInputElement>(null);
  return (
    <div className="detsection">
      <div className="collapsible-head" style={{ justifyContent: "space-between" }}>
        <span className="popup-section" style={{ margin: 0 }}>
          detectors
        </span>
        <div className="row" style={{ gap: 4 }}>
          <button
            className="mini"
            title="export the detector list as name,material,x,y,z CSV"
            disabled={panel.userCount === 0 || panel.busy}
            onClick={panel.onExportCsv}
          >
            ⇩ CSV
          </button>
          <button
            className="mini"
            title="import a detector list CSV (name,material,x,y,z) — replaces the current list"
            disabled={panel.busy}
            onClick={() => csvFileRef.current?.click()}
          >
            ⇧ CSV
          </button>
          <input
            ref={csvFileRef}
            type="file"
            accept=".csv,text/csv"
            style={{ display: "none" }}
            onChange={(e) => {
              const file = e.target.files?.[0];
              e.target.value = "";
              if (file) panel.onImportCsv(file);
            }}
          />
          <button className="mini" title="add a point detector" disabled={panel.busy} onClick={panel.onAddDetector}>
            + add
          </button>
        </div>
      </div>
      {total === 0 && <div className="treeempty">none — add a point detector</div>}
      {panel.detectors.map((d, di) => {
        const sel = panel.selectedId === d.id;
        const mat = panel.assigned[d.id];
        const userIdx = di - firstUser;
        const isUser = userIdx >= 0;
        return (
          <div key={d.id}>
            <div className={sel ? "treeitem det selected" : "treeitem det"}>
              <span
                className="treelabel"
                onClick={() => panel.onSelect(d.id)}
                title="select detector"
              >
                ★ {d.name} <span className="k">({d.kind})</span>
              </span>
              <MaterialSelect
                materials={panel.materials}
                value={mat?.id}
                onSelect={(m) => panel.onAssign(d.id, m.id)}
                title="dose-response material"
                placeholder={mat ? mat.name : "response…"}
                onNew={panel.onNewMaterial}
                disabled={panel.busy}
              />
              {isUser && (
                <button
                  className="rm"
                  title="remove detector"
                  disabled={panel.busy}
                  onClick={() => panel.onRemoveDetector(userIdx)}
                >
                  ✕
                </button>
              )}
            </div>
            {isUser &&
              (() => {
                const ud = panel.userData[userIdx];
                if (!ud) return null;
                const rel: [number, number, number] = [ud.x, ud.y, ud.z];
                return (
                  <>
                    <div className="grouptranslate">
                      <span className="k" style={{ flex: 1 }}>
                        name
                        <input
                          type="text"
                          defaultValue={ud.name ?? ""}
                          placeholder={d.name}
                          disabled={panel.busy}
                          onBlur={(e) => panel.onNameDetector(userIdx, e.target.value)}
                        />
                      </span>
                      <span className="k">
                        attach to
                        <select
                          value={ud.group ?? ""}
                          title="attach to a group or a part — the detector moves to (target + these x/y/z); fine-tune the mount point by editing x/y/z"
                          disabled={panel.busy}
                          onChange={(e) => panel.onGroupDetector(userIdx, e.target.value || undefined)}
                        >
                          <option value="">— none —</option>
                          {panel.groups.filter((g) => g.id !== "root").length > 0 && (
                            <optgroup label="Groups">
                              {panel.groups
                                .filter((g) => g.id !== "root")
                                .map((g) => (
                                  <option key={g.id} value={g.id}>
                                    {g.name}
                                  </option>
                                ))}
                            </optgroup>
                          )}
                          {panel.parts.length > 0 && (
                            <optgroup label="Parts">
                              {panel.parts.map((p) => (
                                <option key={p.id} value={p.id}>
                                  {p.name}
                                </option>
                              ))}
                            </optgroup>
                          )}
                        </select>
                      </span>
                    </div>
                    <div className="grouptranslate">
                      {(["x", "y", "z"] as const).map((axis, ai) => (
                        <span key={axis} className="k">
                          {axis}
                          <NumField
                            value={rel[ai]}
                            disabled={panel.busy}
                            onCommit={(v) => {
                              const next = [...rel] as [number, number, number];
                              next[ai] = v;
                              panel.onEditDetector(userIdx, { x: next[0], y: next[1], z: next[2] });
                            }}
                          />
                        </span>
                      ))}
                    </div>
                    {ud.group && (
                      <div className="rayhint" style={{ fontSize: 11, marginTop: -2 }}>
                        coords relative to “
                        {panel.groups.find((g) => g.id === ud.group)?.name ??
                          panel.parts.find((p) => p.id === ud.group)?.name}
                        ”
                      </div>
                    )}
                  </>
                );
              })()}
          </div>
        );
      })}
    </div>
  );
}
