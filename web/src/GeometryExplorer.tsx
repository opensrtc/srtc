// File-explorer style geometry tree (rc-tree): assemblies / sub-assemblies as
// folders, base geometries (CSG shapes, STEP parts) as leaves. Supports rename,
// drag-reparent, per-node visibility, and BULK edits on a whole sub-assembly
// (material / visibility / color), plus coordinate edits that move all children.
import Tree from "rc-tree";
import "rc-tree/assets/index.css";
import type { DataNode } from "rc-tree/lib/interface";
import { useMemo, useRef, useState } from "react";
import type { MaterialEntry, RegionView, UserShape } from "./api";
import type { DeckCellsPanel } from "./GeometryTree";
import type { RenderMode } from "./ShapeContextMenu";
import { ancestorOffset, GroupNode, shapePosition, sub3, subtreeShapeIds, TreeNode, V3 } from "./tree";
import { NumField } from "./NumField";
import { MaterialSelect } from "./MaterialSelect";
import {
  clickSelection,
  filterIsEmpty,
  isNonConforming,
  materialsInUse,
  OUTCOME_HINT,
  textMatcher,
  EMPTY_FILTER,
  type PartFilter,
  type PartRow,
} from "./partFilter";
import { isUnassigned, pickerValue } from "./voidMaterial";

/// Finding and acting on parts as a SET: the filter bar and the multi-selection.
/// Every action takes the shape-node ids it applies to and is one tree edit, so
/// a material change on 300 parts is one scene rebuild.
export interface ExplorerParts {
  rows: PartRow[];
  filter: PartFilter;
  onFilter: (f: PartFilter) => void;
  /// Ids the filter matches, in tree order (every part when the filter is empty).
  matched: string[];
  selection: ReadonlySet<string>;
  onSelection: (next: Set<string>) => void;
  /// 3D clicks reach only the parts the filter matches.
  pickMatchingOnly: boolean;
  onPickMatchingOnly: (on: boolean) => void;
  onMaterial: (ids: string[], materialId: number) => void;
  onHidden: (ids: string[], hidden: boolean) => void;
  /// Show these and hide every other part.
  onIsolate: (ids: string[]) => void;
  onTint: (ids: string[], color: string | null) => void;
  onRemove: (ids: string[]) => void;
  onToFolder: (ids: string[], name: string) => void;
}

export interface ExplorerBulkOps {
  /// Assign a material to every shape under the node.
  onBulkMaterial: (nodeId: string, materialId: number) => void;
  /// Show / hide every shape under the node.
  onBulkVisibility: (nodeId: string, hidden: boolean) => void;
  /// Tint every shape under the node (null = back to material color).
  onBulkColor: (nodeId: string, color: string | null) => void;
}

export interface ExplorerOps {
  selectedGroupId: string;
  onSelectGroup: (id: string) => void;
  onSelectShapeRegion: (regionId: number) => void;
  onAddGroup: (parentId: string) => void;
  onRemove: (id: string) => void;
  onRename: (id: string, name: string) => void;
  onTranslate: (id: string, t: [number, number, number]) => void;
  onShapePos: (id: string, p: [number, number, number]) => void;
  /// Replace a CSG shape with an edited version (dimensions / rotation / wall).
  onEditShape: (id: string, next: UserShape) => void;
  onMove: (id: string, targetGroupId: string) => void;
  /// Right-click on a tree node → open the shared geometry context menu (owned by
  /// App, which also opens it from the 3D viewport, so both give the same actions).
  onOpenMenu: (nodeId: string, x: number, y: number) => void;
}

export interface ExplorerVis {
  regionForNode: (nodeId: string) => RegionView | undefined;
  mode: (regionId: number) => RenderMode;
  onToggleHidden: (regionId: number) => void;
  onShowStats: (region: RegionView) => void;
}

interface Props {
  root: GroupNode;
  ops: ExplorerOps;
  bulk: ExplorerBulkOps;
  vis: ExplorerVis;
  parts: ExplorerParts;
  materials: MaterialEntry[];
  onNewMaterial?: (assign: (m: MaterialEntry) => void) => void;
  /// Cells parsed from the loaded deck text — shown as read-only leaves in a
  /// "deck geometry" folder under the model root (they live in the deck, so no
  /// rename/move; click opens the region popup for visibility/material).
  deck?: DeckCellsPanel;
  /// A geometry rebuild triggered by an earlier edit is in flight — grey out
  /// the position and dimension editors so the user doesn't edit from a stale
  /// baseline (a mesh_part's true position hasn't caught up yet). Material,
  /// tint and visibility stay live: they do not read the scene back.
  busy?: boolean;
}


function shapeGlyph(node: Extract<TreeNode, { kind: "shape" }>): string {
  return node.shape.kind === "mesh_part" ? "⬙" : "◆";
}

export function shapeTitle(node: Extract<TreeNode, { kind: "shape" }>): string {
  const s = node.shape;
  if (s.name) return s.name;
  if (s.kind === "mesh_part") return `STEP ${s.part ?? "part"}`;
  if (s.kind === "box") return `Box ${s.size.join("×")}`;
  if (s.kind === "sphere") return `Sphere r${s.radius}`;
  return `Cyl r${s.radius}`;
}

// Whole-subtree visibility state: "shown" | "hidden" | "mixed" (for the eye icon).
export function subtreeVisState(root: GroupNode, id: string, vis: ExplorerVis): "shown" | "hidden" | "mixed" {
  const ids = subtreeShapeIds(root, id);
  let shown = 0;
  let hidden = 0;
  for (const nid of ids) {
    const r = vis.regionForNode(nid);
    if (!r) continue;
    if (vis.mode(r.id) === "hidden") hidden += 1;
    else shown += 1;
  }
  if (hidden === 0) return "shown";
  if (shown === 0) return "hidden";
  return "mixed";
}

export function GeometryExplorer({ root, ops, bulk, vis, parts, materials, onNewMaterial, deck, busy }: Props) {
  const [expanded, setExpanded] = useState<string[]>(["root", "deck-root"]);
  const filtering = !filterIsEmpty(parts.filter);
  const matchedSet = useMemo(() => new Set(parts.matched), [parts.matched]);
  const rowById = useMemo(() => new Map(parts.rows.map((r) => [r.id, r])), [parts.rows]);
  // Row a shift-click extends from.
  const anchor = useRef<string | null>(null);

  // GroupNode tree → rc-tree data. Titles carry the icon, label, material tag
  // and the eye toggle so the row reads like a CAD part navigator.
  const { treeData, nodeIndex, groupKeys } = useMemo(() => {
    const index = new Map<string, TreeNode>();
    const groupKeys: string[] = [];
    const conv = (n: TreeNode): DataNode | null => {
      index.set(n.id, n);
      if (n.kind === "shape") {
        if (filtering && !matchedSet.has(n.id)) return null;
        const region = vis.regionForNode(n.id);
        const hidden = region ? vis.mode(region.id) === "hidden" : false;
        const info = rowById.get(n.id)?.info ?? null;
        return {
          key: n.id,
          isLeaf: true,
          title: (
            <span className={`xrow${hidden ? " xhidden" : ""}`}>
              <span className="xico">{shapeGlyph(n)}</span>
              <span className="xlabel" onDoubleClick={() => promptRename(ops, n.id, n.shape.name ?? "")}>
                {shapeTitle(n)}
              </span>
              {info && isNonConforming(info.outcome) && (
                <span
                  className={`outcome outcome-${info.outcome}`}
                  title={`CAD import: ${info.outcome} — ${OUTCOME_HINT[info.outcome]}${
                    info.warnings.length ? "\n" + info.warnings.join("\n") : ""
                  }`}
                >
                  {info.outcome === "failed" ? "✕" : "▲"}
                </span>
              )}
              <span
                className={`xtag${isUnassigned(n.shape) ? " xtag-unassigned" : ""}`}
                title={isUnassigned(n.shape) ? "no material assigned" : n.shape.void ? "empty space" : undefined}
              >
                {isUnassigned(n.shape) ? "none" : n.shape.void ? "void" : `m${n.shape.material_id}`}
              </span>
              {region && (
                <button
                  className="xeye"
                  title={hidden ? "show" : "hide"}
                  onClick={(e) => {
                    e.stopPropagation();
                    vis.onToggleHidden(region.id);
                  }}
                >
                  {hidden ? "◌" : "◉"}
                </button>
              )}
            </span>
          ),
        };
      }
      const children = n.children.map(conv).filter((c): c is DataNode => c !== null);
      // While filtering, a folder with no matching part is noise.
      if (filtering && children.length === 0 && n.id !== "root") return null;
      groupKeys.push(n.id);
      const st = subtreeVisState(root, n.id, vis);
      return {
        key: n.id,
        isLeaf: false,
        title: (
          <span className={`xrow${st === "hidden" ? " xhidden" : ""}`}>
            <span className="xico xfolder">🗀</span>
            <span className="xlabel" onDoubleClick={() => promptRename(ops, n.id, n.name)}>
              {n.name}
            </span>
            <span className="xtag">{subtreeShapeIds(root, n.id).length}</span>
            <button
              className="xeye"
              title={st === "hidden" ? "show all" : "hide all"}
              onClick={(e) => {
                e.stopPropagation();
                bulk.onBulkVisibility(n.id, st !== "hidden");
              }}
            >
              {st === "hidden" ? "◌" : st === "mixed" ? "◍" : "◉"}
            </button>
          </span>
        ),
        children,
      };
    };
    const rootNode = conv(root) as DataNode;
    if (!filtering && deck && deck.cells.length > 0) {
      const deckLeaves: DataNode[] = deck.cells.map((r) => {
        const hidden = vis.mode(r.id) === "hidden";
        return {
          key: `deck-cell-${r.id}`,
          isLeaf: true,
          title: (
            <span className={`xrow${hidden ? " xhidden" : ""}`}>
              <span className="xico">▤</span>
              <span className="xlabel" title="defined by the loaded deck (read-only geometry)">
                {r.cell !== null ? `cell ${r.cell}` : r.name}
              </span>
              <span className="xtag">{r.material_id ? `m${r.material_id}` : "void"}</span>
              <button
                className="xeye"
                title={hidden ? "show" : "hide"}
                onClick={(e) => {
                  e.stopPropagation();
                  vis.onToggleHidden(r.id);
                }}
              >
                {hidden ? "◌" : "◉"}
              </button>
            </span>
          ),
        };
      });
      rootNode.children = [
        {
          key: "deck-root",
          isLeaf: false,
          title: (
            <span className="xrow">
              <span className="xico xfolder">🗀</span>
              <span className="xlabel" title="cells from the loaded deck file">
                deck geometry
              </span>
              <span className="xtag">{deck.cells.length}</span>
            </span>
          ),
          children: deckLeaves,
        },
        ...(rootNode.children ?? []),
      ];
    }
    return { treeData: [rootNode], nodeIndex: index, groupKeys };
  }, [root, vis, bulk, ops, deck, filtering, matchedSet, rowById]);

  const selected = nodeIndex.get(ops.selectedGroupId) ?? null;
  const selIds = useMemo(
    () => parts.rows.filter((r) => parts.selection.has(r.id)).map((r) => r.id),
    [parts.rows, parts.selection],
  );

  return (
    <div className="explorer">
      <div className="explorer-head">
        <span className="popup-section" style={{ margin: 0 }}>
          part navigator
        </span>
        {busy && <span className="xbusy" title="the 3D scene is being rebuilt from the latest edit">building scene…</span>}
        <button className="mini" title="add sub-assembly under selection" onClick={() => ops.onAddGroup(ops.selectedGroupId)}>
          ＋ assembly
        </button>
      </div>
      <PartFilterBar parts={parts} materials={materials} filtering={filtering} />
      <Tree
        treeData={treeData}
        virtual
        height={Math.min(420, Math.max(160, window.innerHeight - 420))}
        itemHeight={24}
        draggable={(n) => n.key !== "root" && nodeIndex.has(String(n.key))}
        expandedKeys={filtering ? groupKeys : expanded}
        onExpand={(keys) => {
          if (!filtering) setExpanded(keys.map(String));
        }}
        multiple
        selectedKeys={parts.selection.size > 0 ? [...parts.selection] : [ops.selectedGroupId]}
        onSelect={(_, info) => {
          const id = String(info.node.key);
          const ev = info.nativeEvent as MouseEvent;
          const mods = { toggle: ev.ctrlKey || ev.metaKey, range: ev.shiftKey };
          if (id.startsWith("deck-cell-") && deck) {
            deck.onSelect(Number(id.slice("deck-cell-".length)));
            return;
          }
          const n = nodeIndex.get(id);
          if (!n) return;
          if (n.kind === "group") {
            // A folder with ctrl/shift adds (or removes) everything in it.
            if (mods.toggle || mods.range) {
              const ids = subtreeShapeIds(root, id).filter((x) => !filtering || matchedSet.has(x));
              const next = new Set(parts.selection);
              const allIn = ids.length > 0 && ids.every((x) => next.has(x));
              for (const x of ids) allIn ? next.delete(x) : next.add(x);
              parts.onSelection(next);
              return;
            }
            parts.onSelection(new Set());
            ops.onSelectGroup(id);
          } else {
            parts.onSelection(clickSelection(parts.selection, id, mods, parts.matched, anchor.current));
            if (!mods.range) anchor.current = id;
            ops.onSelectGroup(id);
            const region = vis.regionForNode(id);
            if (region) ops.onSelectShapeRegion(region.id);
          }
        }}
        onRightClick={({ event, node }) => {
          event.preventDefault();
          const id = String(node.key);
          if (id.startsWith("deck-cell-") && deck) {
            deck.onSelect(Number(id.slice("deck-cell-".length)));
            return;
          }
          if (!nodeIndex.has(id)) return;
          ops.onOpenMenu(id, (event as React.MouseEvent).clientX, (event as React.MouseEvent).clientY);
        }}
        onDrop={(info) => {
          const src = String(info.dragNode.key);
          const rawTarget = String(info.node.key);
          if (!nodeIndex.has(src) || rawTarget.startsWith("deck-")) return;
          const tn = nodeIndex.get(rawTarget);
          if (!tn) return;
          // Dropping ON a folder nests into it; dropping on/between leaves moves
          // into the leaf's parent folder (rc-tree reports the leaf as target).
          const target =
            tn.kind === "group" && !info.dropToGap ? rawTarget : parentOf(root, rawTarget) ?? "root";
          ops.onMove(src, target);
        }}
        switcherIcon={(p) =>
          p.isLeaf ? <span className="xsw" /> : <span className="xsw">{p.expanded ? "▾" : "▸"}</span>
        }
      />

      {selIds.length > 1 && (
        <SelectionActions ids={selIds} parts={parts} materials={materials} onNewMaterial={onNewMaterial} />
      )}

      {selected && selIds.length <= 1 && (
        <NodeProperties onNewMaterial={onNewMaterial}
          root={root}
          node={selected}
          ops={ops}
          bulk={bulk}
          vis={vis}
          materials={materials}
          busy={busy}
        />
      )}

    </div>
  );
}

// The navigator's filter: name, material, CAD import state, visibility. The
// tree below shows only what matches; "select" turns the match into a selection.
function PartFilterBar({
  parts,
  materials,
  filtering,
}: {
  parts: ExplorerParts;
  materials: MaterialEntry[];
  filtering: boolean;
}) {
  const f = parts.filter;
  const set = (patch: Partial<PartFilter>) => parts.onFilter({ ...f, ...patch });
  const inUse = useMemo(() => materialsInUse(parts.rows), [parts.rows]);
  const nIssues = useMemo(
    () => parts.rows.filter((r) => r.info && isNonConforming(r.info.outcome)).length,
    [parts.rows],
  );
  const hasCad = parts.rows.some((r) => r.shape.kind === "mesh_part");
  const rxError = textMatcher(f.text).error;
  if (parts.rows.length === 0) return null;
  const matName = (id: number) => materials.find((m) => m.id === id)?.name ?? `material ${id}`;
  return (
    <div className="xfilter">
      <div className="xfilter-row">
        <input
          className={`xfilter-text${rxError ? " numfield-invalid" : ""}`}
          type="search"
          placeholder="find parts: name contains… or /regex/"
          title={
            rxError
              ? `not a valid regular expression: ${rxError}`
              : "Matches the part name and its folder path, ignoring case. Wrap in /…/ for a regular expression."
          }
          value={f.text}
          onChange={(e) => set({ text: e.target.value })}
        />
      </div>
      <div className="xfilter-row">
        <select
          title="filter by assigned material"
          value={String(f.material)}
          onChange={(e) => {
            const v = e.target.value;
            set({ material: v === "any" || v === "unassigned" || v === "void" ? v : Number(v) });
          }}
        >
          <option value="any">any material</option>
          {inUse.map(({ id, count }) =>
            typeof id === "string" ? (
              <option key={id} value={id}>
                {id} ({count})
              </option>
            ) : (
              <option key={id} value={id}>
                {matName(id)} ({count})
              </option>
            ),
          )}
        </select>
        {hasCad && (
          <select
            title="filter by what the CAD import made of the part"
            value={f.state}
            onChange={(e) => set({ state: e.target.value as PartFilter["state"] })}
          >
            <option value="any">any state</option>
            <option value="issues">with issues ({nIssues})</option>
            <option value="ok">imported OK</option>
            <option value="clean">clean</option>
            <option value="healed">healed</option>
            <option value="degraded">degraded</option>
            <option value="fallback">bounding-box fallback</option>
            <option value="failed">failed</option>
            <option value="csg">not imported CAD</option>
          </select>
        )}
        <select
          title="filter by visibility in the 3D view"
          value={f.visibility}
          onChange={(e) => set({ visibility: e.target.value as PartFilter["visibility"] })}
        >
          <option value="any">shown + hidden</option>
          <option value="visible">shown</option>
          <option value="hidden">hidden</option>
        </select>
      </div>
      {filtering && (
        <div className="xfilter-row xfilter-result">
          <span>
            {parts.matched.length} of {parts.rows.length} parts
          </span>
          <button
            className="mini"
            disabled={parts.matched.length === 0}
            title="select every part the filter matches, to set its material, hide, tint, move or remove it"
            onClick={() => parts.onSelection(new Set(parts.matched))}
          >
            select
          </button>
          <label title="Clicks in the 3D view pass through every part the filter does not match, so a part buried among others can be picked">
            <input
              type="checkbox"
              checked={parts.pickMatchingOnly}
              onChange={(e) => parts.onPickMatchingOnly(e.target.checked)}
            />
            3D picks these only
          </label>
          <button className="mini" title="clear the filter" onClick={() => parts.onFilter(EMPTY_FILTER)}>
            clear
          </button>
        </div>
      )}
    </div>
  );
}

// What can be done to a multi-selection, in place of the single-part editor.
function SelectionActions({
  ids,
  parts,
  materials,
  onNewMaterial,
}: {
  ids: string[];
  parts: ExplorerParts;
  materials: MaterialEntry[];
  onNewMaterial?: (assign: (m: MaterialEntry) => void) => void;
}) {
  return (
    <div className="xprops xselection">
      <div className="xprops-row">
        <span className="k">selection</span>
        <span className="xprops-name">{ids.length} parts</span>
        <button className="mini" title="clear the selection" onClick={() => parts.onSelection(new Set())}>
          clear
        </button>
      </div>
      <div className="xprops-row">
        <span className="k">material</span>
        <MaterialSelect
          materials={materials}
          value={undefined}
          allowVoid
          onSelect={(m) => parts.onMaterial(ids, m.id)}
          title={`assign to the ${ids.length} selected parts`}
          placeholder="assign to selection…"
          onNew={onNewMaterial}
        />
        <input
          type="color"
          className="xcolor"
          title="tint the selected parts"
          onChange={(e) => parts.onTint(ids, e.target.value)}
        />
        <button className="mini" title="reset tint to material colors" onClick={() => parts.onTint(ids, null)}>
          reset
        </button>
      </div>
      <div className="xprops-row xselection-actions">
        <button className="mini" title="hide the selected parts" onClick={() => parts.onHidden(ids, true)}>
          hide
        </button>
        <button className="mini" title="show the selected parts" onClick={() => parts.onHidden(ids, false)}>
          show
        </button>
        <button
          className="mini"
          title="show the selected parts and hide every other part"
          onClick={() => parts.onIsolate(ids)}
        >
          only these
        </button>
        <button
          className="mini"
          title="move the selected parts into a new folder, each staying where it is"
          onClick={() => {
            const name = window.prompt("New folder for the selected parts", "selection");
            if (name && name.trim()) parts.onToFolder(ids, name.trim());
          }}
        >
          to folder
        </button>
        <button
          className="mini danger"
          title="remove the selected parts from the geometry"
          onClick={() => {
            if (window.confirm(`Remove ${ids.length} parts from the geometry?`)) parts.onRemove(ids);
          }}
        >
          remove
        </button>
      </div>
    </div>
  );
}

function parentOf(root: GroupNode, id: string): string | null {
  const walk = (g: GroupNode): string | null => {
    for (const c of g.children) {
      if (c.id === id) return g.id;
      if (c.kind === "group") {
        const r = walk(c);
        if (r) return r;
      }
    }
    return null;
  };
  return walk(root);
}

function promptRename(ops: ExplorerOps, id: string, current: string) {
  const name = window.prompt("Rename", current);
  if (name && name.trim()) ops.onRename(id, name.trim());
}

// Properties footer for the selected node: name, coordinates (assembly offset /
// shape position), material and color. Assembly edits apply to all children.
function NodeProperties({
  root,
  node,
  ops,
  bulk,
  vis,
  materials,
  onNewMaterial,
  busy,
}: {
  root: GroupNode;
  node: TreeNode;
  ops: ExplorerOps;
  bulk: ExplorerBulkOps;
  vis: ExplorerVis;
  materials: MaterialEntry[];
  onNewMaterial?: (assign: (m: MaterialEntry) => void) => void;
  busy?: boolean;
}) {
  const isGroup = node.kind === "group";
  // A STEP-imported part's true placement is resolved server-side (the CAD
  // assembly's own instance transform); the shape's own `offset` field is only
  // the additive delta on top of it, and starts at [0,0,0] on import. Read the
  // true position back from the resolved scene transform so the field shows
  // (and edits from) where the part actually is, not just the delta.
  const region = !isGroup ? vis.regionForNode(node.id) : undefined;
  const meshWorldPos: V3 | undefined =
    !isGroup && node.shape.kind === "mesh_part" && region?.render.type === "mesh_instance"
      ? [region.render.transform[3], region.render.transform[7], region.render.transform[11]]
      : undefined;
  const anc: V3 = !isGroup ? ancestorOffset(root, node.id) ?? [0, 0, 0] : [0, 0, 0];
  const pos: [number, number, number] = isGroup
    ? node.translate
    : meshWorldPos
      ? sub3(meshWorldPos, anc)
      : shapePosition(node.shape);
  const label = isGroup ? node.name : node.shape.name ?? shapeTitle(node);
  const nParts = isGroup ? subtreeShapeIds(root, node.id).length : 1;
  return (
    <div className="xprops">
      <div className="xprops-row">
        <span className="k">{isGroup ? "assembly" : "part"}</span>
        <span className="xprops-name" title="double-click a row to rename">
          {label}
        </span>
        {isGroup && <span className="xtag">{nParts} part{nParts === 1 ? "" : "s"}</span>}
      </div>
      <div className="xprops-row">
        <span className="k">{isGroup ? "offset" : "pos"}</span>
        {(["x", "y", "z"] as const).map((ax, i) => (
          <NumField
            key={ax}
            title={`${ax} (cm)${isGroup ? " — moves all contained parts" : ""} — accepts negatives + scientific notation`}
            value={pos[i]}
            disabled={busy}
            onCommit={(v) => {
              const t = [...pos] as [number, number, number];
              t[i] = v;
              if (isGroup) {
                ops.onTranslate(node.id, t);
              } else if (meshWorldPos && node.shape.kind === "mesh_part") {
                // worldPos = trueInstancePos + shape.offset + ancestorOffset, so
                // trueInstancePos = worldPos - offset - ancestorOffset; solve the
                // new offset that puts the part at the user's new local position.
                const trueInstancePos = sub3(sub3(meshWorldPos, node.shape.offset), anc);
                ops.onShapePos(node.id, sub3(t, trueInstancePos));
              } else {
                ops.onShapePos(node.id, t);
              }
            }}
          />
        ))}
      </div>
      {!isGroup && node.shape.kind !== "mesh_part" && (
        <ShapeDimensions shape={node.shape} busy={busy} onEdit={(next) => ops.onEditShape(node.id, next)} />
      )}
      <div className="xprops-row">
        <span className="k">material</span>
        <MaterialSelect
          materials={materials}
          value={isGroup ? undefined : pickerValue(node.shape)}
          allowVoid
          onSelect={(m) => bulk.onBulkMaterial(node.id, m.id)}
          title={isGroup ? "assign to ALL parts in this assembly" : "assign material"}
          placeholder={isGroup ? "bulk assign…" : undefined}
          onNew={onNewMaterial}
        />
        <input
          type="color"
          className="xcolor"
          title={isGroup ? "tint ALL parts in this assembly" : "tint this part"}
          onChange={(e) => bulk.onBulkColor(node.id, e.target.value)}
        />
        <button
          className="mini"
          title="reset tint to material colors"
          onClick={() => bulk.onBulkColor(node.id, null)}
        >
          reset
        </button>
        {!isGroup && (() => {
          const region = vis.regionForNode(node.id);
          return region ? (
            <button className="mini" title="stats & render options" onClick={() => vis.onShowStats(region)}>
              ⓘ
            </button>
          ) : null;
        })()}
      </div>
    </div>
  );
}

// Dimension / rotation / wall editors for a CSG shape — the same controls the
// builder offers at creation, applied in place to the existing part.
function ShapeDimensions({
  shape,
  busy,
  onEdit,
}: {
  shape: Exclude<UserShape, { kind: "mesh_part" }>;
  busy?: boolean;
  onEdit: (next: UserShape) => void;
}) {
  const axes = ["x", "y", "z"] as const;
  const vecRow = (
    label: string,
    value: [number, number, number],
    apply: (v: [number, number, number]) => UserShape,
    title: string,
  ) => (
    <div className="xprops-row">
      <span className="k">{label}</span>
      {axes.map((ax, i) => (
        <NumField
          key={ax}
          title={`${ax} — ${title}`}
          value={value[i]}
          disabled={busy}
          onCommit={(v) => {
            const next = [...value] as [number, number, number];
            next[i] = v;
            onEdit(apply(next));
          }}
        />
      ))}
    </div>
  );
  const numRow = (label: string, value: number, apply: (v: number) => UserShape, title: string) => (
    <div className="xprops-row">
      <span className="k">{label}</span>
      <NumField title={title} value={value} disabled={busy} onCommit={(v) => onEdit(apply(v))} />
    </div>
  );
  return (
    <>
      {shape.kind === "box" &&
        vecRow("size", shape.size, (size) => ({ ...shape, size }), "full extent (cm)")}
      {shape.kind === "box" &&
        vecRow(
          "rot °",
          shape.rotation ?? [0, 0, 0],
          (rotation) => ({ ...shape, rotation }),
          "Euler degrees about fixed world axes, applied X → Y → Z",
        )}
      {shape.kind === "cylinder" &&
        vecRow(
          "axis",
          shape.axis,
          (axis) => ({ ...shape, axis }),
          "axis vector base → top (cm); length sets the height, direction the orientation",
        )}
      {(shape.kind === "cylinder" || shape.kind === "sphere") &&
        numRow("radius", shape.radius, (radius) => ({ ...shape, radius }), "radius (cm)")}
      {numRow(
        "wall",
        shape.thickness,
        (thickness) => ({ ...shape, thickness }),
        "wall thickness (cm); 0 = solid",
      )}
    </>
  );
}
