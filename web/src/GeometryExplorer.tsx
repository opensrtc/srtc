// File-explorer style geometry tree (rc-tree): assemblies / sub-assemblies as
// folders, base geometries (CSG shapes, STEP parts) as leaves. Supports rename,
// drag-reparent, per-node visibility, and BULK edits on a whole sub-assembly
// (material / visibility / color), plus coordinate edits that move all children.
import Tree from "rc-tree";
import "rc-tree/assets/index.css";
import type { DataNode } from "rc-tree/lib/interface";
import { useMemo, useState } from "react";
import type { MaterialEntry, RegionView, UserShape } from "./api";
import type { DeckCellsPanel } from "./GeometryTree";
import type { RenderMode } from "./ShapeContextMenu";
import { ancestorOffset, GroupNode, shapePosition, sub3, subtreeShapeIds, TreeNode, V3 } from "./tree";
import { NumField } from "./NumField";
import { MaterialSelect } from "./MaterialSelect";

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
  materials: MaterialEntry[];
  onNewMaterial?: (assign: (m: MaterialEntry) => void) => void;
  /// Cells parsed from the loaded deck text — shown as read-only leaves in a
  /// "deck geometry" folder under the model root (they live in the deck, so no
  /// rename/move; click opens the region popup for visibility/material).
  deck?: DeckCellsPanel;
  /// A geometry rebuild triggered by an earlier edit is in flight — grey out
  /// the position/material editors so the user doesn't edit from a stale
  /// baseline (e.g. a mesh_part's true position hasn't caught up yet).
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

export function GeometryExplorer({ root, ops, bulk, vis, materials, onNewMaterial, deck, busy }: Props) {
  const [expanded, setExpanded] = useState<string[]>(["root", "deck-root"]);

  // GroupNode tree → rc-tree data. Titles carry the icon, label, material tag
  // and the eye toggle so the row reads like a CAD part navigator.
  const { treeData, nodeIndex } = useMemo(() => {
    const index = new Map<string, TreeNode>();
    const conv = (n: TreeNode): DataNode => {
      index.set(n.id, n);
      if (n.kind === "shape") {
        const region = vis.regionForNode(n.id);
        const hidden = region ? vis.mode(region.id) === "hidden" : false;
        return {
          key: n.id,
          isLeaf: true,
          title: (
            <span className={`xrow${hidden ? " xhidden" : ""}`}>
              <span className="xico">{shapeGlyph(n)}</span>
              <span className="xlabel" onDoubleClick={() => promptRename(ops, n.id, n.shape.name ?? "")}>
                {shapeTitle(n)}
              </span>
              <span className="xtag">m{n.shape.material_id}</span>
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
        children: n.children.map(conv),
      };
    };
    const rootNode = conv(root);
    if (deck && deck.cells.length > 0) {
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
    return { treeData: [rootNode], nodeIndex: index };
  }, [root, vis, bulk, ops, deck]);

  const selected = nodeIndex.get(ops.selectedGroupId) ?? null;

  return (
    <div className="explorer">
      <div className="explorer-head">
        <span className="popup-section" style={{ margin: 0 }}>
          part navigator
        </span>
        <button className="mini" title="add sub-assembly under selection" onClick={() => ops.onAddGroup(ops.selectedGroupId)}>
          ＋ assembly
        </button>
      </div>
      <Tree
        treeData={treeData}
        virtual
        height={Math.min(420, Math.max(160, window.innerHeight - 420))}
        itemHeight={24}
        draggable={(n) => n.key !== "root" && nodeIndex.has(String(n.key))}
        expandedKeys={expanded}
        onExpand={(keys) => setExpanded(keys.map(String))}
        selectedKeys={[ops.selectedGroupId]}
        onSelect={(_, info) => {
          const id = String(info.node.key);
          if (id.startsWith("deck-cell-") && deck) {
            deck.onSelect(Number(id.slice("deck-cell-".length)));
            return;
          }
          const n = nodeIndex.get(id);
          if (!n) return;
          if (n.kind === "group") {
            ops.onSelectGroup(id);
          } else {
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

      {selected && (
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
          value={isGroup ? undefined : node.shape.material_id}
          onSelect={(m) => bulk.onBulkMaterial(node.id, m.id)}
          title={isGroup ? "assign to ALL parts in this assembly" : "assign material"}
          placeholder={isGroup ? "bulk assign…" : undefined}
          onNew={onNewMaterial}
          disabled={busy}
        />
        <input
          type="color"
          className="xcolor"
          title={isGroup ? "tint ALL parts in this assembly" : "tint this part"}
          disabled={busy}
          onChange={(e) => bulk.onBulkColor(node.id, e.target.value)}
        />
        <button
          className="mini"
          title="reset tint to material colors"
          disabled={busy}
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
