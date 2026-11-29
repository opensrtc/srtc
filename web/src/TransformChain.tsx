// Collapsible transform chain for the selected component or detector.
//
// A STEP part's placement is not one number set but a stack of them: the CAD
// assembly nests up to five levels deep (the Scania 8x4 has 240 occurrences at
// depth 4), and until now the viewer showed only the composed world position —
// so "why is this part here?" had no answer in the UI, and the sub-assembly a
// part hangs from could not be moved as a unit.
//
// Each row is one level's OWN placement, expressed in its parent's frame. Rows
// read top-down from the world; the composed world position of every prefix is
// shown alongside, so the running total is visible at each step.
import { useState } from "react";
import { NumField } from "./NumField";
import {
  applyFrame,
  composeFrame,
  Frame,
  IDENTITY_FRAME,
  isNoRotation,
  V3,
} from "./transform";
import { frameOf, GroupNode, shapePosition, TreeNode } from "./tree";
import { UserShape } from "./api";

/// A shape's own rotation, where it has one.
function shapeRotation(s: UserShape): V3 | undefined {
  if (s.kind === "box" || s.kind === "mesh_part") return s.rotation;
  return undefined;
}

export interface ChainRow {
  id: string;
  name: string;
  kind: "group" | "shape";
  translate: V3;
  rotate?: V3;
  /// Composed world frame through and including this row.
  world: Frame;
}

/// Turn a root→node path into rows, accumulating the world frame as it goes.
export function chainRows(path: TreeNode[]): ChainRow[] {
  const rows: ChainRow[] = [];
  let acc: Frame = IDENTITY_FRAME;
  for (const node of path) {
    const own: Frame =
      node.kind === "group"
        ? frameOf(node as GroupNode)
        : { rot: null, trans: shapePosition(node.shape) };
    const rotate =
      node.kind === "group" ? (node as GroupNode).rotate : shapeRotation(node.shape);
    acc = composeFrame(acc, own);
    rows.push({
      id: node.id,
      name: node.kind === "group" ? (node as GroupNode).name : (node.shape.name ?? node.id),
      kind: node.kind,
      translate: own.trans,
      rotate,
      world: acc,
    });
  }
  return rows;
}

const fmt = (v: number) => (Math.abs(v) < 5e-5 ? "0" : v.toFixed(3).replace(/\.?0+$/, ""));
const triple = (v: V3) => v.map(fmt).join(", ");

interface Props {
  rows: ChainRow[];
  /// Local offset of a detector within the last row's frame, when showing one.
  detectorLocal?: V3;
  onTranslate?: (id: string, t: V3) => void;
  onRotate?: (id: string, r: V3) => void;
  onDetectorLocal?: (t: V3) => void;
}

export function TransformChain({
  rows,
  detectorLocal,
  onTranslate,
  onRotate,
  onDetectorLocal,
}: Props) {
  const [open, setOpen] = useState(false);
  const [expanded, setExpanded] = useState<Record<string, boolean>>({});
  if (rows.length === 0) return null;

  const last = rows[rows.length - 1];
  const world = detectorLocal ? applyFrame(last.world, detectorLocal) : last.world.trans;

  return (
    <div className="xform">
      <button className="xform-head" onClick={() => setOpen((o) => !o)}>
        <span className="xform-caret">{open ? "▾" : "▸"}</span>
        <span>world</span>
        <span className="xform-world">{triple(world)}</span>
      </button>
      {open && (
        <div className="xform-rows">
          {rows.map((r, i) => {
            const isOpen = expanded[r.id] ?? false;
            const editable = r.kind === "group" ? onTranslate : undefined;
            return (
              <div key={r.id} className={`xform-row ${r.kind}`}>
                <button
                  className="xform-row-head"
                  style={{ paddingLeft: `${i * 10}px` }}
                  onClick={() => setExpanded((e) => ({ ...e, [r.id]: !isOpen }))}
                  title={`world through this level: ${triple(r.world.trans)}`}
                >
                  <span className="xform-caret">{isOpen ? "▾" : "▸"}</span>
                  <span className="xform-name">{r.name}</span>
                  <span className="xform-sum">
                    T {triple(r.translate)}
                    {!isNoRotation(r.rotate) && ` · R ${triple(r.rotate as V3)}`}
                  </span>
                </button>
                {isOpen && (
                  <div className="xform-detail" style={{ paddingLeft: `${i * 10 + 14}px` }}>
                    <TripleField
                      label="translate"
                      value={r.translate}
                      onChange={editable ? (v) => onTranslate!(r.id, v) : undefined}
                    />
                    <TripleField
                      label="rotate °"
                      value={(r.rotate ?? [0, 0, 0]) as V3}
                      onChange={r.kind === "group" && onRotate ? (v) => onRotate(r.id, v) : undefined}
                    />
                    <div className="info-row">
                      <span className="k">world here</span>
                      <span className="v">{triple(r.world.trans)}</span>
                    </div>
                  </div>
                )}
              </div>
            );
          })}
          {detectorLocal && (
            <div className="xform-row shape">
              <div className="xform-detail" style={{ paddingLeft: `${rows.length * 10 + 14}px` }}>
                <TripleField
                  label="detector"
                  value={detectorLocal}
                  onChange={onDetectorLocal}
                />
              </div>
            </div>
          )}
        </div>
      )}
    </div>
  );
}

function TripleField({
  label,
  value,
  onChange,
}: {
  label: string;
  value: V3;
  onChange?: (v: V3) => void;
}) {
  return (
    <div className="xform-triple">
      <span className="k">{label}</span>
      {[0, 1, 2].map((k) => (
        <NumField
          key={k}
          value={value[k]}
          disabled={!onChange}
          onCommit={(n) => {
            if (!onChange) return;
            const next = [...value] as V3;
            next[k] = n;
            onChange(next);
          }}
        />
      ))}
    </div>
  );
}
