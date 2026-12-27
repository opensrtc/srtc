import { useState } from "react";
import type { UserShape } from "./api";
import { NumField } from "./NumField";
import { MaterialSelect } from "./MaterialSelect";
import type { MaterialEntry } from "./api";
import { CollapsibleSection } from "./CollapsibleSection";
import { isUnassigned, pickedMaterial, pickerValue } from "./voidMaterial";

type Kind = "box" | "cylinder" | "sphere";

interface Draft {
  kind: Kind;
  cx: number; cy: number; cz: number; // center (box/sphere) or base (cylinder)
  sx: number; sy: number; sz: number; // box size
  ax: number; ay: number; az: number; // cylinder axis
  rx: number; ry: number; rz: number; // box rotation, Euler degrees X→Y→Z
  radius: number;
  thickness: number;
  material_id: number;
  void?: boolean;
  density: number;
  name: string;
}

const DEFAULT: Draft = {
  kind: "box",
  cx: 0, cy: 0, cz: 0,
  sx: 5, sy: 5, sz: 5,
  ax: 0, ay: 0, az: 5,
  rx: 0, ry: 0, rz: 0,
  radius: 3,
  thickness: 0,
  // New shapes start UNASSIGNED (material 0, `void` unset). The run is blocked until the user
  // picks a real material — a preset below or the compendium dropdown in the shape popup.
  material_id: 0,
  density: 0,
  name: "",
};

interface Props {
  onAdd: (shape: UserShape) => void;
  /// Full compendium list (with fidelity flags) for the searchable picker.
  materials: MaterialEntry[];
  onNewMaterial?: (assign: (m: MaterialEntry) => void) => void;
  /// Name of the group new shapes are added to (for the button hint).
  targetGroup?: string;
}

function Num({
  label,
  value,
  onChange,
  step = 1,
}: {
  label: string;
  value: number;
  onChange: (v: number) => void;
  step?: number;
}) {
  void step;
  return (
    <label className="num">
      <span>{label}</span>
      <NumField value={Number.isFinite(value) ? value : 0} onCommit={onChange} />
    </label>
  );
}

function draftToShape(d: Draft): UserShape {
  const common = {
    thickness: Math.max(0, d.thickness || 0),
    material_id: Math.trunc(d.material_id),
    density: d.density,
    void: d.void,
    name: d.name.trim() || undefined,
  };
  if (d.kind === "box") {
    const rotation: [number, number, number] | undefined =
      d.rx || d.ry || d.rz ? [d.rx, d.ry, d.rz] : undefined;
    return { kind: "box", center: [d.cx, d.cy, d.cz], size: [d.sx, d.sy, d.sz], rotation, ...common };
  }
  if (d.kind === "sphere") {
    return { kind: "sphere", center: [d.cx, d.cy, d.cz], radius: d.radius, ...common };
  }
  return { kind: "cylinder", base: [d.cx, d.cy, d.cz], axis: [d.ax, d.ay, d.az], radius: d.radius, ...common };
}

export function ShapeBuilder({ onAdd, materials, onNewMaterial, targetGroup }: Props) {
  const [d, setD] = useState<Draft>(DEFAULT);
  const set = (patch: Partial<Draft>) => setD((prev) => ({ ...prev, ...patch }));

  return (
    <CollapsibleSection title="Add geometry" className="builder">

      <div className="row kinds">
        {(["box", "cylinder", "sphere"] as Kind[]).map((k) => (
          <button
            key={k}
            className={d.kind === k ? "chip active" : "chip"}
            onClick={() => set({ kind: k })}
          >
            {k === "box" ? "Rect. prism" : k === "cylinder" ? "Disc/Cyl" : "Sphere"}
          </button>
        ))}
      </div>

      <label className="fieldrow">
        <span>name</span>
        <input
          type="text"
          value={d.name}
          placeholder="(optional label)"
          onChange={(e) => set({ name: e.target.value })}
        />
      </label>

      <div className="row">
        <Num label={d.kind === "cylinder" ? "base x" : "cx"} value={d.cx} onChange={(v) => set({ cx: v })} />
        <Num label={d.kind === "cylinder" ? "base y" : "cy"} value={d.cy} onChange={(v) => set({ cy: v })} />
        <Num label={d.kind === "cylinder" ? "base z" : "cz"} value={d.cz} onChange={(v) => set({ cz: v })} />
      </div>

      {d.kind === "box" && (
        <>
          <div className="row">
            <Num label="size x" value={d.sx} onChange={(v) => set({ sx: v })} />
            <Num label="size y" value={d.sy} onChange={(v) => set({ sy: v })} />
            <Num label="size z" value={d.sz} onChange={(v) => set({ sz: v })} />
          </div>
          <div className="row">
            <Num label="rot x°" value={d.rx} onChange={(v) => set({ rx: v })} />
            <Num label="rot y°" value={d.ry} onChange={(v) => set({ ry: v })} />
            <Num label="rot z°" value={d.rz} onChange={(v) => set({ rz: v })} />
          </div>
        </>
      )}

      {d.kind === "cylinder" && (
        <>
          <div className="row">
            <Num label="axis x" value={d.ax} onChange={(v) => set({ ax: v })} />
            <Num label="axis y" value={d.ay} onChange={(v) => set({ ay: v })} />
            <Num label="axis z" value={d.az} onChange={(v) => set({ az: v })} />
          </div>
          <div className="row">
            <Num label="radius" value={d.radius} onChange={(v) => set({ radius: v })} step={0.5} />
          </div>
        </>
      )}

      {d.kind === "sphere" && (
        <div className="row">
          <Num label="radius" value={d.radius} onChange={(v) => set({ radius: v })} step={0.5} />
        </div>
      )}

      <div className="row">
        <Num label="wall (0=solid)" value={d.thickness} onChange={(v) => set({ thickness: v })} step={0.1} />
      </div>

      <div className="row">
        <MaterialSelect
          materials={materials}
          value={pickerValue(d)}
          allowVoid
          onSelect={(m) => set(pickedMaterial(m.id, m.density_g_cm3))}
          title="material (sets density; editable after)"
          onNew={onNewMaterial}
        />
        <Num label="density" value={d.density} onChange={(v) => set({ density: v })} step={0.1} />
      </div>

      {isUnassigned(d) && (
        <div className="rayhint">
          No material assigned — search the compendium above, or pick Void for empty
          space. A run will not start with a shape that has neither.
        </div>
      )}

      <div className="row">
        <button className="add" onClick={() => onAdd(draftToShape(d))}>
          + Add{targetGroup ? ` to ${targetGroup}` : ""}
        </button>
      </div>
    </CollapsibleSection>
  );
}
