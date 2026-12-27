import { useEffect, useRef } from "react";
import { MaterialEntry, RegionView } from "./api";
import { MaterialSelect } from "./MaterialSelect";

export type RenderMode = "solid" | "wireframe" | "hidden";

/// Whole-subtree visibility of an assembly node.
export type GroupVisState = "shown" | "hidden" | "mixed";

/// What the menu was opened on, normalised across its two entry points: a click
/// in the 3D viewport (which knows a scene region) and a right-click in the part
/// navigator (which knows a tree node). Either identity can be missing —
/// base-deck cells have no tree node, empty assemblies have no region — and each
/// action is offered only when the identity it needs is present.
export interface MenuTarget {
  /// Part-navigator node id. Absent for base-deck cells.
  nodeId?: string;
  /// Scene region. Absent for assemblies and for parts not yet in the scene.
  region?: RegionView;
  /// Header label.
  title: string;
  /// Assembly (folder) rather than a single part.
  isGroup: boolean;
  /// Subtree visibility, for the group show/hide label.
  groupVis?: GroupVisState;
}

interface Props {
  target: MenuTarget;
  x: number;
  y: number;
  materials: MaterialEntry[];
  onNewMaterial?: (assign: (m: MaterialEntry) => void) => void;
  /// Per-part render mode. Given only when the target has a region.
  mode?: RenderMode;
  onMode?: (m: RenderMode) => void;
  /// Show/hide every part under an assembly. Given only for groups.
  onBulkVisibility?: (hidden: boolean) => void;
  /// Undefined when the material can't be reassigned (the world cell).
  onAssignMaterial?: (materialId: number, density: number) => void;
  /// Shown in place of the material picker to explain why it is absent.
  materialNote?: string;
  onColor?: (color: string | null) => void;
  onRename?: () => void;
  onAddGroup?: () => void;
  /// Focus the part in the navigator, where the dimension/rotation editors live.
  /// Undefined for base-deck cells and STEP parts, which have no editable dimensions.
  onEditShape?: () => void;
  onAddDetectorHere?: () => void;
  onRemove?: () => void;
  onClose: () => void;
  /// A geometry rebuild triggered by an earlier edit is in flight — grey out the
  /// editors so the user doesn't edit from a stale baseline.
  busy?: boolean;
}

// The one geometry context menu, shared by the 3D viewport and the part
// navigator so the same part offers the same actions wherever it is clicked.
// Previously these were two separate menus (ShapePopup / GeometryExplorer's
// ContextMenu) keyed on different identities, each with actions the other lacked.
export function ShapeContextMenu({
  target,
  x,
  y,
  materials,
  onNewMaterial,
  mode,
  onMode,
  onBulkVisibility,
  onAssignMaterial,
  materialNote,
  onColor,
  onRename,
  onAddGroup,
  onEditShape,
  onAddDetectorHere,
  onRemove,
  onClose,
  busy,
}: Props) {
  // Close on mousedown OUTSIDE the menu. Closing on click broke macOS ctrl+click
  // (the release dispatches a click) and swallowed interactions inside the menu.
  const menuRef = useRef<HTMLDivElement>(null);
  useEffect(() => {
    const close = (e: MouseEvent) => {
      if (menuRef.current && !menuRef.current.contains(e.target as Node)) onClose();
    };
    // Deferred so the mousedown that OPENED the menu can't immediately close it.
    const id = window.setTimeout(() => window.addEventListener("mousedown", close), 0);
    return () => {
      window.clearTimeout(id);
      window.removeEventListener("mousedown", close);
    };
  }, [onClose]);

  const left = Math.min(x + 8, window.innerWidth - 232);
  const top = Math.min(y + 8, window.innerHeight - 380);
  const region = target.region;

  const item = (label: string, fn: () => void, danger = false) => (
    <button
      className={`xmenu-item${danger ? " danger" : ""}`}
      disabled={busy}
      onClick={() => {
        fn();
        onClose();
      }}
    >
      {label}
    </button>
  );

  return (
    <div ref={menuRef} className="shapepopup overlay" style={{ left, top }}>
      <div className="popup-head">
        <span className="popup-title">{target.title}</span>
        <button className="rm" title="close" onClick={onClose}>
          ✕
        </button>
      </div>

      {region && (
        <>
          <div className="info-row">
            <span className="k">material</span>
            <span className="v">{region.material_name}</span>
          </div>
          <div className="info-row">
            <span className="k">density</span>
            <span className="v">{region.density_g_cm3.toFixed(3)} g/cm³</span>
          </div>
        </>
      )}

      {/* Parts get the tri-state render mode; assemblies only a bulk show/hide,
          since "wireframe the whole subtree" has no single meaningful state. */}
      {onMode && (
        <>
          <div className="popup-section">visibility</div>
          <div className="popup-modes">
            {(["solid", "wireframe", "hidden"] as RenderMode[]).map((m) => (
              <button
                key={m}
                className={mode === m ? "chip active" : "chip"}
                disabled={busy}
                onClick={() => onMode(m)}
              >
                {m}
              </button>
            ))}
          </div>
        </>
      )}
      {onBulkVisibility && (
        <>
          <div className="popup-section">visibility</div>
          {item(target.groupVis === "hidden" ? "Show all parts" : "Hide all parts", () =>
            onBulkVisibility(target.groupVis !== "hidden"),
          )}
        </>
      )}

      {onAssignMaterial ? (
        <>
          <div className="popup-section">{target.isGroup ? "material → all parts" : "material"}</div>
          <MaterialSelect
            materials={materials}
            allowVoid
            onSelect={(m) => {
              onAssignMaterial(m.id, m.density_g_cm3);
              onClose();
            }}
            onNew={onNewMaterial}
            placeholder="choose…"
            disabled={busy}
          />
        </>
      ) : (
        materialNote && <div className="rayhint">{materialNote}</div>
      )}

      {onColor && (
        <>
          <div className="popup-section">{target.isGroup ? "color → all parts" : "color"}</div>
          <div className="popup-modes">
            <input
              type="color"
              disabled={busy}
              onChange={(e) => {
                onColor(e.target.value);
                onClose();
              }}
            />
            <button
              className="chip"
              disabled={busy}
              onClick={() => {
                onColor(null);
                onClose();
              }}
            >
              reset
            </button>
          </div>
        </>
      )}

      {(onRename || onAddGroup || onEditShape || onAddDetectorHere || onRemove) && (
        <div className="xmenu-sep" />
      )}
      {onRename && item("Rename…", onRename)}
      {onAddGroup && item("Add sub-assembly", onAddGroup)}
      {onEditShape && item("✎ Edit dimensions…", onEditShape)}
      {onAddDetectorHere && item("+ Add detector here", onAddDetectorHere)}
      {onRemove && item("Delete", onRemove, true)}
    </div>
  );
}
