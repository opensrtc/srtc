import { ViewMode } from "./CameraRig";

interface Props {
  onView: (mode: ViewMode) => void;
  /// Left-drag interaction mode on the canvas.
  dragMode: "rotate" | "pan";
  onDragMode: (m: "rotate" | "pan") => void;
}

// Standard-view / reset controls plus the left-drag interaction toggle (rotate vs pan).
// (Zoom is always scroll; the non-active drag mode stays available on the right mouse
// button, so pan is right-drag while rotating and rotate is right-drag while panning.)
export function Toolbar({ onView, dragMode, onDragMode }: Props) {
  return (
    <div className="overlay toolbar">
      <button title="Look down the Z axis (XY plane)" onClick={() => onView("xy")}>
        XY
      </button>
      <button title="Look down the Y axis (XZ plane)" onClick={() => onView("xz")}>
        XZ
      </button>
      <button title="Look down the X axis (YZ plane)" onClick={() => onView("yz")}>
        YZ
      </button>
      <div className="sep" />
      <button title="Isometric / fit view" onClick={() => onView("iso")}>
        ⟳ Reset
      </button>
      <div className="sep" />
      <button
        className={dragMode === "rotate" ? "active" : ""}
        title="Left-drag orbits the model (rotate). Pan is on the right mouse button."
        onClick={() => onDragMode("rotate")}
      >
        ⟲ Rotate
      </button>
      <button
        className={dragMode === "pan" ? "active" : ""}
        title="Left-drag pans the view. Rotate is on the right mouse button."
        onClick={() => onDragMode("pan")}
      >
        ✋ Pan
      </button>
    </div>
  );
}
