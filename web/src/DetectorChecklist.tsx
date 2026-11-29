import { useEffect, useState } from "react";
import type { SceneModel } from "./api";

type PointDet = Extract<SceneModel["detectors"][number], { kind: "point" }>;

// Selection state for a run's point detectors: defaults to all whenever the set of
// available detectors changes (e.g. a new deck loads).
export function usePointDetectorSelection(detectors: PointDet[]) {
  const [selected, setSelected] = useState<Set<number>>(new Set());
  const ids = detectors.map((d) => d.id).join(",");
  useEffect(() => {
    setSelected(new Set(detectors.map((d) => d.id)));
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [ids]);
  return {
    selected,
    toggle: (id: number) =>
      setSelected((s) => {
        const n = new Set(s);
        n.has(id) ? n.delete(id) : n.add(id);
        return n;
      }),
    all: () => setSelected(new Set(detectors.map((d) => d.id))),
    none: () => setSelected(new Set()),
  };
}

// A select/unselect checklist of the point detectors in the scene — the set a run
// should score. Shared by the Raytrace and Adjoint tabs.
export function DetectorChecklist({
  detectors,
  selected,
  onToggle,
  onAll,
  onNone,
}: {
  detectors: PointDet[];
  selected: Set<number>;
  onToggle: (id: number) => void;
  onAll: () => void;
  onNone: () => void;
}) {
  if (detectors.length === 0)
    return <div className="rayhint">no point detectors in the deck — add some on the Detectors tab</div>;
  return (
    <div className="detsection">
      <div className="collapsible-head" style={{ justifyContent: "space-between" }}>
        <span className="popup-section" style={{ margin: 0 }}>
          detectors ({selected.size}/{detectors.length})
        </span>
        <span className="row" style={{ gap: 4 }}>
          <button className="mini" onClick={onAll}>
            all
          </button>
          <button className="mini" onClick={onNone}>
            none
          </button>
        </span>
      </div>
      {detectors.map((d) => (
        <label className="checkrow" key={d.id}>
          <input type="checkbox" checked={selected.has(d.id)} onChange={() => onToggle(d.id)} />
          <span>
            {d.name} <span className="k">#{d.id}</span>
          </span>
        </label>
      ))}
    </div>
  );
}
