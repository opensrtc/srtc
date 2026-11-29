export type TabId = "geometry" | "detectors" | "environment" | "raytrace" | "adjoint";

const TABS: { id: TabId; label: string }[] = [
  { id: "geometry", label: "Geometry" },
  { id: "detectors", label: "Detectors" },
  { id: "environment", label: "Environment" },
  { id: "raytrace", label: "Raytrace" },
  { id: "adjoint", label: "Adjoint" },
];

interface Props {
  active: TabId;
  onSelect: (t: TabId) => void;
}

export function SideMenu({ active, onSelect }: Props) {
  return (
    <div className="sidemenu">
      {TABS.map((t) => (
        <button
          key={t.id}
          className={active === t.id ? "tab active" : "tab"}
          onClick={() => onSelect(t.id)}
        >
          {t.label}
        </button>
      ))}
    </div>
  );
}
