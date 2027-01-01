// Top application menu bar (traditional Windows-CAD layout, NX-style): File and
// Insert dropdowns plus function entries that open their panel in the right dock.
import { useEffect, useRef, useState } from "react";

export type DockPanel =
  | "detectors"
  | "environment"
  | "transport"
  | "run"
  | "forward3d"
  | "insert-shape"
  | "import-step"
  | "results"
  // Saved mission profiles. Reached from the File menu rather than the numbered
  // FUNCTIONS below: it is a save/load surface like the project, not a step on
  // the workflow path.
  | "mission"
  // The Python script console. Not numbered: it is another way to do the whole
  // path, not a step on it.
  | "script";

// Function entries in WORKFLOW order, numbered so the linear path reads off
// the menu: define geometry, assign materials, place detectors, set the
// environment, transport it through slabs, run. The stepper strip below the
// menu mirrors these numbers.
//
// Environment and Transport are separate steps because they answer different
// questions: what is out there, versus what a slab ladder does to it. The 1D
// dose-depth curve generator lives in Transport and feeds the Run tab's
// raytrace curve dropdown.
const FUNCTIONS: { id: DockPanel | "materials"; label: string }[] = [
  { id: "insert-shape", label: "1 Geometry" },
  { id: "materials", label: "2 Materials" },
  { id: "detectors", label: "3 Detectors" },
  { id: "environment", label: "4 Environment" },
  { id: "transport", label: "5 1D Transport" },
  { id: "run", label: "6 Run" },
  // Forward 3D is deliberately its OWN entry rather than a third chip under
  // Run: it has its own source model (beams, not an environment spectrum), its
  // own detector kind (volumetric cells, not points) and its own output (VTK
  // for ParaView). Folding it into Run would have meant three unrelated forms
  // sharing one panel.
  { id: "forward3d", label: "7 Forward 3D" },
  // Collect: every run on disk, with its inputs and outputs (ResultsTab).
  { id: "results", label: "8 Results" },
];

interface Props {
  activePanel: DockPanel | null;
  onTogglePanel: (p: DockPanel) => void;
  /// "2 Materials" opens the user-material builder dialog (not a dock panel).
  onOpenMaterials: () => void;
  /** Discard the current session (after confirming, when there is work to
   *  lose) and start blank. */
  onNewSession: () => void;
  onToggleLoad: () => void;
  loadOpen: boolean;
  onExportReport: () => void;
  reportBusy: boolean;
  reportEnabled: boolean;
  onSaveServer: () => void;
  onDownloadDeck: () => void;
  saveEnabled: boolean;
  onSaveProjectServer: () => void;
  onDownloadProject: () => void;
  /** Name of the applied mission profile, shown as a badge after the workflow
   *  entries. Null when none is applied. */
  activeMission: string | null;
  /** Account control, rendered at the far left. Absent when accounts are off. */
  accountSlot?: React.ReactNode;
}

function DropMenu({
  label,
  children,
}: {
  label: string;
  children: React.ReactNode;
}) {
  const [open, setOpen] = useState(false);
  const ref = useRef<HTMLDivElement>(null);
  useEffect(() => {
    if (!open) return;
    const close = (e: MouseEvent) => {
      if (ref.current && !ref.current.contains(e.target as Node)) setOpen(false);
    };
    window.addEventListener("mousedown", close);
    return () => window.removeEventListener("mousedown", close);
  }, [open]);
  return (
    <div className="menubar-menu" ref={ref}>
      <button className={`menubar-item${open ? " open" : ""}`} onClick={() => setOpen((v) => !v)}>
        {label}
      </button>
      {open && (
        <div className="menubar-drop" onClick={() => setOpen(false)}>
          {children}
        </div>
      )}
    </div>
  );
}

export function MenuBar({
  activePanel,
  onTogglePanel,
  onOpenMaterials,
  onNewSession,
  onToggleLoad,
  loadOpen,
  onExportReport,
  reportBusy,
  reportEnabled,
  onSaveServer,
  onDownloadDeck,
  saveEnabled,
  onSaveProjectServer,
  onDownloadProject,
  activeMission,
  accountSlot,
}: Props) {
  return (
    <div className="menubar">
      <span className="menubar-brand">SRTC</span>
      {/* Top-left, right after the brand — where the user asked for it. */}
      {accountSlot}

      <DropMenu label="File">
        <button className="menubar-dropitem" onClick={onNewSession}>
          New session
        </button>
        <div className="xmenu-sep" />
        <button className="menubar-dropitem" onClick={onToggleLoad}>
          {loadOpen ? "Hide load bar" : "Load deck…"}
        </button>
        <button className="menubar-dropitem" disabled={!saveEnabled} onClick={onSaveServer}>
          Save deck to server
        </button>
        <button className="menubar-dropitem" disabled={!saveEnabled} onClick={onDownloadDeck}>
          Download deck
        </button>
        <div className="xmenu-sep" />
        <button className="menubar-dropitem" onClick={onSaveProjectServer}>
          Save project to server
        </button>
        <button className="menubar-dropitem" onClick={onDownloadProject}>
          Download project
        </button>
        <div className="xmenu-sep" />
        <button className="menubar-dropitem" onClick={() => onTogglePanel("mission")}>
          Mission profiles…
        </button>
        <div className="xmenu-sep" />
        <button className="menubar-dropitem" disabled={!reportEnabled || reportBusy} onClick={onExportReport}>
          {reportBusy ? "Exporting…" : "Export HTML report"}
        </button>
      </DropMenu>

      <DropMenu label="Insert">
        <button className="menubar-dropitem" onClick={() => onTogglePanel("insert-shape")}>
          Shape (box / sphere / cylinder)…
        </button>
        <button className="menubar-dropitem" onClick={() => onTogglePanel("import-step")}>
          STEP import…
        </button>
      </DropMenu>

      <div className="menubar-sep" />

      {FUNCTIONS.map((f) => (
        <button
          key={f.id}
          className={`menubar-item${activePanel === f.id ? " open" : ""}`}
          onClick={() => (f.id === "materials" ? onOpenMaterials() : onTogglePanel(f.id))}
        >
          {f.label}
        </button>
      ))}

      <div className="menubar-sep" />
      <button
        className={`menubar-item${activePanel === "script" ? " open" : ""}`}
        onClick={() => onTogglePanel("script")}
        title="Run a Python script with the srtc package"
      >
        Script
      </button>

      {/* Which mission profile the loaded environment came from. Sits after the
          workflow entries because it qualifies all of them: the spectra, the
          curve setup and the charging window on those tabs are this mission's.
          Without it a loaded mission was invisible the moment the panel closed. */}
      {activeMission && (
        <button
          className={`menubar-mission${activePanel === "mission" ? " open" : ""}`}
          onClick={() => onTogglePanel("mission")}
          title={`Environment and analyses loaded from the mission profile "${activeMission}". Edits since loading are not saved into it until you use "Add to mission" or save from the Mission panel.`}
        >
          <span className="menubar-mission-tag">mission</span>
          <span className="menubar-mission-name">{activeMission}</span>
        </button>
      )}
    </div>
  );
}
