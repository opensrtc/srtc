import { useRef, useState } from "react";
import { CollapsibleSection } from "./CollapsibleSection";

interface Props {
  defaultPath: string;
  busy: boolean;
  status: { ok: boolean; message: string } | null;
  onSaveServer: (path: string) => void;
  onLoadServer: (path: string) => void;
  onDownload: () => void;
  onUpload: (file: File) => void;
  /// Discard the browser autosave and reset to a blank scene.
  onNew: () => void;
}

// Save/load a full viewer session (geometry, detectors, materials, colors, source
// spectra) as one project file — either a server-side path or a browser
// download/upload. Mirrors SaveDeck.tsx + DeckLoader.tsx, which only round-trip
// the geometry.
export function ProjectPanel({
  defaultPath,
  busy,
  status,
  onSaveServer,
  onLoadServer,
  onDownload,
  onUpload,
  onNew,
}: Props) {
  const [path, setPath] = useState(defaultPath);
  const fileRef = useRef<HTMLInputElement>(null);

  const onFile = (e: React.ChangeEvent<HTMLInputElement>) => {
    const file = e.target.files?.[0];
    e.target.value = ""; // allow re-selecting the same file
    if (file) onUpload(file);
  };

  return (
    <CollapsibleSection title="Save / load project" className="savedeck">
      <div className="rayhint">
        A project captures the full session: geometry, detectors, materials,
        colors, and source spectra. The session is also mirrored into browser
        storage and restored on the next visit — "New project" is what discards
        that copy.
      </div>
      <div className="row">
        <button
          disabled={busy}
          title="discard the autosaved session and start from an empty scene"
          onClick={() => {
            if (
              window.confirm(
                "Start a new project? The current geometry, detectors and spectra " +
                  "are discarded, including the browser autosave. Save or download " +
                  "first if you want to keep them.",
              )
            ) {
              onNew();
            }
          }}
        >
          New project
        </button>
      </div>
      <div className="row">
        <input
          type="text"
          className="savepath"
          value={path}
          onChange={(e) => setPath(e.target.value)}
          placeholder="path under the server work dir, e.g. saved/my_project.srtcproj.json"
        />
      </div>
      <div className="row">
        <button disabled={busy || !path.trim()} onClick={() => onSaveServer(path.trim())}>
          Save to server
        </button>
        <button disabled={busy || !path.trim()} onClick={() => onLoadServer(path.trim())}>
          Load from server
        </button>
      </div>
      <div className="row">
        <button disabled={busy} onClick={onDownload}>
          Download
        </button>
        <button disabled={busy} onClick={() => fileRef.current?.click()}>
          Upload…
        </button>
        <input
          ref={fileRef}
          type="file"
          accept=".json,.srtcproj.json"
          style={{ display: "none" }}
          onChange={onFile}
        />
      </div>
      {status && <div className={status.ok ? "save-ok" : "save-err"}>{status.message}</div>}
    </CollapsibleSection>
  );
}
