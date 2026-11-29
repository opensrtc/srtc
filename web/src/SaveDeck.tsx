import { useState } from "react";
import { CollapsibleSection } from "./CollapsibleSection";

interface Props {
  defaultPath: string;
  busy: boolean;
  status: { ok: boolean; message: string } | null;
  /// Geometry/detectors changed since the last save — show an "unsaved" nudge.
  dirty?: boolean;
  onSaveServer: (path: string) => void;
  onDownload: () => void;
}

// Save the base deck + GUI-added geometry, either to a server-side path or as a
// browser download.
export function SaveDeck({ defaultPath, busy, status, dirty, onSaveServer, onDownload }: Props) {
  const [path, setPath] = useState(defaultPath);
  return (
    <CollapsibleSection title="Save deck" className="savedeck">
      {dirty && (
        <div className="rayhint" style={{ color: "#e0a53a" }}>
          Unsaved geometry — save your deck to keep this model.
        </div>
      )}
      <div className="row">
        <input
          type="text"
          className="savepath"
          value={path}
          onChange={(e) => setPath(e.target.value)}
          placeholder="server path, e.g. out/edited.mcnp"
        />
      </div>
      <div className="row">
        <button disabled={busy || !path.trim()} onClick={() => onSaveServer(path.trim())}>
          Save to server
        </button>
        <button disabled={busy} onClick={onDownload}>
          Download
        </button>
      </div>
      {status && (
        <div className={status.ok ? "save-ok" : "save-err"}>{status.message}</div>
      )}
    </CollapsibleSection>
  );
}
