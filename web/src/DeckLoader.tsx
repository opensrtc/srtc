import { useRef, useState } from "react";
import type { LoadRequest } from "./api";

interface Props {
  onLoad: (req: LoadRequest) => void;
  loading: boolean;
}

// Load geometry either from an uploaded deck file or a server-side path.
export function DeckLoader({ onLoad, loading }: Props) {
  const [path, setPath] = useState("");
  const fileRef = useRef<HTMLInputElement>(null);

  const onFile = async (e: React.ChangeEvent<HTMLInputElement>) => {
    const file = e.target.files?.[0];
    if (!file) return;
    const deck_text = await file.text();
    onLoad({ deck_text });
  };

  return (
    <div className="overlay deck-loader">
      <input
        type="text"
        value={path}
        onChange={(e) => setPath(e.target.value)}
        placeholder="server path to .mcnp / .deck"
        onKeyDown={(e) => {
          if (e.key === "Enter" && path.trim()) onLoad({ path: path.trim() });
        }}
      />
      <button disabled={loading || !path.trim()} onClick={() => onLoad({ path: path.trim() })}>
        {loading ? "Loading…" : "Load path"}
      </button>
      <div className="sep" />
      <button disabled={loading} onClick={() => fileRef.current?.click()}>
        Upload deck
      </button>
      <input
        ref={fileRef}
        type="file"
        accept=".mcnp,.deck,.txt,.i"
        style={{ display: "none" }}
        onChange={onFile}
      />
    </div>
  );
}
