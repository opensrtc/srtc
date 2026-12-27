import { useEffect, useMemo, useRef, useState } from "react";
import type { MaterialEntry } from "./api";
import { VOID_ENTRY } from "./voidMaterial";

interface Props {
  materials: MaterialEntry[];
  /// Current material id (undefined = none selected; 0 = void, with `allowVoid`).
  value?: number;
  /// Offer "Void (empty space)", for parts. A detector's response has no void.
  allowVoid?: boolean;
  onSelect: (m: MaterialEntry) => void;
  placeholder?: string;
  title?: string;
  /// When set, the dropdown shows a pinned "+ New material…" row; called with
  /// an assign callback so the created material lands on this select's target.
  onNew?: (assign: (m: MaterialEntry) => void) => void;
  /// Greyed out and non-interactive — e.g. while a request that will change
  /// `value` is in flight, so the user doesn't reassign from a stale state.
  disabled?: boolean;
}

/// Library badge for a compendium entry: `prebuilt` (pointwise, 1D) and
/// `adjoint` (multigroup, 3D) say which layers hold it; `not built` says neither
/// does. There is no analytic fallback: assigning an unbuilt material builds it
/// where the server can, and a run on it is refused where it cannot.
function badges(m: MaterialEntry): { label: string; cls: string }[] {
  const out: { label: string; cls: string }[] = [];
  if (m.user) out.push({ label: "user", cls: "matbadge-user" });
  if (m.prebuilt) out.push({ label: "prebuilt", cls: "matbadge-prebuilt" });
  if (m.adjoint_ready) out.push({ label: "adjoint", cls: "matbadge-adjoint" });
  if (!m.prebuilt && !m.adjoint_ready) out.push({ label: "not built", cls: "matbadge-analytic" });
  return out;
}

// Searchable material picker over the FULL compendium (~400 entries — a flat
// <select> is unusable at that size). Type to filter by name or slug; click to
// assign. Badges show which library layers hold the material: `prebuilt`
// (pointwise, 1D forward), `adjoint` (multigroup_coupled.h5, 3D), else
// `not built` (built on assignment where the server can; refused otherwise).
export function MaterialSelect({
  materials,
  value,
  allowVoid,
  onSelect,
  placeholder,
  title,
  onNew,
  disabled,
}: Props) {
  // Id 0 is void in a deck, so a part cannot be given the compendium's id 0.
  const choices = useMemo(
    () => (allowVoid ? [VOID_ENTRY, ...materials.filter((m) => m.id !== 0)] : materials),
    [allowVoid, materials],
  );
  const current = choices.find((m) => m.id === value);
  const [query, setQuery] = useState("");
  const [open, setOpen] = useState(false);
  const rootRef = useRef<HTMLDivElement>(null);

  useEffect(() => {
    if (!open) return;
    const close = (e: MouseEvent) => {
      if (rootRef.current && !rootRef.current.contains(e.target as Node)) setOpen(false);
    };
    window.addEventListener("mousedown", close);
    return () => window.removeEventListener("mousedown", close);
  }, [open]);

  const matches = useMemo(() => {
    const q = query.trim().toLowerCase();
    const list = q
      ? choices.filter(
          (m) => m.name.toLowerCase().includes(q) || m.slug.toLowerCase().includes(q),
        )
      : choices;
    // Fidelity-first ordering, then name.
    return [...list]
      .sort((a, b) => {
        const rank = (m: MaterialEntry) =>
          m === VOID_ENTRY ? -1 : m.prebuilt ? 0 : m.adjoint_ready ? 1 : 2;
        return rank(a) - rank(b) || a.name.localeCompare(b.name);
      })
      .slice(0, 60);
  }, [choices, query]);

  return (
    <div className="matselect" ref={rootRef} title={title}>
      <input
        type="text"
        value={open ? query : current?.name ?? ""}
        placeholder={placeholder ?? (current ? current.name : "search materials…")}
        disabled={disabled}
        onFocus={() => {
          if (disabled) return;
          setOpen(true);
          setQuery("");
        }}
        onChange={(e) => setQuery(e.target.value)}
        onKeyDown={(e) => {
          if (e.key === "Escape") setOpen(false);
          if (e.key === "Enter" && matches.length > 0) {
            onSelect(matches[0]);
            setOpen(false);
            (e.target as HTMLInputElement).blur();
          }
        }}
      />
      {open && (
        <div className="matselect-drop">
          {onNew && (
            <button
              className="matselect-item matselect-new"
              onMouseDown={(e) => e.preventDefault()}
              onClick={() => {
                setOpen(false);
                onNew(onSelect);
              }}
            >
              ＋ New material…
            </button>
          )}
          {matches.map((m) => (
            <button
              key={m.id}
              className={`matselect-item${m.id === value ? " selected" : ""}`}
              onMouseDown={(e) => e.preventDefault() /* keep input focus */}
              onClick={() => {
                onSelect(m);
                setOpen(false);
              }}
            >
              <span className="matselect-name">{m.name}</span>
              {m !== VOID_ENTRY && (
                <span className="matselect-rho">{m.density_g_cm3.toFixed(3)} g/cm³</span>
              )}
              {(m === VOID_ENTRY ? [] : badges(m)).map((b) => (
                <span key={b.label} className={`matbadge ${b.cls}`}>
                  {b.label}
                </span>
              ))}
            </button>
          ))}
          {matches.length === 0 && <div className="matselect-empty">no matches</div>}
        </div>
      )}
    </div>
  );
}
