import { useEffect, useState } from "react";

interface Props {
  value: number;
  onCommit: (v: number) => void;
  title?: string;
  className?: string;
  style?: React.CSSProperties;
  placeholder?: string;
  /// Optional bounds enforced at commit time.
  min?: number;
  max?: number;
  /// Greyed out and non-interactive — e.g. while a request that will change
  /// `value` is in flight, so the user doesn't edit from a stale baseline.
  disabled?: boolean;
}

// Numeric field that accepts everything `Number()` can parse — negatives,
// scientific/engineering notation (-1.2, 3e-2, 1.5E6) — without fighting the
// user mid-keystroke. The raw `<input type="number">` + `parseFloat(v) || 0`
// pattern destroyed transitional strings ("-", "1e", "2.5e-") by force-writing
// 0 on every keystroke. This keeps a local string, commits on blur/Enter,
// reverts on Escape, and shows an invalid outline while unparseable.
export function NumField({
  value,
  onCommit,
  title,
  className,
  style,
  placeholder,
  min,
  max,
  disabled,
}: Props) {
  const [text, setText] = useState(String(value));
  const [focused, setFocused] = useState(false);

  // Track external value changes while not editing.
  useEffect(() => {
    if (!focused) setText(String(value));
  }, [value, focused]);

  const parsed = Number(text);
  const valid = text.trim() !== "" && Number.isFinite(parsed);

  const commit = () => {
    if (!valid) {
      setText(String(value)); // revert
      return;
    }
    let v = parsed;
    if (min !== undefined) v = Math.max(min, v);
    if (max !== undefined) v = Math.min(max, v);
    setText(String(v));
    if (v !== value) onCommit(v);
  };

  return (
    <input
      type="text"
      inputMode="decimal"
      className={`${className ?? ""}${valid || !focused ? "" : " numfield-invalid"}`}
      style={style}
      title={title}
      placeholder={placeholder}
      value={text}
      disabled={disabled}
      onFocus={() => setFocused(true)}
      onChange={(e) => setText(e.target.value)}
      onBlur={() => {
        setFocused(false);
        commit();
      }}
      onKeyDown={(e) => {
        if (e.key === "Enter") {
          commit();
          (e.target as HTMLInputElement).blur();
        } else if (e.key === "Escape") {
          setText(String(value));
          (e.target as HTMLInputElement).blur();
        }
      }}
    />
  );
}
