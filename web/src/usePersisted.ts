import { useEffect, useState } from "react";

// A useState that survives an accidental browser refresh by mirroring to
// localStorage — for small run-config knobs (histories, mode toggles, curve
// selection) only. Never store result payloads here: cache *where* to find a
// result (a job id, a server path), not the result body itself, so a stale
// cache can't show data that no longer matches the backend.
export function usePersisted<T>(key: string, initial: T): [T, (v: T | ((prev: T) => T)) => void] {
  const [value, setValue] = useState<T>(() => {
    try {
      const raw = localStorage.getItem(key);
      return raw !== null ? (JSON.parse(raw) as T) : initial;
    } catch {
      return initial;
    }
  });
  useEffect(() => {
    try {
      localStorage.setItem(key, JSON.stringify(value));
    } catch {
      // localStorage full/unavailable — persistence is best-effort.
    }
  }, [key, value]);
  return [value, setValue];
}
