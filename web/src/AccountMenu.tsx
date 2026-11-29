// Signed-in identity, in the top-left of the menu bar next to the brand.

import { useEffect, useRef, useState } from "react";

import type { Me } from "./auth";
import { changePassword } from "./auth";

interface Props {
  me: Me;
  minPasswordLength: number;
  onSignOut: () => void;
}

export function AccountMenu({ me, minPasswordLength, onSignOut }: Props) {
  const [open, setOpen] = useState(false);
  const [changing, setChanging] = useState(false);
  const ref = useRef<HTMLDivElement>(null);

  // Same outside-click-to-close behaviour as the File/Insert menus.
  useEffect(() => {
    if (!open) return;
    const onDown = (e: MouseEvent) => {
      if (ref.current && !ref.current.contains(e.target as Node)) setOpen(false);
    };
    document.addEventListener("mousedown", onDown);
    return () => document.removeEventListener("mousedown", onDown);
  }, [open]);

  // The email is the identity, but a long one would push the numbered workflow
  // buttons off screen, so show the local part and keep the full address in the
  // tooltip and the open menu.
  const short = me.display_name || me.email.split("@")[0];

  return (
    <div className="menubar-menu menubar-account" ref={ref}>
      <button
        className={`menubar-item${open ? " open" : ""}`}
        onClick={() => setOpen((v) => !v)}
        title={me.email}
      >
        {short}
        {me.is_admin && <span className="account-admin">admin</span>}
      </button>

      {open && (
        <div className="menubar-drop">
          <div className="menubar-drophead">{me.email}</div>
          <div className="menubar-dropsep" />
          <button
            className="menubar-dropitem"
            onClick={() => {
              setChanging(true);
              setOpen(false);
            }}
          >
            Change password…
          </button>
          <button
            className="menubar-dropitem"
            onClick={() => {
              setOpen(false);
              onSignOut();
            }}
          >
            Sign out
          </button>
        </div>
      )}

      {changing && (
        <ChangePasswordDialog
          minLength={minPasswordLength}
          onClose={() => setChanging(false)}
        />
      )}
    </div>
  );
}

function ChangePasswordDialog({
  minLength,
  onClose,
}: {
  minLength: number;
  onClose: () => void;
}) {
  const [current, setCurrent] = useState("");
  const [next, setNext] = useState("");
  const [confirm, setConfirm] = useState("");
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [done, setDone] = useState(false);

  async function submit(e: React.FormEvent) {
    e.preventDefault();
    setError(null);
    if (next !== confirm) {
      setError("the two new passwords do not match");
      return;
    }
    if (next.length < minLength) {
      setError(`password must be at least ${minLength} characters`);
      return;
    }
    setBusy(true);
    try {
      await changePassword(current, next);
      setDone(true);
    } catch (err) {
      setError(err instanceof Error ? err.message : String(err));
    } finally {
      setBusy(false);
    }
  }

  return (
    <div className="auth-overlay" onMouseDown={(e) => e.target === e.currentTarget && onClose()}>
      <form className="auth-modal" onSubmit={submit}>
        <div className="popup-title">Change password</div>

        {done ? (
          <>
            <div className="save-ok">
              Password changed. Every other signed-in browser has been signed out.
            </div>
            <button className="auth-submit" type="button" onClick={onClose}>
              Close
            </button>
          </>
        ) : (
          <>
            <label className="auth-field">
              <span>Current password</span>
              <input
                type="password"
                autoComplete="current-password"
                value={current}
                onChange={(e) => setCurrent(e.target.value)}
                required
              />
            </label>
            <label className="auth-field">
              <span>New password</span>
              <input
                type="password"
                autoComplete="new-password"
                value={next}
                onChange={(e) => setNext(e.target.value)}
                required
              />
            </label>
            <label className="auth-field">
              <span>Confirm new password</span>
              <input
                type="password"
                autoComplete="new-password"
                value={confirm}
                onChange={(e) => setConfirm(e.target.value)}
                required
              />
            </label>
            <div className="auth-hint">
              At least {minLength} characters. Changing it signs out every other
              browser.
            </div>
            {error && <div className="save-err auth-error">{error}</div>}
            <div className="row">
              <button className="auth-submit" type="submit" disabled={busy}>
                {busy ? "Working…" : "Change password"}
              </button>
              <button type="button" onClick={onClose}>
                Cancel
              </button>
            </div>
          </>
        )}
      </form>
    </div>
  );
}
