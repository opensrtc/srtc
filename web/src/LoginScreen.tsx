// The sign-in wall.
//
// Shown instead of the app when the server requires accounts and nobody is
// signed in, and again as a modal when a session expires mid-session — in that
// case the app stays mounted behind it, so an expired login does not throw away
// the geometry someone is halfway through building.

import { useEffect, useRef, useState } from "react";

import type { AuthConfig, Me } from "./auth";
import { login, register } from "./auth";

interface Props {
  config: AuthConfig;
  onSignedIn: (me: Me) => void;
  /**
   * Set when an existing session expired rather than this being a cold start.
   * Changes the wording and lets the app render behind the modal.
   */
  expired?: boolean;
}

export function LoginScreen({ config, onSignedIn, expired }: Props) {
  const signupAllowed = config.signup !== "disabled";
  const [mode, setMode] = useState<"login" | "register">("login");
  const [email, setEmail] = useState("");
  const [password, setPassword] = useState("");
  const [confirm, setConfirm] = useState("");
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const emailRef = useRef<HTMLInputElement>(null);

  useEffect(() => {
    emailRef.current?.focus();
  }, []);

  const registering = mode === "register" && signupAllowed;

  async function submit(e: React.FormEvent) {
    e.preventDefault();
    if (busy) return;
    setError(null);

    if (registering) {
      if (password !== confirm) {
        setError("the two passwords do not match");
        return;
      }
      if (password.length < config.min_password_length) {
        setError(`password must be at least ${config.min_password_length} characters`);
        return;
      }
    }

    setBusy(true);
    try {
      const me = registering ? await register(email, password) : await login(email, password);
      onSignedIn(me);
    } catch (err) {
      setError(err instanceof Error ? err.message : String(err));
      // Keep the address so a typo'd password does not mean retyping both.
      setPassword("");
      setConfirm("");
    } finally {
      setBusy(false);
    }
  }

  return (
    <div className="auth-overlay">
      <form className="auth-modal" onSubmit={submit}>
        <div className="auth-brand">SRTC</div>
        <div className="auth-sub">Space Radiation Transport Code</div>

        {expired && (
          <div className="auth-notice">Your session expired. Sign in to continue.</div>
        )}

        <label className="auth-field">
          <span>Email</span>
          <input
            ref={emailRef}
            type="email"
            autoComplete="username"
            value={email}
            onChange={(e) => setEmail(e.target.value)}
            required
          />
        </label>

        <label className="auth-field">
          <span>Password</span>
          <input
            type="password"
            autoComplete={registering ? "new-password" : "current-password"}
            value={password}
            onChange={(e) => setPassword(e.target.value)}
            required
          />
        </label>

        {registering && (
          <label className="auth-field">
            <span>Confirm password</span>
            <input
              type="password"
              autoComplete="new-password"
              value={confirm}
              onChange={(e) => setConfirm(e.target.value)}
              required
            />
          </label>
        )}

        {registering && (
          <div className="auth-hint">
            At least {config.min_password_length} characters. Length is all that is
            required — no symbol rules.
          </div>
        )}

        {error && <div className="save-err auth-error">{error}</div>}

        <button className="auth-submit" type="submit" disabled={busy}>
          {busy ? "Working…" : registering ? "Create account" : "Sign in"}
        </button>

        {signupAllowed ? (
          <button
            type="button"
            className="auth-switch"
            onClick={() => {
              setMode(registering ? "login" : "register");
              setError(null);
            }}
          >
            {registering ? "I already have an account" : "Create an account"}
          </button>
        ) : (
          // Accounts are admin-created on this server, so offering a Create
          // button that can only ever 403 would be worse than saying why.
          <div className="auth-hint auth-closed">
            Accounts are created by an administrator. Ask for one if you do not
            have it yet.
          </div>
        )}
      </form>
    </div>
  );
}
