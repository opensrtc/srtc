// Sign-in state.
//
// The session lives in an HttpOnly cookie, so this module never sees or stores a
// token — it only asks the server who the caller is. Nothing about the session is
// kept in localStorage: it could not be read anyway, and a stale copy would just
// disagree with the server.
//
// With `SRTC_AUTH=off` (the default for a native dev run) the server reports
// `auth_enabled: false` and answers every route as a single local user. The UI
// then shows no login screen at all, which is what keeps
// scripts/restart_viewer.sh frictionless.

import { API_BASE } from "./api";

export { setUnauthorizedHandler } from "./authEvents";

export interface AuthConfig {
  auth_enabled: boolean;
  /** "disabled" | "open" — whether a Create account button should exist. */
  signup: string;
  min_password_length: number;
}

export interface Me {
  email: string;
  display_name: string | null;
  is_admin: boolean;
  /** False when the server runs without accounts. */
  authenticated: boolean;
}

function url(path: string): string {
  return `${API_BASE}${path}`;
}

/** Read `{error}` out of a failed response, falling back to the status. */
async function errorText(res: Response): Promise<string> {
  try {
    const body = await res.json();
    if (body?.error) return body.error as string;
  } catch {
    /* not JSON */
  }
  return `HTTP ${res.status}`;
}

export async function fetchAuthConfig(): Promise<AuthConfig> {
  const res = await fetch(url("/api/auth/config"));
  if (!res.ok) throw new Error(await errorText(res));
  return res.json();
}

/** Who the server thinks we are, or null when not signed in. */
export async function fetchMe(): Promise<Me | null> {
  const res = await fetch(url("/api/auth/me"));
  if (res.status === 401) return null;
  if (!res.ok) throw new Error(await errorText(res));
  return res.json();
}

export async function login(email: string, password: string): Promise<Me> {
  const res = await fetch(url("/api/auth/login"), {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ email, password }),
  });
  if (!res.ok) throw new Error(await errorText(res));
  return res.json();
}

export async function register(email: string, password: string): Promise<Me> {
  const res = await fetch(url("/api/auth/register"), {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ email, password }),
  });
  if (!res.ok) throw new Error(await errorText(res));
  return res.json();
}

export async function logout(): Promise<void> {
  await fetch(url("/api/auth/logout"), { method: "POST" });
}

export async function changePassword(
  current_password: string,
  new_password: string,
): Promise<void> {
  const res = await fetch(url("/api/auth/change-password"), {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ current_password, new_password }),
  });
  if (!res.ok) throw new Error(await errorText(res));
}

/**
 * Everything this app persists in localStorage, cleared on sign-out.
 *
 * Without this, signing out and signing in as somebody else on a shared browser
 * restores the previous user's geometry from the autosave — their work would
 * appear under another person's account.
 */
export function clearLocalState(): void {
  const drop: string[] = [];
  for (let i = 0; i < localStorage.length; i++) {
    const key = localStorage.key(i);
    if (key && key.startsWith("srtc.")) drop.push(key);
  }
  for (const key of drop) localStorage.removeItem(key);
}
