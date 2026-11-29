// The 401 handler, split out from auth.ts so the API layer can report an expired
// session without importing auth.ts — which imports API_BASE back from api.ts.
// A cycle would work under Vite but is the kind of thing that breaks subtly.

type UnauthorizedHandler = () => void;

let handler: UnauthorizedHandler | null = null;

/**
 * Register what happens when any API call returns 401.
 *
 * A session expires on a timer, so the first sign that it is gone is an ordinary
 * request failing — not something the user did. Routing every 401 through one
 * handler is what turns that into a single "your session expired, sign in again"
 * prompt instead of a scatter of per-panel error messages.
 */
export function setUnauthorizedHandler(fn: UnauthorizedHandler | null): void {
  handler = fn;
}

/** Called by the API layer for any 401 response. */
export function reportUnauthorized(): void {
  handler?.();
}
