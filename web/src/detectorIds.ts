// Point-detector ids are POSITIONAL, not stable.
//
// The backend numbers detectors as it builds the scene: the deck's own
// detectors first, then the viewer's user detectors in list order (see
// `detector_views` in crates/viewer-server/src/scene.rs). Deleting one
// therefore renumbers every detector after it — id 4 becomes id 3, and so on.
//
// Everything the frontend keys by that id (the current selection, the
// per-detector dose-response material) must be shifted to match, or it stays
// pointing at the id rather than at the detector: after deleting detector 3,
// the selection silently re-binds to what used to be detector 4, and the
// response material assigned to 3 is silently applied to it. Both are quiet
// wrong answers, which is worse than an obvious one — a dose tally scored in
// the wrong response material looks perfectly plausible.

/// Re-key an id-indexed map across the deletion of `removedId`: the deleted
/// entry is dropped and every entry above it moves down one, exactly as the
/// backend renumbers the detectors themselves.
export function shiftDetectorKeys<T>(
  map: Record<number, T>,
  removedId: number,
): Record<number, T> {
  const next: Record<number, T> = {};
  for (const [key, value] of Object.entries(map)) {
    const id = Number(key);
    if (id === removedId) continue;
    next[id > removedId ? id - 1 : id] = value;
  }
  return next;
}

/// The same shift for the current selection. Deleting the selected detector
/// clears the selection (there is nothing to show properties for); deleting
/// one below it follows the same detector to its new id.
export function shiftSelectedDetector(
  selected: number | null,
  removedId: number,
): number | null {
  if (selected === null) return null;
  if (selected === removedId) return null;
  return selected > removedId ? selected - 1 : selected;
}
