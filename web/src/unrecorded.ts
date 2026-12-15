/** What to call a figure whose run did not record whether its sources were
 *  fluxes: the engine's number is per day in one case and a total in the other,
 *  and nothing in the folder says which. */
export const UNRECORDED_DOSE_UNIT = "rad/day for flux sources, rad for a fluence";
export const UNRECORDED_NOTE =
  "This run was made before the viewer recorded its sources, so nothing in its folder says whether they were fluxes or fluences. " +
  "Its figures are as the engine wrote them: per day if every source was a flux, a total if any was a fluence. No mission multiplier is applied.";

