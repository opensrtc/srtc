// Cell-card densities follow MCNP: negative is g/cm³, positive is atoms/b-cm.
// Before 0.1.7 the viewer wrote g/cm³ as a positive number and read either
// sign as g/cm³, so a deck saved by an older viewer has to be re-signed before
// it is parsed again. That is all this file does.

/// Rewrite every positive cell-card density in `deck` as negative. A cell card
/// is `<cell> <material> <density> <region…>` with integer cell and material
/// ids and a non-void material; surface cards (a mnemonic second), comments and
/// detector cards are left alone. Only for decks written under the old rule.
export function signLegacyCellDensities(deck: string): string {
  return deck
    .split("\n")
    .map((line) => {
      const card = line.split("$")[0];
      const m = /^(\s*\d+\s+)(\d+)(\s+)(\d*\.?\d+(?:[eE][-+]?\d+)?)(?=\s+\S)/.exec(card);
      if (!m || Number(m[2]) === 0 || !(Number(m[4]) > 0)) return line;
      const head = m[1] + m[2] + m[3];
      return head + "-" + line.slice(head.length);
    })
    .join("\n");
}
