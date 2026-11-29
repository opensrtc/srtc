import { CollapsibleSection } from "./CollapsibleSection";
import { DetectorPanel, DetectorsSection } from "./GeometryTree";

// Dedicated tab to manage detectors: add / remove point detectors and edit their name,
// position, and dose-response material. Deck-defined detectors (FC cards) are imported
// on load and are editable here just like GUI-added ones.
export function DetectorsTab({ panel }: { panel: DetectorPanel }) {
  return (
    <CollapsibleSection title="Detectors" className="tabpanel">
      <p className="rayhint">
        Add point detectors and edit their name, position, and dose-response material.
        Detectors defined in the deck are imported here and are fully editable. Choose
        which detectors a run scores on the Raytrace / Adjoint tabs.
      </p>
      <DetectorsSection panel={panel} />
    </CollapsibleSection>
  );
}
