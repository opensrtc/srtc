// "◀ name (2 of 5) ▶": steps the 3D overlays (traced rays, adjoint tracks)
// through the detectors they were made for. Stepping SELECTS the detector, so
// the scene highlight, the tree and every overlay move together.
interface Props {
  /// Name of the detector shown.
  name: string;
  /// 1-based position among the detectors that can be stepped through.
  index: number;
  count: number;
  onStep: (step: 1 | -1) => void;
  title?: string;
}

export function DetectorStepper({ name, index, count, onStep, title }: Props) {
  return (
    <div className="detector-stepper" title={title}>
      <button className="mini" disabled={count < 2} onClick={() => onStep(-1)} title="previous detector">
        ◀
      </button>
      <span className="detector-stepper-name">
        {name}
        {count > 1 && index > 0 && (
          <span className="detector-stepper-of">
            {" "}
            ({index} of {count})
          </span>
        )}
      </span>
      <button className="mini" disabled={count < 2} onClick={() => onStep(1)} title="next detector">
        ▶
      </button>
    </div>
  );
}
