# Python script examples

Working scripts for the `srtc` Python package. Each one runs as it is, from
this folder or from the repository root, and prints its results.

```bash
pip install -e ./python                       # once, from the repository root
python examples/python/01_detector_grid.py
```

They need the `srtc` engine and a physics library. In a checkout that has been
built (`cargo build --release --features geometry_3d`) both are found
automatically; elsewhere set `SRTC_BIN` and `SRTC_DATA_DIR`, or
`SRTC_DOCKER_IMAGE` to use the Docker bundle — see
[docs/python](../../docs/python/README.md#connect-to-the-engine).

| Script | Shows | Solver |
|---|---|---|
| [`01_detector_grid.py`](01_detector_grid.py) | Detectors generated on a grid inside an electronics box, and a dose map written as CSV | 3D adjoint |
| [`02_transform_results.py`](02_transform_results.py) | Mission totals, a design margin, splits by source and by arriving particle, and an error bar from repeated seeds | 3D adjoint |
| [`03_custom_response.py`](03_custom_response.py) | Three custom responses folded over one run: displacement damage (NIEL), a proton threshold count, and a user-written function | 3D adjoint |
| [`04_geometry_sweep.py`](04_geometry_sweep.py) | Geometry built by a function and swept over material and thickness: a shield trade study | 3D adjoint |
| [`05_forward_beam.py`](05_forward_beam.py) | A proton beam through a degrader onto a device, with a volume tally and a 3D dose map (VTK) | 3D forward |
| [`07_board_dose_map.py`](07_board_dose_map.py) | A grid of parts on a circuit board: dose matrices and colour maps from both methods, and the study saved in one file | Ray trace and 3D adjoint |

`common.py` holds what they share: the bundled AP9 proton and AE9 electron
spectra (350 km, 53°), scaled to one day, and two settings read from the environment:

| Variable | Default | Meaning |
|---|---|---|
| `SRTC_EXAMPLE_HISTORIES` | `20000` | Monte Carlo histories per run. `2000` gives a quick, noisier answer |
| `SRTC_EXAMPLE_OUT` | `out/python_examples/` | Where output files are written |

At the default setting each script takes from a few seconds to about a minute.
The test suite runs every one of them (`python/tests/test_docs.py`), so they
stay working.

The [cookbook](../../docs/python/cookbook.md) walks through each script.
