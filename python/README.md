# srtc — script SRTC from Python

Build geometry, place detectors, run transport and post-process results from
Python. The package drives the `srtc` engine you already have, so a scripted
run gives the same numbers as the same run from the command line.

```python
import srtc

geo = srtc.Geometry()
geo.add_shell(inner_radius=5.0, thickness=0.2, material="aluminum")
geo.add_detector((0, 0, 0), name="centre")

run = srtc.adjoint(geo, {"proton": "ap9.csv", "electron": "ae9.csv"})
print(run.dose("rad"))            # rad per day at each detector
```

Install from a checkout (Python 3.10+, numpy):

```bash
pip install ./python
```

Documentation: [`docs/python/`](../docs/python/README.md). Runnable examples:
[`examples/python/`](../examples/python/).

Using an AI agent (Claude, Codex)? Have it run `python -m srtc guide`.
