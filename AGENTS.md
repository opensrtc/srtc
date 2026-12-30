# AGENTS.md

For AI coding agents. Which of these is your task?

**Computing something with SRTC** (a dose, a shield study, a beam test), for someone who
has it installed. Read [`python/src/srtc/GUIDE.md`](python/src/srtc/GUIDE.md), or run
`python -m srtc guide`; it is one page. In short:

- `python -m srtc check` says whether the installation works. In a checkout, install the
  package first with `pip install ./python`.
- Lengths are cm and energies MeV. A dose is over the time unit of the spectrum given.
- Every error has a code and says what to do; `python -m srtc errors CODE` explains it.
- Never guess a material or swap in another one, and quote a statistical error with
  every dose.
- Worked scripts are in [`examples/python/`](examples/python/), the documentation in
  [`docs/python/`](docs/python/README.md).

You do not need to change this repository for that. Write scripts outside `src/`, and do
not rebuild the physics library unless the user asks.

**Changing SRTC itself.** Read [`CLAUDE.md`](CLAUDE.md) first; it applies to every agent.
Work on a branch, open a pull request and stop there: only the maintainer merges. Do not
widen a test limit or scale a result to make a comparison pass.
