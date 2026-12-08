"""Run many cases: parameter sweeps and repeated seeds."""

from __future__ import annotations

import itertools
from concurrent.futures import ThreadPoolExecutor
from typing import Callable, Mapping, Sequence

from .results import AdjointResult


def sweep(fn: Callable, parameters: Mapping[str, Sequence], *, parallel: int = 1) -> list[tuple[dict, object]]:
    """Call ``fn(**case)`` for every combination of ``parameters``.

    Returns ``[(case, result), ...]`` in order. ``parallel`` runs that many
    cases at once; each engine run already uses every core, so raise it only
    for small cases or after limiting ``Engine(jobs=...)``.

    >>> def case(thickness_cm, material):
    ...     geo = build(thickness_cm, material)       # your function
    ...     return srtc.adjoint(geo, spectra).dose()[0]
    >>> table = srtc.sweep(case, {"thickness_cm": [0.1, 0.2, 0.5], "material": ["aluminum", "tungsten"]})
    """
    names = list(parameters)
    cases = [dict(zip(names, values)) for values in itertools.product(*(parameters[n] for n in names))]
    if parallel <= 1:
        return [(case, fn(**case)) for case in cases]
    with ThreadPoolExecutor(parallel) as pool:
        results = list(pool.map(lambda c: fn(**c), cases))
    return list(zip(cases, results))


def replicate(fn: Callable[[int], AdjointResult], seeds: "int | Sequence[int]" = 4, *, parallel: int = 1) -> AdjointResult:
    """Run ``fn(seed)`` for several seeds and combine the results into one with
    a standard error from the spread between runs.

    ``seeds`` is a count (seeds 1..N) or an explicit list.

    >>> result = srtc.replicate(lambda seed: srtc.adjoint(geo, spectra, seed=seed), 8)
    >>> result.dose(), result.dose_se()
    """
    seed_list = list(range(1, seeds + 1)) if isinstance(seeds, int) else list(seeds)
    if parallel <= 1:
        runs = [fn(s) for s in seed_list]
    else:
        with ThreadPoolExecutor(parallel) as pool:
            runs = list(pool.map(fn, seed_list))
    return AdjointResult.combine(runs)
