"""Run a per-molecule function on several CPU cores, keeping results in input order."""

from __future__ import annotations

import concurrent.futures as cf
import os
from typing import Callable, Iterable, List, Optional, TypeVar

T = TypeVar("T")
R = TypeVar("R")

MIN_PARALLEL_ITEMS = 500
"""Smaller inputs run on one core: starting worker processes costs about a second."""


def resolve_jobs(jobs: int) -> int:
    """Number of processes for a ``--jobs`` value: ``0`` or less means every core."""
    if jobs <= 0:
        return os.cpu_count() or 1
    return jobs


def parallel_map(
    fn: Callable[[T], R],
    items: Iterable[T],
    jobs: int = 1,
    on_result: Optional[Callable[[int], None]] = None,
) -> List[R]:
    """``[fn(x) for x in items]``, spread over ``jobs`` processes.

    ``fn`` must be a module-level function (or a :func:`functools.partial` of one) and the items
    picklable. The result is identical to the serial loop. ``on_result(n)`` is called with the
    number of items finished so far, for a progress bar.
    """
    data = list(items)
    n_jobs = min(resolve_jobs(jobs), len(data))
    if n_jobs <= 1 or len(data) < MIN_PARALLEL_ITEMS:
        out: List[R] = []
        for x in data:
            out.append(fn(x))
            if on_result:
                on_result(len(out))
        return out
    chunksize = max(1, min(200, len(data) // (n_jobs * 8)))
    out = []
    with cf.ProcessPoolExecutor(max_workers=n_jobs) as pool:
        for r in pool.map(fn, data, chunksize=chunksize):
            out.append(r)
            if on_result:
                on_result(len(out))
    return out


__all__ = ["parallel_map", "resolve_jobs", "MIN_PARALLEL_ITEMS"]
