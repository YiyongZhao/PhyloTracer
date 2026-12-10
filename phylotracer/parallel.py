"""Run a per-tree function on several processes and keep the input order.

The functions that use this module are written so that one gene tree is
processed without any state shared with other trees. The results are consumed
in the order of the input list, so every output file is byte-identical for any
number of worker processes.
"""
from __future__ import annotations

import logging
from concurrent.futures import ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool

from phylotracer.input_checks import RunError

logger = logging.getLogger(__name__)


def map_ordered(function, items, threads: int = 1, initializer=None, initargs=()):
    """Yield ``function(item)`` for every item, in input order.

    ``initializer(*initargs)`` runs once per worker process (and once in this
    process when no worker is used) and stores what the function needs for all
    trees. With ``threads`` <= 1 or fewer than two items everything runs in this
    process. ``function`` and ``initializer`` must be module-level functions.
    """
    items = list(items)
    threads = max(1, int(threads or 1))
    if threads == 1 or len(items) < 2:
        if initializer is not None:
            initializer(*initargs)
        for item in items:
            yield function(item)
        return

    workers = min(threads, len(items))
    logger.info("Using %d worker processes for %d trees.", workers, len(items))
    try:
        with ProcessPoolExecutor(max_workers=workers, initializer=initializer, initargs=initargs) as pool:
            for result in pool.map(function, items, chunksize=1):
                yield result
    except BrokenProcessPool as exc:
        raise RunError(
            "A worker process ended unexpectedly (often: not enough memory). "
            "Run again with a smaller --threads value."
        ) from exc
