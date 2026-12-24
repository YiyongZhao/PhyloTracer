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

from phylotracer.input_checks import (
    RunError,
    describe_exception,
    record_skipped_tree,
    remove_partial_outputs,
    skipped_trees,
    take_skipped_trees_since,
)

logger = logging.getLogger(__name__)

# Values shared by all trees of one command, set once per worker process by
# ``set_worker_context`` (the ``initializer`` of ``map_ordered``).
_WORKER_CONTEXT: dict = {}


def set_worker_context(name: str, context: dict) -> None:
    """Store ``context`` under ``name`` (a module name) for the per-tree tasks."""
    _WORKER_CONTEXT[name] = context


def worker_context(name: str) -> dict:
    """The context stored with ``set_worker_context(name, ...)``."""
    return _WORKER_CONTEXT[name]


def map_ordered(function, items, threads: int = 1, initializer=None, initargs=(), mp_context=None):
    """Yield ``function(item)`` for every item, in input order.

    ``initializer(*initargs)`` runs once per worker process (and once in this
    process when no worker is used) and stores what the function needs for all
    trees. With ``threads`` <= 1 or fewer than two items everything runs in this
    process. ``function`` and ``initializer`` must be module-level functions.
    ``mp_context`` (a ``multiprocessing`` context) chooses how worker processes
    are started; default: the platform default.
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
        with ProcessPoolExecutor(max_workers=workers, initializer=initializer, initargs=initargs,
                                 mp_context=mp_context) as pool:
            for result in pool.map(function, items, chunksize=1):
                yield result
    except BrokenProcessPool as exc:
        raise RunError(
            "A worker process ended unexpectedly (often: not enough memory). "
            "Run again with a smaller --threads value."
        ) from exc


def run_one_tree(body, tree_id, tree_path, stage: str, cleanup=(), *, fatal=()):
    """Run ``body()`` for one gene tree inside a ``map_ordered`` task.

    Returns ``(result, rows)``. ``result`` is what ``body`` returned, or None
    when it raised; an exception is recorded as a skipped tree (category
    ``unexpected_error``, as in a single process) and the files in ``cleanup``
    are removed. ``rows`` are the skipped-tree rows recorded while ``body`` ran;
    the caller adds them with ``extend_skipped_trees`` in input order, so
    skipped_trees.tsv does not depend on the number of processes. Exceptions
    listed in fatal propagate to the caller without being converted to skips.
    """
    start = len(skipped_trees())
    try:
        result = body()
    except fatal:
        raise
    except Exception as exc:
        # one unusable tree must not stop the batch
        record_skipped_tree(tree_id, tree_path, stage, describe_exception(exc))
        remove_partial_outputs(*cleanup)
        result = None
    return result, take_skipped_trees_since(start)
