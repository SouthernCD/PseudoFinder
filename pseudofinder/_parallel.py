"""Bounded task scheduling for miniprot windows."""

from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from itertools import islice


def completed_windows(windows, scan, workers):
    """Yield each window result as soon as it completes."""
    remaining = iter(windows)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        pending = {pool.submit(scan, window) for window in islice(remaining, workers * 2)}
        while pending:
            completed, pending = wait(pending, return_when=FIRST_COMPLETED)
            results = [future.result() for future in completed]
            # Keep one window queued per worker so collecting results does not idle the pool.
            pending.update(pool.submit(scan, window) for window in islice(remaining, len(completed)))
            yield from results
