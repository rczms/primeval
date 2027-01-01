"""Order-preserving process pool helper."""

import math
from collections.abc import Callable, Sequence
from multiprocessing import Pool

from tqdm import tqdm


def parallel_map[T, R](func: Callable[[T], R], items: Sequence[T], threads: int) -> list[R]:
    """Apply ``func`` to all items on ``threads`` processes, keeping the input order."""
    if threads <= 1 or len(items) <= 1:
        return [func(item) for item in items]
    # One batch per process, so that ``func`` and its bound context are pickled once each.
    chunksize = math.ceil(len(items) / threads)
    with Pool(min(threads, len(items))) as pool:
        return list(tqdm(pool.imap(func, items, chunksize), total=len(items), disable=None))
