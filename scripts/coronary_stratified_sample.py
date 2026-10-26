"""Geometry-only stratified node sampling with explicit inclusion probabilities."""
import numpy as np


def allocate(counts, total, minimum):
    counts = np.asarray(counts)
    if (counts.ndim != 1 or not 1 <= len(counts) <= 31 or counts.dtype.kind not in 'iu'
            or type(total) is not int or type(minimum) is not int
            or not 1 <= minimum <= total <= 8192 or np.any(counts < minimum)
            or np.any(counts > 1_000_000) or int(counts.sum()) > 1_000_000
            or total < minimum*len(counts) or total > int(counts.sum())):
        raise ValueError('invalid stratified sampling capacity')
    remaining = total-minimum*len(counts)
    capacity = counts.astype(np.int64)-minimum
    if remaining == 0:
        return np.full(len(counts), minimum, dtype=np.int64)
    # Integer largest remainders avoid platform-dependent floating-point ties.
    numerator = remaining*capacity
    quota = minimum+numerator//capacity.sum()
    order = np.lexsort((np.arange(len(counts)), -(numerator % capacity.sum())))
    quota[order[:total-int(quota.sum())]] += 1
    if quota.sum() != total or np.any(quota > counts):
        raise ValueError('stratified allocation invariant')
    return quota


def sample(interior, owner, labels, total=2048, minimum=32, seed=20261092):
    interior, owner, labels = map(np.asarray, (interior, owner, labels))
    if (interior.ndim != 1 or owner.ndim != 1 or labels.ndim != 1
            or any(x.dtype.kind not in 'iu' for x in [interior, owner, labels])
            or not 1 <= len(owner) <= 1_000_000 or len(interior) == 0
            or np.any(interior >= len(owner)) or np.any(interior < 0)
            or np.any(interior[1:] <= interior[:-1])
            or len(labels) == 0 or np.any(labels < 0) or np.any(labels[1:] <= labels[:-1])
            or not np.isin(owner[interior], labels).all()
            or type(seed) is not int or not 0 <= seed < 2**32):
        raise ValueError('invalid geometry strata')
    counts = np.array([np.count_nonzero(owner[interior] == label) for label in labels])
    quotas = allocate(counts, total, minimum)
    selected, probabilities = [], []
    for label, count, quota in zip(labels, counts, quotas, strict=True):
        candidates = interior[owner[interior] == label]
        rng = np.random.default_rng(np.random.SeedSequence([seed, int(label)]))
        chosen = rng.choice(candidates, int(quota), replace=False)
        selected.extend(chosen); probabilities.extend([float(quota/count)]*int(quota))
    order = np.argsort(selected)
    return np.asarray(selected, dtype=np.uint32)[order], np.asarray(probabilities)[order], counts, quotas


def nodal_volumes(points, cells):
    points, cells = np.asarray(points), np.asarray(cells)
    if (points.ndim != 2 or points.shape[1] != 3 or not 4 <= len(points) <= 1_000_000
            or cells.ndim != 2 or cells.shape[1] != 4 or not 1 <= len(cells) <= 5_000_000
            or cells.dtype.kind not in 'iu' or np.any(cells < 0) or np.any(cells >= len(points))
            or not np.isfinite(points).all()):
        raise ValueError('invalid volume quadrature geometry')
    weights = np.zeros(len(points), dtype=np.float64)
    for begin in range(0, len(cells), 50000):
        chunk = cells[begin:begin+50000]; p = points[chunk]
        volume = np.abs(np.linalg.det(p[:, 1:]-p[:, :1]))/6
        if not np.isfinite(volume).all() or np.any(volume <= 0):
            raise ValueError('invalid tetrahedral volume')
        np.add.at(weights, chunk.ravel(), np.repeat(volume/4, 4))
    return weights
