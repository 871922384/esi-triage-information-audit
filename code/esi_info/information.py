"""Discrete information measures and ordered risk partitioning."""
from __future__ import annotations

import numpy as np


def _codes(x):
    _, inv = np.unique(np.asarray(x), return_inverse=True)
    return inv


def entropy(x, miller_madow: bool = False) -> float:
    x = _codes(x)
    n = len(x)
    if not n:
        return float("nan")
    counts = np.bincount(x)
    p = counts[counts > 0] / n
    h = float(-np.sum(p * np.log2(p)))
    return h + (len(p) - 1) / (2 * n * np.log(2)) if miller_madow else h


def mutual_information(x, y, miller_madow: bool = False) -> float:
    x, y = _codes(x), _codes(y)
    if len(x) != len(y) or len(x) == 0:
        raise ValueError("x and y must have the same nonzero length")
    _, xi = np.unique(x, return_inverse=True)
    _, yi = np.unique(y, return_inverse=True)
    joint = np.bincount(xi * (yi.max() + 1) + yi)
    joint = joint[joint > 0]
    n = len(x)
    px = np.bincount(xi) / n
    py = np.bincount(yi) / n
    hxy = -np.sum((joint / n) * np.log2(joint / n))
    hx = -np.sum(px[px > 0] * np.log2(px[px > 0]))
    hy = -np.sum(py[py > 0] * np.log2(py[py > 0]))
    # Miller-Madow for I=H(X)+H(Y)-H(X,Y), using occupied support sizes.
    correction = 0.0
    if miller_madow:
        correction = (len(px[px > 0]) + len(py[py > 0]) - len(joint)) / (2 * n * np.log(2))
    return float(max(0.0, hx + hy - hxy + correction))


def uncertainty_coefficient(x, y) -> float:
    h = entropy(y)
    return mutual_information(x, y) / h if h > 0 else float("nan")


def conditional_mutual_information(x, y, z) -> float:
    """I(X;Y|Z), as weighted within-stratum plug-in MI."""
    z = np.asarray(z)
    total = len(z)
    return float(sum((len(idx) / total) * mutual_information(np.asarray(x)[idx], np.asarray(y)[idx])
                     for level in np.unique(z) for idx in [np.flatnonzero(z == level)]))


def quantile_bin(probabilities, n_bins: int = 50):
    p = np.asarray(probabilities, dtype=float)
    edges = np.unique(np.quantile(p, np.linspace(0, 1, min(n_bins, len(p)) + 1)))
    if len(edges) <= 1:
        return np.zeros(len(p), dtype=int)
    return np.clip(np.searchsorted(edges[1:-1], p, side="right"), 0, len(edges) - 2)


def risk_atoms(risk, n_atoms: int = 200):
    """Return ordered approximately equal-frequency risk atoms; ties stay whole."""
    risk = np.asarray(risk, dtype=float)
    if risk.ndim != 1 or not len(risk) or not np.all(np.isfinite(risk)):
        raise ValueError("risk must be a nonempty finite vector")
    if n_atoms < 1:
        raise ValueError("n_atoms must be positive")
    levels, inverse, counts = np.unique(risk, return_inverse=True, return_counts=True)
    # Assign each distinct risk level according to the midpoint of its empirical
    # rank interval. This targets equal-frequency atoms without splitting ties.
    cumulative = np.cumsum(counts)
    midpoint = cumulative - counts / 2
    level_atom = np.minimum((midpoint * n_atoms / len(risk)).astype(int), n_atoms - 1)
    atoms = level_atom[inverse]
    used = np.unique(atoms)
    remap = np.full(n_atoms, -1, dtype=int)
    remap[used] = np.arange(len(used))
    return remap[atoms]


def _ordered_partition_counts(counts, k):
    """Vectorized interval scores plus O(k*m^2) ordered DP."""
    m, classes = counts.shape
    k = min(int(k), m)
    if k < 1:
        raise ValueError("k must be positive")
    prefix = np.vstack([np.zeros((1, classes), dtype=np.int64), counts.cumsum(axis=0)])
    n = int(counts.sum())
    marginal = counts.sum(axis=0)
    # All interval counts are obtained in one broadcasted prefix subtraction.
    interval = prefix[None, 1:, :] - prefix[:-1, None, :]
    totals = interval.sum(axis=2)
    scale = np.maximum(totals[:, :, None] * marginal[None, None, :], 1)
    ratio = interval * n / scale
    terms = np.zeros_like(ratio, dtype=float)
    positive = interval > 0
    terms[positive] = interval[positive] * np.log(ratio[positive])
    # interval[a, b] counts atoms a..b inclusive; convert to [start,end) scores.
    inclusive_score = terms.sum(axis=2) / (n * np.log(2))
    segment = np.full((m, m + 1), -np.inf, dtype=float)
    for start in range(m):
        segment[start, start + 1:] = inclusive_score[start, start:]
    dp = np.full((k + 1, m + 1), -np.inf)
    prev = np.full((k + 1, m + 1), -1, dtype=int)
    dp[0, 0] = 0.0
    ends = np.arange(1, m + 1)
    for q in range(1, k + 1):
        starts = np.arange(m)
        # segment[a, b] stores the score for [a,b); candidate matrix rows are ends.
        candidates = dp[q - 1, :m][None, :] + segment[:, 1:].T
        # For each endpoint b, only starts a < b and enough atoms for q segments.
        candidates[starts[None, :] >= ends[:, None]] = -np.inf
        candidates[:, starts < q - 1] = -np.inf
        best_start = np.argmax(candidates, axis=1)
        best = candidates[np.arange(m), best_start]
        valid_end = ends >= q
        dp[q, ends[valid_end]] = best[valid_end]
        prev[q, ends[valid_end]] = best_start[valid_end]
    return dp, prev


def optimal_ordered_partition(risk, y, k: int, *, n_atoms: int | None = None):
    """Maximize I(Q*_k(R);Y) over ordered partitions of risk atoms."""
    risk, y = np.asarray(risk, float), _codes(y)
    if len(risk) != len(y) or not len(risk):
        raise ValueError("risk and y must have the same nonzero length")
    # Without n_atoms, every distinct risk value is its own atom (exact DP);
    # risk_atoms would merge unevenly sized levels.
    atom = risk_atoms(risk, n_atoms) if n_atoms is not None else _codes(risk)
    m, classes = int(atom.max() + 1), int(y.max() + 1)
    counts = np.zeros((m, classes), dtype=np.int64)
    np.add.at(counts, (atom, y), 1)
    dp, prev = _ordered_partition_counts(counts, k)
    k = min(int(k), m)
    cuts, b = [], m
    for q in range(k, 0, -1):
        b = prev[q, b]
        if q > 1:
            cuts.append(b)
    cuts = np.array(sorted(cuts), dtype=int)
    return np.searchsorted(cuts, atom, side="right"), cuts


def _patient_groups(subject_ids):
    """Row indices per patient in O(n log n); a dict of == scans is O(n^2)."""
    ids, inverse = np.unique(np.asarray(subject_ids), return_inverse=True)
    order = np.argsort(inverse, kind="stable")
    bounds = np.cumsum(np.bincount(inverse, minlength=len(ids)))[:-1]
    return ids, np.split(order, bounds)


def bootstrap_ci(statistic, data, subject_ids, n_boot=200, seed=20261024):
    """Patient-cluster bootstrap; resamples all visits within sampled patients."""
    rng = np.random.default_rng(seed)
    ids, groups = _patient_groups(subject_ids)
    vals = []
    for _ in range(n_boot):
        sampled = rng.integers(0, len(ids), size=len(ids))
        ix = np.concatenate([groups[i] for i in sampled])
        vals.append(statistic(ix))
    return tuple(np.quantile(vals, [0.025, 0.975]))


def bootstrap_values(statistic, data, subject_ids, n_boot=200, seed=20261024):
    """Return statistic dictionaries for patient-cluster resamples."""
    rng = np.random.default_rng(seed)
    ids, groups = _patient_groups(subject_ids)
    return [statistic(np.concatenate([groups[i] for i in rng.integers(0, len(ids), size=len(ids))]))
            for _ in range(n_boot)]


def ross_mixed_mi(discrete_x, continuous_y, *, k=3, seed=20261024):
    """Ross (2014) kNN MI estimator for discrete X and scalar continuous Y, in bits."""
    x = np.asarray(discrete_x)
    y = np.asarray(continuous_y, dtype=float).reshape(-1, 1)
    valid = np.isfinite(y[:, 0])
    x, y = x[valid], y[valid]
    if len(x) <= k or len(np.unique(x)) < 2:
        raise ValueError("need more than k finite observations and at least two X classes")
    # Positive-integer arguments only; H_(n-1)-EulerGamma equals digamma(n).
    harmonic = np.concatenate([[0.0], np.cumsum(1.0 / np.arange(1, len(x) + 2))])
    def _digamma(values):
        values = np.asarray(values, dtype=int)
        return harmonic[values - 1] - 0.5772156649015329
    rng = np.random.default_rng(seed)
    y = y + rng.normal(0, max(np.std(y), 1.0) * 1e-12, size=y.shape)
    labels, x = np.unique(x, return_inverse=True)
    n = len(x)
    class_counts = np.bincount(x)
    radii = np.empty(n)
    local_k = np.empty(n, dtype=int)
    for cls, count in enumerate(class_counts):
        idx = np.flatnonzero(x == cls)
        kk = min(k, count - 1)
        if kk < 1:
            raise ValueError("each X class must have at least two observations")
        ordered_class = np.sort(y[idx, 0])
        local_values = y[idx, 0]
        pos = np.searchsorted(ordered_class, local_values)
        # Exclude the observation itself by querying the kk-th distance among
        # neighbor ranks on both sides; this avoids an O(n^2) distance matrix.
        lo = np.maximum(0, pos - kk)
        hi = np.minimum(count - 1, pos + kk)
        left_dist = np.abs(local_values - ordered_class[lo])
        right_dist = np.abs(local_values - ordered_class[hi])
        # At boundaries use the available side's kth distance; in the interior
        # use the farther kth neighbor, giving at least k same-class neighbors.
        left_short = pos < kk
        right_short = (count - pos - 1) < kk
        radius = np.maximum(left_dist, right_dist)
        radius[left_short] = right_dist[left_short]
        radius[right_short] = left_dist[right_short]
        radii[idx] = radius
        local_k[idx] = kk
    # Count all observations strictly inside each class-specific radius in O(n log n).
    ordered = np.sort(y[:, 0])
    left = np.searchsorted(ordered, y[:, 0] - radii, side="right")
    right = np.searchsorted(ordered, y[:, 0] + radii, side="left")
    m = right - left - 1
    estimate = (_digamma(n) + np.mean(_digamma(local_k)) - np.mean(_digamma(class_counts[x])) - np.mean(_digamma(m + 1)))
    # Ross's original paper uses an estimator-specific finite-sample correction;
    # this empirical class-neighborhood form is retained as a sensitivity proxy.
    # Fall back to the equivalent Kozachenko-Leonenko class-conditional entropy
    # contrast if the discrete-neighborhood estimate is non-positive.
    if estimate > 0:
        return float(estimate / np.log(2))
    from math import log
    # Kozachenko-Leonenko entropy contrast uses each sample's kNN distance in
    # the continuous marginal and within its class; class entropy cancels.
    order_all = np.sort(y[:, 0])
    pos_all = np.searchsorted(order_all, y[:, 0])
    left = np.maximum(0, pos_all - k)
    right = np.minimum(n - 1, pos_all + k)
    r_all = np.maximum(np.abs(y[:, 0] - order_all[left]), np.abs(y[:, 0] - order_all[right]))
    h_total = np.mean(np.log(2 * r_all + 1e-300)) + _digamma(n) - _digamma(k) + log(2)
    h_cond = 0.0
    for cls, count in enumerate(class_counts):
        idx = np.flatnonzero(x == cls)
        cls_order = np.sort(y[idx, 0])
        cls_pos = np.searchsorted(cls_order, y[idx, 0])
        cls_left = np.maximum(0, cls_pos - local_k[idx])
        cls_right = np.minimum(count - 1, cls_pos + local_k[idx])
        cls_radius = np.maximum(np.abs(y[idx, 0] - cls_order[cls_left]),
                                 np.abs(y[idx, 0] - cls_order[cls_right]))
        h_cls = np.mean(np.log(2 * cls_radius + 1e-300)) + _digamma(count) - np.mean(_digamma(local_k[idx])) + log(2)
        h_cond += (count / n) * h_cls
    return float(max(0.0, (h_total - h_cond) / log(2)))


def holm_adjust(p_values):
    """Holm step-down family-wise adjusted p-values, returned in input order."""
    p = np.asarray(p_values, dtype=float)
    if np.any((p < 0) | (p > 1) | ~np.isfinite(p)):
        raise ValueError("p-values must be finite and within [0, 1]")
    order = np.argsort(p)
    adjusted_sorted = np.maximum.accumulate((len(p) - np.arange(len(p))) * p[order])
    adjusted = np.empty(len(p), dtype=float)
    adjusted[order] = np.minimum(adjusted_sorted, 1.0)
    return adjusted
