import sys
import time
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from esi_info.information import (entropy, mutual_information, optimal_ordered_partition,
                                  ross_mixed_mi, holm_adjust, risk_atoms)
from esi_info.analysis import _metrics


def test_known_joint_distribution_analytic_mi():
    # XOR-like balanced table with P(00)=P(11)=1/2 has one bit of MI.
    x = np.repeat([0, 1], 100)
    y = x.copy()
    assert np.isclose(mutual_information(x, y), 1.0)


def test_independent_variables_have_zero_mi():
    x = np.tile([0, 0, 1, 1], 25)
    y = np.tile([0, 1, 0, 1], 25)
    assert np.isclose(mutual_information(x, y), 0.0, atol=1e-12)


def test_deterministic_feature_reaches_outcome_entropy():
    y = np.repeat([0, 1], [75, 25])
    assert np.isclose(mutual_information(y, y), entropy(y))


def test_binary_symmetric_channel_mi():
    rng = np.random.default_rng(42)
    x = rng.integers(0, 2, 200000)
    y = x ^ (rng.random(len(x)) < 0.1)
    expected = 1 + 0.1 * np.log2(0.1) + 0.9 * np.log2(0.9)
    assert abs(mutual_information(x, y) - expected) < 0.01


def test_optimal_partition_dp_matches_brute_force():
    from itertools import combinations
    risk = np.array([.1,.1,.2,.3,.4,.4,.5,.6])
    y = np.array([0,1,0,0,1,1,1,0])
    labels, cuts = optimal_ordered_partition(risk, y, 3, n_atoms=8)
    atom = risk_atoms(risk, 8)
    uniq = np.unique(atom)
    best = -1
    for cs in combinations(uniq[1:], 2):
        q = np.searchsorted(cs, atom, side='right')
        best = max(best, mutual_information(q, y))
    assert np.isclose(mutual_information(labels, y), best)


def test_qstar_information_is_monotone_and_bounded_by_q20():
    rng = np.random.default_rng(991)
    risk = rng.random(1200)
    y = (risk + rng.normal(0, .35, len(risk)) > .55).astype(int)
    values = [mutual_information(optimal_ordered_partition(risk, y, k, n_atoms=200)[0], y)
              for k in range(2, 21)]
    assert np.all(np.diff(values) >= -1e-12)
    assert values[3] <= values[18] + 1e-12


def test_dp_200_atoms_20_levels_finishes_under_one_second():
    rng = np.random.default_rng(92)
    risk = rng.random(100_000)
    y = (risk + rng.normal(0, .4, len(risk)) > .55).astype(int)
    start = time.perf_counter()
    optimal_ordered_partition(risk, y, 20, n_atoms=200)
    elapsed = time.perf_counter() - start
    assert elapsed < 1.0


def test_400k_row_decomposition_finishes_under_60_seconds():
    rng = np.random.default_rng(4)
    risk = rng.random(400_000)
    y = (risk + rng.normal(0, .4, len(risk)) > .55).astype(int)
    esi = np.digitize(risk + rng.normal(0, .18, len(risk)), [0.2, .4, .6, .8]).astype(str)
    start = time.perf_counter()
    result = _metrics(y, esi, risk, 20, n_atoms=200)
    elapsed = time.perf_counter() - start
    assert elapsed < 60.0
    assert np.isfinite(result["I_R_upper_DP20_atoms200_bits"])


def test_mixed_ross_estimator_known_binary_gaussian_mi():
    rng = np.random.default_rng(8)
    x = rng.integers(0, 2, 6000)
    # Y|X has equal-variance normals with means +/-a; numerical analytic MI is about 0.485 bits.
    a = 1.0
    y = np.where(x == 0, -a, a) + rng.normal(size=len(x))
    value = ross_mixed_mi(x, y, k=5, seed=8)
    assert abs(value - 0.485) < 0.02


def test_holm_adjustment():
    assert np.allclose(holm_adjust([0.01, 0.04, 0.03]), [0.03, 0.06, 0.06])
