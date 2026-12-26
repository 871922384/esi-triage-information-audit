import itertools
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from esi_info.information import mutual_information, optimal_ordered_partition, risk_atoms


def _brute_force(atom, y, k):
    return max(mutual_information(np.searchsorted(np.array(c), atom, side="right"), y)
               for c in itertools.combinations(range(1, atom.max() + 1), k - 1))


def test_exact_dp_matches_brute_force_with_uneven_level_counts():
    # Uneven tie sizes previously made the default path merge levels.
    rng = np.random.default_rng(1)
    for _ in range(30):
        r = rng.integers(0, 8, 60).astype(float)
        y = (rng.random(60) < r / 10).astype(int)
        q, _ = optimal_ordered_partition(r, y, 3)
        atom = np.unique(r, return_inverse=True)[1]
        assert np.isclose(mutual_information(q, y), _brute_force(atom, y, 3))


def test_atom_dp_matches_brute_force_over_atoms():
    rng = np.random.default_rng(2)
    for _ in range(5):
        r = rng.random(3000)
        y = (rng.random(3000) < r ** 2).astype(int)
        q, _ = optimal_ordered_partition(r, y, 3, n_atoms=12)
        assert np.isclose(mutual_information(q, y), _brute_force(risk_atoms(r, 12), y, 3))
