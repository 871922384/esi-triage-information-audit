import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "esi_info"))

from esi_info.analysis import crossfit_risk
from esi_info.information import mutual_information, optimal_ordered_partition
from esi_info import oos as oos_mod
from esi_info.oos import (
    oos_curve,
    oos_decomposition,
    oos_bootstrap,
    refit_bootstrap_grouped,
    critical_components,
    suppress_small,
    _train_atom_edges,
)


def _synth_df(n_pats=20, visits=3, seed=0):
    rng = np.random.default_rng(seed)
    rows = []
    for p in range(n_pats):
        for _ in range(visits):
            rows.append(p)
    sids = np.array(rows)
    n = len(sids)
    y = rng.integers(0, 2, n)
    # ensure both classes present
    y[0], y[1] = 0, 1
    df = pd.DataFrame({
        "subject_id": sids,
        "critical_outcome": y,
        "temperature": rng.normal(37, 1, n),
        "heartrate": rng.normal(80, 10, n),
        "gender": rng.choice(["F", "M"], n),
        "acuity": rng.choice(["1", "2", "3", "4", "5"], n),
        "intime": pd.to_datetime("2020-01-01") + pd.to_timedelta(rng.integers(0, 365, n), unit="D"),
        "anchor_age": rng.integers(20, 80, n),
        "anchor_year": np.full(n, 2010),
    })
    return df


def test_1_grouped_folds_no_subject_split_and_nosid_matches_old():
    from sklearn.model_selection import StratifiedKFold
    df = _synth_df(20, 3, seed=1)
    pred, fold = crossfit_risk(df, "critical_outcome", model="gb", return_folds=True)
    assert len(pred) == len(df) and len(fold) == len(df)
    for sid, g in df.groupby("subject_id").indices.items():
        assert len(set(fold[g])) == 1, f"subject {sid} split across folds"
    # without subject_id behaviour equals old StratifiedKFold folds exactly
    df_nosid = df.drop(columns=["subject_id"])
    pred2, fold2 = crossfit_risk(df_nosid, "critical_outcome", model="gb", return_folds=True)
    y = df_nosid["critical_outcome"].astype(int).to_numpy()
    old = StratifiedKFold(n_splits=5, shuffle=True, random_state=20261024)
    expected = np.full(len(y), -1, dtype=int)
    for f, (_, te) in enumerate(old.split(np.zeros(len(y)), y)):
        expected[te] = f
    assert np.array_equal(np.asarray(fold2), expected)


def test_2_leakage_noise_risk_oos_near_zero():
    rng = np.random.default_rng(11)
    n = 4000
    y = rng.integers(0, 2, n)
    risk = rng.random(n)  # pure noise, independent of y
    esi = rng.choice(["1", "2", "3"], n)
    from sklearn.model_selection import StratifiedKFold
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=20261024)
    fold = np.full(n, -1, dtype=int)
    for f, (_, te) in enumerate(skf.split(np.zeros(n), y)):
        fold[te] = f
    dec = oos_decomposition(y, esi, risk, fold, k=5, k_ceiling=20, n_atoms=200)
    q20_in, _ = optimal_ordered_partition(risk, y, 20, n_atoms=200)
    i_in = mutual_information(q20_in, y)
    assert i_in > 0.01, f"in-sample should overfit noise, got {i_in}"
    assert dec["I_Q20_oos_bits"] < i_in
    assert dec["I_Q20_oos_bits"] < 0.01


def test_3_signal_oos_close_to_insample():
    rng = np.random.default_rng(12)
    n = 5000
    risk = rng.random(n)
    y = (risk > 0.5).astype(int)
    esi = np.where(y == 1, rng.choice(["1", "2"], n, p=[0.7, 0.3]),
                   rng.choice(["4", "5"], n, p=[0.5, 0.5]))
    from sklearn.model_selection import StratifiedKFold
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=20261024)
    fold = np.full(n, -1, dtype=int)
    for f, (_, te) in enumerate(skf.split(np.zeros(n), y)):
        fold[te] = f
    dec = oos_decomposition(y, esi, risk, fold, k=5, k_ceiling=20, n_atoms=200)
    q5_in, _ = optimal_ordered_partition(risk, y, 5, n_atoms=200)
    i_in = mutual_information(q5_in, y)
    assert i_in > 0.1
    assert abs(dec["I_Q5_oos_bits"] - i_in) / i_in < 0.05


def test_4_cutpoints_training_only():
    rng = np.random.default_rng(13)
    n = 1500
    risk = rng.random(n)
    y = (risk + rng.normal(0, 0.2, n) > 0.5).astype(int)
    esi = rng.choice(["1", "2", "3"], n)
    from sklearn.model_selection import StratifiedKFold
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=7)
    fold = np.full(n, -1, dtype=int)
    for f, (_, te) in enumerate(skf.split(np.zeros(n), y)):
        fold[te] = f
    calls = []
    orig = oos_mod.optimal_ordered_partition

    def spy(atom, yy, kk, **kw):
        calls.append((np.asarray(atom).copy(), np.asarray(yy).copy(), kk, dict(kw)))
        return orig(atom, yy, kk, **kw)

    oos_mod.optimal_ordered_partition = spy
    try:
        dec = oos_decomposition(y, esi, risk, fold)
    finally:
        oos_mod.optimal_ordered_partition = orig
    # 2 DP calls per fold (k and k_ceiling)
    assert len(calls) == 2 * len(np.unique(fold))
    for atom, yy, kk, kw in calls:
        # training-only: strictly fewer rows than N
        assert len(yy) == len(atom) < n
    # manual recompute for fold 0 matches returned cutpoints
    f0 = 0
    tr = fold != f0
    edges, atom_tr = _train_atom_edges(risk[tr], n_atoms=200)
    _, cuts_k = optimal_ordered_partition(atom_tr, y[tr], 5)
    expected_cp = [float(edges[c - 1]) for c in np.atleast_1d(cuts_k).tolist() if 1 <= c <= len(edges)]
    assert np.allclose(dec["cutpoints_Q5"][f0], expected_cp)
    # test labels equal searchsorted of those cutpoints
    te = fold == f0
    assert np.array_equal(dec["q5_labels"][te],
                          np.searchsorted(np.array(expected_cp), risk[te], side="right"))


def test_5_oos_bootstrap_reproducible_and_covers_point():
    rng = np.random.default_rng(14)
    n = 1200
    risk = rng.random(n)
    y = (risk + rng.normal(0, 0.25, n) > 0.5).astype(int)
    # ESI carries signal so the point estimate is well above the bootstrap noise floor.
    esi = np.where(y == 1, rng.choice(["1", "2"], n, p=[0.7, 0.3]),
                   rng.choice(["4", "5"], n, p=[0.5, 0.5]))
    from sklearn.model_selection import StratifiedKFold
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=20261024)
    fold = np.full(n, -1, dtype=int)
    for f, (_, te) in enumerate(skf.split(np.zeros(n), y)):
        fold[te] = f
    dec = oos_decomposition(y, esi, risk, fold)
    sid = rng.integers(0, 300, n)
    ci1 = oos_bootstrap(y, esi, dec["q5_labels"], dec["q20_labels"], sid, n_boot=200, seed=20261024)
    ci2 = oos_bootstrap(y, esi, dec["q5_labels"], dec["q20_labels"], sid, n_boot=200, seed=20261024)
    for k in ci1:
        assert ci1[k] == ci2[k]
    for k in ("I_ESI_Y_bits", "I_Q5_oos_bits", "I_Q20_oos_bits"):
        lo, hi = ci1[k]
        assert lo <= dec[k] <= hi, (k, lo, dec[k], hi)


def test_6_refit_grouped_copies_share_fold():
    import esi_info.analysis as analysis_mod
    df = _synth_df(n_pats=20, visits=2, seed=21)
    orig = analysis_mod.crossfit_risk

    def checked(dframe, outcome, model="gb", n_splits=5, return_folds=False):
        r, f = orig(dframe, outcome, model=model, n_splits=n_splits, return_folds=True)
        s = dframe["subject_id"].to_numpy()
        for sid in np.unique(s):
            assert len(set(np.asarray(f)[s == sid])) == 1
        return (r, f) if return_folds else r

    analysis_mod.crossfit_risk = checked
    try:
        reps = refit_bootstrap_grouped(df, "critical_outcome", n_boot=3, seed=5, n_jobs=1, model="gb", n_splits=5)
    finally:
        analysis_mod.crossfit_risk = orig
    assert len(reps) == 3
    for r in reps:
        assert np.isfinite(r["I_Q5_oos_bits"])


def test_7_critical_components_either_equals_total():
    rng = np.random.default_rng(31)
    n = 500
    death = rng.random(n) < 0.08
    icu = rng.random(n) < 0.12
    crit = death | icu
    df = pd.DataFrame({
        "acuity": rng.choice(["1", "2", "3", "4", "5"], n),
        "in_hospital_death": death,
        "icu_within_12h": icu,
        "critical_outcome": crit,
    })
    out = critical_components(df)
    for _, row in out.iterrows():
        assert row["either"] == row["critical_outcome_total"]
        assert row["death_only"] + row["icu_only"] + row["both"] == row["either"]
    overall = out[out["esi"] == "Overall"].iloc[0]
    assert overall["both"] == int((death & icu).sum())


def test_8_complementary_suppress():
    import sys as _sys
    _sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    from make_tables import complementary_suppress
    # (a) Table-1-like row: total 24,882 with one cell <10 -> second cell suppressed
    # Row sums to 24,882: 8000+13000+3000+875+7 = 24882; single small cell 7.
    t = [[8000, 13000, 3000, 875, 7],
         [100, 200, 300, 400, 500]]
    disp, supp = complementary_suppress(t)
    # row 0 has a <10 cell (7) plus complementary suppression of 875
    row0_supp = [c for (i, j) in supp if i == 0 for c in [disp[i][j]]]
    assert len([x for x in row0_supp]) >= 2
    assert disp[0][4] == "<10"
    assert disp[0][3] == "<10"  # complementary: smallest other non-zero (875)
    assert all(v == "<10" for v in row0_supp)
    # (b) column example: single small cell in a column forces second suppression in column
    t2 = [[100, 4, 100],
          [200, 300, 200],
          [300, 400, 300]]
    disp2, supp2 = complementary_suppress(t2)
    col1 = [i for (i, j) in supp2 if j == 1]
    assert len(col1) >= 2
    assert disp2[0][1] == "<10"
    # (c) no suppression needed unchanged
    t3 = [[100, 200], [300, 400]]
    disp3, supp3 = complementary_suppress(t3)
    assert supp3 == []
    assert disp3 == t3


def test_9_oos_curve_matches_decomposition():
    rng = np.random.default_rng(41)
    n = 1500
    risk = rng.random(n)
    y = (risk + rng.normal(0, 0.25, n) > 0.5).astype(int)
    esi = rng.choice(["1", "2", "3"], n)
    from sklearn.model_selection import StratifiedKFold
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=20261024)
    fold = np.full(n, -1, dtype=int)
    for f, (_, te) in enumerate(skf.split(np.zeros(n), y)):
        fold[te] = f
    dec = oos_decomposition(y, esi, risk, fold, k=5, k_ceiling=20, n_atoms=200)
    curve = oos_curve(y, risk, fold, ks=range(2, 11), k_ceiling=20, n_atoms=200)
    by_k = {r["k"]: r["I_Qk_oos_bits"] for r in curve}
    assert by_k[5] == dec["I_Q5_oos_bits"]
    assert by_k[20] == dec["I_Q20_oos_bits"]
    # default ks 2..10 plus ceiling 20
    assert sorted(by_k.keys()) == [2, 3, 4, 5, 6, 7, 8, 9, 10, 20]


def test_10_suppress_small():
    df = pd.DataFrame({"n": [3, 0, 12], "death_only": [3, 0, 12]})
    out = suppress_small(df, ["n", "death_only"])
    assert out["n"].tolist()[0] == "<10"
    assert out["death_only"].tolist()[0] == "<10"
    assert out["n"].tolist()[1] == 0
    assert out["n"].tolist()[2] == 12
    # input not mutated
    assert df["n"].tolist() == [3, 0, 12]


def test_11_refit_seed_independent_of_n_jobs():
    df = _synth_df(n_pats=12, visits=2, seed=99)
    r1 = refit_bootstrap_grouped(df, "critical_outcome", n_boot=4, seed=7, n_jobs=1, model="lr", n_splits=3)
    r2 = refit_bootstrap_grouped(df, "critical_outcome", n_boot=4, seed=7, n_jobs=2, model="lr", n_splits=3)
    assert len(r1) == len(r2) == 4
    for a, b in zip(r1, r2):
        assert a.keys() == b.keys()
        for kk, va in a.items():
            vb = b[kk]
            if isinstance(va, dict):
                assert va == vb
            elif isinstance(va, float):
                assert va == vb
            else:
                assert np.array_equal(np.asarray(va), np.asarray(vb)) if not isinstance(va, int) else va == vb
