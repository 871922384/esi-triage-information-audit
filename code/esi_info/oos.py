"""Out-of-sample (r4) information decomposition.

All functions operate on aggregate vectors only; no row-level data is written.
Column names used from cohort.py: ``in_hospital_death`` (in-hospital death per
main/Xie definition), ``icu_within_12h`` (ICU transfer within 12 h),
``critical_outcome`` (= death OR icu), ``acuity`` (ESI level).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .information import (
    bootstrap_values,
    mutual_information,
    optimal_ordered_partition,
)


METRIC_KEYS = (
    "I_ESI_Y_bits",
    "I_Q5_oos_bits",
    "I_Q20_oos_bits",
    "within_model_gap_oos_bits",
    "benchmark_gap_oos_bits",
    "I_ESI_over_Q20_oos",
    "I_Q5_over_Q20_oos",
    "within_model_gap_over_Q20_oos",
    "benchmark_gap_over_Q20_oos",
)


def _safe_ratio(num, den):
    try:
        if den is None or not np.isfinite(den) or den == 0:
            return float("nan")
        v = float(num) / float(den)
        return v if np.isfinite(v) else float("nan")
    except Exception:
        return float("nan")


def _metrics_from_labels(y, esi, q5, q20):
    y = np.asarray(y)
    i_esi = float(mutual_information(np.asarray(esi), y))
    i_q5 = float(mutual_information(np.asarray(q5), y))
    i_q20 = float(mutual_information(np.asarray(q20), y))
    within = float(i_q20 - i_q5)
    bench = float(i_q5 - i_esi)
    return {
        "I_ESI_Y_bits": i_esi,
        "I_Q5_oos_bits": i_q5,
        "I_Q20_oos_bits": i_q20,
        "within_model_gap_oos_bits": within,
        "benchmark_gap_oos_bits": bench,
        "I_ESI_over_Q20_oos": _safe_ratio(i_esi, i_q20),
        "I_Q5_over_Q20_oos": _safe_ratio(i_q5, i_q20),
        "within_model_gap_over_Q20_oos": _safe_ratio(within, i_q20),
        "benchmark_gap_over_Q20_oos": _safe_ratio(bench, i_q20),
    }


def _train_atom_edges(risk_train, n_atoms=200):
    """Reproduce ``risk_atoms`` binning on training risk; return risk edges.

    Returns (edges, atom_train) where edges are risk-scale thresholds between
    consecutive training atoms (length m-1) so test risk can be assigned via
    ``searchsorted``; ties stay whole exactly as in ``risk_atoms``.
    """
    r = np.asarray(risk_train, dtype=float)
    if r.ndim != 1 or len(r) == 0 or not np.all(np.isfinite(r)):
        raise ValueError("risk_train must be a nonempty finite vector")
    levels, inverse, counts = np.unique(r, return_inverse=True, return_counts=True)
    n = len(r)
    cumulative = np.cumsum(counts)
    midpoint = cumulative - counts / 2.0
    level_atom = np.minimum((midpoint * n_atoms / n).astype(int), n_atoms - 1)
    used = np.unique(level_atom)
    remap = np.full(n_atoms, -1, dtype=int)
    remap[used] = np.arange(len(used))
    level_atom_r = remap[level_atom]
    atom_train = level_atom_r[inverse]
    m = len(used)
    if m <= 1:
        return np.array([], dtype=float), atom_train
    edges = []
    for a in range(m - 1):
        max_a = levels[level_atom_r == a].max()
        min_next = levels[level_atom_r == a + 1].min()
        edges.append((float(max_a) + float(min_next)) / 2.0)
    return np.array(edges, dtype=float), atom_train


def _oos_labels_for_ks(y, risk, fold, ks, n_atoms=200):
    """Shared training-fold atoms + DP helper for OOS quantization.

    For each fold f and each k in ks: fit atoms and DP on rows with
    fold != f, convert atom cuts to risk cutpoints, apply to fold == f.
    Returns (q_by_k, cuts_by_k, folds) with pooled test-fold labels.
    """
    y = np.asarray(y)
    risk = np.asarray(risk, dtype=float)
    fold = np.asarray(fold)
    if not (len(y) == len(risk) == len(fold)):
        raise ValueError("y, risk, fold must have the same length")
    uniq_ks = sorted({int(kk) for kk in ks})
    if not uniq_ks:
        raise ValueError("ks must be nonempty")
    folds = sorted(np.unique(fold).tolist())
    n = len(y)
    q_by_k = {kk: np.full(n, -1, dtype=int) for kk in uniq_ks}
    cuts_by_k: dict = {kk: {} for kk in uniq_ks}
    for f in folds:
        tr = fold != f
        te = fold == f
        if not np.any(tr) or not np.any(te):
            continue
        edges, atom_tr = _train_atom_edges(risk[tr], n_atoms=n_atoms)
        y_tr = y[tr]
        r_te = risk[te]
        n_te = int(np.sum(te))
        for kk in uniq_ks:
            # DP on training atoms only (exact levels, no re-binning).
            _, cuts = optimal_ordered_partition(atom_tr, y_tr, kk)
            # Atom cuts -> risk cutpoints via training atom boundaries.
            # Cut c separates atoms <c from >=c; risk edge index c-1 separates them.
            cp = [float(edges[c - 1]) for c in np.atleast_1d(cuts).tolist() if 1 <= c <= len(edges)]
            cuts_by_k[kk][int(f)] = [float(v) for v in cp]
            q_by_k[kk][te] = (
                np.searchsorted(np.array(cp, dtype=float), r_te, side="right").astype(int)
                if len(cp)
                else np.zeros(n_te, dtype=int)
            )
    for kk in uniq_ks:
        if np.any(q_by_k[kk] < 0):
            raise ValueError("every row must belong to a test fold exactly once")
    return q_by_k, cuts_by_k, folds


def oos_decomposition(y, esi, risk, fold, *, k=5, k_ceiling=20, n_atoms=200) -> dict:
    """Out-of-sample Q*5 / Q*20 decomposition with training-fold cutpoints.

    For each fold f: atoms and DP partitions are fit on rows with fold != f;
    the resulting risk cutpoints are applied to rows with fold == f. Test-fold
    labels are pooled and all metrics computed on ALL rows.
    """
    y = np.asarray(y)
    esi = np.asarray(esi)
    risk = np.asarray(risk, dtype=float)
    fold = np.asarray(fold)
    if not (len(y) == len(esi) == len(risk) == len(fold)):
        raise ValueError("y, esi, risk, fold must have the same length")
    q_by_k, cuts_by_k, folds = _oos_labels_for_ks(y, risk, fold, [int(k), int(k_ceiling)], n_atoms=n_atoms)
    n = len(np.asarray(y))
    q5 = q_by_k[int(k)]
    q20 = q_by_k[int(k_ceiling)]
    cut_q5 = cuts_by_k[int(k)]
    cut_q20 = cuts_by_k[int(k_ceiling)]
    out = _metrics_from_labels(y, esi, q5, q20)
    out["k"] = int(k)
    out["k_ceiling"] = int(k_ceiling)
    out["n_atoms"] = int(n_atoms)
    out["n"] = int(n)
    out["n_folds"] = int(len(folds))
    out["cutpoints_Q5"] = {int(ff): [float(v) for v in cut_q5.get(int(ff), [])] for ff in folds}
    out["cutpoints_Q20"] = {int(ff): [float(v) for v in cut_q20.get(int(ff), [])] for ff in folds}
    out["q5_labels"] = np.asarray(q5, dtype=int)
    out["q20_labels"] = np.asarray(q20, dtype=int)
    return out


def oos_curve(y, risk, fold, ks=range(2, 11), k_ceiling=20, n_atoms=200):
    """Out-of-sample information level curve over k.

    For each k in ``ks`` and for ``k_ceiling`` (added if missing), runs the
    same training-fold atoms + DP procedure as :func:`oos_decomposition` for
    one k, applies cutpoints to test folds, pools labels, and computes
    ``I(Q_k; Y)`` on ALL rows. Returns a list of ``{k, I_Qk_oos_bits}`` rows
    sorted by k.
    """
    y = np.asarray(y)
    ks_list = [int(kk) for kk in ks]
    all_ks = sorted(set(ks_list + [int(k_ceiling)]))
    q_by_k, _, _ = _oos_labels_for_ks(y, risk, fold, all_ks, n_atoms=n_atoms)
    rows = []
    for kk in all_ks:
        rows.append({"k": int(kk), "I_Qk_oos_bits": float(mutual_information(q_by_k[kk], y))})
    return rows


def oos_bootstrap(y, esi, q5_labels, q20_labels, subject_id, n_boot=1000, seed=20261024):
    """Patient-cluster bootstrap with FIXED out-of-sample labels.

    Resamples patients with replacement (same scheme as
    ``information.bootstrap_values``); labels are not re-optimised.
    Returns {metric: (low, high)} percentile 2.5/97.5 intervals.
    """
    y = np.asarray(y)
    esi = np.asarray(esi)
    q5 = np.asarray(q5_labels)
    q20 = np.asarray(q20_labels)
    sid = np.asarray(subject_id)
    if not (len(y) == len(esi) == len(q5) == len(q20) == len(sid)):
        raise ValueError("all inputs must have the same length")

    def stat(ix):
        return _metrics_from_labels(y[ix], esi[ix], q5[ix], q20[ix])

    vals = bootstrap_values(stat, y, sid, n_boot=n_boot, seed=seed)
    out = {}
    for key in METRIC_KEYS:
        arr = np.array([v[key] for v in vals], dtype=float)
        lo, hi = np.quantile(arr, [0.025, 0.975])
        out[key] = (float(lo), float(hi))
    return out


def patient_groups(df):
    """Row-index groups per patient in np.unique(subject_id) order (refit_bootstrap_grouped's order)."""
    if "subject_id" not in df.columns:
        raise ValueError("refit_bootstrap_grouped requires a subject_id column")
    sids = df["subject_id"].to_numpy()
    _, inverse = np.unique(sids, return_inverse=True)
    order = np.argsort(inverse, kind="stable")
    counts = np.bincount(inverse, minlength=int(inverse.max() + 1) if len(inverse) else 0)
    bounds = np.cumsum(counts)[:-1]
    groups = np.split(order, bounds) if len(order) else []
    if len(groups) == 0:
        raise ValueError("empty dataframe")
    return groups


def grouped_draws(groups, n_boot, seed=20261024):
    """Yield (b, row index) for b = 0..n_boot-1 from ONE serial default_rng(seed) stream."""
    n_pats = len(groups)
    rng = np.random.default_rng(seed)
    for b in range(n_boot):
        yield b, np.concatenate([groups[i] for i in rng.integers(0, n_pats, size=n_pats)])


def grouped_draw(groups, b, seed=20261024):
    """Replicate b's row index, regenerated from the same serial stream (draws 0..b-1 discarded)."""
    if b < 0:
        raise ValueError("b out of range")
    n_pats = len(groups)
    rng = np.random.default_rng(seed)
    for _ in range(b):
        rng.integers(0, n_pats, size=n_pats)        # consume exactly what grouped_draws consumes
    return np.concatenate([groups[i] for i in rng.integers(0, n_pats, size=n_pats)])


def refit_one(df, ix, outcome, model="gb", n_splits=5, k=5, k_ceiling=20, n_atoms=200):
    """One patient-grouped refit replicate: grouped crossfit (A) + OOS decomposition (B)."""
    from .analysis import crossfit_risk, check_patient_folds

    rep = df.iloc[np.asarray(ix)].copy().reset_index(drop=True)
    # Replicate-level group id = original subject_id (already the case);
    # copies of one patient therefore share a fold in grouped crossfit.
    risk_rep, fold_rep = crossfit_risk(rep, outcome, model=model, n_splits=n_splits, return_folds=True)
    fc = check_patient_folds(rep["subject_id"].to_numpy(), fold_rep, n_splits)
    y_rep = rep[outcome].astype(int).to_numpy()
    esi_rep = rep["acuity"].astype(str).to_numpy()
    res = oos_decomposition(y_rep, esi_rep, risk_rep, fold_rep, k=k, k_ceiling=k_ceiling, n_atoms=n_atoms)
    # Drop large per-row vectors; keep aggregate metrics + cutpoints.
    res.pop("q5_labels", None)
    res.pop("q20_labels", None)
    res["subjects_in_multiple_test_folds"] = fc["subjects_in_multiple_test_folds"]
    return res


def refit_bootstrap_grouped(df, outcome, n_boot=200, seed=20261024, n_jobs=-1, model="gb",
                            n_splits=5, k=5, k_ceiling=20, n_atoms=200):
    """Patient-grouped refit bootstrap (sensitivity).

    Each replicate draws patients with replacement; a patient drawn m times
    contributes m copies, each copy keeping the ORIGINAL subject_id as its
    replicate-level group id so all copies fall in the same crossfit fold.
    Runs grouped crossfit (A) + OOS decomposition (B) per replicate.
    Returns a list of per-replicate metric dicts. The draws come from one serial
    default_rng(seed) stream, so results do not depend on n_jobs (or on sharding).
    """
    groups = patient_groups(df)
    rep_ix = [ix for _, ix in grouped_draws(groups, n_boot, seed)]

    def _one(ix):
        return refit_one(df, ix, outcome, model=model, n_splits=n_splits, k=k, k_ceiling=k_ceiling, n_atoms=n_atoms)

    if n_jobs == 1:
        return [_one(ix) for ix in rep_ix]
    from joblib import Parallel, delayed
    return Parallel(n_jobs=n_jobs)(delayed(_one)(ix) for ix in rep_ix)


DEATH_COL_CANDIDATES = ("in_hospital_death", "death_flag")
ICU_COL_CANDIDATES = ("icu_within_12h", "icu_12h")


def critical_components(df):
    """Counts by ESI level and overall: death only, ICU only, both, either.

    Uses cohort.py's actual names: ``in_hospital_death``, ``icu_within_12h``,
    ``critical_outcome`` (falls back to ``death_flag``/``icu_12h`` if present).
    ``either`` must equal the ``critical_outcome`` total in each row.
    Returns a DataFrame with columns
    [esi, n, death_only, icu_only, both, either, critical_outcome_total].
    """
    death_col = next((c for c in DEATH_COL_CANDIDATES if c in df.columns), None)
    icu_col = next((c for c in ICU_COL_CANDIDATES if c in df.columns), None)
    if death_col is None or icu_col is None or "critical_outcome" not in df.columns:
        raise ValueError(f"need death/icu/critical columns; have {list(df.columns)}")
    if "acuity" not in df.columns:
        raise ValueError("need acuity column")
    death = df[death_col].fillna(False).astype(bool).to_numpy()
    icu = df[icu_col].fillna(False).astype(bool).to_numpy()
    crit = df["critical_outcome"].fillna(False).astype(bool).to_numpy()
    d_only = (death & ~icu).astype(int)
    i_only = (~death & icu).astype(int)
    both = (death & icu).astype(int)
    either = (death | icu).astype(int)
    work = pd.DataFrame({"esi": df["acuity"].astype(str).to_numpy(), "d_only": d_only,
                         "i_only": i_only, "both": both, "either": either, "crit": crit.astype(int)})
    rows = []
    try:
        levels = sorted(work["esi"].unique(), key=lambda x: (int(x) if str(x).lstrip("-").isdigit() else 999, str(x)))
    except Exception:
        levels = sorted(work["esi"].unique())
    for lv in levels:
        g = work[work["esi"] == lv]
        rows.append({"esi": str(lv), "n": int(len(g)), "death_only": int(g["d_only"].sum()),
                     "icu_only": int(g["i_only"].sum()), "both": int(g["both"].sum()),
                     "either": int(g["either"].sum()), "critical_outcome_total": int(g["crit"].sum()),
                     "death_col": death_col, "icu_col": icu_col})
    rows.append({"esi": "Overall", "n": int(len(work)), "death_only": int(work["d_only"].sum()),
                 "icu_only": int(work["i_only"].sum()), "both": int(work["both"].sum()),
                 "either": int(work["either"].sum()), "critical_outcome_total": int(work["crit"].sum()),
                 "death_col": death_col, "icu_col": icu_col})
    return pd.DataFrame(rows, columns=["esi", "n", "death_only", "icu_only", "both", "either",
                                       "critical_outcome_total", "death_col", "icu_col"])


SMALL_CELL_COLS = ("n", "death_only", "icu_only", "both", "either", "critical_outcome_total")


def suppress_small(df, cols=SMALL_CELL_COLS):
    """Small-cell suppression for aggregate count output.

    Any value 1–9 (inclusive) in ``cols`` is replaced with the string "<10";
    0 stays 0 and values >= 10 are unchanged. Returns a copy; the input
    (e.g. ``critical_components()`` output) is left unsuppressed for tests.
    """
    out = df.copy()
    for c in cols:
        if c not in out.columns:
            continue
        vals = []
        for v in out[c].tolist():
            try:
                if pd.isna(v):
                    vals.append(v)
                    continue
                iv = int(v)
                # Only suppress exact integers 1..9; keep floats etc. as-is
                # unless they are integral values in 1..9.
                if float(v) != float(iv):
                    vals.append(v)
                    continue
                if iv == 0:
                    vals.append(0)
                elif 1 <= iv <= 9:
                    vals.append("<10")
                else:
                    vals.append(iv)
            except Exception:
                vals.append(v)
        out[c] = vals
    return out


OOS_DEFAULTS = {"outcomes": ["critical_outcome", "hospitalization", "reattendance_72h"], "models": ["gb", "lr"],
                "n_boot": 1000, "refit_boot": 1000,
                "refit_outcomes": ["critical_outcome", "hospitalization", "reattendance_72h"], "n_splits": 5}
OOS_FILES = ("r4-oos-summary.csv", "r4-oos-curve.csv", "r4-oos-bootstrap.json", "r4-oos-cutpoints.json",
             "r4-refit-grouped.csv", "r4-refit-grouped-summary.csv", "r4-critical-components.csv",
             "r4-fold-check.csv")


def oos_frame(cohort, outcome):
    """Rows used for one outcome (same selection as analysis.summarize)."""
    valid = cohort["acuity"].notna() & cohort[outcome].notna()
    return cohort.loc[valid].copy()


def oos_point(cohort, outcome, model, n_boot=1000, n_splits=5):
    """Point OOS decomposition, curve, fixed-label bootstrap and fold check for one outcome x model."""
    from .analysis import crossfit_risk, check_patient_folds

    d = oos_frame(cohort, outcome)
    y = d[outcome].astype(int).to_numpy()
    esi = d["acuity"].astype(str).to_numpy()
    risk, fold = crossfit_risk(d, outcome, model=model, n_splits=n_splits, return_folds=True)
    sid = d["subject_id"].to_numpy() if "subject_id" in d else np.arange(len(d))
    fc = check_patient_folds(sid, fold, n_splits)
    dec = oos_decomposition(y, esi, risk, fold)
    row = {"outcome": outcome, "model": model, "n": int(len(d))}
    for kk in METRIC_KEYS:
        row[kk] = float(dec[kk])
    cut = {"Q5": dec["cutpoints_Q5"], "Q20": dec["cutpoints_Q20"]}
    curve = [{"outcome": outcome, "model": model, "k": int(c["k"]), "I_Qk_oos_bits": float(c["I_Qk_oos_bits"])}
             for c in oos_curve(y, risk, fold)]
    ci = oos_bootstrap(y, esi, dec["q5_labels"], dec["q20_labels"], sid, n_boot=n_boot)
    boot = {kk: {"low": float(v[0]), "high": float(v[1])} for kk, v in ci.items()}
    fold_row = {"outcome": outcome, "model": model, **fc,
                "test_fold_rows": "|".join(str(int(np.sum(fold == f))) for f in range(n_splits))}
    return {"row": row, "cut": cut, "curve": curve, "boot": boot, "fold_check": fold_row}


def refit_row(outcome, model, b, r):
    rr = {"outcome": outcome, "model": model, "replicate": int(b), "n": int(r["n"])}
    for kk in METRIC_KEYS:
        rr[kk] = float(r[kk])
    rr["subjects_in_multiple_test_folds"] = int(r["subjects_in_multiple_test_folds"])
    return rr


def write_oos_outputs(outdir, cohort, points, refit_rows):
    """Write the r4 aggregate files. ``points``: list of oos_point() results in (outcome, model) order."""
    import json
    from pathlib import Path

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    summary_rows = [p["row"] for p in points]
    cut_all = {f"{p['row']['outcome']}__{p['row']['model']}": p["cut"] for p in points}
    boot_all = {f"{p['row']['outcome']}__{p['row']['model']}": p["boot"] for p in points}
    curve_rows = [c for p in points for c in p["curve"]]
    pd.DataFrame(summary_rows).to_csv(outdir / "r4-oos-summary.csv", index=False)
    (outdir / "r4-oos-cutpoints.json").write_text(json.dumps(cut_all, indent=2, default=str))
    (outdir / "r4-oos-bootstrap.json").write_text(json.dumps(boot_all, indent=2, default=str))
    pd.DataFrame(refit_rows).to_csv(outdir / "r4-refit-grouped.csv", index=False)
    # Percentile 2.5/97.5 summaries of refit replicates.
    summ = []
    if len(refit_rows):
        ref_df = pd.DataFrame(refit_rows)
        for (oc, mo), g in ref_df.groupby(["outcome", "model"], sort=True):
            for kk in METRIC_KEYS:
                if kk not in g.columns:
                    continue
                arr = g[kk].to_numpy(dtype=float)
                arr = arr[np.isfinite(arr)]
                if len(arr) == 0:
                    continue
                lo, hi = np.quantile(arr, [0.025, 0.975])
                summ.append({"outcome": oc, "model": mo, "metric": kk, "B": int(len(arr)),
                             "mean": float(np.mean(arr)), "low": float(lo), "high": float(hi)})
    pd.DataFrame(summ, columns=["outcome", "model", "metric", "B", "mean", "low", "high"]).to_csv(
        outdir / "r4-refit-grouped-summary.csv", index=False)
    pd.DataFrame(curve_rows, columns=["outcome", "model", "k", "I_Qk_oos_bits"]).to_csv(
        outdir / "r4-oos-curve.csv", index=False)
    comp = critical_components(cohort)
    suppress_small(comp, SMALL_CELL_COLS).to_csv(outdir / "r4-critical-components.csv", index=False)
    pd.DataFrame([p["fold_check"] for p in points]).to_csv(outdir / "r4-fold-check.csv", index=False)
    return {"summary_rows": len(summary_rows), "refit_rows": len(refit_rows)}


def main_oos(argv=None):
    import argparse
    import json
    from pathlib import Path

    ap = argparse.ArgumentParser(description="r4 out-of-sample audit (aggregate outputs only)")
    ap.add_argument("command", nargs="?", default="oos-run", choices=["oos-run"])
    ap.add_argument("--data", default="", help="cohort parquet file")
    ap.add_argument("--data-root", default="", help="raw data root (fallback to build_cohort)")
    ap.add_argument("--out", default=".", help="output directory")
    ap.add_argument("--outcomes", nargs="+", default=list(OOS_DEFAULTS["outcomes"]))
    ap.add_argument("--models", nargs="+", default=list(OOS_DEFAULTS["models"]))
    ap.add_argument("--n-boot", type=int, default=OOS_DEFAULTS["n_boot"])
    ap.add_argument("--refit-boot", type=int, default=OOS_DEFAULTS["refit_boot"])
    ap.add_argument("--refit-outcomes", nargs="+", default=list(OOS_DEFAULTS["refit_outcomes"]),
                    help="outcomes running refit_bootstrap_grouped")
    ap.add_argument("--n-splits", type=int, default=OOS_DEFAULTS["n_splits"])
    ap.add_argument("--n-jobs", type=int, default=-1, help="joblib workers for the refit bootstrap (results do not depend on it)")
    args = ap.parse_args(argv)

    from .cohort import build_cohort

    if args.data and Path(args.data).is_file():
        cohort = pd.read_parquet(args.data)
    elif args.data_root:
        cohort = build_cohort(args.data_root)
    else:
        raise SystemExit("provide --data <cohort.parquet> or --data-root <dir>")

    points, refit_rows = [], []
    for outcome in args.outcomes:
        for model in args.models:
            points.append(oos_point(cohort, outcome, model, n_boot=args.n_boot, n_splits=args.n_splits))
            if outcome in set(args.refit_outcomes or []):
                d = oos_frame(cohort, outcome)
                reps = refit_bootstrap_grouped(d, outcome, n_boot=args.refit_boot, model=model,
                                               n_splits=args.n_splits, n_jobs=args.n_jobs)
                refit_rows.extend(refit_row(outcome, model, b, r) for b, r in enumerate(reps))
    info = write_oos_outputs(args.out, cohort, points, refit_rows)
    out = {"out": str(args.out), **info}
    print(json.dumps(out))
    return out


if __name__ == "__main__":
    import sys

    _argv = sys.argv[1:]
    # Support both `python -m esi_info.oos oos-run ...` and `... --data ...`.
    main_oos(_argv)
