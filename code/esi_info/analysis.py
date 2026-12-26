"""Exploratory analysis pipeline. Demo output is a software smoke test only."""
from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler
from sklearn.impute import MissingIndicator

from .information import (entropy, mutual_information, uncertainty_coefficient,
                          quantile_bin, optimal_ordered_partition, risk_atoms)
from .preprocessing import add_age

FEATURES = ["age", "gender", "arrival_transport", "temperature", "heartrate", "resprate", "o2sat", "sbp", "dbp", "pain",
            "chiefcom_chest_pain", "chiefcom_abdominal_pain", "chiefcom_headache",
            "chiefcom_shortness_of_breath", "chiefcom_back_pain", "chiefcom_cough",
            "chiefcom_nausea_vomiting", "chiefcom_fever_chills", "chiefcom_syncope", "chiefcom_dizziness"]
AGE_CUTS = [18, 45, 65, 80, np.inf]


def _age_from_anchor(df):
    # Reuse the exact age expression from helpers.py:add_age.
    work = df.copy()
    if "anchor_age" not in work:
        work["anchor_age"] = np.nan
    if "anchor_year" not in work:
        work["anchor_year"] = np.nan
    return add_age(work)["age"]


class FoldLeakError(AssertionError):
    """A subject_id appears in more than one test fold (or a row in none)."""


def check_patient_folds(subject_ids, fold, n_splits=None):
    """Return counts for the patient-fold check; raise FoldLeakError if it fails."""
    fold = np.asarray(fold)
    sid = np.asarray(subject_ids)
    if len(sid) != len(fold):
        raise FoldLeakError("subject_ids and fold differ in length")
    unassigned = int(np.sum(fold < 0))
    _, inv = np.unique(sid, return_inverse=True)
    n_sub = int(inv.max() + 1) if len(inv) else 0
    pairs = np.unique(np.stack([inv, fold]), axis=1) if len(inv) else np.empty((2, 0), dtype=int)
    folds_per_subject = np.bincount(pairs[0], minlength=n_sub) if n_sub else np.zeros(0, dtype=int)
    multi = int(np.sum(folds_per_subject > 1))
    n_folds = int(len(np.unique(fold[fold >= 0])))
    out = {"n_rows": int(len(fold)), "n_subjects": n_sub, "n_test_folds": n_folds,
           "rows_without_test_fold": unassigned, "subjects_in_multiple_test_folds": multi}
    if unassigned or multi or (n_splits is not None and n_folds != int(n_splits)):
        raise FoldLeakError(f"patient-fold check failed: {out}")
    return out


def crossfit_risk(df, outcome, model="gb", n_splits=5, return_folds=False):
    y = df[outcome].astype(int).to_numpy()
    work = df.copy()
    work["age"] = _age_from_anchor(work)
    missing_complaints = [c for c in FEATURES[10:] if c not in work]
    for column in missing_complaints:
        work[column] = False
    numeric = [c for c in FEATURES if c in work and pd.api.types.is_numeric_dtype(work[c])]
    categorical = [c for c in FEATURES if c in df and c not in numeric]
    transformers = []
    if numeric:
        # Median imputation and its missingness indicators are learned inside each training fold.
        transformers.append(("num", make_pipeline(SimpleImputer(strategy="median", add_indicator=True), StandardScaler()), numeric))
    if categorical:
        transformers.append(("cat", make_pipeline(SimpleImputer(strategy="most_frequent"), OneHotEncoder(handle_unknown="ignore", sparse_output=False)), categorical))
    prep = ColumnTransformer(transformers)
    if "subject_id" in df:
        splitter = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=20261024)
        split_iter = splitter.split(np.zeros(len(y)), y, groups=df["subject_id"].to_numpy())
    else:
        splitter = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=20261024)
        split_iter = splitter.split(np.zeros(len(y)), y)
    pred = np.full(len(df), np.nan)
    fold = np.full(len(df), -1, dtype=int)
    for f, (train, test) in enumerate(split_iter):
        estimator = HistGradientBoostingClassifier(max_iter=50, random_state=1) if model == "gb" else LogisticRegression(max_iter=1000)
        pipe = make_pipeline(prep, estimator)
        pipe.fit(work.iloc[train][numeric + categorical], y[train])
        pred[test] = pipe.predict_proba(work.iloc[test][numeric + categorical])[:, 1]
        fold[test] = f
    if "subject_id" in df:
        # r4 hard anchor 4: every row in exactly one test fold, every patient in exactly one test fold.
        check_patient_folds(df["subject_id"].to_numpy(), fold, n_splits)
    if return_folds:
        return pred, fold
    return pred


def _metrics(y, esi, risk, n_bins, *, n_atoms=200):
    i_esi = mutual_information(esi, y)
    k = len(np.unique(esi))
    atoms = risk_atoms(risk, n_atoms)
    # Atoms are passed as exact levels (no n_atoms) so they are not re-binned.
    q, _ = optimal_ordered_partition(atoms, y, min(k, len(np.unique(atoms))))
    q20, _ = optimal_ordered_partition(atoms, y, 20)
    i_q = mutual_information(q, y)
    # Same atoms and same DP define both Q*_k and the 20-level information ceiling.
    i_r = mutual_information(q20, y)
    # Research plan's explicit labels: capacity=I(R;Y)-I(Q*;Y); allocation=I(Q*;Y)-I(ESI;Y).
    capacity, allocation = i_r - i_q, i_q - i_esi
    result = {"I_ESI_Y_bits": i_esi, "U": uncertainty_coefficient(esi, y),
            f"I_R_upper_DP20_atoms{n_atoms}_bits": i_r, f"I_Qstar_k{k}_atoms{n_atoms}_bits": i_q,
            "capacity_loss_bits": capacity, "allocation_loss_bits": allocation,
            "decomposition_check_bits": capacity + allocation - (i_r - i_esi)}
    for bins in (20, 10):
        result[f"I_R_plugin_equalfreq_{bins}_bins_bits"] = mutual_information(quantile_bin(risk, bins), y)
    result[f"I_R_upper_DP20_atoms500_bits"] = mutual_information(
        optimal_ordered_partition(risk, y, 20, n_atoms=500)[0], y)
    return result


def _safe_risk(d, outcome, model, n_bins):
    y = d[outcome].astype(int).to_numpy()
    if min(np.bincount(y, minlength=2)) < 5:
        return None
    return crossfit_risk(d, outcome, model=model)


def summarize(df, outcomes=("critical_outcome", "hospitalization", "reattendance_72h"), *, n_bins=20, n_atoms=200,
              n_boot=1000, bootstrap_refit=False, model="gb", bootstrap_seed=20261024):
    rows, curves, merges, fairness = [], [], [], []
    for outcome in outcomes:
        valid = df["acuity"].notna() & df[outcome].notna()
        d = df.loc[valid].copy()
        y = d[outcome].astype(int).to_numpy()
        esi = d["acuity"].astype(str).to_numpy()
        row = {"outcome": outcome, "n": len(d), "prevalence": float(np.mean(y)) if len(y) else np.nan,
               "H_Y_bits": entropy(y), "H_ESI_bits": entropy(esi), "I_ESI_Y_bits": mutual_information(esi, y),
               "U": uncertainty_coefficient(esi, y)}
        risk = _safe_risk(d, outcome, model, n_bins)
        if risk is not None:
            base = _metrics(y, esi, risk, n_bins, n_atoms=n_atoms)
            row.update({f"{k}_{model}": v for k, v in base.items()})
            # Bootstrap resamples patients and retains all visits; refit can be disabled for conditional CI.
            if n_boot > 0 and "subject_id" in d:
                def stat(ix):
                    bd = d.iloc[ix]
                    by, be = bd[outcome].astype(int).to_numpy(), bd["acuity"].astype(str).to_numpy()
                    br = crossfit_risk(bd, outcome, model=model) if bootstrap_refit else risk[ix]
                    return _metrics(by, be, br, n_bins, n_atoms=n_atoms)
                # Compute vector statistics on each patient-cluster resample.
                from .information import bootstrap_values
                values = bootstrap_values(stat, d, d["subject_id"].to_numpy(), n_boot=n_boot, seed=bootstrap_seed)
                for key in ("I_ESI_Y_bits", "U", "capacity_loss_bits", "allocation_loss_bits"):
                    lo, hi = np.quantile([v[key] for v in values], [0.025, 0.975])
                    row[f"{key}_{model}_ci95_low"], row[f"{key}_{model}_ci95_high"] = lo, hi
            for k in range(2, 9):
                q, _ = optimal_ordered_partition(risk, y, k, n_atoms=n_atoms)
                curves.append({"outcome": outcome, "model": model, "k": k, "I_Qstar_Y_bits": mutual_information(q, y)})
        else:
            for key in ("I_R_bits", "I_Qstar_bits", "capacity_loss_bits", "allocation_loss_bits"):
                row[f"{key}_{model}"] = np.nan
        rows.append(row)
        # Adjacent ESI merges use ordered numeric labels where possible.
        labels = sorted(pd.unique(esi), key=lambda x: int(x) if str(x).isdigit() else str(x))
        adjacent = [(str(a), str(b)) for a, b in zip(labels, labels[1:])]
        adjacent.extend((str(a), str(b)) for a, b in ((1, 2), (2, 3), (3, 4), (4, 5))
                        if str(a) in labels and str(b) in labels)
        for a, b in dict.fromkeys(adjacent):
            merged = np.where(np.isin(esi, [a, b]), f"{a}+{b}", esi)
            merges.append({"outcome": outcome, "merged_levels": f"{a}+{b}", "I_ESI_Y_bits": mutual_information(merged, y), "n": len(d)})
        # Fairness strata: race from ED (fallback admission race), gender, age group, insurance.
        work = d.copy()
        # Visit-time age per Xie add_age, not raw anchor_age.
        work["age_group"] = pd.cut(_age_from_anchor(work), AGE_CUTS, right=False,
                                   labels=["18-44", "45-64", "65-79", "80+"])
        for field in ("race", "gender", "age_group", "insurance"):
            if field not in work:
                continue
            for level, g in work.groupby(field, dropna=False, observed=True):
                if len(g) == 0:
                    continue
                gy = g[outcome].astype(int).to_numpy()
                ge = g["acuity"].astype(str).to_numpy()
                # Avoid unstable/per-slow model fitting in sparse demo strata.
                gr = _safe_risk(g, outcome, model, n_bins) if len(g) >= 1000 else None
                fairness.append({"outcome": outcome, "stratifier": field,
                                 "stratum": "Missing" if pd.isna(level) else str(level), "n": len(g),
                                 "I_ESI_Y_bits": mutual_information(ge, gy),
                                 "prevalence": float(np.mean(gy)),
                                 "U": uncertainty_coefficient(ge, gy),
                                 "I_R_Y_bits": mutual_information(quantile_bin(gr, n_bins), gy) if gr is not None else np.nan})
    return pd.DataFrame(rows), pd.DataFrame(fairness), pd.DataFrame(curves), pd.DataFrame(merges)
