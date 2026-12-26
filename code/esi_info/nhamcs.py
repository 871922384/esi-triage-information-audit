"""NHAMCS ED external validation (r2 plan section 9).

Public CDC NHAMCS emergency-department micro-data, 2016-2022. Survey-weighted
plug-in I(ESI;Y) and U, PSU bootstrap within CSTRATM (Rao-Wu rescaling,
m_h = n_h - 1), and a weighted cross-fitted risk-model upper bound that mirrors
the main-analysis metric definitions in ``analysis._metrics``.

This module does not modify any frozen code. It reuses
``information._codes`` / ``information._ordered_partition_counts`` for the
ordered-partition DP; weighted entropy/MI are new because the frozen estimators
are count-based. Unit weights reproduce the frozen estimators exactly (tested).

Usage (from the topic root):
    OMP_NUM_THREADS=1 python3 -m esi_info.nhamcs --cache <nhamcs-cache-dir> \
        --out workspace/results_nhamcs --run-id nhamcs-ext-20261112-r1
"""
from __future__ import annotations

import argparse
import hashlib
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

from .information import _codes, _ordered_partition_counts
from .preprocessing import preprocess_raw_vitals

# ---------------------------------------------------------------------------
# Frozen year range and variable map (verified against CDC codebooks
# docYY_ed / docYY-ed-508.pdf, item numbers cited in README).
# ---------------------------------------------------------------------------
YEARS = (2016, 2017, 2018, 2019, 2020, 2021, 2022)
FILES = {2016: "ED2016-stata.dta", 2017: "ed2017-stata.dta", 2018: "ED2018-stata.dta",
         2019: "ED2019-stata.dta", 2020: "ed2020-stata.dta", 2021: "ed2021-stata.dta",
         2022: "ed2022-stata.dta"}
COLUMNS = ["YEAR", "AGE", "SEX", "ARREMS", "TEMPF", "PULSE", "RESPR", "BPSYS", "BPDIAS", "POPCT",
           "PAINSCALE", "IMMEDR", "RFV1", "RFV2", "RFV3", "RFV4", "RFV5", "NODISP", "DOA", "DIEDED",
           "ADMITHOS", "OBSHOS", "ADMIT", "HDSTAT", "CSTRATM", "CPSUM", "PATWT"]
# MIMIC chief-complaint flags (analysis.FEATURES) -> NCHS Reason-for-Visit 4-digit modules
# (RFV // 10). Codes from the RFV classification appendix of doc22-ed-508.pdf.
COMPLAINT_RFV = {
    "chiefcom_chest_pain": (1050,),            # 1050.0 Chest pain and related symptoms
    "chiefcom_abdominal_pain": (1545,),        # 1545.0 Stomach and abdominal pain, cramps and spasms
    "chiefcom_headache": (1210,),              # 1210.0 Headache, pain in head
    "chiefcom_shortness_of_breath": (1415,),   # 1415.0 Shortness of breath
    "chiefcom_back_pain": (1905, 1910),        # 1905.0 Back symptoms; 1910.0 Low back symptoms
    "chiefcom_cough": (1440,),                 # 1440.0 Cough
    "chiefcom_nausea_vomiting": (1525, 1530),  # 1525.0 Nausea; 1530.0 Vomiting
    "chiefcom_fever_chills": (1005, 1010),     # 1005.0 Chills; 1010.0 Fever
    "chiefcom_syncope": (1030,),               # 1030.0 Fainting (syncope)
    "chiefcom_dizziness": (1225,),             # 1225.0 Vertigo - dizziness
}
NUMERIC_FEATURES = ["age", "temperature", "heartrate", "resprate", "o2sat", "sbp", "dbp", "pain"] + list(COMPLAINT_RFV)
CATEGORICAL_FEATURES = ["gender", "arrival_transport"]
OUTCOMES = ("critical_outcome", "hospitalization")
SENSITIVITY_OUTCOMES = ("critical_outcome_cc", "hospitalization_cc")
SEED = 20261024
XIE_VITALS = ("temperature", "heartrate", "resprate", "o2sat", "sbp", "dbp", "pain")
SUPPRESS = 10


# ---------------------------------------------------------------------------
# Weighted information measures
# ---------------------------------------------------------------------------
def _weights(w, n):
    w = np.ones(n) if w is None else np.asarray(w, dtype=float)
    if w.shape != (n,) or np.any(w < 0) or not np.all(np.isfinite(w)) or w.sum() <= 0:
        raise ValueError("weights must be finite, non-negative, one per row, positive total")
    return w


def weighted_entropy(x, w=None) -> float:
    x = _codes(x)
    w = _weights(w, len(x))
    p = np.bincount(x, weights=w) / w.sum()
    p = p[p > 0]
    return float(-np.sum(p * np.log2(p)))


def weighted_mutual_information(x, y, w=None) -> float:
    """Plug-in I(X;Y) in bits from the weighted joint distribution."""
    x, y = _codes(x), _codes(y)
    if len(x) != len(y) or not len(x):
        raise ValueError("x and y must have the same nonzero length")
    w = _weights(w, len(x))
    ny = int(y.max()) + 1
    joint = np.bincount(x * ny + y, weights=w, minlength=(int(x.max()) + 1) * ny).reshape(-1, ny) / w.sum()
    px, py = joint.sum(1, keepdims=True), joint.sum(0, keepdims=True)
    pos = joint > 0
    return float(max(0.0, np.sum(joint[pos] * np.log2(joint[pos] / (px @ py)[pos]))))


def weighted_uncertainty_coefficient(x, y, w=None) -> float:
    h = weighted_entropy(y, w)
    return weighted_mutual_information(x, y, w) / h if h > 0 else float("nan")


def weighted_risk_atoms(risk, w=None, n_atoms: int = 200):
    """Weighted analogue of ``information.risk_atoms`` (identical for unit weights)."""
    risk = np.asarray(risk, dtype=float)
    if risk.ndim != 1 or not len(risk) or not np.all(np.isfinite(risk)):
        raise ValueError("risk must be a nonempty finite vector")
    w = _weights(w, len(risk))
    levels, inverse = np.unique(risk, return_inverse=True)
    mass = np.bincount(inverse, weights=w)
    midpoint = np.cumsum(mass) - mass / 2
    level_atom = np.minimum((midpoint * n_atoms / w.sum()).astype(int), n_atoms - 1)
    atoms = level_atom[inverse]
    remap = np.full(n_atoms, -1, dtype=int)
    used = np.unique(atoms)
    remap[used] = np.arange(len(used))
    return remap[atoms]


def weighted_ordered_partition(atoms, y, w, k: int):
    """Max weighted I(Q;Y) over ordered partitions of integer atoms (frozen DP reused)."""
    atoms, y = np.asarray(atoms, dtype=int), _codes(y)
    w = _weights(w, len(atoms))
    m, classes = int(atoms.max() + 1), int(y.max() + 1)
    counts = np.zeros((m, classes), dtype=float)
    np.add.at(counts, (atoms, y), w)
    # Drop zero-mass atoms (possible under bootstrap reweighting) so the DP
    # sees only occupied ordered atoms; remap back afterwards.
    occupied = counts.sum(1) > 0
    index = np.cumsum(occupied) - 1
    counts = counts[occupied]
    m = len(counts)
    dp, prev = _ordered_partition_counts(counts, k)
    k = min(int(k), m)
    cuts, b = [], m
    for q in range(k, 0, -1):
        b = prev[q, b]
        if q > 1:
            cuts.append(b)
    cuts = np.array(sorted(cuts), dtype=int)
    return np.searchsorted(cuts, index[atoms], side="right"), cuts


def weighted_metrics(y, esi, risk, w, *, n_atoms=200):
    """Weighted counterpart of ``analysis._metrics`` (same definitions, DP20/200 atoms)."""
    y, esi, risk, w = np.asarray(y), np.asarray(esi), np.asarray(risk, float), np.asarray(w, float)
    keep = w > 0
    y, esi, risk, w = y[keep], esi[keep], risk[keep], w[keep]
    i_esi = weighted_mutual_information(esi, y, w)
    k = len(np.unique(esi))
    atoms = weighted_risk_atoms(risk, w, n_atoms)
    q, _ = weighted_ordered_partition(atoms, y, w, min(k, len(np.unique(atoms))))
    q20, _ = weighted_ordered_partition(atoms, y, w, 20)
    i_q = weighted_mutual_information(q, y, w)
    i_r = weighted_mutual_information(q20, y, w)
    capacity, allocation = i_r - i_q, i_q - i_esi
    return {"I_ESI_Y_bits": i_esi, "U": weighted_uncertainty_coefficient(esi, y, w),
            "I_R_upper_DP20_atoms200_bits": i_r, "I_Qstar_k5_atoms200_bits": i_q,
            "capacity_loss_bits": capacity, "allocation_loss_bits": allocation,
            "share_ESI_of_R": i_esi / i_r if i_r > 0 else np.nan,
            "decomposition_check_bits": capacity + allocation - (i_r - i_esi)}


# ---------------------------------------------------------------------------
# PSU bootstrap within strata
# ---------------------------------------------------------------------------
def psu_bootstrap_multipliers(strata, psu, n_boot=1000, seed=SEED):
    """Rao-Wu rescaling bootstrap weight multipliers, shape (n_boot, n_rows).

    Within each stratum h with n_h PSUs, draw n_h - 1 PSUs with replacement;
    a PSU drawn c times gets multiplier c * n_h / (n_h - 1). Single-PSU strata
    keep multiplier 1 (no variance contribution). Generated serially from one
    ``default_rng(seed)`` in sorted stratum order, so results are deterministic.
    """
    strata, psu = np.asarray(strata), np.asarray(psu)
    pairs = pd.DataFrame({"s": strata, "p": psu})
    unit = pairs.groupby(["s", "p"], sort=True).ngroup().to_numpy()
    unit_table = pairs.assign(u=unit).drop_duplicates("u").sort_values("u")
    unit_stratum = unit_table["s"].to_numpy()
    groups = [np.flatnonzero(unit_stratum == s) for s in sorted(pd.unique(unit_stratum))]
    rng = np.random.default_rng(seed)
    out = np.empty((n_boot, len(strata)))
    for r in range(n_boot):
        mult_unit = np.ones(len(unit_table))
        for g in groups:
            n_h = len(g)
            if n_h < 2:
                continue
            counts = np.bincount(rng.integers(0, n_h, size=n_h - 1), minlength=n_h)
            mult_unit[g] = counts * n_h / (n_h - 1)
        out[r] = mult_unit[unit]
    return out


# ---------------------------------------------------------------------------
# Data loading and variable map
# ---------------------------------------------------------------------------
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_years(raw_dir):
    frames = []
    for year in YEARS:
        path = Path(raw_dir) / FILES[year]
        reader = pd.io.stata.StataReader(path)
        available = reader.variable_labels()
        d = pd.read_stata(path, convert_categoricals=False, columns=[c for c in COLUMNS if c in available])
        missing = [c for c in COLUMNS if c not in d]
        if missing:
            raise ValueError(f"{year}: missing codebook variables {missing}")
        if not (d["YEAR"] == year).all():
            raise ValueError(f"{path}: YEAR mismatch")
        frames.append(d)
    return pd.concat(frames, ignore_index=True)


def recode(raw: pd.DataFrame) -> pd.DataFrame:
    """Apply the frozen variable map. Codes per CDC codebooks (see README)."""
    d = pd.DataFrame(index=raw.index)
    d["year"] = raw["YEAR"].astype(int)
    d["age"] = raw["AGE"].astype(float)
    d["gender"] = raw["SEX"].map({1: "F", 2: "M"})
    d["arrival_transport"] = raw["ARREMS"].map({1: "AMBULANCE", 2: "NOT_AMBULANCE"}).fillna("UNKNOWN")
    def vital(col, special=()):
        v = raw[col].astype(float)
        return v.where((v >= 0) & ~v.isin(special))
    d["temperature"] = vital("TEMPF") / 10.0          # implied decimal (item TEMPF)
    d["heartrate"] = vital("PULSE", (998,))           # 998 = Doppler
    d["resprate"] = vital("RESPR")
    d["o2sat"] = vital("POPCT")
    d["sbp"] = vital("BPSYS")
    d["dbp"] = vital("BPDIAS", (998,))                # 998 = P/Palp/Doppler
    d["pain"] = vital("PAINSCALE")                    # -9 blank, -8 unknown
    # Protocol specification §D.1 (2026-11-13): after the codebook codes above are set to missing and
    # TEMPF's implied decimal is restored (degrees F), apply the same Xie rules as MIMIC r3:
    # F -> C, then Xie's valid/outlier ranges (preprocessing.preprocess_raw_vitals).
    raw_vitals = d[list(XIE_VITALS)].copy()
    d[list(XIE_VITALS)] = preprocess_raw_vitals(raw_vitals)[list(XIE_VITALS)]
    rfv4 = np.stack([np.where(raw[c] > 0, raw[c] // 10, -1) for c in ("RFV1", "RFV2", "RFV3", "RFV4", "RFV5")], 1)
    for name, codes in COMPLAINT_RFV.items():
        d[name] = np.isin(rfv4, codes).any(axis=1).astype(float)
    immedr = raw["IMMEDR"].astype(int)
    d["immedr"] = immedr
    d["acuity"] = immedr.where(immedr.between(1, 5))
    d["triage_status"] = np.select(
        [immedr.between(1, 5), immedr == 0, immedr == 7, immedr == -8, immedr == -9],
        ["ESI_1_5", "no_triage_reported(0)", "ESA_without_triage(7)", "unknown(-8)", "blank(-9)"], "other")
    admitted = raw["ADMITHOS"].eq(1)
    d["hospitalization"] = (admitted | raw["OBSHOS"].eq(1)).astype(float)
    d["died_ed"] = raw["DIEDED"].eq(1)
    d["critical_care_admit"] = raw["ADMIT"].eq(1)
    d["died_hospital"] = raw["HDSTAT"].eq(2)
    d["doa"] = raw["DOA"].eq(1)
    crit = d["died_ed"] | d["critical_care_admit"] | d["died_hospital"]
    d["critical_outcome"] = crit.astype(float)
    # Complete-case sensitivity: drop visits whose disposition is unanswered
    # (NODISP=1) and, for critical, admitted visits with unknown/blank ADMIT or
    # HDSTAT unless already positive.
    nodisp = raw["NODISP"].eq(1)
    d["hospitalization_cc"] = d["hospitalization"].where(~nodisp)
    unknown_admit = admitted & (raw["ADMIT"].isin([-8, -9]) | raw["HDSTAT"].isin([-8, -9]))
    d["critical_outcome_cc"] = d["critical_outcome"].where(~nodisp & (crit | ~unknown_admit))
    d["stratum"], d["psu"], d["weight"] = raw["CSTRATM"].astype(int), raw["CPSUM"].astype(int), raw["PATWT"].astype(float)
    return d


def vitals_cleaning_counts(raw: pd.DataFrame) -> pd.DataFrame:
    """Aggregate counts only: per vital, values left after codebook codes, set missing by Xie's
    outlier rule, clipped to valid_low / valid_high (spec §D.4; adults with ESI 1-5)."""
    from .preprocessing import VITALS_VALID_RANGE
    d = recode(raw)
    keep = (d.age >= 18) & d.acuity.notna()
    col = {"temperature": ("TEMPF", ()), "heartrate": ("PULSE", (998,)), "resprate": ("RESPR", ()),
           "o2sat": ("POPCT", ()), "sbp": ("BPSYS", ()), "dbp": ("BPDIAS", (998,)), "pain": ("PAINSCALE", ())}
    rows = []
    for v, (c, special) in col.items():
        x = raw.loc[keep, c].astype(float)
        coded = x.where((x >= 0) & ~x.isin(special))
        if v == "temperature":
            coded = (coded / 10.0 - 32) * (5 / 9)
        b = VITALS_VALID_RANGE[v]
        present = coded.notna()
        out = present & ((coded < b["outlier_low"]) | (coded > b["outlier_high"]))
        lo = present & ~out & (coded < b["valid_low"])
        hi = present & ~out & (coded > b["valid_high"])
        rows.append({"vital": v, "nhamcs_item": c, "records": int(keep.sum()),
                     "missing_by_codebook_code": _supp(int((~present).sum())), "present_after_codes": _supp(int(present.sum())),
                     "set_missing_by_xie_outlier_rule": _supp(int(out.sum())),
                     "clipped_to_valid_low": _supp(int(lo.sum())), "clipped_to_valid_high": _supp(int(hi.sum()))})
    return pd.DataFrame(rows)


def crossfit_risk_weighted(d, outcome, n_splits=5, seed=SEED):
    """Weighted analogue of ``analysis.crossfit_risk`` (GB, same preprocessing)."""
    from sklearn.compose import ColumnTransformer
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.impute import SimpleImputer
    from sklearn.model_selection import StratifiedKFold
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import OneHotEncoder, StandardScaler
    y = d[outcome].astype(int).to_numpy()
    w = d["weight"].to_numpy()
    X = d[NUMERIC_FEATURES + CATEGORICAL_FEATURES]
    prep = ColumnTransformer([
        ("num", make_pipeline(SimpleImputer(strategy="median", add_indicator=True), StandardScaler()), NUMERIC_FEATURES),
        ("cat", make_pipeline(SimpleImputer(strategy="most_frequent"),
                              OneHotEncoder(handle_unknown="ignore", sparse_output=False)), CATEGORICAL_FEATURES)])
    pred = np.full(len(d), np.nan)
    for train, test in StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed).split(np.zeros(len(y)), y):
        pipe = make_pipeline(prep, HistGradientBoostingClassifier(max_iter=50, random_state=1))
        sw = w[train] / w[train].mean()
        pipe.fit(X.iloc[train], y[train], histgradientboostingclassifier__sample_weight=sw)
        pred[test] = pipe.predict_proba(X.iloc[test])[:, 1]
    return pred


def _supp(n):
    return f"<{SUPPRESS}" if 0 < n < SUPPRESS else int(n)


def _ci(values):
    v = np.asarray(values, dtype=float)
    lo, hi = np.quantile(v, [0.025, 0.975])
    return lo, hi, float(np.std(v, ddof=1))


def _boot_cols(prefix, values, point):
    """Percentile CI (primary, pre-specified) plus bootstrap SE, mean and bias = mean - point.

    Protocol specification §C.2 (2026-11-13): the DP upper bound and capacity loss are optimistic (the DP
    re-optimises the cut points on every resample), so bias and SE are reported next to the
    percentile CI for both MIMIC and NHAMCS; no bias-corrected interval is used as the main result."""
    lo, hi, se = _ci(values)
    m = float(np.mean(np.asarray(values, dtype=float)))
    return {f"{prefix}_ci95_low": lo, f"{prefix}_ci95_high": hi, f"{prefix}_boot_se": se,
            f"{prefix}_boot_mean": m, f"{prefix}_boot_bias": m - float(point)}


MISSING_ESI_GROUPS = ("no_triage_reported(0)", "ESA_without_triage(7)", "unknown(-8)", "blank(-9)")


def missing_esi_outcomes(d_all):
    """Protocol specification §C.3: descriptive only (no inference). Weighted outcome rates of adult visits with a
    valid ESI vs without one (pooled and by IMMEDR code). Rates suppressed when events < 10."""
    adults = d_all[d_all.age >= 18]
    groups = [("ESI_1_5", adults[adults.triage_status == "ESI_1_5"]),
              ("missing_any", adults[adults.triage_status != "ESI_1_5"])]
    groups += [(f"missing_{g}", adults[adults.triage_status == g]) for g in MISSING_ESI_GROUPS]
    rows = []
    for label, g in groups:
        for years, gy in (("2016-2022", g), ("2017-2022", g[g.year != 2016])):
            row = {"group": label, "years": years, "n_records": _supp(len(gy)),
                   "weighted_visits": round(float(gy.weight.sum())) if len(gy) >= SUPPRESS else np.nan}
            for o in OUTCOMES:
                ev = int(gy[o].sum())
                row[f"{o}_events"] = _supp(ev)
                row[f"{o}_weighted_rate"] = (float((gy.weight * gy[o]).sum() / gy.weight.sum())
                                             if ev >= SUPPRESS else np.nan)
            rows.append(row)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Pipeline
# ---------------------------------------------------------------------------
def run(cache, out, run_id, n_boot=1000):
    t0 = time.time()
    cache, out = Path(cache), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    raw = load_years(cache / "raw")
    d_all = recode(raw)
    vitals_cleaning_counts(raw).to_csv(out / f"{run_id}-vitals-cleaning.csv", index=False)

    # Flow: all visits -> adults -> triage status.
    flow = []
    for year in list(YEARS) + ["all"]:
        dy = d_all if year == "all" else d_all[d_all.year == year]
        adults = dy[dy.age >= 18]
        rows = [("all_visits", dy), ("age_ge_18", adults)]
        rows += [(f"adult_{s}", adults[adults.triage_status == s]) for s in
                 ("ESI_1_5", "no_triage_reported(0)", "ESA_without_triage(7)", "unknown(-8)", "blank(-9)", "other")]
        for step, part in rows:
            flow.append({"year": year, "step": step, "n_records": _supp(len(part)),
                         "weighted_visits": round(float(part.weight.sum())) if len(part) >= SUPPRESS else np.nan})
    pd.DataFrame(flow).to_csv(out / f"{run_id}-flow.csv", index=False)

    d = d_all[(d_all.age >= 18) & d_all.acuity.notna()].reset_index(drop=True)
    esi = d["acuity"].astype(int).astype(str).to_numpy()
    w = d["weight"].to_numpy()
    mult = psu_bootstrap_multipliers(d["stratum"].to_numpy(), d["psu"].to_numpy(), n_boot=n_boot, seed=SEED)
    t_boot0 = time.time()

    # ESI-level table.
    levels = []
    for lvl in ("1", "2", "3", "4", "5"):
        m = esi == lvl
        row = {"esi": lvl, "n_records": _supp(m.sum()), "weighted_share": float(w[m].sum() / w.sum())}
        for o in OUTCOMES:
            ev = int(d.loc[m, o].sum())
            row[f"{o}_events"] = _supp(ev)
            row[f"{o}_weighted_rate"] = float((w[m] * d.loc[m, o]).sum() / w[m].sum()) if ev >= SUPPRESS else np.nan
        levels.append(row)
    pd.DataFrame(levels).to_csv(out / f"{run_id}-esi-levels.csv", index=False)

    # Components of critical outcome (unweighted record counts, suppressed).
    comp = {k: _supp(int(d[k].sum())) for k in ("died_ed", "critical_care_admit", "died_hospital", "doa")}
    comp.update({"critical_outcome": _supp(int(d.critical_outcome.sum()))})
    pd.DataFrame([comp]).to_csv(out / f"{run_id}-critical-components.csv", index=False)

    summary, per_rep = [], {}
    for o in OUTCOMES:
        y = d[o].astype(int).to_numpy()
        risk = crossfit_risk_weighted(d, o)
        base = weighted_metrics(y, esi, risk, w)
        reps = [weighted_metrics(y, esi, risk, w * mult[r]) for r in range(n_boot)]
        per_rep[o] = reps
        row = {"outcome": o, "n_records": len(d), "events": _supp(int(y.sum())), "weighted_visits": float(w.sum()),
               "weighted_prevalence": float((w * y).sum() / w.sum()), "H_Y_bits": weighted_entropy(y, w),
               "I_ESI_Y_bits_unweighted": weighted_mutual_information(esi, y),
               "U_unweighted": weighted_uncertainty_coefficient(esi, y), "model": "gb_weighted_crossfit"}
        for key, val in base.items():
            row[key] = val
            if key != "decomposition_check_bits":
                row.update(_boot_cols(key, [r[key] for r in reps], val))
        summary.append(row)

    # Sensitivities (I and U only): complete-case outcomes; excluding 2016 (7% rescaled IMMEDR).
    sens = []
    def iu_rows(label, mask, o):
        y = d.loc[mask, o].astype(int).to_numpy()
        e, ww, mm = esi[mask], w[mask], mult[:, mask]
        vals = {"I_ESI_Y_bits": weighted_mutual_information(e, y, ww), "U": weighted_uncertainty_coefficient(e, y, ww)}
        reps = [(weighted_mutual_information(e[mm[r] > 0], y[mm[r] > 0], (ww * mm[r])[mm[r] > 0]),
                 weighted_uncertainty_coefficient(e[mm[r] > 0], y[mm[r] > 0], (ww * mm[r])[mm[r] > 0])) for r in range(n_boot)]
        row = {"analysis": label, "years": "2017-2022" if label == "excluding_2016" else "2016-2022",
               "outcome": o, "n_records": int(mask.sum()), "events": _supp(int(y.sum())),
               "weighted_prevalence": float((ww * y).sum() / ww.sum())}
        for j, key in enumerate(("I_ESI_Y_bits", "U")):
            row[key] = vals[key]
            row.update(_boot_cols(key, [r[j] for r in reps], vals[key]))
        return row
    for o, base_o in zip(SENSITIVITY_OUTCOMES, OUTCOMES):
        sens.append(iu_rows("complete_case", d[o].notna().to_numpy(), o))
    for o in OUTCOMES:
        sens.append(iu_rows("excluding_2016", (d.year != 2016).to_numpy(), o))
    pd.DataFrame(sens).to_csv(out / f"{run_id}-sensitivity.csv", index=False)
    missing_esi_outcomes(d_all).to_csv(out / f"{run_id}-missing-esi-outcomes.csv", index=False)

    # Per-year descriptive point estimates (no CI, no trend test).
    by_year = []
    for year in YEARS:
        m = (d.year == year).to_numpy()
        for o in OUTCOMES:
            y = d.loc[m, o].astype(int).to_numpy()
            by_year.append({"year": year, "outcome": o, "n_records": _supp(m.sum()), "events": _supp(int(y.sum())),
                            "weighted_prevalence": float((w[m] * y).sum() / w[m].sum()) if y.sum() >= SUPPRESS else np.nan,
                            "I_ESI_Y_bits": weighted_mutual_information(esi[m], y, w[m]),
                            "U": weighted_uncertainty_coefficient(esi[m], y, w[m])})
    pd.DataFrame(by_year).to_csv(out / f"{run_id}-by-year.csv", index=False)

    pd.DataFrame(summary).to_csv(out / f"{run_id}-summary.csv", index=False)
    with open(out / f"{run_id}-bootstrap-replicates.json", "w") as fh:
        json.dump({o: reps for o, reps in per_rep.items()}, fh)
    n_units = pd.DataFrame({"s": d.stratum, "p": d.psu}).drop_duplicates()
    manifest = {
        "run_id": run_id, "years": list(YEARS), "n_records_analytic": int(len(d)),
        "weighted_visits_analytic": float(w.sum()), "n_strata": int(n_units.s.nunique()), "n_psu": int(len(n_units)),
        "single_psu_strata": int((n_units.groupby("s").size() < 2).sum()),
        "n_boot": n_boot, "bootstrap": "Rao-Wu rescaling, m_h=n_h-1, PSU=CPSUM within CSTRATM, fixed cross-fit predictions",
        "seed": SEED, "suppression": f"record counts <{SUPPRESS} shown as '<{SUPPRESS}'",
        "main_years": "2016-2022 (pre-specified, unchanged after results)",
        "prespecified_sensitivity": "2017-2022 (excluding_2016; OBSHOS undercount 2014-2016, IMMEDR rescaling)",
        "ci": "percentile bootstrap (primary); boot_se, boot_mean, boot_bias = mean - point reported alongside",
        "specification": "protocol-specification §C, §D",
        "vitals": "codebook codes -> missing; TEMPF/10 (F); then Xie: F->C, outlier->missing, clip to valid range",
        "data_sha256": {FILES[y]: sha256(cache / "raw" / FILES[y]) for y in YEARS},
        "code_sha256": {"nhamcs.py": sha256(Path(__file__)), "information.py": sha256(Path(__file__).with_name("information.py")),
                        "preprocessing.py": sha256(Path(__file__).with_name("preprocessing.py"))},
        "runtime_seconds": {"total": round(time.time() - t0, 1), "after_bootstrap_setup": round(time.time() - t_boot0, 1)},
    }
    (out / f"{run_id}-manifest.json").write_text(json.dumps(manifest, indent=2))
    return manifest


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--run-id", required=True)
    p.add_argument("--n-boot", type=int, default=1000)
    a = p.parse_args(argv)
    print(json.dumps(run(a.cache, a.out, a.run_id, a.n_boot), indent=2))


if __name__ == "__main__":
    main()
