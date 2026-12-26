"""T3 run r3 = r1 items + r2 supplement (supplement plan §0-§8;
protocol specification §A: vitals cleaned, non-model anchor, one run).

Main configuration only (cli defaults). This module only *calls* the frozen
analysis/information/cohort/preprocessing functions; quantities they do not
expose (flow counts, strata, ratios, merges deltas, ...) are recomputed here.

Subcommands::

    python -m esi_info.supplement serial   --data-root D --out O [--n-boot B] [--anchor-summary S]
    python -m esi_info.supplement run      --task TASK.json          # sharded (remote)
    python -m esi_info.supplement validate RESULTS [--r1-results R1]  # stdlib+numpy check on the Mac

Pre-specified choices (frozen in code):
* race groups by prefix -> RACE_MAP (all 33 raw values seen in r1; unseen value fails closed);
  missing race -> "Unknown"; insurance "No charge" -> "Other";
* references: race White, gender F, age 18-44, insurance Medicare;
* Miller-Madow: I_MM = I_plugin - (|ESI|-1)(|Y|-1) / (2 N ln 2), |.| = observed levels;
* heterogeneity: Wald W = D' S^-1 D, S = bootstrap covariance (np.cov, ddof=1) of the
  non-reference difference vector, df = number of non-reference strata; Holm over the 4
  attributes within an outcome (information.holm_adjust);
* "information parity": every non-reference U-difference CI within +-10 % of reference U;
* 4+5 merge "negligible" iff CI upper of dI/I(ESI;Y) < 5 %;
* within-ESI: I(quantile_bin(R|ESI=l, 20); Y) using main cross-fitted gb R; ESI 3 primary;
* KSG/Ross: ross_mixed_mi(discrete_x=Y, continuous_y=R, k) for k=3 (primary), 5, 10; gb and lr R;
  point estimates only.
* anchor (spec §A.3): every quantity that does not use the risk model must equal r1 bit for bit:
  early in s_prep (n, prevalence, H, I(ESI;Y), U, merges of the main cohort) and, per item, every
  non-model column of the four CLI tables (s_anchor/<item>); any difference stops the run;
* bootstrap bias (replicate mean - point) and SE (ddof=1) reported next to percentile CIs (spec §C.2).
"""
from __future__ import annotations

import os

from .shard_core import set_single_thread_env

set_single_thread_env()

import argparse  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import pickle  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

from . import shard_core as sc  # noqa: E402

OUTCOMES = ("critical_outcome", "hospitalization", "reattendance_72h")
N_BINS, N_ATOMS, SEED, N_SPLITS = 20, 200, 20261024, 5
ESI_LEVELS = (1, 2, 3, 4, 5)
MERGES = ((1, 2), (2, 3), (3, 4), (4, 5))
CURVE_K = tuple(range(2, 11))
KSG_K = (3, 5, 10)
MODELS_KSG = ("gb", "lr")
AGE_LABELS = ["18-44", "45-64", "65-79", "80+"]   # identical to analysis.summarize
ATTRS = ("race_group", "gender", "age_group", "insurance_group")
REFS = {"race_group": "White", "gender": "F", "age_group": "18-44", "insurance_group": "Medicare"}
PARITY_MARGIN, MERGE_NEGLIGIBLE = 0.10, 0.05
VITALS = ("temperature", "heartrate", "resprate", "o2sat", "sbp", "dbp", "pain")

RACE_MAP = {
    "WHITE": "White", "WHITE - BRAZILIAN": "White", "WHITE - EASTERN EUROPEAN": "White",
    "WHITE - OTHER EUROPEAN": "White", "WHITE - RUSSIAN": "White",
    "BLACK/AFRICAN": "Black", "BLACK/AFRICAN AMERICAN": "Black", "BLACK/CAPE VERDEAN": "Black",
    "BLACK/CARIBBEAN ISLAND": "Black",
    "HISPANIC OR LATINO": "Hispanic/Latino", "HISPANIC/LATINO - CENTRAL AMERICAN": "Hispanic/Latino",
    "HISPANIC/LATINO - COLUMBIAN": "Hispanic/Latino", "HISPANIC/LATINO - CUBAN": "Hispanic/Latino",
    "HISPANIC/LATINO - DOMINICAN": "Hispanic/Latino", "HISPANIC/LATINO - GUATEMALAN": "Hispanic/Latino",
    "HISPANIC/LATINO - HONDURAN": "Hispanic/Latino", "HISPANIC/LATINO - MEXICAN": "Hispanic/Latino",
    "HISPANIC/LATINO - PUERTO RICAN": "Hispanic/Latino", "HISPANIC/LATINO - SALVADORAN": "Hispanic/Latino",
    "ASIAN": "Asian", "ASIAN - ASIAN INDIAN": "Asian", "ASIAN - CHINESE": "Asian", "ASIAN - KOREAN": "Asian",
    "ASIAN - SOUTH EAST ASIAN": "Asian",
    "AMERICAN INDIAN/ALASKA NATIVE": "Other", "NATIVE HAWAIIAN OR OTHER PACIFIC ISLANDER": "Other",
    "MULTIPLE RACE/ETHNICITY": "Other", "PORTUGUESE": "Other", "SOUTH AMERICAN": "Other", "OTHER": "Other",
    "UNKNOWN": "Unknown", "UNABLE TO OBTAIN": "Unknown", "PATIENT DECLINED TO ANSWER": "Unknown",
}
RACE_GROUPS = ("White", "Black", "Hispanic/Latino", "Asian", "Other", "Unknown")
INSURANCE_MAP = {"No charge": "Other"}


class AnchorError(RuntimeError):
    """Recomputed main risk does not reproduce r1 (plan §0 hard acceptance)."""


# ------------------------------------------------------------ small helpers ----
def map_race(v):
    import pandas as pd
    if v is None or (isinstance(v, float) and math.isnan(v)) or pd.isna(v):
        return "Unknown"
    if v not in RACE_MAP:
        raise KeyError(f"race value not in the frozen map: {v!r}")
    return RACE_MAP[v]


def miller_madow_mi(x, y):
    from .information import mutual_information
    import numpy as np
    n = len(x)
    kx, ky = len(np.unique(np.asarray(x))), len(np.unique(np.asarray(y)))
    return mutual_information(x, y) - (kx - 1) * (ky - 1) / (2 * n * math.log(2))


def wald_from_cov(d, cov):
    import numpy as np
    from scipy.stats import chi2
    d = np.asarray(d, dtype=float)
    cov = np.atleast_2d(np.asarray(cov, dtype=float))
    w = float(d @ np.linalg.solve(cov, d))
    df = len(d)
    return w, df, float(chi2.sf(w, df))


def wald_test(point_diffs, rep_diffs):
    """point_diffs: (m,), rep_diffs: (B, m) bootstrap replicate differences."""
    import numpy as np
    rep = np.asarray(rep_diffs, dtype=float)
    if not np.all(np.isfinite(rep)) or not np.all(np.isfinite(point_diffs)):
        return float("nan"), len(point_diffs), float("nan"), "non-finite bootstrap replicate"
    cov = np.atleast_2d(np.cov(rep, rowvar=False))
    try:
        w, df, p = wald_from_cov(point_diffs, cov)
    except np.linalg.LinAlgError:
        return float("nan"), len(point_diffs), float("nan"), "singular bootstrap covariance"
    return w, df, p, ""


def ci(values):
    import numpy as np
    v = np.asarray(values, dtype=float)
    lo, hi = np.quantile(v, [0.025, 0.975])   # same call as analysis.summarize
    return float(lo), float(hi)


# ------------------------------------------------------------------ context ----
MODEL_MARKERS = ("I_R", "Qstar", "capacity", "allocation", "decomposition", "plugin")


def is_model_column(col):
    """Columns of the CLI tables that depend on the risk model (spec §A: expected to change)."""
    return any(m in col for m in MODEL_MARKERS)


def nonmodel_points(ctx):
    """Main-cohort quantities that do not use R, computed exactly as analysis.summarize does."""
    import numpy as np
    import pandas as pd
    from .information import entropy, mutual_information, uncertainty_coefficient
    out = {}
    esi = ctx["esi"]
    for o in OUTCOMES:
        y = ctx["y"][o]
        out[f"{o}|n"] = len(y)
        out[f"{o}|prevalence"] = float(np.mean(y))
        out[f"{o}|H_Y_bits"] = entropy(y)
        out[f"{o}|H_ESI_bits"] = entropy(esi)
        out[f"{o}|I_ESI_Y_bits"] = mutual_information(esi, y)
        out[f"{o}|U"] = uncertainty_coefficient(esi, y)
        labels = sorted(pd.unique(esi), key=lambda x: int(x) if str(x).isdigit() else str(x))
        adjacent = [(str(a), str(b)) for a, b in zip(labels, labels[1:])]
        for a, b in dict.fromkeys(adjacent):
            merged = np.where(np.isin(esi, [a, b]), f"{a}+{b}", esi)
            out[f"{o}|merge|{a}+{b}"] = mutual_information(merged, y)
    return out


def anchor_from_r1(summary_csv, merges_csv):
    """Early anchor strings from r1-format main-summary.csv / main-merges.csv."""
    import csv
    a = {}
    with open(summary_csv, newline="") as f:
        for r in csv.DictReader(f):
            for c in ("n", "prevalence", "H_Y_bits", "H_ESI_bits", "I_ESI_Y_bits", "U"):
                a[f"{r['outcome']}|{c}"] = r[c]
    with open(merges_csv, newline="") as f:
        for r in csv.DictReader(f):
            a[f"{r['outcome']}|merge|{r['merged_levels']}"] = r["I_ESI_Y_bits"]
    return a


def check_anchor(values, anchor):
    """Compare recomputed non-model values with r1 strings; raise AnchorError on any difference."""
    if anchor is None:
        return {k: {"recomputed": repr(v), "r1": None, "equal": None} for k, v in sorted(values.items())}
    rec = {}
    for k in sorted(set(values) | set(anchor)):
        v, r1 = values.get(k), anchor.get(k)
        if v is not None and isinstance(r1, str) and r1.startswith("<"):
            # small-cell suppressed in r1's table: exact cell compared by the item digest (s_anchor)
            rec[k] = {"recomputed": repr(v), "r1": r1, "equal": True, "note": "suppressed in r1; see s_anchor"}
            continue
        eq = v is not None and r1 is not None and (int(r1) == v if k.endswith("|n") else float(r1) == float(v))
        rec[k] = {"recomputed": repr(v), "r1": r1, "equal": bool(eq)}
    bad = {k: x for k, x in rec.items() if not x["equal"]}
    if bad:
        raise AnchorError(f"non-model quantities differ from r1: {bad}")
    return rec


def nonmodel_table_digest(path):
    """sha256 of the non-model columns of one CLI output table (cells as written, row order kept)."""
    import csv
    with open(path, newline="") as f:
        rows = list(csv.reader(f))
    if not rows:
        return sc.sha256_bytes(b"[]"), [], 0
    header = rows[0]
    keep = [i for i, c in enumerate(header) if not is_model_column(c)]
    proj = [[header[i] for i in keep]] + [[r[i] for i in keep] for r in rows[1:]]
    return sc.sha256_bytes(sc.canon(proj).encode()), [header[i] for i in keep], len(rows) - 1


CLI_TABLES = ("summary", "fairness", "curve", "merges")


def outcome_frame(cohort, outcome):
    valid = cohort["acuity"].notna() & cohort[outcome].notna()   # identical to summarize
    return cohort.loc[valid].copy()


def build_context(cohort):
    """Arrays the replicate statistics need (row order = summarize's d)."""
    import numpy as np
    import pandas as pd
    from .analysis import AGE_CUTS, _age_from_anchor
    frames = {o: outcome_frame(cohort, o) for o in OUTCOMES}
    base = frames[OUTCOMES[0]]
    for o in OUTCOMES[1:]:
        if not frames[o].index.equals(base.index):
            raise RuntimeError("outcome frames differ; shared bootstrap draws would not apply")
    d = base
    age_group = pd.cut(_age_from_anchor(d), AGE_CUTS, right=False, labels=AGE_LABELS)
    def lab(series):
        s = series.astype(object)
        return np.asarray(s.where(pd.notna(s), "Missing").astype(str), dtype=object)
    strata = {
        "race_group": np.asarray([map_race(v) for v in d["race"]], dtype=object),
        "gender": lab(d["gender"]),
        "age_group": lab(age_group),
        "insurance_group": np.asarray([("Missing" if pd.isna(v) else INSURANCE_MAP.get(v, v)) for v in d["insurance"]],
                                      dtype=object),
        "year_group": lab(d["anchor_year_group"]) if "anchor_year_group" in d else np.asarray(["Missing"] * len(d), dtype=object),
    }
    race_raw = lab(d["race"])
    levels = {a: sorted(set(v.tolist())) for a, v in strata.items()}
    ctx = {"y": {o: frames[o][o].astype(int).to_numpy() for o in OUTCOMES},
           "esi": d["acuity"].astype(str).to_numpy(),
           "esi_num": pd.to_numeric(d["acuity"], errors="coerce").to_numpy(dtype=float),
           "subject_ids": d["subject_id"].to_numpy(), "strata": strata, "levels": levels,
           "race_raw": race_raw, "race_raw_levels": sorted(set(race_raw.tolist())), "n": int(len(d))}
    return ctx, frames


def _sub(a, ix):
    return a if ix is None else a[ix]


def rep_stats(ctx, risks, ix=None):
    """All bootstrap-able statistics for one draw (ix=None: the full sample)."""
    import numpy as np
    from .analysis import _metrics
    from .information import mutual_information, quantile_bin, uncertainty_coefficient
    out = {}
    esi, esin = _sub(ctx["esi"], ix), _sub(ctx["esi_num"], ix)
    labs = {a: _sub(v, ix) for a, v in ctx["strata"].items()}
    n = len(esi)
    for o in OUTCOMES:
        y, r = _sub(ctx["y"][o], ix), _sub(risks[o], ix)
        m = _metrics(y, esi, r, N_BINS, n_atoms=N_ATOMS)
        for k, v in m.items():
            out[f"{o}|m|{k}"] = float(v)
        iesi, ir = m["I_ESI_Y_bits"], m[f"I_R_upper_DP20_atoms{N_ATOMS}_bits"]
        out[f"{o}|ratio|I_ESI_over_I_R"] = iesi / ir if ir > 0 else float("nan")
        out[f"{o}|ratio|capacity_over_I_R"] = m["capacity_loss_bits"] / ir if ir > 0 else float("nan")
        out[f"{o}|ratio|allocation_over_I_R"] = m["allocation_loss_bits"] / ir if ir > 0 else float("nan")
        kx, ky = len(np.unique(esi)), len(np.unique(y))
        out[f"{o}|mm|I_ESI_Y_bits_MM"] = iesi - (kx - 1) * (ky - 1) / (2 * n * math.log(2))
        for a, b in MERGES:
            if not ((esin == a).any() and (esin == b).any()):
                im = float("nan")
            else:
                im = mutual_information(np.where((esin == a) | (esin == b), f"{a}+{b}", esi), y)
            out[f"{o}|merge|{a}+{b}|I_merged"] = im
            out[f"{o}|merge|{a}+{b}|delta_I"] = iesi - im
            out[f"{o}|merge|{a}+{b}|delta_over_I_ESI"] = (iesi - im) / iesi if iesi > 0 else float("nan")
        for attr, lab in labs.items():
            for lv in ctx["levels"][attr]:
                mask = lab == lv
                ns = int(mask.sum())
                key = f"{o}|strat|{attr}|{lv}"
                out[f"{key}|n"] = float(ns)
                if ns == 0:
                    out[f"{key}|I"] = out[f"{key}|U"] = out[f"{key}|prev"] = float("nan")
                else:
                    ge, gy = esi[mask], y[mask]
                    out[f"{key}|I"] = mutual_information(ge, gy)
                    out[f"{key}|U"] = uncertainty_coefficient(ge, gy)
                    out[f"{key}|prev"] = float(np.mean(gy))
        for lv in ESI_LEVELS:
            mask = esin == lv
            ns = int(mask.sum())
            out[f"{o}|within|{lv}|n"] = float(ns)
            out[f"{o}|within|{lv}|I_R_Y_bins20"] = (
                mutual_information(quantile_bin(r[mask], N_BINS), y[mask]) if ns > 0 else float("nan"))
    return out


def point_extras(ctx, risks, risks_lr=None, ksg=True):
    """Point-only quantities: curve k=2..10, 33-class race table, KSG."""
    import numpy as np
    from .information import mutual_information, optimal_ordered_partition, uncertainty_coefficient
    out = {}
    esi = ctx["esi"]
    for o in OUTCOMES:
        y, r = ctx["y"][o], risks[o]
        for k in CURVE_K:
            q, _ = optimal_ordered_partition(r, y, k, n_atoms=N_ATOMS)   # same call as summarize
            out[f"{o}|curve|{k}"] = mutual_information(q, y)
        for lv in ctx["race_raw_levels"]:
            mask = ctx["race_raw"] == lv
            out[f"{o}|race_raw|{lv}|n"] = float(mask.sum())
            out[f"{o}|race_raw|{lv}|I"] = mutual_information(esi[mask], y[mask])
            out[f"{o}|race_raw|{lv}|U"] = uncertainty_coefficient(esi[mask], y[mask])
            out[f"{o}|race_raw|{lv}|prev"] = float(np.mean(y[mask]))
    return out


def ksg_value(ctx, risk, outcome, k):
    from .information import ross_mixed_mi
    return float(ross_mixed_mi(ctx["y"][outcome], risk, k=k))


# ------------------------------------------------------------- descriptives ----
def descriptives(data_root, cohort):
    """Flow (§1), ESI levels, baseline. Returns raw (unsuppressed) DataFrames."""
    import numpy as np
    import pandas as pd
    from .cohort import _read
    from .preprocessing import add_age
    root = Path(data_root).expanduser().resolve()
    ed, tri, pat = _read(root, "edstays"), _read(root, "triage"), _read(root, "patients")
    tri = tri.copy()
    tri["stay_id"] = pd.to_numeric(tri["stay_id"], errors="coerce")
    flow = []
    def step(name, df):
        flow.append({"step": name, "visits": int(len(df)), "patients": int(df["subject_id"].nunique())})
    step("1_all_ed_visits", ed)
    keys = tri[["subject_id", "stay_id"]].drop_duplicates()
    keys["_tri"] = True
    linked = ed.merge(keys, on=["subject_id", "stay_id"], how="left")
    linked = linked[linked["_tri"].eq(True)].merge(tri[["subject_id", "stay_id", "acuity"]],
                                                   on=["subject_id", "stay_id"], how="left")
    step("2_linked_triage_record", linked)
    pcols = [c for c in ("subject_id", "anchor_age", "anchor_year") if c in pat]
    aged = add_age(linked.merge(pat[pcols], on="subject_id", how="left", validate="many_to_one"))
    adults = aged[pd.to_numeric(aged["age"], errors="coerce").ge(18)]
    step("3_age_ge_18", adults)
    acu = pd.to_numeric(adults["acuity"], errors="coerce")
    valid = adults[acu.between(1, 5)]
    step("4_valid_esi_1_5", valid)
    bad = adults[~acu.between(1, 5)]
    step("excluded_missing_or_invalid_esi_among_adults", bad)
    step("excluded_missing_esi_among_adults", adults[acu.isna()])
    step("excluded_invalid_nonmissing_esi_among_adults", adults[acu.notna() & ~acu.between(1, 5)])
    d = outcome_frame(cohort, OUTCOMES[0])
    if len(valid) != len(d) or valid["subject_id"].nunique() != d["subject_id"].nunique():
        raise RuntimeError(f"flow end ({len(valid)}) != main cohort ({len(d)})")
    flow = pd.DataFrame(flow)
    # ESI levels
    esin = pd.to_numeric(d["acuity"], errors="coerce")
    lev = []
    for lv in ESI_LEVELS:
        g = d[esin == lv]
        row = {"esi": lv, "n": int(len(g)), "share": len(g) / len(d)}
        for o in OUTCOMES:
            e = int(g[o].astype(int).sum())
            row[f"{o}_events"], row[f"{o}_rate"] = e, (e / len(g) if len(g) else float("nan"))
        lev.append(row)
    lev = pd.DataFrame(lev)
    # Baseline
    from .analysis import AGE_CUTS, _age_from_anchor
    work = d.copy()
    work["age"] = _age_from_anchor(work)
    work["age_group"] = pd.cut(work["age"], AGE_CUTS, right=False, labels=AGE_LABELS)
    work["race_group"] = [map_race(v) for v in work["race"]]
    work["insurance_group"] = [("Missing" if pd.isna(v) else INSURANCE_MAP.get(v, v)) for v in work["insurance"]]
    rows = []
    groups = [("Overall", work)] + [(f"ESI {lv}", work[esin == lv]) for lv in ESI_LEVELS]
    for gname, g in groups:
        N = len(g)
        rows.append({"group": gname, "variable": "visits", "level": "", "n": N, "pct": float("nan")})
        for var in ["age"] + list(VITALS):
            v = pd.to_numeric(g[var], errors="coerce") if var in g else pd.Series(dtype=float)
            nn = int(v.notna().sum())
            q = v.quantile([0.25, 0.5, 0.75]) if nn else pd.Series([np.nan] * 3, index=[0.25, 0.5, 0.75])
            label = "temperature_C" if var == "temperature" else var   # Celsius since r3 (spec §A.5)
            rows.append({"group": gname, "variable": label, "level": "", "n": nn, "median": q[0.5], "q1": q[0.25],
                         "q3": q[0.75], "missing_n": N - nn, "missing_pct": (N - nn) / N if N else float("nan")})
        for var in ("age_group", "gender", "race_group", "arrival_transport", "insurance_group"):
            s = g[var].astype(object)
            s = s.where(pd.notna(s), "Missing").astype(str)
            for lvl, cnt in sorted(s.value_counts().items()):
                rows.append({"group": gname, "variable": var, "level": lvl, "n": int(cnt), "pct": cnt / N})
        for o in OUTCOMES:
            e = int(g[o].astype(int).sum())
            rows.append({"group": gname, "variable": o, "level": "event", "n": e, "pct": e / N if N else float("nan")})
    base = pd.DataFrame(rows, columns=["group", "variable", "level", "n", "pct", "median", "q1", "q3",
                                       "missing_n", "missing_pct"])
    return flow, lev, base


# ---------------------------------------------------------- small-cell rules ----
def _fmt_n(v):
    import pandas as pd
    if pd.isna(v):
        return v
    return int(v) if v >= 10 else "<10"


def suppress(df, count_cols, dependents):
    """count_cols: suppress <10 -> "<10". dependents: {col: count_col} blanked (as "<10") when that
    count is suppressed (rates/percentages/medians that could reveal a small cell)."""
    import pandas as pd
    out = df.copy()
    raw = {c: pd.to_numeric(df[c], errors="coerce") for c in count_cols}
    for col, cnt in dependents.items():
        small = raw[cnt].notna() & (raw[cnt] < 10)
        out[col] = out[col].astype(object)
        out.loc[small, col] = "<10"
    for c in count_cols:
        out[c] = out[c].map(_fmt_n).astype(object)
    return out


# ----------------------------------------------------------------- assemble ----
def assemble(point, reps, extras, ksg, desc, ctx_levels, race_raw_levels, anchor_rec=None):
    """Build every output table from point stats, ordered replicates, extras, KSG, descriptives."""
    import numpy as np
    import pandas as pd
    from .information import holm_adjust
    B = len(reps)
    def arr(key):
        return np.asarray([r[key] for r in reps], dtype=float)
    def with_ci(key):
        lo, hi = ci(arr(key)) if B else (float("nan"), float("nan"))
        return point[key], lo, hi
    def bias_se(key):
        if B < 2:
            return float("nan"), float("nan"), float("nan")
        v = arr(key)
        if not np.all(np.isfinite(v)):
            return float("nan"), float("nan"), float("nan")
        m = float(np.mean(v))
        return m, m - point[key], float(np.std(v, ddof=1))
    T = {}
    # §2.1/2.2 ratios + MM
    rows = []
    for o in OUTCOMES:
        for name in ("I_ESI_over_I_R", "capacity_over_I_R", "allocation_over_I_R"):
            key = f"{o}|ratio|{name}"
            p, lo, hi = with_ci(key)
            bm, bb, bs = bias_se(key)
            rows.append({"outcome": o, "quantity": name, "estimate": p, "ci95_low": lo, "ci95_high": hi,
                         "boot_mean": bm, "boot_bias": bb, "boot_se": bs})
        for name in ("I_ESI_Y_bits", "U", f"I_R_upper_DP20_atoms{N_ATOMS}_bits", f"I_Qstar_k5_atoms{N_ATOMS}_bits",
                     "capacity_loss_bits", "allocation_loss_bits", f"I_R_upper_DP20_atoms500_bits",
                     "I_R_plugin_equalfreq_20_bins_bits", "I_R_plugin_equalfreq_10_bins_bits"):
            key = f"{o}|m|{name}"
            if key not in point:
                continue
            p, lo, hi = with_ci(key)
            bm, bb, bs = bias_se(key)
            rows.append({"outcome": o, "quantity": name, "estimate": p, "ci95_low": lo, "ci95_high": hi,
                         "boot_mean": bm, "boot_bias": bb, "boot_se": bs})
        key = f"{o}|mm|I_ESI_Y_bits_MM"
        p, lo, hi = with_ci(key)
        bm, bb, bs = bias_se(key)
        rows.append({"outcome": o, "quantity": "I_ESI_Y_bits_MillerMadow", "estimate": p, "ci95_low": lo,
                     "ci95_high": hi, "boot_mean": bm, "boot_bias": bb, "boot_se": bs})
    T["r3-main-ratios"] = pd.DataFrame(rows)
    # §2.3 merges
    rows = []
    for o in OUTCOMES:
        for a, b in MERGES:
            k = f"{o}|merge|{a}+{b}"
            p, lo, hi = with_ci(f"{k}|delta_I")
            rp, rlo, rhi = with_ci(f"{k}|delta_over_I_ESI")
            row = {"outcome": o, "merged_levels": f"{a}+{b}", "I_merged_Y_bits": point[f"{k}|I_merged"],
                   "delta_I_bits": p, "delta_I_ci95_low": lo, "delta_I_ci95_high": hi,
                   "delta_over_I_ESI": rp, "delta_over_I_ESI_ci95_low": rlo, "delta_over_I_ESI_ci95_high": rhi,
                   "negligible_ci_upper_lt_5pct": (bool(rhi < MERGE_NEGLIGIBLE) if (a, b) == (4, 5) else "")}
            rows.append(row)
    T["r3-merges-delta"] = pd.DataFrame(rows)
    # §2.4 curve
    T["r3-curve"] = pd.DataFrame([{"outcome": o, "model": "gb", "k": k, "I_Qstar_Y_bits": extras[f"{o}|curve|{k}"]}
                                  for o in OUTCOMES for k in CURVE_K])
    # §3 fairness
    frows, trows = [], []
    for o in OUTCOMES:
        pvals, tmp = [], []
        for attr in ATTRS:
            ref = REFS[attr]
            levels = ctx_levels[attr]
            if ref not in levels:
                raise RuntimeError(f"reference {ref!r} absent for {attr}")
            ns = {lv: point[f"{o}|strat|{attr}|{lv}|n"] for lv in levels}
            largest = max(levels, key=lambda lv: (ns[lv], lv))
            uref, uref_rep = point[f"{o}|strat|{attr}|{ref}|U"], arr(f"{o}|strat|{attr}|{ref}|U") if B else None
            nonref, pd_, rd_ = [], [], []
            parity = True
            for lv in levels:
                k = f"{o}|strat|{attr}|{lv}"
                u, ulo, uhi = with_ci(f"{k}|U")
                i, ilo, ihi = with_ci(f"{k}|I")
                row = {"outcome": o, "attribute": attr, "stratum": lv, "is_reference": lv == ref,
                       "reference_is_largest": largest == ref, "n": ns[lv], "prevalence": point[f"{k}|prev"],
                       "U": u, "U_ci95_low": ulo, "U_ci95_high": uhi,
                       "I_ESI_Y_bits": i, "I_ci95_low": ilo, "I_ci95_high": ihi,
                       "U_minus_ref": float("nan"), "U_minus_ref_ci95_low": float("nan"),
                       "U_minus_ref_ci95_high": float("nan"), "within_10pct_of_ref_U": ""}
                if lv != ref:
                    diff_rep = arr(f"{k}|U") - uref_rep if B else np.array([])
                    dlo, dhi = ci(diff_rep) if B else (float("nan"), float("nan"))
                    dp = u - uref
                    within = bool(np.isfinite(dlo) and np.isfinite(dhi) and dlo >= -PARITY_MARGIN * uref
                                  and dhi <= PARITY_MARGIN * uref)
                    parity = parity and within
                    row.update({"U_minus_ref": dp, "U_minus_ref_ci95_low": dlo, "U_minus_ref_ci95_high": dhi,
                                "within_10pct_of_ref_U": within})
                    pd_.append(dp)
                    rd_.append(diff_rep)
                frows.append(row)
            w, df, p, note = wald_test(np.asarray(pd_), np.column_stack(rd_) if B else np.zeros((0, len(pd_))))
            tmp.append({"outcome": o, "attribute": attr, "reference": ref, "wald_stat": w, "df": df, "p_raw": p,
                        "information_parity": parity, "note": note})
            pvals.append(p)
        finite = [i for i, p in enumerate(pvals) if np.isfinite(p)]
        adj = [float("nan")] * len(pvals)
        if finite:
            ha = holm_adjust([pvals[i] for i in finite])
            for j, i in enumerate(finite):
                adj[i] = float(ha[j])
        for r, a in zip(tmp, adj):
            r["p_holm"] = a
            trows.append(r)
    T["r3-fairness"] = pd.DataFrame(frows)
    T["r3-fairness-tests"] = pd.DataFrame(trows)
    T["r3-fairness-race-detail"] = pd.DataFrame([
        {"outcome": o, "race_raw": lv, "race_group": map_race(lv) if lv != "Missing" else "Unknown",
         "n": extras[f"{o}|race_raw|{lv}|n"], "prevalence": extras[f"{o}|race_raw|{lv}|prev"],
         "U": extras[f"{o}|race_raw|{lv}|U"], "I_ESI_Y_bits": extras[f"{o}|race_raw|{lv}|I"]}
        for o in OUTCOMES for lv in race_raw_levels])
    # §4 year group
    rows = []
    for o in OUTCOMES:
        for lv in ctx_levels["year_group"]:
            k = f"{o}|strat|year_group|{lv}"
            pr, prlo, prhi = with_ci(f"{k}|prev")
            i, ilo, ihi = with_ci(f"{k}|I")
            u, ulo, uhi = with_ci(f"{k}|U")
            rows.append({"outcome": o, "anchor_year_group": lv, "n": point[f"{k}|n"], "prevalence": pr,
                         "prevalence_ci95_low": prlo, "prevalence_ci95_high": prhi, "I_ESI_Y_bits": i,
                         "I_ci95_low": ilo, "I_ci95_high": ihi, "U": u, "U_ci95_low": ulo, "U_ci95_high": uhi})
    T["r3-year-group"] = pd.DataFrame(rows)
    # §5 within ESI
    rows = []
    for o in OUTCOMES:
        for lv in ESI_LEVELS:
            k = f"{o}|within|{lv}"
            v, lo, hi = with_ci(f"{k}|I_R_Y_bins20")
            rows.append({"outcome": o, "esi": lv, "role": "primary" if lv == 3 else "exploratory",
                         "n": point[f"{k}|n"], "I_R_Y_given_ESI_bins20_bits": v, "ci95_low": lo, "ci95_high": hi})
    T["r3-within-esi"] = pd.DataFrame(rows)
    # §6 KSG
    rows = []
    for o in OUTCOMES:
        cmp = {name: point[f"{o}|m|{name}"] for name in (f"I_R_upper_DP20_atoms{N_ATOMS}_bits",
               "I_R_upper_DP20_atoms500_bits", "I_R_plugin_equalfreq_20_bins_bits", "I_R_plugin_equalfreq_10_bins_bits")}
        for model in MODELS_KSG:
            for k in KSG_K:
                rows.append({"outcome": o, "model": model, "k": k, "role": "primary" if k == 3 else "sensitivity",
                             "I_R_Y_ross_bits": ksg[f"{o}|{model}|{k}"],
                             **({f"gb_{n}": v for n, v in cmp.items()})})
    T["r3-ksg"] = pd.DataFrame(rows)
    # §1 descriptives
    flow, lev, base = desc
    T["r3-flow"] = suppress(flow, ["visits", "patients"], {})
    lev_dep = {"share": "n"}
    for o in OUTCOMES:
        lev_dep[f"{o}_rate"] = f"{o}_events"
    T["r3-esi-levels"] = suppress(lev, ["n"] + [f"{o}_events" for o in OUTCOMES], lev_dep)
    T["r3-baseline"] = suppress(base, ["n", "missing_n"], {"pct": "n", "median": "n", "q1": "n", "q3": "n",
                                                           "missing_pct": "missing_n"})
    # small cells in statistic tables: n and prevalence like the CLI (n<10 or n*prev<10)
    for name in ("r3-fairness", "r3-fairness-race-detail", "r3-year-group"):
        t = T[name]
        nn = pd.to_numeric(t["n"], errors="coerce")
        prev = pd.to_numeric(t["prevalence"], errors="coerce")
        small = (nn < 10) | (nn * prev < 10)
        t["prevalence"] = t["prevalence"].astype(object)
        t.loc[small, "prevalence"] = "<10"
        if "prevalence_ci95_low" in t:
            for c in ("prevalence_ci95_low", "prevalence_ci95_high"):
                t[c] = t[c].astype(object)
                t.loc[small, c] = "<10"
        t["n"] = t["n"].map(_fmt_n).astype(object)
    for name in ("r3-within-esi",):
        T[name]["n"] = T[name]["n"].map(_fmt_n).astype(object)
    return T, (anchor_rec or {})


def write_tables(T, out_dir):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for name, df in T.items():
        df.to_csv(out / f"{name}.csv", index=False)


def risks_serial(frames, model):
    from .analysis import crossfit_risk
    return {o: crossfit_risk(frames[o], o, model=model) for o in OUTCOMES}


def run_serial(data_root, out_dir, n_boot=1000, anchor=None):
    """Plain serial reference (bootstrap via information.bootstrap_values, same rng order)."""
    from .cohort import build_cohort
    from .information import bootstrap_values
    cohort = build_cohort(data_root)
    ctx, frames = build_context(cohort)
    risks = risks_serial(frames, "gb")
    risks_lr = risks_serial(frames, "lr")
    anchor_rec = check_anchor(nonmodel_points(ctx), anchor)
    point = rep_stats(ctx, risks)
    reps = bootstrap_values(lambda ix: rep_stats(ctx, risks, ix), None, ctx["subject_ids"],
                            n_boot=n_boot, seed=SEED) if n_boot else []
    extras = point_extras(ctx, risks)
    ksg = {f"{o}|{m}|{k}": ksg_value(ctx, (risks if m == "gb" else risks_lr)[o], o, k)
           for o in OUTCOMES for m in MODELS_KSG for k in KSG_K}
    desc = descriptives(data_root, cohort)
    T, anchor_rec = assemble(point, reps, extras, ksg, desc, ctx["levels"], ctx["race_raw_levels"], anchor_rec)
    write_tables(T, out_dir)
    Path(out_dir, "r3-bootstrap.json").write_text(json.dumps({"replicates": reps}, sort_keys=True))
    Path(out_dir, "r3-anchor.json").write_text(json.dumps(anchor_rec, indent=1, sort_keys=True))
    return T


def anchor_from_summary(path):
    """--anchor-summary X-summary.csv (merges read from the sibling X-merges.csv)."""
    path = Path(path)
    return anchor_from_r1(path, path.with_name(path.name.replace("-summary.csv", "-merges.csv")))


# ------------------------------------------------------------------ shards ----
SUP_PHASES = ("s_prep", "s_rep", "s_ksg", "s_desc", "s_merge", "s_anchor", "s_bias",
              "s_supanchor", "o_fit", "o_refit", "o_merge")   # r4: supplement-table anchor + out-of-sample


def run_sup_shard(ctx, shard_id, spec, inputs):
    if spec["phase"] not in SUP_PHASES:
        return sc.run_shard(ctx, shard_id, spec, inputs)
    sc.set_single_thread_env()
    sc.assert_single_thread()
    t0 = time.time()
    payload = {"s_prep": _s_prep, "s_rep": _s_rep, "s_ksg": _s_ksg, "s_desc": _s_desc,
               "s_merge": _s_merge, "s_anchor": _s_anchor, "s_bias": _s_bias, "s_supanchor": _s_supanchor,
               "o_fit": _o_fit, "o_refit": _o_refit, "o_merge": _o_merge}[spec["phase"]](ctx, spec, inputs)
    sc.write_checkpoint(sc.ckpt_path(ctx["work"], shard_id), run_id=ctx["run_id"], src_sha=ctx["source_sha"],
                        shard_id=shard_id, spec=spec, payload_obj=payload)
    if spec["phase"] not in ("s_rep", "o_refit"):
        sc._CACHE.clear()
    import gc
    gc.collect()
    return {"shard_id": shard_id, "seconds": time.time() - t0, "maxrss_gb": sc._rss_gb(), "pid": os.getpid()}


def _load_cohort(ctx, inputs):
    coh = inputs["cohort"]
    return sc._load_pickle_verified(sc._abs(ctx, coh["path"]), coh["sha256"])


def _s_prep(ctx, spec, inputs):
    import numpy as np
    cohort = _load_cohort(ctx, inputs)
    sctx, frames = build_context(cohort)
    anchor_rec = check_anchor(nonmodel_points(sctx), spec.get("anchor"))   # stops the run early
    work = Path(ctx["work"])
    blob = pickle.dumps(sctx, protocol=5)
    sc.atomic_write(work / "ctx" / "sup_ctx.pkl", blob)
    cfs = []
    for o in OUTCOMES:
        for model in MODELS_KSG:
            key = sc.frame_key(spec["cid"], frames[o], o, model, N_SPLITS)
            path = work / "ctx" / f"cf_{key}.pkl"
            if not path.exists():
                sc.atomic_write(path, pickle.dumps(sc.project_frame(frames[o], o), protocol=5), exclusive=True)
            cfs.append({"key": key, "cid": spec["cid"], "outcome": o, "model": model, "n_splits": N_SPLITS,
                        "n_rows": int(len(frames[o])), "ctx": f"ctx/{path.name}", "ctx_sha": sc.sha256_file(path)})
    n_ids = int(len(np.unique(sctx["subject_ids"])))
    return {"sup_ctx": "ctx/sup_ctx.pkl", "sup_ctx_sha": sc.sha256_bytes(blob), "cf": cfs, "n_ids": n_ids,
            "n": sctx["n"], "levels": sctx["levels"], "race_raw_levels": sctx["race_raw_levels"],
            "anchor": anchor_rec}


def _risks(ctx, inputs, model):
    keys = inputs[f"cf_{model}"]
    return {o: sc._cached(("risk", keys[o]["key"]),
                          lambda o=o: sc._read_cf(ctx, keys[o]["key"], keys[o]["spec"])) for o in OUTCOMES}


def _s_rep(ctx, spec, inputs):
    import numpy as np
    from .information import _patient_groups
    sctx = sc._cached(("supctx", inputs["sup_ctx"]),
                      lambda: sc._load_pickle_verified(sc._abs(ctx, inputs["sup_ctx"]), inputs["sup_ctx_sha"]))
    groups = sc._cached(("supgroups", inputs["sup_ctx"]), lambda: _patient_groups(sctx["subject_ids"])[1])
    if len(groups) != spec["n_ids"]:
        raise RuntimeError("patient count changed")
    idx = inputs["idx"]
    arr = sc._cached(("idx", idx["path"]), lambda: sc._load_idx(ctx, idx))
    b = spec["b"]
    s = np.ascontiguousarray(arr[b], dtype=np.int64)
    if sc.sha256_bytes(s.tobytes()) != idx["rows_sha"][b]:
        raise sc.CheckpointError(f"bootstrap draw {b} hash mismatch")
    ix = np.concatenate([groups[i] for i in s])     # bootstrap_values' construction
    return {"b": b, "stats": rep_stats(sctx, _risks(ctx, inputs, "gb"), ix)}


def _s_ksg(ctx, spec, inputs):
    sctx = sc._load_pickle_verified(sc._abs(ctx, inputs["sup_ctx"]), inputs["sup_ctx_sha"])
    risk = sc._read_cf(ctx, inputs["cf"]["key"], inputs["cf"]["spec"])
    t = time.time()
    v = ksg_value(sctx, risk, spec["outcome"], spec["k"])
    return {"value": v, "seconds": time.time() - t}


def _s_desc(ctx, spec, inputs):
    cohort = _load_cohort(ctx, inputs)
    return {"desc": descriptives(ctx["data_root"], cohort)}


def _s_merge(ctx, spec, inputs):
    sctx = sc._load_pickle_verified(sc._abs(ctx, inputs["sup_ctx"]), inputs["sup_ctx_sha"])
    risks = _risks(ctx, inputs, "gb")
    point = rep_stats(sctx, risks)
    reps = []
    for b in range(spec["n_boot"]):
        sid = f"s_rep/{b:04d}"
        p = sc.read_checkpoint(sc.ckpt_path(ctx["work"], sid), run_id=ctx["run_id"], src_sha=ctx["source_sha"],
                               shard_id=sid, spec=inputs["rep_specs"][sid])
        if p["b"] != b:
            raise sc.CheckpointError(f"replicate order broken at {sid}")
        reps.append(p["stats"])
    ksg = {}
    for sid, kspec in inputs["ksg_specs"].items():
        p = sc.read_checkpoint(sc.ckpt_path(ctx["work"], sid), run_id=ctx["run_id"], src_sha=ctx["source_sha"],
                               shard_id=sid, spec=kspec)
        ksg[f"{kspec['outcome']}|{kspec['model']}|{kspec['k']}"] = p["value"]
    dsid = "s_desc/main"
    desc = sc.read_checkpoint(sc.ckpt_path(ctx["work"], dsid), run_id=ctx["run_id"], src_sha=ctx["source_sha"],
                              shard_id=dsid, spec=inputs["desc_spec"])["desc"]
    extras = point_extras(sctx, risks)
    anchor_rec = check_anchor(nonmodel_points(sctx), spec.get("anchor"))
    T, anchor_rec = assemble(point, reps, extras, ksg, desc, sctx["levels"], sctx["race_raw_levels"], anchor_rec)
    res = Path(ctx["work"]) / "results"
    tmp = res / ".tmp_r3"
    write_tables(T, tmp)
    (tmp / "r3-bootstrap.json").write_text(json.dumps({"replicates": reps}, sort_keys=True))
    (tmp / "r3-anchor.json").write_text(json.dumps(anchor_rec, indent=1, sort_keys=True))
    hashes = {}
    for f in sorted(tmp.iterdir()):
        data = f.read_bytes()
        sc.atomic_write(res / f.name, data)
        hashes[f.name] = sc.sha256_bytes(data)
        f.unlink()
    tmp.rmdir()
    return {"files": hashes, "anchor": anchor_rec}


def _s_anchor(ctx, spec, inputs):
    """Per-item non-model check against r1 (spec §A.3). Raises -> FAILED-DRAINING."""
    res = Path(ctx["work"]) / "results"
    got, bad = {}, {}
    for t in CLI_TABLES:
        name = f"{spec['item']}-{t}.csv"
        dig, cols, nrows = nonmodel_table_digest(res / name)
        got[name] = {"sha256": dig, "columns": cols, "rows": nrows}
        exp = (spec.get("expected") or {}).get(name)
        if spec.get("expected") is not None and (exp is None or exp["sha256"] != dig):
            bad[name] = {"expected": exp, "got": got[name]}
    if bad:
        raise AnchorError(f"item {spec['item']}: non-model columns differ from r1: {bad}")
    return {"item": spec["item"], "tables": got, "checked": spec.get("expected") is not None}


def _s_bias(ctx, spec, inputs):
    """Bootstrap mean, bias (= mean - point) and SE for every CLI item (spec §C.2)."""
    import csv
    import numpy as np
    res = Path(ctx["work"]) / "results"
    rows = []
    for item in spec["items"]:
        bpath = res / f"{item}-bootstrap.json"
        if not bpath.exists():
            continue
        reps_all = json.loads(bpath.read_text())["replicates"]
        with open(res / f"{item}-summary.csv", newline="") as f:
            summ = {r["outcome"]: r for r in csv.DictReader(f)}
        model = spec["models"][item]
        for o, reps in reps_all.items():
            if not reps:
                continue
            for key in reps[0]:
                col = f"{key}_{model}"
                if col not in summ[o] or summ[o][col] == "":
                    continue
                # a key can be absent from a replicate (e.g. Q*_k with k = levels present in a small
                # resample); such replicates make the row NaN rather than being dropped silently
                v = np.asarray([r.get(key, float("nan")) for r in reps], dtype=float)
                p = float(summ[o][col])
                if not np.all(np.isfinite(v)):
                    lo = hi = m = float("nan")
                else:
                    lo, hi = np.quantile(v, [0.025, 0.975])
                    m = float(np.mean(v))
                rows.append({"item": item, "outcome": o, "quantity": col, "estimate": summ[o][col], "B": len(v),
                             "ci95_low": float(lo), "ci95_high": float(hi), "boot_mean": m, "boot_bias": m - p,
                             "boot_se": float(np.std(v, ddof=1)) if len(v) > 1 and np.isfinite(m) else float("nan")})
    import pandas as pd
    out = pd.DataFrame(rows, columns=["item", "outcome", "quantity", "estimate", "B", "ci95_low", "ci95_high",
                                      "boot_mean", "boot_bias", "boot_se"])
    data = out.to_csv(index=False).encode()
    sc.atomic_write(res / "r3-items-bootstrap-bias-se.csv", data)
    return {"file": "r3-items-bootstrap-bias-se.csv", "sha256": sc.sha256_bytes(data), "rows": len(out)}


# ------------------------------------------------------------------ r4 ----
# Supplement tables whose every column is free of the risk model (plan r4 §3.2: fairness U/I(ESI;Y),
# year strata, flow and counts); r3-main-ratios.csv contributes its non-model rows.
SUP_NONMODEL_TABLES = ("r3-baseline.csv", "r3-esi-levels.csv", "r3-fairness.csv", "r3-fairness-race-detail.csv",
                       "r3-fairness-tests.csv", "r3-flow.csv", "r3-merges-delta.csv", "r3-year-group.csv")
SUP_NONMODEL_ROWS = {"r3-main-ratios.csv": ("quantity", ("I_ESI_Y_bits", "I_ESI_Y_bits_MillerMadow", "U"))}


def sup_table_digest(path, name):
    """Digest of the risk-model-free part of one supplement table (cells as written, order kept)."""
    import csv
    with open(path, newline="") as f:
        rows = list(csv.reader(f))
    if name in SUP_NONMODEL_ROWS:
        col, keep = SUP_NONMODEL_ROWS[name]
        i = rows[0].index(col)
        rows = [rows[0]] + [r for r in rows[1:] if r[i] in keep]
        return sc.sha256_bytes(sc.canon(rows).encode()), rows[0], len(rows) - 1
    return nonmodel_table_digest(path)


def sup_anchor_digests(results):
    """{table: {"sha256", "columns", "rows"}} for every anchored supplement table of a results folder."""
    out = {}
    for name in SUP_NONMODEL_TABLES + tuple(SUP_NONMODEL_ROWS):
        dig, cols, n = sup_table_digest(Path(results) / name, name)
        out[name] = {"sha256": dig, "columns": cols, "rows": n}
    return out


def item_anchor_digests(results, items):
    out = {}
    for tag in items:
        for t in CLI_TABLES:
            dig, cols, n = nonmodel_table_digest(Path(results) / f"{tag}-{t}.csv")
            out[f"{tag}-{t}.csv"] = {"sha256": dig, "columns": cols, "rows": n}
    return out


def _s_supanchor(ctx, spec, inputs):
    """r4 §3.2: supplement tables' risk-model-free content equals the anchor run (r3). Raises -> FAILED."""
    res = Path(ctx["work"]) / "results"
    got, bad = {}, {}
    for name in SUP_NONMODEL_TABLES + tuple(SUP_NONMODEL_ROWS):
        dig, cols, n = sup_table_digest(res / name, name)
        got[name] = {"sha256": dig, "columns": cols, "rows": n}
        exp = (spec.get("expected") or {}).get(name)
        if spec.get("expected") is not None and (exp is None or exp["sha256"] != dig):
            bad[name] = {"expected": exp, "got": got[name]}
    if bad:
        raise AnchorError(f"supplement tables: risk-model-free content differs from the anchor run: {bad}")
    return {"tables": got, "checked": spec.get("expected") is not None}


def _oos_cohort(ctx, inputs):
    return sc._cached(("cohort", inputs["cohort"]["path"]), lambda: _load_cohort(ctx, inputs))


def _o_fit(ctx, spec, inputs):
    """r4 §2B point part for one outcome x model; hard anchors 3 (I(ESI;Y) == anchor run) and 4 (folds)."""
    from . import oos
    cohort = _oos_cohort(ctx, inputs)
    p = oos.oos_point(cohort, spec["outcome"], spec["model"], n_boot=spec["n_boot"], n_splits=spec["n_splits"])
    exp = (spec.get("anchor_i_esi") or {}).get(spec["outcome"])
    got = p["row"]["I_ESI_Y_bits"]
    if spec.get("anchor_i_esi") is not None and (exp is None or float(exp) != float(got)):
        raise AnchorError(f"oos {spec['outcome']}/{spec['model']}: I_ESI_Y_bits {got!r} != anchor {exp!r}")
    if p["fold_check"]["subjects_in_multiple_test_folds"] or p["fold_check"]["rows_without_test_fold"]:
        raise AnchorError(f"patient-fold check failed: {p['fold_check']}")
    p["anchor_i_esi"] = {"anchor": exp, "recomputed": repr(got), "equal": None if exp is None else True}
    return p


def _o_refit(ctx, spec, inputs):
    """One patient-grouped refit replicate (draw b of the serial default_rng(seed) stream)."""
    from . import oos
    cohort = _oos_cohort(ctx, inputs)
    o = spec["outcome"]
    d = sc._cached(("oosframe", o), lambda: oos.oos_frame(cohort, o))
    groups = sc._cached(("oosgroups", o), lambda: oos.patient_groups(d))
    if len(groups) != spec["n_ids"]:
        raise RuntimeError("patient count changed")
    ix = oos.grouped_draw(groups, spec["b"], seed=spec["seed"])
    r = oos.refit_one(d, ix, o, model=spec["model"], n_splits=spec["n_splits"])
    if r["subjects_in_multiple_test_folds"]:
        raise AnchorError(f"refit {o}/{spec['model']}/{spec['b']}: patient in two test folds")
    return {"b": spec["b"], "row": oos.refit_row(o, spec["model"], spec["b"], r)}


def _o_merge(ctx, spec, inputs):
    """Write the r4 out-of-sample files with oos.write_oos_outputs (same code as `cli oos-run`)."""
    from . import oos
    cohort = _load_cohort(ctx, inputs)

    def ck(sid):
        return sc.read_checkpoint(sc.ckpt_path(ctx["work"], sid), run_id=ctx["run_id"], src_sha=ctx["source_sha"],
                                  shard_id=sid, spec=inputs["specs"][sid])
    points, rows, folds, anchors = [], [], [], {}
    for o in spec["outcomes"]:
        for m in spec["models"]:
            p = ck(f"o_fit/{o}__{m}")
            anchors[f"{o}__{m}"] = p.pop("anchor_i_esi")
            points.append(p)
            folds.append(p["fold_check"])
            if o in spec["refit_outcomes"]:
                for b in range(spec["refit_boot"]):
                    q = ck(f"o_refit/{o}__{m}/{b:04d}")
                    if q["b"] != b:
                        raise sc.CheckpointError("refit replicate order broken")
                    rows.append(q["row"])
    res = Path(ctx["work"]) / "results"
    tmp = res / ".tmp_r4"
    oos.write_oos_outputs(tmp, cohort, points, rows)
    hashes = {}
    for f in sorted(tmp.iterdir()):
        data = f.read_bytes()
        sc.atomic_write(res / f.name, data)
        hashes[f.name] = sc.sha256_bytes(data)
        f.unlink()
    tmp.rmdir()
    multi_refit = sum(int(r["subjects_in_multiple_test_folds"]) for r in rows)
    return {"files": hashes, "anchor_i_esi": anchors, "fold_check": folds, "refit_rows": len(rows),
            "refit_subjects_in_multiple_test_folds": multi_refit}


def _coordinator_class():
    from .shard_run import Coordinator

    class SupplementCoordinator(Coordinator):
        def __init__(self, task):
            super().__init__(task)
            self.shard_fn = run_sup_shard
            self.n_boot = int(task.get("n_boot", 1000))
            anchor = task.get("anchor") or {}
            self.anchor = anchor.get("early")          # None: no r1 comparison (tests / dry runs)
            self.anchor_items = anchor.get("items")    # {"<item>-<table>.csv": {"sha256": ...}}
            self.anchor_sup = anchor.get("sup_tables")  # r4: {"r3-<table>.csv": {"sha256": ...}}
            self.oos = task.get("oos")                  # r4 §2B; None: no out-of-sample part

        def build_static(self):
            if self.task.get("items"):
                Coordinator.build_static(self)          # r1's nine items (same graph as r1)
                if self.anchor_items is not None:
                    missing = [f"{t}-{tb}.csv" for t, _ in self.task["items"] for tb in CLI_TABLES
                               if f"{t}-{tb}.csv" not in self.anchor_items]
                    if missing:
                        raise RuntimeError(f"task anchor lacks r1 digests for {missing}")
            else:
                self.data_sha = sc.data_files(self.data_root)
                exp = self.task.get("data_sha")
                if exp and exp != self.data_sha:
                    raise sc.CheckpointError("input table hashes differ from the task file")
                self.items = {}
            ckw, skw = sc.capture_item([])
            import inspect
            from .analysis import summarize
            defaults = {k: v.default for k, v in inspect.signature(summarize).parameters.items()
                        if v.default is not inspect.Parameter.empty}
            skw = {**defaults, **skw}
            if skw["model"] != "gb" or skw["n_bins"] != N_BINS or skw["n_atoms"] != N_ATOMS \
                    or skw["bootstrap_seed"] != SEED or list(skw["outcomes"]) != list(OUTCOMES):
                raise RuntimeError(f"CLI main defaults changed: {skw}")
            self.cid = sc.cohort_id(ckw)
            self.add(f"cohort/{self.cid}", {"phase": "cohort", "cid": self.cid, "cohort_kw": ckw,
                                            "data_sha": self.data_sha}, prio=0, mem=self.mem_gb["cohort"])
            self.add("s_prep/main", {"phase": "s_prep", "cid": self.cid, "anchor": self.anchor},
                     deps=[f"cohort/{self.cid}"], prio=0,
                     mem=self.mem_gb.get("s_prep", 5.0))
            self.add("s_desc/main", {"phase": "s_desc", "cid": self.cid}, deps=[f"cohort/{self.cid}"], prio=2,
                     mem=self.mem_gb.get("s_desc", 6.0))

        def build_oos(self, n_ids):
            from . import oos as oos_mod
            cfg = {**oos_mod.OOS_DEFAULTS, **self.oos}
            self.oos = cfg
            ai = None
            if self.anchor is not None:
                ai = {o: self.anchor.get(f"{o}|I_ESI_Y_bits") for o in cfg["outcomes"]}
            # n_ids: patients of the main frame (s_prep; every outcome frame has the same rows, checked there)
            deps0 = [f"cohort/{self.cid}", "s_prep/main"]   # nothing expensive before the early anchor
            ids = []
            for o in cfg["outcomes"]:
                for m in cfg["models"]:
                    sid = f"o_fit/{o}__{m}"
                    self.add(sid, {"phase": "o_fit", "outcome": o, "model": m, "n_boot": int(cfg["n_boot"]),
                                   "n_splits": int(cfg["n_splits"]), "anchor_i_esi": ai},
                             deps=deps0, prio=0.5, mem=self.mem_gb.get("o_fit", 4.0))
                    ids.append(sid)
                    if o in cfg["refit_outcomes"]:
                        for b in range(int(cfg["refit_boot"])):
                            rid = f"o_refit/{o}__{m}/{b:04d}"
                            self.add(rid, {"phase": "o_refit", "outcome": o, "model": m, "b": b, "seed": SEED,
                                           "n_splits": int(cfg["n_splits"]), "n_ids": n_ids},
                                     deps=deps0, prio=1.5, mem=self.mem_gb.get("o_refit", 3.0))
                            ids.append(rid)
            self.add("o_merge/main", {"phase": "o_merge", **{k: cfg[k] for k in
                                      ("outcomes", "models", "refit_outcomes", "refit_boot")}},
                     deps=[f"cohort/{self.cid}"] + ids, prio=4, mem=self.mem_gb.get("o_merge", 4.0))

        def accept(self, sid):
            super().accept(sid)
            if self.tasks[sid]["spec"]["phase"] == "s_prep":
                self.expand_sup(self.done[sid])

        def expand(self, payload):
            super().expand(payload)                     # r1 item graph (cf, idx, boot, merge)
            tag = payload["item"]
            exp = None
            if self.anchor_items is not None:
                exp = {f"{tag}-{t}.csv": self.anchor_items[f"{tag}-{t}.csv"] for t in CLI_TABLES}
            self.add(f"s_anchor/{tag}", {"phase": "s_anchor", "item": tag, "expected": exp},
                     deps=[f"merge/{tag}"], prio=0, mem=self.mem_gb.get("s_anchor", 0.3))
            if all(f"merge/{t}" in self.tasks for t in self.items):
                self.add("s_bias/items", {"phase": "s_bias", "items": sorted(self.items),
                                          "models": {t: it["summarize_kw"]["model"] for t, it in self.items.items()}},
                         deps=[f"merge/{t}" for t in sorted(self.items)], prio=4, mem=self.mem_gb.get("s_bias", 2.0))

        def expand_sup(self, p):
            self.prep = p
            self.artifact_sha[p["sup_ctx"]] = p["sup_ctx_sha"]
            self.cf_by = {}
            for cf in p["cf"]:
                spec = {"phase": "cf", **{k: v for k, v in cf.items() if k != "ctx_sha"}}
                self.artifact_sha.setdefault(cf["ctx"], cf["ctx_sha"])
                cid = f"cf/{cf['key']}"
                self.add(cid, spec, deps=["s_prep/main"], prio=1, mem=0.5 + self.mem_gb["cf"])
                self.cf_by[(cf["outcome"], cf["model"])] = cid
            iid = f"idx/n{p['n_ids']}_s{SEED}_B{self.n_boot}"
            self.add(iid, {"phase": "idx", "n_ids": p["n_ids"], "seed": SEED, "B": self.n_boot},
                     deps=["s_prep/main"], prio=0, mem=self.mem_gb["idx"])
            gb = [self.cf_by[(o, "gb")] for o in OUTCOMES]
            for b in range(self.n_boot):
                self.add(f"s_rep/{b:04d}", {"phase": "s_rep", "b": b, "n_ids": p["n_ids"], "n_boot": self.n_boot},
                         deps=[iid, "s_prep/main"] + gb, prio=3, mem=self.mem_gb.get("s_rep", 1.5))
            ksg_ids = []
            for o in OUTCOMES:
                for m in MODELS_KSG:
                    for k in KSG_K:
                        s = f"s_ksg/{o}__{m}__k{k}"
                        self.add(s, {"phase": "s_ksg", "outcome": o, "model": m, "k": k},
                                 deps=["s_prep/main", self.cf_by[(o, m)]], prio=2, mem=self.mem_gb.get("s_ksg", 1.5))
                        ksg_ids.append(s)
            self.add("s_merge/main", {"phase": "s_merge", "n_boot": self.n_boot, "anchor": self.anchor},
                     deps=[f"s_rep/{b:04d}" for b in range(self.n_boot)] + ksg_ids + ["s_desc/main"] + gb,
                     prio=4, mem=self.mem_gb.get("s_merge", 4.0))
            if self.oos:
                self.build_oos(p["n_ids"])
            if self.anchor_sup is not None or self.oos:
                self.add("s_supanchor/main", {"phase": "s_supanchor", "expected": self.anchor_sup},
                         deps=["s_merge/main"], prio=0, mem=self.mem_gb.get("s_anchor", 0.3))

        def light(self, sid, payload):
            ph = self.tasks[sid]["spec"]["phase"]
            if ph in ("s_rep", "s_ksg", "s_desc", "o_fit", "o_refit"):
                return {}
            if ph == "s_supanchor":
                return {"checked": payload["checked"]}
            if ph == "s_anchor":
                return {"item": payload["item"], "checked": payload["checked"]}
            return super().light(sid, payload)

        def _cfin(self, model):
            return {o: {"key": self.tasks[self.cf_by[(o, model)]]["spec"]["key"],
                        "spec": self.tasks[self.cf_by[(o, model)]]["spec"]} for o in OUTCOMES}

        def inputs_for(self, sid):
            spec = self.tasks[sid]["spec"]
            ph = spec["phase"]
            if ph in ("s_prep", "s_desc", "o_fit", "o_refit"):
                return {"cohort": self.done[f"cohort/{self.cid}"]}
            if ph == "o_merge":
                return {"cohort": self.done[f"cohort/{self.cid}"],
                        "specs": {d: self.tasks[d]["spec"] for d in self.tasks[sid]["deps"] if d.startswith("o_")}}
            if ph in ("s_anchor", "s_bias", "s_supanchor"):
                return {}
            if ph == "cf":
                return {"ctx_sha": self.artifact_sha[spec["ctx"]]}
            if ph not in SUP_PHASES:
                return super().inputs_for(sid)
            base = {"sup_ctx": self.prep["sup_ctx"], "sup_ctx_sha": self.prep["sup_ctx_sha"]}
            if ph == "s_rep":
                iid = f"idx/n{self.prep['n_ids']}_s{SEED}_B{self.n_boot}"
                return {**base, "idx": self.done[iid], "cf_gb": self._cfin("gb")}
            if ph == "s_ksg":
                c = self.cf_by[(spec["outcome"], spec["model"])]
                return {**base, "cf": {"key": self.tasks[c]["spec"]["key"], "spec": self.tasks[c]["spec"]}}
            if ph == "s_merge":
                deps = self.tasks[sid]["deps"]
                return {**base, "cf_gb": self._cfin("gb"),
                        "rep_specs": {d: self.tasks[d]["spec"] for d in deps if d.startswith("s_rep/")},
                        "ksg_specs": {d: self.tasks[d]["spec"] for d in deps if d.startswith("s_ksg/")},
                        "desc_spec": self.tasks["s_desc/main"]["spec"]}
            return super().inputs_for(sid)

        def write_receipt(self):
            Coordinator.write_receipt(self)             # items part, manifest, result hashes (as r1)
            res = self.work / "results"
            receipt = json.loads((res / "receipt.json").read_text())
            merge = sc.read_checkpoint(sc.ckpt_path(self.work, "s_merge/main"), run_id=self.run_id,
                                       src_sha=self.src_sha, shard_id="s_merge/main",
                                       spec=self.tasks["s_merge/main"]["spec"])
            anchors = {}
            for sid, t in self.tasks.items():
                if t["spec"]["phase"] == "s_anchor":
                    p = sc.read_checkpoint(sc.ckpt_path(self.work, sid), run_id=self.run_id, src_sha=self.src_sha,
                                           shard_id=sid, spec=t["spec"])
                    anchors[p["item"]] = {"checked": p["checked"], "tables": p["tables"]}
            extra = {}
            if "s_supanchor/main" in self.tasks:
                p = sc.read_checkpoint(sc.ckpt_path(self.work, "s_supanchor/main"), run_id=self.run_id,
                                       src_sha=self.src_sha, shard_id="s_supanchor/main",
                                       spec=self.tasks["s_supanchor/main"]["spec"])
                extra["anchor_sup"] = p
            if "o_merge/main" in self.tasks:
                p = sc.read_checkpoint(sc.ckpt_path(self.work, "o_merge/main"), run_id=self.run_id,
                                       src_sha=self.src_sha, shard_id="o_merge/main",
                                       spec=self.tasks["o_merge/main"]["spec"])
                extra["oos"] = {"config": self.oos, "anchor_i_esi": p["anchor_i_esi"], "fold_check": p["fold_check"],
                                "refit_rows": p["refit_rows"],
                                "refit_subjects_in_multiple_test_folds": p["refit_subjects_in_multiple_test_folds"]}
            receipt.update(extra)
            receipt.update({"kind": self.task.get("kind") or ("r3-items+supplement" if self.items else "supplement"),
                            "n_boot": self.n_boot, "replicates": receipt["shard_counts"].get("s_rep", 0),
                            "anchor": merge["anchor"], "anchor_items": anchors,
                            "durations": {p: {"n": len(d), "median_s": (sorted(d)[len(d) // 2] if d else None),
                                              "max_s": (max(d) if d else None)}
                                          for p, d in self.durations.items()}})
            sc.atomic_write(res / "receipt.json", json.dumps(receipt, indent=1, sort_keys=True).encode())

    return SupplementCoordinator


def run_sharded(task):
    return _coordinator_class()(task).run()


# ---------------------------------------------------------------- validate ----
def _q7(v, q):
    v = sorted(v)
    h = (len(v) - 1) * q
    lo = math.floor(h)
    return v[lo] + (h - lo) * (v[min(lo + 1, len(v) - 1)] - v[lo])


def validate(results, r1_results=None, tol=1e-12):
    import csv
    res = Path(results)
    errors, notes = [], []
    rc = json.loads((res / "receipt.json").read_text())
    if rc.get("state") != "COMPLETE":
        errors.append(f"state {rc.get('state')}")
    for name, h in rc["result_files"].items():
        if not (res / name).is_file() or hashlib.sha256((res / name).read_bytes()).hexdigest() != h:
            errors.append(f"hash/missing {name}")
    if rc["replicates"] != rc["n_boot"]:
        errors.append("replicate count")
    if not all(v.get("equal") for v in rc["anchor"].values()):
        errors.append(f"anchor {rc['anchor']}")
    bj = json.loads((res / "r3-bootstrap.json").read_text())["replicates"]
    if len(bj) != rc["n_boot"]:
        errors.append("bootstrap json length")
    for f in sorted(res.glob("r3-*.csv")):
        with open(f, newline="") as fh:
            for row in csv.DictReader(fh):
                for c, v in row.items():
                    if c.endswith("ci95_low"):
                        hi = row.get(c[:-3] + "high")
                        try:
                            if float(v) > float(hi):
                                errors.append(f"{f.name}: {c} > high")
                        except (TypeError, ValueError):
                            pass
                for c in ("n", "visits", "patients", "missing_n") + tuple(k for k in row if k.endswith("_events")):
                    v = row.get(c)
                    if v not in (None, "", "<10"):
                        try:
                            if float(v) < 10:
                                errors.append(f"{f.name}: unsuppressed {c}={v}")
                        except ValueError:
                            pass
    main_boot = res / "main-bootstrap.json"
    if main_boot.exists():
        # Same run: the supplement's fixed-R replicates must equal the main item's boot shards
        # (same idx draws, same cross-fit), and ratio CIs equal the post-hoc ratios of those.
        ref = json.loads(main_boot.read_text())["replicates"]
        with open(res / "r3-main-ratios.csv", newline="") as fh:
            got = {(r["outcome"], r["quantity"]): r for r in csv.DictReader(fh)}
        for o in OUTCOMES:
            reps = ref.get(o, [])
            if len(reps) != len(bj):
                errors.append(f"{o}: main item has {len(reps)} replicates, supplement {len(bj)}")
                continue
            ir = [r[f"I_R_upper_DP20_atoms{N_ATOMS}_bits"] for r in reps]
            for name, num in (("I_ESI_over_I_R", "I_ESI_Y_bits"), ("capacity_over_I_R", "capacity_loss_bits"),
                              ("allocation_over_I_R", "allocation_loss_bits")):
                vals = [r[num] / d for r, d in zip(reps, ir)]
                lo, hi = _q7(vals, 0.025), _q7(vals, 0.975)
                g = got[(o, name)]
                if abs(float(g["ci95_low"]) - lo) > tol or abs(float(g["ci95_high"]) - hi) > tol:
                    errors.append(f"{o}/{name}: CI [{g['ci95_low']},{g['ci95_high']}] != main-item post-hoc [{lo},{hi}]")
            diff = set()
            for ra, rb in zip(reps, bj):
                sup = {k[len(o) + 3:]: v for k, v in rb.items() if k.startswith(f"{o}|m|")}
                if set(ra) != set(sup):
                    diff.add("<key set>")
                for k, x in ra.items():
                    y = sup.get(k)
                    if y is None or not (x == y or (x != x and y != y)):
                        diff.add(k)
            if diff:
                errors.append(f"{o}: supplement replicates differ from main item in {sorted(diff)}")
        notes.append("supplement replicates == main item replicates; ratio CIs == post-hoc (tol %g)" % tol)
    if r1_results:
        # Across runs only the risk-model-free replicate metrics must be identical (spec §A.3).
        r1 = json.loads((Path(r1_results) / "main-bootstrap.json").read_text())["replicates"]
        for o in OUTCOMES:
            for k in ("I_ESI_Y_bits", "U"):
                a = [r[k] for r in r1[o]]
                b = [r[f"{o}|m|{k}"] for r in bj]
                if len(a) != len(b) or any(x != y for x, y in zip(a, b)):
                    errors.append(f"{o}/{k}: replicates differ from r1")
        ai = rc.get("anchor_items") or {}
        for item, v in ai.items():
            if not v.get("checked"):
                errors.append(f"item {item}: non-model anchor not checked")
        notes.append(f"non-model replicates == r1; item anchors checked: {sorted(ai)}")
        # r4: every risk-model-free table cell equals the anchor run (item and supplement tables)
        ref = Path(r1_results)
        if rc.get("oos") is not None or rc.get("anchor_sup") is not None:
            for tag in sorted(rc["items"]):
                for t in CLI_TABLES:
                    name = f"{tag}-{t}.csv"
                    if (ref / name).exists() and nonmodel_table_digest(res / name)[0] != nonmodel_table_digest(ref / name)[0]:
                        errors.append(f"{name}: risk-model-free columns differ from {ref.name}")
            got, exp = sup_anchor_digests(res), sup_anchor_digests(ref)
            for name in got:
                if got[name]["sha256"] != exp[name]["sha256"]:
                    errors.append(f"{name}: risk-model-free content differs from {ref.name}")
            notes.append(f"item + supplement risk-model-free tables == {ref.name}")
    if rc.get("anchor_sup") is not None and not rc["anchor_sup"].get("checked"):
        errors.append("supplement-table anchor not checked")
    if rc.get("oos") is not None:
        errors += validate_oos(res, rc)
        notes.append("oos: files, I(ESI;Y) == main, patient-fold checks, refit replicate counts")
    return errors, notes


def validate_oos(res, rc):
    import csv
    from .oos import OOS_FILES
    errors = []
    o = rc["oos"]
    cfg = o["config"]
    for f in OOS_FILES:
        if not (res / f).is_file() or f not in rc["result_files"]:
            errors.append(f"oos: missing {f}")
    if errors:
        return errors
    with open(res / "main-summary.csv", newline="") as fh:
        main_i = {r["outcome"]: r["I_ESI_Y_bits"] for r in csv.DictReader(fh)}
    with open(res / "r4-oos-summary.csv", newline="") as fh:
        summ = list(csv.DictReader(fh))
    want = [(oc, m) for oc in cfg["outcomes"] for m in cfg["models"]]
    if [(r["outcome"], r["model"]) for r in summ] != want:
        errors.append("oos: summary rows differ from config")
    for r in summ:
        if float(r["I_ESI_Y_bits"]) != float(main_i[r["outcome"]]):
            errors.append(f"oos {r['outcome']}/{r['model']}: I_ESI_Y_bits != main-summary")
    for k, v in o["anchor_i_esi"].items():
        if v.get("equal") is not True:
            errors.append(f"oos {k}: anchor 3 not checked/equal")
    with open(res / "r4-fold-check.csv", newline="") as fh:
        fc = list(csv.DictReader(fh))
    if len(fc) != len(want):
        errors.append("oos: fold-check rows")
    for r in fc:
        if int(r["subjects_in_multiple_test_folds"]) != 0 or int(r["rows_without_test_fold"]) != 0 \
                or int(r["n_test_folds"]) != int(cfg["n_splits"]):
            errors.append(f"oos: patient-fold check failed {r}")
    if o["refit_subjects_in_multiple_test_folds"] != 0:
        errors.append("oos: refit replicate with a patient in two test folds")
    with open(res / "r4-refit-grouped.csv", newline="") as fh:
        rr = list(csv.DictReader(fh))
    cnt = {}
    for r in rr:
        cnt[(r["outcome"], r["model"])] = cnt.get((r["outcome"], r["model"]), 0) + 1
    for oc, m in want:
        exp = int(cfg["refit_boot"]) if oc in cfg["refit_outcomes"] else 0
        if cnt.get((oc, m), 0) != exp:
            errors.append(f"oos refit {oc}/{m}: {cnt.get((oc, m), 0)} replicates != {exp}")
    boot = json.loads((res / "r4-oos-bootstrap.json").read_text())
    for r in summ:
        b = boot[f"{r['outcome']}__{r['model']}"]
        for k, v in b.items():
            if not v["low"] <= v["high"]:
                errors.append(f"oos {r['outcome']}/{r['model']}/{k}: CI low > high")
    with open(res / "r4-critical-components.csv", newline="") as fh:
        for r in csv.DictReader(fh):
            for c in ("n", "death_only", "icu_only", "both", "either", "critical_outcome_total"):
                v = r[c]
                if v not in ("<10", "0") and float(v) < 10:
                    errors.append(f"r4-critical-components: unsuppressed {c}={v}")
    return errors


# --------------------------------------------------------------------- cli ----
def main(argv=None):
    p = argparse.ArgumentParser(prog="esi_info.supplement")
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("serial")
    s.add_argument("--data-root", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--n-boot", type=int, default=1000)
    s.add_argument("--anchor-summary", default="")
    r = sub.add_parser("run")
    r.add_argument("--task", required=True)
    v = sub.add_parser("validate")
    v.add_argument("results")
    v.add_argument("--r1-results", "--anchor-results", dest="r1_results", default="",
                   help="anchor run results (r1 for r3; r3 for r4)")
    a = p.parse_args(argv)
    if a.cmd == "serial":
        anchor = anchor_from_summary(a.anchor_summary) if a.anchor_summary else None
        run_serial(a.data_root, a.out, a.n_boot, anchor)
    elif a.cmd == "run":
        state = run_sharded(json.loads(Path(a.task).read_text()))
        print(state)
        sys.exit(0 if state == "COMPLETE" else (3 if state == "PAUSED" else 1))
    else:
        errors, notes = validate(a.results, a.r1_results or None)
        print(json.dumps({"ok": not errors, "errors": errors, "notes": notes}, indent=1, ensure_ascii=False))
        sys.exit(0 if not errors else 1)


if __name__ == "__main__":
    main()
