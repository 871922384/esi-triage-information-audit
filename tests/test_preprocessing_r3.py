"""r3 vital-sign fix (protocol specification §A). Demo/synthetic data only."""
import math
import sys
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from esi_info import cohort as cohort_mod  # noqa: E402
from esi_info import preprocessing as pp  # noqa: E402
from esi_info.analysis import summarize  # noqa: E402

DEMO = ROOT / "workspace/data/demo"
MODEL_MARKERS = ("I_R", "Qstar", "capacity", "allocation", "decomposition", "plugin")


def r1_preprocess_vitals(df):
    """preprocess_vitals exactly as frozen in r1 (prefixed names only)."""
    result = df.copy()
    for column in result.columns:
        parts = column.split("_")
        t = parts[1] if len(parts) > 1 else None
        if t == "temperature":
            result[column] = (pd.to_numeric(result[column], errors="coerce") - 32) * (5 / 9)
    for column in result.columns:
        parts = column.split("_")
        t = parts[1] if len(parts) > 1 else None
        if t in pp.VITALS_VALID_RANGE:
            result[column] = result[column].map(lambda v: pp._outlier_removal_imputation(v, t))
    return result


def test_convert_str_to_float_matches_xie():
    f = pp.convert_str_to_float
    assert f("8") == 8.0 and f(" 10 ") == 10.0 and f("10/10") == 10.0 and f("8 out of 10") == 8.0
    assert f("4-6") == 5.0 and math.isnan(f("4-"))
    assert math.isnan(f("UA")) and math.isnan(f("unable")) and math.isnan(f("-3"))
    assert f("7.5") == 7.0                                     # Xie splits on "." and keeps the integer part
    assert f(3.0) == 3.0 and math.isnan(f(np.nan))


def test_raw_names_column_by_column():
    frame = pd.DataFrame({
        "temperature": [98.6, 110.0, 120.0, 36.5, np.nan, 57.0, 116.6],
        "heartrate":   [-1, 360, 400, 80, np.nan, 0, 390],
        "resprate":    [18, 310, 331, -0.5, np.nan, 300, 330],
        "o2sat":       [101, 120, 151, 98, np.nan, 0, 150],
        "sbp":         [120, 375, 376, -1, np.nan, 0, 200],
        "dbp":         [80, 375, 376, -1, np.nan, 0, 60],
        "pain":        ["8", "13", "UA", "4-6", np.nan, "10/10", "0"],
        "acuity":      [1, 7, 0, 3, np.nan, 2, 5],
        "chiefcom_chest_pain": [True, False, False, False, False, False, False]})
    c = pp.preprocess_vitals(frame)
    t = c["temperature"]
    assert t[0] == (98.6 - 32) * (5 / 9)                       # F -> C first
    assert t[1] == (110.0 - 32) * (5 / 9)                      # 43.3 C valid
    assert math.isnan(t[2])                                    # 48.9 C > outlier_high 47 -> missing
    assert math.isnan(t[3])                                    # 36.5 "F" -> 2.5 C < 14.2 -> missing (as Xie)
    assert math.isnan(t[4])
    assert t[6] == 45                                          # 116.6 F = 46.999.. C in (45, 47] -> clipped to 45
    h = c["heartrate"]
    assert math.isnan(h[0]) and h[1] == 350 and math.isnan(h[2]) and h[3] == 80
    assert c["heartrate"][5] == 0 and c["heartrate"][6] == 350
    assert c["resprate"][1] == 300 and math.isnan(c["resprate"][2]) and math.isnan(c["resprate"][3]) and c["resprate"][6] == 300
    assert c["o2sat"][0] == 100 and c["o2sat"][1] == 100 and math.isnan(c["o2sat"][2]) and c["o2sat"][6] == 100
    assert c["sbp"][1] == 375 and math.isnan(c["sbp"][2]) and math.isnan(c["sbp"][3]) and c["sbp"][5] == 0
    assert c["dbp"][1] == 375 and math.isnan(c["dbp"][2]) and math.isnan(c["dbp"][3])
    p = c["pain"]
    assert p.dtype == float and p[0] == 8 and math.isnan(p[1]) and math.isnan(p[2]) and p[3] == 5 and p[5] == 10 and p[6] == 0
    assert c["acuity"].equals(frame["acuity"])                 # acuity is not on this path
    assert c["chiefcom_chest_pain"].equals(frame["chiefcom_chest_pain"])
    # Xie's helpers applied to Xie-style names give the same numbers (one implementation of the rules)
    xie = frame.rename(columns={v: f"triage_{v}" for v in pp.RAW_VITALS})
    xie["triage_pain"] = xie["triage_pain"].apply(pp.convert_str_to_float).astype(float)
    x = r1_preprocess_vitals(xie.drop(columns=["acuity"]))
    for v in pp.RAW_VITALS:
        assert np.array_equal(x[f"triage_{v}"].to_numpy(float), c[v].to_numpy(float), equal_nan=True), v


def test_t5_value():
    # (57-32)*5/9 = 13.888... < outlier_low 14.2 -> missing, not clipped
    c = pp.preprocess_vitals(pd.DataFrame({"temperature": [57.0, 60.0]}))
    assert math.isnan(c["temperature"][0]) and c["temperature"][1] == 26


def test_non_numeric_vital_fails_closed():
    import pytest
    with pytest.raises((ValueError, TypeError)):
        pp.preprocess_vitals(pd.DataFrame({"heartrate": ["80", "fast"]}))


def _tables(cohort):
    return summarize(cohort, n_boot=0)


def test_demo_non_model_quantities_bit_identical_before_and_after_fix():
    new = cohort_mod.build_cohort(DEMO)
    with mock.patch.object(cohort_mod, "preprocess_vitals", r1_preprocess_vitals):
        old = cohort_mod.build_cohort(DEMO)
    vit = list(pp.RAW_VITALS)
    other = [c for c in new.columns if c not in vit]
    pd.testing.assert_frame_equal(new[other], old[other])     # cohort rows/outcomes/strata unchanged
    assert not new["temperature"].equals(old["temperature"])  # but the vitals did change (F -> C)
    assert new["temperature"].dropna().between(26, 45).all()
    assert pd.api.types.is_float_dtype(new["pain"]) and not pd.api.types.is_float_dtype(old["pain"])
    tn, to = _tables(new), _tables(old)
    changed_model = False
    for a, b in zip(tn, to):
        assert list(a.columns) == list(b.columns) and len(a) == len(b)
        for col in a.columns:
            if any(m in col for m in MODEL_MARKERS):
                changed_model |= not a[col].equals(b[col])
                continue
            assert a[col].equals(b[col]), col
    assert changed_model                                       # risk-model quantities are expected to move
