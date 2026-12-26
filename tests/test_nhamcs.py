import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from esi_info.information import entropy, mutual_information, optimal_ordered_partition, risk_atoms
from esi_info.nhamcs import (weighted_entropy, weighted_mutual_information, weighted_uncertainty_coefficient,
                             weighted_risk_atoms, weighted_ordered_partition, weighted_metrics,
                             psu_bootstrap_multipliers, recode)


def h2(p):
    return -(p * np.log2(p) + (1 - p) * np.log2(1 - p))


def test_weighted_entropy_hand_example():
    # weights 3:1 on two symbols -> H(0.75)
    assert np.isclose(weighted_entropy([0, 1], [3, 1]), h2(0.75))


def test_weighted_mi_perfect_association_hand_example():
    # X determines Y; weights 3:1 -> I = H(Y) = H(0.75), U = 1
    assert np.isclose(weighted_mutual_information([0, 1], [0, 1], [3, 1]), h2(0.75))
    assert np.isclose(weighted_uncertainty_coefficient([0, 1], [0, 1], [3, 1]), 1.0)


def test_weighted_mi_independence_hand_example():
    # 2x2 table with weighted cells 1,3 / 1,3 is independent -> 0 bits
    x, y, w = [0, 0, 1, 1], [0, 1, 0, 1], [1, 3, 1, 3]
    assert np.isclose(weighted_mutual_information(x, y, w), 0.0)


def test_weighted_mi_hand_table():
    # Weighted joint p(0,0)=.4 p(0,1)=.1 p(1,0)=.1 p(1,1)=.4 -> I = 1 - H(0.2)
    x, y, w = [0, 0, 1, 1], [0, 1, 0, 1], [4, 1, 1, 4]
    assert np.isclose(weighted_mutual_information(x, y, w), 1 - h2(0.2))


def test_integer_weights_equal_replication_and_unit_weights_equal_frozen():
    rng = np.random.default_rng(1)
    x, y = rng.integers(0, 5, 300), rng.integers(0, 2, 300)
    w = rng.integers(1, 4, 300)
    assert np.isclose(weighted_mutual_information(x, y, w), mutual_information(np.repeat(x, w), np.repeat(y, w)), atol=1e-12)
    assert np.isclose(weighted_entropy(y, w), entropy(np.repeat(y, w)), atol=1e-12)
    assert np.isclose(weighted_mutual_information(x, y), mutual_information(x, y), atol=1e-12)


def test_weighted_atoms_and_partition_match_frozen():
    rng = np.random.default_rng(2)
    risk = np.round(rng.random(500), 3)
    y = (rng.random(500) < risk).astype(int)
    assert np.array_equal(weighted_risk_atoms(risk, None, 50), risk_atoms(risk, 50))
    atoms = risk_atoms(risk, 50)
    w = rng.integers(1, 4, 500)
    q_w, cuts_w = weighted_ordered_partition(atoms, y, w, 5)
    q_r, cuts_r = optimal_ordered_partition(np.repeat(atoms, w), np.repeat(y, w), 5)
    assert np.array_equal(cuts_w, cuts_r)
    assert np.isclose(weighted_mutual_information(q_w, y, w), mutual_information(q_r, np.repeat(y, w)))


def test_weighted_metrics_decomposition_closes():
    rng = np.random.default_rng(3)
    risk = rng.random(2000)
    y = (rng.random(2000) < risk).astype(int)
    esi = np.digitize(risk, [0.2, 0.4, 0.6, 0.8]).astype(str)
    m = weighted_metrics(y, esi, risk, rng.uniform(50, 200, 2000))
    assert abs(m["decomposition_check_bits"]) < 1e-12
    assert m["I_R_upper_DP20_atoms200_bits"] >= m["I_Qstar_k5_atoms200_bits"] - 1e-12


def test_psu_bootstrap_hand_example():
    # Stratum A: PSUs 1,2 (n_h=2); stratum B: PSUs 3,4,5 (n_h=3); stratum C: single PSU 6.
    strata = np.array(["A", "A", "A", "B", "B", "B", "B", "C"])
    psu = np.array([1, 1, 2, 3, 4, 4, 5, 6])
    m = psu_bootstrap_multipliers(strata, psu, n_boot=200, seed=7)
    assert m.shape == (200, 8)
    # Rows of one PSU share a multiplier.
    assert np.all(m[:, 0] == m[:, 1]) and np.all(m[:, 4] == m[:, 5])
    # A draws 1 of 2 PSUs, rescaled by 2: chosen PSU 2, other 0; per-rep PSU sum = n_h.
    assert set(np.unique(m[:, [0, 2]])) <= {0.0, 2.0}
    assert np.allclose(m[:, 0] + m[:, 2], 2.0)
    # B draws 2 of 3, rescaled by 1.5: values in {0, 1.5, 3}; per-rep PSU sum = 3.
    assert set(np.unique(m[:, [3, 4, 6]])) <= {0.0, 1.5, 3.0}
    assert np.allclose(m[:, 3] + m[:, 4] + m[:, 6], 3.0)
    # Single-PSU stratum is a certainty unit: multiplier 1.
    assert np.all(m[:, 7] == 1.0)
    # Deterministic for the same seed.
    assert np.array_equal(m, psu_bootstrap_multipliers(strata, psu, n_boot=200, seed=7))


def test_psu_bootstrap_unbiased_total():
    strata = np.repeat([0, 1], 50)
    psu = np.arange(100) // 5
    w = np.linspace(1, 3, 100)
    m = psu_bootstrap_multipliers(strata, psu, n_boot=4000, seed=11)
    assert np.isclose((m * w).sum(1).mean(), w.sum(), rtol=0.01)


def test_recode_outcome_map():
    raw = pd.DataFrame({
        "YEAR": [2020] * 5, "AGE": [30, 40, 50, 60, 17], "SEX": [1, 2, 1, 2, 1], "ARREMS": [1, 2, -9, 1, 2],
        "TEMPF": [986, -9, 1000, 980, 990], "PULSE": [80, 998, 90, -9, 70], "RESPR": [16] * 5,
        "BPSYS": [120] * 5, "BPDIAS": [80, 998, 70, 60, 70], "POPCT": [98] * 5, "PAINSCALE": [5, -8, -9, 0, 10],
        "IMMEDR": [1, 3, 0, 7, -8], "RFV1": [10500, 15450, -9, 10301, 14400], "RFV2": [-9] * 5, "RFV3": [-9] * 5,
        "RFV4": [-9] * 5, "RFV5": [-9] * 5, "NODISP": [0, 0, 0, 1, 0], "DOA": [0] * 5, "DIEDED": [1, 0, 0, 0, 0],
        "ADMITHOS": [0, 1, 1, 0, 0], "OBSHOS": [0, 0, 0, 1, 0], "ADMIT": [-7, 1, -8, -7, -7],
        "HDSTAT": [-7, 1, 1, -7, -7], "CSTRATM": [1] * 5, "CPSUM": [1] * 5, "PATWT": [100.0] * 5})
    d = recode(raw)
    assert d["critical_outcome"].tolist() == [1, 1, 0, 0, 0]
    assert d["hospitalization"].tolist() == [0, 1, 1, 1, 0]
    assert np.isnan(d["critical_outcome_cc"][2]) and np.isnan(d["critical_outcome_cc"][3])
    assert np.isnan(d["hospitalization_cc"][3]) and d["hospitalization_cc"][1] == 1
    assert d["acuity"].tolist()[:2] == [1, 3] and d["acuity"][2:].isna().all()
    # TEMPF 986 -> 98.6 F -> 37.0 C (Xie rules after codebook codes, spec §D.1)
    assert np.isclose(d["temperature"][0], 37.0) and np.isnan(d["heartrate"][1]) and np.isnan(d["dbp"][1])
    assert np.isnan(d["temperature"][1])
    assert d["chiefcom_chest_pain"].tolist() == [1, 0, 0, 0, 0]
    assert d["chiefcom_abdominal_pain"][1] == 1 and d["chiefcom_syncope"][3] == 1 and d["chiefcom_cough"][4] == 1


def test_boot_cols_bias_and_se_hand_example():
    # replicates 1,2,3,4 around point 2: mean 2.5, bias 0.5, SE = sd(ddof=1) = sqrt(5/3)
    from esi_info.nhamcs import _boot_cols
    c = _boot_cols("X", [1.0, 2.0, 3.0, 4.0], 2.0)
    assert c["X_boot_mean"] == 2.5 and c["X_boot_bias"] == 0.5
    assert np.isclose(c["X_boot_se"], np.sqrt(5 / 3))
    assert np.isclose(c["X_ci95_low"], 1.075) and np.isclose(c["X_ci95_high"], 3.925)   # numpy type-7


def test_missing_esi_outcomes_descriptive():
    from esi_info.nhamcs import missing_esi_outcomes
    n = 60
    d = pd.DataFrame({"age": [30] * n + [10], "year": [2016] * 20 + [2018] * 40 + [2018],
                      "triage_status": ["ESI_1_5"] * 30 + ["unknown(-8)"] * 25 + ["blank(-9)"] * 5 + ["ESI_1_5"],
                      "weight": [2.0] * 30 + [1.0] * 30 + [5.0],
                      "hospitalization": ([1.0] * 12 + [0.0] * 18) + ([1.0] * 15 + [0.0] * 10) + [1.0] * 5 + [1.0],
                      "critical_outcome": [0.0] * n + [1.0]})
    t = missing_esi_outcomes(d).set_index(["group", "years"])
    r = t.loc[("ESI_1_5", "2016-2022")]
    assert r["n_records"] == 30 and r["hospitalization_events"] == 12            # child excluded
    assert np.isclose(r["hospitalization_weighted_rate"], 0.4)
    assert np.isnan(r["critical_outcome_weighted_rate"]) and r["critical_outcome_events"] == 0
    m = t.loc[("missing_any", "2016-2022")]
    assert m["n_records"] == 30 and np.isclose(m["hospitalization_weighted_rate"], 20 / 30)
    b = t.loc[("missing_blank(-9)", "2016-2022")]
    assert b["n_records"] == "<10" and np.isnan(b["hospitalization_weighted_rate"])  # 5 events: suppressed
    assert t.loc[("ESI_1_5", "2017-2022")]["n_records"] == 10


def test_recode_applies_xie_vital_rules_after_codebook_codes():
    from esi_info.preprocessing import VITALS_VALID_RANGE as V
    n = 6
    raw = pd.DataFrame({
        "YEAR": [2020] * n, "AGE": [30] * n, "SEX": [1] * n, "ARREMS": [1] * n,
        "TEMPF": [1080, 1180, 360, -9, 1166, 896],          # 42.2C ok; 47.8C>47 drop; 3.6F->-15.8C drop; blank; 47.0C->45 clip
        "PULSE": [998, 360, 400, -9, 0, 80],                # Doppler->NA; 360 clipped to 350; 400>390 drop
        "RESPR": [16, 320, 331, -9, 0, 20], "BPSYS": [120, 376, 0, -9, 375, 90],
        "BPDIAS": [998, 80, 0, -9, 60, 50], "POPCT": [98, 101, 151, -9, 0, 100],
        "PAINSCALE": [5, -8, -9, 10, 0, 3],
        "IMMEDR": [3] * n, "RFV1": [10500] * n, "RFV2": [-9] * n, "RFV3": [-9] * n, "RFV4": [-9] * n, "RFV5": [-9] * n,
        "NODISP": [0] * n, "DOA": [0] * n, "DIEDED": [0] * n, "ADMITHOS": [0] * n, "OBSHOS": [0] * n,
        "ADMIT": [-7] * n, "HDSTAT": [-7] * n, "CSTRATM": [1] * n, "CPSUM": [1] * n, "PATWT": [1.0] * n})
    d = recode(raw)
    t = d["temperature"]
    assert np.isclose(t[0], (108.0 - 32) * 5 / 9) and np.isnan(t[1]) and np.isnan(t[2]) and np.isnan(t[3])
    assert t[4] == V["temperature"]["valid_high"] and np.isclose(t[5], (89.6 - 32) * 5 / 9)
    h = d["heartrate"]
    assert np.isnan(h[0]) and h[1] == 350 and np.isnan(h[2]) and h[4] == 0
    assert d["resprate"][1] == 300 and np.isnan(d["resprate"][2])
    assert np.isnan(d["sbp"][1]) and d["sbp"][4] == 375
    assert np.isnan(d["dbp"][0]) and d["o2sat"][1] == 100 and np.isnan(d["o2sat"][2])
    assert d["pain"].tolist()[0] == 5 and np.isnan(d["pain"][1]) and np.isnan(d["pain"][2]) and d["pain"][3] == 10
    from esi_info.nhamcs import vitals_cleaning_counts
    c = vitals_cleaning_counts(raw).set_index("vital")
    assert c.loc["temperature", "set_missing_by_xie_outlier_rule"] == "<10"   # 2 records, suppressed
    assert c.loc["temperature", "records"] == 6
