"""Tests for the supplement part of r3 (plan r2 §7; protocol specification §A). Demo/synthetic data only."""
import csv
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
DEMO = Path(__file__).resolve().parents[1] / "workspace/data/demo"
R1 = Path(__file__).resolve().parents[1] / "workspace/results_remote_esi-t3-20261112-r1"
sys.path.insert(0, str(SCRIPTS))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from esi_info import supplement as sp  # noqa: E402
from esi_info.information import mutual_information, holm_adjust  # noqa: E402
from test_sharding import ENV1, make_synthetic, serial as serial_cli, sharded as sharded_r1  # noqa: E402

R1_RACES = ['AMERICAN INDIAN/ALASKA NATIVE', 'ASIAN', 'ASIAN - ASIAN INDIAN', 'ASIAN - CHINESE', 'ASIAN - KOREAN',
            'ASIAN - SOUTH EAST ASIAN', 'BLACK/AFRICAN', 'BLACK/AFRICAN AMERICAN', 'BLACK/CAPE VERDEAN',
            'BLACK/CARIBBEAN ISLAND', 'HISPANIC OR LATINO', 'HISPANIC/LATINO - CENTRAL AMERICAN',
            'HISPANIC/LATINO - COLUMBIAN', 'HISPANIC/LATINO - CUBAN', 'HISPANIC/LATINO - DOMINICAN',
            'HISPANIC/LATINO - GUATEMALAN', 'HISPANIC/LATINO - HONDURAN', 'HISPANIC/LATINO - MEXICAN',
            'HISPANIC/LATINO - PUERTO RICAN', 'HISPANIC/LATINO - SALVADORAN', 'MULTIPLE RACE/ETHNICITY',
            'NATIVE HAWAIIAN OR OTHER PACIFIC ISLANDER', 'OTHER', 'PATIENT DECLINED TO ANSWER', 'PORTUGUESE',
            'SOUTH AMERICAN', 'UNABLE TO OBTAIN', 'UNKNOWN', 'WHITE', 'WHITE - BRAZILIAN',
            'WHITE - EASTERN EUROPEAN', 'WHITE - OTHER EUROPEAN', 'WHITE - RUSSIAN']


# ------------------------------------------------------------ hand checks ----
def test_miller_madow_hand_example():
    x, y = ["a", "a", "b", "b"], [0, 1, 0, 1]          # independent: plug-in I = 0
    assert mutual_information(x, y) == 0.0
    assert sp.miller_madow_mi(x, y) == pytest.approx(-1 / (8 * math.log(2)), abs=1e-15)
    x2, y2 = ["a", "a", "b", "b"], [0, 0, 1, 1]        # perfect: I = 1 bit, |X|=|Y|=2, N=4
    assert sp.miller_madow_mi(x2, y2) == pytest.approx(1 - 1 / (8 * math.log(2)), abs=1e-15)
    x3, y3 = list("aabbcc"), [0, 1, 0, 0, 1, 1]        # |X|=3,|Y|=2 -> correction 2/(12 ln2)
    assert sp.miller_madow_mi(x3, y3) == pytest.approx(mutual_information(x3, y3) - 2 / (12 * math.log(2)))


def test_wald_hand_examples():
    w, df, p = sp.wald_from_cov([1.0, 2.0], [[1.0, 0.0], [0.0, 4.0]])
    assert (w, df) == (2.0, 2) and p == pytest.approx(math.exp(-1.0), rel=1e-12)
    reps = np.array([[0, 0], [2, 0], [0, 4], [2, 4]], dtype=float)   # var 4/3, 16/3, cov 0
    w, df, p, note = sp.wald_test(np.array([2.0, 4.0]), reps)
    assert w == pytest.approx(6.0) and df == 2 and p == pytest.approx(math.exp(-3.0)) and note == ""
    w, df, p = sp.wald_from_cov([3.0], [[4.0]])                        # 1 df: z^2 = 2.25
    assert w == 2.25 and p == pytest.approx(0.1336144025377165, rel=1e-9)
    assert math.isnan(sp.wald_test(np.array([1.0]), np.array([[np.nan], [1.0]]))[2])


def test_holm_hand_example():
    assert np.allclose(holm_adjust([0.01, 0.04, 0.03, 0.005]), [0.03, 0.06, 0.06, 0.02])
    assert np.allclose(holm_adjust([0.5, 0.2, 0.9, 0.01]), [1.0, 0.6, 1.0, 0.04])


def test_race_map_covers_all_r1_values():
    assert len(R1_RACES) == len(set(R1_RACES)) == 33
    f = R1 / "main-fairness.csv"
    if f.exists():
        with open(f, newline="") as fh:
            seen = sorted({r["stratum"] for r in csv.DictReader(fh) if r["stratifier"] == "race"})
        assert seen == sorted(R1_RACES)
    assert set(sp.RACE_MAP) == set(R1_RACES)                       # no omission, nothing extra
    assert set(sp.RACE_MAP.values()) == set(sp.RACE_GROUPS)        # each raw value -> exactly one group
    for v in R1_RACES:
        g = sp.RACE_MAP[v]
        if v.startswith("WHITE"):
            assert g == "White"
        elif v.startswith("BLACK"):
            assert g == "Black"
        elif v.startswith("HISPANIC"):
            assert g == "Hispanic/Latino"
        elif v.startswith("ASIAN"):
            assert g == "Asian"
        elif v in ("UNKNOWN", "UNABLE TO OBTAIN", "PATIENT DECLINED TO ANSWER"):
            assert g == "Unknown"
        else:
            assert g == "Other"
    with pytest.raises(KeyError):
        sp.map_race("MARTIAN")
    assert sp.map_race(float("nan")) == "Unknown"
    assert sp.INSURANCE_MAP == {"No charge": "Other"}
    assert sp.REFS == {"race_group": "White", "gender": "F", "age_group": "18-44", "insurance_group": "Medicare"}


def test_rep_stats_small_example():
    rng = np.random.default_rng(3)
    n = 400
    esi_num = rng.integers(1, 6, n).astype(float)
    y = (rng.random(n) < esi_num / 10).astype(int)
    r = np.clip(esi_num / 10 + rng.normal(0, 0.05, n), 0.001, 0.999)
    ctx = {"y": {o: y for o in sp.OUTCOMES}, "esi": np.asarray([str(v) for v in esi_num], dtype=object),
           "esi_num": esi_num, "subject_ids": np.arange(n),
           "strata": {"race_group": np.asarray(rng.choice(["White", "Black"], n), dtype=object),
                      "gender": np.asarray(rng.choice(["F", "M"], n), dtype=object),
                      "age_group": np.asarray(rng.choice(sp.AGE_LABELS, n), dtype=object),
                      "insurance_group": np.asarray(rng.choice(["Medicare", "Other"], n), dtype=object),
                      "year_group": np.asarray(rng.choice(["2011 - 2013", "2014 - 2016"], n), dtype=object)}}
    ctx["levels"] = {a: sorted(set(v.tolist())) for a, v in ctx["strata"].items()}
    out = sp.rep_stats(ctx, {o: r for o in sp.OUTCOMES})
    o = "critical_outcome"
    iesi = mutual_information(ctx["esi"], y)
    assert out[f"{o}|m|I_ESI_Y_bits"] == iesi
    merged = np.where((esi_num == 4) | (esi_num == 5), "4+5", ctx["esi"])
    assert out[f"{o}|merge|4+5|delta_I"] == iesi - mutual_information(merged, y)
    assert out[f"{o}|ratio|I_ESI_over_I_R"] == iesi / out[f"{o}|m|I_R_upper_DP20_atoms200_bits"]
    m = ctx["strata"]["gender"] == "M"
    assert out[f"{o}|strat|gender|M|I"] == mutual_information(ctx["esi"][m], y[m])
    from esi_info.information import quantile_bin
    e3 = esi_num == 3
    assert out[f"{o}|within|3|I_R_Y_bins20"] == mutual_information(quantile_bin(r[e3], 20), y[e3])
    assert out[f"{o}|mm|I_ESI_Y_bits_MM"] == iesi - 4 * 1 / (2 * n * math.log(2))


def test_suppression():
    df = pd.DataFrame({"n": [5, 50, 9], "rate": [0.2, 0.3, 0.4]})
    out = sp.suppress(df, ["n"], {"rate": "n"})
    assert out["n"].tolist() == ["<10", 50, "<10"] and out["rate"].tolist() == ["<10", 0.3, "<10"]


# ---------------------------------------------------------------- demo/synth ----
@pytest.fixture(scope="module")
def synth(tmp_path_factory):
    return make_synthetic(tmp_path_factory.mktemp("synth_sup"))


def _csvs(d):
    return {f.name: f.read_bytes() for f in sorted(Path(d).glob("r3-*.csv"))} | \
           {"r3-bootstrap.json": (Path(d) / "r3-bootstrap.json").read_bytes()}


def _cli_points(data_root, tmp):
    s = serial_cli(data_root, ["--bootstrap", "0"], tmp)
    summary = list(csv.DictReader(s["summary"].decode().splitlines()))
    return summary, list(csv.DictReader(s["curve"].decode().splitlines())), \
        list(csv.DictReader(s["merges"].decode().splitlines()))


@pytest.mark.parametrize("which", ["demo", "synth"])
def test_points_match_serial_cli_and_sharded_matches_serial(which, synth, tmp_path):
    root = DEMO if which == "demo" else synth
    summary, curve, merges = _cli_points(root, tmp_path / "cli")
    anchor = sp.anchor_from_summary(tmp_path / "cli" / "x-summary.csv")   # non-model, same code version
    B = 8 if which == "demo" else 12
    ser = tmp_path / "serial"
    subprocess.run([sys.executable, "-m", "esi_info.supplement", "serial", "--data-root", str(root), "--out", str(ser),
                    "--n-boot", str(B), "--anchor-summary", str(tmp_path / "cli" / "x-summary.csv")],
                   check=True, env=ENV1, cwd=SCRIPTS)
    # (a) point estimates equal the unchanged serial CLI, bit for bit
    rat = {(r["outcome"], r["quantity"]): r["estimate"] for r in csv.DictReader(open(ser / "r3-main-ratios.csv"))}
    for r in summary:
        for q in ("I_ESI_Y_bits", "I_R_upper_DP20_atoms200_bits", "capacity_loss_bits", "allocation_loss_bits"):
            assert rat[(r["outcome"], q)] == r[f"{q}_gb"], (q, r["outcome"])
    cur = {(r["outcome"], r["k"]): r["I_Qstar_Y_bits"] for r in csv.DictReader(open(ser / "r3-curve.csv"))}
    for r in curve:
        assert cur[(r["outcome"], r["k"])] == r["I_Qstar_Y_bits"]
    assert {k for _, k in cur} == {str(k) for k in range(2, 11)}
    mer = {(r["outcome"], r["merged_levels"]): r["I_merged_Y_bits"] for r in csv.DictReader(open(ser / "r3-merges-delta.csv"))}
    for r in merges:
        a, b = (int(float(x)) for x in r["merged_levels"].split("+"))
        if b == a + 1:
            assert mer[(r["outcome"], f"{a}+{b}")] == r["I_ESI_Y_bits"]
    an = json.loads((ser / "r3-anchor.json").read_text())
    assert all(v["equal"] for v in an.values())
    # (b) sharded (W=3, shuffled dispatch) == serial, byte for byte; twice with different orders
    for seed in (5, 6):
        w = tmp_path / f"w{seed}"
        task = {"run_id": f"sup-{seed}", "data_root": str(root), "work": str(w), "workers": 3, "n_boot": B,
                "anchor": {"early": anchor}, "progress_interval_s": 1,
                "dispatch_shuffle_seed": seed}
        assert sp.run_sharded(task) == "COMPLETE"
        assert _csvs(w / "results") == _csvs(ser), seed
        errors, _ = sp.validate(w / "results")
        assert not errors, errors


R3_ITEMS = [["main", ["--bootstrap", "6"]], ["lr", ["--model", "lr", "--bootstrap", "4"]],
            ["refit", ["--bootstrap", "3", "--bootstrap-refit", "--outcomes", "critical_outcome"]]]


def r1_like_reference(root, out):
    """r1 behaviour (vitals not cleaned) for each item, in-process: CLI tables + bootstrap replicates."""
    from unittest import mock
    from esi_info import cli, cohort as cohort_mod, information
    from test_preprocessing_r3 import r1_preprocess_vitals
    out.mkdir(parents=True, exist_ok=True)
    orig = information.bootstrap_values
    for tag, argv in R3_ITEMS:
        rec = []
        def recorder(*a, **k):
            v = orig(*a, **k)
            rec.append(v)
            return v
        with mock.patch.object(cohort_mod, "preprocess_vitals", r1_preprocess_vitals), \
                mock.patch.object(information, "bootstrap_values", recorder):
            cli.main(list(argv) + ["--data-root", str(root), "--output", str(out / f"{tag}-summary.csv"),
                                   "--fairness-output", str(out / f"{tag}-fairness.csv"),
                                   "--curve-output", str(out / f"{tag}-curve.csv"),
                                   "--merge-output", str(out / f"{tag}-merges.csv")])
        outs = argv[argv.index("--outcomes") + 1:] if "--outcomes" in argv else list(sp.OUTCOMES)
        (out / f"{tag}-bootstrap.json").write_text(json.dumps({"item": tag, "replicates": dict(zip(outs, rec))}))
    items = {}
    for tag, _ in R3_ITEMS:
        for t in sp.CLI_TABLES:
            dig, _, _ = sp.nonmodel_table_digest(out / f"{tag}-{t}.csv")
            items[f"{tag}-{t}.csv"] = {"sha256": dig}
    return {"early": sp.anchor_from_r1(out / "main-summary.csv", out / "main-merges.csv"), "items": items}


def test_r3_combined_run_anchor_vs_uncleaned_r1(synth, tmp_path):
    """r3 = items + supplement in one run, vitals cleaned; every non-model output equals an r1-style
    (uncleaned) reference bit for bit; model outputs move; a perturbed anchor stops the run."""
    B = 6
    ref = tmp_path / "r1like"
    anchor = r1_like_reference(synth, ref)
    task = {"run_id": "r3-test", "data_root": str(synth), "work": str(tmp_path / "w"), "workers": 3, "n_boot": B,
            "items": R3_ITEMS, "anchor": anchor, "progress_interval_s": 1, "dispatch_shuffle_seed": 11}
    assert sp.run_sharded(task) == "COMPLETE", (tmp_path / "w/events.jsonl").read_text()[-3000:]
    res = tmp_path / "w/results"
    errors, notes = sp.validate(res, ref)
    assert not errors, errors
    rc = json.loads((res / "receipt.json").read_text())
    assert sorted(rc["anchor_items"]) == ["lr", "main", "refit"] and all(v["checked"] for v in rc["anchor_items"].values())
    assert rc["shard_counts"]["s_anchor"] == 3 and rc["shard_counts"]["s_bias"] == 1
    # model-dependent columns did change (the fix is real), non-model ones did not
    a = list(csv.DictReader(open(res / "main-summary.csv")))
    b = list(csv.DictReader(open(ref / "main-summary.csv")))
    assert [r["I_ESI_Y_bits"] for r in a] == [r["I_ESI_Y_bits"] for r in b]
    assert [r["I_R_upper_DP20_atoms200_bits_gb"] for r in a] != [r["I_R_upper_DP20_atoms200_bits_gb"] for r in b]
    assert [r["I_R_upper_DP20_atoms200_bits_lr"] for r in csv.DictReader(open(res / "lr-summary.csv"))] != \
        [r["I_R_upper_DP20_atoms200_bits_lr"] for r in csv.DictReader(open(ref / "lr-summary.csv"))]
    bias = list(csv.DictReader(open(res / "r3-items-bootstrap-bias-se.csv")))
    assert {r["item"] for r in bias} == {"main", "lr", "refit"}
    for r in bias:
        assert float(r["boot_bias"]) == pytest.approx(float(r["boot_mean"]) - float(r["estimate"]), abs=1e-15)
    # baseline temperature is reported in Celsius
    base = list(csv.DictReader(open(res / "r3-baseline.csv")))
    t = [r for r in base if r["group"] == "Overall" and r["variable"] == "temperature_C"]
    assert t and 30 < float(t[0]["median"]) < 40
    # sharded r3 == r1-style serial CLI with the new code for every item table (bytes)
    for tag, argv in R3_ITEMS:
        s = serial_cli(synth, argv, tmp_path / f"ser_{tag}")
        for tb in sp.CLI_TABLES:
            assert (res / f"{tag}-{tb}.csv").read_bytes() == s[tb], (tag, tb)
    # (1) early stop: one non-model main value perturbed -> FAILED in s_prep, nothing downstream ran
    bad = json.loads(json.dumps(anchor))
    k = "critical_outcome|I_ESI_Y_bits"
    bad["early"][k] = repr(float(bad["early"][k]) + 1e-15) if float(bad["early"][k]) else "1e-300"
    t2 = dict(task, run_id="r3-bad1", work=str(tmp_path / "w2"), anchor=bad, dispatch_shuffle_seed=None)
    assert sp.run_sharded(t2) == "FAILED"
    ev = (tmp_path / "w2/events.jsonl").read_text()
    assert "AnchorError" in ev and '"shard": "s_prep/main"' in ev
    assert not list((tmp_path / "w2/ckpt").rglob("s_rep*")) if (tmp_path / "w2/ckpt").exists() else True
    # (2) item stop: one item table digest perturbed -> FAILED in s_anchor/<item>
    bad2 = json.loads(json.dumps(anchor))
    bad2["items"]["lr-fairness.csv"]["sha256"] = "0" * 64
    t3 = dict(task, run_id="r3-bad2", work=str(tmp_path / "w3"), anchor=bad2)
    assert sp.run_sharded(t3) == "FAILED"
    ev = (tmp_path / "w3/events.jsonl").read_text()
    assert "AnchorError" in ev and "s_anchor/lr" in ev


def test_flow_counts_demo(tmp_path):
    from esi_info.cohort import build_cohort
    cohort = build_cohort(DEMO)
    flow, lev, base = sp.descriptives(DEMO, cohort)
    f = dict(zip(flow["step"], flow["visits"]))
    ed = pd.read_csv(DEMO / "ed/edstays.csv.gz")
    assert f["1_all_ed_visits"] == len(ed)
    assert f["4_valid_esi_1_5"] == len(cohort) == lev["n"].sum()
    assert f["3_age_ge_18"] == f["4_valid_esi_1_5"] + f["excluded_missing_or_invalid_esi_among_adults"]
    assert f["excluded_missing_or_invalid_esi_among_adults"] == (
        f["excluded_missing_esi_among_adults"] + f["excluded_invalid_nonmissing_esi_among_adults"])
    assert f["1_all_ed_visits"] >= f["2_linked_triage_record"] >= f["3_age_ge_18"]


def test_scheduler_memory_reservation():
    from types import SimpleNamespace
    from esi_info.shard_run import Coordinator
    mem = {"big": 8.0, "s1": 2.0, "s2": 2.0, "s3": 2.0}
    c = SimpleNamespace(W=4, mem_budget_gb=10.0, tasks={k: {"mem": v} for k, v in mem.items()})
    adm = lambda cands, used, n: list(Coordinator.admit(c, cands, used, n))
    order = ["big", "s1", "s2", "s3"]
    # 6 GB already running: r1 rule would backfill s1+s2 (6+2+2=10) and starve "big"; now "big" keeps 8 GB reserved
    assert adm(order, 6.0, 1) == []
    assert adm(order, 0.0, 0) == ["big", "s1"]          # big first, then what fits beside it
    assert adm(["s1", "big", "s2"], 2.0, 1) == ["s1"]   # s1 fits (4); big (8) reserved -> s2 blocked
    assert adm(["s1", "s2", "s3"], 0.0, 0) == ["s1", "s2", "s3"]
    c.W = 2
    assert adm(["s1", "s2", "s3"], 0.0, 0) == ["s1", "s2"]
    c.mem_budget_gb = 5.0
    assert adm(["big", "s1"], 0.0, 0) == ["big"]        # oversize shard still runs alone
