"""r4 (plan analysis plan r4): grouped folds + out-of-sample part in the sharded run.

Synthetic/demo data only. The reference ("r3-like") run uses the pre-r4 visit-level folds
(StratifiedKFold; equal to crossfit_risk without subject_id, test_oos_r4::test_1)."""
import csv
import json
import sys
from pathlib import Path
from unittest import mock

import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from esi_info import supplement as sp  # noqa: E402
from esi_info import oos  # noqa: E402
from esi_info.analysis import check_patient_folds, FoldLeakError, crossfit_risk  # noqa: E402
from test_sharding import make_synthetic  # noqa: E402

ITEMS = [["main", ["--bootstrap", "5"]], ["lr", ["--model", "lr", "--bootstrap", "3"]]]
B = 5
OOS = {"outcomes": ["critical_outcome", "hospitalization", "reattendance_72h"], "models": ["gb", "lr"],
       "n_boot": 7, "refit_boot": 3, "refit_outcomes": ["critical_outcome", "reattendance_72h"], "n_splits": 5}


def test_check_patient_folds():
    sid = np.array([1, 1, 2, 3, 3, 4, 5])
    ok = check_patient_folds(sid, np.array([0, 0, 1, 2, 2, 3, 4]), 5)
    assert ok == {"n_rows": 7, "n_subjects": 5, "n_test_folds": 5, "rows_without_test_fold": 0,
                  "subjects_in_multiple_test_folds": 0}
    with pytest.raises(FoldLeakError):
        check_patient_folds(sid, np.array([0, 1, 1, 2, 2, 3, 4]), 5)      # subject 1 in two folds
    with pytest.raises(FoldLeakError):
        check_patient_folds(sid, np.array([0, 0, -1, 2, 2, 3, 4]), 5)     # a row in no test fold


def test_crossfit_asserts_on_leak():
    import esi_info.analysis as an
    from test_oos_r4 import _synth_df
    df = _synth_df(20, 3, seed=4)
    crossfit_risk(df, "critical_outcome")                                # grouped: passes
    with mock.patch.object(an, "StratifiedGroupKFold", lambda **kw: _Leaky()):
        with pytest.raises(FoldLeakError):
            crossfit_risk(df, "critical_outcome")


class _Leaky:
    def split(self, X, y, groups=None):
        from sklearn.model_selection import KFold
        return KFold(5, shuffle=True, random_state=0).split(X)


def test_grouped_draw_equals_serial_stream():
    from test_oos_r4 import _synth_df
    df = _synth_df(15, 2, seed=8)
    g = oos.patient_groups(df)
    ser = [ix for _, ix in oos.grouped_draws(g, 6, seed=3)]
    for b in range(6):
        assert np.array_equal(oos.grouped_draw(g, b, seed=3), ser[b])


def _old_crossfit(orig):
    def f(df, outcome, model="gb", n_splits=5, return_folds=False):
        return orig(df.drop(columns=["subject_id"]) if "subject_id" in df else df, outcome, model=model,
                    n_splits=n_splits, return_folds=return_folds)
    return f


def r3_like_reference(root, out):
    """Pre-r4 behaviour (visit-level folds), in process: item CLI tables + supplement tables."""
    from esi_info import analysis, cli, information
    out.mkdir(parents=True, exist_ok=True)
    orig_boot, orig_cf = information.bootstrap_values, analysis.crossfit_risk
    with mock.patch.object(analysis, "crossfit_risk", _old_crossfit(orig_cf)):
        for tag, argv in ITEMS:
            rec = []

            def recorder(*a, **k):
                v = orig_boot(*a, **k)
                rec.append(v)
                return v
            with mock.patch.object(information, "bootstrap_values", recorder):
                cli.main(list(argv) + ["--data-root", str(root), "--output", str(out / f"{tag}-summary.csv"),
                                       "--fairness-output", str(out / f"{tag}-fairness.csv"),
                                       "--curve-output", str(out / f"{tag}-curve.csv"),
                                       "--merge-output", str(out / f"{tag}-merges.csv")])
            (out / f"{tag}-bootstrap.json").write_text(json.dumps({"item": tag,
                                                                   "replicates": dict(zip(sp.OUTCOMES, rec))}))
        sp.run_serial(str(root), str(out), B, None)
    return {"early": sp.anchor_from_r1(out / "main-summary.csv", out / "main-merges.csv"),
            "items": sp.item_anchor_digests(out, [t for t, _ in ITEMS]),
            "sup_tables": sp.sup_anchor_digests(out)}


@pytest.fixture(scope="module")
def synth(tmp_path_factory):
    return make_synthetic(tmp_path_factory.mktemp("synth_r4"))


@pytest.fixture(scope="module")
def ref(synth, tmp_path_factory):
    out = tmp_path_factory.mktemp("r3like")
    return out, r3_like_reference(synth, out)


def _task(synth, work, anchor, W=3, seed=11, run_id="r4-test"):
    return {"run_id": run_id, "kind": "r4-items+supplement+oos", "data_root": str(synth), "work": str(work),
            "workers": W, "n_boot": B, "items": ITEMS, "anchor": anchor, "oos": OOS, "progress_interval_s": 1,
            "dispatch_shuffle_seed": seed}


def _files(res):
    return {f.name: f.read_bytes() for f in sorted(Path(res).iterdir())
            if f.is_file() and f.name not in ("receipt.json", "shard_manifest.json")}


def test_r4_combined_run(synth, ref, tmp_path):
    refdir, anchor = ref
    w = tmp_path / "w"
    assert sp.run_sharded(_task(synth, w, anchor)) == "COMPLETE", (w / "events.jsonl").read_text()[-3000:]
    res = w / "results"
    errors, notes = sp.validate(res, refdir)
    assert not errors, errors
    from esi_info import shard_validate
    errors2, _ = shard_validate.validate(res)
    assert not errors2, errors2
    rc = json.loads((res / "receipt.json").read_text())
    assert rc["kind"] == "r4-items+supplement+oos"
    assert rc["anchor_sup"]["checked"] and all(v["checked"] for v in rc["anchor_items"].values())
    assert all(v["equal"] for v in rc["oos"]["anchor_i_esi"].values())
    assert rc["shard_counts"]["o_refit"] == 2 * 2 * OOS["refit_boot"] and rc["shard_counts"]["o_fit"] == 6
    for fc in rc["oos"]["fold_check"]:
        assert fc["subjects_in_multiple_test_folds"] == 0 and fc["n_test_folds"] == 5
    # risk-model-free content equals the r3-like reference; model columns move (grouped folds)
    a = list(csv.DictReader(open(res / "main-summary.csv")))
    b = list(csv.DictReader(open(refdir / "main-summary.csv")))
    assert [r["I_ESI_Y_bits"] for r in a] == [r["I_ESI_Y_bits"] for r in b]
    assert [r["I_R_upper_DP20_atoms200_bits_gb"] for r in a] != [r["I_R_upper_DP20_atoms200_bits_gb"] for r in b]
    # the out-of-sample files equal the serial `cli oos-run` byte for byte
    ser = tmp_path / "oos_serial"
    from esi_info import cli
    cli.main(["oos-run", "--data-root", str(synth), "--out", str(ser), "--outcomes", *OOS["outcomes"],
              "--models", *OOS["models"], "--n-boot", str(OOS["n_boot"]), "--refit-boot", str(OOS["refit_boot"]),
              "--refit-outcomes", *OOS["refit_outcomes"], "--n-jobs", "1"])
    for f in oos.OOS_FILES:
        assert (res / f).read_bytes() == (ser / f).read_bytes(), f
    # oos I(ESI;Y) equals main-summary bit for bit (hard anchor 3)
    main_i = {r["outcome"]: r["I_ESI_Y_bits"] for r in a}
    for r in csv.DictReader(open(res / "r4-oos-summary.csv")):
        assert float(r["I_ESI_Y_bits"]) == float(main_i[r["outcome"]])
    # W does not change any result byte (W=1 sequential vs W=3 shuffled)
    w1 = tmp_path / "w1"
    assert sp.run_sharded(_task(synth, w1, anchor, W=1, seed=None, run_id="r4-w1")) == "COMPLETE"
    assert _files(w1 / "results") == _files(res)


def test_r4_supplement_anchor_stops(synth, ref, tmp_path):
    _, anchor = ref
    bad = json.loads(json.dumps(anchor))
    bad["sup_tables"]["r3-year-group.csv"]["sha256"] = "0" * 64
    t = dict(_task(synth, tmp_path / "w", bad, run_id="r4-bad"), oos=dict(OOS, refit_boot=1))
    assert sp.run_sharded(t) == "FAILED"
    ev = (tmp_path / "w/events.jsonl").read_text()
    assert "AnchorError" in ev and "s_supanchor/main" in ev
