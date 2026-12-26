"""Proof tests for the sharded T3 runner (2026-11-12 远程算力方案 §5).

Equivalence: sharded outputs (W=3, shuffled dispatch, out-of-order completion,
pause/resume) must be byte-identical to the unchanged serial CLI on the public
demo data and on a deterministic scaled synthetic copy (fairness strata >= 1000
so the stratum cross-fits are exercised).
"""
import gzip
import json
import os
import pickle
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
DEMO = Path(__file__).resolve().parents[1] / "workspace/data/demo"
sys.path.insert(0, str(SCRIPTS))
from esi_info import shard_core as sc  # noqa: E402
from esi_info.shard_run import Coordinator  # noqa: E402
from esi_info import shard_validate  # noqa: E402

ENV1 = {**os.environ, "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
        "NUMEXPR_NUM_THREADS": "1", "PYTHONPATH": str(SCRIPTS)}
TABLES = ("summary", "fairness", "curve", "merges")


def make_synthetic(dst: Path, k=30):
    """Deterministic k-fold replica of the demo with new ids and jittered vitals."""
    rd = lambda f: pd.read_csv(DEMO / f)
    ed, tri = rd("ed/edstays.csv.gz"), rd("ed/triage.csv.gz")
    adm, pat, icu = rd("hosp/admissions.csv.gz"), rd("hosp/patients.csv.gz"), rd("icu/icustays.csv.gz")
    rng = np.random.default_rng(7)
    out = {n: [] for n in ("ed", "tri", "adm", "pat", "icu")}
    for r in range(k):
        so, ho, sto = r * 10 ** 8, r * 10 ** 8, r * 10 ** 8
        e = ed.copy(); e["subject_id"] += so; e["hadm_id"] = e["hadm_id"] + ho; e["stay_id"] += sto
        t = tri.copy(); t["subject_id"] += so; t["stay_id"] += sto
        for c in ("temperature", "heartrate", "resprate", "o2sat", "sbp", "dbp"):
            t[c] = t[c] + np.round(rng.normal(0, 1, len(t)), 1) * t[c].notna()
        a = adm.copy(); a["subject_id"] += so; a["hadm_id"] += ho
        p = pat.copy(); p["subject_id"] += so
        i = icu.copy(); i["subject_id"] += so; i["hadm_id"] += ho; i["stay_id"] += sto
        for n, df in zip(out, (e, t, a, p, i)):
            out[n].append(df)
    cat = {n: pd.concat(v, ignore_index=True) for n, v in out.items()}
    for folder, name, key in (("ed", "edstays", "ed"), ("ed", "triage", "tri"), ("hosp", "admissions", "adm"),
                              ("hosp", "patients", "pat"), ("icu", "icustays", "icu")):
        (dst / folder).mkdir(parents=True, exist_ok=True)
        cat[key].to_csv(dst / folder / f"{name}.csv", index=False)
    return dst


@pytest.fixture(scope="module")
def synth(tmp_path_factory):
    return make_synthetic(tmp_path_factory.mktemp("synth"))


def serial(data_root, argv, out: Path, env=ENV1):
    out.mkdir(parents=True, exist_ok=True)
    cmd = [sys.executable, "-m", "esi_info", "--data-root", str(data_root), *argv,
           "--output", str(out / "x-summary.csv"), "--fairness-output", str(out / "x-fairness.csv"),
           "--curve-output", str(out / "x-curve.csv"), "--merge-output", str(out / "x-merges.csv")]
    subprocess.run(cmd, check=True, env=env, cwd=SCRIPTS, stdout=subprocess.DEVNULL)
    return {t: (out / f"x-{t}.csv").read_bytes() for t in TABLES}


def sharded(data_root, items, work: Path, **extra):
    task = {"run_id": extra.pop("run_id", "test-run"), "data_root": str(data_root), "work": str(work),
            "items": items, "workers": 3, "progress_interval_s": 1, **extra}
    return Coordinator(task).run(), task


def outputs(work, tag):
    return {t: (Path(work) / "results" / f"{tag}-{t}.csv").read_bytes() for t in TABLES}


ITEMS_SYN = [["main", ["--bootstrap", "6"]],
             ["missing_esi", ["--include-missing-esi", "--bootstrap", "6"]],
             ["refit", ["--bootstrap", "3", "--bootstrap-refit", "--outcomes", "critical_outcome"]]]


@pytest.fixture(scope="module")
def serial_syn(synth, tmp_path_factory):
    base = tmp_path_factory.mktemp("serial")
    return {tag: serial(synth, argv, base / tag) for tag, argv in ITEMS_SYN}


# ------------------------------------------------------------- unit proofs ----
def test_worker_rule():
    assert sc.derive_workers(64) == 62
    assert sc.derive_workers(32) == 30 and sc.derive_workers(30) == 28
    with pytest.raises(ValueError):
        sc.derive_workers(29)
    with pytest.raises(ValueError):  # memory-limited below 28 is refused
        sc.derive_workers(64, mem_bytes=94 << 30, peak_worker_bytes=4 << 30)


def test_thread_limits_enforced():
    ok = subprocess.run([sys.executable, "-c", "from esi_info.shard_core import assert_single_thread as a; a()"],
                        env=ENV1, cwd=SCRIPTS)
    assert ok.returncode == 0
    bad_env = {k: v for k, v in ENV1.items() if k != "OMP_NUM_THREADS"}
    bad = subprocess.run([sys.executable, "-c", "from esi_info.shard_core import assert_single_thread as a; a()"],
                         env=bad_env, cwd=SCRIPTS, capture_output=True)
    assert bad.returncode != 0


def test_outcomes_flag_default_unchanged():
    ckw, skw = sc.capture_item([])
    assert skw["outcomes"] == ["critical_outcome", "hospitalization", "reattendance_72h"]
    assert skw["n_boot"] == 1000 and skw["bootstrap_refit"] is False and skw["model"] == "gb"
    _, r = sc.capture_item(["--bootstrap", "200", "--bootstrap-refit", "--outcomes", "critical_outcome"])
    assert r["outcomes"] == ["critical_outcome"] and r["n_boot"] == 200 and r["bootstrap_refit"] is True


def test_checkpoint_fail_closed(tmp_path):
    p = tmp_path / "a.ckpt"
    kw = dict(run_id="r1", src_sha="s1", shard_id="boot/x/0000", spec={"a": 1})
    sc.write_checkpoint(p, run_id="r1", src_sha="s1", shard_id="boot/x/0000", spec={"a": 1}, payload_obj={"v": 1.5})
    assert sc.read_checkpoint(p, **kw) == {"v": 1.5}
    for bad in (dict(kw, run_id="r2"), dict(kw, src_sha="s2"), dict(kw, shard_id="boot/x/0001"), dict(kw, spec={"a": 2})):
        with pytest.raises(sc.CheckpointError):
            sc.read_checkpoint(p, **bad)
    raw = p.read_bytes()
    (tmp_path / "t.ckpt").write_bytes(raw[: len(raw) // 2])  # truncated
    with pytest.raises(sc.CheckpointError):
        sc.read_checkpoint(tmp_path / "t.ckpt", **kw)
    rec = pickle.loads(raw); rec["payload"] = pickle.dumps({"v": 2.0})  # tampered payload
    (tmp_path / "m.ckpt").write_bytes(pickle.dumps(rec))
    with pytest.raises(sc.CheckpointError):
        sc.read_checkpoint(tmp_path / "m.ckpt", **kw)
    with pytest.raises(sc.CheckpointError):
        sc.read_checkpoint(tmp_path / "missing.ckpt", **kw)


def test_atomic_write_leaves_no_partial(tmp_path):
    p = tmp_path / "x.bin"
    sc.atomic_write(p, b"abc")
    assert p.read_bytes() == b"abc" and not [f for f in tmp_path.iterdir() if f.name.startswith(".")]
    assert sc.atomic_write(p, b"zzz", exclusive=True) is False and p.read_bytes() == b"abc"


def test_pregenerated_draws_match_bootstrap_values_order():
    from esi_info.information import bootstrap_values, _patient_groups
    ids = np.repeat(np.arange(40), 3)[::-1].copy()
    seen = []
    bootstrap_values(lambda ix: seen.append(ix) or 0, None, ids, n_boot=5, seed=20261024)
    rng = np.random.default_rng(20261024)
    _, groups = _patient_groups(ids)
    for b in range(5):
        s = rng.integers(0, 40, size=40).astype(np.int32).astype(np.int64)
        assert np.array_equal(np.concatenate([groups[i] for i in s]), seen[b])


# --------------------------------------------------------- equivalence ----
def test_demo_equivalence_main_lr(tmp_path):
    items = [["main", ["--bootstrap", "10"]], ["lr", ["--model", "lr", "--bootstrap", "4"]]]
    state, _ = sharded(DEMO, items, tmp_path / "w", dispatch_shuffle_seed=11)
    assert state == "COMPLETE"
    for tag, argv in items:
        assert outputs(tmp_path / "w", tag) == serial(DEMO, argv, tmp_path / f"s_{tag}")


def test_synthetic_equivalence_shuffled_twice(synth, serial_syn, tmp_path):
    for seed in (1, 2):
        w = tmp_path / f"w{seed}"
        state, _ = sharded(synth, ITEMS_SYN, w, dispatch_shuffle_seed=seed)
        assert state == "COMPLETE"
        for tag, _ in ITEMS_SYN:
            assert outputs(w, tag) == serial_syn[tag], (seed, tag)
    # Two independent executions: identical manifests and result files.
    r1 = json.loads((tmp_path / "w1/results/receipt.json").read_text())
    r2 = json.loads((tmp_path / "w2/results/receipt.json").read_text())
    assert r1["manifest_sha256"] == r2["manifest_sha256"] and r1["result_files"] == r2["result_files"]
    assert r1["boot_replicates"] == r1["boot_expected"]
    errors, _ = shard_validate.validate(tmp_path / "w1/results")
    assert not [e for e in errors if "unsuppressed" not in e and "missing CI" not in e]


def test_pause_resume_and_corruption(synth, serial_syn, tmp_path):
    w = tmp_path / "w"
    items = ITEMS_SYN[:1] + ITEMS_SYN[2:]
    state, task = sharded(synth, items, w, stop_after_shards=9)
    assert state == "PAUSED"
    n_ck = len([f for f in (w / "ckpt").rglob("*.ckpt")])
    # A leftover temporary file (interrupted before replace) is ignored.
    (w / "ckpt" / "boot").mkdir(parents=True, exist_ok=True)
    (w / "ckpt" / "boot" / ".junk.ckpt.tmp.1").write_bytes(b"partial")
    state, _ = sharded(synth, items, w)
    assert state == "COMPLETE"
    for tag, _ in items:
        assert outputs(w, tag) == serial_syn[tag]
    events = [json.loads(l) for l in (w / "events.jsonl").read_text().splitlines()]
    done = [e["shard"] for e in events if e["ev"] == "done"]
    assert len(done) == len(set(done)), "a shard was computed twice"
    assert n_ck <= 9
    # Corrupt / foreign / unexpected checkpoints fail closed on resume.
    victim = sorted((w / "ckpt" / "boot").glob("*.ckpt"))[0]
    good = victim.read_bytes()
    victim.write_bytes(good[:100])
    with pytest.raises(sc.CheckpointError):
        sharded(synth, items, w)
    victim.write_bytes(good)
    with pytest.raises(sc.CheckpointError):
        sharded(synth, items, w, run_id="other-run")
    (w / "ckpt" / "boot" / "stray.ckpt").write_bytes(good)
    with pytest.raises(sc.CheckpointError):
        sharded(synth, items, w)
    (w / "ckpt" / "boot" / "stray.ckpt").unlink()


def test_merge_requires_all_dependencies(synth, tmp_path):
    w = tmp_path / "w"
    items = [["refit", ["--bootstrap", "2", "--bootstrap-refit", "--outcomes", "critical_outcome"]]]
    state, task = sharded(synth, items, w)
    assert state == "COMPLETE"
    c = Coordinator(task)
    c.work.mkdir(exist_ok=True)
    c.build_static(); c.resume()
    sid = next(s for s in c.tasks if s.startswith("boot/"))
    sc.ckpt_path(w, sid).unlink()
    with pytest.raises(sc.CheckpointError):
        sc.run_shard(c.ctx, "merge/refit", c.tasks["merge/refit"]["spec"], c.inputs_for("merge/refit"))


def test_thread_count_insensitive(synth, serial_syn, tmp_path):
    env = {k: v for k, v in ENV1.items() if k not in sc.THREAD_VARS}
    env["OMP_NUM_THREADS"] = str(min(8, os.cpu_count() or 1))
    assert serial(synth, ITEMS_SYN[0][1], tmp_path / "mt", env=env) == serial_syn["main"]
