"""Remote calibration preflight for the T3 sharded run (2026-11-12 远程算力方案 §5).

1. CPU witness: W busy workers, three consecutive 10 s windows (>=80 % each, >=90*W total).
2. Default cohort build (time); projected primary frame as the formal ``cf`` shard sees it.
3. Worst-structure shards in parallel child processes, each reporting time and peak RSS:
   full-cohort gb cross-fit, lr cross-fit, one refit replicate, fixed-prediction replicates.
Writes only timings/memory (no row-level data). Outputs are discarded by the formal run.
"""
from __future__ import annotations
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import argparse, json, multiprocessing as mp, pickle, resource, time
from pathlib import Path


def _rss_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 / 1024


def _busy(stop_at):
    x = 0
    while time.time() < stop_at:
        for i in range(100000):
            x += i * i
    return x


def _proc_cpu(pid):
    f = open(f"/proc/{pid}/stat").read().rsplit(")", 1)[1].split()
    return (int(f[11]) + int(f[12])) / os.sysconf("SC_CLK_TCK")


def cpu_witness(W, windows=3, sec=10.0):
    ctx = mp.get_context("spawn")
    stop_at = time.time() + 3 + windows * sec + 2
    ps = [ctx.Process(target=_busy, args=(stop_at,)) for _ in range(W)]
    for p in ps:
        p.start()
    time.sleep(3)
    out = []
    prev = {p.pid: _proc_cpu(p.pid) for p in ps}
    for _ in range(windows):
        t0 = time.time(); time.sleep(sec); dt = time.time() - t0
        cur = {p.pid: _proc_cpu(p.pid) for p in ps}
        per = [100 * (cur[k] - prev[k]) / dt for k in cur]
        prev = cur
        out.append({"min_worker_pct": round(min(per), 1), "aggregate_pct": round(sum(per), 1)})
    for p in ps:
        p.join()
    ok = all(w["min_worker_pct"] >= 80 and w["aggregate_pct"] >= 90 * W for w in out)
    return {"workers": W, "windows": out, "pass": ok}


def _child(kind, path, q):
    import numpy as np
    from .analysis import crossfit_risk, _metrics
    from .information import _patient_groups
    t = time.time()
    d = pickle.loads(Path(path).read_bytes())
    o = "critical_outcome"
    if kind in ("cf_gb", "cf_lr"):
        crossfit_risk(d, o, model=kind[3:])
    else:
        _, groups = _patient_groups(d["subject_id"].to_numpy())
        rng = np.random.default_rng(20261024)
        s = rng.integers(0, len(groups), size=len(groups))
        ix = np.concatenate([groups[i] for i in s])
        if kind == "refit":
            bd = d.iloc[ix]
            br = crossfit_risk(bd, o, model="gb")
            _metrics(bd[o].astype(int).to_numpy(), bd["acuity"].astype(str).to_numpy(), br, 20)
        else:
            y, esi = d[o].astype(int).to_numpy(), d["acuity"].astype(str).to_numpy()
            r = np.random.default_rng(0).random(len(d))
            for _ in range(5):
                _metrics(y[ix], esi[ix], r[ix], 20)
    q.put({"kind": kind, "s": time.time() - t, "peak_rss_gb": _rss_gb()})


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--data-root", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--workers", type=int, required=True)
    a = p.parse_args(argv)
    rec = {"start": time.time()}
    save = lambda: Path(a.out).write_text(json.dumps(rec, indent=1))
    rec["cpu_witness"] = cpu_witness(a.workers); save()
    from .cohort import build_cohort
    from .shard_core import project_frame
    t = time.time(); c = build_cohort(a.data_root)
    rec.update(cohort_s=time.time() - t, cohort_rows=len(c), cohort_proc_peak_rss_gb=_rss_gb()); save()
    d = c.loc[c["acuity"].notna() & c["critical_outcome"].notna()].copy()
    full = Path(a.out).with_name("pf_full.pkl"); full.write_bytes(pickle.dumps(d, protocol=5))
    proj = Path(a.out).with_name("pf_proj.pkl"); proj.write_bytes(pickle.dumps(project_frame(d, "critical_outcome"), protocol=5))
    rec["frame_bytes"] = {"full": full.stat().st_size, "projected": proj.stat().st_size}
    del c, d
    ctx = mp.get_context("spawn"); q = ctx.Queue()
    jobs = [("cf_gb", proj), ("cf_lr", proj), ("refit", proj), ("fixed5", proj)]
    ps = [ctx.Process(target=_child, args=(k, str(pth), q)) for k, pth in jobs]
    for pr in ps:
        pr.start()
    rec["shards"] = []
    for _ in ps:
        rec["shards"].append(q.get()); save()
    for pr in ps:
        pr.join()
    full.unlink(); proj.unlink()
    rec["end"] = time.time(); save()


if __name__ == "__main__":
    main()
