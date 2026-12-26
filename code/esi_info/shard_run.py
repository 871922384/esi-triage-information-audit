"""Coordinator for the sharded T3 run: DAG, LPT dispatch, memory admission,
resume, RUNNING -> DRAINING -> PAUSED, progress artifact, receipt.

Usage: python -m esi_info.shard_run --task TASK.json
The task file is frozen before the run (run_id, data_root, work, items, workers...).
"""
from __future__ import annotations

import os

from .shard_core import set_single_thread_env

set_single_thread_env()

import argparse  # noqa: E402
import json  # noqa: E402
import multiprocessing as mp  # noqa: E402
import random  # noqa: E402
import signal  # noqa: E402
import statistics  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402
from pathlib import Path  # noqa: E402

from . import shard_core as sc  # noqa: E402

PHASE_ORDER = ("cohort", "discover", "idx", "cf", "boot", "merge")
# Memory admission (GB) per phase at the full primary cohort size; scaled by rows.
MEM_GB = {"cohort": 8.0, "discover": 6.0, "idx": 2.0, "cf": 7.0, "boot_refit": 9.0, "boot": 0.6, "merge": 6.0}


def _meminfo():
    out = {}
    try:
        for line in open("/proc/meminfo"):
            k, v = line.split(":", 1)
            out[k] = int(v.split()[0]) * 1024
    except OSError:
        pass
    return out


def _cpu_times():
    try:
        f = open("/proc/stat").readline().split()[1:]
        v = list(map(int, f))
        return sum(v), v[3] + (v[4] if len(v) > 4 else 0)
    except OSError:
        return None


class Coordinator:
    def __init__(self, task: dict):
        self.task = task
        self.run_id = task["run_id"]
        self.work = Path(task["work"]).resolve()
        self.data_root = str(Path(task["data_root"]).resolve())
        self.W = int(task["workers"])
        self.mem_budget_gb = float(task.get("mem_budget_gb", 1e9))
        self.mem_gb = {**MEM_GB, **task.get("mem_gb", {})}
        self.full_rows = int(task.get("full_rows", 418025))
        self.src_sha = sc.source_sha()
        self.ctx = {"run_id": self.run_id, "work": str(self.work), "data_root": self.data_root,
                    "source_sha": self.src_sha}
        self.tasks: dict[str, dict] = {}   # id -> {spec, deps, prio, mem}
        self.artifact_sha: dict[str, str] = {}
        self.shard_fn = sc.run_shard
        self._order = None
        self._order_src = set()
        self.done: dict[str, dict] = {}    # id -> payload (light)
        self.durations: dict[str, list] = {p: [] for p in PHASE_ORDER}
        self.running: dict = {}            # future -> (id, t0)
        self.failed: list = []
        self.state = "RUNNING"
        self.events = self.work / "events.jsonl"
        self.progress_path = self.work / "progress.json"
        self.rng = random.Random(task["dispatch_shuffle_seed"]) if task.get("dispatch_shuffle_seed") is not None else None
        self.cpu_prev = _cpu_times()
        self.cpu_hist = []
        self.t_start = time.time()

    # ------------------------------------------------------------ graph ----
    def add(self, sid, spec, deps=(), prio=5, mem=1.0):
        if sid in self.tasks:
            if sc.spec_sha(self.tasks[sid]["spec"]) != sc.spec_sha(spec):
                raise sc.CheckpointError(f"conflicting definitions for {sid}")
            return
        self.tasks[sid] = {"spec": spec, "deps": tuple(deps), "prio": prio, "mem": mem}

    def build_static(self):
        self.data_sha = sc.data_files(self.data_root)
        expected = self.task.get("data_sha")
        if expected and expected != self.data_sha:
            raise sc.CheckpointError("input table hashes differ from the task file")
        self.items = {}
        for tag, argv in self.task["items"]:
            ckw, skw = sc.capture_item(argv)
            cid = sc.cohort_id(ckw)
            self.items[tag] = {"argv": list(argv), "cohort_kw": ckw, "summarize_kw": skw, "cid": cid}
            self.add(f"cohort/{cid}", {"phase": "cohort", "cid": cid, "cohort_kw": ckw, "data_sha": self.data_sha},
                     prio=0, mem=self.mem_gb["cohort"])
            self.add(f"discover/{tag}", {"phase": "discover", "item": tag, "argv": list(argv), "cid": cid,
                                         "cohort_kw": ckw}, deps=[f"cohort/{cid}"], prio=0, mem=self.mem_gb["discover"])

    def expand(self, payload):
        tag = payload["item"]
        it = self.items[tag]
        cf_ids = []
        for cf in payload["cf"]:
            sid = f"cf/{cf['key']}"
            # Artifact byte hashes are run-local (pickle bytes need not repeat across runs);
            # they are verified through inputs, while the spec stays content-defined.
            spec = {"phase": "cf", **{k: v for k, v in cf.items() if k != "ctx_sha"}}
            self.artifact_sha.setdefault(cf["ctx"], cf["ctx_sha"])
            frac = cf["n_rows"] / self.full_rows
            self.add(sid, spec, deps=[f"discover/{tag}"], prio=2 - frac, mem=0.5 + self.mem_gb["cf"] * frac)
            cf_ids.append(sid)
        boot_ids = []
        for bt in payload["boot"]:
            self.artifact_sha.setdefault(bt["bctx"], bt["bctx_sha"])
            # One idx shard per (n_ids, seed) with the largest B any item needs on it is not
            # known until all discoveries finish; use per-(n, seed, B) shards (same rng prefix).
            iid = f"idx/n{bt['n_ids']}_s{bt['seed']}_B{bt['n_boot']}"
            self.add(iid, {"phase": "idx", "n_ids": bt["n_ids"], "seed": bt["seed"], "B": bt["n_boot"]},
                     deps=[f"discover/{tag}"], prio=0, mem=self.mem_gb["idx"])
            frac = self.tasks[f"cf/{bt['cf_key']}"]["spec"]["n_rows"] / self.full_rows
            for b in range(bt["n_boot"]):
                sid = f"boot/{bt['bid']}/{b:04d}"
                spec = {"phase": "boot", "b": b, **{k: v for k, v in bt.items() if k != "bctx_sha"}}
                if bt["refit"]:
                    self.add(sid, spec, deps=[iid, f"discover/{tag}"], prio=1 - frac,
                             mem=0.5 + self.mem_gb["boot_refit"] * frac)
                else:
                    self.add(sid, spec, deps=[iid, f"cf/{bt['cf_key']}"], prio=3, mem=self.mem_gb["boot"])
                boot_ids.append(sid)
        self.add(f"merge/{tag}", {"phase": "merge", "item": tag, "argv": it["argv"], "cid": it["cid"],
                                  "cohort_kw": it["cohort_kw"], "n_boot_tasks": len(payload["boot"]),
                                  "n_cf_calls": payload["n_cf_calls"]},
                 deps=[f"cohort/{it['cid']}"] + cf_ids + boot_ids, prio=4, mem=self.mem_gb["merge"])

    def inputs_for(self, sid):
        t = self.tasks[sid]
        spec = t["spec"]
        ph = spec["phase"]
        if ph in ("discover",):
            return {"cohort": self.done[f"cohort/{spec['cid']}"]}
        if ph == "boot":
            iid = f"idx/n{spec['n_ids']}_s{spec['seed']}_B{spec['n_boot']}"
            cf = self.tasks[f"cf/{spec['cf_key']}"]["spec"]
            return {"idx": self.done[iid], "cf": {"ctx": cf["ctx"], "ctx_sha": self.artifact_sha[cf["ctx"]]},
                    "cf_spec": cf, "bctx_sha": self.artifact_sha[spec["bctx"]]}
        if ph == "cf":
            return {"ctx_sha": self.artifact_sha[spec["ctx"]]}
        if ph == "merge":
            cf_specs = {self.tasks[d]["spec"]["key"]: self.tasks[d]["spec"] for d in t["deps"] if d.startswith("cf/")}
            boot_specs = {d: self.tasks[d]["spec"] for d in t["deps"] if d.startswith("boot/")}
            boots = {}
            for d, s in boot_specs.items():
                boots.setdefault(s["bid"], s)
            return {"cohort": self.done[f"cohort/{spec['cid']}"], "cf_specs": cf_specs,
                    "boot_specs": boot_specs, "boots": boots}
        return {}

    # ------------------------------------------------------- checkpoints ----
    def light(self, sid, payload):
        ph = self.tasks[sid]["spec"]["phase"]
        if ph == "cf":
            return {}
        if ph == "boot":
            return {"b": payload["b"]}
        return payload

    def accept(self, sid):
        t = self.tasks[sid]
        payload = sc.read_checkpoint(sc.ckpt_path(self.work, sid), run_id=self.run_id, src_sha=self.src_sha,
                                     shard_id=sid, spec=t["spec"])
        if sid in self.done:
            raise sc.CheckpointError(f"duplicate completion of {sid}")
        self.done[sid] = self.light(sid, payload)
        if t["spec"]["phase"] == "discover":
            self.expand(payload)

    def resume(self):
        """Validate every existing checkpoint (fail closed); expand discovered shards."""
        ck = self.work / "ckpt"
        if not ck.exists():
            return 0
        known = 0
        changed = True
        while changed:
            changed = False
            for sid in list(self.tasks):
                if sid not in self.done and sc.ckpt_path(self.work, sid).exists():
                    self.accept(sid)
                    known += 1
                    changed = True
        # Every file in ckpt/ must belong to a known shard of this graph.
        expected = {sc.ckpt_path(self.work, s) for s in self.tasks}
        for f in ck.rglob("*"):
            if f.is_file() and not f.name.startswith(".") and f not in expected:
                raise sc.CheckpointError(f"unexpected checkpoint {f}")
        return known

    # ------------------------------------------------------------ events ----
    def log(self, **ev):
        ev["t"] = round(time.time(), 3)
        with open(self.events, "a") as f:
            f.write(json.dumps(ev, sort_keys=True) + "\n")

    def progress(self, force=False):
        now = time.time()
        cur = _cpu_times()
        cpu_pct = None
        if cur and self.cpu_prev and cur[0] > self.cpu_prev[0]:
            dt, di = cur[0] - self.cpu_prev[0], cur[1] - self.cpu_prev[1]
            cpu_pct = round(100.0 * (dt - di) / dt * (os.cpu_count() or 1), 1)
        self.cpu_prev = cur
        if cpu_pct is not None:
            self.cpu_hist.append((now, cpu_pct))
            self.cpu_hist = [x for x in self.cpu_hist if now - x[0] <= 300]
        by = {}
        for sid, t in self.tasks.items():
            ph = t["spec"]["phase"]
            b = by.setdefault(ph, {"total": 0, "done": 0, "running": 0})
            b["total"] += 1
            b["done"] += sid in self.done
        for fut, (sid, t0) in self.running.items():
            by[self.tasks[sid]["spec"]["phase"]]["running"] += 1
        stats = {}
        rem_work = 0.0
        for ph, ds in self.durations.items():
            if ds:
                s = sorted(ds)
                stats[ph] = {"n": len(s), "median_s": round(statistics.median(s), 2),
                             "p90_s": round(s[int(0.9 * (len(s) - 1))], 2), "max_s": round(s[-1], 2)}
        for sid, t in self.tasks.items():
            if sid in self.done:
                continue
            ph = t["spec"]["phase"]
            key = "boot_refit" if ph == "boot" and t["spec"].get("refit") else ph
            med = stats.get(ph, {}).get("median_s")
            if key == "boot_refit":
                rs = [d for d in self.refit_durations] if hasattr(self, "refit_durations") else []
                med = statistics.median(rs) if rs else med
            rem_work += med if med else 0.0
        mi = _meminfo()
        runnable = len(self.ready())
        doc = {"run_id": self.run_id, "state": self.state, "updated": now, "elapsed_s": round(now - self.t_start, 1),
               "workers_configured": self.W, "busy_workers": len(self.running), "phases": by,
               "shards": {"total": len(self.tasks), "done": len(self.done), "running": len(self.running),
                          "runnable": runnable, "failed": len(self.failed)},
               "active": [{"shard": sid, "age_s": round(now - t0, 1)} for _, (sid, t0) in
                          sorted(self.running.items(), key=lambda kv: kv[1][1])][:12],
               "durations": stats, "cpu_pct_now": cpu_pct,
               "cpu_pct_median_5min": statistics.median([c for _, c in self.cpu_hist]) if self.cpu_hist else None,
               "mem_available_gb": round(mi.get("MemAvailable", 0) / 2 ** 30, 1),
               "mem_admitted_gb": round(sum(self.tasks[s]["mem"] for _, (s, _) in self.running.items()), 1),
               "eta_s_lower_bound_known_phases": round(rem_work / max(1, self.W), 0),
               "note": "ETA excludes shards not yet discovered" if any(
                   s.startswith("discover/") and s not in self.done for s in self.tasks) else ""}
        sc.atomic_write(self.progress_path, json.dumps(doc, indent=1, sort_keys=True).encode())

    # ---------------------------------------------------------- dispatch ----
    def ready(self):
        running = {sid for sid, _ in self.running.values()}
        r = [s for s, t in self.tasks.items()
             if s not in self.done and s not in running and all(d in self.done for d in t["deps"])]
        if self.rng is not None:
            self.rng.shuffle(r)
        else:
            r.sort(key=lambda s: (self.tasks[s]["prio"], s))
        return r

    def candidates(self):
        """Lazy priority-ordered ready shards (cheap enough to call on every completion)."""
        if self.rng is not None:
            yield from self.ready()
            return
        if self._order is None or len(self._order_src) != len(self.tasks):
            self._order_src = set(self.tasks)
            self._order = sorted((s for s in self.tasks if s not in self.done),
                                 key=lambda s: (self.tasks[s]["prio"], s))
        running = {sid for sid, _ in self.running.values()}
        keep = []
        for s in self._order:
            if s in self.done:
                continue
            keep.append(s)
        self._order = keep
        for s in keep:
            if s not in running and all(d in self.done for d in self.tasks[s]["deps"]):
                yield s

    def admit(self, cands, mem_used, n_running):
        """Yield shards to launch now, in candidate order (EASY backfill with one reservation).

        The first candidate that does not fit in the memory budget reserves its memory: later
        (smaller) candidates may only use what is left after that reservation, so they cannot
        starve it. A shard is always admitted when nothing is running. Scheduling only: which
        shards run and what they compute are unchanged."""
        reserved = 0.0
        for sid in cands:
            if n_running >= self.W:
                return
            need = self.tasks[sid]["mem"]
            if n_running and mem_used + reserved + need > self.mem_budget_gb:
                if reserved == 0.0:
                    reserved = need
                continue
            yield sid
            mem_used += need
            n_running += 1

    def run(self):
        self.work.mkdir(parents=True, exist_ok=True)
        self.build_static()
        n_resumed = self.resume()
        self.refit_durations = []
        self.log(ev="start", resumed=n_resumed, workers=self.W, source_sha=self.src_sha)
        deadline = self.t_start + float(self.task.get("soft_deadline_s", 1e12))
        stop_after = self.task.get("stop_after_shards")
        launched = 0

        def _drain(signum, frame):
            self.state = "DRAINING"
        signal.signal(signal.SIGTERM, _drain)
        signal.signal(signal.SIGINT, _drain)
        mpctx = mp.get_context("spawn")
        last_prog = 0.0
        with ProcessPoolExecutor(max_workers=self.W, mp_context=mpctx) as pool:
            while True:
                if (time.time() >= deadline or (self.work / "DRAIN").exists()) and self.state == "RUNNING":
                    self.state = "DRAINING"
                    self.log(ev="draining")
                if self.state == "RUNNING":
                    mem_used = sum(self.tasks[s]["mem"] for s, _ in self.running.values())
                    # r2 (2026-11-12): one memory reservation (EASY backfill). r1 showed full-size
                    # refit shards starved by small ones (and later the reverse); the highest-priority
                    # shard that does not fit keeps its memory reserved. Scheduling only.
                    for sid in self.admit(self.candidates(), mem_used, len(self.running)):
                        if stop_after is not None and launched >= stop_after:
                            self.state = "DRAINING"
                            break
                        if self.running and _meminfo().get("MemAvailable", 1 << 50) < 6 * 2 ** 30:
                            break
                        fut = pool.submit(self.shard_fn, self.ctx, sid, self.tasks[sid]["spec"], self.inputs_for(sid))
                        self.running[fut] = (sid, time.time())
                        launched += 1
                if not self.running:
                    break
                doneset, _ = wait(list(self.running), timeout=5, return_when=FIRST_COMPLETED)
                for fut in doneset:
                    sid, t0 = self.running.pop(fut)
                    try:
                        info = fut.result()
                        self.accept(sid)
                        ph = self.tasks[sid]["spec"]["phase"]
                        self.durations.setdefault(ph, []).append(info["seconds"])
                        if ph == "boot" and self.tasks[sid]["spec"]["refit"]:
                            self.refit_durations.append(info["seconds"])
                        self.log(ev="done", shard=sid, s=round(info["seconds"], 3), rss_gb=round(info["maxrss_gb"], 3),
                                 pid=info["pid"])
                    except Exception as exc:  # fail closed: stop dispatch, land active shards
                        self.failed.append(sid)
                        self.state = "FAILED-DRAINING"
                        self.log(ev="failed", shard=sid, error=f"{type(exc).__name__}: {exc}")
                if time.time() - last_prog >= float(self.task.get("progress_interval_s", 30)):
                    self.progress()
                    last_prog = time.time()
        if self.failed:
            self.state = "FAILED"
        elif len(self.done) == len(self.tasks):
            self.state = "COMPLETE"
        else:
            self.state = "PAUSED"
        self.progress(force=True)
        self.log(ev="end", state=self.state, done=len(self.done), total=len(self.tasks))
        if self.state == "COMPLETE":
            self.write_receipt()
        return self.state

    def write_receipt(self):
        res = self.work / "results"
        files = {f.name: sc.sha256_file(f) for f in sorted(res.iterdir()) if f.is_file() and not f.name.startswith(".")}
        manifest = sorted([sid, sc.spec_sha(t["spec"]), self.tasks[sid]["spec"]["phase"]] for sid, t in self.tasks.items())
        counts = {}
        for sid, h, ph in manifest:
            counts[ph] = counts.get(ph, 0) + 1
        boot_reps = {}
        for sid, t in self.tasks.items():
            s = t["spec"]
            if s["phase"] == "boot":
                k = f"{s['item']}/{s['outcome']}"
                boot_reps[k] = boot_reps.get(k, 0) + 1
        expected = {}
        for tag, it in self.items.items():
            for o in it["summarize_kw"]["outcomes"]:
                expected[f"{tag}/{o}"] = it["summarize_kw"]["n_boot"]
        manifest_sha = sc.sha256_bytes(sc.canon(manifest).encode())
        receipt = {"run_id": self.run_id, "state": self.state, "source_sha": self.src_sha,
                   "source_hashes": sc.source_hashes(), "data_sha": self.data_sha,
                   "items": {t: {"argv": i["argv"], "cid": i["cid"], "cohort_kw": i["cohort_kw"],
                                 "summarize_kw": i["summarize_kw"]} for t, i in self.items.items()},
                   "manifest_sha256": manifest_sha, "shard_counts": counts, "boot_replicates": boot_reps,
                   "boot_expected": expected, "result_files": files, "workers": self.W,
                   "wall_s": round(time.time() - self.t_start, 1), "python": sys.version,
                   "durations": {p: {"n": len(d), "median_s": statistics.median(d) if d else None,
                                     "max_s": max(d) if d else None} for p, d in self.durations.items()}}
        try:
            import numpy, pandas, sklearn, scipy
            receipt["versions"] = {"numpy": numpy.__version__, "pandas": pandas.__version__,
                                   "sklearn": sklearn.__version__, "scipy": scipy.__version__}
        except Exception:
            pass
        sc.atomic_write(res / "shard_manifest.json", json.dumps(manifest, indent=0).encode())
        sc.atomic_write(res / "receipt.json", json.dumps(receipt, indent=1, sort_keys=True).encode())


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--task", required=True)
    a = p.parse_args(argv)
    task = json.loads(Path(a.task).read_text())
    state = Coordinator(task).run()
    print(state)
    sys.exit(0 if state == "COMPLETE" else (3 if state == "PAUSED" else 1))


if __name__ == "__main__":
    main()
