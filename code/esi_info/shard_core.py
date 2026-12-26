"""Deterministic shards, checkpoints and leaf execution for the T3 remote run.

Scope (2026-11-12 远程算力方案 §3-4): this module only *imports* the frozen
statistical code (analysis.py / information.py / cohort.py / cli.py). The three
expensive leaves of ``cli.main`` -> ``summarize`` are computed as shards with the
same functions and the same arguments:

* ``cohort``  - ``build_cohort`` once per distinct cohort variant;
* ``cf``      - every ``crossfit_risk`` call ``summarize`` makes (main risk and
                fairness strata), keyed by content (cohort, rows, columns, outcome,
                model, folds); identical calls across items are computed once;
* ``boot``    - one patient-cluster bootstrap replicate per shard. The replicate's
                patient draw is pre-generated serially by the ``idx`` shard with the
                same ``default_rng(seed)`` order ``bootstrap_values`` uses.

``merge`` then runs the real ``cli.main`` for the item with those three leaves
served from validated checkpoints, so the output tables are written by the
unchanged CLI/summarize code (quantiles, small-cell suppression, column order).
"""
from __future__ import annotations

import contextlib
import gc
import hashlib
import inspect
import io
import json
import os
import pickle
import resource
import time
from pathlib import Path
from unittest import mock

THREAD_VARS = ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS")
SCHEMA = 1
CKPT_KEYS = frozenset({"schema", "run_id", "source_sha", "shard_id", "spec_sha", "payload_sha256", "payload"})
CI_KEYS = ("I_ESI_Y_bits", "U", "capacity_loss_bits", "allocation_loss_bits")
PKG = Path(__file__).resolve().parent
TABLES = {"edstays": "ed", "triage": "ed", "admissions": "hosp", "patients": "hosp", "icustays": "icu"}


class CheckpointError(RuntimeError):
    """A checkpoint is corrupt, foreign, stale, mismatched or missing (fail closed)."""


# ---------------------------------------------------------------- hashing ----
def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def canon(obj) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False, default=str)


def spec_sha(spec) -> str:
    return sha256_bytes(canon(spec).encode())


def source_hashes(pkg: Path = PKG) -> dict:
    return {p.name: sha256_file(p) for p in sorted(Path(pkg).glob("*.py"))}


def source_sha(pkg: Path = PKG) -> str:
    return sha256_bytes(canon(source_hashes(pkg)).encode())


def data_files(data_root) -> dict:
    """The five tables the pipeline reads, located like cohort._read (module dirs first)."""
    root = Path(data_root).expanduser().resolve()
    out = {}
    for table, folder in TABLES.items():
        hits = [root / folder / f"{table}{ext}" for ext in (".csv", ".csv.gz") if (root / folder / f"{table}{ext}").is_file()]
        if not hits:
            raise FileNotFoundError(f"{table} not under {root}/{folder}")
        out[f"{folder}/{hits[0].name}"] = sha256_file(hits[0])
    return out


# ------------------------------------------------------- workers/threads ----
def derive_workers(n_cpu: int, mem_bytes: int | None = None, peak_worker_bytes: int | None = None,
                   reserve_bytes: int = 4 << 30, min_workers: int = 28) -> int:
    """W = min(N_cpu - 2, memory ceiling); refuse the host when W < min_workers."""
    w = n_cpu - 2
    if mem_bytes is not None and peak_worker_bytes:
        w = min(w, int((mem_bytes - reserve_bytes) // peak_worker_bytes))
    if w < min_workers:
        raise ValueError(f"W={w} < {min_workers}: host refused")
    return w


def set_single_thread_env(env=None):
    env = os.environ if env is None else env
    for v in THREAD_VARS:
        env[v] = "1"
    return env


def assert_single_thread():
    bad = [v for v in THREAD_VARS if os.environ.get(v) != "1"]
    if bad:
        raise RuntimeError(f"thread limits not 1: {bad}")
    import numpy  # noqa: F401  (load BLAS)
    import sklearn.ensemble  # noqa: F401  (load OpenMP)
    from threadpoolctl import threadpool_info
    multi = [(t["internal_api"], t["num_threads"]) for t in threadpool_info() if t["num_threads"] != 1]
    if multi:
        raise RuntimeError(f"thread pools not single-threaded: {multi}")
    return True


# ------------------------------------------------------------ atomic io ----
def _fsync_dir(d: Path):
    fd = os.open(d, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def atomic_write(path, data: bytes, *, exclusive: bool = False) -> bool:
    """tmp + flush + fsync + atomic replace. ``exclusive``: first writer wins (os.link).

    Returns True when this call created/replaced the destination."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp.{os.getpid()}.{time.monotonic_ns()}")
    with open(tmp, "wb") as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
    created = True
    if exclusive:
        try:
            os.link(tmp, path)
        except FileExistsError:
            created = False
        finally:
            os.unlink(tmp)
    else:
        os.replace(tmp, path)
    _fsync_dir(path.parent)
    return created


def atomic_save_npy(path, arr):
    import numpy as np
    buf = io.BytesIO()
    np.save(buf, arr, allow_pickle=False)
    atomic_write(path, buf.getvalue())


# ------------------------------------------------------------ checkpoints ----
def ckpt_path(work, shard_id: str) -> Path:
    phase, _, rest = shard_id.partition("/")
    return Path(work) / "ckpt" / phase / (rest.replace("/", "__") + ".ckpt")


def write_checkpoint(path, *, run_id, src_sha, shard_id, spec, payload_obj):
    payload = pickle.dumps(payload_obj, protocol=5)
    rec = {"schema": SCHEMA, "run_id": run_id, "source_sha": src_sha, "shard_id": shard_id,
           "spec_sha": spec_sha(spec), "payload_sha256": sha256_bytes(payload), "payload": payload}
    atomic_write(path, pickle.dumps(rec, protocol=5))


def read_checkpoint(path, *, run_id, src_sha, shard_id, spec):
    path = Path(path)
    if not path.is_file():
        raise CheckpointError(f"missing checkpoint {path}")
    try:
        rec = pickle.loads(path.read_bytes())
    except Exception as exc:  # truncated / garbage
        raise CheckpointError(f"corrupt checkpoint {path}: {type(exc).__name__}") from None
    if not isinstance(rec, dict) or set(rec) != CKPT_KEYS:
        raise CheckpointError(f"bad field set in {path}")
    if rec["schema"] != SCHEMA:
        raise CheckpointError(f"schema mismatch in {path}")
    if rec["run_id"] != run_id:
        raise CheckpointError(f"foreign run_id {rec['run_id']!r} in {path}")
    if rec["source_sha"] != src_sha:
        raise CheckpointError(f"stale source hash in {path}")
    if rec["shard_id"] != shard_id:
        raise CheckpointError(f"conflicting shard id {rec['shard_id']!r} in {path}")
    if rec["spec_sha"] != spec_sha(spec):
        raise CheckpointError(f"spec hash mismatch in {path}")
    if not isinstance(rec["payload"], bytes) or sha256_bytes(rec["payload"]) != rec["payload_sha256"]:
        raise CheckpointError(f"payload hash mismatch in {path}")
    try:
        return pickle.loads(rec["payload"])
    except Exception:
        raise CheckpointError(f"undecodable payload in {path}") from None


# ------------------------------------------------------------- item specs ----
class _Stop(Exception):
    pass


def capture_item(argv):
    """Parse an item's argv with the real CLI parser; return (cohort kwargs, summarize kwargs)."""
    from . import cli
    got = {}

    def fake_build(data_root, **kw):
        got["cohort_kw"] = dict(kw)
        return None

    def fake_summarize(cohort, **kw):
        got["summarize_kw"] = dict(kw)
        raise _Stop

    with mock.patch.object(cli, "build_cohort", fake_build), mock.patch.object(cli, "summarize", fake_summarize):
        try:
            cli.main(list(argv) + ["--data-root", "/nonexistent"])
        except _Stop:
            pass
    kw = got["summarize_kw"]
    kw["outcomes"] = list(kw["outcomes"])
    return got["cohort_kw"], kw


def cohort_id(cohort_kw) -> str:
    return "c" + spec_sha({"cohort_kw": cohort_kw})[:12]


def frame_key(cid, df, outcome, model, n_splits) -> str:
    import numpy as np
    h = hashlib.sha256()
    h.update(canon([cid, outcome, model, int(n_splits), [str(c) for c in df.columns],
                    [str(t) for t in df.dtypes]]).encode())
    h.update(np.ascontiguousarray(df.index.to_numpy(dtype="int64")).tobytes())
    return h.hexdigest()[:24]


def boot_id(task) -> str:
    keys = ("item", "outcome", "n_boot", "seed", "refit", "model", "n_bins", "n_atoms", "cf_key", "n_ids")
    return spec_sha({k: task[k] for k in keys})[:16]


def project_frame(df, outcome):
    """Keep only the columns crossfit_risk and the bootstrap statistic read.

    crossfit_risk selects FEATURES by name (plus intime/anchor_* via add_age) and the
    replicate statistic reads the outcome, acuity and subject_id, so dropping other
    columns cannot change any value; it only bounds worker memory. Proven
    byte-identical to the serial CLI by tests/test_sharding.py."""
    from .analysis import FEATURES
    need = set(FEATURES) | {outcome, "acuity", "subject_id", "intime", "anchor_age", "anchor_year"}
    return df[[c for c in df.columns if c in need]].copy()


def stat_code_sha(fn) -> str:
    c = fn.__code__
    return sha256_bytes(c.co_code + canon([c.co_names, c.co_freevars, c.co_varnames]).encode())


# ----------------------------------------------------------- worker cache ----
_CACHE: dict = {}


def _cached(key, loader, keep=4):
    if key not in _CACHE:
        while len(_CACHE) >= keep:
            _CACHE.pop(next(iter(_CACHE)))
        _CACHE[key] = loader()
    return _CACHE[key]


def _abs(ctx, rel):
    return Path(ctx["work"]) / rel


def _load_pickle_verified(path, sha):
    data = Path(path).read_bytes()
    if sha256_bytes(data) != sha:
        raise CheckpointError(f"artifact hash mismatch {path}")
    return pickle.loads(data)


def _rss_gb():
    """Current-process peak RSS (VmHWM; ru_maxrss survives exec in spawned workers)."""
    try:
        for line in open("/proc/self/status"):
            if line.startswith("VmHWM:"):
                return int(line.split()[1]) / (1024 * 1024)
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024)


# -------------------------------------------------------------- execution ----
def run_shard(ctx: dict, shard_id: str, spec: dict, inputs: dict):
    """Execute one shard in a worker process and write its checkpoint atomically."""
    set_single_thread_env()
    assert_single_thread()
    t0 = time.time()
    phase = spec["phase"]
    fn = {"cohort": _cohort, "discover": _discover, "idx": _idx, "cf": _cf, "boot": _boot, "merge": _merge}[phase]
    payload = fn(ctx, spec, inputs)
    write_checkpoint(ckpt_path(ctx["work"], shard_id), run_id=ctx["run_id"], src_sha=ctx["source_sha"],
                     shard_id=shard_id, spec=spec, payload_obj=payload)
    if phase not in ("boot",):
        _CACHE.clear()
    gc.collect()
    return {"shard_id": shard_id, "seconds": time.time() - t0, "maxrss_gb": _rss_gb(), "pid": os.getpid()}


def _cohort(ctx, spec, inputs):
    from .cohort import build_cohort
    if data_files(ctx["data_root"]) != spec["data_sha"]:
        raise CheckpointError("input table hashes differ from the frozen data hashes")
    cohort = build_cohort(ctx["data_root"], **spec["cohort_kw"])
    blob = pickle.dumps(cohort, protocol=5)
    path = Path(ctx["work"]) / "cohort" / f"{spec['cid']}.pkl"
    atomic_write(path, blob)
    return {"path": f"cohort/{spec['cid']}.pkl", "sha256": sha256_bytes(blob), "rows": int(len(cohort))}


def _patched_cli(ctx, argv, cohort, cohort_kw, crossfit, boot, outputs=None):
    from . import analysis, cli, information

    def fake_build(data_root, **kw):
        if kw != cohort_kw:
            raise RuntimeError(f"cohort kwargs differ: {kw} != {cohort_kw}")
        return cohort

    out = io.StringIO()
    full = list(argv) + ["--data-root", ctx["data_root"]] + list(outputs or [])
    with mock.patch.object(cli, "build_cohort", fake_build), \
            mock.patch.object(analysis, "crossfit_risk", crossfit), \
            mock.patch.object(information, "bootstrap_values", boot), \
            contextlib.redirect_stdout(out):
        cli.main(full)
    return out.getvalue()


def _closure(statistic):
    cv = inspect.getclosurevars(statistic).nonlocals
    return {"outcome": cv["outcome"], "refit": bool(cv["bootstrap_refit"]), "model": cv["model"],
            "n_bins": int(cv["n_bins"]), "n_atoms": int(cv["n_atoms"])}


def _discover(ctx, spec, inputs):
    """Run the real CLI for one item with recording leaves to enumerate its shards."""
    import numpy as np
    cid, item = spec["cid"], spec["item"]
    coh = inputs["cohort"]
    cohort = _load_pickle_verified(_abs(ctx, coh["path"]), coh["sha256"])
    ctx_dir = Path(ctx["work"]) / "ctx"
    cfs, seen, boots = [], set(), []
    calls = [0]

    def rec_crossfit(df, outcome, model="gb", n_splits=5):
        key = frame_key(cid, df, outcome, model, n_splits)
        calls[0] += 1
        if key not in seen:
            seen.add(key)
            path = ctx_dir / f"cf_{key}.pkl"
            if not path.exists():
                atomic_write(path, pickle.dumps(project_frame(df, outcome), protocol=5), exclusive=True)
            cfs.append({"key": key, "cid": cid, "outcome": outcome, "model": model, "n_splits": int(n_splits),
                        "n_rows": int(len(df)), "ctx": f"ctx/{path.name}", "ctx_sha": sha256_file(path)})
        return np.random.default_rng(0).random(len(df))

    def rec_boot(statistic, data, subject_ids, n_boot=200, seed=20261024):
        c = _closure(statistic)
        key = frame_key(cid, data, c["outcome"], c["model"], 5)
        if key not in seen:
            raise RuntimeError("bootstrap without its main cross-fit")
        d = data
        bctx = {"y": d[c["outcome"]].astype(int).to_numpy(), "esi": d["acuity"].astype(str).to_numpy(),
                "subject_ids": np.asarray(subject_ids)}
        n_ids = int(len(np.unique(bctx["subject_ids"])))
        task = {"item": item, "cid": cid, "n_boot": int(n_boot), "seed": int(seed), "cf_key": key,
                "n_ids": n_ids, "stat_code_sha": stat_code_sha(statistic), **c}
        task["bid"] = boot_id(task)
        bpath = ctx_dir / f"boot_{task['bid']}.pkl"
        if not bpath.exists():
            atomic_write(bpath, pickle.dumps(bctx, protocol=5), exclusive=True)
        task["bctx"], task["bctx_sha"] = f"ctx/{bpath.name}", sha256_file(bpath)
        boots.append(task)
        return [dict.fromkeys(CI_KEYS, 0.0) for _ in range(n_boot)]

    _patched_cli(ctx, spec["argv"], cohort, spec["cohort_kw"], rec_crossfit, rec_boot)
    return {"item": item, "cf": cfs, "boot": boots, "n_cf_calls": calls[0]}


def _idx(ctx, spec, inputs):
    """Serially pre-generate every replicate's patient draw in bootstrap_values' rng order."""
    import numpy as np
    n, seed, B = spec["n_ids"], spec["seed"], spec["B"]
    if n >= 2 ** 31:
        raise ValueError("n_ids too large for int32 storage")
    rng = np.random.default_rng(seed)
    arr = np.empty((B, n), dtype=np.int32)
    rows = []
    for b in range(B):
        s = rng.integers(0, n, size=n)
        arr[b] = s
        rows.append(sha256_bytes(np.ascontiguousarray(s, dtype=np.int64).tobytes()))
    path = Path(ctx["work"]) / "idx" / f"n{n}_s{seed}_B{B}.npy"
    atomic_save_npy(path, arr)
    return {"path": f"idx/{path.name}", "sha256": sha256_file(path), "rows_sha": rows, "shape": [B, n]}


def _load_idx(ctx, idx):
    import numpy as np
    p = _abs(ctx, idx["path"])
    if sha256_file(p) != idx["sha256"]:
        raise CheckpointError(f"bootstrap index file hash mismatch {p}")
    return np.load(p, mmap_mode="r")


def _cf(ctx, spec, inputs):
    import numpy as np
    from .analysis import crossfit_risk
    df = _load_pickle_verified(_abs(ctx, spec["ctx"]), inputs["ctx_sha"])
    risk = crossfit_risk(df, spec["outcome"], model=spec["model"], n_splits=spec["n_splits"])
    return {"risk": np.asarray(risk, dtype=np.float64)}


def _read_cf(ctx, key, cf_spec):
    return read_checkpoint(ckpt_path(ctx["work"], f"cf/{key}"), run_id=ctx["run_id"], src_sha=ctx["source_sha"],
                           shard_id=f"cf/{key}", spec=cf_spec)["risk"]


def _boot(ctx, spec, inputs):
    import numpy as np
    from .analysis import _metrics, crossfit_risk
    from .information import _patient_groups
    idx = inputs["idx"]
    b = spec["b"]
    arr = _cached(("idx", idx["path"]), lambda: _load_idx(ctx, idx))
    s = np.ascontiguousarray(arr[b], dtype=np.int64)
    if sha256_bytes(s.tobytes()) != idx["rows_sha"][b]:
        raise CheckpointError(f"bootstrap draw {b} hash mismatch")
    outcome, model, n_bins, n_atoms = spec["outcome"], spec["model"], spec["n_bins"], spec["n_atoms"]
    if spec["refit"]:
        # Literal replica of summarize.stat with bootstrap_refit=True.
        d = _load_pickle_verified(_abs(ctx, inputs["cf"]["ctx"]), inputs["cf"]["ctx_sha"])
        _, groups = _patient_groups(d["subject_id"].to_numpy())
        if len(groups) != spec["n_ids"]:
            raise RuntimeError("patient count changed")
        ix = np.concatenate([groups[i] for i in s])
        bd = d.iloc[ix]
        by, be = bd[outcome].astype(int).to_numpy(), bd["acuity"].astype(str).to_numpy()
        br = crossfit_risk(bd, outcome, model=model)
        return {"b": b, "metrics": _metrics(by, be, br, n_bins, n_atoms=n_atoms)}
    # Fixed cross-fitted predictions: stat(ix) uses d.iloc[ix] columns and risk[ix];
    # the column arrays were extracted from the same d, so y[ix]/esi[ix] are identical.
    bc = _cached(("bctx", spec["bctx"]), lambda: _load_pickle_verified(_abs(ctx, spec["bctx"]), inputs["bctx_sha"]))
    groups = _cached(("groups", spec["bctx"]), lambda: _patient_groups(bc["subject_ids"])[1])
    if len(groups) != spec["n_ids"]:
        raise RuntimeError("patient count changed")
    risk = _cached(("risk", spec["cf_key"]), lambda: _read_cf(ctx, spec["cf_key"], inputs["cf_spec"]))
    ix = np.concatenate([groups[i] for i in s])
    return {"b": b, "metrics": _metrics(bc["y"][ix], bc["esi"][ix], risk[ix], n_bins, n_atoms=n_atoms)}


def _merge(ctx, spec, inputs):
    """Run the real cli.main for one item, leaves served from validated checkpoints."""
    import numpy as np
    item, cid = spec["item"], spec["cid"]
    coh = inputs["cohort"]
    cohort = _load_pickle_verified(_abs(ctx, coh["path"]), coh["sha256"])
    cf_specs, boots = inputs["cf_specs"], inputs["boots"]
    served = {"cf": 0, "boot": 0}
    boot_out = {}

    def serve_crossfit(df, outcome, model="gb", n_splits=5):
        key = frame_key(cid, df, outcome, model, n_splits)
        if key not in cf_specs:
            raise CheckpointError(f"no cross-fit shard for {key}")
        served["cf"] += 1
        return np.array(_read_cf(ctx, key, cf_specs[key]), copy=True)

    def serve_boot(statistic, data, subject_ids, n_boot=200, seed=20261024):
        c = _closure(statistic)
        key = frame_key(cid, data, c["outcome"], c["model"], 5)
        task = {"item": item, "cid": cid, "n_boot": int(n_boot), "seed": int(seed), "cf_key": key,
                "n_ids": int(len(np.unique(np.asarray(subject_ids)))), **c}
        bid = boot_id(task)
        if bid not in boots:
            raise CheckpointError(f"no bootstrap shards for {item}/{c['outcome']}")
        if boots[bid]["stat_code_sha"] != stat_code_sha(statistic):
            raise CheckpointError("bootstrap statistic code changed")
        vals = []
        for b in range(n_boot):
            sid = f"boot/{bid}/{b:04d}"
            p = read_checkpoint(ckpt_path(ctx["work"], sid), run_id=ctx["run_id"], src_sha=ctx["source_sha"],
                                shard_id=sid, spec=inputs["boot_specs"][sid])
            if p["b"] != b:
                raise CheckpointError(f"replicate order broken at {sid}")
            vals.append(p["metrics"])
        served["boot"] += 1
        boot_out[c["outcome"]] = vals
        return vals

    res = Path(ctx["work"]) / "results"
    tmp = res / f".tmp_{item}"
    tmp.mkdir(parents=True, exist_ok=True)
    names = {"--output": f"{item}-summary.csv", "--fairness-output": f"{item}-fairness.csv",
             "--curve-output": f"{item}-curve.csv", "--merge-output": f"{item}-merges.csv"}
    outputs = [x for flag, name in names.items() for x in (flag, str(tmp / name))]
    log = _patched_cli(ctx, spec["argv"], cohort, spec["cohort_kw"], serve_crossfit, serve_boot, outputs)
    if served["boot"] != spec["n_boot_tasks"] or served["cf"] != spec["n_cf_calls"]:
        raise CheckpointError(f"merge served {served}, expected boot={spec['n_boot_tasks']} cf={spec['n_cf_calls']}")
    (tmp / f"{item}.log").write_text(log.replace(str(tmp), "results"))
    (tmp / f"{item}-bootstrap.json").write_text(json.dumps(
        {"item": item, "replicates": {o: v for o, v in boot_out.items()}}, sort_keys=True, default=float))
    hashes = {}
    for f in sorted(tmp.iterdir()):
        data = f.read_bytes()
        atomic_write(res / f.name, data)
        hashes[f.name] = sha256_bytes(data)
        f.unlink()
    tmp.rmdir()
    return {"item": item, "files": hashes}
