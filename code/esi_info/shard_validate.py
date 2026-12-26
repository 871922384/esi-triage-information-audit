"""Result validator for the sharded T3 run (stdlib only; runs on the Mac after download).

python3 shard_validate.py RESULTS_DIR [--main main]
Exit 0 only if: receipt complete, every file hash matches, replicate counts equal the
frozen settings (1000 / 200), CI low <= high, small cells suppressed, and each item's
core point estimates are on the same order of magnitude as the main bootstrap CI.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

CI_KEYS = ("I_ESI_Y_bits", "U", "capacity_loss_bits", "allocation_loss_bits")
TABLES = ("summary", "fairness", "curve", "merges")


def _sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def _num(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def validate(results, main="main"):
    res = Path(results)
    errors, notes = [], []
    rc = json.loads((res / "receipt.json").read_text())
    if rc.get("state") != "COMPLETE":
        errors.append(f"receipt state {rc.get('state')}")
    for name, h in rc["result_files"].items():
        if not (res / name).is_file():
            errors.append(f"missing {name}")
        elif _sha(res / name) != h:
            errors.append(f"hash mismatch {name}")
    man = json.loads((res / "shard_manifest.json").read_text())
    mh = hashlib.sha256(json.dumps(man, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode()).hexdigest()
    if mh != rc["manifest_sha256"]:
        errors.append("manifest hash mismatch")
    if sum(rc["shard_counts"].values()) != len(man):
        errors.append("shard count mismatch")
    if rc["boot_replicates"] != rc["boot_expected"]:
        errors.append(f"replicate counts {rc['boot_replicates']} != expected {rc['boot_expected']}")
    items = rc["items"]
    rows_by_item = {}
    for tag, it in items.items():
        for t in TABLES:
            if not (res / f"{tag}-{t}.csv").is_file():
                errors.append(f"missing {tag}-{t}.csv")
        for extra in (f"{tag}.log", f"{tag}-bootstrap.json"):
            if not (res / extra).is_file():
                errors.append(f"missing {extra}")
        if errors:
            continue
        bj = json.loads((res / f"{tag}-bootstrap.json").read_text())
        nb = it["summarize_kw"]["n_boot"]
        model = it["summarize_kw"]["model"]
        for o in it["summarize_kw"]["outcomes"]:
            reps = bj["replicates"].get(o, [])
            if len(reps) != nb:
                errors.append(f"{tag}/{o}: {len(reps)} replicates != {nb}")
            for k in CI_KEYS:
                if any(_num(r.get(k)) is None for r in reps):
                    errors.append(f"{tag}/{o}: non-finite replicate {k}")
        with open(res / f"{tag}-summary.csv", newline="") as f:
            rows = list(csv.DictReader(f))
        rows_by_item[tag] = (rows, model)
        if sorted(r["outcome"] for r in rows) != sorted(it["summarize_kw"]["outcomes"]):
            errors.append(f"{tag}: outcomes in summary differ")
        for r in rows:
            for k in CI_KEYS:
                lo, hi = _num(r.get(f"{k}_{model}_ci95_low")), _num(r.get(f"{k}_{model}_ci95_high"))
                if lo is None or hi is None:
                    errors.append(f"{tag}/{r['outcome']}: missing CI {k}")
                elif lo > hi:
                    errors.append(f"{tag}/{r['outcome']}: CI low > high for {k}")
        for t in TABLES:
            with open(res / f"{tag}-{t}.csv", newline="") as f:
                for r in csv.DictReader(f):
                    if "n" in r:
                        n = r["n"]
                        if n != "<10" and (_num(n) is None or _num(n) < 10):
                            errors.append(f"{tag}-{t}: unsuppressed n={n}")
                        if "prevalence" in r and n != "<10" and _num(r["prevalence"]) is not None \
                                and _num(n) * _num(r["prevalence"]) < 10:
                            errors.append(f"{tag}-{t}: unsuppressed small event count")
    if main in rows_by_item:
        mrows, mmodel = rows_by_item[main]
        mci = {r["outcome"]: r for r in mrows}
        for tag, (rows, model) in rows_by_item.items():
            for r in rows:
                m = mci.get(r["outcome"])
                if m is None:
                    continue
                for k in ("I_ESI_Y_bits",):
                    pt = _num(r.get(k))
                    lo, hi = _num(m.get(f"{k}_{mmodel}_ci95_low")), _num(m.get(f"{k}_{mmodel}_ci95_high"))
                    if None in (pt, lo, hi):
                        continue
                    mid = (lo + hi) / 2
                    if mid > 0 and not (mid / 10 <= pt <= mid * 10):
                        errors.append(f"{tag}/{r['outcome']}: {k}={pt} not same magnitude as main CI [{lo},{hi}]")
                    if tag == main and not (lo <= pt <= hi):
                        notes.append(f"main/{r['outcome']}: {k} point {pt} outside its CI [{lo},{hi}]")
    return errors, notes


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("results")
    p.add_argument("--main", default="main")
    a = p.parse_args(argv)
    errors, notes = validate(a.results, a.main)
    print(json.dumps({"ok": not errors, "errors": errors, "notes": notes}, indent=1, ensure_ascii=False))
    sys.exit(0 if not errors else 1)


if __name__ == "__main__":
    main()
