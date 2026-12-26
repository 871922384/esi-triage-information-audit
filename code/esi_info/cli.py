from __future__ import annotations

import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd

from .cohort import build_cohort
from .analysis import summarize

OUTCOMES = ("critical_outcome", "hospitalization", "reattendance_72h")


def main(argv=None):
    import sys as _sys
    _argv = list(_sys.argv[1:] if argv is None else argv)
    # r4 subcommand: `oos-run --data <cohort.parquet> --out <dir> ...`
    # Writes aggregate-only outputs (no row-level data, no risk vectors).
    if _argv and _argv[0] == "oos-run":
        from .oos import main_oos
        return main_oos(_argv)
    parser = argparse.ArgumentParser(description="ESI information audit demo pipeline")
    parser.add_argument("--data-root", default=str(Path(__file__).resolve().parents[2] / "workspace/data/demo"))
    parser.add_argument("--output", default="")
    parser.add_argument("--fairness-output", default="")
    parser.add_argument("--curve-output", default="")
    parser.add_argument("--merge-output", default="")
    parser.add_argument("--bootstrap", type=int, default=1000)
    parser.add_argument("--bootstrap-refit", action=argparse.BooleanOptionalAction, default=False,
                        help="主分析固定交叉拟合预测；--bootstrap-refit 用于 200 次重拟合敏感性")
    parser.add_argument("--model", choices=["gb", "lr"], default="gb")
    parser.add_argument("--icu-clock", choices=["xie", "ed_intime", "ed_outtime"], default="xie", help="xie = Xie 2022 benchmark (ICU intime - ED outtime <= 12h)")
    parser.add_argument("--death-definition", choices=["xie", "hospital_expire_flag"], default="xie")
    parser.add_argument("--risk-bins", type=int, choices=[10, 20, 50], default=20)
    parser.add_argument("--first-visit", action="store_true")
    parser.add_argument("--include-missing-esi", action="store_true")
    parser.add_argument("--outcomes", nargs="+", default=list(OUTCOMES), choices=list(OUTCOMES),
                        help="限定结局（refit200 只做主结局 critical_outcome；2026-11-12 远程算力方案 §1）")
    args = parser.parse_args(_argv)
    cohort = build_cohort(args.data_root, include_missing_esi=args.include_missing_esi, first_visit=args.first_visit, icu_clock=args.icu_clock, death_definition=args.death_definition)
    result, fairness, curve, merges = summarize(cohort, outcomes=tuple(args.outcomes), n_bins=args.risk_bins, n_boot=args.bootstrap, bootstrap_refit=args.bootstrap_refit, model=args.model)
    for table in (result, fairness, curve, merges):
        if "n" in table:
            table["n"] = table["n"].map(lambda n: int(n) if pd.notna(n) and n >= 10 else "<10")
        # Suppress rates when a small-cell event count could be recovered.
        if "n" in table and "prevalence" in table:
            reported_n = pd.to_numeric(table["n"], errors="coerce")
            suppress_rate = (table["n"] == "<10") | (reported_n * pd.to_numeric(table["prevalence"], errors="coerce") < 10)
            table["prevalence"] = table["prevalence"].astype(object)
            table.loc[suppress_rate, "prevalence"] = "<10"
    out = Path(args.output) if args.output else None
    if out:
        out.parent.mkdir(parents=True, exist_ok=True)
        result.to_csv(out, index=False)
    for table, path in ((fairness, args.fairness_output), (curve, args.curve_output), (merges, args.merge_output)):
        if path:
            p = Path(path); p.parent.mkdir(parents=True, exist_ok=True); table.to_csv(p, index=False)
    print(json.dumps({"rows": len(cohort), "output": str(out) if out else None,
                      "fairness_output": args.fairness_output or None, "curve_output": args.curve_output or None,
                      "merge_output": args.merge_output or None,
                      "summary": result.to_dict(orient="records")}, default=str))


if __name__ == "__main__":
    main()
