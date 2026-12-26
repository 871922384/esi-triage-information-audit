"""MIMIC-IV-ED demo cohort assembly from CSV/CSV.GZ files."""
from __future__ import annotations

from pathlib import Path
import pandas as pd

from .preprocessing import add_age, encode_chief_complaints, preprocess_vitals


def _read(root: Path, table: str) -> pd.DataFrame:
    # Check root and its immediate (possibly symlinked) module dirs first:
    # rglob does not descend into symlinked directories.
    dirs = [root] + sorted(p for p in root.iterdir() if p.is_dir())
    matches = [d / f"{table}{ext}" for d in dirs for ext in (".csv", ".csv.gz") if (d / f"{table}{ext}").is_file()]
    matches = matches or list(root.rglob(f"{table}.csv")) + list(root.rglob(f"{table}.csv.gz"))
    if not matches:
        raise FileNotFoundError(f"Missing {table}.csv[.gz] under {root}")
    return pd.read_csv(matches[0])


def build_cohort(data_root, *, include_missing_esi=False, first_visit=False,
                 icu_clock="xie", death_definition="xie"):
    """Build one row per ED stay. ``icu_clock`` supports ``xie``/``ed_intime``/``ed_outtime``.

    ``xie`` (default) reproduces Xie 2022: ICU intime minus ED outtime <= 12 h,
    with no lower bound. The other two are bounded [origin, origin + 12 h] windows
    kept for sensitivity analysis.
    """
    if icu_clock not in {"xie", "ed_intime", "ed_outtime"}:
        raise ValueError("icu_clock must be 'xie', 'ed_intime' or 'ed_outtime'")
    if death_definition not in {"xie", "hospital_expire_flag"}:
        raise ValueError("death_definition must be 'xie' or 'hospital_expire_flag'")
    root = Path(data_root).expanduser().resolve()
    ed, tri = _read(root, "edstays"), _read(root, "triage")
    admissions, icu = _read(root, "admissions"), _read(root, "icustays")
    patients = _read(root, "patients")
    patients["dod"] = pd.to_datetime(patients["dod"] if "dod" in patients else pd.NaT, errors="coerce")
    ed["intime"] = pd.to_datetime(ed["intime"], errors="coerce")
    ed["outtime"] = pd.to_datetime(ed["outtime"], errors="coerce")
    ed["ed_intime"], ed["ed_outtime"] = ed["intime"], ed["outtime"]
    tri["stay_id"] = pd.to_numeric(tri["stay_id"], errors="coerce")
    # The Xie helper age calculation is visit year - anchor_year + anchor_age.
    df = ed.merge(tri, on=["subject_id", "stay_id"], how="left", validate="one_to_one")
    patient_cols = [c for c in ("subject_id", "anchor_age", "anchor_year_group", "anchor_year", "dod") if c in patients]
    df = df.merge(patients[patient_cols], on="subject_id", how="left", validate="many_to_one")
    df = add_age(df)
    df = encode_chief_complaints(df)
    df = preprocess_vitals(df)
    if len(df) != len(ed):
        raise AssertionError("ED-to-triage/patient joins changed the ED stay row count")
    df["hadm_id"] = pd.to_numeric(df["hadm_id"], errors="coerce")
    admissions["admittime"] = pd.to_datetime(admissions["admittime"], errors="coerce")
    if "dischtime" not in admissions:
        admissions["dischtime"] = pd.NaT
    admissions["dischtime"] = pd.to_datetime(admissions["dischtime"], errors="coerce")
    admissions["deathtime"] = pd.to_datetime(admissions["deathtime"], errors="coerce")
    admissions["hospital_expire_flag"] = pd.to_numeric(admissions["hospital_expire_flag"], errors="coerce")
    hosp = admissions[["subject_id", "hadm_id", "hospital_expire_flag", "deathtime", "dischtime", "insurance"]].drop_duplicates(["subject_id", "hadm_id"])
    df = df.merge(hosp, on=["subject_id", "hadm_id"], how="left", validate="many_to_one")
    # Source: nliulab/mimic4ed-benchmark @091ed6f, Benchmark_scripts/helpers.py,
    # add_outcome_icu_transfer: first ICU stay per hadm_id,
    # time_diff = intime_icu - outtime; outcome = time_diff <= 12 h.
    icu["intime"] = pd.to_datetime(icu["intime"], errors="coerce")
    icu_link = icu[["subject_id", "hadm_id", "intime"]].rename(columns={"intime": "icu_intime"})
    # Keep earliest ICU intime per admission so multiple ICU stays cannot duplicate ED rows.
    icu_link = icu_link.sort_values("icu_intime").drop_duplicates(["subject_id", "hadm_id"], keep="first")
    df = df.merge(icu_link, on=["subject_id", "hadm_id"], how="left", validate="many_to_one")
    if icu_clock == "xie":
        df["icu_within_12h"] = (df["icu_intime"] - df["ed_outtime"]) <= pd.Timedelta(hours=12)
    else:
        origin = df[icu_clock]
        df["icu_within_12h"] = ((df["icu_intime"] >= origin) & (df["icu_intime"] <= origin + pd.Timedelta(hours=12)))
    df["icu_within_12h"] = df["icu_within_12h"].fillna(False)
    # Source: nliulab/mimic4ed-benchmark @091ed6f, Benchmark_scripts/helpers.py,
    # add_inhospital_mortality: patients.dod non-null and admissions.dischtime >= dod.
    if death_definition == "xie":
        df["in_hospital_death"] = df["dod"].notna() & df["dischtime"].ge(df["dod"])
    else:
        df["in_hospital_death"] = df["hospital_expire_flag"].eq(1)
    df["critical_outcome"] = df["icu_within_12h"] | df["in_hospital_death"]
    df["hospitalization"] = df["hadm_id"].notna()
    # Compute reattendance on all ED visits before any ESI exclusions.
    ordered = df.sort_values(["subject_id", "intime", "stay_id"]).copy()
    next_in = ordered.groupby("subject_id")["intime"].shift(-1)
    # Source: nliulab/mimic4ed-benchmark @091ed6f, Benchmark_scripts/helpers.py,
    # generate_future_ed_visits: next ED intime minus current ED outtime <= 72 h.
    ordered["reattendance_72h"] = next_in.notna() & ((next_in - ordered["outtime"]) <= pd.Timedelta(hours=72))
    # Insurance: nearest admission record to this ED visit; no admissions => Unknown.
    insurance_records = admissions[["subject_id", "admittime", "insurance"]].dropna(subset=["subject_id", "admittime"])
    if len(insurance_records):
        nearest = []
        for _, stay in ordered[["subject_id", "intime"]].iterrows():
            options = insurance_records[insurance_records.subject_id.eq(stay.subject_id)]
            if options.empty or pd.isna(stay.intime):
                nearest.append("Unknown")
            else:
                idx = (options.admittime - stay.intime).abs().idxmin()
                nearest.append(options.loc[idx, "insurance"] if pd.notna(options.loc[idx, "insurance"]) else "Unknown")
        ordered["insurance"] = nearest
    else:
        ordered["insurance"] = "Unknown"
    df = ordered
    # Adults only in every analysis (G5 decision 1); missing ESI handling varies.
    df = df[pd.to_numeric(df["age"], errors="coerce").ge(18)].copy()
    if not include_missing_esi:
        df = df[pd.to_numeric(df["acuity"], errors="coerce").between(1, 5)].copy()
    else:
        df["acuity"] = pd.to_numeric(df["acuity"], errors="coerce").where(
            pd.to_numeric(df["acuity"], errors="coerce").between(1, 5), 6)
    if first_visit:
        df = df.sort_values(["subject_id", "intime", "stay_id"]).drop_duplicates("subject_id", keep="first")
    assert len(df) <= len(ed)
    return df.reset_index(drop=True)
