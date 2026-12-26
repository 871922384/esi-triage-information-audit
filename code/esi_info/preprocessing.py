"""Xie benchmark preprocessing helpers, reproduced for the local analysis pipeline."""
from __future__ import annotations

import re

import numpy as np
import pandas as pd


# Source: nliulab/mimic4ed-benchmark @091ed6f,
# Benchmark_scripts/extract_master_dataset.py complaint_dict (10 regex categories).
COMPLAINT_DICT = {
    "chiefcom_chest_pain": "chest pain",
    "chiefcom_abdominal_pain": "abdominal pain|abd pain",
    "chiefcom_headache": "headache|lightheaded",
    "chiefcom_shortness_of_breath": "breath",
    "chiefcom_back_pain": "back pain",
    "chiefcom_cough": "cough",
    "chiefcom_nausea_vomiting": "nausea|vomit",
    "chiefcom_fever_chills": "fever|chill",
    "chiefcom_syncope": "syncope",
    "chiefcom_dizziness": "dizz",
}

# Source: nliulab/mimic4ed-benchmark @091ed6f,
# Benchmark_scripts/data_general_processing.py, vitals_valid_range.
VITALS_VALID_RANGE = {
    "temperature": {"outlier_low": 14.2, "valid_low": 26, "valid_high": 45, "outlier_high": 47},
    "heartrate": {"outlier_low": 0, "valid_low": 0, "valid_high": 350, "outlier_high": 390},
    "resprate": {"outlier_low": 0, "valid_low": 0, "valid_high": 300, "outlier_high": 330},
    "o2sat": {"outlier_low": 0, "valid_low": 0, "valid_high": 100, "outlier_high": 150},
    "sbp": {"outlier_low": 0, "valid_low": 0, "valid_high": 375, "outlier_high": 375},
    "dbp": {"outlier_low": 0, "valid_low": 0, "valid_high": 375, "outlier_high": 375},
    "pain": {"outlier_low": 0, "valid_low": 0, "valid_high": 10, "outlier_high": 10},
    "acuity": {"outlier_low": 1, "valid_low": 1, "valid_high": 5, "outlier_high": 5},
}


def add_age(df: pd.DataFrame) -> pd.DataFrame:
    """Reproduce helpers.py:add_age (visit year - anchor year + anchor age)."""
    result = df.copy()
    # Source: Benchmark_scripts/helpers.py:add_age.
    visit_year = pd.to_datetime(result["intime"], errors="coerce").dt.year
    anchor_year = pd.to_numeric(result.get("anchor_year", pd.Series(np.nan, index=result.index)), errors="coerce")
    anchor_age = pd.to_numeric(result.get("anchor_age", pd.Series(np.nan, index=result.index)), errors="coerce")
    result["age"] = visit_year - anchor_year + anchor_age
    return result


def encode_chief_complaints(df: pd.DataFrame) -> pd.DataFrame:
    """Reproduce helpers.py:encode_chief_complaints using the source regexes."""
    result = df.copy()
    complaint = result["chiefcomplaint"].map(str)
    # Source: Benchmark_scripts/helpers.py:encode_chief_complaints; regexes from
    # Benchmark_scripts/extract_master_dataset.py:complaint_dict.
    for name, pattern in COMPLAINT_DICT.items():
        result[name] = complaint.map(lambda value: bool(re.search(pattern, value, re.IGNORECASE)))
    return result


def _outlier_removal_imputation(value, column_type: str):
    """Same bounds/branch order as helpers.py:outlier_removal_imputation."""
    if pd.isna(value):
        return np.nan
    bounds = VITALS_VALID_RANGE[column_type]
    if value < bounds["outlier_low"] or value > bounds["outlier_high"]:
        return np.nan
    if value < bounds["valid_low"]:
        return bounds["valid_low"]
    if value > bounds["valid_high"]:
        return bounds["valid_high"]
    return value


# Raw MIMIC-IV-ED triage names used by this cohort (Xie renames them to triage_<name>
# in helpers.py:read_triage_table; acuity is deliberately excluded here because ESI
# validity is filtered separately in cohort.build_cohort). Added 2026-11-13 per
# protocol specification §A: r1 matched only prefixed names, so
# these columns were neither converted nor cleaned.
RAW_VITALS = ("temperature", "heartrate", "resprate", "o2sat", "sbp", "dbp", "pain")


def convert_str_to_float(x):
    """Verbatim port of helpers.py:convert_str_to_float (Xie @091ed6f), used there for pain."""
    if isinstance(x, str):
        x_split = re.compile('[^a-zA-Z0-9-]').split(x.strip())
        if '-' in x_split[0]:
            x_split_dash = x_split[0].split('-')
            if len(x_split_dash) == 2 and x_split_dash[0].isnumeric() and x_split_dash[1].isnumeric():
                return (float(x_split_dash[0]) + float(x_split_dash[1])) / 2
            else:
                return np.nan
        else:
            if x_split[0].isnumeric():
                return float(x_split[0])
            else:
                return np.nan
    else:
        return x


def preprocess_raw_vitals(df: pd.DataFrame) -> pd.DataFrame:
    """Xie's triage vital processing applied to the raw (unprefixed) column names.

    Order as in Xie @091ed6f:
      1. helpers.py:read_triage_table: pain -> convert_str_to_float(...).astype(float);
      2. data_general_processing.py -> helpers.py:convert_temp_to_celcius ((F - 32) * 5/9);
      3. helpers.py:remove_outliers / outlier_removal_imputation with vitals_valid_range.
    Nothing else is added (no imputation here; median imputation stays inside the model folds).
    Non-numeric values in the six numeric vitals raise instead of being coerced silently.
    """
    result = df.copy()
    if "pain" in result:
        result["pain"] = result["pain"].apply(convert_str_to_float).astype(float)
    for column in RAW_VITALS:
        if column in result and column != "pain":
            result[column] = pd.to_numeric(result[column], errors="raise").astype(float)
    if "temperature" in result:
        result["temperature"] = result["temperature"] - 32
        result["temperature"] = result["temperature"] * (5 / 9)
    for column in RAW_VITALS:
        if column in result:
            result[column] = result[column].map(lambda value: _outlier_removal_imputation(value, column))
    return result


def preprocess_vitals(df: pd.DataFrame) -> pd.DataFrame:
    """Convert Fahrenheit temperatures, then reproduce Xie's outlier rules.

    Handles Xie's prefixed names (triage_temperature, ...) as before and, since r3,
    the raw names of RAW_VITALS via preprocess_raw_vitals."""
    result = preprocess_raw_vitals(df)
    for column in result.columns:
        parts = column.split("_")
        column_type = parts[1] if len(parts) > 1 else None
        if column_type == "temperature":
            # Source: Benchmark_scripts/helpers.py:convert_temp_to_celcius.
            result[column] = (pd.to_numeric(result[column], errors="coerce") - 32) * (5 / 9)
    for column in result.columns:
        parts = column.split("_")
        column_type = parts[1] if len(parts) > 1 else None
        if column_type in VITALS_VALID_RANGE:
            # Source: Benchmark_scripts/helpers.py:remove_outliers and
            # :outlier_removal_imputation; thresholds in data_general_processing.py.
            result[column] = result[column].map(lambda value: _outlier_removal_imputation(value, column_type))
    return result
