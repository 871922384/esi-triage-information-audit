import sys
from pathlib import Path
import pandas as pd
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from esi_info.cohort import build_cohort
from esi_info.preprocessing import add_age, encode_chief_complaints, preprocess_vitals, VITALS_VALID_RANGE, COMPLAINT_DICT


def _write(df, root, table, folder):
    d = root / folder
    d.mkdir(parents=True, exist_ok=True)
    df.to_csv(d / f"{table}.csv", index=False)


def test_multiple_icu_stays_do_not_duplicate_ed_and_missing_esi_still_counts_reattendance(tmp_path):
    ed = pd.DataFrame({"subject_id":[1,1,1], "stay_id":[10,11,12], "hadm_id":[100,101,None],
      "intime":["2020-01-01 00:00","2020-01-02 00:00","2020-01-03 00:00"],
      "outtime":["2020-01-01 04:00","2020-01-02 04:00","2020-01-03 04:00"],
      "gender":["F"]*3,"race":["A"]*3,"arrival_transport":["AMB"]*3})
    tri = pd.DataFrame({"subject_id":[1,1,1],"stay_id":[10,11,12],"acuity":[2,None,3],"temperature":[37]*3,"heartrate":[80]*3,"resprate":[18]*3,"o2sat":[98]*3,"sbp":[120]*3,"dbp":[70]*3,"pain":[0]*3,"chiefcomplaint":["x"]*3})
    admissions = pd.DataFrame({"subject_id":[1,1],"hadm_id":[100,101],"admittime":["2020-01-01","2020-01-02"],"dischtime":["2020-01-01 08:00","2020-01-02 08:00"],"deathtime":[None,None],"hospital_expire_flag":[0,0],"insurance":["X","X"],"race":["A","A"]})
    icu = pd.DataFrame({"subject_id":[1,1,1],"hadm_id":[100,100,101],"intime":["2020-01-01 03:00","2020-01-01 05:00","2020-01-02 03:00"]})
    patients = pd.DataFrame({"subject_id":[1],"anchor_age":[50],"anchor_year_group":["2011-2013"],"anchor_year":[2010]})
    _write(ed,tmp_path,"edstays","ed"); _write(tri,tmp_path,"triage","ed")
    _write(admissions,tmp_path,"admissions","hosp"); _write(icu,tmp_path,"icustays","icu"); _write(patients,tmp_path,"patients","hosp")
    all_rows = build_cohort(tmp_path, include_missing_esi=True)
    assert len(all_rows) == len(ed)
    assert all_rows.loc[all_rows.stay_id == 10, "icu_intime"].iloc[0] == pd.Timestamp("2020-01-01 03:00")
    assert bool(all_rows.loc[all_rows.stay_id == 11, "reattendance_72h"].iloc[0])
    filtered = build_cohort(tmp_path)
    assert len(filtered) == 2
    assert bool(filtered.loc[filtered.stay_id == 10, "reattendance_72h"].iloc[0])


def test_xie_death_72h_reattendance_and_nearest_insurance(tmp_path):
    ed = pd.DataFrame({"subject_id":[1,1,2], "stay_id":[10,11,20], "hadm_id":[100,101,None],
      "intime":["2020-01-01 00:00","2020-01-02 00:00","2020-01-01 00:00"],
      "outtime":["2020-01-01 04:00","2020-01-02 04:00","2020-01-01 04:00"],
      "gender":["F"]*3,"race":["A"]*3,"arrival_transport":["AMB"]*3})
    tri = pd.DataFrame({"subject_id":[1,1,2],"stay_id":[10,11,20],"acuity":[2,3,4],"temperature":[37]*3,"heartrate":[80]*3,"resprate":[18]*3,"o2sat":[98]*3,"sbp":[120]*3,"dbp":[70]*3,"pain":[0]*3,"chiefcomplaint":["x"]*3})
    admissions = pd.DataFrame({"subject_id":[1,1],"hadm_id":[100,101],"admittime":["2019-12-31","2020-01-02"],
      "dischtime":["2020-01-03 00:00","2020-01-04"],"deathtime":[None,None],"hospital_expire_flag":[1,0],"insurance":["Old","New"],"race":["A","A"]})
    icu = pd.DataFrame({"subject_id":[1,1],"hadm_id":[100,101],"intime":["2020-01-01 03:00","2020-01-02 03:00"]})
    patients = pd.DataFrame({"subject_id":[1,2],"anchor_age":[50,40],"anchor_year_group":["2011-2013"]*2,
      "anchor_year":[2010,2010],"dod":["2020-01-03","2020-01-01"]})
    for frame, table, folder in [(ed,"edstays","ed"),(tri,"triage","ed"),(admissions,"admissions","hosp"),(icu,"icustays","icu"),(patients,"patients","hosp")]:
        _write(frame,tmp_path,table,folder)
    result = build_cohort(tmp_path, include_missing_esi=True)
    assert bool(result.loc[result.stay_id == 10, "in_hospital_death"].iloc[0])
    # Xie requires dischtime >= dod; the later dod is excluded even when hospital_expire_flag is 1.
    assert not bool(result.loc[result.stay_id == 11, "in_hospital_death"].iloc[0])
    assert result.loc[result.stay_id == 10, "insurance"].iloc[0] == "Old"
    assert result.loc[result.stay_id == 11, "insurance"].iloc[0] == "New"
    assert result.loc[result.stay_id == 20, "insurance"].iloc[0] == "Unknown"
    assert bool(result.loc[result.stay_id == 10, "reattendance_72h"].iloc[0])
    assert not bool(result.loc[result.stay_id == 11, "reattendance_72h"].iloc[0])


def test_xie_add_age_exact_formula():
    frame = pd.DataFrame({"intime": ["2020-12-31", "2018-01-01"],
                          "anchor_year": [2010, 2010], "anchor_age": [30, 70]})
    assert add_age(frame)["age"].tolist() == [40, 78]


def test_xie_chief_complaint_regex_categories():
    frame = encode_chief_complaints(pd.DataFrame({"chiefcomplaint": ["ABD PAIN and dizzy", "vomiting", None]}))
    assert len(COMPLAINT_DICT) == 10
    assert bool(frame.loc[0, "chiefcom_abdominal_pain"])
    assert bool(frame.loc[0, "chiefcom_dizziness"])
    assert bool(frame.loc[1, "chiefcom_nausea_vomiting"])
    assert not frame.loc[2, list(COMPLAINT_DICT)].to_numpy().any()


def test_xie_vital_thresholds_and_temperature_conversion_order():
    frame = pd.DataFrame({"triage_temperature": [98.6, 110.0, 120.0],
                          "triage_heartrate": [-1, 360, 400],
                          "triage_o2sat": [101, 120, 151],
                          "triage_pain": [11, 10, None]})
    clean = preprocess_vitals(frame)
    assert np.isclose(clean.loc[0, "triage_temperature"], 37.0)
    # 110 F => 43.33 C is valid; 120 F => 48.89 C is an outlier and becomes missing.
    assert np.isclose(clean.loc[1, "triage_temperature"], (110 - 32) * 5 / 9)
    assert pd.isna(clean.loc[2, "triage_temperature"])
    assert pd.isna(clean.loc[0, "triage_heartrate"])
    assert clean.loc[1, "triage_heartrate"] == VITALS_VALID_RANGE["heartrate"]["valid_high"]
    assert pd.isna(clean.loc[2, "triage_heartrate"])
    assert clean.loc[0, "triage_o2sat"] == 100
    assert pd.isna(clean.loc[2, "triage_o2sat"])
    assert pd.isna(clean.loc[0, "triage_pain"])
    assert clean.loc[1, "triage_pain"] == 10
