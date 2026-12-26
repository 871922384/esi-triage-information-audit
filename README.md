# Outcome information of Emergency Severity Index triage: analysis code and aggregate results

This repository contains the frozen analysis code and aggregate result tables for the study
"How much outcome information does Emergency Severity Index triage carry? An information-theoretic audit".

## Data access

No row-level patient data are included. The primary data are available to credentialed users:

- MIMIC-IV version 3.1: https://physionet.org/content/mimiciv/3.1/
- MIMIC-IV-ED version 2.2: https://physionet.org/content/mimic-iv-ed/2.2/ (doi:10.13026/5ntk-km72)
- NHAMCS emergency department public-use files and documentation, 2016-2022:
  https://ftp.cdc.gov/pub/Health_Statistics/NCHS/Dataset_Documentation/NHAMCS/ and
  https://www.cdc.gov/nchs/ahcd/index.htm

The authors cannot share row-level MIMIC-IV or MIMIC-IV-ED data. The NHAMCS files are public-use data.

## Code layout

- `code/esi_info/`: analysis package (`cohort.py`, `preprocessing.py`, `information.py`,
  `analysis.py`, `oos.py`, `nhamcs.py`, `supplement.py`)
- `tests/`: unit tests for information measures, dynamic programming, cross-fitting, and NHAMCS handling
- `aggregate_results/`: aggregate tables and aggregate bootstrap/out-of-sample outputs
- `environment/requirements.lock.txt`: exact Python package versions used for the frozen run

## Software

Python 3.13, NumPy 2.5.4, pandas 3.1.1, SciPy 1.18.1 and scikit-learn 1.9.1.
