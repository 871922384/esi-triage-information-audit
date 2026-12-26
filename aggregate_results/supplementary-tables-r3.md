# ESI information audit — supplementary tables (r3)

### Supplementary Table S1. Effect of the benchmark vital-sign rules (all MIMIC-IV-ED triage records)

| Vital sign | Records | Missing or non-numeric before rules | Set missing as implausible | Truncated to valid low | Truncated to valid high |
|---|---|---|---|---|---|
| Temperature | 425,087 | 23,415 | 488 | 29 | 0 |
| Heart rate | 425,087 | 17,090 | <10 | 0 | 0 |
| Respiratory rate | 425,087 | 20,353 | <10 | 0 | 0 |
| SpO2 | 425,087 | 20,596 | 41 | 0 | <10 |
| Systolic BP | 425,087 | 18,291 | 16 | 0 | 0 |
| Diastolic BP | 425,087 | 19,091 | 395 | 0 | 0 |
| Pain score | 425,087 | 27,031 | 11,205 | 0 | 0 |

Rules reproduced from the MIMIC-IV-ED benchmark code (Xie et al., 2022; nliulab/mimic4ed-benchmark @091ed6f): pain converted with convert_str_to_float (first integer, e.g. '7.5' → 7; ranges averaged), temperature converted from °F to °C, then values outside the outlier bounds set missing and values outside the valid range truncated. Temperatures recorded in °C fall below the outlier bound after conversion and are set missing; pain scores above 10 are set missing; of the 11,205 pain values set missing, 10,921 were the recorded value 13. Counted over all triage records before cohort restriction; counts <10 suppressed.

### Supplementary Table S2. Bootstrap bias and standard errors (MIMIC-IV-ED)

| Analysis | Outcome | Quantity | Estimate | 95% CI (percentile) | Bootstrap mean | Bias | SE | B |
|---|---|---|---|---|---|---|---|---|
| Main (fixed predictions) | Critical outcome | I(ESI;Y) | 0.06379 | 0.06234 to 0.06535 | 0.06383 | +0.00004 | 0.00076 | 1000 |
| Main (fixed predictions) | Critical outcome | I(Q*5;Y) | 0.08724 | 0.08566 to 0.08931 | 0.08739 | +0.00016 | 0.00093 | 1000 |
| Main (fixed predictions) | Critical outcome | I(R;Y) ceiling | 0.09233 | 0.09070 to 0.09447 | 0.09248 | +0.00016 | 0.00097 | 1000 |
| Main (fixed predictions) | Critical outcome | U | 0.19595 | 0.19217 to 0.19984 | 0.19602 | +0.00007 | 0.00195 | 1000 |
| Main (fixed predictions) | Critical outcome | Allocation loss | 0.02345 | 0.02220 to 0.02506 | 0.02356 | +0.00012 | 0.00071 | 1000 |
| Main (fixed predictions) | Critical outcome | Capacity loss | 0.00509 | 0.00480 to 0.00538 | 0.00509 | +0.00000 | 0.00015 | 1000 |
| Main (fixed predictions) | Hospital admission | I(ESI;Y) | 0.13097 | 0.12898 to 0.13301 | 0.13094 | -0.00003 | 0.00105 | 1000 |
| Main (fixed predictions) | Hospital admission | I(Q*5;Y) | 0.18511 | 0.18273 to 0.18788 | 0.18534 | +0.00023 | 0.00136 | 1000 |
| Main (fixed predictions) | Hospital admission | I(R;Y) ceiling | 0.19562 | 0.19327 to 0.19848 | 0.19589 | +0.00027 | 0.00136 | 1000 |
| Main (fixed predictions) | Hospital admission | U | 0.13124 | 0.12922 to 0.13329 | 0.13122 | -0.00003 | 0.00105 | 1000 |
| Main (fixed predictions) | Hospital admission | Allocation loss | 0.05414 | 0.05153 to 0.05744 | 0.05440 | +0.00025 | 0.00144 | 1000 |
| Main (fixed predictions) | Hospital admission | Capacity loss | 0.01051 | 0.01006 to 0.01101 | 0.01055 | +0.00005 | 0.00024 | 1000 |
| Main (fixed predictions) | 72-h ED reattendance | I(ESI;Y) | 0.00162 | 0.00137 to 0.00194 | 0.00164 | +0.00002 | 0.00015 | 1000 |
| Main (fixed predictions) | 72-h ED reattendance | I(Q*5;Y) | 0.00657 | 0.00521 to 0.00840 | 0.00665 | +0.00008 | 0.00082 | 1000 |
| Main (fixed predictions) | 72-h ED reattendance | I(R;Y) ceiling | 0.00712 | 0.00570 to 0.00908 | 0.00725 | +0.00013 | 0.00088 | 1000 |
| Main (fixed predictions) | 72-h ED reattendance | U | 0.00728 | 0.00620 to 0.00861 | 0.00736 | +0.00008 | 0.00062 | 1000 |
| Main (fixed predictions) | 72-h ED reattendance | Allocation loss | 0.00495 | 0.00369 to 0.00664 | 0.00501 | +0.00006 | 0.00075 | 1000 |
| Main (fixed predictions) | 72-h ED reattendance | Capacity loss | 0.00055 | 0.00047 to 0.00077 | 0.00060 | +0.00006 | 0.00008 | 1000 |
| Refitting bootstrap | Critical outcome | I(ESI;Y) | 0.06379 | 0.06238 to 0.06539 | 0.06380 | +0.00001 | 0.00078 | 200 |
| Refitting bootstrap | Critical outcome | I(Q*5;Y) | 0.08724 | 0.08925 to 0.09265 | 0.09083 | +0.00359 | 0.00094 | 200 |
| Refitting bootstrap | Critical outcome | I(R;Y) ceiling | 0.09233 | 0.09444 to 0.09790 | 0.09608 | +0.00375 | 0.00097 | 200 |
| Refitting bootstrap | Critical outcome | U | 0.19595 | 0.19267 to 0.19937 | 0.19593 | -0.00002 | 0.00189 | 200 |
| Refitting bootstrap | Critical outcome | Allocation loss | 0.02345 | 0.02560 to 0.02841 | 0.02703 | +0.00358 | 0.00073 | 200 |
| Refitting bootstrap | Critical outcome | Capacity loss | 0.00509 | 0.00493 to 0.00553 | 0.00525 | +0.00016 | 0.00016 | 200 |

Bias = bootstrap mean − estimate. Partition-optimised quantities (ceiling, Q*5, capacity loss) show upward bootstrap bias because the partition is re-optimised in every resample; in the refitting bootstrap, duplicated patients may appear in both training and test folds. Bias and SE for all nine analyses are in r3-items-bootstrap-bias-se.csv.

### Supplementary Table S3. ESI information by recorded race category

| Outcome | Recorded race | Analysis group | Visits, n | Prevalence | U | I(ESI;Y), bits |
|---|---|---|---|---|---|---|
| Critical outcome | AMERICAN INDIAN/ALASKA NATIVE | Other | 1,019 | 5.59% | 0.193 | 0.0601 |
| Critical outcome | ASIAN | Asian | 7,215 | 4.44% | 0.222 | 0.0582 |
| Critical outcome | ASIAN - ASIAN INDIAN | Asian | 1,549 | 4.07% | 0.215 | 0.0527 |
| Critical outcome | ASIAN - CHINESE | Asian | 7,271 | 5.28% | 0.187 | 0.0558 |
| Critical outcome | ASIAN - KOREAN | Asian | 774 | 3.49% | 0.129 | 0.0281 |
| Critical outcome | ASIAN - SOUTH EAST ASIAN | Asian | 1,512 | 8.40% | 0.183 | 0.0763 |
| Critical outcome | BLACK/AFRICAN | Black | 4,837 | 3.31% | 0.166 | 0.0349 |
| Critical outcome | BLACK/AFRICAN AMERICAN | Black | 76,100 | 3.90% | 0.189 | 0.0448 |
| Critical outcome | BLACK/CAPE VERDEAN | Black | 7,586 | 3.12% | 0.266 | 0.0533 |
| Critical outcome | BLACK/CARIBBEAN ISLAND | Black | 3,625 | 5.49% | 0.198 | 0.0608 |
| Critical outcome | HISPANIC OR LATINO | Hispanic/Latino | 3,069 | 2.80% | 0.178 | 0.0329 |
| Critical outcome | HISPANIC/LATINO - CENTRAL AMERICAN | Hispanic/Latino | 780 | 2.95% | 0.183 | 0.0351 |
| Critical outcome | HISPANIC/LATINO - COLUMBIAN | Hispanic/Latino | 1,296 | 2.47% | 0.188 | 0.0313 |
| Critical outcome | HISPANIC/LATINO - CUBAN | Hispanic/Latino | 779 | 3.21% | 0.150 | 0.0308 |
| Critical outcome | HISPANIC/LATINO - DOMINICAN | Hispanic/Latino | 8,258 | 2.77% | 0.196 | 0.0358 |
| Critical outcome | HISPANIC/LATINO - GUATEMALAN | Hispanic/Latino | 2,319 | 3.41% | 0.115 | 0.0246 |
| Critical outcome | HISPANIC/LATINO - HONDURAN | Hispanic/Latino | 995 | 2.81% | 0.238 | 0.0441 |
| Critical outcome | HISPANIC/LATINO - MEXICAN | Hispanic/Latino | 1,251 | 2.88% | 0.125 | 0.0235 |
| Critical outcome | HISPANIC/LATINO - PUERTO RICAN | Hispanic/Latino | 13,911 | 2.89% | 0.154 | 0.0291 |
| Critical outcome | HISPANIC/LATINO - SALVADORAN | Hispanic/Latino | 1,482 | 3.58% | 0.218 | 0.0486 |
| Critical outcome | MULTIPLE RACE/ETHNICITY | Other | 272 | <10 | 0.174 | 0.0365 |
| Critical outcome | NATIVE HAWAIIAN OR OTHER PACIFIC ISLANDER | Other | 488 | 11.27% | 0.265 | 0.1346 |
| Critical outcome | OTHER | Other | 20,348 | 3.99% | 0.216 | 0.0523 |
| Critical outcome | PATIENT DECLINED TO ANSWER | Unknown | 599 | 6.18% | 0.325 | 0.1086 |
| Critical outcome | PORTUGUESE | Other | 1,427 | 8.90% | 0.161 | 0.0697 |
| Critical outcome | SOUTH AMERICAN | Other | 1,055 | 2.37% | 0.261 | 0.0423 |
| Critical outcome | UNABLE TO OBTAIN | Unknown | 136 | 38.24% | 0.330 | 0.3167 |
| Critical outcome | UNKNOWN | Unknown | 5,439 | 34.90% | 0.353 | 0.3297 |
| Critical outcome | WHITE | White | 224,936 | 6.80% | 0.169 | 0.0607 |
| Critical outcome | WHITE - BRAZILIAN | White | 1,466 | 3.27% | 0.179 | 0.0373 |
| Critical outcome | WHITE - EASTERN EUROPEAN | White | 1,297 | 5.09% | 0.142 | 0.0411 |
| Critical outcome | WHITE - OTHER EUROPEAN | White | 8,916 | 5.83% | 0.165 | 0.0528 |
| Critical outcome | WHITE - RUSSIAN | White | 6,018 | 6.83% | 0.182 | 0.0653 |
| Hospital admission | AMERICAN INDIAN/ALASKA NATIVE | Other | 1,019 | 52.01% | 0.144 | 0.1438 |
| Hospital admission | ASIAN | Asian | 7,215 | 34.73% | 0.165 | 0.1540 |
| Hospital admission | ASIAN - ASIAN INDIAN | Asian | 1,549 | 37.83% | 0.124 | 0.1184 |
| Hospital admission | ASIAN - CHINESE | Asian | 7,271 | 41.09% | 0.153 | 0.1492 |
| Hospital admission | ASIAN - KOREAN | Asian | 774 | 33.07% | 0.145 | 0.1326 |
| Hospital admission | ASIAN - SOUTH EAST ASIAN | Asian | 1,512 | 52.12% | 0.150 | 0.1497 |
| Hospital admission | BLACK/AFRICAN | Black | 4,837 | 36.99% | 0.131 | 0.1247 |
| Hospital admission | BLACK/AFRICAN AMERICAN | Black | 76,100 | 40.06% | 0.132 | 0.1280 |
| Hospital admission | BLACK/CAPE VERDEAN | Black | 7,586 | 31.03% | 0.149 | 0.1333 |
| Hospital admission | BLACK/CARIBBEAN ISLAND | Black | 3,625 | 43.86% | 0.126 | 0.1250 |
| Hospital admission | HISPANIC OR LATINO | Hispanic/Latino | 3,069 | 36.49% | 0.116 | 0.1098 |
| Hospital admission | HISPANIC/LATINO - CENTRAL AMERICAN | Hispanic/Latino | 780 | 34.49% | 0.140 | 0.1305 |
| Hospital admission | HISPANIC/LATINO - COLUMBIAN | Hispanic/Latino | 1,296 | 30.63% | 0.112 | 0.1000 |
| Hospital admission | HISPANIC/LATINO - CUBAN | Hispanic/Latino | 779 | 41.46% | 0.111 | 0.1085 |
| Hospital admission | HISPANIC/LATINO - DOMINICAN | Hispanic/Latino | 8,258 | 31.35% | 0.140 | 0.1256 |
| Hospital admission | HISPANIC/LATINO - GUATEMALAN | Hispanic/Latino | 2,319 | 34.33% | 0.120 | 0.1117 |
| Hospital admission | HISPANIC/LATINO - HONDURAN | Hispanic/Latino | 995 | 36.48% | 0.103 | 0.0971 |
| Hospital admission | HISPANIC/LATINO - MEXICAN | Hispanic/Latino | 1,251 | 35.17% | 0.122 | 0.1142 |
| Hospital admission | HISPANIC/LATINO - PUERTO RICAN | Hispanic/Latino | 13,911 | 36.91% | 0.122 | 0.1155 |
| Hospital admission | HISPANIC/LATINO - SALVADORAN | Hispanic/Latino | 1,482 | 37.65% | 0.143 | 0.1367 |
| Hospital admission | MULTIPLE RACE/ETHNICITY | Other | 272 | 31.99% | 0.160 | 0.1450 |
| Hospital admission | NATIVE HAWAIIAN OR OTHER PACIFIC ISLANDER | Other | 488 | 50.00% | 0.160 | 0.1602 |
| Hospital admission | OTHER | Other | 20,348 | 37.26% | 0.157 | 0.1491 |
| Hospital admission | PATIENT DECLINED TO ANSWER | Unknown | 599 | 41.07% | 0.139 | 0.1362 |
| Hospital admission | PORTUGUESE | Other | 1,427 | 61.88% | 0.097 | 0.0926 |
| Hospital admission | SOUTH AMERICAN | Other | 1,055 | 28.72% | 0.126 | 0.1088 |
| Hospital admission | UNABLE TO OBTAIN | Unknown | 136 | 72.06% | 0.218 | 0.1860 |
| Hospital admission | UNKNOWN | Unknown | 5,439 | 60.45% | 0.337 | 0.3258 |
| Hospital admission | WHITE | White | 224,936 | 53.37% | 0.115 | 0.1146 |
| Hospital admission | WHITE - BRAZILIAN | White | 1,466 | 33.02% | 0.123 | 0.1126 |
| Hospital admission | WHITE - EASTERN EUROPEAN | White | 1,297 | 51.35% | 0.102 | 0.1016 |
| Hospital admission | WHITE - OTHER EUROPEAN | White | 8,916 | 51.68% | 0.098 | 0.0982 |
| Hospital admission | WHITE - RUSSIAN | White | 6,018 | 56.46% | 0.110 | 0.1087 |
| 72-h ED reattendance | AMERICAN INDIAN/ALASKA NATIVE | Other | 1,019 | 1.96% | 0.086 | 0.0119 |
| 72-h ED reattendance | ASIAN | Asian | 7,215 | 3.02% | 0.009 | 0.0017 |
| 72-h ED reattendance | ASIAN - ASIAN INDIAN | Asian | 1,549 | 3.29% | 0.024 | 0.0050 |
| 72-h ED reattendance | ASIAN - CHINESE | Asian | 7,271 | 3.27% | 0.007 | 0.0014 |
| 72-h ED reattendance | ASIAN - KOREAN | Asian | 774 | 3.23% | 0.043 | 0.0089 |
| 72-h ED reattendance | ASIAN - SOUTH EAST ASIAN | Asian | 1,512 | 2.25% | 0.043 | 0.0067 |
| 72-h ED reattendance | BLACK/AFRICAN | Black | 4,837 | 4.94% | 0.007 | 0.0019 |
| 72-h ED reattendance | BLACK/AFRICAN AMERICAN | Black | 76,100 | 4.89% | 0.007 | 0.0019 |
| 72-h ED reattendance | BLACK/CAPE VERDEAN | Black | 7,586 | 3.44% | 0.005 | 0.0011 |
| 72-h ED reattendance | BLACK/CARIBBEAN ISLAND | Black | 3,625 | 2.46% | 0.002 | 0.0004 |
| 72-h ED reattendance | HISPANIC OR LATINO | Hispanic/Latino | 3,069 | 5.67% | 0.002 | 0.0006 |
| 72-h ED reattendance | HISPANIC/LATINO - CENTRAL AMERICAN | Hispanic/Latino | 780 | 3.85% | 0.019 | 0.0044 |
| 72-h ED reattendance | HISPANIC/LATINO - COLUMBIAN | Hispanic/Latino | 1,296 | 2.70% | 0.004 | 0.0007 |
| 72-h ED reattendance | HISPANIC/LATINO - CUBAN | Hispanic/Latino | 779 | 5.39% | 0.031 | 0.0093 |
| 72-h ED reattendance | HISPANIC/LATINO - DOMINICAN | Hispanic/Latino | 8,258 | 3.73% | 0.003 | 0.0008 |
| 72-h ED reattendance | HISPANIC/LATINO - GUATEMALAN | Hispanic/Latino | 2,319 | 3.23% | 0.005 | 0.0010 |
| 72-h ED reattendance | HISPANIC/LATINO - HONDURAN | Hispanic/Latino | 995 | 5.83% | 0.027 | 0.0087 |
| 72-h ED reattendance | HISPANIC/LATINO - MEXICAN | Hispanic/Latino | 1,251 | 3.52% | 0.010 | 0.0021 |
| 72-h ED reattendance | HISPANIC/LATINO - PUERTO RICAN | Hispanic/Latino | 13,911 | 4.00% | 0.004 | 0.0009 |
| 72-h ED reattendance | HISPANIC/LATINO - SALVADORAN | Hispanic/Latino | 1,482 | 1.96% | 0.016 | 0.0022 |
| 72-h ED reattendance | MULTIPLE RACE/ETHNICITY | Other | 272 | 4.04% | 0.061 | 0.0149 |
| 72-h ED reattendance | NATIVE HAWAIIAN OR OTHER PACIFIC ISLANDER | Other | 488 | 3.28% | 0.036 | 0.0075 |
| 72-h ED reattendance | OTHER | Other | 20,348 | 2.65% | 0.003 | 0.0006 |
| 72-h ED reattendance | PATIENT DECLINED TO ANSWER | Unknown | 599 | <10 | 0.226 | 0.0157 |
| 72-h ED reattendance | PORTUGUESE | Other | 1,427 | 3.50% | 0.025 | 0.0055 |
| 72-h ED reattendance | SOUTH AMERICAN | Other | 1,055 | 3.03% | 0.013 | 0.0026 |
| 72-h ED reattendance | UNABLE TO OBTAIN | Unknown | 136 | <10 | 0.188 | 0.0118 |
| 72-h ED reattendance | UNKNOWN | Unknown | 5,439 | 0.50% | 0.029 | 0.0013 |
| 72-h ED reattendance | WHITE | White | 224,936 | 3.37% | 0.008 | 0.0017 |
| 72-h ED reattendance | WHITE - BRAZILIAN | White | 1,466 | 2.66% | 0.006 | 0.0011 |
| 72-h ED reattendance | WHITE - EASTERN EUROPEAN | White | 1,297 | 1.85% | 0.058 | 0.0076 |
| 72-h ED reattendance | WHITE - OTHER EUROPEAN | White | 8,916 | 2.86% | 0.005 | 0.0010 |
| 72-h ED reattendance | WHITE - RUSSIAN | White | 6,018 | 2.51% | 0.006 | 0.0010 |

Descriptive; no tests. Mapping from recorded categories to analysis groups was fixed before the r2/r3 runs.
