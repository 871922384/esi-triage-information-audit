# ESI information audit — main tables (r3, NHAMCS r3)

Source runs: MIMIC-IV-ED 2.2 + MIMIC-IV 3.1, run esi-t3-20261113-r3; NHAMCS run nhamcs-ext-20261113-r3. Aggregate results only; counts <10 suppressed.

### Table 1. Cohort characteristics overall and by ESI level (MIMIC-IV-ED, adult visits)

| Characteristic | Overall | ESI 1 | ESI 2 | ESI 3 | ESI 4 | ESI 5 |
|---|---|---|---|---|---|---|
| Visits, n | 418,025 | 24,014 | 139,390 | 225,024 | 28,497 | 1,100 |
| Age, years, median (IQR) | 53 (35–69) | 62 (45–76) | 60 (43–74) | 51 (33–65) | 37 (26–54) | 36 (25–53) |
|   Age 18–44 | 153,182 (36.6%) | 5,799 (24.1%) | 37,183 (26.7%) | 92,138 (40.9%) | 17,356 (60.9%) | 706 (64.2%) |
|   Age 45–64 | 133,958 (32.0%) | 7,271 (30.3%) | 44,908 (32.2%) | 73,562 (32.7%) | 7,941 (27.9%) | 276 (25.1%) |
|   Age 65–79 | 81,154 (19.4%) | 6,137 (25.6%) | 34,247 (24.6%) | 38,130 (16.9%) | 2,539 (8.9%) | 101 (9.2%) |
|   Age 80+ | 49,731 (11.9%) | 4,807 (20.0%) | 23,052 (16.5%) | 21,194 (9.4%) | 661 (2.3%) | 17 (1.5%) |
| Female | 226,962 (54.3%) | 12,042 (50.1%) | 70,572 (50.6%) | 128,739 (57.2%) | 15,085 (52.9%) | 524 (47.6%) |
|   Race/ethnicity: White | 242,633 (58.0%) | 15,108 (62.9%) | 90,028 (64.6%) | 124,398 (55.3%) | 12,600 (44.2%) | 499 (45.4%) |
|   Race/ethnicity: Black | 92,148 (22.0%) | 3,815 (15.9%) | 25,703 (18.4%) | 53,888 (23.9%) | 8,431 (29.6%) | 311 (28.3%) |
|   Race/ethnicity: Hispanic/Latino | 34,140 (8.2%) | 1,246 (5.2%) | 8,898 (6.4%) | 20,869 (9.3%) | 3,032 (10.6%) | 95 (8.6%) |
|   Race/ethnicity: Asian | 18,321 (4.4%) | 880 (3.7%) | 5,462 (3.9%) | 10,103 (4.5%) | 1,800 (6.3%) | 76 (6.9%) |
|   Race/ethnicity: Other | 24,609 (5.9%) | 1,230 (5.1%) | 7,309 (5.2%) | 13,681 (6.1%) | 2,296 (8.1%) | 93 (8.5%) |
|   Race/ethnicity: Unknown | 6,174 (1.5%) | 1,735 (7.2%) | 1,990 (1.4%) | 2,085 (0.9%) | 338 (1.2%) | 26 (2.4%) |
|   Arrival: Ambulance | 150,401 (36.0%) | 12,551 (52.3%) | 69,026 (49.5%) | 66,069 (29.4%) | 2,697 (9.5%) | 58 (5.3%) |
|   Arrival: Walk-in | 251,420 (60.1%) | 8,127 (33.8%) | 65,468 (47.0%) | 152,191 (67.6%) | 24,718 (86.7%) | 916 (83.3%) |
|   Arrival: Helicopter | 535 (0.1%) | 330 (1.4%) | 191 (0.1%) | 14 (0.0%) | — | — |
|   Arrival: Other | 1,257 (0.3%) | 61 (0.3%) | 462 (0.3%) | 625 (0.3%) | 105 (0.4%) | <10 |
|   Arrival: Unknown | 14,412 (3.4%) | 2,945 (12.3%) | 4,243 (3.0%) | 6,125 (2.7%) | 977 (3.4%) | 122 (11.1%) |
|   Insurance: Medicare | 131,892 (31.6%) | 10,842 (45.1%) | 57,957 (41.6%) | 59,946 (26.6%) | 3,027 (10.6%) | 120 (10.9%) |
|   Insurance: Medicaid | 78,404 (18.8%) | 3,855 (16.1%) | 25,889 (18.6%) | 44,140 (19.6%) | 4,366 (15.3%) | 154 (14.0%) |
|   Insurance: Private | 92,716 (22.2%) | 5,795 (24.1%) | 33,702 (24.2%) | 49,116 (21.8%) | 3,980 (14.0%) | 123 (11.2%) |
|   Insurance: Other | 8,427 (2.0%) | 597 (2.5%) | 2,952 (2.1%) | 4,441 (2.0%) | 419 (1.5%) | 18 (1.6%) |
|   Insurance: Unknown | 106,586 (25.5%) | 2,925 (12.2%) | 18,890 (13.6%) | 67,381 (29.9%) | 16,705 (58.6%) | 685 (62.3%) |
| Temperature, °C, median (IQR) | 36.7 (36.4–37.0) | 36.7 (36.4–37.1) | 36.7 (36.4–37.0) | 36.7 (36.4–37.0) | 36.7 (36.4–36.9) | 36.6 (36.4–36.8) |
| Heart rate, /min, median (IQR) | 84 (72–96) | 92 (74–126) | 84 (72–97) | 83 (73–95) | 81 (72–91) | 80 (71–90) |
| Respiratory rate, /min, median (IQR) | 18 (16–18) | 18 (16–20) | 18 (16–18) | 18 (16–18) | 16 (16–18) | 16 (16–18) |
| SpO2, %, median (IQR) | 99 (97–100) | 98 (96–100) | 99 (97–100) | 99 (98–100) | 100 (98–100) | 100 (98–100) |
| Systolic BP, mm Hg, median (IQR) | 133 (120–148) | 129 (107–148) | 133 (119–150) | 133 (120–148) | 132 (121–144) | 130 (120–142) |
| Diastolic BP, mm Hg, median (IQR) | 77 (68–87) | 74 (61–87) | 77 (67–87) | 78 (69–87) | 78 (70–87) | 77 (70–85) |
| Pain score, 0–10, median (IQR) | 4 (0–8) | 0 (0–6) | 1 (0–7) | 5 (0–8) | 5 (1–8) | 0 (0–4) |
| Critical outcome | 24,882 (5.95%) | 8,428 (35.10%) | 13,424 (9.63%) | 3,019 (1.34%) | 11 (0.04%) | <10 |
| Hospital admission | 197,799 (47.32%) | 18,950 (78.91%) | 96,363 (69.13%) | 81,099 (36.04%) | 1,349 (4.73%) | 38 (3.45%) |
| 72-h ED reattendance | 14,971 (3.58%) | 449 (1.87%) | 3,717 (2.67%) | 9,676 (4.30%) | 1,076 (3.78%) | 53 (4.82%) |

Cohort flow: 425,087 ED visits (205,504 patients) → age ≥18 years 425,011 → valid ESI 1–5 418,025 visits (201,214 patients); excluded for missing ESI 6,986, invalid non-missing ESI <10.
Vital signs processed as in the MIMIC-IV-ED benchmark (Xie et al., 2022): Fahrenheit-to-Celsius conversion, then removal of implausible values and truncation to the valid range. Counts <10 are suppressed.
IQR, interquartile range; ESI, Emergency Severity Index.

### Table 2a. Distribution of ESI levels and outcome rates

| ESI level | Visits, n (%) | Critical outcome, n (%) | Hospital admission, n (%) | 72-h ED reattendance, n (%) |
|---|---|---|---|---|
| 1 | 24,014 (5.7%) | 8,428 (35.10%) | 18,950 (78.91%) | 449 (1.87%) |
| 2 | 139,390 (33.3%) | 13,424 (9.63%) | 96,363 (69.13%) | 3,717 (2.67%) |
| 3 | 225,024 (53.8%) | 3,019 (1.34%) | 81,099 (36.04%) | 9,676 (4.30%) |
| 4 | 28,497 (6.8%) | 11 (0.04%) | 1,349 (4.73%) | 1,076 (3.78%) |
| 5 | 1,100 (0.3%) | <10 | 38 (3.45%) | 53 (4.82%) |

Counts <10 are suppressed.

### Table 2b. Information carried by ESI about each outcome

| Outcome | Prevalence | H(Y), bits | H(ESI), bits | I(ESI;Y), bits (95% CI) | Miller–Madow I(ESI;Y), bits | U (95% CI) |
|---|---|---|---|---|---|---|
| Critical outcome | 5.95% | 0.3255 | 1.5328 | 0.0638 (0.0623 to 0.0654) | 0.0638 | 0.196 (0.192 to 0.200) |
| Hospital admission | 47.32% | 0.9979 | 1.5328 | 0.1310 (0.1290 to 0.1330) | 0.1310 | 0.131 (0.129 to 0.133) |
| 72-h ED reattendance | 3.58% | 0.2228 | 1.5328 | 0.0016 (0.0014 to 0.0019) | 0.0016 | 0.007 (0.006 to 0.009) |

U = I(ESI;Y)/H(Y), the proportion of outcome uncertainty removed by knowing the ESI level. 95% CIs from 1000 patient-cluster bootstrap resamples (percentile). The uncorrected plug-in estimate is the confirmatory estimator; Miller–Madow is shown for comparison.

### Table 3. Information ceiling and decomposition of the information lost by ESI

| Outcome | I(R;Y) ceiling, bits | I(Q*₅;Y), bits | I(ESI;Y)/I(R;Y) | Capacity loss, bits (% of ceiling) | Allocation loss, bits (% of ceiling) |
|---|---|---|---|---|---|
| Critical outcome | 0.0923 (0.0907 to 0.0945) | 0.0872 (0.0857 to 0.0893) | 69.1% (67.8 to 70.3) | 0.00509 (0.00480 to 0.00538); 5.5% (5.2 to 5.8) | 0.0234 (0.0222 to 0.0251); 25.4% (24.1 to 26.8) |
| Hospital admission | 0.1956 (0.1933 to 0.1985) | 0.1851 (0.1827 to 0.1879) | 67.0% (65.6 to 68.0) | 0.0105 (0.0101 to 0.0110); 5.4% (5.1 to 5.6) | 0.0541 (0.0515 to 0.0574); 27.7% (26.6 to 29.0) |
| 72-h ED reattendance | 0.00712 (0.00570 to 0.00908) | 0.00657 (0.00521 to 0.00840) | 22.8% (18.3 to 27.7) | 0.00055 (0.00047 to 0.00077); 7.7% (7.0 to 9.6) | 0.00495 (0.00369 to 0.00664); 69.5% (63.4 to 73.8) |

R: cross-fitted (5-fold) gradient-boosting risk from triage-time information (age, sex, arrival mode, vital signs, pain, chief-complaint categories). Ceiling I(R;Y): mutual information of the optimal ordered 20-level partition of R on 200 equal-frequency atoms. Q*₅: optimal ordered 5-level partition on the same atoms. Capacity loss = I(R;Y) − I(Q*₅;Y); allocation loss = I(Q*₅;Y) − I(ESI;Y); the two sum to I(R;Y) − I(ESI;Y).
Pre-specified thresholds: allocation loss ≥10% of I(R;Y) is of practical importance.
95% CIs: patient-cluster bootstrap with fixed cross-fitted predictions (1000 resamples, percentile). Because the partition is re-optimised in each resample, bootstrap distributions of the ceiling and capacity loss are shifted upward; bootstrap bias and SE are given in Supplementary Table S2.

### Table 4a. Information of the optimal k-level partition of triage-time risk, I(Q*ₖ;Y), bits

| Outcome | I(ESI;Y) | k=2 | k=3 | k=4 | k=5 | k=6 | k=7 | k=8 | k=9 | k=10 |
|---|---|---|---|---|---|---|---|---|---|---|
| Critical outcome | 0.0638 | 0.0610 | 0.0784 | 0.0844 | 0.0872 | 0.0890 | 0.0899 | 0.0905 | 0.0910 | 0.0914 |
| Hospital admission | 0.1310 | 0.1367 | 0.1666 | 0.1776 | 0.1851 | 0.1880 | 0.1901 | 0.1917 | 0.1926 | 0.1933 |
| 72-h ED reattendance | 0.0016 | 0.0043 | 0.0057 | 0.0062 | 0.0066 | 0.0067 | 0.0068 | 0.0069 | 0.0069 | 0.0070 |

Optimal ordered partitions of the cross-fitted risk R on 200 atoms.

### Table 4b. Information lost by merging adjacent ESI levels

| Outcome | Merged levels | ΔI, bits (95% CI) | ΔI as % of I(ESI;Y) (95% CI) |
|---|---|---|---|
| Critical outcome | 1+2 | 0.01571 (0.01503 to 0.01650) | 24.63% (23.79% to 25.52%) |
| Critical outcome | 2+3 | 0.02356 (0.02275 to 0.02439) | 36.94% (35.88% to 38.03%) |
| Critical outcome | 3+4 | 0.00108 (0.00100 to 0.00117) | 1.70% (1.55% to 1.85%) |
| Critical outcome | 4+5 | 1.4e-06 (6.4e-07 to 2.2e-06) | 2.3e-03% (1.0e-03% to 3.5e-03%) |
| Hospital admission | 1+2 | 0.00172 (0.00151 to 0.00194) | 1.31% (1.16% to 1.48%) |
| Hospital admission | 2+3 | 0.06638 (0.06485 to 0.06786) | 50.68% (49.92% to 51.34%) |
| Hospital admission | 3+4 | 0.02549 (0.02477 to 0.02623) | 19.46% (18.91% to 20.05%) |
| Hospital admission | 4+5 | 7.3e-06 (7.4e-08 to 2.6e-05) | 5.6e-03% (5.7e-05% to 0.02%) |
| 72-h ED reattendance | 1+2 | 9.8e-05 (5.1e-05 to 0.00016) | 6.04% (3.17% to 9.79%) |
| 72-h ED reattendance | 2+3 | 0.00117 (0.00095 to 0.00142) | 72.08% (65.78% to 77.58%) |
| 72-h ED reattendance | 3+4 | 3.0e-05 (1.9e-06 to 8.2e-05) | 1.88% (0.10% to 5.03%) |
| 72-h ED reattendance | 4+5 | 5.0e-06 (5.7e-09 to 3.9e-05) | 0.31% (3.7e-04% to 2.26%) |

ΔI = I(ESI;Y) − I(merged ESI;Y). Pre-specified: merging levels 4 and 5 is negligible if the upper 95% confidence limit of ΔI is below 5% of I(ESI;Y); this held for all three outcomes. Because mutual information weights each level by its share of visits, a negligible loss for a rare level (ESI 5, 0.3% of visits) means merging costs little information, not that the two levels are clinically indistinguishable.

### Table 4c. Residual triage-time risk information within ESI levels

| Outcome | ESI level | Visits, n | I(R;Y | ESI), bits (95% CI) |
|---|---|---|---|
| Critical outcome | 1 | 24,014 | 0.1944 (0.1864 to 0.2029) |
| Critical outcome | 2 | 139,390 | 0.0672 (0.0648 to 0.0696) |
| Critical outcome | 3 (pre-specified) | 225,024 | 0.0112 (0.0104 to 0.0121) |
| Critical outcome | 4 | 28,497 | 0.0008 (0.0005 to 0.0014) |
| Critical outcome | 5 | 1,100 | Not estimated (<10 events) |
| Hospital admission | 1 | 24,014 | 0.1259 (0.1195 to 0.1343) |
| Hospital admission | 2 | 139,390 | 0.0931 (0.0903 to 0.0965) |
| Hospital admission | 3 (pre-specified) | 225,024 | 0.1311 (0.1283 to 0.1343) |
| Hospital admission | 4 | 28,497 | 0.0427 (0.0374 to 0.0491) |
| Hospital admission | 5 | 1,100 | 0.0390 (0.0319 to 0.0765) |
| 72-h ED reattendance | 1 | 24,014 | 0.0033 (0.0028 to 0.0053) |
| 72-h ED reattendance | 2 | 139,390 | 0.0044 (0.0036 to 0.0055) |
| 72-h ED reattendance | 3 (pre-specified) | 225,024 | 0.0074 (0.0055 to 0.0099) |
| 72-h ED reattendance | 4 | 28,497 | 0.0088 (0.0054 to 0.0161) |
| 72-h ED reattendance | 5 | 1,100 | 0.0373 (0.0229 to 0.1040) |

Plug-in mutual information between the outcome and 20 within-level equal-frequency bins of R. ESI 3 is pre-specified; other levels are exploratory.

### Table 5a. ESI information (uncertainty coefficient U) by patient group

| Outcome | Attribute | Stratum | Visits, n | Prevalence | U (95% CI) | Difference from reference (95% CI) | Within ±10% of reference U |
|---|---|---|---|---|---|---|---|
| Critical outcome | Race/ethnicity | Asian | 18,321 | 5.03% | 0.200 (0.182 to 0.218) | +0.030 (0.012 to 0.049) | No |
| Critical outcome | Race/ethnicity | Black | 92,148 | 3.87% | 0.193 (0.184 to 0.203) | +0.024 (0.014 to 0.034) | No |
| Critical outcome | Race/ethnicity | Hispanic/Latino | 34,140 | 2.91% | 0.166 (0.149 to 0.183) | -0.003 (-0.020 to 0.015) | No |
| Critical outcome | Race/ethnicity | Other | 24,609 | 4.41% | 0.215 (0.198 to 0.231) | +0.046 (0.028 to 0.063) | No |
| Critical outcome | Race/ethnicity | Unknown | 6,174 | 32.18% | 0.361 (0.341 to 0.381) | +0.191 (0.172 to 0.211) | No |
| Critical outcome | Race/ethnicity | White (ref) | 242,633 | 6.73% | 0.169 (0.165 to 0.174) | — | — |
| Critical outcome | Sex | F (ref) | 226,962 | 5.08% | 0.198 (0.193 to 0.204) | — | — |
| Critical outcome | Sex | M | 191,063 | 6.98% | 0.192 (0.187 to 0.197) | -0.006 (-0.014 to 0.001) | Yes |
| Critical outcome | Age group | 18-44 (ref) | 153,182 | 2.15% | 0.199 (0.189 to 0.208) | — | — |
| Critical outcome | Age group | 45-64 | 133,958 | 5.72% | 0.188 (0.182 to 0.195) | -0.010 (-0.022 to 0.002) | No |
| Critical outcome | Age group | 65-79 | 81,154 | 9.51% | 0.170 (0.164 to 0.177) | -0.029 (-0.040 to -0.017) | No |
| Critical outcome | Age group | 80+ | 49,731 | 12.47% | 0.152 (0.145 to 0.160) | -0.046 (-0.058 to -0.034) | No |
| Critical outcome | Insurance | Medicaid | 78,404 | 5.37% | 0.187 (0.178 to 0.196) | +0.024 (0.013 to 0.035) | No |
| Critical outcome | Insurance | Medicare (ref) | 131,892 | 10.76% | 0.163 (0.158 to 0.168) | — | — |
| Critical outcome | Insurance | Other | 8,427 | 8.01% | 0.191 (0.168 to 0.214) | +0.028 (0.004 to 0.052) | No |
| Critical outcome | Insurance | Private | 92,716 | 5.87% | 0.168 (0.161 to 0.175) | +0.005 (-0.004 to 0.014) | Yes |
| Critical outcome | Insurance | Unknown | 106,586 | 0.34% | 0.277 (0.253 to 0.303) | +0.115 (0.090 to 0.141) | No |
| Hospital admission | Race/ethnicity | Asian | 18,321 | 38.88% | 0.155 (0.146 to 0.165) | +0.041 (0.031 to 0.051) | No |
| Hospital admission | Race/ethnicity | Black | 92,148 | 39.30% | 0.133 (0.128 to 0.139) | +0.019 (0.013 to 0.025) | No |
| Hospital admission | Race/ethnicity | Hispanic/Latino | 34,140 | 35.12% | 0.124 (0.116 to 0.132) | +0.010 (0.002 to 0.019) | No |
| Hospital admission | Race/ethnicity | Other | 24,609 | 39.13% | 0.154 (0.145 to 0.163) | +0.040 (0.031 to 0.049) | No |
| Hospital admission | Race/ethnicity | Unknown | 6,174 | 58.83% | 0.318 (0.299 to 0.339) | +0.203 (0.184 to 0.225) | No |
| Hospital admission | Race/ethnicity | White (ref) | 242,633 | 53.25% | 0.114 (0.112 to 0.117) | — | — |
| Hospital admission | Sex | F (ref) | 226,962 | 44.16% | 0.122 (0.119 to 0.124) | — | — |
| Hospital admission | Sex | M | 191,063 | 51.06% | 0.141 (0.137 to 0.144) | +0.019 (0.014 to 0.023) | No |
| Hospital admission | Age group | 18-44 (ref) | 153,182 | 28.68% | 0.128 (0.125 to 0.132) | — | — |
| Hospital admission | Age group | 45-64 | 133,958 | 49.39% | 0.107 (0.103 to 0.111) | -0.021 (-0.026 to -0.016) | No |
| Hospital admission | Age group | 65-79 | 81,154 | 63.16% | 0.103 (0.098 to 0.107) | -0.025 (-0.031 to -0.020) | No |
| Hospital admission | Age group | 80+ | 49,731 | 73.30% | 0.078 (0.074 to 0.084) | -0.050 (-0.055 to -0.043) | No |
| Hospital admission | Insurance | Medicaid | 78,404 | 52.93% | 0.111 (0.106 to 0.116) | +0.011 (0.005 to 0.018) | No |
| Hospital admission | Insurance | Medicare (ref) | 131,892 | 70.49% | 0.100 (0.096 to 0.103) | — | — |
| Hospital admission | Insurance | Other | 8,427 | 60.69% | 0.113 (0.098 to 0.129) | +0.013 (-0.002 to 0.030) | No |
| Hospital admission | Insurance | Private | 92,716 | 59.06% | 0.100 (0.096 to 0.103) | +0.000 (-0.005 to 0.006) | Yes |
| Hospital admission | Insurance | Unknown | 106,586 | 3.25% | 0.094 (0.088 to 0.102) | -0.005 (-0.013 to 0.003) | No |
| 72-h ED reattendance | Race/ethnicity | Asian | 18,321 | 3.09% | 0.007 (0.004 to 0.014) | -0.000 (-0.004 to 0.006) | No |
| 72-h ED reattendance | Race/ethnicity | Black | 92,148 | 4.68% | 0.006 (0.004 to 0.008) | -0.001 (-0.004 to 0.001) | No |
| 72-h ED reattendance | Race/ethnicity | Hispanic/Latino | 34,140 | 3.96% | 0.002 (0.001 to 0.005) | -0.005 (-0.007 to -0.002) | No |
| 72-h ED reattendance | Race/ethnicity | Other | 24,609 | 2.72% | 0.004 (0.002 to 0.009) | -0.003 (-0.006 to 0.001) | No |
| 72-h ED reattendance | Race/ethnicity | Unknown | 6,174 | 0.53% | 0.027 (0.008 to 0.073) | +0.020 (0.000 to 0.066) | No |
| 72-h ED reattendance | Race/ethnicity | White (ref) | 242,633 | 3.31% | 0.007 (0.006 to 0.010) | — | — |
| 72-h ED reattendance | Sex | F (ref) | 226,962 | 3.07% | 0.005 (0.004 to 0.007) | — | — |
| 72-h ED reattendance | Sex | M | 191,063 | 4.19% | 0.011 (0.009 to 0.013) | +0.005 (0.003 to 0.008) | No |
| 72-h ED reattendance | Age group | 18-44 (ref) | 153,182 | 3.67% | 0.002 (0.001 to 0.003) | — | — |
| 72-h ED reattendance | Age group | 45-64 | 133,958 | 4.38% | 0.007 (0.005 to 0.010) | +0.005 (0.003 to 0.008) | No |
| 72-h ED reattendance | Age group | 65-79 | 81,154 | 2.95% | 0.019 (0.014 to 0.025) | +0.017 (0.012 to 0.023) | No |
| 72-h ED reattendance | Age group | 80+ | 49,731 | 2.20% | 0.015 (0.011 to 0.020) | +0.013 (0.008 to 0.018) | No |
| 72-h ED reattendance | Insurance | Medicaid | 78,404 | 6.21% | 0.010 (0.007 to 0.013) | -0.009 (-0.017 to -0.003) | No |
| 72-h ED reattendance | Insurance | Medicare (ref) | 131,892 | 3.31% | 0.018 (0.014 to 0.026) | — | — |
| 72-h ED reattendance | Insurance | Other | 8,427 | 3.77% | 0.015 (0.005 to 0.035) | -0.003 (-0.016 to 0.017) | No |
| 72-h ED reattendance | Insurance | Private | 92,716 | 3.11% | 0.008 (0.006 to 0.010) | -0.011 (-0.019 to -0.005) | No |
| 72-h ED reattendance | Insurance | Unknown | 106,586 | 2.38% | 0.001 (0.001 to 0.002) | -0.017 (-0.025 to -0.012) | No |

Reference = largest stratum of each attribute. Differences and 95% CIs from 1000 patient-cluster bootstrap resamples. Information parity for an attribute requires every non-reference difference CI to lie within ±10% of the reference U. U depends on outcome prevalence and case mix; group differences describe how much outcome uncertainty ESI removes in each group and are not by themselves evidence of biased triage. Detailed race categories are in Supplementary Table S3.

### Table 5b. Heterogeneity tests across patient groups

| Outcome | Attribute | Reference | Wald χ² (df) | P | Holm-adjusted P | Information parity |
|---|---|---|---|---|---|---|
| Critical outcome | Race/ethnicity | White | 397.3 (5) | <0.001 | <0.001 | No |
| Critical outcome | Sex | F | 2.8 (1) | 0.095 | 0.095 | Yes |
| Critical outcome | Age group | 18-44 | 75.6 (3) | <0.001 | <0.001 | No |
| Critical outcome | Insurance | Medicare | 93.3 (4) | <0.001 | <0.001 | No |
| Hospital admission | Race/ethnicity | White | 510.5 (5) | <0.001 | <0.001 | No |
| Hospital admission | Sex | F | 67.8 (1) | <0.001 | <0.001 | No |
| Hospital admission | Age group | 18-44 | 283.3 (3) | <0.001 | <0.001 | No |
| Hospital admission | Insurance | Medicare | 20.4 (4) | <0.001 | <0.001 | No |
| 72-h ED reattendance | Race/ethnicity | White | 15.8 (5) | 0.008 | 0.008 | No |
| 72-h ED reattendance | Sex | F | 15.4 (1) | <0.001 | <0.001 | No |
| 72-h ED reattendance | Age group | 18-44 | 59.5 (3) | <0.001 | <0.001 | No |
| 72-h ED reattendance | Insurance | Medicare | 78.6 (4) | <0.001 | <0.001 | No |

Wald test of all non-reference differences (bootstrap covariance); Holm correction across the four attributes within each outcome.

### Table 6a. Sensitivity analyses

| Analysis | Outcome | n | I(ESI;Y), bits | U | I(R;Y), bits | I(ESI;Y)/I(R;Y) | Capacity loss, % of ceiling | Allocation loss, % of ceiling | Allocation loss, bits (95% CI) |
|---|---|---|---|---|---|---|---|---|---|
| Main analysis | Critical outcome | 418,025 | 0.0638 | 0.196 | 0.0923 | 69.1% | 5.5% | 25.4% | 0.0234 (0.0222 to 0.0251) |
| Main analysis | Hospital admission | 418,025 | 0.1310 | 0.131 | 0.1956 | 67.0% | 5.4% | 27.7% | 0.0541 (0.0515 to 0.0574) |
| Main analysis | 72-h ED reattendance | 418,025 | 0.0016 | 0.007 | 0.0071 | 22.8% | 7.7% | 69.5% | 0.00495 (0.00369 to 0.00664) |
| Logistic regression risk model | Critical outcome | 418,025 | 0.0638 | 0.196 | 0.0807 | 79.1% | 5.0% | 15.9% | 0.0128 (0.0114 to 0.0143) |
| Logistic regression risk model | Hospital admission | 418,025 | 0.1310 | 0.131 | 0.1744 | 75.1% | 5.3% | 19.6% | 0.0343 (0.0316 to 0.0374) |
| Logistic regression risk model | 72-h ED reattendance | 418,025 | 0.0016 | 0.007 | 0.0035 | 46.4% | 7.2% | 46.3% | 0.00162 (0.00111 to 0.00223) |
| Death = hospital_expire_flag | Critical outcome | 418,025 | 0.0637 | 0.196 | 0.0922 | 69.1% | 5.6% | 25.3% | 0.0233 (0.0221 to 0.0249) |
| Death = hospital_expire_flag | Hospital admission | 418,025 | 0.1310 | 0.131 | 0.1956 | 67.0% | 5.4% | 27.7% | 0.0541 (0.0515 to 0.0574) |
| Death = hospital_expire_flag | 72-h ED reattendance | 418,025 | 0.0016 | 0.007 | 0.0071 | 22.8% | 7.7% | 69.5% | 0.00495 (0.00369 to 0.00664) |
| Missing ESI as sixth category | Critical outcome | 425,011 | 0.0779 | 0.221 | 0.1062 | 73.3% | 3.1% | 23.6% | 0.0250 (0.0238 to 0.0267) |
| Missing ESI as sixth category | Hospital admission | 425,011 | 0.1323 | 0.133 | 0.1959 | 67.5% | 3.9% | 28.6% | 0.0560 (0.0534 to 0.0589) |
| Missing ESI as sixth category | 72-h ED reattendance | 425,011 | 0.0016 | 0.007 | 0.0069 | 23.7% | 5.1% | 71.1% | 0.00490 (0.00370 to 0.00666) |
| First visit per patient | Critical outcome | 201,214 | 0.0747 | 0.218 | 0.1086 | 68.7% | 5.0% | 26.2% | 0.0285 (0.0270 to 0.0308) |
| First visit per patient | Hospital admission | 201,214 | 0.1461 | 0.148 | 0.2207 | 66.2% | 5.0% | 28.8% | 0.0635 (0.0604 to 0.0672) |
| First visit per patient | 72-h ED reattendance | 201,214 | 0.0009 | 0.006 | 0.0027 | 33.4% | 8.2% | 58.4% | 0.00158 (0.00125 to 0.00203) |
| ICU window from ED arrival | Critical outcome | 418,025 | 0.0631 | 0.204 | 0.0901 | 70.0% | 5.6% | 24.4% | 0.0220 (0.0208 to 0.0237) |
| ICU window from ED arrival | Hospital admission | 418,025 | 0.1310 | 0.131 | 0.1956 | 67.0% | 5.4% | 27.7% | 0.0541 (0.0515 to 0.0574) |
| ICU window from ED arrival | 72-h ED reattendance | 418,025 | 0.0016 | 0.007 | 0.0071 | 22.8% | 7.7% | 69.5% | 0.00495 (0.00369 to 0.00664) |
| Bootstrap with model refitting (200) | Critical outcome | 418,025 | 0.0638 | 0.196 | 0.0923 | 69.1% | 5.5% | 25.4% | 0.0234 (0.0256 to 0.0284) |

Percentages are point estimates relative to each analysis's own ceiling; bootstrap CIs for the ratios of the main analysis are in Table 3. Risk-bin settings (10, 50) change only the plug-in fairness column and reproduce the main analysis exactly; the 10- and 20-bin plug-in and 500-atom ceilings are shown in Table 6c. In the refitting bootstrap, duplicated patients can fall in both training and test folds, so its interval is shifted upward relative to the point estimate; it is reported as a sensitivity analysis only.

### Table 6b. ESI information by approximate period (patients.anchor_year_group)

| Outcome | anchor_year_group | Visits, n | Prevalence (95% CI) | I(ESI;Y), bits (95% CI) | U (95% CI) |
|---|---|---|---|---|---|
| Critical outcome | 2008–2010 | 120,570 | 5.01% (4.84 to 5.20) | 0.0486 (0.0461 to 0.0511) | 0.169 (0.162 to 0.177) |
| Critical outcome | 2011–2013 | 115,152 | 5.37% (5.21 to 5.54) | 0.0575 (0.0548 to 0.0603) | 0.190 (0.183 to 0.198) |
| Critical outcome | 2014–2016 | 105,868 | 6.05% (5.89 to 6.22) | 0.0665 (0.0640 to 0.0693) | 0.202 (0.195 to 0.209) |
| Critical outcome | 2017–2019 | 76,435 | 8.18% (8.00 to 8.40) | 0.0931 (0.0897 to 0.0969) | 0.228 (0.220 to 0.235) |
| Hospital admission | 2008–2010 | 120,570 | 49.14% (48.55 to 49.71) | 0.1118 (0.1077 to 0.1161) | 0.112 (0.108 to 0.116) |
| Hospital admission | 2011–2013 | 115,152 | 46.73% (46.24 to 47.20) | 0.1333 (0.1294 to 0.1368) | 0.134 (0.130 to 0.137) |
| Hospital admission | 2014–2016 | 105,868 | 46.35% (45.93 to 46.79) | 0.1386 (0.1348 to 0.1423) | 0.139 (0.135 to 0.143) |
| Hospital admission | 2017–2019 | 76,435 | 46.67% (46.27 to 47.07) | 0.1512 (0.1470 to 0.1554) | 0.152 (0.147 to 0.156) |
| 72-h ED reattendance | 2008–2010 | 120,570 | 4.92% (4.49 to 5.36) | 0.0019 (0.0014 to 0.0027) | 0.007 (0.005 to 0.009) |
| 72-h ED reattendance | 2011–2013 | 115,152 | 3.48% (3.25 to 3.76) | 0.0015 (0.0011 to 0.0021) | 0.007 (0.005 to 0.009) |
| 72-h ED reattendance | 2014–2016 | 105,868 | 2.96% (2.72 to 3.22) | 0.0014 (0.0010 to 0.0023) | 0.007 (0.005 to 0.011) |
| 72-h ED reattendance | 2017–2019 | 76,435 | 2.48% (2.36 to 2.61) | 0.0011 (0.0007 to 0.0016) | 0.007 (0.004 to 0.009) |

Descriptive only; anchor_year_group is assigned per patient and is approximate, so no trend test was performed.

### Table 6c. Estimators of the triage-time information ceiling I(R;Y), bits

| Outcome | Risk model | Ross kNN, k=3 | k=5 | k=10 | DP 20 levels / 200 atoms | DP 20 / 500 atoms | Equal-frequency 20 bins | Equal-frequency 10 bins |
|---|---|---|---|---|---|---|---|---|
| Critical outcome | GB | 0.0240 | 0.0260 | 0.0377 | 0.0923 | 0.0924 | 0.0877 | 0.0802 |
| Critical outcome | LR | 0.0532 | 0.0739 | 0.0814 | — | — | — | — |
| Hospital admission | GB | 0.1557 | 0.1657 | 0.1813 | 0.1956 | 0.1957 | 0.1950 | 0.1919 |
| Hospital admission | LR | 0.1589 | 0.1714 | 0.1753 | — | — | — | — |
| 72-h ED reattendance | GB | 0.0000 | 0.0000 | 0.0000 | 0.0071 | 0.0072 | 0.0067 | 0.0062 |
| 72-h ED reattendance | LR | 0.0015 | 0.0033 | 0.0033 | — | — | — | — |

The binned and DP estimators agree closely (critical outcome 0.080–0.092 bits). The Ross (2014) kNN estimator is unstable here: it depends strongly on k and is near zero for the gradient-boosting risk, whose predictions take a limited number of tied values (an ensemble of 50 trees), a setting where kNN estimators are biased towards zero. It is reported as pre-specified but not used for inference.

### Table 7a. External validation in NHAMCS (survey-weighted) compared with MIMIC-IV-ED

| Quantity | NHAMCS Critical outcome | NHAMCS Hospital admission | MIMIC Critical outcome | MIMIC Hospital admission |
|---|---|---|---|---|
| Weighted prevalence | 2.48% | 13.54% | 5.95% | 47.32% |
| I(ESI;Y), bits | 0.0229 (0.0189 to 0.0273) | 0.0629 (0.0547 to 0.0730) | 0.0638 (0.0623 to 0.0654) | 0.1310 (0.1290 to 0.1330) |
| U | 0.137 (0.117 to 0.163) | 0.110 (0.097 to 0.125) | 0.196 (0.192 to 0.200) | 0.131 (0.129 to 0.133) |
| I(R;Y) ceiling, bits | 0.0334 (0.0306 to 0.0391) | 0.1113 (0.1001 to 0.1258) | 0.0923 (0.0907 to 0.0945) | 0.1956 (0.1933 to 0.1985) |
| I(ESI;Y)/I(R;Y) | 0.686 (0.543 to 0.788) | 0.565 (0.495 to 0.625) | 0.691 (0.678 to 0.703) | 0.670 (0.656 to 0.680) |
| Capacity loss, bits | 0.0019 (0.0021 to 0.0035) | 0.0058 (0.0050 to 0.0072) | 0.0051 (0.0048 to 0.0054) | 0.0105 (0.0101 to 0.0110) |
| Allocation loss, bits | 0.0086 (0.0043 to 0.0141) | 0.0426 (0.0341 to 0.0537) | 0.0234 (0.0222 to 0.0251) | 0.0541 (0.0515 to 0.0574) |
| Capacity / allocation loss, % of ceiling | 5.8% / 25.6% | 5.2% / 38.3% | 5.5% / 25.4% | 5.4% / 27.7% |

NHAMCS ED public-use files 2016–2022: 123,040 sampled visits; 96,539 adult; 66,047 adult visits with triage level 1–5 analysed (weighted 535 million visits). Adult visits without a valid triage level: 30,492 records (31.6% unweighted; 31.2% weighted).
Survey-weighted plug-in estimates (PATWT); 95% CIs from 1000 PSU bootstrap resamples (CPSUM within CSTRATM). Critical outcome in NHAMCS: death in the ED, admission to a critical-care unit, or in-hospital death (no 12-h ICU window available), so it is a conservative approximation. 72-h reattendance cannot be identified in NHAMCS.
For the NHAMCS critical-outcome capacity loss the point estimate lies below its percentile CI (bootstrap bias +0.0007 bits, SE 0.0004), reflecting upward bias of the re-optimised partition when events are few.
Vital signs cleaned with the same benchmark rules; no NHAMCS value fell outside the benchmark ranges after codebook missing codes were removed.

### Table 7b. NHAMCS sensitivity analyses

| Analysis | Years | Outcome | Records | Weighted prevalence | I(ESI;Y), bits (95% CI) | U (95% CI) |
|---|---|---|---|---|---|---|
| Complete-case | 2016-2022 | Critical outcome | 64,486 | 2.54% | 0.0240 (0.0198 to 0.0284) | 0.140 (0.121 to 0.167) |
| Complete-case | 2016-2022 | Hospital admission | 65,718 | 13.62% | 0.0632 (0.0549 to 0.0734) | 0.110 (0.097 to 0.125) |
| Excluding 2016 (pre-specified) | 2017-2022 | Critical outcome | 55,178 | 2.62% | 0.0227 (0.0184 to 0.0277) | 0.130 (0.109 to 0.159) |
| Excluding 2016 (pre-specified) | 2017-2022 | Hospital admission | 55,178 | 14.22% | 0.0663 (0.0579 to 0.0770) | 0.112 (0.100 to 0.128) |

2016 is retained in the pre-specified main range; NCHS notes under-reporting of observation-unit admissions in 2014–2016 and that about 7% of 2016 triage levels were converted from 3- or 4-level systems.

### Table 7c. NHAMCS adult visits with and without a valid triage level (descriptive)

| Group | Years | Records | Weighted visits | Critical outcome rate | Admission rate |
|---|---|---|---|---|---|
| ESI_1_5 | 2016-2022 | 66,047 | 535.2 M | 2.48% | 13.54% |
| ESI_1_5 | 2017-2022 | 55,178 | 455.1 M | 2.62% | 14.22% |
| missing_any | 2016-2022 | 30,492 | 243.2 M | 2.59% | 13.77% |
| missing_any | 2017-2022 | 26,119 | 209.8 M | 2.54% | 13.88% |
| missing_no_triage_reported(0) | 2016-2022 | 2,548 | 19.4 M | 2.01% | 11.13% |
| missing_no_triage_reported(0) | 2017-2022 | 2,241 | 16.6 M | 2.30% | 12.15% |
| missing_ESA_without_triage(7) | 2016-2022 | 4,520 | 33.2 M | 1.43% | 11.22% |
| missing_ESA_without_triage(7) | 2017-2022 | 3,707 | 28.8 M | 1.43% | 11.19% |
| missing_unknown(-8) | 2016-2022 | 19,932 | 158.3 M | 2.62% | 14.23% |
| missing_unknown(-8) | 2017-2022 | 17,166 | 135.4 M | 2.68% | 14.39% |
| missing_blank(-9) | 2016-2022 | 3,492 | 32.3 M | 3.99% | 15.72% |
| missing_blank(-9) | 2017-2022 | 3,005 | 29.0 M | 3.14% | 15.18% |

Descriptive comparison only; no inference.
