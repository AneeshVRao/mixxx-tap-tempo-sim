# Real tapping data

6 sessions. Errors in BPM. Estimates are taken after every tap from tap 5 on (when Mixxx first shows a BPM).
Irregular = intervals outside 0.5 to 1.5 x the true period (missed beats, double taps); for sessions with unknown true BPM the median interval is used instead.
0 of 6 sessions have unknown true BPM (tap_live.py without --bpm): they are in the lag-1 analysis only, not in the error tables.

## Lag-1 autocorrelation of intervals

Grid model (independent error per beat) predicts about -0.5; interval model (errors accumulate) predicts about 0. Computed within segments: an interval over 2000 ms is a reset (as in Mixxx), and an irregular interval (outside 0.5 to 1.5 x the true period, or x the segment's median interval when the BPM is unknown) is dropped. Intervals on either side of a split are never paired. Splits = resets + irregular intervals dropped. The estimators do not use these splits.

Not locked = final estimate more than 5% away from the true BPM for every estimator (the tapper did not lock on to the beat).

| session | true BPM | taps | irregular | interval SD (ms, regular only) | not locked | lag-1 splits | lag-1 |
|---|---|---|---|---|---|---|---|
| aneesh_120_30.csv | 120 | 30 | 0 | 31.9 | no | 0 | -0.118 |
| aneesh_140_31.csv | 140 | 31 | 0 | 19.1 | no | 0 | -0.289 |
| aneesh_90_30.csv | 90 | 30 | 1 | 46.6 | no | 1 | -0.293 |
| rahul_120_30.csv | 120 | 30 | 0 | 36.3 | no | 0 | -0.424 |
| rahul_140_30.csv | 140 | 30 | 0 | 20.0 | no | 0 | -0.153 |
| rahul_90_30.csv | 90 | 30 | 0 | 26.0 | no | 0 | -0.011 |

- Pooled lag-1 (all sessions, n = 6): mean -0.215, bootstrap 95% CI [-0.315, -0.106]
- Pooled lag-1 (excluding not-locked sessions, n = 6): mean -0.215, bootstrap 95% CI [-0.314, -0.105]
- Pooled lag-1 (sessions with no irregular intervals, n = 5): mean -0.199, bootstrap 95% CI [-0.336, -0.082]

## RMS error of the estimate shown after each tap (tap 5 to the end)

Known true BPM only (6 sessions).

| session | mixxx_iqm | first_last | truncated_mean | least_squares | robust_least_squares | robust_mean |
|---|---|---|---|---|---|---|
| aneesh_120_30.csv | 4.274 | 3.827 | 4.223 | 3.967 | 3.968 | 3.827 |
| aneesh_140_31.csv | 0.837 | 0.684 | 0.690 | 0.814 | 0.814 | 0.684 |
| aneesh_90_30.csv | 0.939 | 0.970 | 0.988 | 1.234 | 1.234 | 0.970 |
| rahul_120_30.csv | 2.191 | 1.220 | 1.386 | 1.272 | 1.272 | 1.220 |
| rahul_140_30.csv | 1.796 | 1.966 | 1.934 | 1.571 | 1.571 | 1.966 |
| rahul_90_30.csv | 1.069 | 0.747 | 0.757 | 0.928 | 0.928 | 0.747 |
| **pooled, all sessions** | 2.199 | 1.913 | 2.062 | 1.951 | 1.951 | 1.913 |
| **pooled, excluding not-locked sessions** | 2.199 | 1.913 | 2.062 | 1.951 | 1.951 | 1.913 |
| **pooled, sessions with no irregular intervals** | 2.364 | 2.044 | 2.208 | 2.060 | 2.060 | 2.044 |

## Signed error of the final estimate (all taps)

| session | mixxx_iqm | first_last | truncated_mean | least_squares | robust_least_squares | robust_mean |
|---|---|---|---|---|---|---|
| aneesh_120_30.csv | +1.490 | +0.711 | +1.245 | -0.038 | -0.185 | +0.711 |
| aneesh_140_31.csv | -0.276 | -0.100 | -0.412 | +0.253 | +0.253 | -0.100 |
| aneesh_90_30.csv | +0.409 | +0.853 | +0.852 | +1.277 | +1.277 | +0.853 |
| rahul_120_30.csv | +0.533 | -0.442 | +0.262 | -1.060 | -1.060 | -0.442 |
| rahul_140_30.csv | +0.364 | +0.126 | +0.445 | +0.660 | +0.660 | +0.126 |
| rahul_90_30.csv | -0.363 | +0.242 | +0.182 | +0.154 | +0.154 | +0.242 |
