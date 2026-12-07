RMS / p95 absolute BPM error, grid model. n = 16 intended taps, 120 BPM, sigma = 20 ms, 10000 trials, seed 20261207.

| estimator | clean | late_tap | missed_beat | double_tap |
|---|---|---|---|---|
| mixxx_iqm | 0.843 / 1.635 | 0.983 / 1.948 | 1.244 / 2.438 | 1.409 / 2.578 |
| first_last | 0.450 / 0.885 | 0.450 / 0.885 | 8.012 / 8.691 | 8.013 / 8.788 |
| truncated_mean | 0.540 / 1.070 | 0.703 / 1.386 | 1.217 / 2.218 | 1.472 / 2.280 |
| least_squares | 0.260 / 0.511 | 0.505 / 0.932 | 8.357 / 11.011 | 9.168 / 11.740 |
| robust_least_squares | 0.260 / 0.511 | 0.458 / 0.812 | 0.267 / 0.523 | 0.260 / 0.511 |
| robust_mean | 0.450 / 0.885 | 0.501 / 0.887 | 0.450 / 0.885 | 0.450 / 0.885 |
