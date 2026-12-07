RMS / p95 absolute BPM error, grid model. n = 16 intended taps, 120 BPM, sigma = 20 ms, 10000 trials, seed 20261207.

| estimator | late_tap_last | missed_beat_last | double_tap_last |
|---|---|---|---|
| mixxx_iqm | 1.082 / 2.092 | 1.144 / 2.201 | 1.061 / 2.048 |
| first_last | 2.394 / 3.065 | 8.012 / 8.691 | 7.504 / 8.272 |
| truncated_mean | 1.055 / 1.835 | 1.116 / 1.954 | 1.011 / 1.760 |
| least_squares | 0.830 / 1.207 | 2.938 / 3.376 | 2.270 / 2.709 |
| robust_least_squares | 0.723 / 1.166 | 0.279 / 0.544 | 0.260 / 0.511 |
| robust_mean | 2.395 / 3.065 | 0.450 / 0.885 | 0.450 / 0.885 |
