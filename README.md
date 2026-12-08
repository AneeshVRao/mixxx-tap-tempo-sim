# How accurately do tap-tempo estimators recover the BPM?

## Summary

- **Real taps sit between the two timing models discussed in #10010.** The pooled
  lag-1 autocorrelation of intervals is −0.215, bootstrap 95% CI [−0.315, −0.106]:
  it excludes both the grid model (−0.5) and the interval model (0).
- **On real taps, mixxx_iqm has the highest pooled RMS error and first_last /
  robust_mean the lowest, but the gains are modest:** 2.199 vs 1.913 BPM
  (least_squares 1.951). This comes from a small sample: 6 sessions by 2 tappers.
- **Least squares' large advantage appears only under the grid model.** In
  simulation (n = 16, sigma 20 ms) it gets 0.260 vs first_last's 0.450 under the
  grid model, but 1.321 vs 1.240 under the interval model. On real taps it does not
  beat first_last (pooled 1.951 vs 1.913).
- **In simulation, first_last and least_squares break on a missed or double tap;
  robust_mean and robust_least_squares do not.** Grid model, missed beat: first_last
  8.012, least_squares 8.357, robust_mean 0.450, robust_least_squares 0.267.
- **Trade-off on a late final tap: robust_mean is clearly the weakest** (2.395 grid,
  2.639 interval; tied with first_last). robust_least_squares beats the current
  mixxx_iqm under the grid model (0.723 vs 1.082) but is slightly worse under the
  interval model (1.536 vs 1.439), so mixxx_iqm is the more consistent of the two
  in that case. (truncated_mean is marginally better than mixxx_iqm under both
  models: 1.055 and 1.425.)
- **The robust rules were not exercised by the real data.** After Mixxx's 2000 ms
  reset, no session contains a missed or double tap, so robust_mean gives exactly
  the same numbers as first_last on every session.

Simulation and analysis code were written with AI assistance (Claude Code). I designed the study, recorded the tapping data, and reviewed the method and every result.

## Testing it yourself

You don't need to know any statistics for this. You tap along to music and the
tool shows three BPM numbers side by side.

**Install** (needs Python 3.12):

```
git clone https://github.com/AneeshVRao/mixxx-tap-tempo-sim.git
cd mixxx-tap-tempo-sim
pip install -r requirements.txt
```

On Linux, tkinter (the window library) may need an extra package, for example
`sudo apt install python3-tk`.

**Run:**

```
python tap_live.py --name yourname
```

If you are tapping to a track whose BPM you know, add it, and the tool also shows
how far off each method is:

```
python tap_live.py --name yourname --bpm 128
```

**Use:** play any music and tap the spacebar on the beat. From the 5th tap the
window shows the BPM from each of the three methods. Watch how quickly each one
settles and how much it jumps when you mistime a tap, skip a beat or hit the key
twice. A pause of more than 2 seconds starts over, just like Mixxx. Press Esc when
you are done to see the final BPMs; press Esc again to close the window.

**Share:** your taps are saved in `tap_recording/data/` as
`yourname_live_<date-time>.csv`, or `yourname_<bpm>_live_<date-time>.csv` if you
used `--bpm` (so the BPM travels with the file). Attach those files to a comment on
[mixxxdj/mixxx#10010](https://github.com/mixxxdj/mixxx/issues/10010).

**The three methods, in plain language:**
- **mixxx_iqm** is what Mixxx does today: it takes the gaps between your recent
  taps, throws away the shortest and longest quarter, and averages the rest.
- **robust_mean** takes the time from your first tap to your last and divides it by
  the number of beats, after fixing obvious slips: a gap about twice as long counts
  as two beats (a missed tap), and a very short gap (a double tap) is merged into
  the next one.
- **robust_least_squares** lays a straight line through all your tap times and
  reads the tempo off its slope, after ignoring taps that are far off the beat.

Evidence for Mixxx issue #10010 ("increase BPM tap filter length"). This repo
simulates a DJ tapping along to a beat and compares how close six estimators get
to the true tempo.

Reproduce everything (plots, table, `summary.json`) with one command:

```
pip install -r requirements.txt
python -m pytest        # 48 tests, includes Mixxx's own IQM test vectors
python simulate.py      # takes several minutes, random seed 20261207
```

Real tapping data (see "Real tapping data" below):

```
python tap_recording/record_taps.py --name <you> --bpm <tempo>
python tap_recording/analyze_taps.py
```

Every number below is taken from `results/summary.json`, shown to 3 decimals
(the same rounding the table uses). Errors are in BPM. Sections 5–7 were added
later. Adding them did not change any earlier number.

## What was simulated, and why

The maintainers disagreed about which estimator Mixxx should use, so this
simulation measures it directly. Each simulated tap is `tap_i = i * period + e_i`,
where `e_i` is independent Gaussian jitter with standard deviation sigma (10, 20 or
40 ms; 20 ms is the main case). The true tempo is 120 BPM (500 ms). The main
clean case was also run at 90 and 174 BPM. For each setting there are 10,000
trials for every tap count n = 5 … 40, and in each trial all six estimators see
the same taps. A second timing model, where errors accumulate, is used only as a
robustness check (section 7).

Each scenario adds one mistake per trial. In the first three it hits a random
tap that is never the first or the last; in the `_last` scenarios it hits the
newest tap:

| scenario | what changes |
|---|---|
| clean | nothing |
| late_tap | one tap is 150 ms late |
| missed_beat | one tap is removed (one interval ≈ 1000 ms) |
| double_tap | an extra tap is added 30 ms after an existing tap |
| late_tap_last | the **final** tap is 150 ms late |
| missed_beat_last | the beat before the final tap is skipped (final interval ≈ 1000 ms) |
| double_tap_last | an extra tap is added 30 ms after the final tap |

n counts the beats the DJ *meant* to tap, so a missed_beat trial has n−1 taps and
a double_tap trial has n+1. Each estimator is scored on its final answer after the
last tap. Metrics: RMS error, and the 95th percentile of the absolute error (p95).

## The estimators

- **mixxx_iqm**: a line-by-line Python port of what Mixxx does today. Each
  interval between taps goes into a moving interquartile mean (the last 80
  intervals, lowest and highest quarter dropped, fractional weights when the count
  isn't divisible by 4). An interval over 2000 ms resets the filter. It is checked
  against the test vectors in Mixxx's `movinginterquartilemean_test.cpp`.
- **first_last**: (last tap − first tap) / (number of taps − 1). Proposed in #10010
  by ronso0 ("divide the time between the first and last tap by taps − 1"). In
  September 2025 they reported that it works better than the current filter in practice.
- **truncated_mean**: the mean of the intervals after dropping the lowest 10% and
  highest 10% (floor(10% of the interval count) at each end). With fewer than 10
  intervals nothing is dropped, so up to n = 10 taps it equals first_last. This
  tests ferranpujolcamins' suggestion in #10010 to use a truncated mean that
  drops fewer data points than the IQM does.
- **least_squares**: fit a straight line of tap time against tap number; the slope
  is the period.
- **robust_least_squares**: least squares after cleaning up bad taps. Take the median
  interval as a rough period. Number the beats one interval at a time
  (`round(interval / median)`; a step of 0 means a double tap and that tap is
  dropped). Fit a line, drop taps more than 0.25 period from it, and fit again.
- **robust_mean**: the mean interval after handling extra taps and missed beats,
  using the median interval m. An interval shorter than 0.5 × m means the tap that
  ends it is an extra (double) tap. That tap is removed and its interval is merged
  into the next one (30 + 470 → 500), so no time is lost. Then an interval of
  0.5–1.5 × m counts as 1 beat, one over 1.5 and up to 2.5 × m is a missed beat and
  counts as 2 beats, and longer ones (pauses) are dropped. The result is the
  total kept duration divided by the total kept beats. With no irregular intervals
  this is exactly first_last. Added after the real-data check (see "What the real
  data changes").

## Key findings

### 1. With clean taps, Mixxx's current estimator is the least accurate

At sigma = 20 ms, 120 BPM, RMS error (p95 in brackets):

| n | mixxx_iqm | first_last | truncated_mean | least_squares | robust_least_squares | robust_mean |
|---|---|---|---|---|---|---|
| 5 | 1.692 (3.339) | 1.692 (3.339) | 1.692 (3.339) | 1.511 (2.981) | 1.511 (2.981) | 1.692 (3.339) |
| 6 | 1.853 (3.679) | 1.345 (2.631) | 1.345 (2.631) | 1.134 (2.217) | 1.134 (2.217) | 1.345 (2.631) |
| 16 | 0.843 (1.635) | 0.450 (0.885) | 0.540 (1.070) | 0.260 (0.511) | 0.260 (0.511) | 0.450 (0.885) |
| 40 | 0.461 (0.893) | 0.175 (0.341) | 0.260 (0.515) | 0.066 (0.130) | 0.066 (0.130) | 0.175 (0.341) |

![RMS error vs number of taps, sigma 20 ms](results/error_vs_taps_clean_sigma20.png)

- After 40 taps, mixxx_iqm (0.461) is about as accurate as first_last already is
  after 16 taps (0.450), and least_squares after 11.
- To get the RMS error under 0.5 BPM: least_squares needs 11 taps, first_last 15,
  truncated_mean 18, mixxx_iqm 36.
- Errors scale with sigma, but the ranking stays the same. At n = 40: sigma 10 ms gives
  0.231 / 0.087 / 0.130 / 0.033 / 0.033 / 0.087, and sigma 40 ms gives
  0.922 / 0.349 / 0.520 / 0.132 / 0.159 / 0.355 (mixxx_iqm / first_last / truncated_mean /
  least_squares / robust_least_squares / robust_mean). See
  `results/error_vs_taps_clean_sigma{10,40}.png`.
- Tempo doesn't change the conclusion. At n = 16, sigma 20 ms: 90 BPM gives
  0.474 / 0.253 / 0.304 / 0.146 / 0.146 / 0.253, and 174 BPM gives
  1.773 / 0.947 / 1.136 / 0.546 / 0.547 / 0.947 (same order).
  Errors are bigger at faster tempos because BPM = 60000 / period, so a 1 ms
  timing error is worth more BPM when the period is short.

### 2. At n = 5 Mixxx is exactly first_last; from n = 6 they diverge

n = 5 is the first tap where Mixxx shows a BPM (it needs 4 intervals). With 4 or
fewer intervals the IQM is a plain mean, and the mean of consecutive intervals is
(last − first) / (n − 1). Across all 10,000 trials at n = 5 (sigma 20 ms), the
largest difference between the two estimates was 2.842e-14 BPM, which is
floating-point round-off. At n = 6 the IQM starts trimming: every trial
differs (fraction 1.0, largest difference 6.730 BPM), and mixxx_iqm's RMS
error goes **up** from 1.692 to 1.853, while first_last's goes down to 1.345.

### 3. With one bad tap (n = 16, sigma 20 ms, 120 BPM)

RMS / p95, from `results/scenarios_n16_sigma20.md`:

| estimator | clean | late_tap | missed_beat | double_tap |
|---|---|---|---|---|
| mixxx_iqm | 0.843 / 1.635 | 0.983 / 1.948 | 1.244 / 2.438 | 1.409 / 2.578 |
| first_last | 0.450 / 0.885 | 0.450 / 0.885 | 8.012 / 8.691 | 8.013 / 8.788 |
| truncated_mean | 0.540 / 1.070 | 0.703 / 1.386 | 1.217 / 2.218 | 1.472 / 2.280 |
| least_squares | 0.260 / 0.511 | 0.505 / 0.932 | 8.357 / 11.011 | 9.168 / 11.740 |
| robust_least_squares | 0.260 / 0.511 | 0.458 / 0.812 | 0.267 / 0.523 | 0.260 / 0.511 |
| robust_mean | 0.450 / 0.885 | 0.501 / 0.887 | 0.450 / 0.885 | 0.450 / 0.885 |

- **This is where the IQM earns its place.** A missed beat or a double tap ruins
  first_last and least_squares, which are off by about 8 BPM on average (mean error
  −8.001 and −7.877 for a missed beat; +7.999 and +8.828 for a double tap),
  because they assume every tap is the next beat. mixxx_iqm only drifts to
  −0.728 and +1.097. The trimmed mean throws away the odd interval, but its
  window shifts by one rank, which leaves a small bias.
- **robust_least_squares gets both.** It is as good as least squares on clean
  taps, and it stays close to its clean accuracy after a missed beat (0.267) or a
  double tap (0.260).
- **A late tap is only partly caught.** robust_least_squares changed the plain
  fit in 66% of late_tap trials (0.6636). Overall it improved the RMS error from 0.505 to 0.458. A 150 ms
  shift is only just past the 0.25-period (125 ms) cutoff, so after jitter it
  isn't always rejected.
- first_last ignores a late tap completely (0.450, the same as clean) only because the
  late tap is never the first or last one. Section 6 shows what happens when it is.

### 4. The robust rules have a cost when jitter is large

At sigma = 40 ms, robust_least_squares is worse than plain least squares on clean
taps (n = 40: 0.159 vs 0.132; n = 5: 3.414 vs 3.028). The diagnostic in
`summary.json` (`robust_vs_least_squares`) shows why. The cleanup changed the result
in 0.21% of trials at n = 5 and 5.37% at n = 40, and in exactly those trials it made
things worse:

- n = 5: RMS 34.579 vs 3.529. With only 4 intervals the median is a poor
  reference, so ordinary jitter occasionally makes an interval round to 0 or 2 beats
  and the taps get the wrong beat numbers.
- n = 40: RMS 0.402 vs 0.135. Genuine taps with jitter beyond 125 ms (about 3 sigma)
  are thrown away. I *suspect*, but have not shown, that the tap removed is sometimes
  not the one that is really off, because the residuals come from a fit that
  every tap has already pulled on.

At 174 BPM (sigma 20 ms) the same failure is rare (it changes 0.01% of trials at
n = 5) but large when it happens (RMS 49.171 in those trials). The 0.25-period cutoff was chosen before running anything and was
not tuned afterwards.

### 5. truncated_mean: dropping fewer points helps, but doesn't close the gap

Dropping 10% at each end instead of 25% makes truncated_mean clearly better than
mixxx_iqm on clean taps (n = 16: 0.540 vs 0.843; n = 40: 0.260 vs 0.461). It is
still worse than first_last (0.450 and 0.175), which drops nothing. The measured
log-log slope is −0.800, between mixxx_iqm (−0.673) and first_last (−1.048). This
fits the theory below: the fewer intervals are trimmed, the fewer jitter terms
are left uncancelled.

With one bad tap it behaves much like mixxx_iqm. It is better with a late tap
(0.703 vs 0.983) and a missed beat (1.217 vs 1.244), and slightly worse with a
double tap (1.472 vs 1.409; mean error +1.373 vs +1.097). Trimming only the outer
10% still removes the one bad interval at n = 16, but it leaves a slightly larger
bias.

### 6. When the newest tap is the bad one (n = 16, sigma 20 ms, 120 BPM)

Mixxx shows a new BPM after every tap, so a bad *newest* tap is the case a DJ
actually sees live. RMS / p95, from `results/scenarios_last_n16_sigma20.md`:

| estimator | late_tap_last | missed_beat_last | double_tap_last |
|---|---|---|---|
| mixxx_iqm | 1.082 / 2.092 | 1.144 / 2.201 | 1.061 / 2.048 |
| first_last | 2.394 / 3.065 | 8.012 / 8.691 | 7.504 / 8.272 |
| truncated_mean | 1.055 / 1.835 | 1.116 / 1.954 | 1.011 / 1.760 |
| least_squares | 0.830 / 1.207 | 2.938 / 3.376 | 2.270 / 2.709 |
| robust_least_squares | 0.723 / 1.166 | 0.279 / 0.544 | 0.260 / 0.511 |
| robust_mean | 2.395 / 3.065 | 0.450 / 0.885 | 0.450 / 0.885 |

- **first_last loses its apparent immunity.** A late final tap goes straight into
  its result (2.394, versus 0.450 when the late tap is in the middle). A missed or
  double final tap gives the same ~8 BPM error as before.
- **least_squares is hurt less** by a bad final tap than by a bad middle one (missed
  beat 2.938 vs 8.357; double tap 2.270 vs 9.168). That is because miscounting the
  last beat shifts only one point of the fit, not every point after it.
- **robust_least_squares is still the most accurate in all three.** It fully handles a
  missed or double final tap (0.279, 0.260). A late final tap is its weak spot. The
  cleanup changed the plain fit in only 28% of trials (0.2847), compared with
  66% for a late tap in the middle, and its result still carries a mean error of
  −0.524. A late final tap pulls the line towards itself (the last point has high
  leverage), so its residual often stays under the 125 ms cutoff.
- mixxx_iqm and truncated_mean stay at about 1 BPM in all three.

### 7. Robustness check: the interval model (errors accumulate)

The main model puts every tap near a fixed beat grid. In #10010
ferranpujolcamins described both timing models. In the grid model each beat gets
its own independent error. In the interval model each tap is placed relative to
the *previous tap*, `t_i = t_{i−1} + period + e_i`, so errors pile up like a
random walk. They argued that the grid model is the realistic one and the
interval model is not. This is run here **only as a
robustness check** (clean taps, sigma 20 ms, 120 BPM; see
`results/error_vs_taps_interval_model_sigma20.png`).

![RMS error vs number of taps, interval model](results/error_vs_taps_interval_model_sigma20.png)

| n | mixxx_iqm | first_last | truncated_mean | least_squares | robust_least_squares | robust_mean |
|---|---|---|---|---|---|---|
| 5 | 2.376 (4.653) | 2.376 (4.653) | 2.376 (4.653) | 2.420 (4.693) | 2.420 (4.693) | 2.376 (4.653) |
| 16 | 1.338 (2.636) | 1.240 (2.436) | 1.257 (2.473) | 1.321 (2.577) | 1.321 (2.577) | 1.240 (2.436) |
| 40 | 0.840 (1.645) | 0.776 (1.513) | 0.790 (1.536) | 0.836 (1.643) | 0.838 (1.646) | 0.776 (1.513) |

**The ranking changes under this model.** first_last and robust_mean (identical on
clean taps) are the most accurate, with truncated_mean close behind. least_squares and robust_least_squares fall from first
to roughly level with mixxx_iqm (n = 40: 0.836 and 0.838 vs 0.840), and at n = 5
they are slightly *worse* than the others (2.420 vs 2.376). The spread between all
six estimators is also much smaller than under the grid model. All six log-log
slopes are close to −0.5: mixxx_iqm −0.518, first_last −0.522,
truncated_mean −0.517, least_squares −0.501, robust_least_squares −0.500,
robust_mean −0.522.

With one bad tap under the interval model (n = 16, sigma 20 ms, 120 BPM; RMS / p95,
from `results/scenarios_interval_model_n16_sigma20.md`):

| estimator | clean | late_tap | missed_beat | double_tap | late_tap_last | missed_beat_last | double_tap_last |
|---|---|---|---|---|---|---|---|
| mixxx_iqm | 1.338 / 2.636 | 1.421 / 2.783 | 1.507 / 2.931 | 1.606 / 3.134 | 1.439 / 2.783 | 1.494 / 2.904 | 1.410 / 2.800 |
| first_last | 1.240 / 2.436 | 1.240 / 2.436 | 8.085 / 9.866 | 8.107 / 10.227 | 2.639 / 4.275 | 8.085 / 9.866 | 7.602 / 9.699 |
| truncated_mean | 1.257 / 2.473 | 1.334 / 2.605 | 1.489 / 2.900 | 1.686 / 3.263 | 1.425 / 2.725 | 1.481 / 2.869 | 1.395 / 2.767 |
| least_squares | 1.321 / 2.577 | 1.382 / 2.722 | 8.469 / 11.943 | 9.305 / 12.919 | 1.522 / 2.947 | 3.198 / 5.052 | 2.616 / 4.512 |
| robust_least_squares | 1.321 / 2.577 | 1.334 / 2.636 | 1.318 / 2.581 | 1.321 / 2.577 | 1.536 / 2.985 | 1.330 / 2.603 | 1.321 / 2.577 |
| robust_mean | 1.240 / 2.436 | 1.240 / 2.436 | 1.240 / 2.436 | 1.240 / 2.436 | 2.639 / 4.275 | 1.240 / 2.436 | 1.240 / 2.436 |

The reason is that here the *intervals* are independent, identically distributed
measurements of the period. The plain mean of the intervals (which is first_last)
is then the best linear unbiased estimate, and its error falls like 1/√n. A line fit
gives the middle intervals more weight than the outer ones, which is slightly worse
for equally reliable intervals. Trimming throws away genuine information, but under this model it
no longer breaks any cancellation, because there is none to break. So which estimator
is best depends on which timing model describes real tapping. That question can only
be settled with recorded taps from real DJs.

## Real tapping data

The simulation can't decide between the grid model and the interval model, and
section 7 shows the answer matters. Recorded taps can help. The lag-1
autocorrelation of consecutive intervals tells the models apart. Under the grid
model one tap's error is shared by the interval before it and the interval after
it, which gives −0.5. Under the interval model the intervals are independent,
which gives 0. A value between the two suggests a mix of both. That is what the
classic two-level tapping model (Wing & Kristofferson, 1973) predicts.

**Protocol.**
1. Play a metronome or a track whose tempo is known exactly (a metronome is
   better: track BPM tags are often rounded).
2. `python tap_recording/record_taps.py --name <you> --bpm <tempo>`. Click the
   window, tap the spacebar along with the beat, and press Escape to save. Each
   session goes to `tap_recording/data/<name>_<bpm>_<n>.csv`, one `perf_counter`
   timestamp in ms per line. Existing files are never overwritten.
3. Record several sessions at several tempos (for example 90, 120 and 174 BPM),
   each about 30–40 taps. Keep sessions with mistakes in them: they are flagged, not
   hidden.
4. `python tap_recording/analyze_taps.py` writes `results/real_taps.md`. That file
   contains the lag-1 autocorrelation per session and its mean across sessions,
   split at every reset (an interval over 2000 ms) and every irregular interval
   (outside 0.5 to 1.5 × the true period; the irregular interval is dropped), so
   intervals on either side of a split are never paired. The number of splits is
   reported per session. Only lag-1 uses these splits, not the estimators. The mean comes
   with a bootstrap 95% CI (sessions resampled 10,000 times) and is reported
   for all sessions and again for sessions with no irregular intervals (any
   interval outside 0.5 to 1.5 × the true period). The file also gives, for all
   six estimators, the RMS error of the BPM that would be shown after each tap
   from tap 5 on, and the signed error of the final estimate. Every estimator gets
   Mixxx's reset rule: an interval over 2000 ms discards the history, and estimators
   only see the taps since the last reset. A tap is scored only once its segment
   has 5 taps, which is when Mixxx would show a new BPM.

**Results** (`results/real_taps.md`). There are 6 sessions from 2 tappers, at 90,
120 and 140 BPM, each with 30 or 31 taps. The pooled lag-1 autocorrelation is
−0.215, with a bootstrap 95% CI of [−0.315, −0.106]. Leaving out the one session
with an irregular interval gives −0.199 [−0.336, −0.082]. No session was flagged as
"not locked" (final estimate more than 5% off for every estimator). Session
`aneesh_90_30` contains one pause of about 15 s. With the reset rule every estimator
starts again after it. That pause is also the session's only irregular interval.
Its lag-1 is now computed within the two segments on either side of the pause
(−0.293), never pairing an interval with the pause.
The next section explains what all this means.

An earlier analysis included two 174 BPM sessions that are not in the current
data folder. One of them was off by about 25 BPM for every estimator: the tapper
had not locked on to the beat. Those sessions are not part of the numbers here.

**Limitations of this check.**
- **Few sessions, one or a few tappers.** The CI is across sessions, so with only a
  handful it will be wide. It says nothing about DJs in general.
- **Keyboard and software latency.** USB polling, the OS and the tkinter event loop
  add delay to each timestamp. A constant delay cancels out in intervals, but
  *varying* delay is independent per tap. That is grid-like noise, so it pulls the
  lag-1 towards −0.5 and favours the grid model. A spacebar is also not a DJ
  controller's tap button.
- **Tapping to a beat is not free tapping.** People correct their timing against
  what they hear, and that correction also makes lag-1 negative. That is the
  realistic situation for a DJ, but it means the result describes tapping along
  with music, not timing in general.
- **Small-sample bias.** The lag-1 autocorrelation of a short series is biased
  slightly negative (roughly −1 / number of intervals), so short sessions lean
  towards the grid model.
- **Drift.** If the tapper speeds up or slows down, slow drift adds positive
  correlation and pushes lag-1 towards 0.

## What the real data changes

**Real taps sit between the grid model and the interval model.** The pooled lag-1
of −0.215 [−0.315, −0.106] excludes both the grid model's −0.5 and the interval
model's 0. The point estimate is slightly nearer 0 than −0.5, but the CI contains
the midpoint −0.25, so this data can't say which model it is closer to. Keyboard
jitter pushes lag-1 towards −0.5 (see limitations), so the true value may be
closer to 0.

**So the large grid-model gains of least squares do not carry over.** Under the grid
model least_squares more than halves first_last's error (n = 16: 0.260 vs 0.450).
Under the interval model it is slightly *worse* (1.321 vs 1.240). On the real
sessions without irregular intervals it is level with first_last (pooled RMS
2.060 vs 2.044).

**How robust_mean compares with every other estimator:**

- **Grid model** (n = 16, sigma 20 ms). On clean taps it equals first_last (0.450).
  That is better than mixxx_iqm (0.843) and truncated_mean (0.540), but worse than
  least_squares and robust_least_squares (0.260). It keeps that accuracy after a
  missed beat (0.450), a double tap (0.450, mean error −0.001) and a missed or
  double *final* tap (0.450, 0.450). A late middle tap costs little (0.501). Its
  weak spot is a late final tap (2.395). There it is no better than first_last
  (2.394) and the worst of the six; robust_least_squares gets 0.723. With large jitter
  and very few taps its classification can misfire (sigma 40 ms, n = 5: 3.653 vs
  first_last 3.394).
- **Interval model** (n = 16, sigma 20 ms). It ties first_last for the best clean
  result (1.240) and stays at 1.240 after a late middle tap, a missed beat, a double
  tap, a missed final beat and a double final tap: the best in six of the seven
  columns. A late final tap is again its weak spot (2.639, tied worst with
  first_last; truncated_mean is best there at 1.425).
- **Real sessions** (every estimator with Mixxx's reset rule). robust_mean gives
  exactly the same numbers as first_last on all 6 sessions: once the pause is
  handled by the reset, no session has an irregular interval left. Pooled over all
  sessions: robust_mean and first_last 1.913, least_squares and robust_least_squares
  1.951, truncated_mean 2.062, mixxx_iqm 2.199. Leaving out `aneesh_90_30`, the
  session with the pause: 2.044, 2.060, 2.208 and 2.364 in the same order. Session
  by session, robust_mean is best or tied-best in 4 of 6. It is second on
  `aneesh_90_30` (0.970 vs mixxx_iqm 0.939) and tied worst on `rahul_140_30`, where
  least_squares is best (1.966 vs 1.571).

**What this does and does not show.** On both simulated models, robust_mean beats
mixxx_iqm in every scenario except a late final tap. There mixxx_iqm is clearly
better (grid 1.082 vs 2.395; interval 1.439 vs 2.639). That matters, because the
newest tap being late is what a DJ sees live. robust_least_squares handles a late
final tap best under the grid model (0.723) but not under the interval model (1.536,
behind mixxx_iqm's 1.439). On the real sessions, the mean-of-intervals estimators
(first_last and robust_mean) have the lowest pooled RMS. But the gaps are small
(1.913 vs 1.951 for least squares, vs 2.199 for mixxx_iqm), and they come from 6
sessions by 2 tappers on a computer keyboard, with no missed beats or double taps
to test the robust rules on.

## Why: the theory behind the curves

Write a tap as `t_i = i·P + e_i`. The interval between taps i and i+1 is
`P + e_{i+1} − e_i`.

**first_last error falls like 1/n.** Averaging all the intervals telescopes: every
inner `e_i` is added once and subtracted once, leaving
`(e_n − e_1)/(n − 1)`. That is two jitter terms divided by n − 1, so the RMS error is
`sigma·√2/(n − 1)`. The formula predicts 0.453 BPM at n = 16 (sigma 20 ms) and the
simulation gives 0.450. On a log-log fit over n = 10…40 the measured slope is
−1.048. That is slightly steeper than −1 because the error goes as 1/(n − 1), not 1/n.

**Interval-based IQM falls more slowly.** Trimming drops the largest and
smallest intervals, and *which* ones get dropped depends on the jitter. Once an
interval is dropped, the jitter terms on either side of it no longer cancel. The
number of uncancelled terms grows roughly in proportion to n, so the error behaves
more like √n / n = 1/√n than 1/n. The measured log-log slope over n = 10…40
is −0.673 (sigma 20 ms, 120 BPM), between those two cases. I expect it to approach
−0.5 for larger n, but I did not simulate beyond 40 taps. This also explains
finding 2: going from 5 to 6 taps is the moment the cancellation breaks.

truncated_mean trims less (10% at each end instead of 25%), so fewer terms are left
uncancelled. Its measured slope (−0.800) sits between mixxx_iqm and first_last.

In the simulated range the 80-interval window never fills (40 taps = 39 intervals).
So the IQM's slower improvement here comes from the trimming, not from the
window length.

**least_squares beats first_last.** first_last uses only the first and last tap.
The line fit uses every tap, and it is the minimum-variance unbiased estimator for this model
(independent, equal-variance jitter). Its RMS error is
`sigma·√(12 / (n(n² − 1)))`, which falls like n^(−3/2). It predicts 0.260 BPM at
n = 16 (sigma 20 ms) and the simulation gives 0.260. The measured slope is −1.498.
At n = 5 the gain is smallest (1.511 vs 1.692) because there are only 3 inner taps to add
information. It widens as n grows (0.066 vs 0.175 at n = 40).

## Limitations

- **Jitter is independent and Gaussian.** Real tapping has correlated errors (a
  DJ who is behind tends to stay behind for a few taps) and heavier tails. Section 7
  shows the extreme case: if errors fully accumulate, least squares' advantage
  disappears. Real tapping probably sits somewhere between the two models.
- **No tempo drift.** The beat is perfectly steady, and the DJ never speeds up or slows down
  while tapping. With drift, a longer memory (more taps, or an 80-interval window) averages over
  different tempos. That is a real argument against very long filters that this
  model cannot test.
- **One mistake per trial, never on the first tap.** A mistake on the final tap is
  covered in section 6. Multiple mistakes per trial are not simulated.
- **Final estimate only.** Mixxx updates the BPM on every tap. This compares only the
  value after the last tap, not how the display behaves along the way.
- **Mixxx's final rounding step is ignored.** Mixxx's `roundBpmWithinRange(±1/12 BPM)`
  snaps the result to a "nice" BPM. That step is left out, so these are raw
  estimation errors.
- **The interval model is run only for clean taps at sigma 20 ms, 120 BPM.**
- **One choice of robust rules.** The 0.25-period cutoff and the interval
  numbering are one reasonable design. Other designs would trade the sigma = 40 ms
  failures against the late-tap rejection rate differently.
- **The first-order BPM conversion** (`dBPM = BPM · dP / P`) is used only for the
  theory lines. The simulation itself computes 60000 / estimate exactly.
