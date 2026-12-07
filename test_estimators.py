"""Tests: the IQM port reproduces mixxx/src/test/movinginterquartilemean_test.cpp,
and every estimator recovers 500 ms from perfect 120 BPM taps."""

import numpy as np
import pytest

from estimators import ESTIMATORS, MovingInterquartileMean, mixxx_iqm, robust_least_squares, robust_mean, truncated_mean

K_MAX_ACCEPTED_ERROR = 0.5e-6  # kMaxAcceptedError in the C++ test


def test_zeros1():
    iqm = MovingInterquartileMean(1)
    for _ in range(50):
        assert iqm.insert(0) == 0
    iqm.insert(-4)
    assert iqm.mean() == -4


def test_zeros2():
    iqm = MovingInterquartileMean(2)
    assert iqm.insert(0) == 0
    for _ in range(50):
        assert iqm.insert(0) == 0
    iqm.insert(-4)
    assert iqm.mean() == -2


def test_integers1():
    iqm = MovingInterquartileMean(1)
    for i in range(1, 51):
        assert iqm.insert(i) == i
    iqm.insert(-4)
    assert iqm.mean() == -4


def test_integers2():
    iqm = MovingInterquartileMean(2)
    assert iqm.insert(0) == 0
    for i in range(1, 51):
        assert iqm.insert(i) == pytest.approx((2 * i - 1) / 2.0)
    iqm.insert(-4)
    assert iqm.mean() == 23


def test_integers9():
    iqm = MovingInterquartileMean(9)
    for i in range(51):
        mean = iqm.insert(i)
        window = range(max(0, i - 8), i + 1)
        assert mean == pytest.approx(sum(window) / len(window))


def test_doubles7():
    iqm = MovingInterquartileMean(7)
    inputs = [16.345, 2.129674, 77, -40.23, 12071, -12071, -15, 0, 1]
    means = [16.345, 9.237337, 31.8248913333, 13.8111685, 30.2769022,
             12.286558, 3.6191925714, -1.0508074285, -1.3735714285]
    for value, expected in zip(inputs, means):
        assert iqm.insert(value) == pytest.approx(expected, abs=K_MAX_ACCEPTED_ERROR)


def test_doubles9():
    iqm = MovingInterquartileMean(9)
    inputs = [0.0000567345, 1547.12, 2.12655, 2.12687, -1.12354, -0.988888,
              0.759845, 0.325784, -0.00345781, 2.54123, 0.0000001, -0.845548,
              1.00574, 0.234511, 0.00444412]
    means = [0.0000567345, 773.560028367, 516.415535578, 387.843369184,
             1.48869802035, 0.898532444833, 0.905984867, 0.803058933625,
             0.595112194889, 1.06771958722, 0.595099609444, 0.0573442311111,
             0.0573442311111, 0.250574553889, 0.252138432222]
    for value, expected in zip(inputs, means):
        assert iqm.insert(value) == pytest.approx(expected, abs=K_MAX_ACCEPTED_ERROR)


def test_window_is_80_intervals():
    # 80 intervals of 1000 ms, then 80 of 500 ms: the old ones must be fully evicted.
    taps = [1000.0 * i for i in range(81)]
    taps += [taps[-1] + 500.0 * i for i in range(1, 81)]
    assert mixxx_iqm(taps) == 500.0


def test_reset_after_long_gap():
    # Intervals of 300 ms, a 2001 ms gap (reset), then 500 ms intervals.
    taps = [0, 300, 600, 900, 2901, 3401, 3901]
    assert mixxx_iqm(taps) == 500.0
    # Exactly 2000 ms is NOT a reset (C++: elapsed <= m_maxInterval inserts).
    taps = [0, 2000]
    assert mixxx_iqm(taps) == 2000.0


@pytest.mark.parametrize("name", ESTIMATORS)
@pytest.mark.parametrize("n", [5, 6, 16, 40])
def test_perfect_taps_give_500ms(name, n):
    taps = [500.0 * i for i in range(n)]
    if name in ("least_squares", "robust_least_squares"):
        # np.polyfit solves via SVD, which leaves ~1e-13 ms of float round-off.
        assert ESTIMATORS[name](taps) == pytest.approx(500.0, rel=0, abs=1e-9)
    else:
        assert ESTIMATORS[name](taps) == 500.0


@pytest.mark.parametrize("damage", ["late_tap", "missed_beat", "double_tap"])
def test_robust_least_squares_ignores_one_bad_tap(damage):
    taps = [500.0 * i for i in range(16)]
    if damage == "late_tap":
        taps[7] += 150.0
    elif damage == "missed_beat":
        del taps[7]
    else:
        taps.insert(8, taps[7] + 30.0)
    assert robust_least_squares(taps) == pytest.approx(500.0, rel=0, abs=1e-9)


def taps_from_intervals(intervals):
    taps = [0.0]
    for interval in intervals:
        taps.append(taps[-1] + interval)
    return taps


def test_truncated_mean_drops_10_percent_each_end():
    # 20 intervals 1..20: drop 2 at each end, mean of 3..18 = 10.5
    assert truncated_mean(taps_from_intervals(range(1, 21))) == 10.5
    # 19 intervals: floor(1.9) = 1 dropped at each end, mean of 2..18 = 10
    assert truncated_mean(taps_from_intervals(range(1, 20))) == 10.0


def test_truncated_mean_is_plain_mean_below_10_intervals():
    # 9 intervals with one outlier: nothing is dropped
    intervals = [500.0] * 8 + [1400.0]
    assert truncated_mean(taps_from_intervals(intervals)) == 600.0


def test_robust_mean_rules():
    # A missed beat (1000 ms) counts as 2 beats: still exactly 500.
    assert robust_mean(taps_from_intervals([500.0] * 6 + [1000.0] + [500.0] * 6)) == 500.0
    # A long pause (5000 ms, > 2.5 x median) is dropped.
    assert robust_mean(taps_from_intervals([500.0] * 6 + [5000.0] + [500.0] * 6)) == 500.0
    # A double tap splits one beat into 30 + 470. The extra tap is removed and
    # 30 + 470 merged back into 500, so no time is lost: exactly 500, no bias.
    # (Before the fix the 30 ms was dropped, giving (13 * 500 - 30) / 13.)
    intervals = [500.0] * 6 + [30.0, 470.0] + [500.0] * 6
    assert robust_mean(taps_from_intervals(intervals)) == 500.0
    # An extra tap after the final tap is simply removed.
    assert robust_mean(taps_from_intervals([500.0] * 12 + [30.0])) == 500.0


def test_robust_mean_double_tap_bias_disappears():
    # Same jittered taps with and without a double tap at a random inner beat:
    # the mean error over many trials must be ~0 BPM (it was about +0.48 BPM).
    rng = np.random.default_rng(0)
    errors = []
    for _ in range(2000):
        taps = np.arange(16) * 500.0 + rng.normal(0, 20, 16)
        j = int(rng.integers(1, 15))
        taps = np.insert(taps, j + 1, taps[j] + 30.0)
        errors.append(60000.0 / robust_mean(taps.tolist()) - 120.0)
    assert abs(np.mean(errors)) < 0.05
