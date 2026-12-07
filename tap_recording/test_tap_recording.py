"""Checks for the recorder and analysis. Uses synthetic taps only; no real data."""

import numpy as np
import pytest

from analyze_taps import (analyze_session, lag1_autocorrelation, lag1_within_segments,
                          parse_file_name, segment_starts)
from record_taps import save_session


def test_lag1_matches_both_models():
    rng = np.random.default_rng(0)
    n = 200_000
    grid_taps = np.arange(n) * 500.0 + rng.normal(0, 20, n)
    interval_taps = np.cumsum(500.0 + rng.normal(0, 20, n))
    assert abs(lag1_autocorrelation(np.diff(grid_taps)) - (-0.5)) < 0.01
    assert abs(lag1_autocorrelation(np.diff(interval_taps))) < 0.01


def test_save_never_overwrites(tmp_path):
    first = save_session([0.0, 500.5], "alice", 120, tmp_path)
    second = save_session([0.0, 500.5], "alice", 120, tmp_path)
    assert first.name == "alice_120_2.csv"
    assert second.name == "alice_120_2_2.csv"
    assert np.loadtxt(first).tolist() == [0.0, 500.5]
    assert parse_file_name(second) == ("alice", 120.0)


@pytest.mark.filterwarnings("ignore::RuntimeWarning")  # 0/0 autocorrelation
def test_analyze_perfect_session():
    taps = np.arange(12) * 500.0
    result = analyze_session(taps, 120)
    assert result["irregular_intervals"] == 0
    assert np.isnan(result["lag1"])  # identical intervals: autocorrelation undefined
    assert all(abs(e) < 1e-9 for e in result["final_error"].values())


def test_not_locked_flag():
    rng = np.random.default_rng(1)
    on_tempo = np.arange(30) * 500.0 + rng.normal(0, 10, 30)
    assert not analyze_session(on_tempo, 120)["not_locked"]
    # Tapping steadily at 150 BPM while the music is 120 BPM: +25%.
    off_tempo = np.arange(30) * 400.0 + rng.normal(0, 10, 30)
    assert analyze_session(off_tempo, 120)["not_locked"]


@pytest.mark.filterwarnings("ignore::RuntimeWarning")  # perfect taps: 0/0 lag-1
def test_reset_after_long_pause_applies_to_every_estimator():
    # 8 taps at 120 BPM, a 15 s pause, then 8 more taps at 120 BPM.
    first = np.arange(8) * 500.0
    second = first[-1] + 15000.0 + np.arange(8) * 500.0
    taps = np.concatenate([first, second])
    assert segment_starts(taps) == [0] * 8 + [8] * 8
    # Exactly 2000 ms is not a reset (TapFilter keeps intervals <= 2000 ms).
    assert segment_starts(np.array([0.0, 500.0, 2500.0])) == [0, 0, 0]
    result = analyze_session(taps, 120)
    # Without the reset, first_last would see a 15 s gap and be far off.
    for name, errors in result["running_error"].items():
        assert max(abs(e) for e in errors) < 1e-9, name
    # Scored taps: 4 per segment (taps 5..8 of each segment).
    assert len(result["running_error"]["first_last"]) == 8


def test_lag1_within_segments_ignores_the_pause():
    rng = np.random.default_rng(2)
    # Grid-model taps (true lag-1 = -0.5), a 15 s pause, then more grid-model taps.
    first = np.arange(1000) * 500.0 + rng.normal(0, 20, 1000)
    second = first[-1] + 15000.0 + np.arange(1000) * 500.0 + rng.normal(0, 20, 1000)
    taps = np.concatenate([first, second])
    # Across the pause, the one 15 s interval dominates and hides the -0.5.
    assert abs(lag1_autocorrelation(np.diff(taps)) - (-0.5)) > 0.3
    assert abs(lag1_within_segments(taps) - (-0.5)) < 0.05
    # One segment: identical to the plain lag-1.
    assert lag1_within_segments(first) == pytest.approx(lag1_autocorrelation(np.diff(first)))
