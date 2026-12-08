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
    lag1, splits = lag1_within_segments(taps)
    assert abs(lag1 - (-0.5)) < 0.05
    assert splits == 1
    # One segment: identical to the plain lag-1.
    assert lag1_within_segments(first)[0] == pytest.approx(lag1_autocorrelation(np.diff(first)))


def test_unknown_bpm_session_is_in_lag1_only(tmp_path):
    from analyze_taps import main
    rng = np.random.default_rng(3)
    assert parse_file_name(tmp_path / "bob_live_20261208-120000.csv") == ("bob", None)
    assert parse_file_name(tmp_path / "carol_128_live_20261208-120000.csv") == ("carol", 128.0)
    # A live session (unknown BPM) with grid-model taps and one missed beat.
    live = np.arange(40) * 500.0 + rng.normal(0, 10, 40)
    live = np.delete(live, 20)
    result = analyze_session(live, None)
    assert result["irregular_intervals"] == 1      # judged against the median interval
    assert result["not_locked"] is None
    assert "running_error" not in result
    assert (result["lag1"], result["lag1_splits"]) == lag1_within_segments(live)
    assert result["lag1_splits"] == 1             # the missed beat
    # End to end: one known-BPM session and one live session.
    np.savetxt(tmp_path / "alice_120_30.csv", np.arange(30) * 500.0 + rng.normal(0, 10, 30))
    np.savetxt(tmp_path / "bob_live_20261208-120000.csv", live)
    np.savetxt(tmp_path / "carol_120_live_20261208-120000.csv", live)   # live, BPM given
    out = tmp_path / "report.md"
    main(["--data-dir", str(tmp_path), "--out", str(out)])
    lag1_part, error_part = out.read_text(encoding="utf-8").split("## RMS error")
    assert "| bob_live_20261208-120000.csv | unknown |" in lag1_part
    assert "n = 3" in lag1_part                    # pooled lag-1 includes all sessions
    assert "| carol_120_live_20261208-120000.csv | 120 |" in lag1_part
    assert "carol_120_live" in error_part          # live with --bpm: in the error tables
    assert "alice_120_30.csv" in error_part
    assert "bob_live" not in error_part            # skipped in the error tables


def test_lag1_split_at_missed_beat():
    # 200 grid-model sessions of 40 taps (true lag-1 = -0.5), each with one missed beat.
    rng = np.random.default_rng(4)
    unsplit, known_bpm, unknown_bpm = [], [], []
    for _ in range(200):
        taps = np.delete(np.arange(40) * 500.0 + rng.normal(0, 20, 40), 20)
        unsplit.append(lag1_autocorrelation(np.diff(taps)))
        lag1, splits = lag1_within_segments(taps, 500.0)
        assert splits == 1
        known_bpm.append(lag1)
        unknown_bpm.append(lag1_within_segments(taps)[0])   # segment median as reference
    # Unsplit, the ~1000 ms interval drags lag-1 towards 0; split, it is near -0.5 again.
    assert np.mean(unsplit) > -0.2
    assert abs(np.mean(known_bpm) - (-0.5)) < 0.06
    assert abs(np.mean(unknown_bpm) - (-0.5)) < 0.06
