"""Analyse recorded tapping sessions. Usage: python tap_recording/analyze_taps.py

Reads every tap_recording/data/<name>_<bpm>_<n>[_k].csv (record_taps.py),
<name>_<bpm>_live_<timestamp>.csv (tap_live.py with --bpm) and
<name>_live_<timestamp>.csv (tap_live.py without --bpm: true BPM unknown), and writes
results/real_taps.md with:
- lag-1 autocorrelation of consecutive intervals per session, split at resets and
  irregular intervals (grid model
  predicts about -0.5, interval model about 0) and the mean across sessions
  with a bootstrap 95% CI (sessions resampled with replacement);
- the error of all estimators against the true BPM, after the first 4 taps.
  Sessions with unknown true BPM are in the lag-1 analysis only.

Every estimator gets Mixxx's TapFilter reset rule: an interval over 2000 ms
discards the history, and a new segment starts at the tap after the gap.
Estimators only ever see the current segment. A tap is scored only when its
segment has at least 5 taps, i.e. when Mixxx would show a new BPM.
"""

import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))  # so estimators.py in the repo root can be imported
from estimators import ESTIMATORS, MIXXX_MAX_INTERVAL_MS  # noqa: E402

SEED = 20261207
BOOTSTRAP_RESAMPLES = 10_000
FIRST_SHOWN_TAP = 5            # Mixxx shows a BPM from the 5th tap (4 intervals)
IRREGULAR_LOW, IRREGULAR_HIGH = 0.5, 1.5   # interval / true period outside this = irregular
NOT_LOCKED_FRACTION = 0.05     # |final error| > 5% of true BPM for EVERY estimator


def lag1_autocorrelation(intervals: np.ndarray) -> float:
    """Standard lag-1 sample autocorrelation of a series."""
    d = intervals - intervals.mean()
    return float(np.sum(d[:-1] * d[1:]) / np.sum(d * d))


def bootstrap_ci_of_mean(values: list[float], rng: np.random.Generator) -> tuple[float, float]:
    """95% percentile bootstrap CI for the mean, resampling sessions."""
    array = np.asarray(values)
    means = [rng.choice(array, size=len(array)).mean() for _ in range(BOOTSTRAP_RESAMPLES)]
    low, high = np.percentile(means, [2.5, 97.5])
    return float(low), float(high)


def parse_file_name(path: Path) -> tuple[str, float | None]:
    """<name>_<bpm>_<n>[_k].csv and <name>_<bpm>_live_<timestamp>.csv -> (name, bpm);
    <name>_live_<timestamp>.csv -> (name, None)."""
    parts = path.stem.split("_")
    if parts[1] == "live":
        return parts[0], None
    return parts[0], float(parts[1])


def segment_starts(taps: np.ndarray) -> list[int]:
    """For each tap, the index of the first tap of its segment.

    Same rule as Mixxx's TapFilter::tap(): an interval > 2000 ms resets the
    filter, and the tap that ends that interval starts the new segment.
    """
    starts = []
    start = 0
    for i in range(len(taps)):
        if i > 0 and taps[i] - taps[i - 1] > MIXXX_MAX_INTERVAL_MS:
            start = i
        starts.append(start)
    return starts


def lag1_within_segments(taps: np.ndarray, period: float | None = None) -> tuple[float, int]:
    """Lag-1 autocorrelation of intervals, never pairing across a break.

    Used for lag-1 only; the estimators are not affected. Breaks are:
    - a reset, i.e. an interval over 2000 ms (the same rule as the estimators);
    - an irregular interval (a missed beat or double tap): outside 0.5 to 1.5 x
      the true period, or x the segment's median interval if period is None.
      The irregular interval itself is dropped.
    Between breaks are runs of regular intervals. Each run is centred on its own
    mean, only neighbouring intervals inside one run are paired, and the sums are
    pooled over runs. With no breaks this equals lag1_autocorrelation(np.diff(taps)).

    Returns (lag-1, number of splits made).
    """
    starts = segment_starts(taps)
    cuts = sorted(set(starts))[1:]            # index of the first tap of each later segment
    splits = len(cuts)
    runs = []
    for segment in np.split(taps, cuts):
        intervals = np.diff(segment)
        if len(intervals) == 0:
            continue
        reference = period if period is not None else float(np.median(intervals))
        run = []
        for interval in intervals:
            if IRREGULAR_LOW <= interval / reference <= IRREGULAR_HIGH:
                run.append(interval)
            else:                             # irregular: drop it and start a new run
                splits += 1
                runs.append(run)
                run = []
        runs.append(run)

    numerator = 0.0
    denominator = 0.0
    for run in runs:
        if len(run) < 2:                      # no pair to use
            continue
        d = np.array(run) - np.mean(run)
        numerator += np.sum(d[:-1] * d[1:])
        denominator += np.sum(d * d)
    return float(numerator / denominator), splits


def analyze_session(taps: np.ndarray, bpm: float | None) -> dict:
    """bpm = None means the true tempo is unknown: only lag-1 and interval stats."""
    intervals = np.diff(taps)
    # Without a known tempo, the median interval stands in for the true period
    # when deciding which intervals are irregular.
    period = 60000.0 / bpm if bpm is not None else float(np.median(intervals))
    ratio = intervals / period
    regular = (ratio >= IRREGULAR_LOW) & (ratio <= IRREGULAR_HIGH)
    lag1, lag1_splits = lag1_within_segments(taps, 60000.0 / bpm if bpm is not None else None)
    result = {
        "taps": len(taps),
        "lag1": lag1,
        "lag1_splits": lag1_splits,
        "irregular_intervals": int(np.sum(~regular)),
        "interval_sd_ms": float(np.std(intervals[regular], ddof=1)),
        "not_locked": None,    # can't tell without the true BPM
    }
    if bpm is None:
        return result
    # Error of the BPM shown after each tap, using only the current segment,
    # and only once that segment has 5 taps (when Mixxx would show a BPM).
    running_error = {name: [] for name in ESTIMATORS}
    starts = segment_starts(taps)
    for last in range(len(taps)):
        segment = taps[starts[last]:last + 1].tolist()
        if len(segment) < FIRST_SHOWN_TAP:
            continue
        for name, estimator in ESTIMATORS.items():
            running_error[name].append(60000.0 / estimator(segment) - bpm)
    final_error = {name: errors[-1] for name, errors in running_error.items()}
    result.update({
        # Every estimator is far off in the same session: the tapper was not
        # tapping at the stated tempo, so this is not an estimator problem.
        "not_locked": all(abs(e) > NOT_LOCKED_FRACTION * bpm for e in final_error.values()),
        "running_error": running_error,
        "final_error": final_error,
        "running_rms": {name: float(np.sqrt(np.mean(np.square(errors))))
                        for name, errors in running_error.items()},
    })
    return result


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=ROOT / "tap_recording" / "data")
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "real_taps.md")
    args = parser.parse_args(argv)

    sessions = []
    for path in sorted(args.data_dir.glob("*.csv")):
        name, bpm = parse_file_name(path)
        taps = np.loadtxt(path, ndmin=1)
        if len(taps) < FIRST_SHOWN_TAP + 1:
            print(f"Skipping {path.name}: fewer than {FIRST_SHOWN_TAP + 1} taps")
            continue
        sessions.append({"file": path.name, "name": name, "bpm": bpm,
                         **analyze_session(taps, bpm)})
    if not sessions:
        sys.exit(f"No usable sessions in {args.data_dir}")

    names = list(ESTIMATORS)
    known = [s for s in sessions if s["bpm"] is not None]
    unknown = [s for s in sessions if s["bpm"] is None]
    lines = [
        "# Real tapping data",
        "",
        f"{len(sessions)} sessions. Errors in BPM. Estimates are taken after every tap "
        f"from tap {FIRST_SHOWN_TAP} on (when Mixxx first shows a BPM).",
        f"Irregular = intervals outside {IRREGULAR_LOW} to {IRREGULAR_HIGH} x the true "
        "period (missed beats, double taps); for sessions with unknown true BPM the "
        "median interval is used instead.",
        f"{len(unknown)} of {len(sessions)} sessions have unknown true BPM (tap_live.py "
        "without --bpm): they are in the lag-1 analysis only, not in the error tables.",
        "",
        "## Lag-1 autocorrelation of intervals",
        "",
        "Grid model (independent error per beat) predicts about -0.5; "
        "interval model (errors accumulate) predicts about 0. "
        "Computed within segments: an interval over 2000 ms is a reset (as in Mixxx), "
        "and an irregular interval (outside 0.5 to 1.5 x the true period, or x the "
        "segment's median interval when the BPM is unknown) is dropped. Intervals on "
        "either side of a split are never paired. Splits = resets + irregular "
        "intervals dropped. The estimators do not use these splits.",
        "",
        f"Not locked = final estimate more than {NOT_LOCKED_FRACTION:.0%} away from the "
        "true BPM for every estimator (the tapper did not lock on to the beat).",
        "",
        "| session | true BPM | taps | irregular | interval SD (ms, regular only) "
        "| not locked | lag-1 splits | lag-1 |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for s in sessions:
        true_bpm = "unknown" if s["bpm"] is None else f"{s['bpm']:g}"
        locked_text = {None: "n/a", True: "YES", False: "no"}[s["not_locked"]]
        lines.append(f"| {s['file']} | {true_bpm} | {s['taps']} | "
                     f"{s['irregular_intervals']} | {s['interval_sd_ms']:.1f} | "
                     f"{locked_text} | {s['lag1_splits']} | {s['lag1']:.3f} |")

    locked = [s for s in sessions if not s["not_locked"]]
    groups = [("all sessions", sessions),
              ("excluding not-locked sessions", locked),
              ("sessions with no irregular intervals",
               [s for s in sessions if s["irregular_intervals"] == 0])]

    rng = np.random.default_rng(SEED)
    lines.append("")
    for label, group in groups:
        values = [s["lag1"] for s in group]
        if len(values) >= 2:
            low, high = bootstrap_ci_of_mean(values, rng)
            lines.append(f"- Pooled lag-1 ({label}, n = {len(values)}): mean "
                         f"{np.mean(values):.3f}, bootstrap 95% CI [{low:.3f}, {high:.3f}]")
        else:
            lines.append(f"- Pooled lag-1 ({label}, n = {len(values)}): "
                         "need at least 2 sessions for a CI")

    lines += ["", "## RMS error of the estimate shown after each tap (tap 5 to the end)", "",
              f"Known true BPM only ({len(known)} sessions).", "",
              "| session | " + " | ".join(names) + " |",
              "|---|" + "---|" * len(names)]
    for s in known:
        lines.append(f"| {s['file']} | " +
                     " | ".join(f"{s['running_rms'][n]:.3f}" for n in names) + " |")
    # Pooled: RMS over every shown estimate from every session in the group.
    for label, group in groups:
        group = [s for s in group if s["bpm"] is not None]
        if group:
            pooled = [np.sqrt(np.mean(np.square(np.concatenate(
                [s["running_error"][n] for s in group])))) for n in names]
            lines.append(f"| **pooled, {label}** | " +
                         " | ".join(f"{v:.3f}" for v in pooled) + " |")

    lines += ["", "## Signed error of the final estimate (all taps)", "",
              "| session | " + " | ".join(names) + " |",
              "|---|" + "---|" * len(names)]
    for s in known:
        lines.append(f"| {s['file']} | " +
                     " | ".join(f"{s['final_error'][n]:+.3f}" for n in names) + " |")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    print(f"\nWrote {args.out}")


if __name__ == "__main__":
    main()
