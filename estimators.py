"""Four estimators of the beat period (ms) from a list of tap timestamps (ms).

Every estimator takes the full list of tap times for one tapping session and
returns the estimated beat period in milliseconds. BPM = 60000 / period.
"""

from collections import deque
from collections.abc import Sequence

import numpy as np

# Constants copied from mixxx/src/engine/controls/bpmcontrol.cpp
MIXXX_FILTER_LENGTH = 80          # kBpmTapFilterLength
MIXXX_MAX_INTERVAL_MS = 2000.0    # kBpmTapMaxInterval = 60 s / kBpmTapMin (30 BPM)


class MovingInterquartileMean:
    """Line-by-line port of mixxx/src/util/movinginterquartilemean.cpp."""

    def __init__(self, list_length: int) -> None:
        self.capacity = list_length
        self.sorted_values: list[float] = []   # m_list: kept sorted
        self.queue: deque[float] = deque()     # m_queue: insertion order
        self.last_mean = 0.0                   # m_dMean

    def insert(self, value: float) -> float:
        # Window full: remove the oldest value from the sorted list.
        # (C++: m_list.erase(lower_bound(..., m_queue.front())); equal values
        # are interchangeable, so list.remove() of the first equal one matches.)
        if len(self.sorted_values) == self.capacity:
            self.sorted_values.remove(self.queue.popleft())
        # Insert at std::lower_bound position, i.e. before any equal values.
        position = 0
        while position < len(self.sorted_values) and self.sorted_values[position] < value:
            position += 1
        self.sorted_values.insert(position, value)
        self.queue.append(value)
        self.last_mean = self.calc_mean()
        return self.last_mean

    def clear(self) -> None:
        self.sorted_values.clear()
        self.queue.clear()

    def mean(self) -> float:
        if not self.sorted_values:
            return self.last_mean
        return self.calc_mean()

    def size(self) -> int:
        return len(self.sorted_values)

    def calc_mean(self) -> float:
        values = self.sorted_values
        list_size = len(values)
        if list_size <= 4:
            return sum(values) / list_size
        if list_size % 4 == 0:
            quartile_size = list_size // 4
            middle = values[quartile_size:list_size - quartile_size]
            return sum(middle) / len(middle)
        # Not divisible by 4: the two boundary values get fractional weight.
        # https://en.wikipedia.org/wiki/Interquartile_mean#Dataset_not_divisible_by_four
        quartile_size = list_size / 4.0
        inter_quartile_range = 2 * quartile_size
        n_full_values = list_size - 2 * int(quartile_size) - 2
        quartile_weight = (inter_quartile_range - n_full_values) / 2
        first = int(quartile_size)
        total = values[first] * quartile_weight
        total += sum(values[first + 1:first + 1 + n_full_values])
        total += values[first + 1 + n_full_values] * quartile_weight
        return total / inter_quartile_range


def mixxx_iqm(taps: Sequence[float]) -> float:
    """Port of TapFilter::tap() feeding MovingInterquartileMean.

    The first tap only starts the timer (equivalent to the >2 s reset that
    precedes any real tapping session). An interval > 2000 ms clears the filter
    and is discarded; an interval <= 2000 ms is inserted. Returns the mean after
    the last tap. It does NOT apply bpmcontrol's "numSamples >= 4" display gate;
    callers that need it can check len(taps) themselves.
    Returns nan if the filter is empty (no valid interval).
    """
    iqm = MovingInterquartileMean(MIXXX_FILTER_LENGTH)
    average = float("nan")
    for previous, current in zip(taps[:-1], taps[1:]):
        elapsed = current - previous
        if elapsed <= MIXXX_MAX_INTERVAL_MS:
            average = iqm.insert(elapsed)
        else:
            iqm.clear()
            average = float("nan")
    return average


def first_last(taps: Sequence[float]) -> float:
    """(t_n - t_1) / (n - 1)."""
    return (taps[-1] - taps[0]) / (len(taps) - 1)


def truncated_mean(taps: Sequence[float]) -> float:
    """Mean of consecutive intervals after dropping the lowest and highest 10%.

    The number dropped at each end is floor(10% of the interval count), so with
    fewer than 10 intervals nothing is dropped and this is the plain mean
    (identical to first_last). Tests the "drop fewer data points" idea in #10010.
    """
    intervals = sorted(np.diff(taps))
    drop = len(intervals) // 10
    kept = intervals[drop:len(intervals) - drop]
    return float(sum(kept) / len(kept))


def robust_mean(taps: Sequence[float]) -> float:
    """Mean period after handling extra taps and missed beats.

    m = median of the raw intervals. Then, walking through the intervals in order:
    1. Extra (double) tap: an interval shorter than 0.5 * m means the tap that
       ends it is an extra tap. That tap is removed, so its interval is merged
       into the next one (30 + 470 -> 500). An extra tap at the very end has no
       next interval and is simply removed.
    2. The remaining intervals, with r = interval / m:
       - 0.5 <= r <= 1.5: a normal interval, counts as 1 beat.
       - 1.5 <  r <= 2.5: a missed beat, counts as 2 beats.
       - r > 2.5 (long pauses): dropped.
    Returns (total duration of kept intervals) / (total beats they span).
    With no irregular intervals this equals first_last exactly.
    """
    intervals = np.diff(taps)
    m = np.median(intervals)

    merged = []
    carried = 0.0          # time from removed extra taps, added to the next interval
    for interval in intervals:
        interval += carried
        carried = 0.0
        if interval < 0.5 * m:
            carried = interval
        else:
            merged.append(interval)

    kept_duration = 0.0
    kept_beats = 0
    for interval in merged:
        r = interval / m
        if 0.5 <= r <= 1.5:
            kept_duration += interval
            kept_beats += 1
        elif 1.5 < r <= 2.5:
            kept_duration += interval
            kept_beats += 2
    return float(kept_duration / kept_beats)


def least_squares(taps: Sequence[float]) -> float:
    """Slope of the ordinary least-squares line through (tap index, tap time)."""
    return float(np.polyfit(range(len(taps)), taps, 1)[0])


def robust_least_squares(taps: Sequence[float]) -> float:
    """Least squares after assigning beat indices and dropping bad taps.

    Rules:
    1. Rough period p = median of the tap intervals.
    2. Beat index: the first tap is beat 0; each next tap's index is the previous
       index plus round(interval / p). So a missed beat (interval ~2p) skips one
       index. A tap less than p/2 after the previous one rounds to 0: it is
       treated as an accidental double tap and dropped.
       (Indices are built interval by interval, not as round((t_i - t_1) / p),
       because the error in p grows with distance from t_1 and misnumbers
       later taps on long runs. See README.)
    3. Fit a line (beat index -> time) to the remaining taps, and drop taps whose
       residual from that line is more than 0.25 * p.
    4. Refit on the kept taps; the slope is the period.
    """
    t = np.asarray(taps, dtype=float)
    p = np.median(np.diff(t))

    beat_steps = np.round(np.diff(t) / p)
    keep = np.concatenate([[True], beat_steps > 0])          # drop double taps
    indices = np.concatenate([[0.0], np.cumsum(beat_steps)])
    t, indices = t[keep], indices[keep]

    slope, intercept = np.polyfit(indices, t, 1)
    residuals = t - (slope * indices + intercept)
    keep = np.abs(residuals) <= 0.25 * p
    return float(np.polyfit(indices[keep], t[keep], 1)[0])


ESTIMATORS = {
    "mixxx_iqm": mixxx_iqm,
    "first_last": first_last,
    "truncated_mean": truncated_mean,
    "least_squares": least_squares,
    "robust_least_squares": robust_least_squares,
    "robust_mean": robust_mean,
}
