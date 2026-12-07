"""Monte Carlo comparison of tap-tempo estimators. Run: python simulate.py

Writes into results/: plots, a Markdown scenario table and summary.json.
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # write files only, no window
import matplotlib.pyplot as plt
import numpy as np

from estimators import ESTIMATORS

SEED = 20261207
TRIALS = 10_000
TAP_COUNTS = list(range(5, 41))
SIGMAS_MS = [10, 20, 40]
MAIN_SIGMA_MS = 20
MAIN_BPM = 120
OTHER_BPMS = [90, 174]
SCENARIOS = ["clean", "late_tap", "missed_beat", "double_tap"]
LAST_TAP_SCENARIOS = ["late_tap_last", "missed_beat_last", "double_tap_last"]
SCENARIO_N = 16
LATE_SHIFT_MS = 150.0
DOUBLE_TAP_GAP_MS = 30.0
RESULTS = Path("results")


def make_taps(rng: np.random.Generator, n: int, period_ms: float,
              sigma_ms: float, scenario: str, model: str = "grid") -> list[float]:
    """n intended beats with Gaussian jitter, then one perturbation.

    model "grid" (main model): t_i = i * period + e_i, errors do not accumulate.
    model "interval" (robustness check): t_i = t_{i-1} + period + e_i, so each
    interval is independent and errors accumulate like a random walk.

    For the plain scenarios the perturbed tap j is chosen uniformly from
    indices 1..n-2, never the first or last tap. The "_last" scenarios hit the
    final tap instead (j is still drawn, so the random stream is the same).
    """
    if model == "grid":
        taps = np.arange(n) * period_ms + rng.normal(0.0, sigma_ms, n)
    else:
        intervals = period_ms + rng.normal(0.0, sigma_ms, n - 1)
        taps = np.concatenate([[0.0], np.cumsum(intervals)])
    j = int(rng.integers(1, n - 1))
    last = n - 1
    if scenario == "late_tap":
        taps[j] += LATE_SHIFT_MS
    elif scenario == "missed_beat":
        taps = np.delete(taps, j)                           # n - 1 taps remain
    elif scenario == "double_tap":
        taps = np.insert(taps, j + 1, taps[j] + DOUBLE_TAP_GAP_MS)  # n + 1 taps
    elif scenario == "late_tap_last":
        taps[last] += LATE_SHIFT_MS
    elif scenario == "missed_beat_last":
        # The beat before the final tap is skipped, so the final interval is
        # ~2 periods. (Deleting the final tap itself would leave clean taps.)
        taps = np.delete(taps, last - 1)                    # n - 1 taps remain
    elif scenario == "double_tap_last":
        taps = np.append(taps, taps[last] + DOUBLE_TAP_GAP_MS)  # n + 1 taps
    return taps.tolist()


def run_cell(scenario: str, bpm: float, sigma_ms: float, n: int,
             model: str = "grid") -> dict:
    """TRIALS trials of one configuration. Every estimator sees the same taps.

    Each cell uses a fresh generator seeded with SEED, so any single cell can be
    reproduced on its own.
    """
    rng = np.random.default_rng(SEED)
    period_ms = 60000.0 / bpm
    estimates = {name: np.empty(TRIALS) for name in ESTIMATORS}
    for trial in range(TRIALS):
        taps = make_taps(rng, n, period_ms, sigma_ms, scenario, model)
        for name, estimator in ESTIMATORS.items():
            estimates[name][trial] = 60000.0 / estimator(taps)  # BPM

    stats = {}
    for name, bpm_estimates in estimates.items():
        error = bpm_estimates - bpm
        stats[name] = {
            "rms_bpm": float(np.sqrt(np.mean(error ** 2))),
            "p95_abs_bpm": float(np.percentile(np.abs(error), 95)),
            "mean_error_bpm": float(np.mean(error)),
        }

    # Diagnostic: in which trials does the robust fit change the plain fit,
    # and is it better or worse in exactly those trials?
    ls_error = estimates["least_squares"] - bpm
    robust_error = estimates["robust_least_squares"] - bpm
    changed = np.abs(robust_error - ls_error) > 1e-9
    stats["robust_vs_least_squares"] = {
        "fraction_of_trials_changed": float(np.mean(changed)),
        "rms_bpm_least_squares_in_changed_trials":
            float(np.sqrt(np.mean(ls_error[changed] ** 2))) if changed.any() else None,
        "rms_bpm_robust_in_changed_trials":
            float(np.sqrt(np.mean(robust_error[changed] ** 2))) if changed.any() else None,
    }
    return {"stats": stats, "estimates": estimates}


def theory_rms_bpm(bpm: float, sigma_ms: float, n: int) -> dict:
    """Closed-form RMS error for independent jitter sigma, converted to BPM.

    first_last: period error = (e_n - e_1)/(n-1), sd = sigma*sqrt(2)/(n-1).
    least_squares: OLS slope sd = sigma*sqrt(12 / (n*(n^2-1))).
    Period -> BPM by first-order (delta method): dBPM = BPM * dPeriod / period.
    """
    period_ms = 60000.0 / bpm
    to_bpm = bpm / period_ms
    return {
        "first_last": to_bpm * sigma_ms * np.sqrt(2) / (n - 1),
        "least_squares": to_bpm * sigma_ms * np.sqrt(12 / (n * (n ** 2 - 1))),
    }


def loglog_slope(tap_counts: list[int], rms: list[float], n_min: int = 10) -> float:
    """Slope of log(RMS) vs log(n) for n >= n_min: RMS ~ n^slope."""
    pairs = [(n, r) for n, r in zip(tap_counts, rms) if n >= n_min]
    x = np.log([n for n, _ in pairs])
    y = np.log([r for _, r in pairs])
    return float(np.polyfit(x, y, 1)[0])


def plot_error_vs_taps(curve: dict, title: str, path: Path) -> None:
    fig, ax = plt.subplots(figsize=(8, 5))
    for name, marker in zip(ESTIMATORS, "osvd^P"):
        ax.plot(TAP_COUNTS, curve[name], marker=marker, markersize=4, label=name)
    ax.set_yscale("log")
    ax.set_xlabel("Number of taps n")
    ax.set_ylabel("RMS BPM error (BPM)")
    ax.set_title(title)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(path, dpi=120)
    plt.close(fig)


def scenario_table(results: dict, scenarios: list[str], model: str = "grid") -> str:
    """Markdown table: rows = estimators, columns = scenarios, "RMS / p95"."""
    lines = [
        f"RMS / p95 absolute BPM error, {model} model. n = {SCENARIO_N} intended taps, "
        f"{MAIN_BPM} BPM, sigma = {MAIN_SIGMA_MS} ms, {TRIALS} trials, seed {SEED}.",
        "",
        "| estimator | " + " | ".join(scenarios) + " |",
        "|---|" + "---|" * len(scenarios),
    ]
    for name in ESTIMATORS:
        cells = [f"{results[s][name]['rms_bpm']:.3f} / "
                 f"{results[s][name]['p95_abs_bpm']:.3f}" for s in scenarios]
        lines.append(f"| {name} | " + " | ".join(cells) + " |")
    return "\n".join(lines) + "\n"


def main() -> None:
    print(f"Random seed: {SEED}")
    RESULTS.mkdir(exist_ok=True)
    summary = {
        "seed": SEED,
        "trials": TRIALS,
        "tap_counts": TAP_COUNTS,
        "late_shift_ms": LATE_SHIFT_MS,
        "double_tap_gap_ms": DOUBLE_TAP_GAP_MS,
        "clean_vs_n": {},       # [bpm][sigma][estimator] -> list of stats, one per n in tap_counts
        "scenarios": {},        # [scenario][estimator] -> stats, n=16, sigma 20, 120 BPM
        "n5_vs_n6_mixxx_iqm_vs_first_last": {},
        "scenarios_last": {},   # [scenario][estimator] -> stats, n=16, sigma 20, 120 BPM
        "interval_model_clean_vs_n": {},  # [estimator] -> list of stats per n, 120 BPM, sigma 20
        "interval_model_scenarios": {},   # [scenario][estimator] -> stats, n=16, sigma 20, 120 BPM
    }

    # 1. Clean taps, error vs n: three sigmas at 120 BPM, main sigma at 90/174 BPM.
    configs = [(MAIN_BPM, s) for s in SIGMAS_MS] + [(b, MAIN_SIGMA_MS) for b in OTHER_BPMS]
    for bpm, sigma in configs:
        print(f"clean, {bpm} BPM, sigma {sigma} ms ...")
        per_estimator = {name: [] for name in ESTIMATORS}
        per_estimator["robust_vs_least_squares"] = []
        for n in TAP_COUNTS:
            cell = run_cell("clean", bpm, sigma, n)
            for name in per_estimator:
                per_estimator[name].append(cell["stats"][name])
            # n=5 is where Mixxx first shows a BPM; compare IQM and first_last
            # trial by trial there and one tap later.
            if bpm == MAIN_BPM and sigma == MAIN_SIGMA_MS and n in (5, 6):
                diff = np.abs(cell["estimates"]["mixxx_iqm"] - cell["estimates"]["first_last"])
                summary["n5_vs_n6_mixxx_iqm_vs_first_last"][f"n{n}"] = {
                    "max_abs_difference_bpm": float(diff.max()),
                    "fraction_of_trials_differing_by_more_than_1e-9_bpm":
                        float(np.mean(diff > 1e-9)),
                    "mixxx_iqm": cell["stats"]["mixxx_iqm"],
                    "first_last": cell["stats"]["first_last"],
                }
        per_estimator["theory_rms_bpm"] = [theory_rms_bpm(bpm, sigma, n) for n in TAP_COUNTS]
        per_estimator["loglog_slope_n10_to_40"] = {
            name: loglog_slope(TAP_COUNTS, [s["rms_bpm"] for s in per_estimator[name]])
            for name in ESTIMATORS}
        summary["clean_vs_n"].setdefault(str(bpm), {})[str(sigma)] = per_estimator
        if bpm == MAIN_BPM:
            curve = {name: [s["rms_bpm"] for s in per_estimator[name]] for name in ESTIMATORS}
            plot_error_vs_taps(curve,
                               f"Clean taps, {MAIN_BPM} BPM, jitter sigma = {sigma} ms, "
                               f"{TRIALS} trials per point",
                               RESULTS / f"error_vs_taps_clean_sigma{sigma}.png")

    # 2. Scenario table at n=16, sigma 20 ms, 120 BPM.
    for scenario in SCENARIOS:
        print(f"scenario {scenario}, n={SCENARIO_N} ...")
        summary["scenarios"][scenario] = run_cell(
            scenario, MAIN_BPM, MAIN_SIGMA_MS, SCENARIO_N)["stats"]

    table = scenario_table(summary["scenarios"], SCENARIOS)
    (RESULTS / f"scenarios_n{SCENARIO_N}_sigma{MAIN_SIGMA_MS}.md").write_text(table)

    # 3. Same, but the perturbation hits the final tap.
    for scenario in LAST_TAP_SCENARIOS:
        print(f"scenario {scenario}, n={SCENARIO_N} ...")
        summary["scenarios_last"][scenario] = run_cell(
            scenario, MAIN_BPM, MAIN_SIGMA_MS, SCENARIO_N)["stats"]
    last_table = scenario_table(summary["scenarios_last"], LAST_TAP_SCENARIOS)
    (RESULTS / f"scenarios_last_n{SCENARIO_N}_sigma{MAIN_SIGMA_MS}.md").write_text(last_table)

    # 4. All scenarios again under the interval (random-walk) model, n=16.
    all_scenarios = SCENARIOS + LAST_TAP_SCENARIOS
    for scenario in all_scenarios:
        print(f"interval model, scenario {scenario}, n={SCENARIO_N} ...")
        summary["interval_model_scenarios"][scenario] = run_cell(
            scenario, MAIN_BPM, MAIN_SIGMA_MS, SCENARIO_N, model="interval")["stats"]
    interval_table = scenario_table(summary["interval_model_scenarios"], all_scenarios,
                                    model="interval")
    (RESULTS / f"scenarios_interval_model_n{SCENARIO_N}_sigma{MAIN_SIGMA_MS}.md").write_text(
        interval_table)

    # 5. Robustness check: clean taps under the interval (random-walk) model.
    print(f"interval model, clean, {MAIN_BPM} BPM, sigma {MAIN_SIGMA_MS} ms ...")
    per_estimator = {name: [] for name in ESTIMATORS}
    for n in TAP_COUNTS:
        cell = run_cell("clean", MAIN_BPM, MAIN_SIGMA_MS, n, model="interval")
        for name in ESTIMATORS:
            per_estimator[name].append(cell["stats"][name])
    per_estimator["loglog_slope_n10_to_40"] = {
        name: loglog_slope(TAP_COUNTS, [s["rms_bpm"] for s in per_estimator[name]])
        for name in ESTIMATORS}
    summary["interval_model_clean_vs_n"] = per_estimator
    curve = {name: [s["rms_bpm"] for s in per_estimator[name]] for name in ESTIMATORS}
    plot_error_vs_taps(curve,
                       f"Interval model (robustness check), clean taps, {MAIN_BPM} BPM, "
                       f"sigma = {MAIN_SIGMA_MS} ms",
                       RESULTS / f"error_vs_taps_interval_model_sigma{MAIN_SIGMA_MS}.png")

    (RESULTS / "summary.json").write_text(json.dumps(summary, indent=2))
    print()
    print(table)
    print(last_table)
    print(interval_table)


if __name__ == "__main__":
    main()
