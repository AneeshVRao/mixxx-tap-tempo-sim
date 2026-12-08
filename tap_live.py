"""Live tap tempo: tap along to any music and compare three BPM methods.

Usage: python tap_live.py --name alice [--bpm 128]

Spacebar = tap, Escape = show final BPMs and save, Escape again = quit.
From the 5th tap, the window shows the BPM from mixxx_iqm (what Mixxx uses
today), robust_mean and robust_least_squares. A pause over 2 seconds starts a
new session, as in Mixxx. With --bpm, each method's error is shown too.

Taps are saved to tap_recording/data/<name>_<bpm>_live_<timestamp>.csv with
--bpm, or <name>_live_<timestamp>.csv without it (true BPM unknown), one
timestamp (ms, from time.perf_counter) per line, like record_taps.py.
"""

import argparse
import time
import tkinter as tk
from pathlib import Path

from estimators import (MIXXX_MAX_INTERVAL_MS, mixxx_iqm, robust_least_squares,
                        robust_mean)

DATA_DIR = Path(__file__).resolve().parent / "tap_recording" / "data"
FIRST_SHOWN_TAP = 5     # Mixxx shows a BPM from the 5th tap (4 intervals)
METHODS = {"mixxx_iqm": mixxx_iqm, "robust_mean": robust_mean,
           "robust_least_squares": robust_least_squares}


def bpm_estimates(segment: list[float]) -> dict[str, float]:
    """BPM from each method, using only the taps since the last reset."""
    return {name: 60000.0 / method(segment) for name, method in METHODS.items()}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--name", required=True, help="your name (no spaces or '_')")
    parser.add_argument("--bpm", type=float, help="true BPM of the track, if you know it")
    args = parser.parse_args()
    if "_" in args.name or " " in args.name:
        parser.error("--name must not contain '_' or spaces (it is part of the file name)")

    all_taps: list[float] = []     # everything, saved to the CSV
    segment: list[float] = []      # taps since the last reset, used for the BPM
    key_is_down = False            # ignore keyboard auto-repeat while space is held
    finished = False

    root = tk.Tk()
    root.title("Live tap tempo")
    status = tk.Label(root, font=("Segoe UI", 16), padx=20, pady=10,
                      text="Tap SPACE along to the music. ESC = finish and save.")
    status.pack()
    columns = tk.Frame(root, padx=20, pady=10)
    columns.pack()
    values = {}
    for column, name in enumerate(METHODS):
        tk.Label(columns, text=name, font=("Segoe UI", 14)).grid(row=0, column=column, padx=25)
        values[name] = tk.Label(columns, text="--", font=("Segoe UI", 40, "bold"))
        values[name].grid(row=1, column=column, padx=25)
    errors = {}
    if args.bpm is not None:
        for column, name in enumerate(METHODS):
            errors[name] = tk.Label(columns, text="", font=("Segoe UI", 14))
            errors[name].grid(row=2, column=column)

    def show(segment_taps: list[float]) -> None:
        if len(segment_taps) < FIRST_SHOWN_TAP:
            for name in METHODS:
                values[name].config(text="--")
                if errors:
                    errors[name].config(text="")
            return
        for name, bpm in bpm_estimates(segment_taps).items():
            values[name].config(text=f"{bpm:.2f}")
            if errors:
                errors[name].config(text=f"error {bpm - args.bpm:+.2f} BPM")

    def on_space_down(event: tk.Event) -> None:
        nonlocal key_is_down
        now_ms = time.perf_counter() * 1000.0   # read the clock first
        if key_is_down or finished:
            return
        key_is_down = True
        message = ""
        if segment and now_ms - segment[-1] > MIXXX_MAX_INTERVAL_MS:
            segment.clear()                     # same reset rule as Mixxx's TapFilter
            message = "Pause over 2 s: new session started. "
        all_taps.append(now_ms)
        segment.append(now_ms)
        if len(segment) < FIRST_SHOWN_TAP:
            message += f"BPM shown from tap {FIRST_SHOWN_TAP}. "
        status.config(text=f"{message}Taps: {len(segment)} (total {len(all_taps)})")
        show(segment)

    def on_space_up(event: tk.Event) -> None:
        nonlocal key_is_down
        key_is_down = False

    def on_escape(event: tk.Event) -> None:
        nonlocal finished
        if finished:
            root.destroy()
            return
        finished = True
        if not all_taps:
            print("No taps recorded; nothing saved.")
            root.destroy()
            return
        DATA_DIR.mkdir(parents=True, exist_ok=True)
        bpm_part = "" if args.bpm is None else f"{args.bpm:g}_"   # analysis reads the BPM from here
        path = DATA_DIR / f"{args.name}_{bpm_part}live_{time.strftime('%Y%m%d-%H%M%S')}.csv"
        path.write_text("".join(f"{t!r}\n" for t in all_taps))
        show(segment)
        lines = [f"FINAL (last session, {len(segment)} taps)"]
        if len(segment) >= FIRST_SHOWN_TAP:
            lines += [f"  {name}: {bpm:.2f} BPM" for name, bpm in bpm_estimates(segment).items()]
        else:
            lines.append(f"  fewer than {FIRST_SHOWN_TAP} taps: no BPM")
        lines.append(f"Saved {len(all_taps)} taps to {path}")
        print("\n".join(lines))
        status.config(text=f"FINAL. Saved {len(all_taps)} taps to\n{path}\nESC = quit")

    root.bind("<KeyPress-space>", on_space_down)
    root.bind("<KeyRelease-space>", on_space_up)
    root.bind("<Escape>", on_escape)
    root.focus_force()
    root.mainloop()


if __name__ == "__main__":
    main()
