"""Record a tapping session. Spacebar = tap, Escape = save and quit.

Usage: python tap_recording/record_taps.py --name alice --bpm 124

Saves tap_recording/data/<name>_<bpm>_<n>.csv, one timestamp (ms, from
time.perf_counter) per line. If that file already exists, _2, _3, ... is added
so earlier sessions are never overwritten.
"""

import argparse
import time
import tkinter as tk
from pathlib import Path

DATA_DIR = Path(__file__).resolve().parent / "data"


def save_session(taps_ms: list[float], name: str, bpm: float, data_dir: Path) -> Path:
    data_dir.mkdir(parents=True, exist_ok=True)
    stem = f"{name}_{bpm:g}_{len(taps_ms)}"
    path = data_dir / f"{stem}.csv"
    suffix = 2
    while path.exists():
        path = data_dir / f"{stem}_{suffix}.csv"
        suffix += 1
    path.write_text("".join(f"{t!r}\n" for t in taps_ms))
    return path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--name", required=True, help="tapper name (no spaces)")
    parser.add_argument("--bpm", required=True, type=float, help="true tempo you tap to")
    args = parser.parse_args()
    if "_" in args.name or " " in args.name:
        parser.error("--name must not contain '_' or spaces (it is part of the file name)")

    taps_ms: list[float] = []
    key_is_down = False   # ignore keyboard auto-repeat while space is held

    root = tk.Tk()
    root.title("Tap recorder")
    label = tk.Label(root, font=("Segoe UI", 16), padx=40, pady=30,
                     text=f"Tap SPACE along to {args.bpm:g} BPM\nESC = save and quit\n\nTaps: 0")
    label.pack()

    def on_space_down(event: tk.Event) -> None:
        nonlocal key_is_down
        now_ms = time.perf_counter() * 1000.0   # read the clock first
        if key_is_down:
            return
        key_is_down = True
        taps_ms.append(now_ms)
        label.config(text=f"Tap SPACE along to {args.bpm:g} BPM\nESC = save and quit\n\n"
                          f"Taps: {len(taps_ms)}")

    def on_space_up(event: tk.Event) -> None:
        nonlocal key_is_down
        key_is_down = False

    def on_escape(event: tk.Event) -> None:
        if taps_ms:
            print(f"Saved {len(taps_ms)} taps to {save_session(taps_ms, args.name, args.bpm, DATA_DIR)}")
        else:
            print("No taps recorded; nothing saved.")
        root.destroy()

    root.bind("<KeyPress-space>", on_space_down)
    root.bind("<KeyRelease-space>", on_space_up)
    root.bind("<Escape>", on_escape)
    root.focus_force()
    root.mainloop()


if __name__ == "__main__":
    main()
