#!/usr/bin/env python
"""Generate all publication figures and save to figures/{svg,pdf,png}/.

Run from the repository root:
    uv run python scripts/run_all_figures.py
"""

import sys
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt

matplotlib.use("Agg")  # non-interactive backend for batch rendering

# make the package importable when run without `uv sync` / editable install
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

DATA_DIR = Path("data")
OUT_DIR = Path("figures")


def main():
    if not DATA_DIR.exists():
        print(f"ERROR: data directory not found at {DATA_DIR.resolve()}")
        print("Run this script from the repository root.")
        sys.exit(1)

    # Import here so the Agg backend is already set
    from apl_kc_targeted_inhibition.figures import FIGURES, load_all_data, save_figure

    print("Loading data...")
    data = load_all_data(DATA_DIR)

    print(f"Generating {len(FIGURES)} figures → {OUT_DIR}/{{svg,pdf,png}}/\n")
    errors = []
    for name, fn in FIGURES.items():
        try:
            fig = fn(data)
            save_figure(fig, name, out_dir=OUT_DIR)
            plt.close(fig)
            print(f"  ✓  {name}")
        except Exception as exc:
            print(f"  ✗  {name}: {exc}")
            errors.append((name, exc))

    print()
    if errors:
        print(f"Completed with {len(errors)} error(s).")
        sys.exit(1)
    else:
        print(f"All figures saved to {OUT_DIR.resolve()}")


if __name__ == "__main__":
    main()
