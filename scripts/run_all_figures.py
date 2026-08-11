#!/usr/bin/env python
"""Generate every figure the manuscript actually uses and save to
figures/{svg,pdf,png}/, under the manuscript's own filenames.

Run from the repository root:
    uv run python scripts/run_all_figures.py

Then copy figures/pdf/*.pdf into the manuscript repo's figures/ directory
(filenames match exactly; no renaming needed).
"""

import subprocess
import sys
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt

matplotlib.use("Agg")  # non-interactive backend for batch rendering

# make the package importable when run without `uv sync` / editable install
REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

DATA_DIR = Path("data")
OUT_DIR = Path("figures")

# Hand-made protocol diagrams (not data-driven) — separate scripts, but part
# of what "every figure the manuscript uses" means.
PROTOCOL_SCRIPTS = [
    "scripts/make_fig2a_protocol.py",
    "scripts/make_fig4b_protocol.py",
]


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

    print(f"\nGenerating {len(PROTOCOL_SCRIPTS)} protocol diagrams...")
    for script in PROTOCOL_SCRIPTS:
        result = subprocess.run([sys.executable, script], cwd=REPO)
        if result.returncode != 0:
            errors.append((script, f"exit code {result.returncode}"))
        else:
            print(f"  ✓  {script}")

    print()
    if errors:
        print(f"Completed with {len(errors)} error(s).")
        sys.exit(1)
    else:
        print(f"All figures saved to {OUT_DIR.resolve()}")


if __name__ == "__main__":
    main()
