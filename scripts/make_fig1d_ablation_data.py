#!/usr/bin/env python
"""Simulate the four model variants of Fig 1d (Current Biology version) and
store them in data/model_output/model_fig1d_ablation.csv.

The four variants are cells of the Fig 1S1 grid (scripts/make_supp5.py, same
parameters and seeds):
  sparse      = sparse coding alone, throughout training          (1S1 b; Fig 1c base model)
  targeted    = targeted KC modulation alone, only during CS-     (1S1 e)
  both_all    = both mechanisms, targeted modulation in CS+ and CS- (1S1 f)
  both_csm    = both mechanisms, targeted modulation only in CS-  (1S1 g; full model)

Run:  uv run python scripts/make_fig1d_ablation_data.py
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from make_supp5 import GRID, run_cell  # noqa: E402

VARIANTS = {"sparse": (0, 0), "targeted": (1, 1), "both_all": (2, 0), "both_csm": (2, 1)}


def main():
    out = []
    for name, cell in VARIANTS.items():
        print(f"  simulating {name} (1S1 cell {cell}) ...", flush=True)
        df = run_cell(GRID[cell])
        df = df[df["Protocol"].isin(["DC", "NF", "NP"])].copy()
        df["Variant"] = name
        out.append(df)
    df = pd.concat(out, ignore_index=True)
    p = Path("data/model_output/model_fig1d_ablation.csv")
    df.to_csv(p, index=False)
    print(f"Saved {len(df)} rows -> {p}")


if __name__ == "__main__":
    main()
