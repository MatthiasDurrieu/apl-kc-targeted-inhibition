#!/usr/bin/env python
"""Generate the Supplementary Fig S1 dataset (gradual-acquisition control).

Runs the model with no KC modulation but a sub-maximal CS+ learning rate
(configs/supp1_gradual_lr.toml), so ordinary CS+/US plasticity accumulates
across trials.  Seeded per fly, so reproducible.

Output: data/model_output/model_supp1_gradual.csv

Usage:  uv run python scripts/make_supp1_data.py
"""
from pathlib import Path

from apl_kc_targeted_inhibition.model import (
    SimConfig, run_simulation, results_to_dataframe,
)


def main() -> None:
    cfg = SimConfig.from_toml("configs/supp1_gradual_lr.toml")
    df = results_to_dataframe(run_simulation(cfg))
    out = Path("data/model_output/model_supp1_gradual.csv")
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False)
    print(f"configs/supp1_gradual_lr.toml  ->  {out}  ({len(df)} rows)")


if __name__ == "__main__":
    main()
