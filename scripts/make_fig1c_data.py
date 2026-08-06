#!/usr/bin/env python
"""Generate the two Figure 1c datasets from the Python model (reproducible).

Left  panel — Traditional model      : configs/traditional_model.toml  (KC modulation OFF)
Right panel — KC activity modulation  : configs/default.toml           (KC modulation ON)

Both use the same base parameters; only the KC-modulation rates differ, so the
panels form a clean "without vs with" contrast.  run_one_fly is seeded per fly
(seed=trial index), so results are reproducible.

Outputs (CSV, one row per fly × cycle × protocol):
    data/model_output/model_fig1c_traditional.csv
    data/model_output/model_fig1c_kc_modulation.csv

Usage:
    uv run python scripts/make_fig1c_data.py
"""
from pathlib import Path

from apl_kc_targeted_inhibition.model import (
    SimConfig, run_simulation, results_to_dataframe,
)

RUNS = [
    ("configs/traditional_model.toml", "data/model_output/model_fig1c_traditional.csv"),
    ("configs/default.toml",           "data/model_output/model_fig1c_kc_modulation.csv"),
]


def main() -> None:
    for cfg_path, out in RUNS:
        cfg = SimConfig.from_toml(cfg_path)
        df = results_to_dataframe(run_simulation(cfg))
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(out, index=False)
        print(f"{cfg_path}  ->  {out}  ({len(df)} rows, {cfg.trials} flies)")


if __name__ == "__main__":
    main()
