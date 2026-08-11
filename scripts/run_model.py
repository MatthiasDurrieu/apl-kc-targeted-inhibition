#!/usr/bin/env python
"""Run the Mushroom Body simulation and optionally export results to Excel.

Usage (from repo root):
    uv run python scripts/run_model.py
    uv run python scripts/run_model.py --save-xlsx
    uv run python scripts/run_model.py --config path/to/config.toml
"""

import argparse
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")


def main():
    parser = argparse.ArgumentParser(description="Run Mushroom Body simulation")
    parser.add_argument("--config", default="configs/default.toml",
                        help="Path to TOML config file (default: configs/default.toml)")
    parser.add_argument("--save-csv", action="store_true",
                        help="Export the Python run to data/model_output/python_run.csv "
                             "(does not overwrite the stored R reference outputs)")
    parser.add_argument("--trials", type=int, default=None,
                        help="Override number of simulated flies")
    parser.add_argument("--cycles", type=int, default=None,
                        help="Override number of training cycles")
    parser.add_argument("--jobs", type=int, default=None,
                        help="Override n_jobs (-1 = all cores, 1 = serial)")
    args = parser.parse_args()

    cfg_path = Path(args.config)
    if not cfg_path.exists():
        print(f"ERROR: config file not found: {cfg_path.resolve()}")
        sys.exit(1)

    from apl_kc_targeted_inhibition.model import (
        SimConfig, run_simulation, results_to_dataframe, summary_stats
    )

    cfg = SimConfig.from_toml(cfg_path)
    if args.trials is not None:
        cfg.trials = args.trials
    if args.cycles is not None:
        cfg.cycles = args.cycles
    if args.jobs is not None:
        cfg.n_jobs = args.jobs

    print(f"Config: {cfg_path}")
    print(f"  trials={cfg.trials}, cycles={cfg.cycles}, n_kc={cfg.n_kc}, "
          f"n_jobs={cfg.n_jobs}")
    print()

    t0 = time.perf_counter()
    results = run_simulation(cfg)
    elapsed = time.perf_counter() - t0

    df = results_to_dataframe(results)
    print(f"Simulation complete in {elapsed:.1f}s  "
          f"({len(df)} records, {cfg.trials} flies × {cfg.cycles} cycles × 6 protocols)\n")

    print(summary_stats(df).to_string(index=False))

    if args.save_csv:
        out = Path("data") / "model_output" / "python_run.csv"
        out.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(out, index=False)
        print(f"\nSaved → {out.resolve()}")


if __name__ == "__main__":
    main()
