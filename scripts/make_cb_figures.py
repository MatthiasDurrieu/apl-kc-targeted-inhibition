#!/usr/bin/env python
"""Render only the Current Biology-version figures (Fig 1d ablation, Fig 2
with FND 1 vs 5 cycles) to figures/{svg,pdf,png}/.
Needs data/model_output/model_fig1d_ablation.csv
(scripts/make_fig1d_ablation_data.py).
Run:  uv run python scripts/make_cb_figures.py"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from apl_kc_targeted_inhibition.figures import FIGURES, load_all_data, save_figure  # noqa

data = load_all_data(Path("data"))
for name in ("fig1d_ablation_cb", "fig2_results_cb"):
    fig = FIGURES[name](data)
    save_figure(fig, name, out_dir=Path("figures"))
    plt.close(fig)
    print("saved", name)
