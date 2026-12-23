# Two implementations of targeted CS− inhibition

Compares the paper model, **KC gain modulation** (variant `A`), with **KC firing
probability modulation** (variant `FPr_0.1_0.05_G1_1.0`, the one shown in the paper,
picked from a 32-variant grid). Produces Figure S4 (`supp_mechanism_S7.*`).
Run from the repo root with `uv run --with scipy --with pandas python <script>`.

| File | Role |
|---|---|
| `fp_sweep.py` (arg `6` → APL silenced in-phase variant `_silP6`) | gain modulation, intact + APL silencing → `fp_li*.csv`, `fp_active.csv` |
| `fpr_sweep.py` | firing probability modulation grid → `fpr_li.csv`, `fpr_active.csv` |
| `fpo_sweep.py` | FP-only reference variants (used by `fpr_score.py` only) → `fpo_li.csv`, `fpo_active.csv` |
| `d2r_sweep.py kd` | Dop2R knockdown in APL, both mechanisms → `d2kd_li.csv`, `d2kd_active.csv`, `d2kd_summary.csv` |
| `fpr_score.py` | grades both mechanisms against literature/data (provenance for text claims) → `fpr_scorecard.csv`, `fpr_counts*.csv`, `fpr_rl.csv`, `fpr_quartiles.csv`, `fpr_active_summary.csv` |
| `make_supp_mechanism_S7.py` | the figure → `supp_mechanism_S7.{pdf,png}`, `supp_mechanism_S7_stats.csv` |
| `fp_STATE.md` | running log of how the comparison was set up |

Run order: `fp_sweep.py`, `fp_sweep.py 6`, `fpr_sweep.py`, `fpo_sweep.py`,
`d2r_sweep.py kd`, then `fpr_score.py` and `make_supp_mechanism_S7.py`.

Full grids (`fp_li.csv`, `fp_li_silP6.csv`, `fpr_li.csv`, `fpo_li.csv`, `*_active.csv`)
are gitignored; the sweeps rewrite them plus the committed trimmed copies
`fp_li_paper.csv`, `fp_li_silP6_paper.csv`, `fpr_li_paper.csv`. The figure runs from
the trimmed copies; `fpr_score.py` needs the full grids (rerun the sweeps first).
`archive/` (gitignored) holds superseded exploratory scripts and outputs.
