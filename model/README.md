# Mushroom Body Learning Model

Python OOP port of the R model (`R/model/LearningModel_3_2_MBONS.R`) described in:

> *Targeted inhibition through repetition solves ambiguous olfactory learning situations in Drosophila*

---

## Quick start

```python
from apl_kc_targeted_inhibition.model import SimConfig, run_simulation, results_to_dataframe

cfg = SimConfig.from_toml("configs/default.toml")  # or SimConfig() for the same defaults
results = run_simulation(cfg)                     # parallel across 100 flies
df = results_to_dataframe(results)
print(df.groupby(["Protocol", "NbCycles"])["IP"].mean().unstack())
```

Or from the command line:

```bash
uv run python scripts/run_model.py
```

---

## Architecture

```
src/apl_kc_targeted_inhibition/model/
├── config.py        SimConfig dataclass; loads configs/*.toml
├── odor.py          OdorPattern, OdorGenerator (CompoundGen + OdorSimulator)
├── mushroom_body.py MushroomBody (PN→KC matrix), MBState, ProcessResult
├── paradigm.py      Protocol enum (DC, NF, NP, PF, PP, SS), TrialResult
├── simulation.py    run_one_fly(), run_simulation() (joblib parallel)
└── analysis.py      results_to_dataframe(), summary_stats()
```

Configuration lives in `configs/`; `configs/default.toml` is the parameter set
cited in the manuscript Methods and used for every model figure in the paper.

---

## Biological background

The model simulates the *Drosophila* Mushroom Body (MB), the brain region
responsible for olfactory associative learning.

```
Odor → Glomeruli (GL=49)
          ↓ (PNout=3 PNs each)
     Projection Neurons (PN=147)
          ↓ (sparse random connectivity, p=0.046)
     Kenyon Cells (KC=2000, ~9% active per odor)
          ↓                     ↑
     MBON_approach         APL (global divisive inhibition)
     MBON_avoidance        (APL_coef grows with CS− exposure)
```

**Key mechanism — targeted inhibition through repetition:**  
Each CS− presentation depresses the synaptic weights (`KcCoef`) of the KCs
active for that odor (`CR_CSminus = 0.3`). Across training cycles this
selectively silences the KC population that represents the unreinforced odor,
allowing the network to disambiguate compound stimuli (NF / NP paradigms)
that share components with the reinforced odor (CS+).

---

## Conditioning paradigms

| Protocol | CS+      | CS−  | Performance index |
|----------|----------|------|-------------------|
| DC       | A        | B    | Choice(B) − Choice(A) |
| NF       | A        | AB   | Choice(AB) − Choice(A) |
| NP       | A, B     | AB   | mean(Choice(AB)−A, Choice(AB)−B) |
| PF       | AB       | A    | Choice(A) − Choice(AB) |
| PP       | AB       | A, B | mean(Choice(A)−AB, Choice(B)−AB) |
| SS       | C1       | C2   | Choice(C2) − Choice(C1) |

A, B = independent odors; AB = compound of A+B; C1, C2 = similar odors controlled by `pa`.

---

## Parameters

All parameters are in `configs/default.toml`. Key ones:

| Parameter | Default | Meaning |
|-----------|---------|---------|
| `n_kc` | 2000 | Kenyon Cell count |
| `connect` | 0.046 | PN→KC connection probability (~6.8 PNs per KC) |
| `papl_cs_plus` | 6.0 | APL inhibition strength during CS+ (identical to CS−) |
| `papl_cs_minus` | 6.0 | APL inhibition strength during CS− |
| `spike_threshold` | 1.2 | KC spike threshold (7.0% KCs active for an element, 9.8% for the compound) |
| `cr_cs_minus` | 0.10 | KC output-gain depression rate for CS− (targeted inhibition) |
| `cr_cs_plus` | 0.0 | KC potentiation rate for CS+ (off in the paper model) |
| `lr_cs_plus` | 1.0 | MBON_approach depression rate for CS+ |
| `cycles` | 5 | Training repetitions |
| `trials` | 100 | Simulated flies |
| `pa` | 0.8 | GL overlap between C1 and C2 (SS paradigm) |
| `n_jobs` | −1 | Parallel workers (−1 = all cores) |

---

## Reproducing paper figures

The simulation outputs (`DataSim`) are precomputed and stored as CSV files in
`data/model_output/` (see `data/README.md`); the original `.xlsx` workbooks
are kept, untouched, in `data/legacy/` for provenance only — no script reads
from there. These are the R-model reference outputs; the Python port
reproduces them and can be re-run without overwriting them:

```bash
uv run python scripts/run_model.py --save-csv
```

This writes `data/model_output/python_run.csv` alongside the stored R
reference outputs.

---

## Parallelism

`run_simulation()` uses `joblib.Parallel`. Each fly is independent (separate
random seed, separate PN→KC matrix) so embarrassingly parallel. With
`n_jobs=-1` all CPU cores are used. Set `n_jobs=1` for reproducible serial
execution with a single RNG seed sequence.
