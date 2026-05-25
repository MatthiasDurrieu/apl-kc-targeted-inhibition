# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Commands

```bash
uv sync --extra dev          # install all deps + dev extras (jupyter, ipykernel)
uv run jupyter notebook      # launch notebooks
uv run python -m pytest      # run tests (none yet; add under tests/ when writing the model port)
```

The package is installed in editable mode by `uv sync`. Import as `import apl_kc_targeted_inhibition`.

## Repository purpose

Paper repo for: *"Targeted inhibition through repetition solves ambiguous olfactory learning situations in Drosophila"*

Two parallel workstreams:
1. **Behavioral data analysis** — experimental PI data from Drosophila conditioning paradigms, statistical analysis, and publication figures.
2. **Computational model** — a neural network model of the Mushroom Body (MB) that reproduces the behavioral results and tests mechanistic hypotheses.

## Architecture

### Data (`data/`)
All `.xlsx` files contain behavioral experiment data. Key files:
- `FigArt2.xlsx` — primary multi-sheet data file used by both R and Python figure scripts. Sheets: `Fig1`, `D2`, `GadTbh`, `Fig3`, `Fig3_2`.
- `Data_inhib_KC.xlsx`, `Data_CS_Blocl.xlsx`, `Data_CSplus_Blocl.xlsx` — simulation outputs from the R model, already computed and stored here to avoid re-running the stochastic model.
- `data/odors/` — real *Drosophila* olfactory receptor response profiles (CSV) from the DoOR database; one file per odor compound. Used by the model's `OdorSimulator` for biologically realistic odor vectors.

### Legacy R code (`R/`)
- `Article2Figs.R` — all publication figures using ggplot2. Each figure section is clearly delimited with `#### Fig N ####` comments. Data is loaded as `Data1`, `Data2`, etc. from `FigArt2.xlsx`.
- `Article2Stats.R` — ANOVA and mixed-effects models (lme4/emmeans/car). Organised by figure.
- `Art2_Stats.Rmd` / `Article2_Stats.Rmd` — rendered statistical reports; outputs (HTML/PDF) are committed.
- `Positive-Negative_comp.R`, `ScriptRatioNew.R` — supplementary analyses.

### Legacy R model (`R/model/`)
The model simulates one "fly" per trial across N conditioning cycles. Call stack:

```
LearningModel_3_2_MBONS.R   ← top-level script (parameters, trial loop, output)
  ├── CompoundGen.R           ← generates random binary odor GL vectors (A, B, AB=A+B)
  ├── Odorsimulator.R         ← generates two odors with controllable similarity (used for SS paradigm)
  ├── SimilarityCalc.R        ← Jaccard-like similarity between two binary activation vectors
  └── MB_process_TwoMBON_New.R ← core function: one odor presentation through the MB
```

**`MB_Process` signature and logic** (the heart of the model):
```r
MB_Process(OD, KC, PN, SpikeT, PAPL, MatPN_KC,
           MBON_R, LR_CSplus, CR_CSminus, US,
           KcCoef, MBON_NR, LR_CSmin, CR_CSplus,
           APL_coef, CR_APL, APL_inhib)
```
1. Compute KC excitation: `rKC = MatPN_KC %*% OD`  (matrix-vector dot product)
2. Apply APL divisive inhibition: `rKC = rKC / (PAPL * APL_coef)` — *APL_coef per-KC, updated across cycles*
3. Threshold to binary spikes: `rKC[rKC < SpikeT] = 0`, else 1
4. If US (reinforced / CS+): depress `MBON_R` (appetitive MBON) via `LR_CSplus`; optionally increase `KcCoef` for active KCs
5. If no US (CS−): decrease `KcCoef` for active KCs by `CR_CSminus` (synaptic depression = targeted inhibition mechanism); increase `APL_coef` for active KCs
6. Returns updated `MBON_R`, `MBON_NR`, `KcCoef`, `APL_coef`, `PAPL`

**Key parameters:**
| Parameter | Default | Meaning |
|-----------|---------|---------|
| `KC` | 2000 | Number of Kenyon Cells |
| `Connect` | 0.043 | PN→KC connectivity probability |
| `PAPL_CSplus` | 5.5 | APL inhibition strength during CS+ (weaker = less inhibition = more KC fire) |
| `PAPL_CSmin` | 6.0 | APL inhibition strength during CS− |
| `SpikeT` | 1.2 | KC spike threshold (gives ~8.8% KC active, matching in vivo) |
| `CR_CSminus` | 0.3 | KC synaptic depression rate for CS− presentations |
| `Cycles` | 5 | Training repetitions per trial |
| `Trials` | 100 | Number of simulated flies |

**Conditioning paradigms simulated per trial:**
- DC (Differential Conditioning): A+US, B−
- NF (Negative Featuring): A+US, AB−
- NP (Negative Patterning): A+US, B+US, AB−
- PF (Positive Featuring): AB+US, A−
- PP (Positive Patterning): AB+US, A−, B−
- SS (Similar Stimuli): C+US, C'− (two similar odors from OdorSimulator)

Performance index per cycle is stored in `DataSim` and exported to the `data/` xlsx files.

### Python notebooks (`notebooks/`)
- `figures_R.ipynb` — **legacy**: R kernel notebook, reproduces figures using ggplot2. Kept as reference.
- `figures.ipynb` *(to be created)* — **active**: matplotlib/seaborn port of all publication figures. Uses `data/FigArt2.xlsx` as source. The Python figure pattern mirrors the R code: boxplot + jittered individual points + significance brackets via `statannotations`.

### Python package (`src/apl_kc_targeted_inhibition/`)
Currently an empty stub. Will hold the Python/NumPy port of the R model as an OOP module. Planned class structure:
- `OdorGenerator` — port of CompoundGen + Odorsimulator
- `SimilarityCalculator` — port of SimilarityCalc
- `MushroomBody` — port of MB_Process; holds `MatPN_KC`, runs one odor presentation
- `LearningSimulation` — top-level: runs trial/cycle loops, stores results as DataFrames

## Key domain vocabulary

- **GL** — Glomeruli (olfactory receptor neuron clusters; 49 in model)
- **PN** — Projection Neurons (relay GL → MB; each GL has `PNout=3` PNs)
- **KC** — Kenyon Cells (MB neurons; 2000 in model; sparse ~9% active per odor)
- **APL** — Anterior Paired Lateral neuron (global inhibitory feedback onto all KCs; divisive inhibition)
- **MBON** — Mushroom Body Output Neuron (reads KC activity; two in model: approach `MBON_R`, avoidance `MBON_NR`)
- **PI / IP** — Performance Index (behavioral measure; positive = avoidance, negative = attraction)
- **CS+** — Conditioned stimulus paired with unconditioned stimulus (US = electric shock)
- **CS−** — Conditioned stimulus presented without US
- **KcCoef** — Per-KC synaptic weight vector (starts at 1, depressed by CS− presentations = the targeted inhibition mechanism)
