# apl-kc-targeted-inhibition

Code repository for the paper:
**"Targeted inhibition through repetition solves ambiguous olfactory learning situations in Drosophila"**

This repo contains the behavioral data analysis, publication figures, and the computational model of APL-mediated targeted KC inhibition that underlies disambiguation of compound stimuli across training repetitions.

## Repository structure

```
data/           Experimental data (.xlsx) and odor profiles (CSV)
R/              Legacy R code — behavioral analysis and figures
  model/        Legacy R model (LearningModel_3_2_MBONS + supporting functions)
notebooks/      Python Jupyter notebooks for figure reproduction
src/            Installable Python package (model port — in progress)
```

## Installation

Requires [uv](https://docs.astral.sh/uv/).

```bash
git clone https://github.com/MatthiasDurrieu/apl-kc-targeted-inhibition.git
cd apl-kc-targeted-inhibition
uv sync --extra dev
uv run jupyter notebook
```

## Legacy R code

The original analysis and model were written in R. The scripts in `R/` are kept as reference and can be run with a standard R installation (R ≥ 4.0, packages: ggplot2, ggsignif, lme4, emmeans, car). The model is in `R/model/`.

## Citation

> Durrieu et al. (in preparation). Targeted inhibition through repetition solves ambiguous olfactory learning situations in *Drosophila*.
