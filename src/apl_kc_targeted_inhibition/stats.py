"""Pure-numpy statistics for the behavioural analysis.

Implements the distribution tails needed (Student's t, Fisher's F, and the
studentized range for Tukey HSD) via the regularized incomplete beta function,
so the behavioural analysis runs without SciPy/statsmodels.  This Python module
is the second of two parallel implementations of the analysis in this repository
(the first being the original R code in R/); running both cross-checks every
reported statistic.  Validated against known distribution values.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np


# ── Regularized incomplete beta I_x(a,b) (Numerical Recipes, Lentz cont. frac.) ──

def _betacf(a: float, b: float, x: float) -> float:
    MAXIT, EPS, FPMIN = 300, 3.0e-12, 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < FPMIN:
        d = FPMIN
    d = 1.0 / d
    h = d
    for m in range(1, MAXIT + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < FPMIN:
            d = FPMIN
        c = 1.0 + aa / c
        if abs(c) < FPMIN:
            c = FPMIN
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < FPMIN:
            d = FPMIN
        c = 1.0 + aa / c
        if abs(c) < FPMIN:
            c = FPMIN
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < EPS:
            break
    return h


def betainc(a: float, b: float, x: float) -> float:
    """Regularized incomplete beta function I_x(a, b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lbeta = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
    front = math.exp(math.log(x) * a + math.log(1.0 - x) * b + lbeta)
    if x < (a + 1.0) / (a + b + 2.0):
        return front * _betacf(a, b, x) / a
    return 1.0 - front * _betacf(b, a, 1.0 - x) / b


# ── Distribution tails ──────────────────────────────────────────────────────

def t_sf_twosided(t: float, df: float) -> float:
    """Two-sided p-value for Student's t."""
    t = abs(t)
    return betainc(df / 2.0, 0.5, df / (df + t * t))


def f_sf(f: float, d1: float, d2: float) -> float:
    """Upper-tail p-value P(F > f) for Fisher's F with (d1, d2) df."""
    if f <= 0:
        return 1.0
    return betainc(d2 / 2.0, d1 / 2.0, d2 / (d2 + d1 * f))


# ── Studentized range (Tukey) via numerical integration of ptukey ───────────

def _ptukey(q: float, k: int, df: float) -> float:
    """CDF of the studentized range distribution (prob range <= q).

    Numerical integration following the classic algorithm (Gleason / R's ptukey).
    Accurate to ~1e-4, sufficient for reporting p-values.
    """
    if q <= 0:
        return 0.0

    def _norm_cdf(z):
        return 0.5 * math.erfc(-z / math.sqrt(2.0))

    def _norm_pdf(z):
        return math.exp(-0.5 * z * z) / math.sqrt(2.0 * math.pi)

    # inner integral: prob of range <= q for standard normal means (chi over df)
    def prange(w):
        # P(range <= w) for k iid standard normals
        # integral over the smallest order statistic
        lo, hi, n = -8.0, 8.0, 400
        h = (hi - lo) / n
        s = 0.0
        for i in range(n + 1):
            u = lo + i * h
            val = _norm_pdf(u) * (_norm_cdf(u + w) - _norm_cdf(u)) ** (k - 1)
            s += (0.5 if i in (0, n) else 1.0) * val
        return k * s * h

    if df > 200:  # treat as infinite df
        return prange(q)

    # integrate over the chi/df scaling: s ~ chi_df / sqrt(df)
    lo, hi, n = 1e-4, 4.0, 200
    h = (hi - lo) / n
    total = 0.0
    half_df = df / 2.0
    logconst = half_df * math.log(half_df) - math.lgamma(half_df)
    for i in range(n + 1):
        s = lo + i * h
        # density of s = chi_df/sqrt(df):  f(s) = const * s^(df-1) * exp(-df s^2/2)
        logf = logconst + (df - 1.0) * math.log(s) - half_df * s * s + math.log(2.0)
        dens = math.exp(logf)
        w = (0.5 if i in (0, n) else 1.0)
        total += w * dens * prange(q * s) * h
    return total


def tukey_p(qstat: float, k: int, df: float) -> float:
    """Upper-tail p-value for a studentized range statistic."""
    return max(0.0, min(1.0, 1.0 - _ptukey(qstat, k, df)))


# ── Tests ───────────────────────────────────────────────────────────────────

@dataclass
class AnovaResult:
    f: float
    df1: int
    df2: int
    p: float
    grand_n: int


def oneway_anova(groups: list[np.ndarray]) -> AnovaResult:
    """One-way ANOVA across a list of 1-D arrays."""
    groups = [np.asarray(g, float) for g in groups]
    k = len(groups)
    n = sum(len(g) for g in groups)
    grand = np.concatenate(groups).mean()
    ss_between = sum(len(g) * (g.mean() - grand) ** 2 for g in groups)
    ss_within = sum(((g - g.mean()) ** 2).sum() for g in groups)
    df1, df2 = k - 1, n - k
    ms_b, ms_w = ss_between / df1, ss_within / df2
    f = ms_b / ms_w
    return AnovaResult(f, df1, df2, f_sf(f, df1, df2), n)


@dataclass
class TTestResult:
    t: float
    df: int
    p: float
    mean: float
    n: int


def ttest_1samp(x: np.ndarray, popmean: float = 0.0) -> TTestResult:
    x = np.asarray(x, float)
    n = len(x)
    m = x.mean()
    sd = x.std(ddof=1)
    t = (m - popmean) / (sd / math.sqrt(n))
    return TTestResult(t, n - 1, t_sf_twosided(t, n - 1), m, n)


@dataclass
class TukeyPair:
    a: str
    b: str
    diff: float
    p: float


def tukey_hsd(groups: dict[str, np.ndarray]) -> list[TukeyPair]:
    """Tukey HSD across named groups (equal or unequal n, Tukey-Kramer)."""
    names = list(groups)
    arrs = {k: np.asarray(v, float) for k, v in groups.items()}
    k = len(names)
    n_tot = sum(len(v) for v in arrs.values())
    # pooled within-group variance (MSE)
    ss_within = sum(((v - v.mean()) ** 2).sum() for v in arrs.values())
    df = n_tot - k
    mse = ss_within / df
    out = []
    for i in range(k):
        for j in range(i + 1, k):
            a, b = names[i], names[j]
            na, nb = len(arrs[a]), len(arrs[b])
            diff = arrs[a].mean() - arrs[b].mean()
            se = math.sqrt(mse / 2.0 * (1.0 / na + 1.0 / nb))
            q = abs(diff) / se
            out.append(TukeyPair(a, b, diff, tukey_p(q, k, df)))
    return out


def aicc_ols(rss: float, n: int, n_params: int) -> float:
    """AICc for an OLS model (n_params = regression coefficients incl. intercept).

    Adds 1 for the residual-variance parameter, matching R's AICc on lm/aov.
    """
    K = n_params + 1
    aic = n * math.log(rss / n) + 2 * K
    denom = n - K - 1
    corr = (2 * K * (K + 1) / denom) if denom > 0 else float("inf")
    return aic + corr


def fmt_p(p: float) -> str:
    """Format a p-value for reporting (always at least two significant figures)."""
    if p < 1e-4:
        return f"{p:.1e}"
    if p < 0.01:
        return f"{p:.4f}"
    return f"{p:.3f}"


# ── OLS model machinery (design matrices, AICc, term F-tests) ─────────────────
#  Terms are strings (categorical factor names) or tuples (interactions).

def _term_factors(terms):
    return list({t for tm in terms for t in ((tm,) if isinstance(tm, str) else tm)})


def design_matrix(df, terms):
    """Return (X with intercept, {term: block}) — single-level factors are dropped."""
    import numpy as _np
    import pandas as _pd
    n = len(df)
    codes = {c: _pd.Categorical(df[c]).codes for c in _term_factors(terms)}

    def dums(c):
        k = int(codes[c].max()) + 1
        if k <= 1:
            return _np.zeros((n, 0))
        return _np.array([(codes[c] == i).astype(float) for i in range(1, k)]).T

    cols, blocks = [_np.ones((n, 1))], {}
    for term in terms:
        if isinstance(term, str):
            B = dums(term)
        else:
            B = dums(term[0])
            for t in term[1:]:
                m = dums(t)
                if B.shape[1] == 0 or m.shape[1] == 0:
                    B = _np.zeros((n, 0)); break
                B = _np.hstack([B[:, [i]] * m[:, [j]]
                                for i in range(B.shape[1]) for j in range(m.shape[1])])
        blocks[term] = B
        if B.shape[1]:
            cols.append(B)
    return _np.hstack(cols), blocks


def _ssr(X, y):
    import numpy as _np
    beta, *_ = _np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ beta
    return float(r @ r)


def model_aicc(df, y_col, terms):
    d = df.dropna(subset=[y_col] + _term_factors(terms))
    y = d[y_col].values.astype(float)
    X, _ = design_matrix(d, terms)
    return aicc_ols(_ssr(X, y), len(y), X.shape[1])


@dataclass
class EffectSize:
    diff: float          # raw mean difference (a - b)
    d: float             # Cohen's d (pooled SD)
    g: float             # Hedges' g (small-sample corrected)
    ci_lo: float         # bootstrap CI of the difference
    ci_hi: float


def effect_size(a: np.ndarray, b: np.ndarray, n_boot: int = 10000,
                ci: float = 95.0, seed: int = 0) -> EffectSize:
    """Cohen's d, Hedges' g, and a bootstrap percentile CI of mean(a) - mean(b)."""
    a = np.asarray(a, float); b = np.asarray(b, float)
    na, nb = len(a), len(b)
    diff = a.mean() - b.mean()
    sp = math.sqrt(((na - 1) * a.var(ddof=1) + (nb - 1) * b.var(ddof=1)) / (na + nb - 2))
    d = diff / sp if sp > 0 else 0.0
    J = 1 - 3 / (4 * (na + nb) - 9)          # Hedges correction
    rng = np.random.default_rng(seed)
    boot = np.array([rng.choice(a, na, replace=True).mean()
                     - rng.choice(b, nb, replace=True).mean() for _ in range(n_boot)])
    lo, hi = np.percentile(boot, [(100 - ci) / 2, 100 - (100 - ci) / 2])
    return EffectSize(diff, d, d * J, float(lo), float(hi))


def cohens_d_1samp(x: np.ndarray, popmean: float = 0.0) -> float:
    x = np.asarray(x, float)
    return (x.mean() - popmean) / x.std(ddof=1)


@dataclass
class Contrast:
    label: str
    estimate: float
    se: float
    t: float
    df: int
    p: float


def linear_contrasts(df, y_col, terms, cell_factors, contrasts):
    """Estimated-marginal-mean contrasts from an OLS model (emmeans-style).

    cell_factors : the factors whose cells are contrasted (e.g. ["Cond","NbCycle"]);
                   other terms in the model are averaged over (their columns cancel
                   in differences between cells).
    contrasts    : list of (label, cellA, cellB) where cellA/cellB are dicts mapping
                   each cell factor to a level value.  Contrast = mean(cellA) - mean(cellB).
    """
    import pandas as _pd
    d = df.dropna(subset=[y_col] + _term_factors(terms)).reset_index(drop=True)
    y = d[y_col].values.astype(float)
    X, blocks = design_matrix(d, terms)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    dfres = len(y) - X.shape[1]
    mse = float(resid @ resid) / dfres
    XtX_inv = np.linalg.pinv(X.T @ X)
    cats = {f: _pd.Categorical(d[f]) for f in cell_factors}

    def cell_row(cell):
        # build the design row contribution for a cell, factors not in `cell` = 0
        row = np.zeros(X.shape[1])
        row[0] = 1.0  # intercept (cancels in differences)
        # locate each block's columns
        idx = 1
        for term in terms:
            k = blocks[term].shape[1]
            if k == 0:
                continue
            cols = slice(idx, idx + k)
            facts = (term,) if isinstance(term, str) else term
            if set(facts) <= set(cell_factors):
                # set the dummy(s) for this cell's levels
                vec = np.ones(1)
                for f in facts:
                    c = cats[f]
                    code = list(c.categories).index(cell[f])
                    dj = np.zeros(len(c.categories) - 1)
                    if code >= 1:
                        dj[code - 1] = 1.0
                    vec = np.kron(vec, dj) if f != facts[0] else dj
                row[cols] = vec
            # else: leave 0 (averaged-over factors cancel in the difference)
            idx += k
        return row

    out = []
    for label, cA, cB in contrasts:
        c = cell_row(cA) - cell_row(cB)
        est = float(c @ beta)
        se = math.sqrt(mse * float(c @ XtX_inv @ c))
        t = est / se
        out.append(Contrast(label, est, se, t, dfres, t_sf_twosided(t, dfres)))
    return out


def tukey_hsd_model(df, y_col, terms, factor, order) -> list[TukeyPair]:
    """Tukey HSD across the levels of `factor`, as contrasts on the same
    (covariate-adjusted) model used for the reported ANOVA F -- not on raw,
    unadjusted group means as `tukey_hsd` does.

    Each pairwise estimate and its SE come from `linear_contrasts` (an
    emmeans-style contrast on the fitted model); for a factor with no
    covariates and one contrast at a time this SE is algebraically identical
    to the classic Tukey-Kramer SE, so q = |t| * sqrt(2) recovers the
    standard studentized-range statistic and generalizes correctly when
    covariates are present.
    """
    pairs = [(order[i], order[j]) for i in range(len(order)) for j in range(i + 1, len(order))]
    contrasts = [(f"{a} vs {b}", {factor: a}, {factor: b}) for a, b in pairs]
    raw = linear_contrasts(df, y_col, terms, [factor], contrasts)
    k = len(order)
    out = []
    for (a, b), c in zip(pairs, raw):
        q = abs(c.t) * math.sqrt(2)
        out.append(TukeyPair(a, b, c.estimate, tukey_p(q, k, c.df)))
    return out


def anova_term(df, y_col, terms, target):
    """F-test for `target` term: drop its block from the full model and refit.

    Degrees of freedom come from the design matrix's rank, not its column
    count: a covariate that is nested in (or otherwise aliased with) another
    term — e.g. a batch factor that determines training-cycle number, or a
    coarser condition factor derived from a finer genotype factor — makes the
    full model column-rank-deficient, so `target`'s block can contribute
    fewer independent columns than it has. If `target` is fully aliased with
    the remaining terms (df1 <= 0), the effect is not estimable.
    """
    d = df.dropna(subset=[y_col] + _term_factors(terms))
    y = d[y_col].values.astype(float)
    full, blocks = design_matrix(d, terms)
    rank_full = np.linalg.matrix_rank(full)
    ssr_full = _ssr(full, y)
    df_res = len(y) - rank_full
    keep = [np.ones((len(d), 1))] + [blocks[t] for t in terms
                                      if t != target and blocks[t].shape[1]]
    reduced = np.hstack(keep)
    df1 = rank_full - np.linalg.matrix_rank(reduced)
    if df1 <= 0:
        return AnovaResult(float("nan"), 0, df_res, float("nan"), len(y))
    f = ((_ssr(reduced, y) - ssr_full) / df1) / (ssr_full / df_res)
    return AnovaResult(f, df1, df_res, f_sf(f, df1, df_res), len(y))
