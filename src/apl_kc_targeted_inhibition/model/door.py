"""Loading and binarising real receptor-activity profiles from the DoOR database.

DoOR (Münch & Galizia 2016) exports one response value per (odour, receptor)
pair; this module turns a pair of such exports into the binary glomerular
OdorPatterns the model expects, matching the same target sparsity used for
the model's randomly generated odours (see Materials & Methods).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .odor import OdorPattern

DEFAULT_ODOR_DIR = Path("data/odors")
ELEM_FRAC_DEFAULT = 0.63
COMPOUND_FRAC_DEFAULT = 0.69
REQUIRED_COLUMNS = {"ORs", "Response"}


def available_door_odors(odor_dir: Path | str = DEFAULT_ODOR_DIR) -> list[str]:
    """List DoOR-exported odour CSVs available in `odor_dir` (excludes ORList)."""
    odor_dir = Path(odor_dir)
    if not odor_dir.exists():
        return []
    return sorted(p.name for p in odor_dir.glob("*.csv") if p.name != "ORList.csv")


def load_door_response(source, label: str = "") -> pd.Series:
    """Read one DoOR-exported odour response table into a Series indexed by receptor.

    `source` is anything pandas can read: a path (str/Path) to a .csv/.xlsx/.xls
    file, or a file-like object (e.g. a Streamlit UploadedFile) whose `.name`
    carries the extension. Expects at least 'ORs' and 'Response' columns —
    the format DoOR exports when you download a single odour's response
    profile across all receptors.
    """
    name = getattr(source, "name", None) or str(source)
    if str(name).lower().endswith((".xls", ".xlsx")):
        df = pd.read_excel(source)
    else:
        df = pd.read_csv(source)
    df.columns = [c.strip() for c in df.columns]
    missing = REQUIRED_COLUMNS - set(df.columns)
    if missing:
        raise ValueError(
            f"'{label or name}' is missing required column(s) {sorted(missing)} -- "
            f"expected a DoOR export with columns {sorted(REQUIRED_COLUMNS)}."
        )
    return df.groupby("ORs")["Response"].mean()


def topk_binarize(raw: np.ndarray, frac: float) -> np.ndarray:
    """Mark the top `frac` channels by raw response as active (rank-based).

    Rank-based, not an absolute threshold, so the active fraction matches
    `frac` regardless of an odour's overall response offset/scale.
    """
    k = int(round(frac * len(raw)))
    active = np.zeros_like(raw)
    active[np.argsort(raw)[::-1][:k]] = 1.0
    return active


def build_door_odor_patterns(
    odor_a,
    odor_b,
    pn_per_gl: int,
    elem_frac: float = ELEM_FRAC_DEFAULT,
    compound_frac: float = COMPOUND_FRAC_DEFAULT,
    name_a: str = "A",
    name_b: str = "B",
) -> tuple[OdorPattern, OdorPattern, OdorPattern, int, dict]:
    """Build fixed (A, B, AB) OdorPatterns from two DoOR response sources.

    `odor_a`/`odor_b` are anything `load_door_response` accepts. Returns
    (pattern_a, pattern_b, pattern_ab, gl, diagnostics) where gl is the number
    of receptor channels covered by the union of the two odours' DoOR
    profiles (may differ from the 49 synthetic glomeruli used elsewhere) and
    diagnostics reports the realised active fractions and raw correlation.
    """
    resp_a = load_door_response(odor_a, name_a)
    resp_b = load_door_response(odor_b, name_b)
    receptors = sorted(set(resp_a.index) | set(resp_b.index))
    raw_a = np.array([resp_a.get(r, 0.0) for r in receptors])
    raw_b = np.array([resp_b.get(r, 0.0) for r in receptors])
    raw_ab = raw_a + raw_b  # combine before thresholding, as in the model's own CompoundGen

    gl_a = topk_binarize(raw_a, elem_frac)
    gl_b = topk_binarize(raw_b, elem_frac)
    gl_ab = topk_binarize(raw_ab, compound_frac)
    gl = len(receptors)

    def pattern(gl_vec, name):
        return OdorPattern(gl_vec, np.repeat(gl_vec, pn_per_gl), name)

    diagnostics = {
        "gl": gl,
        "active_frac_a": float(gl_a.mean()),
        "active_frac_b": float(gl_b.mean()),
        "active_frac_ab": float(gl_ab.mean()),
        "raw_correlation": float(np.corrcoef(raw_a, raw_b)[0, 1]),
    }
    return (
        pattern(gl_a, name_a),
        pattern(gl_b, name_b),
        pattern(gl_ab, f"{name_a}+{name_b}"),
        gl,
        diagnostics,
    )
