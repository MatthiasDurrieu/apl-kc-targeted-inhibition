#!/usr/bin/env python
"""Figure 4b — CS+/CS- selective APL-silencing protocols (reproducible).

Two temperature-vs-time schematics in the style of Fig.2a, but with the
restrictive temperature (33 degC, red) applied as a 5-cycle pulse train that
coincides with EITHER the CS+ or the CS- presentations:

  left  — APL silenced during CS+  : CS+ presented at 33 degC (red), CS- at 25
  right — APL silenced during CS-  : CS- presented at 33 degC (red), CS+ at 25

Conventions (to scale):
  * one cycle = 8 min at 33 degC + 7 min at 25 degC = 15 min
  * t = 0 is the FIRST temperature rise (both panels), with a short baseline
    before it; in the right panel the first CS+ (at 25 degC) therefore falls at
    negative time, before t = 0.
  * every CS is presented at the END of its bout (just before the transition):
    high-temp CS so silencing is maximal, low-temp CS so it is furthest from
    the previous heating.

Outputs: figures/{svg,pdf,png}/fig4b_protocol.*
Usage:   python scripts/make_fig4b_protocol.py
"""
from pathlib import Path

import matplotlib.pyplot as plt

T_LOW, T_HIGH = 25, 33
BLACK, RED = "#1a1a1a", "#d1322e"

N_CYCLES = 5
HIGH_W = 8.0                     # min at 33 degC per cycle
LOW_W = 7.0                      # min at 25 degC per cycle
CYCLE = HIGH_W + LOW_W           # 15 min
XMIN = -12                       # a little baseline before t = 0
T_TEST = 80                      # test at the right end of the axis (both panels)
CS_END_OFFSET = 2.5              # CS marked this far before the end of its bout
                                # (kept large enough that the label clears the edge)

ARROW = dict(arrowstyle="-|>", color=BLACK, lw=1.2)


def _phases(mode: str):
    """Absolute-time phases (cs, level, start, end).  First rise is always at 0."""
    ph = []
    for k in range(N_CYCLES):
        s = k * CYCLE
        if mode == "CS+":            # silence CS+: HIGH(CS+) then LOW(CS-)
            ph.append(("CS+", T_HIGH, s, s + HIGH_W))
            ph.append(("CS-", T_LOW, s + HIGH_W, s + CYCLE))
        else:                        # silence CS-: LOW(CS+) then HIGH(CS-),
            ph.append(("CS+", T_LOW, s - LOW_W, s))   # first CS+ before t = 0
            ph.append(("CS-", T_HIGH, s, s + HIGH_W))
    return ph


def _dim(ax, x0, x1, y, label, below=False):
    """Small double-headed dimension arrow with a number label above/below it."""
    ax.annotate("", xy=(x1, y), xytext=(x0, y),
                arrowprops=dict(arrowstyle="<->", color=BLACK, lw=0.8))
    va, dy = ("top", -0.2) if below else ("bottom", 0.15)
    ax.text((x0 + x1) / 2, y + dy, label, ha="center", va=va, fontsize=8)


def _draw(ax, mode: str, subtitle: str):
    ph = _phases(mode)
    first_start, last_end = ph[0][2], ph[-1][3]

    # baseline before the first phase
    ax.plot([XMIN, first_start], [T_LOW, T_LOW], color=BLACK, lw=2)

    prev = T_LOW
    first_high = first_low = True
    seen_high = False
    for cs, level, s, e in ph:
        col = RED if level == T_HIGH else BLACK
        ax.plot([s, s], [prev, level], color=BLACK, lw=2)              # vertical edge
        ax.plot([s, e], [level, level], color=col,
                lw=2.8 if level == T_HIGH else 2)                      # horizontal
        # CS presented at the end of the bout: the arrow sits just before the
        # transition (right end of the bout), while the label is kept a little
        # to its left so the text clears the vertical edge of the curve.
        base = T_HIGH if level == T_HIGH else T_LOW
        arrow_x = e - 1.1
        ax.annotate("", xy=(arrow_x, base + 0.3), xytext=(arrow_x, base + 2.1),
                    arrowprops=ARROW)
        ax.text(e - CS_END_OFFSET, base + 2.3, cs, ha="center", va="bottom",
                fontsize=8.5)
        # dimension marks: "8" on first high bout, "7" on first low bout after a high
        if level == T_HIGH:
            if first_high:
                _dim(ax, s, e, T_HIGH - 1.4, "8"); first_high = False
            seen_high = True
        elif first_low and seen_high:
            _dim(ax, s, e, T_LOW - 1.3, "7", below=True); first_low = False
        prev = level

    if prev != T_LOW:
        ax.plot([last_end, last_end], [prev, T_LOW], color=BLACK, lw=2)
    ax.plot([last_end, T_TEST + 2], [T_LOW, T_LOW], color=BLACK, lw=2)

    # Training: label at the top of the y-axis, arrow from the axis to the end
    # of conditioning.
    ax.text(XMIN, 37.1, "Training", ha="left", va="bottom", fontsize=10)
    ax.annotate("", xy=(last_end, 36.4), xytext=(XMIN, 36.4), arrowprops=ARROW)

    # Test at the right end
    ax.annotate("", xy=(T_TEST, T_LOW + 0.3), xytext=(T_TEST, 29.5), arrowprops=ARROW)
    ax.text(T_TEST, 29.8, "Test", ha="center", va="bottom", fontsize=10)

    # Axes (to scale; y stops just below the Training label)
    ax.set_xlim(XMIN, T_TEST + 2)
    ax.set_ylim(21.3, 38.4)
    ax.set_xticks([0, 15, 30, 45, 60, 75])
    ax.set_yticks([T_LOW, T_HIGH])
    ax.set_xlabel("Time (min)", fontsize=10)
    ax.set_ylabel("T (°C)", fontsize=10)
    ax.set_title("5 cycles massed training protocol\n" + subtitle,
                 fontsize=11, pad=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    # Trim the y-axis line so it stops just below the Training label (the spine's
    # physical length is otherwise fixed by the figure geometry, not by ylim).
    ax.spines["left"].set_bounds(21.3, 35.5)
    ax.tick_params(labelsize=9)


def make_fig() -> plt.Figure:
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.2))
    _draw(axes[0], "CS+", "APL silenced during CS+")
    _draw(axes[1], "CS-", "APL silenced during CS-")
    fig.tight_layout(w_pad=3)
    return fig


def main() -> None:
    repo = Path(__file__).resolve().parents[1]
    fig = make_fig()
    for fmt in ("svg", "pdf", "png"):
        d = repo / "figures" / fmt
        d.mkdir(parents=True, exist_ok=True)
        fig.savefig(d / f"fig4b_protocol.{fmt}", dpi=300, bbox_inches="tight")
    print("wrote figures/{svg,pdf,png}/fig4b_protocol.*")


if __name__ == "__main__":
    main()
