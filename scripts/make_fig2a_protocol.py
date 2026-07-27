#!/usr/bin/env python
"""Figure 2a — Shibire temperature protocol schematic (reproducible).

A simple temperature-vs-time trace for the 5-cycle massed training protocol:
baseline 25 degC, stepped up to the restrictive 33 degC during training
(plateau drawn in red), then back to 25 degC for the test.  Training and Test
events are annotated.

Outputs: figures/{svg,pdf,png}/fig2a_protocol.*

Usage:  python scripts/make_fig2a_protocol.py
"""
from pathlib import Path

import matplotlib.pyplot as plt

T_LOW, T_HIGH = 25, 33          # degC
T_ON, T_OFF, T_TEST = 0, 50, 65  # min: heat on, heat off, test
PRE, POST = 12, 15               # min of baseline drawn before/after

BLACK, RED = "#1a1a1a", "#d1322e"


def make_fig() -> plt.Figure:
    fig, ax = plt.subplots(figsize=(6.6, 3.2))

    lw = 2.2
    # baseline before heating
    ax.plot([-PRE, T_ON], [T_LOW, T_LOW], color=BLACK, lw=lw)
    # rising edge
    ax.plot([T_ON, T_ON], [T_LOW, T_HIGH], color=BLACK, lw=lw)
    # 33 degC plateau (restrictive temperature) — RED
    ax.plot([T_ON, T_OFF], [T_HIGH, T_HIGH], color=RED, lw=lw + 0.8,
            solid_capstyle="butt")
    # falling edge
    ax.plot([T_OFF, T_OFF], [T_HIGH, T_LOW], color=BLACK, lw=lw)
    # baseline after
    ax.plot([T_OFF, T_TEST + POST], [T_LOW, T_LOW], color=BLACK, lw=lw)

    # ── Training annotation (down arrow onto plateau + duration arrow) ──────
    y_tr = 35.6
    ax.annotate("", xy=(15, T_HIGH + 0.25), xytext=(15, y_tr - 0.15),
                arrowprops=dict(arrowstyle="-|>", color=BLACK, lw=1.4))
    ax.annotate("", xy=(46, y_tr), xytext=(15, y_tr),
                arrowprops=dict(arrowstyle="-|>", color=BLACK, lw=1.4))
    ax.text(15, y_tr + 0.35, "Training", ha="center", va="bottom", fontsize=11)

    # ── Test annotation (down arrow onto baseline) ─────────────────────────
    ax.annotate("", xy=(T_TEST, T_LOW + 0.3), xytext=(T_TEST, 30.0),
                arrowprops=dict(arrowstyle="-|>", color=BLACK, lw=1.4))
    ax.text(T_TEST, 30.4, "Test", ha="center", va="bottom", fontsize=11)

    # ── Axes cosmetics ─────────────────────────────────────────────────────
    ax.set_xlim(-PRE, T_TEST + POST)
    ax.set_ylim(22.5, 37.5)
    ax.set_xticks([0, 15, 50, 65])
    ax.set_yticks([T_LOW, T_HIGH])
    ax.set_xlabel("Time (min)", fontsize=11)
    ax.set_ylabel("T (°C)", fontsize=11)
    ax.set_title("5 cycles massed training protocol", fontsize=12, pad=10)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(labelsize=10)
    fig.tight_layout()
    return fig


def main() -> None:
    repo = Path(__file__).resolve().parents[1]
    fig = make_fig()
    for fmt in ("svg", "pdf", "png"):
        d = repo / "figures" / fmt
        d.mkdir(parents=True, exist_ok=True)
        fig.savefig(d / f"fig2a_protocol.{fmt}", dpi=300, bbox_inches="tight")
    print("wrote figures/{svg,pdf,png}/fig2a_protocol.*")


if __name__ == "__main__":
    main()
