#!/usr/bin/env python3
"""Export the Figure 1 schematic (hand-authored in Inkscape) for LaTeX.

Master file:  figures/svg/Fig1_panel_a.svg   (edit this in Inkscape)

This step produces a print-ready copy that:
  1. removes the baked-in "a)" panel label  (LaTeX subcaption adds a/b/c), and
  2. pads the right margin so the edge labels (Dopaminergic / D2R) don't clip,
then renders it to a vector PDF for \\includegraphics.

Usage:
    python scripts/export_fig1_schematic.py [OUT_PDF]

Default OUT_PDF: figures/pdf/fig1_schematic.pdf
Also writes the cleaned SVG to figures/svg/fig1_schematic_export.svg
"""
from __future__ import annotations

import sys
import xml.etree.ElementTree as ET
from pathlib import Path

SVG_NS = "http://www.w3.org/2000/svg"
# Safety margin on the right so the "Dopaminergic neurons" label never clips.
# The master's page bleed does not extend past the canvas on the right, and
# librsvg clips to the viewBox — so we keep a small pad. Set to 0 once the
# master canvas is widened on the right in Inkscape.
RIGHT_PAD_MM = 16.0


def _alltext(el) -> str:
    return "".join(el.itertext()).strip()


def build_export_svg(master: Path, out_svg: Path) -> None:
    ET.register_namespace("", SVG_NS)
    tree = ET.parse(master)
    root = tree.getroot()

    # 1. strip the baked-in "a)" label
    for parent in root.iter():
        for child in list(parent):
            if child.tag.endswith("}text") and _alltext(child) == "a)":
                parent.remove(child)

    # 2. pad the viewBox on the right
    x, y, w, h = (float(v) for v in root.get("viewBox").split())
    w2 = w + RIGHT_PAD_MM
    root.set("viewBox", f"{x} {y} {w2} {h}")
    if root.get("width"):
        root.set("width", f"{w2}mm")
        root.set("height", f"{h}mm")

    out_svg.parent.mkdir(parents=True, exist_ok=True)
    tree.write(out_svg, encoding="utf-8", xml_declaration=True)


def main() -> None:
    repo = Path(__file__).resolve().parents[1]
    master = repo / "figures" / "svg" / "Fig1_panel_a.svg"
    out_svg = repo / "figures" / "svg" / "fig1_schematic_export.svg"
    out_pdf = Path(sys.argv[1]) if len(sys.argv) > 1 else repo / "figures" / "pdf" / "fig1_schematic.pdf"

    build_export_svg(master, out_svg)

    # render to PDF via the shared helper (librsvg + cairo)
    sys.argv = ["render_svg.py", str(out_svg), str(out_pdf), "1.0"]
    exec((repo / "scripts" / "render_svg.py").read_text(), {"__name__": "__main__"})
    print("schematic PDF:", out_pdf)


if __name__ == "__main__":
    main()
