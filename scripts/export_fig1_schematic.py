#!/usr/bin/env python3
"""Export the Figure 1 schematic (hand-authored in Inkscape) for LaTeX.

Master file:  figures/svg/Fig1_panel_a.svg   (edit this in Inkscape)

This step produces a print-ready copy that:
  1. removes the baked-in "a)" panel label  (LaTeX subcaption adds a/b/c), and
  2. pads the right margin so the edge labels (Dopaminergic / D2R) don't clip,
  3. adds a colour key (KC box greys, red/blue APL lines, bar colours) in the
     empty bottom-left corner (co-author request: explain the colours),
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


# Colour key, drawn in viewBox units (mm) in the empty area under the
# abbreviation list. Colours are the ones used in the Inkscape master.
KEY_X, KEY_Y, KEY_DY = 3.0, 80.0, 5.6
KEY_FS, KEY_HFS = 3.2, 3.5
KEY = [
    ("head", "KC activity"),
    ("box", "#000000", "Active KC"),
    ("box", "#6a6a6a", "Active, output partly reduced"),
    ("box", "#cccccc", "Active, output strongly reduced"),
    ("box", "#ffffff", "Silent KC"),
    ("head", "APL \u2192 KC inhibition"),
    ("line", "#ff0000", "Targeted (KC active during CS\u2212)"),
    ("line", "#1300f2", "None (KC active only during CS+)"),
    ("head", "Relative avoidance"),
    ("bar", "#d90000", "CS+"),
    ("bar", "#00a600", "CS\u2212"),
    ("dot", "#009bfe", "CS+ level (gap = \u0394MBON)"),
]


def _add_key(root) -> None:
    S = f"{{{SVG_NS}}}"
    g = ET.SubElement(root, S + "g", id="colour-key")
    y = KEY_Y
    font = "font-family:sans-serif;fill:#000000"
    for item in KEY:
        if item[0] == "head":
            if y > KEY_Y:
                y += 1.2
            t = ET.SubElement(g, S + "text", x=f"{KEY_X}", y=f"{y}",
                              style=f"{font};font-size:{KEY_HFS}px;font-weight:bold")
            t.text = item[1]
            y += KEY_DY
            continue
        kind, col, label = item
        sx, cy = KEY_X + 1.0, y - 1.1       # swatch left, vertical centre
        if kind == "box":
            ET.SubElement(g, S + "rect", x=f"{sx}", y=f"{cy-1.8}", width="3.6",
                          height="3.6", style=f"fill:{col};stroke:#000000;stroke-width:0.3")
        elif kind == "bar":
            ET.SubElement(g, S + "rect", x=f"{sx+0.6}", y=f"{cy-2.0}", width="2.4",
                          height="4.0", style=f"fill:{col};stroke:#000000;stroke-width:0.3")
        elif kind == "line":
            ET.SubElement(g, S + "line", x1=f"{sx+1.8}", x2=f"{sx+1.8}", y1=f"{cy-2.2}",
                          y2=f"{cy+2.2}", style=f"stroke:{col};stroke-width:0.6")
            ET.SubElement(g, S + "line", x1=f"{sx+0.8}", x2=f"{sx+2.8}", y1=f"{cy+2.2}",
                          y2=f"{cy+2.2}", style=f"stroke:{col};stroke-width:0.6")
        elif kind == "dot":
            ET.SubElement(g, S + "rect", x=f"{sx+0.6}", y=f"{cy-2.0}", width="2.4",
                          height="4.0", style=f"fill:none;stroke:{col};stroke-width:0.35;"
                                              "stroke-dasharray:0.5,0.5")
        t = ET.SubElement(g, S + "text", x=f"{KEY_X + 6.5}", y=f"{y}",
                          style=f"{font};font-size:{KEY_FS}px")
        t.text = label
        y += KEY_DY


def build_export_svg(master: Path, out_svg: Path) -> None:
    ET.register_namespace("", SVG_NS)
    tree = ET.parse(master)
    root = tree.getroot()

    # 1. strip the baked-in "a)" label
    for parent in root.iter():
        for child in list(parent):
            if child.tag.endswith("}text") and _alltext(child) == "a)":
                parent.remove(child)

    _add_key(root)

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

    # render to PDF via the shared helper (librsvg + cairo, Linux .so names);
    # on macOS fall back to rsvg-convert, zoomed so 1 viewBox unit (mm) -> 1 pt
    # as with render_svg.py's scale 1.0.
    import shutil
    import subprocess
    if sys.platform == "darwin" and shutil.which("rsvg-convert"):
        subprocess.run(["rsvg-convert", "-f", "pdf", "-z", f"{25.4/72:.6f}",
                        "-o", str(out_pdf), str(out_svg)], check=True)
    else:
        sys.argv = ["render_svg.py", str(out_svg), str(out_pdf), "1.0"]
        exec((repo / "scripts" / "render_svg.py").read_text(), {"__name__": "__main__"})
    print("schematic PDF:", out_pdf)


if __name__ == "__main__":
    main()
