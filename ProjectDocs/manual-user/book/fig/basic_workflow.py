#!/usr/bin/env python3
"""Generate the basic-information workflow figure as SVG and PDF."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch


plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["svg.hashsalt"] = "tochnog-basic-workflow"
OUT = Path(__file__).resolve().parent


def box(axis, xy, width, height, title, lines, color):
    patch = FancyBboxPatch(
        xy,
        width,
        height,
        boxstyle="round,pad=0.02,rounding_size=0.025",
        linewidth=1.4,
        edgecolor=color,
        facecolor=color + "12",
    )
    axis.add_patch(patch)
    x, y = xy
    axis.text(x + width / 2, y + height * 0.76, title, ha="center", va="center",
              fontsize=12, fontweight="bold", color=color)
    axis.text(x + width / 2, y + height * 0.40, "\n".join(lines), ha="center",
              va="center", fontsize=10, linespacing=1.45)


def arrow(axis, start, end):
    axis.add_patch(FancyArrowPatch(start, end, arrowstyle="-|>", mutation_scale=16,
                                   linewidth=1.4, color="#444444"))


def main():
    figure, axis = plt.subplots(figsize=(10.5, 4.4))
    axis.set_xlim(0, 1)
    axis.set_ylim(0, 1)
    axis.axis("off")

    box(axis, (0.035, 0.25), 0.25, 0.52, "Input model", ["model.dat", "initialization + data"], "#24557a")
    box(axis, (0.375, 0.25), 0.25, 0.52, "Tochnog calculation",
        ["fields and elements", "control indices"], "#5b4818")
    box(axis, (0.715, 0.18), 0.25, 0.66, "Results",
        ["model.dbs", "GiD / Gmsh / VTK", "Tecplot / FRD / tables"], "#285d3a")
    arrow(axis, (0.29, 0.51), (0.37, 0.51))
    arrow(axis, (0.63, 0.51), (0.71, 0.51))
    axis.text(0.5, 0.07, "tn.log records the progress and diagnostics of the run",
              ha="center", va="center", fontsize=10, color="#333333")

    svg_path = OUT / "basic_workflow.svg"
    figure.savefig(svg_path, bbox_inches="tight", metadata={"Date": None})
    svg_path.write_text("\n".join(line.rstrip() for line in
                                  svg_path.read_text().splitlines()) + "\n")
    figure.savefig(OUT / "basic_workflow.pdf", bbox_inches="tight",
                   metadata={"CreationDate": None, "ModDate": None})
    plt.close(figure)


if __name__ == "__main__":
    main()
