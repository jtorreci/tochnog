#!/usr/bin/env python3
"""Generate the user-manual entry-page figures as SVG and PDF."""
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

plt.rcParams["svg.hashsalt"] = "tochnog-user-manual"

OUT = Path(__file__).resolve().parent


def save(fig, name):
    svg = OUT / f"{name}.svg"
    fig.savefig(svg, bbox_inches="tight", metadata={"Date": None})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n",
                   encoding="utf-8")
    fig.savefig(OUT / f"{name}.pdf", bbox_inches="tight", metadata={"CreationDate": None})
    plt.close(fig)


def draw_nodes(ax, nodes, edges, labels=True):
    for a, b in edges:
        ax.plot([nodes[a][0], nodes[b][0]], [nodes[a][1], nodes[b][1]],
                color="#275d8c", linewidth=1.6, zorder=1)
    for number, (x, y) in nodes.items():
        ax.scatter([x], [y], s=42, color="#f4a261", edgecolor="#333333",
                   linewidth=0.7, zorder=2)
        if labels:
            ax.text(x + 0.055, y + 0.055, str(number), fontsize=10, zorder=3)
    ax.set_aspect("equal")
    ax.axis("off")


def element_node_order():
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.2))

    bar = {1: (0.0, 0.0), 2: (1.4, 0.0)}
    draw_nodes(axes[0], bar, [(1, 2)])
    axes[0].set_title("bar2: x varies")
    axes[0].text(0.7, -0.28, "1 → 2", ha="center", fontsize=11)
    axes[0].set_xlim(-0.25, 1.65)
    axes[0].set_ylim(-0.45, 0.45)

    quad = {1: (0.0, 0.0), 2: (1.4, 0.0), 3: (0.0, 1.4), 4: (1.4, 1.4)}
    draw_nodes(axes[1], quad, [(1, 2), (1, 3), (2, 4), (3, 4)])
    axes[1].set_title("quad4: x, then y")
    axes[1].text(0.7, -0.28, "1 → 2 → 3 → 4", ha="center", fontsize=11)
    axes[1].set_xlim(-0.25, 1.7)
    axes[1].set_ylim(-0.45, 1.7)

    xyz = {
        1: (0, 0, 0), 2: (1, 0, 0), 3: (0, 1, 0), 4: (1, 1, 0),
        5: (0, 0, 1), 6: (1, 0, 1), 7: (0, 1, 1), 8: (1, 1, 1),
    }
    hex8 = {n: (x + 0.48 * y, 0.42 * y + z) for n, (x, y, z) in xyz.items()}
    edges = [(1, 2), (1, 3), (2, 4), (3, 4),
             (5, 6), (5, 7), (6, 8), (7, 8),
             (1, 5), (2, 6), (3, 7), (4, 8)]
    draw_nodes(axes[2], hex8, edges)
    axes[2].set_title("hex8: x, then y, then z")
    axes[2].text(0.8, -0.28, "1 → 2 → 3 → 4; 5 → 6 → 7 → 8",
                 ha="center", fontsize=11)
    axes[2].set_xlim(-0.25, 1.85)
    axes[2].set_ylim(-0.45, 1.8)

    fig.suptitle("Tochnog tensor node ordering", fontsize=15)
    fig.tight_layout()
    save(fig, "element_node_order")


def tutorial_elastic_block():
    fig, ax = plt.subplots(figsize=(7.2, 6.2))
    nodes = {1: (0, 0), 2: (1, 0), 3: (2, 0),
             4: (0, 1), 5: (1, 1), 6: (2, 1),
             7: (0, 2), 8: (1, 2), 9: (2, 2)}
    elements = [(1, 2, 5, 4), (2, 3, 6, 5), (4, 5, 8, 7), (5, 6, 9, 8)]
    for number, element in enumerate(elements, 1):
        polygon = Polygon([nodes[n] for n in element], closed=True,
                          facecolor="#dceaf5", edgecolor="#275d8c", linewidth=1.5)
        ax.add_patch(polygon)
        cx = sum(nodes[n][0] for n in element) / 4
        cy = sum(nodes[n][1] for n in element) / 4
        ax.text(cx, cy, f"E{number}", ha="center", va="center", color="#275d8c")
    for number, (x, y) in nodes.items():
        ax.scatter([x], [y], s=35, color="#333333", zorder=3)
        ax.text(x + 0.045, y + 0.045, str(number), fontsize=9, zorder=4)
    for n in (1, 4, 7):
        x, y = nodes[n]
        ax.scatter([x - 0.09], [y], marker="s", s=75, color="#457b9d", zorder=4)
    for n in (1, 2, 3):
        x, y = nodes[n]
        ax.scatter([x], [y - 0.09], marker="^", s=75, color="#457b9d", zorder=4)
    for n in (7, 8, 9):
        x, y = nodes[n]
        ax.annotate("", xy=(x, y + 0.10), xytext=(x, y + 0.65),
                    arrowprops={"arrowstyle": "-|>", "color": "#c44536", "lw": 1.8})
    ax.text(1.0, 2.82, "Three point forces: (0, -5)", ha="center", color="#c44536")
    ax.text(0.7, -0.55, "Blue squares: velx = 0; blue triangles: vely = 0", fontsize=10)
    ax.text(0.7, -0.78, "E = 1000, nu = 0.3; four quad4 elements", fontsize=10)
    ax.set_xlim(-0.45, 2.45)
    ax.set_ylim(-0.95, 3.0)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("Elastic block: mesh, supports and loads", fontsize=14)
    save(fig, "tutorial_elastic_block")


if __name__ == "__main__":
    element_node_order()
    tutorial_elastic_block()
