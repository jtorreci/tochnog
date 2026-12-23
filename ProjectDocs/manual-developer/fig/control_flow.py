#!/usr/bin/env python3
"""Figure of the run of Tochnog, for ProjectDocs/manual-developer/control_flow.md.

Regenerate with:

    python3 ProjectDocs/manual-developer/fig/control_flow.py

It writes the two files the style guide asks for, `control_flow.svg` for the
HTML output and `control_flow.pdf` for the printed one, next to this script.
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

HERE = os.path.dirname(os.path.abspath(__file__))

BOX = dict(boxstyle="round,pad=0.22", facecolor="#f2f2f2", edgecolor="#333333",
           linewidth=1.0)
GROUP = dict(boxstyle="round,pad=0.30", facecolor="#ffffff", edgecolor="#666666",
             linewidth=0.9, linestyle=(0, (6, 3)))
ARROW = dict(arrowstyle="-|>", color="#333333", linewidth=1.0,
             shrinkA=0, shrinkB=0, mutation_scale=11)

BOX_W = 6.4
GROUP_W = 8.8
BOX_H = 1.00
GAP = 0.62
TITLE_H = 0.86
SUB_H = 0.80
SUB_GAP = 0.20

# The main flow. "group" entries open a dashed box; "steps" entries draw a
# stack of small boxes inside the dashed box of the group above them.
FLOW = [
    ("main()", "tn.cc", "box", []),
    ("tn::run_main()", "tn_run.cc", "box", []),
    ("run_once(): guard, context, scope", "run_context.cc", "box", []),
    ("initialize()", "initia.cc", "box", []),
    ("input(): initialization part, data part", "input.cc", "box", []),
    ("top(): the loop over the control indices", "top.cc", "group", []),
    ("step_start(): the mesh operations of the index", "top.cc", "box", []),
    ("equilibrium iteration", "top.cc", "group", []),
    ("", "", "steps", ["iteration_start()", "bounda()", "unknown_freeze()",
                       "element_loop()", "solve()", "dof, mpc, locate()"]),
    ("post-solve pass, copy of the version", "top.cc", "box", []),
    ("step_close(): the results of the step", "top.cc", "box", []),
    ("exit_tn(): final output and target check", "miscel.cc", "box", []),
    ("the status of the run", "tn_run.cc", "box", []),
]


def main():
    # first pass: the height of every entry
    heights = []
    for title, module, kind, sub in FLOW:
        if kind == "box":
            heights.append(BOX_H)
        elif kind == "group":
            heights.append(TITLE_H)
        else:
            heights.append(len(sub) * (SUB_H + SUB_GAP) - SUB_GAP)

    total = sum(heights) + GAP * (len(FLOW) - 1)
    unit = 0.42  # inches per unit of the drawing
    fig, ax = plt.subplots(figsize=(7.6, unit * total + 1.0))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, total)
    ax.axis("off")

    x_box = (10 - BOX_W) / 2
    x_group = (10 - GROUP_W) / 2

    y = total
    centres = []
    for (title, module, kind, sub), height in zip(FLOW, heights):
        top = y
        bottom = y - height
        mid = (top + bottom) / 2
        if kind == "box":
            ax.add_patch(FancyBboxPatch((x_box, bottom), BOX_W, height, **BOX))
            ax.text(5, mid + 0.18, title, ha="center", va="center", fontsize=9)
            ax.text(5, mid - 0.26, module, ha="center", va="center",
                    fontsize=7.5, color="#555555")
        elif kind == "group":
            ax.add_patch(FancyBboxPatch((x_group, bottom), GROUP_W, height, **GROUP))
            ax.text(5, mid, title, ha="center", va="center", fontsize=9,
                    style="italic", color="#333333")
            ax.text(5, mid - 0.30, module, ha="center", va="center",
                    fontsize=7.5, color="#555555")
        else:
            step = SUB_H + SUB_GAP
            sy = top
            for name in sub:
                ax.add_patch(FancyBboxPatch((x_box + 0.7, sy - SUB_H), BOX_W - 1.4,
                                            SUB_H, **BOX))
                ax.text(5, sy - SUB_H / 2, name, ha="center", va="center",
                        fontsize=8)
                sy -= step
        centres.append((kind, mid, bottom))
        y = bottom - GAP

    # the arrows between the entries
    for (kind, mid, bottom), (nkind, nmid, nbottom) in zip(centres, centres[1:]):
        start = bottom
        end = nmid + (nmid - nbottom) / 2 if nkind == "group" else nmid + BOX_H / 2
        if nkind == "steps":
            end = nmid + (nmid - nbottom) / 2
        ax.add_patch(FancyArrowPatch((5, start), (5, end), **ARROW))

    ax.set_title("The run of Tochnog", fontsize=12, pad=6)

    fig.subplots_adjust(left=0.02, right=0.98, top=0.955, bottom=0.01)
    fig.savefig(os.path.join(HERE, "control_flow.svg"), format="svg")
    fig.savefig(os.path.join(HERE, "control_flow.pdf"), format="pdf")
    print("wrote control_flow.svg and control_flow.pdf")


if __name__ == "__main__":
    main()
