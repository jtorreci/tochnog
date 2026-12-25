#!/usr/bin/env python3
"""Figure of the contact chapter: the temperature in the block.

The example of the chapter presses a block against a rigid wall and
slides it along the wall. The heat of the friction is generated at the
contact surface and diffuses into the block. The figure shows the
temperature of the block at the end of the analysis.

    tochnog example.dat
    python3 theory_field_contact.py example.flavia.res
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from theory_field_common import (coords, read_results, result_file, save_figure,
                                  scalar, style, out_dir)

import matplotlib.pyplot as plt
import numpy as np


def main():
    style()
    path = result_file(sys.argv[1] if len(sys.argv) > 1 else None)
    results = read_results(path)
    points = dict((node, (x, y)) for node, x, y in coords(results))
    values = dict(scalar(results, 'temp'))

    x = np.array([points[node][0] for node in values])
    y = np.array([points[node][1] for node in values])
    t = np.array([values[node] for node in values])

    fig, ax = plt.subplots(figsize=(4.2, 3.6), layout='constrained')
    levels = np.linspace(t.min(), t.max(), 9)
    contour = ax.tricontourf(x, y, t, levels=levels, cmap='Greys')
    ax.tricontour(x, y, t, levels=levels, colors='0.3', linewidths=0.4)
    for node in sorted(values):
        ax.plot(points[node][0], points[node][1], 'o', color='0.2', markersize=3)
    ax.plot([0, 1], [1, 1], color='0.6', linewidth=2.0)
    ax.annotate('wall', xy=(0.05, 1.02), color='0.4')
    bar = fig.colorbar(contour, ax=ax, fraction=0.046, pad=0.04)
    bar.set_label('temperature')
    ax.set_xlabel('x')
    ax.set_ylabel('y')
    ax.set_title('Temperature in the block after the frictional heating',
                 fontsize=9)
    ax.set_aspect('equal')
    save_figure(fig, os.path.join(out_dir(), 'theory_field_contact'))


if __name__ == '__main__':
    main()
