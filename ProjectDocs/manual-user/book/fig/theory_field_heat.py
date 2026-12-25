#!/usr/bin/env python3
"""Figure of the heat chapter: the temperature in the slab.

The example of the chapter is a slab of one unit length with a
temperature of 1 at the left edge and a convection to an environment of
temperature 0 at the right edge. The figure shows the temperature along
the bottom edge at the steady state, with the analytic solution
T(x) = 1 - x/2 that the run reproduces.

    tochnog example.dat
    python3 theory_field_heat.py example.flavia.res
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from theory_field_common import (coords, read_results, result_file, save_figure,
                                  scalar, style, out_dir)

import matplotlib.pyplot as plt


def main():
    style()
    path = result_file(sys.argv[1] if len(sys.argv) > 1 else None)
    results = read_results(path)
    points = dict((node, (x, y)) for node, x, y in coords(results))
    values = dict(scalar(results, 'temp'))

    fig, ax = plt.subplots(figsize=(5.0, 3.2))
    bottom = sorted((points[node][0], value) for node, value in values.items()
                    if abs(points[node][1]) < 1.e-12)
    x = [p[0] for p in bottom]
    t = [p[1] for p in bottom]
    ax.plot(x, t, 'o-', label='computed')
    ax.plot([0, 1], [1.0, 0.5], '--', color='0.4', label='analytic')
    ax.set_xlabel('x')
    ax.set_ylabel('temperature')
    ax.set_title('Temperature in the slab at the steady state')
    ax.set_xlim(-0.05, 1.05)
    ax.legend(frameon=False, loc='upper right')
    save_figure(fig, os.path.join(out_dir(), 'theory_field_heat'))


if __name__ == '__main__':
    main()
