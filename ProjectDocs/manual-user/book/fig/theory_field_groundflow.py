#!/usr/bin/env python3
"""Figure of the groundwater chapter: the head in the strip.

The example of the chapter imposes a hydraulic head of -1 at the left
edge of a strip of soil; the head diffuses into the strip. The figure
shows the head at the end of the analysis with the error-function
solution of the diffusion equation on the half line,
h(x) = -erfc(x / (2 sqrt(k t / C))).

    tochnog example.dat
    python3 theory_field_groundflow.py example.flavia.res
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from theory_field_common import (coords, read_results, result_file, save_figure,
                                  scalar, style, out_dir)

import matplotlib.pyplot as plt

K = 1.0
C = 1.0
T = 0.25


def main():
    style()
    path = result_file(sys.argv[1] if len(sys.argv) > 1 else None)
    results = read_results(path)
    points = dict((node, (x, y)) for node, x, y in coords(results))
    values = dict(scalar(results, 'pres'))

    fig, ax = plt.subplots(figsize=(5.0, 3.2))
    bottom = sorted((points[node][0], value) for node, value in values.items()
                    if abs(points[node][1]) < 1.e-12)
    x = [p[0] for p in bottom]
    h = [p[1] for p in bottom]
    ax.plot(x, h, 'o-', label='computed')
    exact = [-math.erfc(xi / (2.0 * math.sqrt(K * T / C))) for xi in x]
    ax.plot(x, exact, '--', color='0.4', label='error function')
    ax.set_xlabel('x')
    ax.set_ylabel('hydraulic head')
    ax.set_title('Head in the strip after the diffusion (t = %g)' % T)
    ax.legend(frameon=False, loc='lower right')
    save_figure(fig, os.path.join(out_dir(), 'theory_field_groundflow'))


if __name__ == '__main__':
    main()
