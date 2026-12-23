#!/usr/bin/env python3
"""Figure of the wave chapter: the wave packet in the strip.

The example of the chapter raises the scalar at the right edge of the
strip between the times 0.05 and 0.1 and lowers it again between 0.1
and 0.15. The disturbance leaves the edge with the speed of sound and
is damped while it travels. The figure shows the scalar at the end of
the analysis with the position of the disturbance, the distance that
the speed of sound covers between the start of the disturbance and the
end of the analysis.

    tochnog example.dat
    python3 theory_field_wave.py example.flavia.res
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from theory_field_common import (coords, read_results, result_file, save_figure,
                                  scalar, style, out_dir)

import matplotlib.pyplot as plt

SPEED = 1.0
START = 0.05
END = 0.6
RIGHT = 2.0


def main():
    style()
    path = result_file(sys.argv[1] if len(sys.argv) > 1 else None)
    results = read_results(path)
    points = dict((node, (x, y)) for node, x, y in coords(results))
    values = dict(scalar(results, 'scal'))

    fig, ax = plt.subplots(figsize=(5.0, 3.2))
    bottom = sorted((points[node][0], value) for node, value in values.items()
                    if abs(points[node][1]) < 1.e-12)
    x = [p[0] for p in bottom]
    s = [p[1] for p in bottom]
    ax.plot(x, s, 'o-', label='computed')
    front = RIGHT - SPEED * (END - START)
    ax.axvline(front, color='0.4', linestyle='--')
    ax.annotate('front at x = %g' % front, xy=(front, 0.5 * max(s)),
                xytext=(front - 0.9, 0.5 * max(s)), color='0.3',
                arrowprops=dict(arrowstyle='->', color='0.3'))
    ax.set_xlabel('x')
    ax.set_ylabel('scalar')
    ax.set_title('Wave packet in the strip at the end of the analysis')
    ax.legend(frameon=False, loc='upper left')
    save_figure(fig, os.path.join(out_dir(), 'theory_field_wave'))


if __name__ == '__main__':
    main()
