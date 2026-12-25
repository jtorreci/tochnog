#!/usr/bin/env python3
"""Shared helpers for the figures of the field-equation chapters.

Every figure of this directory is made from the output of a run of the
example of its chapter: the program writes the results of the last time
step in a GiD post results file (`.flavia.res`). The functions below
read that file and write the figure in the two formats that the manual
uses: SVG for the HTML manual and PDF for the printed manual.

Usage of a figure script:

    tochnog example.dat        # a run of the example of the chapter
    python3 theory_field_heat.py [example.flavia.res]

The result file is taken from the command line, or from the file with
the same base name as the input file in the working directory.
"""
import os
import re
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

RESULT = re.compile(r'^Result\s+"([^"]+)"', re.M)
VALUES = re.compile(r'Values\n(.*?)End Values', re.S)


def read_results(path):
    """Return the results of a GiD post results file as a dictionary.

    The keys are the result names ('temp', 'coord', 'groundflow_velo',
    ...); the values are a list of (node number, list of values).
    """
    text = open(path, encoding='utf-8', errors='replace').read()
    blocks = RESULT.split(text)
    results = {}
    for i in range(1, len(blocks), 2):
        name = blocks[i]
        body = blocks[i + 1]
        match = VALUES.search(body)
        if not match:
            continue
        rows = []
        for line in match.group(1).strip().splitlines():
            parts = line.split()
            if len(parts) < 2:
                continue
            rows.append((int(parts[0]), [float(p) for p in parts[1:]]))
        results[name] = rows
    return results


def result_file(base=None):
    """The result file of a run: the argument, or <base>.flavia.res."""
    if base:
        return base
    for name in sorted(os.listdir('.')):
        if name.endswith('.flavia.res'):
            return name
    raise SystemExit('no .flavia.res file found; run the example first')


def scalar(results, name):
    """The values of a scalar result as a list of (node, value)."""
    return [(node, values[0]) for node, values in results[name]]


def coords(results):
    """The coordinates of the nodes as a list of (node, x, y)."""
    return [(node, values[0], values[1]) for node, values in results['coord']]


def style():
    """The plain style of the figures of the manual."""
    plt.rcParams.update({
        'font.family': 'serif',
        'font.size': 10,
        'axes.linewidth': 0.8,
        'axes.grid': True,
        'grid.linewidth': 0.4,
        'grid.alpha': 0.5,
        'lines.linewidth': 1.4,
        'figure.dpi': 100,
        'savefig.bbox': 'tight',
    })


def save_figure(fig, base):
    """Write the figure as <base>.svg and <base>.pdf."""
    fig.savefig(base + '.svg')
    fig.savefig(base + '.pdf')
    print('wrote %s.svg and %s.pdf' % (base, base))


def out_dir():
    """The directory of the figures."""
    return os.path.dirname(os.path.abspath(__file__))
