#!/usr/bin/env python3
"""Regenerate the worked-example figures from documented Tochnog runs.

Usage:
    python3 example_figures.py --runs RUN_DIRECTORY [--output FIGURE_DIRECTORY]

RUN_DIRECTORY contains examp1/, examp2/, ... with the .dbs, .flavia.msh and
.flavia.res files written by the executable inputs in the example pages.
Each example produces example_NN.svg and example_NN.pdf.
"""

import argparse
from collections import Counter
from pathlib import Path
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import matplotlib.tri as mtri
import numpy as np

NUMBERS = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 15, 16, 17, 18, 19, 20, 22, 23, 24]

# A panel is (result name, component, label). None requests a mesh-only panel.
FIELDS = {
    1: [("materi_velocity", 0, "x velocity")],
    3: [("s_sig", 0, "stress measure")],
    4: [("temp", 0, "temperature")],
    5: [("materi_displace", 1, "vertical displacement")],
    6: [None],
    7: [None],
    8: [("temp", 0, "temperature"), ("res", 0, "temperature-equation residual")],
    9: [("kap", 0, "effective plastic strain")],
    10: [("va2_sig", 0, "principal stress"), ("s_epp", 0, "equivalent plastic strain")],
    12: [("temp", 0, "temperature")],
    14: [("s_epp", 0, "equivalent plastic strain")],
    15: [None],
    16: [("materi_stress", 1, "vertical stress sigyy")],
    17: [("sd_sig", 0, "deviatoric stress measure")],
    18: [("temp", 0, "temperature"), ("sd_sig", 0, "deviatoric stress measure")],
    20: [("temp", 0, "temperature")],
    22: [("materi_stress", 0, "initial stress sigxx")],
    23: [("s_epp", 0, "equivalent plastic strain")],
    24: [("kap", 0, "effective plastic strain")],
}

DBS_FIELDS = {
    2: ("-pres", 0.0, "normalized pressure (pres / max |pres|)"),
    11: ("-fscal", 1.0, "scalar rate fscal"),
    19: ("-kap", 1.0, "effective plastic strain kap"),
}


def read_mesh(path):
    """Return the largest GiD mesh as node ids, coordinates and elements."""
    candidates = []
    for block in re.split(r"(?m)^MESH\s+", path.read_text())[1:]:
        header, *body = block.splitlines()
        match = re.search(r"Nnode\s+(\d+)", header)
        if not match:
            continue
        nnode = int(match.group(1))
        ids, coordinates, elements = [], [], []
        mode = None
        for raw in body:
            line = raw.strip()
            lower = line.lower()
            if lower == "coordinates":
                mode = "coordinates"
                continue
            if lower == "elements":
                mode = "elements"
                continue
            if lower.startswith("end coordinates") or lower.startswith("end elements"):
                mode = None
                continue
            if not line or line.startswith("#") or mode is None:
                continue
            fields = line.split()
            if mode == "coordinates":
                ids.append(int(fields[0]))
                xyz = [float(value) for value in fields[1:4]]
                coordinates.append(xyz + [0.0] * (3 - len(xyz)))
            else:
                values = [int(value) for value in fields]
                if len(values) >= nnode + 1:
                    elements.append(values[1:nnode + 1])
        candidates.append((ids, np.asarray(coordinates), elements, nnode))
    if not candidates:
        raise ValueError(f"No mesh found in {path}")
    ids, coordinates, elements, nnode = max(candidates, key=lambda item: len(item[2]))
    index = {node: position for position, node in enumerate(ids)}
    indexed_elements = [[index[node] for node in element] for element in elements]
    return ids, coordinates, indexed_elements, nnode


def read_results(path):
    """Read nodal scalar, vector and matrix results from a GiD result file."""
    results = {}
    name = None
    on_nodes = False
    in_values = False
    ids, values = [], []
    for raw in path.read_text().splitlines():
        line = raw.strip()
        match = re.match(r'Result\s+"([^"]+)".*OnNodes', line)
        if match:
            if name is not None:
                results[name] = (ids, values)
            name = match.group(1)
            on_nodes = True
            in_values = False
            ids, values = [], []
            continue
        if name is None or not on_nodes:
            continue
        if line == "Values":
            in_values = True
            continue
        if line == "End Values":
            results[name] = (ids, values)
            name = None
            on_nodes = False
            in_values = False
            continue
        if in_values and line:
            fields = line.split()
            ids.append(int(fields[0]))
            values.append([float(value) for value in fields[1:]])
    if name is not None:
        results[name] = (ids, values)
    return results


def triangles(elements, nnode):
    """Split linear or quadratic GiD elements into plotting triangles."""
    result = []
    for element in elements:
        if nnode == 3:
            result.append(element[0:3])
        elif nnode == 4:
            result.extend(([element[0], element[1], element[2]],
                           [element[0], element[2], element[3]]))
        elif nnode == 6:
            result.extend(([element[0], element[3], element[5]],
                           [element[3], element[1], element[4]],
                           [element[5], element[4], element[2]],
                           [element[3], element[4], element[5]]))
        elif nnode == 9:
            for tri in ([0, 4, 8], [4, 1, 8], [1, 5, 8], [5, 2, 8],
                        [2, 6, 8], [6, 3, 8], [3, 7, 8], [7, 0, 8]):
                result.append([element[index] for index in tri])
    if not result:
        raise ValueError(f"Unsupported two-dimensional element with {nnode} nodes")
    return np.asarray(result, dtype=int)


def nodal_values(result, component, node_ids):
    ids, rows = result
    lookup = {node: row for node, row in zip(ids, rows)}
    values = []
    for node in node_ids:
        row = lookup[node]
        if component >= len(row):
            raise ValueError(f"Missing component {component} for node {node}")
        values.append(row[component])
    return np.asarray(values)


def plot_2d(axis, mesh, result_spec):
    node_ids, coordinates, elements, nnode = mesh
    connectivity = triangles(elements, nnode)
    triangulation = mtri.Triangulation(coordinates[:, 0], coordinates[:, 1], connectivity)
    if result_spec is not None:
        name, component, label = result_spec[:3]
        values = nodal_values(result_spec[3], component, node_ids)
        artist = axis.tripcolor(triangulation, values, shading="flat", cmap="viridis")
        axis.figure.colorbar(artist, ax=axis, shrink=0.82, label=label)
    axis.triplot(triangulation, color="black", linewidth=0.18, alpha=0.42)
    axis.set_aspect("equal")
    axis.set_xlabel("x")
    axis.set_ylabel("y")


def plot_3d(axis, mesh, result_spec):
    node_ids, coordinates, elements, nnode = mesh
    if nnode != 4:
        raise ValueError(f"Expected tet4 output, got {nnode} nodes per element")
    faces = []
    for tet in elements:
        faces.extend(tuple(sorted(face)) for face in
                     ((tet[0], tet[1], tet[2]), (tet[0], tet[1], tet[3]),
                      (tet[0], tet[2], tet[3]), (tet[1], tet[2], tet[3])))
    counts = Counter(faces)
    boundary = [face for face, count in counts.items() if count == 1]
    edges = {tuple(sorted((face[i], face[j])))
             for face in boundary for i, j in ((0, 1), (1, 2), (2, 0))}
    segments = [(coordinates[list(edge), 0], coordinates[list(edge), 2]) for edge in edges]
    axis.add_collection(LineCollection(segments, colors="black", linewidths=0.16, alpha=0.24))
    name, component, label = result_spec[:3]
    values = nodal_values(result_spec[3], component, node_ids)
    artist = axis.scatter(coordinates[:, 0], coordinates[:, 2], c=values,
                          s=5, cmap="viridis", edgecolors="none")
    axis.figure.colorbar(artist, ax=axis, shrink=0.82, label=label)
    axis.set_aspect("equal")
    axis.set_xlabel("x")
    axis.set_ylabel("z")


def read_dbs(path):
    """Read one-dimensional coordinates and labelled nodal values."""
    node_ids, coordinates = [], []
    node_values = {}
    labels = []
    for raw in path.read_text().splitlines():
        fields = raw.split()
        if not fields:
            continue
        if fields[0] == "dof_label":
            labels = fields[1:]
        elif fields[0] == "node":
            node_ids.append(int(fields[1]))
            coordinates.append(float(fields[2]))
        elif fields[0] == "node_dof":
            node_values[int(fields[1])] = [float(value) for value in fields[2:]]
    if not labels:
        raise ValueError(f"No dof_label in {path}")
    return node_ids, np.asarray(coordinates), labels, node_values


def plot_dbs(axis, path, result_spec):
    label, scale, title = result_spec
    node_ids, x, labels, rows = read_dbs(path)
    component = labels.index(label)
    y = np.asarray([rows[node][component] for node in node_ids])
    if scale == 0.0:
        y = y / np.max(np.abs(y))
    else:
        y = y * scale
    axis.plot(x, y, color="tab:blue", linewidth=1.0, marker=".", markersize=2.5)
    if label == "-pres":
        axis.axvline(0.4, color="tab:red", linewidth=0.8, linestyle="--", label="post point x = 0.4")
        axis.legend()
    axis.set_xlabel("x")
    axis.set_ylabel(title)
    axis.grid(True, linewidth=0.25, alpha=0.5)


def new_figure(panel_count):
    figure, axes = plt.subplots(1, panel_count,
                                figsize=(5.4 * panel_count, 4.6), squeeze=False)
    return figure, axes[0]


def generate_gid(number, run_directory, output_directory):
    name = f"examp{number}"
    mesh = read_mesh(run_directory / f"{name}.flavia.msh")
    specs = FIELDS[number]
    if mesh[3] == 4 and len(mesh[1][0]) == 3 and number in (20, 24):
        results = read_results(run_directory / f"{name}.flavia.res")
        figure, axis = new_figure(1)
        spec = specs[0]
        plot_3d(axis[0], mesh, (*spec, results[spec[0]]))
        axis[0].set_title(f"Example {number}: projected tetrahedral mesh and {spec[2]}")
    else:
        results = read_results(run_directory / f"{name}.flavia.res")
        figure, axes = new_figure(len(specs))
        for axis, spec in zip(axes, specs):
            plot_2d(axis, mesh, None if spec is None else (*spec, results[spec[0]]))
            axis.set_title(f"Example {number}" if spec is None else spec[2])
    figure.tight_layout()
    figure.savefig(output_directory / f"example_{number:02d}.svg", bbox_inches="tight")
    figure.savefig(output_directory / f"example_{number:02d}.pdf", bbox_inches="tight")
    plt.close(figure)


def generate_dbs(number, run_directory, output_directory):
    panels = 2 if number == 2 else 1
    figure, axes = new_figure(panels)
    path = run_directory / f"examp{number}.dbs"
    if number == 2:
        node_ids, x, _, _ = read_dbs(path)
        axes[0].plot(x, np.zeros_like(x), marker="|", markersize=7,
                     color="black", linestyle="none")
        axes[0].set_title(f"Example 2: refined bar ({len(node_ids)} nodes)")
        axes[0].set_xlabel("x")
        axes[0].set_yticks([])
        axis = axes[1]
    else:
        axis = axes[0]
    plot_dbs(axis, path, DBS_FIELDS[number])
    axis.set_title(f"Example {number}: {DBS_FIELDS[number][2]}")
    figure.tight_layout()
    figure.savefig(output_directory / f"example_{number:02d}.svg", bbox_inches="tight")
    figure.savefig(output_directory / f"example_{number:02d}.pdf", bbox_inches="tight")
    plt.close(figure)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--runs", required=True, type=Path,
                        help="Directory containing the documented exampN run directories")
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    for number in NUMBERS:
        run_directory = args.runs / f"examp{number}"
        if number in DBS_FIELDS:
            generate_dbs(number, run_directory, args.output)
        else:
            generate_gid(number, run_directory, args.output)
        print(f"generated example_{number:02d}.svg and example_{number:02d}.pdf")


if __name__ == "__main__":
    main()
