"""Draw the ordered path as a process schematic."""

import math

from matplotlib.figure import Figure
from matplotlib.patches import Circle


SYMBOL_PATHS = {
    "Straight tube": (
        ((-0.42, 0), (0.42, 0)),
        ((-0.28, 0.11), (0.28, 0.11)),
        ((-0.28, -0.11), (0.28, -0.11)),
    ),
    "Bend tube": (
        ((-0.42, 0), (-0.23, 0), (-0.23, 0.23), (0.23, 0.23), (0.23, 0), (0.42, 0)),
    ),
    "Barb": (
        ((-0.42, 0), (0.42, 0)),
        ((-0.28, -0.17), (-0.28, 0.17), (-0.09, 0.05), (-0.09, 0.17), (0.24, 0), (-0.28, -0.17)),
    ),
    "LBarb": (
        ((-0.42, 0), (-0.23, 0), (-0.23, 0.23), (0.16, 0.23), (0.16, 0), (0.42, 0)),
        ((0.04, 0.14), (0.16, 0.02), (0.28, 0.14)),
    ),
    "Orifice": (
        ((-0.42, 0), (0.42, 0)),
        ((-0.06, -0.20), (-0.06, 0.20)),
        ((0.06, -0.20), (0.06, 0.20)),
    ),
    "Compression fitting": (
        ((-0.42, 0), (0.42, 0)),
        ((-0.33, 0), (-0.22, 0.19), (0.22, 0.19), (0.33, 0), (0.22, -0.19), (-0.22, -0.19), (-0.33, 0)),
    ),
    "Valve": (
        ((-0.42, 0), (-0.32, 0)),
        ((-0.32, -0.20), (-0.32, 0.20), (0.32, -0.20), (0.32, 0.20), (-0.32, -0.20)),
        ((0.32, 0), (0.42, 0)),
    ),
}


def fit_label(text, width):
    """Keep long identifiers readable while fitting them in one column."""
    text = " ".join(text.split())
    return text if len(text) <= width else text[:width - 1] + "…"


def draw_flow_path(path, inlet_bar, outlet_bar):
    """Render the editor rows in flow order, wrapping long paths across rows."""
    nodes = [("Inlet", f"{inlet_bar:g} bar(a)", None)]
    for index, row in enumerate(path, 1):
        kind = row["Type"]
        name = (row["Name"] or "").strip()
        detail = kind if name != kind and name else ""
        if kind in {"Valve Cv", "Valve Kv"} and row["Valve Cv/Kv"]:
            detail = f"{kind.split()[-1]} {row['Valve Cv/Kv']}"
        nodes.append((name or f"{kind} {index}", detail, "Valve" if kind in {"Valve Cv", "Valve Kv"} else kind))
    nodes.append(("Receiving volume", f"{outlet_bar:g} bar(a)", None))

    columns = min(5, len(nodes))
    rows = math.ceil(len(nodes) / columns)
    figure = Figure(figsize=(1.68 * columns, 1.33 * rows), facecolor="#f5f8fc")
    ax = figure.add_axes((0, 0, 1, 1))
    ax.set_xlim(-1.12, (columns - 1) * 2.2 + 1.12)
    ax.set_ylim(-1.45 * (rows - 1) - 0.86, 0.52)
    ax.axis("off")

    pipe_color = "#365371"
    symbol_color = "#087674"
    positions = []
    for index in range(len(nodes)):
        row, column = divmod(index, columns)
        direction = 1 if row % 2 == 0 else -1
        x = (column if direction == 1 else columns - 1 - column) * 2.2
        positions.append((x, -1.45 * row, direction))

    for (x, y, direction), (next_x, next_y, next_direction) in zip(positions, positions[1:]):
        start = x + 0.42 * direction
        end = next_x - 0.42 * next_direction
        if y != next_y:
            corner = x + 0.94 * direction
            ax.plot([start, corner, corner], [y, y, next_y], color=pipe_color, lw=1.6)
            start = corner
        ax.annotate("", xy=(end, next_y), xytext=(start, next_y),
                    arrowprops={"arrowstyle": "-|>", "color": pipe_color, "lw": 1.6,
                                "shrinkA": 0, "shrinkB": 0})

    for (name, detail, symbol), (x, y, direction) in zip(nodes, positions):
        if symbol is None:
            ax.plot([x - 0.42, x + 0.42], [y, y], color=symbol_color, lw=1.8)
            ax.add_patch(Circle((x, y), 0.14, facecolor=figure.get_facecolor(),
                                edgecolor=symbol_color, lw=1.8, zorder=3))
        else:
            for line in SYMBOL_PATHS.get(symbol, SYMBOL_PATHS["Straight tube"]):
                dx, dy = zip(*line)
                ax.plot([x + direction * offset for offset in dx], [y + offset for offset in dy],
                        color=symbol_color, lw=1.8, solid_capstyle="round")
        ax.text(x, y - 0.33, fit_label(name, width=21), ha="center",
                va="top", fontsize=9, weight="bold", color="#152d46", parse_math=False)
        if detail:
            ax.text(x, y - 0.59, fit_label(detail, width=25), ha="center",
                    va="top", fontsize=8, color="#365371", parse_math=False)

    return figure
