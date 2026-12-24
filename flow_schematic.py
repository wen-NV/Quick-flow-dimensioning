"""Draw the ordered path as a process schematic."""

from base64 import b64encode
from io import BytesIO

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
    """Render the editor rows in one continuous left-to-right line."""
    nodes = [("Inlet", f"{inlet_bar:g} bar(a)", None)]
    for index, row in enumerate(path, 1):
        kind = row["Type"]
        name = (row["Name"] or "").strip()
        detail = kind if name != kind and name else ""
        if kind in {"Valve Cv", "Valve Kv"} and row["Valve Cv/Kv"]:
            detail = f"{kind.split()[-1]} {row['Valve Cv/Kv']}"
        nodes.append((name or f"{kind} {index}", detail, "Valve" if kind in {"Valve Cv", "Valve Kv"} else kind))
    nodes.append(("Receiving volume", f"{outlet_bar:g} bar(a)", None))

    figure = Figure(figsize=(1.68 * len(nodes), 1.33), facecolor="#f5f8fc")
    ax = figure.add_axes((0, 0, 1, 1))
    ax.set_xlim(-1.12, (len(nodes) - 1) * 2.2 + 1.12)
    ax.set_ylim(-0.86, 0.52)
    ax.axis("off")

    pipe_color = "#365371"
    symbol_color = "#087674"
    positions = [index * 2.2 for index in range(len(nodes))]
    for x, next_x in zip(positions, positions[1:]):
        ax.annotate("", xy=(next_x - 0.42, 0), xytext=(x + 0.42, 0),
                    arrowprops={"arrowstyle": "-|>", "color": pipe_color, "lw": 1.6,
                                "shrinkA": 0, "shrinkB": 0})

    for (name, detail, symbol), x in zip(nodes, positions):
        if symbol is None:
            ax.plot([x - 0.42, x + 0.42], [0, 0], color=symbol_color, lw=1.8)
            ax.add_patch(Circle((x, 0), 0.14, facecolor=figure.get_facecolor(),
                                edgecolor=symbol_color, lw=1.8, zorder=3))
        else:
            for line in SYMBOL_PATHS.get(symbol, SYMBOL_PATHS["Straight tube"]):
                dx, dy = zip(*line)
                ax.plot([x + offset for offset in dx], dy,
                        color=symbol_color, lw=1.8, solid_capstyle="round")
        ax.text(x, -0.33, fit_label(name, width=21), ha="center",
                va="top", fontsize=9, weight="bold", color="#152d46", parse_math=False)
        if detail:
            ax.text(x, -0.59, fit_label(detail, width=25), ha="center",
                    va="top", fontsize=8, color="#365371", parse_math=False)

    return figure


def flow_path_html(figure):
    """Scale the schematic to the available width with room for readable labels."""
    width = round(figure.get_figwidth() * 100)
    minimum_width = round(width * 2 / 3)
    with BytesIO() as buffer:
        figure.savefig(buffer, format="png", dpi=150)
        encoded_image = b64encode(buffer.getvalue()).decode("ascii")
    return f"""
        <div role="region" aria-label="Flow path schematic" tabindex="0"
             style="width: 100%; overflow-x: auto;">
            <img src="data:image/png;base64,{encoded_image}" alt="Flow path from inlet to receiving volume"
                 style="display: block; width: clamp({minimum_width}px, 100%, {width}px);
                        max-width: none; height: auto; border-radius: 0.5rem;">
        </div>
    """
