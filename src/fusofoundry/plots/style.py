"""Shared figure style: colour themes, the kb axis formatter and the gene arrow."""
import matplotlib
import matplotlib.ticker
from matplotlib.patches import Polygon

THEMES = {
    "light": dict(surface="#ffffff", ink="#1a1a1a", muted="#5c6068", grid="#e3e5e8",
                  hues=["#257de0", "#f47230", "#00b894"], neutral="#aeb3ba"),
    "dark": dict(surface="#191919", ink="#ececec", muted="#a0a4ab", grid="#2e3033",
                 hues=["#338ced", "#e76624", "#00a888"], neutral="#5d626a"),
}

KB = matplotlib.ticker.FuncFormatter(lambda x, _: f"{x / 1000:g}")


def arrow(ax, s, e, strand, color, edge, y0=0.0, h=0.9, head=450):
    L = e - s
    hl = min(head, L * 0.5)
    hh = h / 2
    if strand >= 0:
        pts = [(s, y0 - hh * .62), (e - hl, y0 - hh * .62), (e - hl, y0 - hh), (e, y0),
               (e - hl, y0 + hh), (e - hl, y0 + hh * .62), (s, y0 + hh * .62)]
    else:
        pts = [(e, y0 - hh * .62), (s + hl, y0 - hh * .62), (s + hl, y0 - hh), (s, y0),
               (s + hl, y0 + hh), (s + hl, y0 + hh * .62), (e, y0 + hh * .62)]
    ax.add_patch(Polygon(pts, closed=True, fc=color, ec=edge, lw=0.6, joinstyle="round"))
