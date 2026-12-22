"""Shared figure style for the manuscript figures.

Every figure is drawn at its final printed size, so the font sizes below are the
sizes that reach the page. The body text of the OUP two-column layout is 9 pt;
nothing here is smaller than that.

Colours are Okabe--Ito, which stays separable under deuteranopia, protanopia and
tritanopia and in greyscale.
"""
import matplotlib as mpl
import matplotlib.pyplot as plt

# ---------------------------------------------------------------- colours -------------
OURS   = "#0072B2"   # blue        -- the block ridge (this work)
HEAD   = "#D55E00"   # vermillion  -- the trained head / mmCSM-PPI
THIRD  = "#009E73"   # bluish green-- a third method
MUTED  = "#8A8A8A"   # grey        -- not distinguishable from zero
INK    = "#1A1A1A"
SUBTLE = "#5F5F5F"
RULE   = "#C8C8C8"
PANEL  = "#F2F2F2"

# one column and two columns of the OUP "contemporary, large" layout, in inches
COL1, COL2 = 3.33, 6.93

mpl.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,          # embed real glyphs, not type 3
    "savefig.dpi": 600, "figure.dpi": 150,
    "figure.facecolor": "white", "axes.facecolor": "white",
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "font.size": 11,
    "axes.titlesize": 12, "axes.labelsize": 11.5,
    "xtick.labelsize": 11, "ytick.labelsize": 11,
    "legend.fontsize": 11, "legend.frameon": False,
    "axes.titlelocation": "left", "axes.titlepad": 9,
    "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": SUBTLE, "ytick.color": SUBTLE,
    "axes.edgecolor": "#B4B4B4", "axes.linewidth": 0.9,
    "grid.color": "#E4E4E4", "grid.linewidth": 0.8,
    "xtick.major.width": 0.9, "ytick.major.width": 0.9,
    "xtick.major.size": 3.5, "ytick.major.size": 3.5,
    "lines.solid_capstyle": "round",
})


def despine(ax, keep=("left", "bottom")):
    for side, sp in ax.spines.items():
        sp.set_visible(side in keep)


def panel_tag(ax, letter, dx=-0.085, dy=1.10):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=13.5,
            fontweight="bold", va="top", ha="left", color=INK)


def fit_width(fig, out, target=COL2, iters=6, tol=0.012):
    """Save `fig` so that the cropped PDF is exactly `target` inches wide.

    savefig(bbox_inches="tight") crops to the drawn content, so the file's width
    is not the declared figsize and LaTeX would then scale the figure -- and
    scale every font size with it. This grows or shrinks the canvas until the
    cropped width is the target, which keeps the point sizes set in this module
    the sizes that reach the page.
    """
    fig.canvas.draw()
    for _ in range(iters):
        w = fig.get_tightbbox(fig.canvas.get_renderer()).width
        if abs(w - target) < tol:
            break
        cur = fig.get_size_inches()
        fig.set_size_inches(cur[0] + (target - w), cur[1])
        fig.canvas.draw()
    fig.savefig(out, bbox_inches="tight")
    return fig.get_tightbbox(fig.canvas.get_renderer()).width
