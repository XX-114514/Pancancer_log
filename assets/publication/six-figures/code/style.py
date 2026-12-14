"""Shared visual system for the six main figures.

Implements docs/FIGURE_DESIGN_PLAN_20261215.md section 1:
  - two-colour semantic axis (immune = teal, vascular = red-orange, rest neutral)
  - one scale ribbon shared by Figures 4, 5, 6
  - five fixed type sizes
  - one outer margin and a 12-column grid
No numbers, models or test families are changed here; this file only draws.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle, FancyBboxPatch
import numpy as np
import os

# ---------------------------------------------------------------- palette ---
INK      = "#15303F"   # titles, panel letters
TEXT     = "#2E4552"   # axis labels, tick labels
MUTED    = "#8A98A2"   # footnotes, auxiliary rules
RULE     = "#D6DDE2"   # hairlines, spines
PAPER    = "#FFFFFF"

IMMUNE      = "#0E8A7D"   # the immune line: Tex - Tph-like - Treg, regions
IMMUNE_MID  = "#5FB8AD"
IMMUNE_PALE = "#BFE2DD"

VASCULAR      = "#D1543A"  # the vascular line: endothelium - mural - hypoxia
VASCULAR_MID  = "#E79279"
VASCULAR_PALE = "#F6D9CF"

NEUTRAL      = "#9EABB4"   # everything that is not one of the two lines
NEUTRAL_MID  = "#BFC9D0"
NEUTRAL_PALE = "#E6EBEE"

# diverging map for correlation panels: deliberately neither axis colour
DIVERGING = LinearSegmentedColormap.from_list(
    "slate_clay", ["#2F5F80", "#7FA3BC", "#DCE5EB", "#F5F2EE",
                   "#EBC9BC", "#C9826C", "#A33F28"])
SEQ_IMMUNE = LinearSegmentedColormap.from_list(
    "seq_immune", ["#FFFFFF", "#D8EDE9", "#8FCCC3", "#3FA397", "#0E6D63"])
SEQ_VASC = LinearSegmentedColormap.from_list(
    "seq_vasc", ["#FFFFFF", "#FBE4DB", "#F0B29C", "#DD7A5C", "#AE3F25"])
SEQ_NEUTRAL = LinearSegmentedColormap.from_list(
    "seq_neutral", ["#FFFFFF", "#E2E8EC", "#B4C2CC", "#7C8F9C", "#445A68"])

# ------------------------------------------------------------- type scale ---
T_FIGTITLE = 19   # 1 figure number + figure title
T_PANEL    = 12.5  # 2 panel title (one step below the figure title)
T_LETTER   = 13   # 3 panel letter, bold
T_AXIS     = 10.5  # 4 axis label
T_TICK     = 9.8   # 5 tick label
T_FOOT     = 9.2  # footnote

FONTS = ["Avenir Next", "Avenir", "Helvetica Neue", "Helvetica", "Arial",
         "DejaVu Sans"]

# ------------------------------------------------------------ page metrics --
PAGE_W = 13.65         # inches; 2730 px at 200 dpi, as in the current figures
MARGIN_L = 0.052
MARGIN_R = 0.978
DPI = 200


def apply_rc():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": FONTS,
        "figure.facecolor": PAPER,
        "axes.facecolor": PAPER,
        "savefig.facecolor": PAPER,
        "text.color": TEXT,
        "axes.labelcolor": TEXT,
        "axes.edgecolor": RULE,
        "xtick.color": TEXT,
        "ytick.color": TEXT,
        "xtick.labelsize": T_TICK,
        "ytick.labelsize": T_TICK,
        "axes.labelsize": T_AXIS,
        "axes.linewidth": 0.8,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "xtick.major.size": 3.0,
        "ytick.major.size": 3.0,
        "legend.frameon": False,
        "axes.grid": False,
        "pdf.fonttype": 42,
    })


def figure(height_px, width_px=2730):
    apply_rc()
    return plt.figure(figsize=(width_px / DPI, height_px / DPI), dpi=DPI)


def title(fig, number, text, y=None):
    """Figure number in the immune accent, title in ink."""
    h = fig.get_size_inches()[1]
    if y is None:
        y = 1 - (0.40 / h)
    fig.text(MARGIN_L, y, number, fontsize=T_FIGTITLE, fontweight="bold",
             color=IMMUNE, va="center", ha="left")
    fig.text(MARGIN_L + 0.040, y, text, fontsize=T_FIGTITLE,
             fontweight="bold", color=INK, va="center", ha="left")


def panel(ax, letter, text, dy=10, extra=None, x0=0.0):
    """Bold letter then a one-step-smaller panel title, above the axes."""
    ax.annotate(letter, (x0, 1.0), xycoords="axes fraction",
                xytext=(0, dy), textcoords="offset points",
                fontsize=T_LETTER, fontweight="bold", color=INK,
                va="bottom", ha="left", annotation_clip=False)
    ax.annotate(text, (x0, 1.0), xycoords="axes fraction",
                xytext=(19, dy), textcoords="offset points",
                fontsize=T_PANEL, fontweight="bold", color=INK,
                va="bottom", ha="left", annotation_clip=False)
    if extra:
        ax.annotate(extra, (1.0, 1.0), xycoords="axes fraction",
                    xytext=(0, dy + 1), textcoords="offset points",
                    fontsize=T_TICK, color=MUTED, va="bottom", ha="right",
                    annotation_clip=False)


def footnote(fig, text, y=None):
    h = fig.get_size_inches()[1]
    if y is None:
        y = 0.30 / h
    fig.text(MARGIN_L, y, text, fontsize=T_FOOT, color=MUTED,
             va="center", ha="left")


def tidy(ax, left=True, bottom=True, grid=None):
    for side, keep in (("left", left), ("bottom", bottom),
                       ("top", False), ("right", False)):
        ax.spines[side].set_visible(keep)
    if grid in ("x", "both"):
        ax.xaxis.grid(True, color=RULE, lw=0.6, alpha=0.9)
    if grid in ("y", "both"):
        ax.yaxis.grid(True, color=RULE, lw=0.6, alpha=0.9)
    ax.set_axisbelow(True)


# ----------------------------------------------------------- scale ribbon ---
SCALES = [("contact", "10 µm"), ("region", "200 µm"), ("gradient", "200 µm +")]


def scale_ribbon(fig, active, x=0.700, y=None, w=0.278, h=0.028):
    """The one new graphic element: where this figure sits on the scale axis.

    `active` is 'contact', 'region' or 'gradient'.
    """
    if y is None:
        y = 1 - (0.40 / fig.get_size_inches()[1]) - h / 2
    seg = w / len(SCALES)
    for i, (name, length) in enumerate(SCALES):
        on = (name == active)
        face = IMMUNE if (on and name == "region") else (
            VASCULAR if on else NEUTRAL_PALE)
        box = FancyBboxPatch(
            (x + i * seg + 0.0016, y), seg - 0.0032, h,
            boxstyle="round,pad=0,rounding_size=0.004",
            transform=fig.transFigure, facecolor=face,
            edgecolor="none", zorder=5)
        fig.add_artist(box)
        fig.text(x + i * seg + seg / 2, y + h / 2, name,
                 transform=fig.transFigure, ha="center", va="center",
                 fontsize=T_FOOT, fontweight="bold" if on else "normal",
                 color=PAPER if on else MUTED, zorder=6)
        fig.text(x + i * seg + seg / 2, y - 0.012, length,
                 transform=fig.transFigure, ha="center", va="top",
                 fontsize=T_FOOT - 0.8,
                 color=TEXT if on else MUTED, zorder=6)



def value_label(ax, x, y, text, color, dx=0.0, dy=0.0, ha="left", va="center",
                size=None, weight="bold"):
    ax.annotate(text, (x, y), xytext=(dx, dy), textcoords="offset points",
                ha=ha, va=va, fontsize=size or T_TICK, color=color,
                fontweight=weight, annotation_clip=False)


def data_dir():
    """Directory holding the figure tables, whether these scripts are run from
    the repository (assets/publication/six-figures/code) or from a scratch
    checkout beside it."""
    here = os.path.dirname(os.path.abspath(__file__))
    for cand in (os.path.join(here, ".."),
                 os.path.join(here, "..", "polish_wt", "assets", "publication",
                              "six-figures")):
        if os.path.exists(os.path.join(cand, "corr.csv")):
            return os.path.abspath(cand)
    raise SystemExit("figure data not found next to " + here)
