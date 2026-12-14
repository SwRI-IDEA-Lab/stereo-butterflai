"""House style for every figure in this project, in light and dark.

The palette is the ``dataviz`` skill's validated default instance, used
UNCHANGED, and it is the same instance the sibling GN_Next_Gen repo uses -- so
figures from the two projects read as one system, and the skill's published
validation applies as written (worst adjacent-pair CVD dE 9.1 light / 8.4 dark;
the first three slots clear the all-pairs floors in both modes).  The skill's
``validate_palette.js`` could not be re-run here (no Node on this machine),
which is exactly why nothing is re-stepped or invented.

Rules carried from the skill that are easy to break by accident:

* identity is never colour alone -- every multi-series panel has a legend, and
  series are directly labelled where there is room;
* one y-axis per panel, never a twin scale;
* ordered quantities get the sequential ramp, not categorical hues;
* grid and spines recede; data is the darkest thing in the frame.
"""

from __future__ import annotations

import textwrap
from contextlib import contextmanager
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.text import Text

CATEGORICAL_LIGHT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100",
                     "#e87ba4", "#008300", "#6250d6", "#e34948"]
CATEGORICAL_DARK = ["#3987e5", "#d95926", "#199e70", "#c98500",
                    "#d55181", "#0ca30c", "#9085e9", "#e66767"]

SEQUENTIAL_LIGHT = ["#86b6ef", "#5598e7", "#2a78d6", "#256abf", "#184f95", "#0d366b"]
SEQUENTIAL_DARK = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95"]

STATUS = {"good": "#0ca30c", "warning": "#fab219", "serious": "#ec835a", "critical": "#d03b3b"}

THEMES = {
    "light": {"surface": "#fcfcfb", "text_primary": "#0b0b0b", "text_secondary": "#52514e",
              "grid": "#d9d8d4", "categorical": CATEGORICAL_LIGHT,
              "sequential": SEQUENTIAL_LIGHT},
    "dark": {"surface": "#1a1a19", "text_primary": "#f0efec", "text_secondary": "#c3c2b7",
             "grid": "#383835", "categorical": CATEGORICAL_DARK,
             "sequential": SEQUENTIAL_DARK},
}

CAPTION_FILL = 0.92
CAPTION_CHARS_PER_INCH = 16.0


def palette(mode: str = "light") -> dict:
    return THEMES[mode]


def rc_params(mode: str = "light") -> dict:
    t = palette(mode)
    return {
        "figure.facecolor": t["surface"], "axes.facecolor": t["surface"],
        "savefig.facecolor": t["surface"], "text.color": t["text_primary"],
        "axes.labelcolor": t["text_secondary"], "axes.edgecolor": t["grid"],
        "xtick.color": t["text_secondary"], "ytick.color": t["text_secondary"],
        "xtick.labelcolor": t["text_secondary"], "ytick.labelcolor": t["text_secondary"],
        "grid.color": t["grid"], "grid.linewidth": 0.6, "axes.grid": True,
        "axes.grid.axis": "y", "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlecolor": t["text_primary"], "axes.titlesize": 10,
        "axes.titleweight": "bold", "axes.labelsize": 9,
        "xtick.labelsize": 8, "ytick.labelsize": 8,
        "legend.fontsize": 8, "legend.frameon": False,
        "lines.linewidth": 2.0, "lines.markersize": 5,
        "font.size": 9, "figure.dpi": 130, "savefig.dpi": 130,
        "figure.constrained_layout.use": True,
        "axes.prop_cycle": mpl.cycler(color=t["categorical"]),
    }


@contextmanager
def figure_style(mode: str = "light"):
    """Apply the house style for one mode, then restore whatever was set."""
    with plt.rc_context(rc_params(mode)):
        yield palette(mode)


def wrap_caption(fig, text: str, size: float = 8) -> str:
    width_inches = fig.get_size_inches()[0]
    target = width_inches * fig.dpi * CAPTION_FILL
    try:
        renderer = fig.canvas.get_renderer()
        pixels = Text(0, 0, text, fontsize=size, figure=fig).get_window_extent(renderer).width
    except (AttributeError, RuntimeError):
        pixels = len(text) / CAPTION_CHARS_PER_INCH * fig.dpi
    if pixels <= target:
        return text
    return textwrap.fill(text, max(24, int(len(text) * target / pixels)))


def caption(fig, text: str, mode: str = "light", *, size: float = 8) -> None:
    """A line under the figure saying what the reader should take from it."""
    fig.supxlabel(wrap_caption(fig, text, size), fontsize=size,
                  color=palette(mode)["text_secondary"], ha="center")


def save_both_modes(builder, out_dir, stem: str, *, formats=("png",)) -> list[Path]:
    """Render ``builder(mode)`` once per mode and write ``<stem>_<mode>.<ext>``.

    Writing both from the same code keeps the dark variant a SELECTED design
    rather than an automatic inversion: the palette's dark steps were chosen
    for the dark surface.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    written = []
    for mode in ("light", "dark"):
        with figure_style(mode):
            fig = builder(mode)
            for ext in formats:
                p = out_dir / f"{stem}_{mode}.{ext}"
                fig.savefig(p, bbox_inches="tight")
                written.append(p)
            plt.close(fig)
    return written
