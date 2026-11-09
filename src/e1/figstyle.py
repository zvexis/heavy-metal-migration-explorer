"""House figure style for the sm-migration experiment.

Until now this was re-derived ad hoc in each analysis script and never saved, so
successive figures disagreed on colours and, worse, on which way depth ran. This
module fixes both.

TWO CONVENTIONS, FIXED HERE
---------------------------
1. **Depth increases downward, z = 0 at the top of the axis.** Earlier figures in
   this project are inconsistent about this. A soil profile drawn with the surface
   at the bottom is read wrongly at a glance, and the error is silent.
2. **Zd = 1 is a reference line, not a floor.** Zd = 1 is the *pristine reference
   value* of the index: the value taken when every metal sits at its LAND
   background. It is not a lower bound. With zero influent concentration, clean
   infiltration strips the profile below its own background, and the runs reach
   -3.77. The index *is* bounded below, but by

       Zd >= -(n-1) = -4        (n = 5 metals)

   which follows from C*_i >= 0 and C_b,i > 0, and which is approached only in the
   limit in which every metal has been removed. So the axis must span negatives
   down to at least -4, never clip at 1, and :func:`zd_axis` draws the reference as
   a line rather than as a limit. Manuscript equations: ``eq:zd-pristine`` for the
   reference value, ``eq:zd-range`` for the -4 bound.

   *Corrected 2026-08-08.* This paragraph previously stated that "eq. zd-pristine
   calls 1 'the physical floor of the index'". That quotation is stale: the phrase
   was removed from the manuscript, and ``eq:zd-pristine`` no longer says it. The
   normative content of the paragraph was already right; what it lacked was the
   actual bound, now given above.

COLOUR
------
Okabe-Ito, which stays distinguishable under the common forms of colour vision
deficiency and in greyscale. One hue per metal, used identically in every figure.
The diverging map for the ``Zd_V1 - Zd_V2`` fields is built from two of the same
anchors, so the maps and the per-metal panels read as one system rather than two.

Nothing here decides scientific content. It decides only how it is drawn.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

#: Okabe-Ito, one per transported metal, in the config's solute order.
METAL_COLOURS = {
    "Cr": "#d55e00",   # vermillion
    "Zn": "#0072b2",   # blue
    "Ni": "#009e73",   # bluish green
    "Cu": "#e69f00",   # orange
    "Pb": "#cc79a7",   # reddish purple
}

#: The pseudo-solute is not a metal; grey keeps it visibly outside the metal set.
PSEUDO_COLOUR = "#4d4d4d"

#: Variant styling. V1 solid, V2 dashed, so the pair is readable in greyscale.
VARIANT_STYLE = {
    "v1": dict(linestyle="-", linewidth=1.6),
    "v2": dict(linestyle="--", linewidth=1.6),
}

#: Diverging map for signed divergence fields, from the same anchors as the metal
#: palette (Zn blue for negative, Cr vermillion for positive) through white.
DIVERGING = LinearSegmentedColormap.from_list(
    "v12_diverging", ["#0072b2", "#ffffff", "#d55e00"], N=256)

#: Reference lines: the pristine index and the ponding switch-off.
REFERENCE_GREY = "#666666"


def apply_style() -> None:
    """Set the rcParams every figure in this experiment shares."""
    mpl.rcParams.update({
        "figure.dpi": 110,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.labelsize": 9,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linewidth": 0.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": False,
        "legend.fontsize": 8,
        "lines.solid_capstyle": "round",
    })


def depth_axis(ax, z_max: float = 1.5) -> None:
    """Depth downward, surface at the top. See the module docstring."""
    ax.set_ylim(z_max, 0.0)
    ax.set_ylabel("depth $z$ (m)")


def zd_axis(ax, reference: float = 1.0) -> None:
    """Label a Zd axis and draw the pristine reference as a LINE, not a bound."""
    ax.set_xlabel(r"$Z_d$ (-)")
    ax.axvline(reference, color=REFERENCE_GREY, linewidth=0.8, linestyle=":",
               zorder=0)


def draw_interfaces(ax, cfg, orientation: str = "horizontal") -> None:
    """Mark the material contacts, read from the config -- never hard-coded.

    The two contacts are not equivalent and the figure should not imply they are:
    at z = 0.5 m the materials share a Kd class, at z = 0.775 m they do not, and
    that is where a total-phase index must jump. Both are drawn the same way here;
    the distinction belongs in the caption and in the data.
    """
    for m in cfg.materials[:-1]:
        line = ax.axhline if orientation == "horizontal" else ax.axvline
        line(m.z_bottom_m, color=REFERENCE_GREY, linewidth=0.7, alpha=0.7,
             zorder=0)


def divergence_norm(d, percentile: float = 99.0) -> TwoSlopeNorm:
    """Symmetric colour scale centred on zero, clipped at a high percentile.

    Centring on zero matters: the sign of ``Zd_V1 - Zd_V2`` carries the physics
    (which variant reads higher, and where). Scaling to the absolute maximum
    instead of a percentile would let a single interface cell flatten the rest of
    the map to white.
    """
    finite = np.abs(np.asarray(d)[np.isfinite(d)])
    lim = float(np.percentile(finite, percentile)) if finite.size else 1.0
    lim = max(lim, 1e-12)
    return TwoSlopeNorm(vmin=-lim, vcenter=0.0, vmax=lim)


def metal_colour(solute: str) -> str:
    return METAL_COLOURS.get(solute, PSEUDO_COLOUR)


def figure_legend(fig, handles, labels, ncol: int = 6) -> None:
    """One legend for the whole figure, below it, rather than one per panel."""
    fig.legend(handles, labels, loc="lower center", ncol=ncol,
               bbox_to_anchor=(0.5, -0.02))


def save(fig, out_dir, stem: str) -> list:
    """Write PNG at 300 dpi AND vector PDF, always.

    Both, every time: the PNG for drafts and the PDF because a raster figure
    cannot be enlarged in typesetting without visible degradation, and
    regenerating months later is exactly when the script has drifted.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    written = []
    for ext in ("png", "pdf"):
        path = out_dir / f"{stem}.{ext}"
        fig.savefig(path)
        written.append(path)
    plt.close(fig)
    return written
