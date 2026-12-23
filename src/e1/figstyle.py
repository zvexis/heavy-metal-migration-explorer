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

import re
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

    PUBLICATION MODE. If FIG_PUB_DIR is set in the environment, the figure is
    restyled for print before saving and written to that directory instead, so
    the archived figures keep their hashes (the report gate pins them):

    * the in-figure title and the provenance footer are dropped -- the caption
      carries both, and at 15.5 cm they are unreadable anyway;
    * every text artist is enlarged by FIG_PUB_SCALE (default 2.2), because the
      figure is drawn 13.5 in wide and printed 6.1 in wide;
    * log-axis ticks read 1, 10, 100, 1000, and switch to power notation only
      from 10^4 upward (and below 0.01).
    """
    import os

    from matplotlib.ticker import FuncFormatter

    pub_dir = os.environ.get("FIG_PUB_DIR")
    if pub_dir:
        _publication(fig, float(os.environ.get("FIG_PUB_SCALE", "2.2")))
        out_dir = Path(pub_dir)

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    written = []
    for ext in ("png", "pdf"):
        path = out_dir / f"{stem}.{ext}"
        fig.savefig(path)
        written.append(path)
    plt.close(fig)
    return written


def _plain_tick(value, _pos=None) -> str:
    """Decades only: 0.01, 0.1, 1, 10, 100, 1000 in plain numbers, 10^n beyond.

    Non-decade ticks get no label -- on a symlog axis matplotlib places many,
    and labelling them all overlapped into unreadable strings.
    """
    if value == 0:
        return "0"
    a = abs(value)
    e = float(np.log10(a))
    if abs(e - round(e)) > 1e-6:
        return ""
    e = int(round(e))
    sign = "\u2212" if value < 0 else ""
    if -3 <= e <= 3:
        return sign + ("%g" % (10.0 ** e))
    return sign + "$10^{%d}$" % e


def _publication(fig, scale: float) -> None:
    """Restyle one built figure for a 15.5 cm printed width. Mutates `fig`."""
    from matplotlib.ticker import FuncFormatter

    # A long rotated label is what limits the type size: at 5 facets the y label
    # is as tall as the canvas. Short forms, with the caption carrying the
    # day-182 qualifier.
    short = {
        "day-182 peat pct of background": "peat, % of background",
        "delivered water at 182 d (m)": "delivered water (m)",
        # F5: the caption states what the bars are a fraction of, but a figure
        # with no axis title at all is worse -- keep a short one.
        "fraction of the analytic envelope where the statement holds":
            "fraction of parameter space",
        "F5 disclosure: the analytic certificate region": "analytic certificate",
    }
    for ax in fig.axes:
        if ax.get_ylabel() in short:
            ax.set_ylabel(short[ax.get_ylabel()])
        if ax.get_xlabel() in short:
            ax.set_xlabel(short[ax.get_xlabel()])
        if ax.get_title() in short:
            ax.set_title(short[ax.get_title()])

    # Long annotations spill across facet edges once the type grows. Shorten the
    # repeated ones and keep the shared control note in the first panel only;
    # the caption says the rest.
    ann_short = {"site (adopted)": "", "LAND 2025-01-01": "",
                 "site": "", "LAND 2025": "",
                 # ^ F4: the legend already names both editions by marker shape
                 # (circle = adopted site edition, diamond = current LAND
                 # edition). The in-plot labels repeat it five times each and
                 # collide with the verdict and the tick row.
                 "unresolved_vs_reference": "unresolved",
                 "resolved_above_reference": "above reference",
                 "resolved_below_reference": "below reference",
                 "degenerate_slope": "degenerate",
                 "unresolved vs reference": "unresolved",
                 "resolved above reference": "above reference",
                 "resolved below reference": "below reference",
                 "degenerate slope": "degenerate"}
    first_ax = fig.axes[0] if fig.axes else None
    for ax in fig.axes:
        for t in ax.texts:
            s = t.get_text()
            if s in ann_short:
                t.set_text(ann_short[s])
            elif s.endswith(" (off scale)"):
                pass          # keep it: a printed R* outside the range must say so
            elif "control(s) off scale" in s:
                t.set_text(s.split(" (")[0] if ax is first_ax else "")
            elif s.startswith("engine-validated region"):
                # the same numbers are in the caption; in the axes they overlap
                # the bars and the right-hand y label
                t.set_text("")

    for t in list(fig.texts):
        s = t.get_text()
        if s.startswith("source:") or s.startswith("DRAFT"):
            t.set_text("")
    if getattr(fig, "_suptitle", None) is not None:
        fig._suptitle.set_text("")

    def bump(t, factor: float = 1.0) -> None:
        try:
            t.set_fontsize(t.get_fontsize() * scale * factor)
        except (AttributeError, TypeError):
            pass

    # The legend is what widens the saved canvas: one row of 4-7 entries at the
    # full scale pushed F4 to 20.5 in wide, which shrank its printed text to
    # 5.9 pt. Slightly smaller legend text keeps the main type larger.
    def bump_legend(t) -> None:
        bump(t, 0.75)

    # Five facets that repeat the same axis label collide once the text grows.
    # If every axis carries the same x label, keep the middle one and drop the
    # rest; same for y, keeping the leftmost. F5's two panels differ, so it is
    # untouched by this.
    axes = list(fig.axes)
    xl = [a.get_xlabel() for a in axes]
    if len(axes) > 1 and len(set(xl)) == 1 and xl[0]:
        keep = len(axes) // 2
        for i, a in enumerate(axes):
            if i != keep:
                a.set_xlabel("")
    yl = [a.get_ylabel() for a in axes]
    if len(axes) > 1 and len(set(yl)) == 1 and yl[0]:
        for i, a in enumerate(axes):
            if i != 0:
                a.set_ylabel("")

    # F5's six row labels each end with "(band-worst certificate)". Every bar is
    # band-worst, so the phrase is said once in the caption -- not six times.
    # NB: set_yticklabels installs a FixedFormatter, so mutating the Text objects
    # is undone at draw time; the labels must be re-set as a list.
    for ax in fig.axes:
        labs = [t.get_text() for t in ax.get_yticklabels()]
        if any("band-worst certificate" in s for s in labs):
            clean = [s.replace(" (band-worst certificate)", "")
                      .replace("(band-worst certificate)", "").strip() for s in labs]
            ax.set_yticklabels(clean)

    for ax in fig.axes:
        for t in list(ax.texts) + [ax.title, ax.xaxis.label, ax.yaxis.label]:
            bump(t)
        for t in ax.get_xticklabels() + ax.get_yticklabels():
            bump(t)
        if ax.get_legend() is not None:
            for t in ax.get_legend().get_texts():
                bump_legend(t)
            if ax.get_legend().get_title() is not None:
                bump_legend(ax.get_legend().get_title())
        for axis, kind in ((ax.xaxis, ax.get_xscale()), (ax.yaxis, ax.get_yscale())):
            if kind in ("log", "symlog"):
                axis.set_major_formatter(FuncFormatter(_plain_tick))
                if kind == "symlog":
                    # Nine decade labels ("-1000".."1000") cannot fit a 2.4 in
                    # facet at this type size: keep every second decade, and
                    # set those labels a little smaller than the rest.
                    locs = list(axis.get_ticklocs())
                    if len(locs) > 5:
                        locs = locs[::2]
                    axis.set_ticks(locs)
                    for lab in axis.get_ticklabels():
                        lab.set_fontsize(lab.get_fontsize() * 0.85)

    for leg in fig.legends:
        for t in leg.get_texts():
            if t.get_text() == "held out (T3)":
                t.set_text("held out (P2_T3)")
            bump_legend(t)
        if leg.get_title() is not None:
            bump_legend(leg.get_title())

    # F7's size key is titled "marker size = kd_organic_Cr" and then repeats
    # "kd_organic_Cr =" on every entry. The title says it once.
    for ax in fig.axes:
        leg = ax.get_legend()
        if leg is not None and leg.get_title() is not None \
                and "kd_organic_Cr" in leg.get_title().get_text():
            for t in leg.get_texts():
                s = t.get_text()
                if s.startswith("kd_organic_Cr = "):
                    t.set_text(s[len("kd_organic_Cr = "):])
                # this key was set at 0.75 of the main scale: too small to read
                t.set_fontsize(t.get_fontsize() / 0.75)
            if leg.get_title() is not None:
                leg.get_title().set_fontsize(leg.get_title().get_fontsize() / 0.75)

    # Two side-by-side panels: the left panel's value labels run into the right
    # panel's y tick labels once the type grows.
    n_ax = len(fig.axes)
    if n_ax == 2:
        fig.subplots_adjust(wspace=0.45)
    elif n_ax >= 5:
        # The last x tick of one facet overprints the first of the next
        # ("100"/"0.1" reading as "1000.1"); widen the gap.
        fig.subplots_adjust(wspace=0.30)

    # F5: the four-decimal value labels sit outside the right edge of the bars
    # and reach into the neighbouring panel. Put them inside, right-aligned.
    for ax in fig.axes:
        for t in ax.texts:
            if re.fullmatch(r"\d\.\d{4}", t.get_text()):
                t.set_ha("right")
                if hasattr(t, "xyann"):
                    t.xyann = (-6, 0)

    # F5: the two panel titles were 11 pt and 9 pt; one size for both.
    titles = [ax.title for ax in fig.axes if ax.get_title()]
    if len(titles) > 1:
        big = max(t.get_fontsize() for t in titles)
        for t in titles:
            t.set_fontsize(big)

    # F5: eight 45-degree tier labels at 0.8 em spacing -- give them room.
    if any(ax.get_xticklabels() and ax.get_xticklabels()[0].get_rotation() for ax in fig.axes):
        fig.subplots_adjust(bottom=0.30)
        # The 45-degree labels leave no room for both an axis title and a
        # legend. The caption already explains the bar and the tick, so the
        # legend goes.
        for ax in fig.axes:
            leg = ax.get_legend()
            if leg is not None:
                leg.remove()

    # F7: "120 runs, 2 sub-floor" in every facet repeats the constant; only the
    # count varies.
    for ax in fig.axes:
        for t in ax.texts:
            m = re.fullmatch(r"(\d+) runs, (\d+) sub-floor", t.get_text())
            if m:
                t.set_text("%s below floor" % m.group(2))
