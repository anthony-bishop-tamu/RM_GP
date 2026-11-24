"""
Smooth response-surface (Gaussian Process) analysis for Normalized Sum.

Independent variables:
    Surfactant pH, 10MAG Concentration (mM), W0, Hexanol Concentration (mM)
Response variable:
    Normalized Sum

WHY THIS APPROACH
-------------------
The grid-neighbor method (Part E below) only ever compares a
condition to the handful of *other tested conditions* that happen to sit
next to it in the (very sparse, ragged) experimental design. A condition
with few or no real neighbors can't be evaluated at all, and "local maximum"
status can hinge on beating just 1-2 rivals.

A Gaussian Process (GP) regression instead fits ONE smooth 4-D function to
all the conditions at once. Nearby points inform each other's predictions
even if they were never tested at exactly the same levels, the fit comes
with a principled uncertainty estimate everywhere, and "local maxima" are
found by optimizing the smooth surface itself rather than by comparing
discrete neighbors. It also directly answers the "my regression doesn't
work well" complaint: linear/quadratic regression and the GP are compared
head-to-head below using the same leave-one-out cross-validation, in the
original response units.

WHAT THIS SCRIPT DOES
------------------------
PART A -- fit and describe the surface
  1. Loads the data. By default, exact-duplicate conditions (true
     replicate measurements) are kept as separate training points rather
     than averaged -- see load_and_prepare()'s docstring for why; in
     short, the GP's own noise term is the right tool for replicate
     scatter, and averaging first would hide it from that mechanism and
     can blend together conditions that genuinely differ (e.g. one
     replicate showing protein unfolding and one not).
  2. Standardizes the 4 independent variables and fits a GP with an
     anisotropic (ARD) Matern(nu=2.5) kernel, HETEROSCEDASTIC noise, so
     each axis gets its own learned length scale (shorter = that variable
     matters more) and each training point gets its own noise level
     instead of one number pooled across the whole dataset -- see the
     comment above fit_noise_gp() for exactly how that's estimated and
     why it's deliberately conservative given how few true replicates
     exist. Falls back to plain homoscedastic noise automatically if
     there's no replicate evidence to localize at all.
     If the input has a "Date Collected" column with 2+ sessions, the GP
     is fit together with a per-session offset (one session reading
     systematically higher/lower than another), estimated jointly with the
     surface -- see fit_session_offset_gp(). Everything downstream is then
     on the first session's scale; as-measured values are always kept and
     shown alongside.                        -> gp_session_offsets.csv
  3. Cross-validates the GP (exact analytic leave-one-out formula -- no
     repeated refitting needed) and compares its predictive R^2/RMSE
     against plain linear regression, a full quadratic (2nd-order
     response-surface) regression, AND the plain homoscedastic version of
     itself, all under the same LOO scheme -- so the heteroscedastic
     change's actual effect is visible, not just assumed.
  4. Finds local maxima of the FITTED SURFACE via multi-start bounded
     optimization across all 4 variables at once, clusters duplicate
     optima, and reports each with its predicted value, two separate
     uncertainties (sd_true_value = uncertainty about the true value, for
     comparing conditions; sd_new_measurement = expected spread of one new
     measurement there -- see the SurfaceModel comment), prob_best (the
     chance it is the highest of the maxima listed), whether it sits on
     the edge of the tested range, and the closest actual tested
     condition.                             -> gp_surface_maxima.csv

Every static figure (.png) is also saved as an .svg copy with the same name
(text stays editable in Illustrator / Inkscape; the color surfaces are
embedded images at the same resolution as the .png).

PART B -- visualize the surface
  Faceted the way response-surface-methodology (RSM) plots normally are --
  pH x Hexanol contours (the two variables both this analysis and the
  user's own regression flagged as most influential), paneled across the
  3x3 grid of 10MAG x W0 combinations that were actually tested:
      - gp_surface_static.png        predicted MEAN surface (matplotlib)
      - gp_surface_static_std.png    uncertainty about the true surface
                                     (sd_true_value)
      - gp_surface_interactive.html  hover-explorable version of the mean
        surface. Zero external dependencies (no CDN; a few lines of inline
        JavaScript for instant tooltips) -- panels are pre-rendered PNGs
        with an HTML/CSS marker overlay, so it renders offline in any
        browser. Replicates of one condition share a single split marker
        (one slice per replicate, colored by its own value), and hovering
        lists every replicate with its date and Exp No.

PART B2 -- robustness to held-out data
  How much would the model change if you'd collected a slightly different
  (smaller) dataset? Repeatedly holds out a random ~15% of the data,
  refits a fresh GP on the rest, and records both the predicted surface
  and the found optimum for each refit. The spread across refits -- not
  the GP's own stated uncertainty -- is the direct answer.
      - gp_robustness_refit_variability.png  (same 0-1 scale as
        gp_surface_static_std.png, directly comparable)
      - gp_robustness_summary.csv  (each refit's optimum + length scales)

PART C -- per-panel local maxima
  The 4-D search in Part A can miss a real secondary peak inside a single
  panel (it only reports where a global multi-start search converged). This
  instead finds every local maximum of each panel's OWN 2-D surface
  directly (skimage.feature.peak_local_max), numbered by rank within panel,
  with both uncertainties and the chance each is the best peak within its
  panel and among all panels' peaks.
      - panel_local_maxima.png / .csv

PART D -- follow-up screening regions
  "Good to test next" isn't the same question as "predicted to be good" --
  a condition the model is already confident about doesn't teach you much,
  even if it's promising. This uses the standard Bayesian-optimization
  acquisition score

      acquisition(x) = predicted_mean(x) + kappa * sd_true_value(x)

  (kappa=1.5 by default) to reward both a high predicted value
  (exploitation) and high uncertainty (exploration) -- i.e. it combines
  the mean and std surfaces from Part B into one recommendation. Regions
  in the global top 10% of acquisition score are outlined with a dashed
  boundary and lightly shaded in each panel.
      - followup_screening_regions.png / .csv

PART E -- grid-neighbor local maxima (model-free companion analysis)
  Compares each RAW tested condition only to its immediate neighbors in
  the ordinal 4-D grid (no GP involved) -- the original, simpler method
  this script grew out of. Kept alongside the GP analysis for comparison.
  Uses the values exactly as measured (no session offsets), by design.
      - grid_maxima_results.csv, grid_maxima_static.png

PART F -- interactive 3-D surface plot (same GP as everywhere else)
  One rotatable panel per 10MAG x W0 combination (9 panels), with pH and
  Hexanol as the two spatial axes and Normalized Sum as literal height --
  a true response surface, not a flat heatmap or a point cloud. It is the
  exact same GP mean surface as gp_surface_static.png (Part B), rendered
  as height instead of color, with the local maxima reused directly from
  panel_local_maxima.csv (Part C) rather than recomputed -- one surface,
  one set of peaks, no risk of the two disagreeing. Because it is a fitted
  model rather than an exact interpolation, real measurements can visibly
  sit off the surface, which is informative. Plotly.js is supplied by the
  Python plotly package and included in the generated HTML so it works
  offline without a CDN or separate asset file.
  Replicates of one condition are drawn
  in orange and joined by a vertical line showing their spread.
      - grid_maxima_interactive.html

FIGURE WINDOW
-------------
Every pH x Hexanol figure uses the same fixed window, pH 7.0-8.0 x Hexanol
0-200 mM (PLOT_LIMITS), whatever range a particular dataset covers, so
figures from different datasets line up. Parts of the window a dataset did
not test are hatched (or faded, in 3-D) because the surface there is model
extrapolation; peaks and follow-up regions are only searched where data
exist.

INPUT
-----
Required columns: Sample, Normalized Sum, Surfactant pH,
10MAG Concentration (mM), W0, Hexanol Concentration (mM).
Optional: "Date Collected" (enables per-session offsets and shows dates on
hover), "Exp No." (shown on hover) and "[ecDHFR]" (protein concentration,
e.g. "100 uM"; shown on hover -- only rows at FIT_PROTEIN_UM are fitted, and
rows at any other concentration are drawn on the figures with concentric
rings; see PROTEIN_COL). Alternative header spellings such as
"[10MAG] (mM)" / "[Hexanol] (mM)" are accepted (see COLUMN_ALIASES), and
unnamed note columns are ignored, so an annotated copy of the data sheet can
be used directly.

Run:
    gp-surface-analysis path/to/data.xlsx
or:
    python -m gp_surface_analysis path/to/data.xlsx
(with no path, it uses the only .xlsx file in the current directory.)
"""

import os
import io
import json
import base64
import re
from itertools import product

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.legend_handler import HandlerTuple
from matplotlib.transforms import offset_copy
import matplotlib.ticker as ticker
from plotly.offline import get_plotlyjs
from scipy.optimize import minimize
from scipy.linalg import cho_solve
from scipy.special import digamma, polygamma
from skimage.feature import peak_local_max

from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import Matern, WhiteKernel, ConstantKernel as C
from sklearn.preprocessing import StandardScaler, PolynomialFeatures
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import LeaveOneOut, cross_val_predict
from sklearn.pipeline import make_pipeline

# --------------------------------------------------------------------------
# Configuration
# --------------------------------------------------------------------------
IV_COLS = [
    "Surfactant pH",
    "10MAG Concentration (mM)",
    "W0",
    "Hexanol Concentration (mM)",
]
RESPONSE_COL = "Normalized Sum"
SAMPLE_COL = "Sample"
PH, MAG, W0, HEX = IV_COLS  # short aliases used by the plotting code

# Optional input columns. Neither is required; each one, if present,
# switches on extra behavior:
#   DATE_COL -- which collection session each sample came from. If there
#               are 2+ sessions, the GP is fit with an explicit per-session
#               offset (see fit_session_offset_gp) and hover labels show
#               the date.
#   EXP_COL  -- the experiment/dataset number, shown in hover labels so
#               each point can be traced back to its raw spectrum.
DATE_COL = "Date Collected"
EXP_COL = "Exp No."

# Optional protein-concentration column. Values can be numbers (read as uM)
# or text such as "100 uM", "100 µM" or "0.1 mM". When present:
#   * hover text in both interactive pages says "[ecDHFR] = 100 µM";
#   * the GP is fit ONLY on rows at FIT_PROTEIN_UM (the concentration the
#     condition screen was run at). The model has no protein-concentration
#     input, so mixing concentrations would treat a concentration effect as
#     replicate noise. Rows at any other concentration are still drawn on
#     every pH x Hexanol figure (and listed in hover text as "shown for
#     comparison, not used in the GP fit"), but never enter the fit, the
#     maxima, or Part E. Set FIT_PROTEIN_UM = None to fit every row anyway.
#     Rows with a blank concentration are treated as FIT_PROTEIN_UM;
#   * markers show the concentration with concentric rings: the lowest
#     concentration in the file is a plain dot, the next a dot inside one
#     ring ("circle within circle"), the next a dot inside two rings (three
#     circles), and so on (up to 3 rings). E.g. 100 / 167 / 250 uM.
PROTEIN_COL = "[ecDHFR] (uM)"
PROTEIN_NAME = "ecDHFR"
FIT_PROTEIN_UM = 100.0

# 10MAG and W0 values that get their own row/column of panels: a value needs
# at least this fraction of the fitted rows (and at least 3 rows). Rows at any
# other value -- e.g. a follow-up sample at 63.3 mM 10MAG -- are drawn in the
# panel of the nearest level, exactly as the surface maxima (stars) already
# are; their hover text gives the exact condition.
PANEL_LEVEL_MIN_FRACTION = 0.05

# Normalized Sum color scale on every figure (and the height axis of the 3-D
# page): fixed, so every run and dataset is drawn on the same 0-1 scale and
# figures can be compared side by side. A value outside it is drawn in the end
# color (and the 3-D height axis widens just enough that no point is cut off).
# None = use each dataset's own data range instead.
RESPONSE_LIMITS = (0.0, 1.0)

# Fit a separate offset for each collection session (see
# fit_session_offset_gp). False = treat every session's values as directly
# comparable: one surface through all values exactly as measured.
SESSION_OFFSETS = False

# An offset is fitted only for a session that shares at least one exact
# condition with another session (a "bridge"). Without a bridge, the offset
# can't be told apart from a real difference in signal at the conditions that
# session measured: it would simply absorb it (e.g. a follow-up session that
# only measured the predicted best conditions, and found them better than
# predicted). Such a session's values are used as measured instead -- assumed
# to be on the same scale as the others -- with a note in the run log.
# False = fit an offset for every session regardless.
OFFSET_REQUIRES_BRIDGE = True

# Ring geometry for the static figures: diameter of each ring relative to the
# plain dot (index = number of rings).
_RING_SCALE = (1.0, 1.6, 2.2, 2.8)

# Internal columns added by load_and_prepare (never read from the file):
#   MEASURED_COL -- the value exactly as measured, always kept untouched.
#                   RESPONSE_COL may later be replaced by a session-adjusted
#                   copy; MEASURED_COL never is.
#   SESSION_COL  -- a clean string session label derived from DATE_COL.
MEASURED_COL = "Measured " + RESPONSE_COL
SESSION_COL = "_session"

# Alternative spellings of the column headers that are accepted and renamed
# to the canonical names above (matching ignores case and surrounding
# spaces), so an annotated copy of the data -- e.g. one using "[10MAG] (mM)"
# -- can be fed in directly without editing its headers first.
COLUMN_ALIASES = {
    "[10mag] (mm)": MAG, "10mag (mm)": MAG, "[10mag]": MAG,
    "[hexanol] (mm)": HEX, "hexanol (mm)": HEX, "[hexanol]": HEX,
    "ph": PH, "surfactant ph": PH,
    "w0": W0, "w_0": W0,
    "normalized sum": RESPONSE_COL,
    "sample": SAMPLE_COL,
    "date collected": DATE_COL, "date": DATE_COL, "collection date": DATE_COL,
    "session": DATE_COL,
    "exp no.": EXP_COL, "exp no": EXP_COL, "exp": EXP_COL, "expno": EXP_COL,
    "[ecdhfr]": PROTEIN_COL, "[ecdhfr] (um)": PROTEIN_COL, "[ecdhfr] (µm)": PROTEIN_COL,
    "[ecdhfr] (μm)": PROTEIN_COL, "ecdhfr": PROTEIN_COL, "ecdhfr (um)": PROTEIN_COL,
    "ecdhfr (µm)": PROTEIN_COL, "[protein]": PROTEIN_COL, "[protein] (um)": PROTEIN_COL,
}

# Fixed axis window for every pH x Hexanol figure (the static PNGs and both
# interactive pages), so figures from different datasets -- e.g. one session
# vs. both, or a subset with no 0 mM Hexanol samples -- always share the same
# axes and can be compared side by side. If the data ever extend beyond these
# limits, the window widens to include them (with a printed note), so no
# measurement is ever cut off. Any part of the window outside the range
# actually tested in the current dataset is hatched (static figures) or faded
# (3-D page): the surface shown there is model extrapolation, not data.
# Peak-finding (Part C) and follow-up regions (Part D) only ever search the
# tested range.
PLOT_LIMITS = {PH: (7.0, 8.0), HEX: (0.0, 200.0)}

# Blank margin added around the surface on every 2-D pH x Hexanol panel
# (static figures and the 2-D interactive page), so markers sitting on the
# window's edges -- pH 7.0 / 8.0, Hexanol 0 / 200 mM -- are drawn in full
# instead of being cut in half by the axes. With the defaults the axes run
# pH 6.95-8.05 x Hexanol -5 to 205 mM; the surface itself still covers only
# PLOT_LIMITS (nothing is predicted at negative Hexanol), and the margin is
# left white.
PLOT_PAD = {PH: 0.05, HEX: 5.0}

# Set by main() once the session model has (or hasn't) been fit, and read by
# the plotting functions so every figure can say which scale it's on. None
# means values are plotted exactly as measured.
_SESSION_STATE = {"reference": None}

# Set by load_and_prepare: rows held out of the fit because of their
# [ecDHFR] ("overlay", drawn on the figures only), the fitted concentration,
# and every concentration present (sorted; sets the ring count).
_PROTEIN_STATE = {"overlay": None, "fit_um": None, "levels": []}


def _scale_note():
    """One line for figure titles/notes stating whether plotted values are
    session-adjusted. Empty string when no session model is in use."""
    ref = _SESSION_STATE["reference"]
    if ref is None:
        return ""
    return (f"Values are session-adjusted to the {ref} scale "
            f"(see gp_session_offsets.csv)")


def tested_window(grid):
    """((pH min, pH max), (Hexanol min, Hexanol max)) actually measured in
    this dataset."""
    return ((float(grid[PH].min()), float(grid[PH].max())),
            (float(grid[HEX].min()), float(grid[HEX].max())))


def plot_window(grid):
    """((pH lo, pH hi), (Hexanol lo, Hexanol hi)) for every pH x Hexanol
    figure: PLOT_LIMITS, widened only if the data extend beyond them."""
    (tp0, tp1), (th0, th1) = tested_window(grid)
    ph = (min(PLOT_LIMITS[PH][0], tp0), max(PLOT_LIMITS[PH][1], tp1))
    hx = (min(PLOT_LIMITS[HEX][0], th0), max(PLOT_LIMITS[HEX][1], th1))
    return (float(ph[0]), float(ph[1])), (float(hx[0]), float(hx[1]))


def axes_window(grid):
    """plot_window(grid) widened by PLOT_PAD on every side: the axes limits
    of every 2-D pH x Hexanol panel."""
    (p0, p1), (h0, h1) = plot_window(grid)
    return ((p0 - PLOT_PAD[PH], p1 + PLOT_PAD[PH]),
            (h0 - PLOT_PAD[HEX], h1 + PLOT_PAD[HEX]))


def _pad_axes(ax, grid):
    """Set a pH x Hexanol panel's axes to axes_window (call after imshow,
    which would otherwise clamp the axes to the surface's own extent)."""
    (x0, x1), (y0, y1) = axes_window(grid)
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)


def _save_figure(fig, out_path, dpi=150):
    """Save a static figure as out_path (.png) plus an .svg copy beside it."""
    fig.savefig(out_path, dpi=dpi)
    svg_path = os.path.splitext(out_path)[0] + ".svg"
    with plt.rc_context({"svg.fonttype": "none"}):  # keep text editable
        fig.savefig(svg_path, dpi=dpi)
    print(f"  (also saved as {svg_path})")


def _is_partly_untested(grid):
    """True if the figure window extends beyond the range tested here."""
    (tp, th), (pp, hp) = tested_window(grid), plot_window(grid)
    return (tp[0] > pp[0] + 1e-9 or tp[1] < pp[1] - 1e-9 or
            th[0] > hp[0] + 1e-9 or th[1] < hp[1] - 1e-9)


def report_plot_window(grid):
    (pp, hp), (pt, ht) = plot_window(grid), tested_window(grid)
    print(f"Figure window (fixed, see PLOT_LIMITS): pH {pp[0]:g}-{pp[1]:g} x "
          f"Hexanol {hp[0]:g}-{hp[1]:g} mM. Tested in this dataset: pH "
          f"{pt[0]:g}-{pt[1]:g} x Hexanol {ht[0]:g}-{ht[1]:g} mM.")
    if (pp[0] < PLOT_LIMITS[PH][0] or pp[1] > PLOT_LIMITS[PH][1] or
            hp[0] < PLOT_LIMITS[HEX][0] or hp[1] > PLOT_LIMITS[HEX][1]):
        print("  NOTE: the data extend beyond PLOT_LIMITS, so the window was "
              "widened to include every measurement.")
    if _is_partly_untested(grid):
        print("  The part of the window outside the tested range is hatched (static "
              "figures) or faded (3-D page): model extrapolation, not data. Peaks "
              "and follow-up regions are only searched within the tested range.")
    print()


def _untested_note(grid):
    """Line for figure titles; empty when the whole window was tested."""
    if not _is_partly_untested(grid):
        return ""
    return ("Hatched = outside the pH/Hexanol range tested in this dataset "
            "(model extrapolation, no data)")


def _hatch_untested(ax, grid):
    """Cover the parts of a pH x Hexanol panel outside the tested range with
    a light hatch, so extrapolation is never mistaken for a data-backed
    prediction."""
    from matplotlib.patches import Rectangle
    (p0, p1), (h0, h1) = plot_window(grid)
    (tp0, tp1), (th0, th1) = tested_window(grid)
    boxes = []
    if th0 > h0 + 1e-9:
        boxes.append((p0, h0, p1 - p0, th0 - h0))        # below the tested Hexanol range
    if th1 < h1 - 1e-9:
        boxes.append((p0, th1, p1 - p0, h1 - th1))       # above it
    if tp0 > p0 + 1e-9:
        boxes.append((p0, th0, tp0 - p0, th1 - th0))     # left of the tested pH range
    if tp1 < p1 - 1e-9:
        boxes.append((tp1, th0, p1 - tp1, th1 - th0))    # right of it
    for x, y, w, h in boxes:
        ax.add_patch(Rectangle((x, y), w, h, facecolor=(1, 1, 1, 0.55),
                               edgecolor=(0.3, 0.3, 0.3, 0.85), hatch="///",
                               linewidth=0, zorder=2))


def _title_extra(grid):
    """Optional extra title lines: session-scale note and untested-area note."""
    lines = [t for t in (_scale_note(), _untested_note(grid), _ring_title_note(grid)) if t]
    return ("\n" + "\n".join(lines)) if lines else ""


def _ring_title_note(grid):
    """Title line for static figures when ringed markers are drawn."""
    if not _ring_legend_entries(grid):
        return ""
    return (f"Ringed markers = other [{PROTEIN_NAME}] concentrations (key at the bottom); "
            f"markers sharing one condition are drawn side by side, centred on it")


# --------------------------------------------------------------------------
# [ecDHFR] overlay points, ring markers, and panel membership
# --------------------------------------------------------------------------
def _parse_conc_um(v):
    """Protein concentration -> micromolar float. Numbers are read as uM;
    text such as "100 uM", "100 \u00b5M", "0.1 mM" or "250" is understood.
    Blank or unreadable -> NaN."""
    if v is None:
        return np.nan
    if isinstance(v, (int, float, np.integer, np.floating)):
        return float(v)
    t = (str(v).strip().lower().replace("\u00b5", "u").replace("\u03bc", "u")
         .replace(" ", ""))
    m = re.fullmatch(r"([0-9]*\.?[0-9]+(?:e[-+]?[0-9]+)?)(nm|um|mm|m)?", t)
    if m is None:
        return np.nan
    return float(m.group(1)) * {"nm": 1e-3, "um": 1.0, "mm": 1e3, "m": 1e6,
                                None: 1.0}[m.group(2)]


def _split_by_protein(df):
    """Keep the rows at FIT_PROTEIN_UM for the fit; park the rest in
    _PROTEIN_STATE["overlay"] (drawn on the figures, never fitted)."""
    _PROTEIN_STATE.update(overlay=None, fit_um=None, levels=[])
    if PROTEIN_COL not in df.columns or df[PROTEIN_COL].isna().all():
        return df
    conc = df[PROTEIN_COL]
    levels = sorted(float(v) for v in conc.dropna().unique())
    _PROTEIN_STATE["levels"] = levels
    counts = ", ".join(f"{v:g} \u00b5M (n={int(np.isclose(conc, v).sum())})" for v in levels)
    n_blank = int(conc.isna().sum())
    print(f"[{PROTEIN_NAME}] in this file: {counts}"
          + (f"; {n_blank} row(s) blank" if n_blank else ""))
    if FIT_PROTEIN_UM is None:
        print(f"  FIT_PROTEIN_UM = None: every row is fitted, whatever its "
              f"[{PROTEIN_NAME}].\n")
        return df
    fit_um = float(FIT_PROTEIN_UM)
    if not np.isclose(conc.dropna(), fit_um).any():
        print(f"  NOTE: no row is at FIT_PROTEIN_UM = {fit_um:g} \u00b5M, so every "
              f"row is fitted.\n")
        return df
    _PROTEIN_STATE["fit_um"] = fit_um
    is_fit = conc.isna() | np.isclose(conc.fillna(fit_um), fit_um)
    overlay = df[~is_fit].reset_index(drop=True)
    if len(overlay):
        _PROTEIN_STATE["overlay"] = overlay
        print(f"  The GP is fit only on the {int(is_fit.sum())} rows at {fit_um:g} \u00b5M"
              + (" (blank counted as this)" if n_blank else "")
              + f". The {len(overlay)} row(s) at other concentrations are drawn on "
              f"the figures (ringed markers) and listed in hover text, but are not "
              f"used in the fit, the maxima, or Part E (FIT_PROTEIN_UM = None fits "
              f"every row).\n")
    return df[is_fit].reset_index(drop=True)


def _fit_rows_only(df):
    """Same [ecDHFR] filter as the GP fit, for Part E's separate data load."""
    fit_um = _PROTEIN_STATE.get("fit_um")
    if fit_um is None or PROTEIN_COL not in df.columns:
        return df
    keep = df[PROTEIN_COL].isna() | np.isclose(df[PROTEIN_COL].fillna(fit_um), fit_um)
    if (~keep).any():
        print(f"\n[Part E] using only the {int(keep.sum())} rows at "
              f"[{PROTEIN_NAME}] = {fit_um:g} \u00b5M (the same rows as the GP fit).")
    return df[keep].reset_index(drop=True)


def _adjust_overlay_for_sessions(info):
    """Put overlay rows on the reference-session scale with their session's
    fitted offset, exactly like the fitted rows."""
    ov = _PROTEIN_STATE.get("overlay")
    if ov is None or not len(ov) or SESSION_COL not in ov.columns:
        return
    offsets = {info["reference"]: 0.0}
    offsets.update({s: float(b) for s, b in zip(info["others"], info["beta"])})
    offsets.update({s: 0.0 for s in info.get("unbridged", [])})
    off = ov[SESSION_COL].map(offsets)
    missing = sorted(ov.loc[off.isna(), SESSION_COL].dropna().unique())
    ov[RESPONSE_COL] = ov[MEASURED_COL] - off.fillna(0.0)
    if missing:
        print(f"NOTE: session(s) {', '.join(missing)} have no fitted rows, so their "
              f"other-[{PROTEIN_NAME}] rows can't be put on the {info['reference']} "
              f"scale; they are drawn as measured.\n")


def _ring_count(df):
    """0 for the lowest [ecDHFR] in the file, 1 for the next, ... (max 3)."""
    levels = _PROTEIN_STATE["levels"]
    if PROTEIN_COL not in df.columns or len(levels) < 2:
        return np.zeros(len(df), dtype=int)
    rank = {v: min(i, 3) for i, v in enumerate(levels)}
    return np.array([rank.get(float(v), 0) if pd.notna(v) else 0
                     for v in df[PROTEIN_COL]], dtype=int)


def _display_points(grid):
    """Every measurement drawn on the pH x Hexanol figures: the fitted rows
    plus any rows held out for their [ecDHFR]. Adds "_fitted" and "_rings"."""
    pts = grid.copy()
    pts["_fitted"] = True
    ov = _PROTEIN_STATE.get("overlay")
    if ov is not None and len(ov):
        o = ov.copy()
        o["_fitted"] = False
        pts = pd.concat([pts, o], ignore_index=True, sort=False)
        pts["_fitted"] = pts["_fitted"].astype(bool)
    pts["_rings"] = _ring_count(pts)
    return pts


def response_limits(grid):
    """(vmin, vmax) of every Normalized Sum color scale: RESPONSE_LIMITS, or
    the range of every plotted point when RESPONSE_LIMITS is None."""
    if RESPONSE_LIMITS is not None:
        return float(RESPONSE_LIMITS[0]), float(RESPONSE_LIMITS[1])
    y = _display_points(grid)[RESPONSE_COL].values
    return float(y.min()), float(y.max())


def _limits_note():
    return ("fixed by RESPONSE_LIMITS" if RESPONSE_LIMITS is not None
            else "the data range")


def panel_levels(grid):
    """(10MAG levels, W0 levels) that get their own panels -- see
    PANEL_LEVEL_MIN_FRACTION."""
    need = max(3, PANEL_LEVEL_MIN_FRACTION * len(grid))
    out = []
    for col in (MAG, W0):
        vals = np.sort(grid[col].unique())
        counts = grid[col].value_counts()
        keep = [v for v in vals if counts[v] >= need]
        out.append(keep if keep else list(vals))
    return out[0], out[1]


def _nearest_level(values, levels):
    lv = np.asarray(levels, dtype=float)
    v = np.asarray(values, dtype=float).reshape(-1)
    return lv[np.abs(v[:, None] - lv[None, :]).argmin(axis=1)]


def _panel_rows(df, mag, w0, mag_levels, w0_levels):
    """Rows drawn in the (mag, w0) panel: those whose 10MAG and W0 are nearest
    to it (identical to an exact match whenever every value is a panel level)."""
    if not len(df):
        return df
    in_mag = _nearest_level(df[MAG].values, mag_levels) == mag
    in_w0 = _nearest_level(df[W0].values, w0_levels) == w0
    return df[in_mag & in_w0]


def report_panel_levels(grid):
    mag_levels, w0_levels = panel_levels(grid)
    pts = _display_points(grid)
    for col, levels in ((MAG, mag_levels), (W0, w0_levels)):
        for v in sorted(set(pts[col].unique()) - set(levels)):
            near = _nearest_level([v], levels)[0]
            n = int((pts[col] == v).sum())
            print(f"NOTE: {col} = {v:g} ({n} row(s)) is not a panel level "
                  f"({', '.join(f'{L:g}' for L in levels)}); those rows are drawn in "
                  f"the {near:g} panels, and their hover text gives the exact condition.")


def _n_label(sub):
    """Panel-title sample count: "n=21", or "n=19 + 6 other [ecDHFR]"."""
    if "_fitted" in sub.columns and (~sub["_fitted"]).any():
        return (f"n={int(sub['_fitted'].sum())} + {int((~sub['_fitted']).sum())} "
                f"other [{PROTEIN_NAME}]")
    return f"n={len(sub)}"


def _marker_groups(sub):
    """[((pH, Hexanol), [(rows, n_rings), ...]), ...]: one entry per spot in a
    pH x Hexanol panel (in order of first appearance) and, within a spot, one
    marker per exact condition and [ecDHFR] (lowest [ecDHFR] first)."""
    keys = [c for c in (MAG, W0, PROTEIN_COL) if c in sub.columns]
    out = []
    for (ph, hx), g_pos in sub.groupby([PH, HEX], sort=False):
        markers = []
        for _, g in g_pos.groupby(keys, sort=True, dropna=False):
            rings = int(g["_rings"].iloc[0]) if "_rings" in g.columns else 0
            markers.append((g, rings))
        out.append(((ph, hx), markers))
    return out


def _panel_star_xy(optima, mag, w0, mag_levels, w0_levels):
    """(pH, Hexanol) of the surface maxima drawn in the (mag, w0) panel."""
    return [(o[PH], o[HEX]) for o in optima
            if min(mag_levels, key=lambda v: abs(v - o[MAG])) == mag
            and min(w0_levels, key=lambda v: abs(v - o[W0])) == w0]


def _peak_xy(maxima_df, mag, w0):
    if maxima_df is None or not len(maxima_df):
        return []
    p = maxima_df[(maxima_df[MAG] == mag) & (maxima_df[W0] == w0)]
    return list(zip(p[PH], p[HEX]))


def _scatter_data(ax, sub, norm, cmap, s=55, linewidth=1.2, zorder=3,
                  stars=(), star_s=380, star_color="purple"):
    """Measured points on one static pH x Hexanol panel. Exactly the plain
    dots used before whenever the panel has no ringed ([ecDHFR]) markers.
    Otherwise each [ecDHFR] gets its concentric rings (see PROTEIN_COL), and
    markers that would land on the same spot are spread side by side,
    centred on the true position. Those markers are drawn above the stars,
    so the stars (stars = their (pH, Hexanol) positions) are re-drawn on top
    as outlines and stay visible."""
    if "_rings" not in sub.columns or not (sub["_rings"] > 0).any():
        ax.scatter(sub[PH], sub[HEX], c=sub[RESPONSE_COL], cmap=cmap, norm=norm,
                   edgecolor="k", linewidth=linewidth, s=s, zorder=zorder)
        return
    d = np.sqrt(s)  # dot diameter in points
    for (ph, hx), markers in _marker_groups(sub):
        spacing = max(d * _RING_SCALE[min(r, 3)] + 2 * linewidth for _, r in markers) + 2.0
        grouped = len(markers) > 1 or any(r > 0 for _, r in markers)
        z = zorder + 2 if grouped else zorder  # above the purple/gold stars
        for k, (g, rings) in enumerate(markers):
            dx = (k - (len(markers) - 1) / 2) * spacing
            tr = (offset_copy(ax.transData, fig=ax.figure, x=dx, y=0, units="points")
                  if dx else ax.transData)
            for r in range(min(rings, 3), 0, -1):
                size = (d * _RING_SCALE[r]) ** 2
                ax.scatter([ph], [hx], s=size, facecolors="none", edgecolors="white",
                           linewidths=linewidth * 2.4, zorder=z, transform=tr)
                ax.scatter([ph], [hx], s=size, facecolors="none", edgecolors="black",
                           linewidths=linewidth, zorder=z, transform=tr)
            ax.scatter(g[PH], g[HEX], c=g[RESPONSE_COL], cmap=cmap, norm=norm,
                       edgecolor="k", linewidth=linewidth, s=s, zorder=z,
                       transform=tr)
    for sx, sy in stars:
        ax.scatter([sx], [sy], marker="*", s=star_s, facecolors="none",
                   edgecolors="black", linewidths=2.6, zorder=zorder + 3)
        ax.scatter([sx], [sy], marker="*", s=star_s, facecolors="none",
                   edgecolors=star_color, linewidths=1.3, zorder=zorder + 3)


def _ring_legend_entries(grid):
    """[(concentration, n_rings, fitted), ...] when any ringed marker is drawn,
    else []."""
    pts = _display_points(grid)
    if not (pts["_rings"] > 0).any():
        return []
    fit_um = _PROTEIN_STATE.get("fit_um")
    return [(c, int(_ring_count(pd.DataFrame({PROTEIN_COL: [c]}))[0]),
             fit_um is None or bool(np.isclose(c, fit_um)))
            for c in _PROTEIN_STATE["levels"]]


def _ring_label(conc, fitted):
    return (f"[{PROTEIN_NAME}] {conc:g} \u00b5M"
            + ("" if _PROTEIN_STATE.get("fit_um") is None
               else (" (fitted)" if fitted else " (shown, not fitted)")))


def _add_ring_legend(fig, grid):
    """Marker key along the bottom of a static figure (only when rings are drawn)."""
    entries = _ring_legend_entries(grid)
    if not entries:
        return
    d = np.sqrt(55)
    handles, labels = [], []
    for conc, rings, fitted in entries:
        parts = [Line2D([], [], ls="", marker="o", markersize=d * _RING_SCALE[min(r, 3)],
                        markerfacecolor="none", markeredgecolor="black",
                        markeredgewidth=1.2) for r in range(min(rings, 3), 0, -1)]
        parts.append(Line2D([], [], ls="", marker="o", markersize=d,
                            markerfacecolor="#c8c8c8", markeredgecolor="black",
                            markeredgewidth=1.2))
        handles.append(tuple(parts))
        labels.append(_ring_label(conc, fitted))
    kw = dict(handler_map={tuple: HandlerTuple(ndivide=1, pad=0)}, ncol=len(handles),
              frameon=False, fontsize=11, handlelength=2.6, handletextpad=0.8,
              columnspacing=2.5, borderaxespad=0.3)
    try:
        fig.legend(handles, labels, loc="outside lower center", **kw)
    except (ValueError, TypeError):  # matplotlib < 3.7 has no "outside" locations
        fig.legend(handles, labels, loc="lower center", **kw)


def _ring_box_shadow(rings):
    """CSS for the 2-D interactive page: concentric rings drawn as stacked
    box-shadows (white gap, then a black ring), outside the marker's border."""
    if rings <= 0:
        return ""
    parts = []
    for k in range(min(rings, 3)):
        w = 2.5 + 4 * k
        parts += [f"0 0 0 {w:g}px #fff", f"0 0 0 {w + 1.5:g}px #000"]
    return f" box-shadow:{', '.join(parts)};"


def _ring_note(grid, sep="; "):
    """Plain-language key for the rings, or "" when none are drawn."""
    entries = _ring_legend_entries(grid)
    if not entries:
        return ""
    names = {0: "plain dot", 1: "dot inside 1 ring", 2: "dot inside 2 rings",
             3: "dot inside 3 rings"}
    return sep.join(f"{_ring_label(c, f)} = {names[r]}" for c, r, f in entries)


# --------------------------------------------------------------------------
# 1. Load + dedupe
# --------------------------------------------------------------------------
def _session_label(v):
    """Turn one DATE_COL cell into a clean text label. Real Excel dates are
    written as MM.DD.YY (matching how dates are written in the lab notes,
    e.g. 08.18.26); text is kept as typed."""
    if pd.isna(v):
        return None
    if isinstance(v, (pd.Timestamp, np.datetime64)) or hasattr(v, "strftime"):
        return pd.Timestamp(v).strftime("%m.%d.%y")
    s = str(v).strip()
    return s or None


def _session_sort_key(label):
    """Chronological order when the label parses as a date, else text order
    (dated sessions sort before undated ones)."""
    for fmt in ("%m.%d.%y", "%m.%d.%Y", "%m/%d/%y", "%m/%d/%Y", "%Y-%m-%d"):
        try:
            return (0, pd.to_datetime(label, format=fmt), label)
        except (ValueError, TypeError):
            continue
    return (1, pd.Timestamp.min, label)


def ordered_sessions(grid):
    """Session labels in chronological order; the first is the reference."""
    if SESSION_COL not in grid.columns:
        return []
    return sorted(grid[SESSION_COL].dropna().unique(), key=_session_sort_key)


def read_screen_excel(path):
    """Read the input spreadsheet with canonical column names. Shared by the
    GP pipeline (Parts A-D, F) and the model-free Part E so both always see
    identical data. Accepts the header spellings in COLUMN_ALIASES, drops
    unnamed note columns, drops rows missing any required value (e.g. a
    stray note typed below the data) with a printed notice, and sorts the
    rows into a fixed order (so the spreadsheet's own sort order never
    affects the results)."""
    df = pd.read_excel(path)
    canonical = {c.lower(): c for c in IV_COLS + [RESPONSE_COL, SAMPLE_COL, DATE_COL, EXP_COL,
                                                   PROTEIN_COL]}
    rename = {}
    for col in df.columns:
        key = str(col).strip().lower()
        target = canonical.get(key) or COLUMN_ALIASES.get(key)
        if target is not None and target != col:
            rename[col] = target
    df = df.rename(columns=rename)
    dupe_cols = df.columns[df.columns.duplicated()].unique().tolist()
    if dupe_cols:
        print(f"NOTE: more than one column maps to {dupe_cols}; using the first "
              f"(left-most) one of each.")
    df = df.loc[:, ~df.columns.duplicated()]
    df = df[[c for c in df.columns if not str(c).startswith("Unnamed:")]].copy()

    required = IV_COLS + [RESPONSE_COL, SAMPLE_COL]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"Expected column(s) not found in the data: {missing}. "
                         f"Columns present: {list(df.columns)}")
    incomplete = df[required].isna().any(axis=1)
    if incomplete.any():
        print(f"NOTE: skipping {int(incomplete.sum())} row(s) with a blank value in "
              f"one of the required columns {required}.")
        df = df[~incomplete].copy()
    for c in IV_COLS + [RESPONSE_COL]:
        df[c] = pd.to_numeric(df[c])
    df[SAMPLE_COL] = df[SAMPLE_COL].astype(str).str.strip()
    if PROTEIN_COL in df.columns:
        raw = df[PROTEIN_COL]
        df[PROTEIN_COL] = raw.map(_parse_conc_um)
        bad = raw.notna() & raw.astype(str).str.strip().ne("") & df[PROTEIN_COL].isna()
        if bad.any():
            print(f"NOTE: couldn't read the [{PROTEIN_NAME}] value of {int(bad.sum())} "
                  f"row(s) (e.g. {raw[bad].iloc[0]!r}); treated as blank.")
    # Put rows in one fixed order, so results never depend on how the
    # spreadsheet happens to be sorted. (The GP fit is sensitive to row order
    # at the floating-point level, which was enough to merge or split two
    # nearly identical maxima and to reorder replicate names like "A7/D11".)
    df = df.sort_values(IV_COLS + [SAMPLE_COL, RESPONSE_COL], kind="mergesort")
    return df.reset_index(drop=True)


def load_and_prepare(path, average_replicates=False):
    """Load the raw screen data.

    average_replicates=False (default): keep every individual measurement
    as its own training row, INCLUDING exact replicates, instead of
    collapsing them into one averaged row. The GP's noise model learns
    how noisy each condition is FROM this kind of repeated-measurement
    scatter (see fit_heteroscedastic_gp) -- pre-averaging would throw away
    the single cleanest piece of evidence it has for that (two measurements
    at the identical condition). It also means a condition whose replicates
    genuinely disagree (e.g. one shows protein unfolding and one doesn't)
    is represented faithfully as two real data points, rather than
    silently blended into one number that may not represent either state.
    See compare_models()'s printed note for the one real caveat this
    creates (a slightly optimistic LOO-CV for conditions that have a
    near-identical twin still in the training set).

    average_replicates=True: collapse exact-duplicate conditions (identical
    values for all 4 independent variables) down to one row by averaging
    their response. Part E always does this in its own separate data
    loading (build_neighbor_grid), since a discrete grid-neighbor
    comparison needs exactly one value per grid cell -- this flag only
    affects the GP pipeline. (main() always uses the default, False.)
    """
    df = read_screen_excel(path)
    df[MEASURED_COL] = df[RESPONSE_COL]

    if DATE_COL in df.columns:
        # Clean text labels for display too (a real Excel date cell becomes
        # MM.DD.YY, matching dates typed as text).
        df[DATE_COL] = df[DATE_COL].map(_session_label)
        df[SESSION_COL] = df[DATE_COL]
        n_blank = int(df[SESSION_COL].isna().sum())
        sessions = ordered_sessions(df)
        if n_blank:
            print(f"NOTE: '{DATE_COL}' is blank for {n_blank} row(s), so the "
                  f"per-session offset model is switched off (every row needs a "
                  f"session for it to be estimable). Fill in the missing dates to "
                  f"enable it.")
            df = df.drop(columns=SESSION_COL)
        else:
            counts = df[SESSION_COL].value_counts()
            print(f"Collection sessions found in '{DATE_COL}': "
                  + ", ".join(f"{s} (n={counts[s]})" for s in sessions) + "\n")

    # Rows at a different [ecDHFR] than FIT_PROTEIN_UM are set aside here:
    # drawn on the figures, never fitted (see PROTEIN_COL).
    df = _split_by_protein(df)

    dup_mask = df.duplicated(subset=IV_COLS, keep=False)

    if not average_replicates:
        grid = df.copy()
        grid["n_replicates"] = grid.groupby(IV_COLS)[RESPONSE_COL].transform("count")
        if dup_mask.any():
            print(f"NOTE: {dup_mask.sum()} rows are exact replicate conditions; "
                  f"keeping each individual measurement as its own training "
                  f"point for the GP (not averaged -- see load_and_prepare's "
                  f"docstring for why):")
            extra = [c for c in (DATE_COL, EXP_COL) if c in grid.columns]
            rep_view = (grid[dup_mask].sort_values(IV_COLS)
                        [[SAMPLE_COL] + extra + IV_COLS + [RESPONSE_COL]])
            print(rep_view.to_string(index=False))
            print()
        print(f"{len(df)} raw rows -> {len(grid)} GP training points "
              f"(no averaging; {int(dup_mask.sum())} of them share a condition "
              f"with at least one other row).\n")
        return grid

    if dup_mask.any():
        print(f"NOTE: {dup_mask.sum()} rows are exact replicate conditions; "
              f"averaging each set into one training point.")

    grid = (
        df.groupby(IV_COLS, as_index=False)
          .agg(**{
              RESPONSE_COL: (RESPONSE_COL, "mean"),
              MEASURED_COL: (MEASURED_COL, "mean"),
              SAMPLE_COL: (SAMPLE_COL, lambda s: "/".join(s)),
              "n_replicates": (SAMPLE_COL, "count"),
          })
    )
    # (No SESSION_COL here: an averaged row can mix sessions, so the
    # per-session offset model is only available with average_replicates=False.)
    print(f"{len(df)} raw rows -> {len(grid)} unique GP training conditions "
          f"(averaged).\n")
    return grid


# --------------------------------------------------------------------------
# 2. Fit the GP
# --------------------------------------------------------------------------
def fit_gp(grid, random_state=0):
    X = grid[IV_COLS].values.astype(float)
    y_raw = grid[RESPONSE_COL].values.astype(float)
    y_mean, y_std = y_raw.mean(), y_raw.std()
    y = (y_raw - y_mean) / y_std

    xscaler = StandardScaler().fit(X)
    Xs = xscaler.transform(X)

    kernel = (
        C(1.0, (1e-2, 1e2))
        * Matern(length_scale=[1.0] * len(IV_COLS),
                 length_scale_bounds=(1e-2, 1e2), nu=2.5)
        + WhiteKernel(noise_level=1e-3, noise_level_bounds=(1e-6, 1e0))
    )
    gp = GaussianProcessRegressor(
        kernel=kernel, n_restarts_optimizer=15,
        normalize_y=False, alpha=0.0, random_state=random_state,
    )
    gp.fit(Xs, y)
    return gp, xscaler, y_mean, y_std, X, y_raw, y


# --------------------------------------------------------------------------
# 2b. Heteroscedastic noise: localize replicate scatter instead of pooling
# it into one global WhiteKernel number.
#
# scikit-learn's GaussianProcessRegressor has no built-in heteroscedastic
# mode, but it DOES accept alpha as a per-point ARRAY (a known noise
# variance added to each training point's diagonal entry) rather than a
# single scalar -- that's the hook this uses. The per-point noise level
# itself is estimated by a SECOND, much smaller GP:
#   1. From the handful of conditions that were genuinely measured twice,
#      compute each one's own empirical variance (a direct, assumption-free
#      noise estimate at exactly that condition).
#   2. Fit a small GP to log(variance) vs. (pH, 10MAG, W0, Hexanol), so it
#      can generalize a little beyond the exact replicate points -- e.g. a
#      condition immediately next to a known-unstable one should plausibly
#      also be a bit less certain, not snap back to "typical" one step away.
#   3. Use that GP's prediction, at every point (or mesh location) the main
#      model needs, as its per-point alpha.
#
# How much to trust each replicate-derived variance (v13 correction):
#   A variance estimated from n replicates has only nu = n - 1 degrees of
#   freedom -- nu = 1 for a pair, which is every replicate group here. The
#   log of such an estimate is (a) BIASED LOW and (b) very noisy, by
#   amounts that are known exactly (e.g. Bartlett & Kendall 1946):
#       E[log s^2]   = log sigma^2 + digamma(nu/2) + log(2/nu)
#                      (for a pair: log sigma^2 - 1.27, i.e. the variance
#                       is underestimated ~3.5-fold on average)
#       Var[log s^2] = trigamma(nu/2)   (for a pair: pi^2/2 = 4.93)
#   Versions up to v12 used the raw log s^2 with no bias correction and let
#   step 2 estimate its own noise term, capped at 2.0 -- well below the true
#   4.93. Together that made tight pairs look nearly noise-free (local SD as
#   low as 0.005 on the 8.3-9 ppm data), so the surface was forced to pass
#   almost exactly through them, shortening its length scales and inflating
#   nearby peaks (e.g. +0.12 at one candidate on the 8.3-9 ppm data, above
#   every measurement near it; on the 6-9 ppm data the effect was small,
#   <= 0.03). Now each log-variance is bias-corrected and given exactly its
#   known sampling variance, so the noise model trusts a single pair only as
#   much as a single pair deserves, and shrinks toward the baseline unless
#   the evidence is strong (as it is for the C5/B11 pair).
#
# Also deliberate:
#   - Step 2's spatial length scale is optimized only within bounds
#     (0.1-100 standardized units), so it can't collapse to a bare point.
#   - The "far from any known replicate" baseline is NOT the average of the
#     few replicate-derived variances. It is anchored to the homoscedastic
#     model's own fitted noise level -- the population-informed number from
#     all 192 points -- and the replicate evidence only adjusts LOCALLY
#     away from that anchor, up or down. (An earlier finding that the
#     replicate average came out "noticeably lower" than that anchor was, in
#     large part, the log-variance bias described above.)
# --------------------------------------------------------------------------
def find_replicate_groups(grid):
    """Every condition measured more than once -- the only direct evidence
    of how noisy that specific condition is. Returns four arrays, one entry
    per replicate group:
      X_noise   -- the condition
      logvar    -- log of the sample variance, BIAS-CORRECTED (see above)
      samp_var  -- the known sampling variance of that log-variance
      raw_sd    -- the plain sample SD, for reporting
    All empty if there are no true replicates."""
    dup_mask = grid.duplicated(subset=IV_COLS, keep=False)
    if not dup_mask.any():
        e = np.empty(0)
        return np.empty((0, len(IV_COLS))), e, e, e
    X_noise, logvar, samp_var, raw_sd = [], [], [], []
    for key, g in grid[dup_mask].groupby(IV_COLS):
        vals = g[RESPONSE_COL].values
        nu = len(vals) - 1
        var = max(np.sum((vals - vals.mean()) ** 2) / nu, 1e-12)  # guard: literal-zero variance
        X_noise.append(key)
        logvar.append(np.log(var) - (digamma(nu / 2) + np.log(2 / nu)))
        samp_var.append(polygamma(1, nu / 2))
        raw_sd.append(np.sqrt(var))
    return (np.array(X_noise, dtype=float), np.array(logvar),
            np.array(samp_var), np.array(raw_sd))


def fit_noise_gp(X_noise, logvar, samp_var, xscaler, baseline_log_noise_var, random_state=0):
    """The small secondary GP described above. Each (bias-corrected)
    log-variance enters with its KNOWN sampling variance as its noise
    (alpha), rather than a noise level fitted from so few points. Returns
    None if there isn't enough replicate evidence to fit anything (fewer
    than 2 groups)."""
    if len(X_noise) < 2:
        return None
    Xs_noise = xscaler.transform(X_noise)
    logvar_centered = logvar - baseline_log_noise_var
    noise_kernel = (
        C(1.0, (1e-3, 1e2))
        * Matern(length_scale=1.0, length_scale_bounds=(1e-1, 1e2), nu=1.5)
    )
    noise_gp = GaussianProcessRegressor(
        kernel=noise_kernel, n_restarts_optimizer=20,
        normalize_y=False, alpha=samp_var, random_state=random_state,
    )
    noise_gp.fit(Xs_noise, logvar_centered)
    return noise_gp


def heteroscedastic_alpha(noise_gp, baseline_log_noise_var, X_points, xscaler, y_std):
    """Per-point noise VARIANCE, in the standardized-y units the main GP's
    `alpha` expects, at any set of raw (pH, 10MAG, W0, Hexanol) points. If
    there's no noise_gp (not enough replicates to fit one), this is just
    the flat homoscedastic baseline repeated for every point -- i.e. it
    gracefully degrades to the old behavior."""
    n = len(X_points)
    if noise_gp is None:
        return np.full(n, np.exp(baseline_log_noise_var) / (y_std ** 2))
    log_adj = noise_gp.predict(xscaler.transform(X_points))
    var_orig_units = np.exp(log_adj + baseline_log_noise_var)
    return var_orig_units / (y_std ** 2)


def fit_heteroscedastic_gp(grid, random_state=0):
    """Full pipeline: homoscedastic baseline -> replicate-informed noise-GP
    -> final main GP fit with that per-point alpha. Returns the same
    7-tuple fit_gp() does (so everything downstream that unpacks
    `gp, xscaler, y_mean, y_std, X, y_raw, y` needs no changes), plus 3
    extra items used only for reporting/plotting the noise model itself:
    the noise-GP, the baseline log-noise-variance it's anchored to, and
    the homoscedastic GP it was compared against.
    """
    gp_homo, xscaler, y_mean, y_std, X, y_raw, y = fit_gp(grid, random_state=random_state)
    baseline_log_noise_var = np.log(gp_homo.kernel_.k2.noise_level * (y_std ** 2))

    X_noise, logvar, samp_var, _ = find_replicate_groups(grid)
    noise_gp = fit_noise_gp(X_noise, logvar, samp_var, xscaler, baseline_log_noise_var,
                             random_state=random_state)
    alpha = heteroscedastic_alpha(noise_gp, baseline_log_noise_var, X, xscaler, y_std)

    Xs = xscaler.transform(X)
    kernel = (
        C(1.0, (1e-2, 1e2))
        * Matern(length_scale=[1.0] * len(IV_COLS),
                 length_scale_bounds=(1e-2, 1e2), nu=2.5)
        # Tighter cap than the homoscedastic model's -- most of the noise
        # budget is now explicit, per-point, via alpha; this residual term
        # is just a safety net for whatever that doesn't capture.
        + WhiteKernel(noise_level=1e-3, noise_level_bounds=(1e-6, 0.3))
    )
    gp = GaussianProcessRegressor(
        kernel=kernel, n_restarts_optimizer=15,
        normalize_y=False, alpha=alpha, random_state=random_state,
    )
    gp.fit(Xs, y)
    return gp, xscaler, y_mean, y_std, X, y_raw, y, noise_gp, baseline_log_noise_var, gp_homo


# --------------------------------------------------------------------------
# 2c. Two different uncertainties, reported separately.
#
# scikit-learn's gp.predict(..., return_std=True) returns
#     sqrt( uncertainty about the true surface  +  the fitted WhiteKernel
#           residual-noise term )
# and, for the heteroscedastic model, it does NOT include the per-point
# replicate-based noise (that lives in `alpha`, which predict() never sees).
# So the single number earlier versions reported as "predicted_std" was a
# hybrid -- neither of the two quantities you'd actually want:
#
#   sd_true_value      -- how uncertain the model is about the TRUE (noise-
#                         free) Normalized Sum at that condition. This is the
#                         right number for comparing conditions ("is A really
#                         better than B?"), for the uncertainty maps, and for
#                         the Part D acquisition score. When a session-offset
#                         model is in use, it also includes the uncertainty in
#                         the estimated offset itself.
#   sd_new_measurement -- the spread you should expect if you prepare and
#                         measure that condition once more (in a session that
#                         reads like the reference session): sd_true_value
#                         plus all measurement noise at that location, local
#                         replicate-based noise included.
# --------------------------------------------------------------------------
class SurfaceModel:
    """Everything needed to predict from a fitted GP, in physical units."""

    def __init__(self, gp, xscaler, y_mean, y_std, noise_gp=None,
                 baseline_log_noise_var=None, session=None):
        self.gp, self.xscaler = gp, xscaler
        self.y_mean, self.y_std = y_mean, y_std
        self.noise_gp, self.baseline = noise_gp, baseline_log_noise_var
        # session: None, or {"B": n x (k-1) session indicator matrix for the
        # training rows, "cov_beta": (k-1) x (k-1) covariance of the
        # estimated offsets, physical units}
        self.session = session
        k2 = getattr(gp.kernel_, "k2", None)
        self.white = float(k2.noise_level) if isinstance(k2, WhiteKernel) else 0.0

    def _session_jacobian(self, Xs):
        """d(predicted mean)/d(session offsets), physical units, shape
        (k-1, m). The surface is fit to (measured - offset), so any error in
        an offset shifts the fitted surface -- most strongly near data from
        that session. Used to propagate the offsets' own uncertainty into
        sd_true_value (delta method; exact for the fitted kernel settings,
        since with those held fixed the posterior mean is linear in the
        offsets)."""
        gp = self.gp
        W = cho_solve((gp.L_, True), gp.kernel_(gp.X_train_, Xs))  # K^-1 K*, n x m
        B = self.session["B"]
        bbar = B.mean(axis=0)
        return -np.outer(bbar, 1.0 - W.sum(axis=0)) - B.T @ W

    def local_noise_var(self, X_raw):
        """Measurement-noise variance at X_raw, physical units."""
        X_raw = np.atleast_2d(np.asarray(X_raw, dtype=float))
        v = np.full(len(X_raw), self.white)
        if self.baseline is not None:
            v = v + heteroscedastic_alpha(self.noise_gp, self.baseline, X_raw,
                                          self.xscaler, self.y_std)
        return v * self.y_std ** 2

    def predict(self, X_raw, chunk=5000):
        """Returns (mean, sd_true_value, sd_new_measurement), physical units."""
        X_raw = np.atleast_2d(np.asarray(X_raw, dtype=float))
        mus, sds_true = [], []
        for i in range(0, len(X_raw), chunk):
            Xs = self.xscaler.transform(X_raw[i:i + chunk])
            mu, sd = self.gp.predict(Xs, return_std=True)
            var_true = np.clip(sd ** 2 - self.white, 0.0, None) * self.y_std ** 2
            if self.session is not None:
                J = self._session_jacobian(Xs)
                var_true = var_true + np.einsum("im,ij,jm->m", J, self.session["cov_beta"], J)
            mus.append(mu * self.y_std + self.y_mean)
            sds_true.append(np.sqrt(var_true))
        mu, sd_true = np.concatenate(mus), np.concatenate(sds_true)
        sd_new = np.sqrt(sd_true ** 2 + self.local_noise_var(X_raw))
        return mu, sd_true, sd_new

    def latent_cov(self, X_raw):
        """Joint posterior (mean, covariance) of the TRUE surface at a set of
        points, physical units -- what "chance of being best" is drawn from."""
        X_raw = np.atleast_2d(np.asarray(X_raw, dtype=float))
        Xs = self.xscaler.transform(X_raw)
        mu, cov = self.gp.predict(Xs, return_cov=True)
        cov = (cov - self.white * np.eye(len(Xs))) * self.y_std ** 2
        if self.session is not None:
            J = self._session_jacobian(Xs)
            cov = cov + J.T @ self.session["cov_beta"] @ J
        return mu * self.y_std + self.y_mean, (cov + cov.T) / 2


def prob_best(model, X_raw, groups=None, n_draws=20000, random_state=0):
    """Chance that each candidate has the highest TRUE value, from joint
    draws of the model's posterior over the candidates (so two nearby,
    strongly correlated candidates correctly "share" their chances instead
    of being treated as independent). Monte-Carlo error is below +/-0.004.

    groups: optional array of group labels (e.g. one per panel); if given,
    also returns each candidate's chance of being best WITHIN its group.

    Caveat: this is only as good as the model -- it accounts for everything
    the GP knows it doesn't know, but not for ways the model itself could be
    wrong, and it only compares the candidates it is given."""
    mu, cov = model.latent_cov(X_raw)
    w, V = np.linalg.eigh(cov)
    w = np.clip(w, 0.0, None)  # remove tiny negative round-off eigenvalues
    rng = np.random.default_rng(random_state)
    draws = mu + (rng.standard_normal((n_draws, len(mu))) * np.sqrt(w)) @ V.T
    overall = np.bincount(draws.argmax(axis=1), minlength=len(mu)) / n_draws
    if groups is None:
        return overall
    groups = np.asarray(groups)
    within = np.zeros(len(mu))
    for gval in pd.unique(groups):
        idx = np.where(groups == gval)[0]
        win = idx[draws[:, idx].argmax(axis=1)]
        within[idx] = np.bincount(win, minlength=len(mu))[idx] / n_draws
    return overall, within


# --------------------------------------------------------------------------
# 2d. Per-session offsets (only when the input has a Date Collected column
# with 2+ sessions).
#
# Why: if one session reads systematically higher or lower than another
# (instrument sensitivity, protein-stock concentration, day-to-day prep),
# a GP with no term for that difference has to explain it as structure in
# pH/Hexanol/10MAG/W0. That's a real risk whenever a design is partly
# confounded with session -- e.g. here, where one session measured pH
# {7.0, 7.6, 8.0} x Hexanol {0, 80, 160} and the other the interleaved grid
# pH {7.2, 7.4, 7.8} x Hexanol {40, 120, 200}, so every step along those
# axes also changes the session.
#
# How: measured = f(pH, 10MAG, W0, Hexanol) + offset[session] + noise, with
# the first session (chronologically) as the reference (offset 0). The
# offsets and the GP are estimated together by alternating two exact steps
# until the offsets stop changing:
#   1. fit the full heteroscedastic GP to (measured - current offsets);
#   2. re-estimate the offsets by generalized least squares given that fit
#      -- the maximum-likelihood offsets for that GP (Rasmussen & Williams
#      2006, sec. 2.7, "explicit basis functions").
# In practice this settles in 2-4 rounds; if it hasn't settled after
# max_iter rounds it stops anyway and says so in the printed report. The offsets are identified mainly by conditions
# measured in more than one session (a "bridge") and by how smoothly the
# surface must connect neighboring conditions measured in different
# sessions. The noise model is fit to offset-corrected values, so a
# systematic session difference is no longer mistaken for replicate noise.
#
# Everything downstream (surface, maxima, plots) is on the reference
# session's scale; the as-measured values are always kept in MEASURED_COL
# and shown in hover labels next to the adjusted ones.
# --------------------------------------------------------------------------
def _session_bridges(grid):
    """Per session: how many exact conditions it shares with another session."""
    sessions = ordered_sessions(grid)
    sess_sets = grid.groupby(IV_COLS)[SESSION_COL].agg(lambda x: frozenset(x))
    return {s: int(sum(1 for ss in sess_sets if s in ss and len(ss) > 1))
            for s in sessions}


def _offset_sessions(grid):
    """(reference session, sessions that get a fitted offset, sessions used
    as measured) -- see OFFSET_REQUIRES_BRIDGE."""
    sessions = ordered_sessions(grid)
    if not OFFSET_REQUIRES_BRIDGE:
        return sessions[0], list(sessions[1:]), []
    bridges = _session_bridges(grid)
    bridged = [x for x in sessions if bridges[x] > 0]
    ref = bridged[0] if bridged else sessions[0]
    others = [x for x in bridged if x != ref]
    unbridged = [x for x in sessions if x != ref and x not in others]
    return ref, others, unbridged


def fit_session_offset_gp(grid, random_state=0, max_iter=10, tol=1e-3):
    sessions = ordered_sessions(grid)
    ref, others, unbridged = _offset_sessions(grid)
    n = len(grid)
    B = np.column_stack([(grid[SESSION_COL] == s).values.astype(float) for s in others])
    H = np.column_stack([np.ones(n), B])  # intercept + one column per non-reference session
    y_meas = grid[MEASURED_COL].values.astype(float)

    def fit_with(beta):
        g = grid.copy()
        g[RESPONSE_COL] = y_meas - B @ beta
        return g, fit_heteroscedastic_gp(g, random_state=random_state)

    beta = np.zeros(len(others))
    fit_no_offset, n_iter = None, 0
    for n_iter in range(1, max_iter + 1):
        _, fit = fit_with(beta)
        if fit_no_offset is None:
            fit_no_offset = fit
        gp, y_mean, y_std = fit[0], fit[2], fit[3]
        z = (y_meas - y_mean) / y_std
        KiH = cho_solve((gp.L_, True), H)
        cov_std = np.linalg.inv(H.T @ KiH)
        coef = cov_std @ (KiH.T @ z)
        beta_new = coef[1:] * y_std
        cov_beta = cov_std[1:, 1:] * y_std ** 2
        change = float(np.max(np.abs(beta_new - beta)))
        beta = beta_new
        if change < tol:
            break
    # Final fit at exactly the reported offsets.
    grid_adj, fit = fit_with(beta)

    counts = grid[SESSION_COL].value_counts()
    sess_per_cond = grid.groupby(IV_COLS)[SESSION_COL].nunique()
    bridges = _session_bridges(grid)
    info = {
        "reference": ref, "others": others, "unbridged": unbridged,
        "beta": beta, "cov_beta": cov_beta,
        "se": np.sqrt(np.diag(cov_beta)), "B": B, "n_iter": n_iter,
        "converged": change < tol, "counts": counts,
        "n_bridge_conditions": int((sess_per_cond > 1).sum()),
        "bridges_per_session": bridges,
        "row_offset": B @ beta,
    }
    return grid_adj, fit, fit_no_offset, info


def report_session_offsets(info, out_csv="gp_session_offsets.csv"):
    ref = info["reference"]
    print(f"Per-session offsets (estimated jointly with the GP surface; reference "
          f"session = {ref}, n={info['counts'][ref]}):")
    rows = [{"session": ref, "n_samples": int(info["counts"][ref]), "is_reference": True,
             "offset_vs_reference": 0.0, "se": 0.0, "approx_95pct_low": 0.0,
             "approx_95pct_high": 0.0}]
    for s, b, se in zip(info["others"], info["beta"], info["se"]):
        lo, hi = b - 1.96 * se, b + 1.96 * se
        direction = "higher" if b >= 0 else "lower"
        print(f"  {s} (n={info['counts'][s]}): reads {abs(b):.3f} {direction} than {ref} "
              f"(SE {se:.3f}; approx. 95% interval {lo:+.3f} to {hi:+.3f})")
        rows.append({"session": s, "n_samples": int(info["counts"][s]), "is_reference": False,
                     "offset_vs_reference": b, "se": se,
                     "approx_95pct_low": lo, "approx_95pct_high": hi})
    for x in info.get("unbridged", []):
        print(f"  {x} (n={info['counts'][x]}): NO offset fitted -- it shares no "
              f"condition with any other session, so an offset couldn't be told "
              f"apart from a real difference in signal at the conditions it "
              f"measured. Its values are used exactly as measured, i.e. assumed "
              f"to be on the same scale as {ref} (see OFFSET_REQUIRES_BRIDGE). "
              f"Re-measuring one or two earlier conditions in a session like this "
              f"would let that assumption be checked.")
        rows.append({"session": x, "n_samples": int(info["counts"][x]),
                     "is_reference": False, "offset_vs_reference": 0.0, "se": np.nan,
                     "approx_95pct_low": np.nan, "approx_95pct_high": np.nan})
    print(f"  Conditions measured in more than one session (the direct bridge "
          f"between sessions): {info['n_bridge_conditions']}")
    if info["n_bridge_conditions"] == 0:
        print("  WARNING: no condition was measured in more than one session, so "
              "the offset rests entirely on how smoothly the surface connects "
              "neighboring conditions from different sessions. Treat it with "
              "caution; measuring a few shared reference conditions in every "
              "session is the fix.")
    lonely = [x for x in [ref] + list(info["others"])
              if info.get("bridges_per_session", {}).get(x, 1) == 0]
    if info["n_bridge_conditions"] > 0 and lonely:
        print(f"  WARNING: {', '.join(lonely)} shares no condition with any other "
              f"session, so its offset can't be told apart from a real difference "
              f"in signal at the conditions it measured -- the offset absorbs "
              f"whatever separates those points, on average, from the surface. Its "
              f"points still inform the surface's SHAPE (how its conditions "
              f"compare with each other) but not its overall LEVEL. Re-measuring "
              f"one or two conditions from an earlier session in the same run is "
              f"the fix.")
    print(f"  ({info['n_iter']} alternating rounds; "
          f"{'converged' if info['converged'] else 'NOT fully converged -- stopped at the round limit'}.)")
    print(f"  From here on, the surface, maxima, and plots are on the {ref} scale: "
          f"each non-reference measurement minus its session's offset. The SE is "
          f"conditional on the GP's fitted hyperparameters, so it's slightly "
          f"optimistic. Its uncertainty IS carried into sd_true_value and the "
          f"chance-of-being-best estimates.\n")
    pd.DataFrame(rows).to_csv(out_csv, index=False)
    print(f"Saved -> {out_csv}\n")


def report_ard_importance(gp):
    matern = gp.kernel_.k1.k2  # Constant * Matern -> take the Matern part
    print("Learned per-axis length scales (standardized units; SMALLER = the "
          "surface changes faster along that axis = more influential):")
    order = np.argsort(matern.length_scale)
    for rank, i in enumerate(order, 1):
        print(f"  {rank}. {IV_COLS[i]:<30s} length_scale = {matern.length_scale[i]:.3f}")
    print()


def report_noise_diagnostic(gp, y_std):
    """The total measurement noise the final GP assumes at its training
    points: the per-point replicate-based part (alpha) plus the residual
    WhiteKernel "safety net" (which can legitimately fit to ~0 when the
    per-point part already accounts for the scatter)."""
    white = float(gp.kernel_.k2.noise_level)
    alpha = np.broadcast_to(np.asarray(gp.alpha, dtype=float), (len(gp.X_train_),))
    total_sd = np.sqrt(alpha + white) * y_std
    print(f"Measurement noise assumed by the final GP (physical Normalized-Sum units): "
          f"typical SD {np.median(total_sd):.4f} (range {total_sd.min():.4f} to "
          f"{total_sd.max():.4f} across the training points)")
    print(f"  = per-point, replicate-based noise (see the next diagnostic) + a "
          f"residual term of SD {np.sqrt(white) * y_std:.4f}.")
    print("  (This includes point-to-point scatter the smooth surface can't "
          "explain, which is normally larger than pure measurement noise given "
          "how sparsely/unevenly this design was sampled -- treat the fitted "
          "surface as smoothed, not exact.)")
    print()


def report_heteroscedastic_diagnostic(grid, noise_gp, baseline_log_noise_var, xscaler, y_std):
    baseline_sd = np.sqrt(np.exp(baseline_log_noise_var))
    print(f"Heteroscedastic noise model -- population baseline SD "
          f"(physical Normalized-Sum units, same anchor as the homoscedastic "
          f"model's own fitted noise level): {baseline_sd:.4f}")
    if noise_gp is None:
        print("  Fewer than 2 replicate groups -- not enough evidence to localize "
              "noise at all, so every point uses this same baseline (identical to "
              "the homoscedastic model).\n")
        return

    X_noise, _, _, empirical_sd = find_replicate_groups(grid)
    alpha_orig_sd = np.sqrt(heteroscedastic_alpha(
        noise_gp, baseline_log_noise_var, X_noise, xscaler, y_std) * y_std ** 2)
    rows = pd.DataFrame({
        **{c: X_noise[:, i] for i, c in enumerate(IV_COLS)},
        "empirical_replicate_sd": empirical_sd,
        "model_local_sd": alpha_orig_sd,
    }).sort_values("model_local_sd", ascending=False)
    print("Per-condition local noise, at every measured-twice condition "
          "(ranked by the model's localized estimate):")
    print(rows.round(4).to_string(index=False))
    ls = float(np.atleast_1d(noise_gp.kernel_.k2.length_scale)[0])
    print(f"  Localized SD ranges {alpha_orig_sd.min():.4f} to {alpha_orig_sd.max():.4f} "
          f"across these conditions, vs. one flat {baseline_sd:.4f} for every "
          f"condition under the homoscedastic model. (empirical_replicate_sd is "
          f"the raw pair SD, which on average understates the true SD -- the "
          f"model corrects for that; see the comment above fit_noise_gp.) With "
          f"only {len(X_noise)} replicate groups, each weighted by its known "
          f"sampling noise, treat this as a modest, honestly-caveated "
          f"adjustment. Fitted spatial reach of the noise model: length scale "
          f"{ls:.2f} (standardized units; bounds 0.1-100).\n")


# --------------------------------------------------------------------------
# 3. Cross-validated comparison: linear vs quadratic vs GP
# --------------------------------------------------------------------------
def analytic_gp_loo(gp, y, y_mean, y_std):
    """Exact leave-one-out GP predictions from a single fit (Rasmussen &
    Williams eq. 5.12) -- no refitting needed."""
    L = gp.L_
    alpha = gp.alpha_
    n = len(y)
    Kinv_diag = np.diag(cho_solve((L, True), np.eye(n)))
    loo_mean = y - alpha / Kinv_diag
    return loo_mean * y_std + y_mean


def compare_models(X, y_measured, gp_fits, row_offset=None):
    """Leave-one-out comparison, always scored against the values AS
    MEASURED, so every model is judged on the same target.

    gp_fits: list of (label, gp, y_train_standardized, y_mean, y_std,
    offset_vector) -- each GP's LOO prediction of its own training target
    has offset_vector (physical units, one per row; zeros for a model with no
    session term) added back before scoring.
    row_offset: the session offsets (physical units, per row) given to the
    linear/quadratic baselines too, so they get exactly the same session
    information as the session-aware GP; None = no session term anywhere.
    """
    loo = LeaveOneOut()
    off = np.zeros(len(y_measured)) if row_offset is None else row_offset
    y_target = y_measured - off

    lin = make_pipeline(StandardScaler(), LinearRegression())
    pred_lin = cross_val_predict(lin, X, y_target, cv=loo) + off

    quad = make_pipeline(StandardScaler(), PolynomialFeatures(degree=2, include_bias=False),
                          LinearRegression())
    pred_quad = cross_val_predict(quad, X, y_target, cv=loo) + off

    def r2_rmse(pred):
        r2 = 1 - np.sum((y_measured - pred) ** 2) / np.sum((y_measured - y_measured.mean()) ** 2)
        rmse = np.sqrt(np.mean((y_measured - pred) ** 2))
        return r2, rmse

    sess = "" if row_offset is None else " (+ session offsets)"
    rows = []
    for name, pred in [("Linear regression (all 4 predictors)" + sess, pred_lin),
                        ("Quadratic / RSM regression" + sess, pred_quad)]:
        r2, rmse = r2_rmse(pred)
        rows.append((name, r2, rmse))
    for label, gp, y_std_units, y_mean, y_std, offset_vec in gp_fits:
        pred = analytic_gp_loo(gp, y_std_units, y_mean, y_std) + offset_vec
        r2, rmse = r2_rmse(pred)
        rows.append((label, r2, rmse))

    print("Leave-one-out cross-validated model comparison "
          "(predicting each held-out Normalized Sum, as measured):")
    width = max(58, max(len(r[0]) for r in rows))
    print(f"  {'Model':<{width}s} {'LOO R^2':>10s} {'LOO RMSE':>10s}")
    for name, r2, rmse in rows:
        print(f"  {name:<{width}s} {r2:>10.3f} {rmse:>10.4f}")
    if row_offset is not None:
        n_offsets = len(np.unique(np.round(row_offset, 12))) - 1
        print(f"\n  NOTE: the session offsets were estimated once from all the data "
              f"and held fixed during leave-one-out, which flatters the "
              f"session-aware models very slightly ({len(y_measured)} points, "
              f"{n_offsets} offset(s) -- a small effect).")

    n_dup_rows = len(X) - len(np.unique(X, axis=0))
    if n_dup_rows > 0:
        print(f"\n  NOTE: {n_dup_rows} row(s) share their exact condition with at "
              f"least one other row (replicates kept unaveraged -- see "
              f"load_and_prepare). The GP's LOO R^2/RMSE above is very likely "
              f"a little optimistic as a result: leaving one of a replicate "
              f"pair out for its LOO prediction still leaves its near-identical "
              f"twin in the training set, making that one prediction easier "
              f"than a genuinely new condition would be. Treat the GP LOO "
              f"numbers as a slight overestimate of real predictive accuracy, "
              f"not a biased comparison against linear/quadratic above (those "
              f"see the same duplicated rows and get the same, if smaller, "
              f"boost).")
    print()
    return rows


# --------------------------------------------------------------------------
# 4. Local maxima of the fitted surface (multi-start optimization, all 4
#    variables at once)
# --------------------------------------------------------------------------
def find_surface_maxima(gp, xscaler, X, y_mean, y_std, n_starts=300,
                         cluster_thresh=0.15, random_state=0, model=None):
    """model: the SurfaceModel for this gp (used for the two uncertainty
    columns). If omitted, a plain one is built -- correct for a
    homoscedastic GP with no session term, e.g. the Part B2 refits."""
    if model is None:
        model = SurfaceModel(gp, xscaler, y_mean, y_std)
    bounds_phys = list(zip(X.min(axis=0), X.max(axis=0)))
    mins_s = xscaler.transform(np.array([b[0] for b in bounds_phys]).reshape(1, -1))[0]
    maxs_s = xscaler.transform(np.array([b[1] for b in bounds_phys]).reshape(1, -1))[0]
    bounds_std = list(zip(mins_s, maxs_s))

    rng = np.random.default_rng(random_state)
    starts = np.array([rng.uniform(b[0], b[1], n_starts) for b in bounds_std]).T

    def neg_mean(x):
        return -gp.predict(x.reshape(1, -1))[0]

    found = []
    for s in starts:
        res = minimize(neg_mean, s, method="L-BFGS-B", bounds=bounds_std)
        if res.success:
            found.append((res.x, -res.fun))

    found.sort(key=lambda t: -t[1])   # best first
    clusters = []
    for p, _ in found:
        if not any(np.linalg.norm(p - c) < cluster_thresh for c in clusters):
            clusters.append(p)

    results = []
    for c in clusters:
        phys = xscaler.inverse_transform(c.reshape(1, -1))[0]
        mu_phys, sd_true, sd_new = (a[0] for a in model.predict(phys))
        on_boundary = any(
            abs(c[i] - bounds_std[i][0]) < 1e-3 or abs(c[i] - bounds_std[i][1]) < 1e-3
            for i in range(len(c))
        )
        results.append({
            PH: phys[0], MAG: phys[1], W0: phys[2], HEX: phys[3],
            "predicted_" + RESPONSE_COL: mu_phys,
            "sd_true_value": sd_true,
            "sd_new_measurement": sd_new,
            "at_edge_of_tested_range": on_boundary,
            "_coord_std": c,
        })
    return results, bounds_std


def annotate_nearest_sample(optima, grid, xscaler):
    X = grid[IV_COLS].values.astype(float)
    Xs = xscaler.transform(X)
    for opt in optima:
        d = np.linalg.norm(Xs - opt["_coord_std"], axis=1)
        r = grid.iloc[int(np.argmin(d))]
        opt["nearest_sample"] = r[SAMPLE_COL]
        # Sample IDs repeat across sessions (same plate position, different
        # day), so the date and Exp No. are what make the ID unambiguous.
        if DATE_COL in grid.columns:
            opt["nearest_sample_date"] = r[DATE_COL]
        if EXP_COL in grid.columns:
            opt["nearest_sample_exp"] = r[EXP_COL]
        opt["nearest_sample_measured_" + RESPONSE_COL] = r[MEASURED_COL]
    return optima


# --------------------------------------------------------------------------
# 5a. Static visualization -- predicted mean
# --------------------------------------------------------------------------
# NOTE on the color scale: this uses imshow (not contourf) for the
# background surface. matplotlib's contourf silently computes its own
# per-axes color levels from that axes' local data range when you give it
# an integer `levels=N`, even if you also pass vmin/vmax -- so with 9
# separate contourf calls sharing one colorbar, the colorbar ends up
# reflecting whichever panel was drawn *last*, not the true global range.
# imshow (and its `norm`) does not have this problem: a single shared
# Normalize(vmin, vmax) is applied identically everywhere, so the colorbar,
# every panel's background, and the overlaid data points are all guaranteed
# to be on the same scale (RESPONSE_LIMITS; 0-1 by default).
def plot_static(grid, gp, xscaler, y_mean, y_std, optima,
                 out_path="gp_surface_static.png", n_grid=80):
    mag_levels, w0_levels = panel_levels(grid)
    ph_range, hex_range = plot_window(grid)
    ph_lin = np.linspace(*ph_range, n_grid)
    hex_lin = np.linspace(*hex_range, n_grid)
    PHg, HEXg = np.meshgrid(ph_lin, hex_lin)

    # The colorbar and every marker's color are normalized against this
    # (fixed 0-1 by default -- see RESPONSE_LIMITS).
    y_all = _display_points(grid)[RESPONSE_COL].values
    vmin, vmax = response_limits(grid)
    norm = plt.Normalize(vmin=vmin, vmax=vmax)
    cmap = plt.get_cmap("coolwarm")

    fig, axes = plt.subplots(len(mag_levels), len(w0_levels),
                              figsize=(5 * len(w0_levels), 4.3 * len(mag_levels)),
                              constrained_layout=True, squeeze=False)

    im = None
    for i, mag in enumerate(mag_levels):
        for j, w0 in enumerate(w0_levels):
            ax = axes[i, j]
            pts = np.column_stack([PHg.ravel(), np.full(PHg.size, mag),
                                    np.full(PHg.size, w0), HEXg.ravel()])
            mu = (gp.predict(xscaler.transform(pts)).reshape(PHg.shape) * y_std + y_mean)
            im = ax.imshow(mu, extent=[*ph_range, *hex_range], origin="lower",
                            aspect="auto", cmap=cmap, norm=norm, interpolation="bilinear")
            _hatch_untested(ax, grid)
            _pad_axes(ax, grid)

            sub = _panel_rows(_display_points(grid), mag, w0, mag_levels, w0_levels)
            _scatter_data(ax, sub, norm, cmap, s=55, linewidth=1.2, zorder=3,
                          stars=_panel_star_xy(optima, mag, w0, mag_levels, w0_levels))

            for opt in optima:
                if (min(mag_levels, key=lambda v: abs(v - opt[MAG])) == mag and
                        min(w0_levels, key=lambda v: abs(v - opt[W0])) == w0):
                    ax.scatter([opt[PH]], [opt[HEX]], marker="*", s=380, c="purple",
                               edgecolor="k", linewidth=1, zorder=4)

            ax.set_title(f"10MAG:NLDE {mag:0.1f}:{100 - mag:0.1f}, W0={w0}  ({_n_label(sub)})", fontsize=13)
            if i == len(mag_levels) - 1:
                ax.set_xlabel(PH, fontsize=15)
                ax.tick_params(axis="x", which='major', labelsize=15)
            else:
                ax.set_xlabel(None)
                ax.tick_params(axis="x", labelbottom=False)
            ax.set_yticks(hex_lin)
            if j == 0:
                ax.set_ylabel(HEX, fontsize=15)
                ax.tick_params(axis="y", which='major', labelsize=15)
            else:
                ax.set_ylabel(None, fontsize=15)
                ax.tick_params(axis="y", labelleft=False)

            ax.xaxis.set_major_locator(ticker.MultipleLocator(0.2))
            ax.yaxis.set_major_locator(ticker.MultipleLocator(25))
            ax.tick_params(axis="x", which='major', width=2.5, length=6)
            ax.tick_params(axis="y", which='major', width=2.5, length=6)

    cbar = fig.colorbar(im, ax=axes, shrink=0.6, label="Amide Intensity")
    cbar.set_label(RESPONSE_COL, fontsize=15)
    cbar.ax.tick_params(labelsize=15)
    fig.suptitle(
        "Gaussian-process-predicted Normalized Sum surface: pH x Hexanol,\n"
        "faceted by the tested 10MAG x W0 combinations "
        "(dots = actual data, purple stars = fitted surface local maxima)"
        + _title_extra(grid),
        fontsize=12,
    )
    _add_ring_legend(fig, grid)
    _save_figure(fig, out_path, dpi=150)
    plt.close(fig)
    print(f"Saved static figure -> {out_path}  (color scale: {vmin:.3f} to {vmax:.3f}, "
          f"{_limits_note()})")


# --------------------------------------------------------------------------
# 5a-std. Static visualization -- predicted uncertainty (std)
# --------------------------------------------------------------------------
def plot_static_std(grid, gp, xscaler, y_mean, y_std, optima,
                     out_path="gp_surface_static_std.png", n_grid=80,
                     std_range=(0.0, 1.0), model=None):
    """Map of sd_true_value: how uncertain the model is about the TRUE
    surface at each condition (see the SurfaceModel comment). Earlier
    versions mapped the hybrid gp.predict() std instead."""
    if model is None:
        model = SurfaceModel(gp, xscaler, y_mean, y_std)
    mag_levels, w0_levels = panel_levels(grid)
    ph_range, hex_range = plot_window(grid)
    ph_lin = np.linspace(*ph_range, n_grid)
    hex_lin = np.linspace(*hex_range, n_grid)
    PHg, HEXg = np.meshgrid(ph_lin, hex_lin)

    # Data-point coloring still uses the true response range (unchanged).
    y_all = _display_points(grid)[RESPONSE_COL].values
    vmin, vmax = response_limits(grid)
    norm = plt.Normalize(vmin=vmin, vmax=vmax)
    cmap = plt.get_cmap("coolwarm")

    # The background (the uncertainty surface) is on its OWN fixed 0-1
    # scale, shared identically across all panels, so panels can be compared
    # with each other and with the 0-1 mean-response plot
    # (gp_surface_static.png). sd_true_value is typically only ~0.05-0.15
    # here, so most of the plot reads as "cool" blue; pass a smaller
    # std_range, e.g. (0, 0.2), to spread the colors out if you need to see
    # the differences in detail.
    std_norm = plt.Normalize(vmin=std_range[0], vmax=std_range[1])

    fig, axes = plt.subplots(len(mag_levels), len(w0_levels),
                              figsize=(5 * len(w0_levels), 4.3 * len(mag_levels)),
                              constrained_layout=True, squeeze=False)

    im = None
    for i, mag in enumerate(mag_levels):
        for j, w0 in enumerate(w0_levels):
            ax = axes[i, j]
            pts = np.column_stack([PHg.ravel(), np.full(PHg.size, mag),
                                    np.full(PHg.size, w0), HEXg.ravel()])

            sigma = model.predict(pts)[1].reshape(PHg.shape)
            im = ax.imshow(sigma, extent=[*ph_range, *hex_range], origin="lower",
                            aspect="auto", cmap=cmap, norm=std_norm, interpolation="bilinear")
            _hatch_untested(ax, grid)
            _pad_axes(ax, grid)

            sub = _panel_rows(_display_points(grid), mag, w0, mag_levels, w0_levels)
            _scatter_data(ax, sub, norm, cmap, s=55, linewidth=1.2, zorder=3,
                          stars=_panel_star_xy(optima, mag, w0, mag_levels, w0_levels))

            for opt in optima:
                if (min(mag_levels, key=lambda v: abs(v - opt[MAG])) == mag and
                        min(w0_levels, key=lambda v: abs(v - opt[W0])) == w0):
                    ax.scatter([opt[PH]], [opt[HEX]], marker="*", s=380, c="purple",
                               edgecolor="k", linewidth=1, zorder=4)

            ax.set_title(f"10MAG:NLDE {mag:0.1f}:{100-mag:0.1f}, W0={w0}  ({_n_label(sub)})", fontsize=15)
            if i == len(mag_levels) - 1:
                ax.set_xlabel(PH, fontsize=15)
                ax.tick_params(axis="x", which='major', labelsize=15)
            else:
                ax.set_xlabel(None)
                ax.tick_params(axis="x", labelbottom=False)
            ax.set_yticks(hex_lin)
            if j == 0:
                ax.set_ylabel(HEX, fontsize=15)
                ax.tick_params(axis="y", which='major', labelsize=15)
            else:
                ax.set_ylabel(None, fontsize=15)
                ax.tick_params(axis="y", labelleft=False)

            ax.xaxis.set_major_locator(ticker.MultipleLocator(0.2))
            ax.yaxis.set_major_locator(ticker.MultipleLocator(25))
            ax.tick_params(axis="x", which='major', width=2.5, length=6)
            ax.tick_params(axis="y", which='major', width=2.5, length=6)

    cbar = fig.colorbar(im, ax=axes, shrink=0.6, label="Amide Intensity")
    cbar.set_label(RESPONSE_COL, fontsize=15)
    cbar.ax.tick_params(labelsize=15)
    fig.suptitle(
        "GP uncertainty about the TRUE Normalized Sum (sd_true_value): pH x Hexanol,\n"
        "faceted by the tested 10MAG x W0 combinations "
        "(dots = actual data, purple stars = fitted surface local maxima)"
        + _title_extra(grid),
        fontsize=12,
    )
    _add_ring_legend(fig, grid)
    _save_figure(fig, out_path, dpi=150)
    plt.close(fig)
    print(f"Saved static figure -> {out_path}  (background color scale: fixed "
          f"{std_range[0]:g} to {std_range[1]:g}; data points use the response "
          f"range {vmin:.3f} to {vmax:.3f})")


# --------------------------------------------------------------------------
# 5b. "Interactive" visualization -- ZERO external dependencies.
# --------------------------------------------------------------------------
# Nothing here loads from the network: each panel's heatmap is pre-rendered
# by matplotlib into a base64-embedded PNG, and the data-point /
# local-maximum markers are plain HTML <div> elements positioned with CSS
# percentages computed from each panel's known axes geometry. Hover
# tooltips use a few lines of inline JavaScript (at the bottom of the page).
# The file renders identically offline, in any browser.
_AX_LEFT, _AX_BOTTOM, _AX_WIDTH, _AX_HEIGHT = 0.17, 0.15, 0.79, 0.77  # figure-fraction axes box


def _panel_png_base64(mu, ph_range, hex_range, norm, cmap, panel_px=(380, 330), dpi=100,
                      grid=None):
    w_in, h_in = panel_px[0] / dpi, panel_px[1] / dpi
    fig = plt.figure(figsize=(w_in, h_in), dpi=dpi)
    ax = fig.add_axes([_AX_LEFT, _AX_BOTTOM, _AX_WIDTH, _AX_HEIGHT])
    ax.imshow(mu, extent=[*ph_range, *hex_range], origin="lower", aspect="auto",
              cmap=cmap, norm=norm, interpolation="bilinear")
    if grid is not None:
        _hatch_untested(ax, grid)
        _pad_axes(ax, grid)
    ax.set_xlabel(PH, fontsize=8)
    ax.set_ylabel(HEX, fontsize=8)
    ax.tick_params(labelsize=7)
    buf = io.BytesIO()
    fig.savefig(buf, format="png")
    plt.close(fig)
    return base64.b64encode(buf.getvalue()).decode("ascii")


def _data_to_css_pct(x, y, x_range, y_range):
    """Map a (x, y) data point to (left%, top%) within the FULL panel image,
    using the fixed axes-box fractions defined above."""
    fx = (x - x_range[0]) / (x_range[1] - x_range[0])
    fy = (y - y_range[0]) / (y_range[1] - y_range[0])
    fig_x = _AX_LEFT + fx * _AX_WIDTH
    fig_y = _AX_BOTTOM + fy * _AX_HEIGHT
    return fig_x * 100, (1 - fig_y) * 100  # left%, top% (CSS y grows downward)


def _to_hex_color(v, norm, cmap):
    r, g, b, _ = cmap(norm(v))
    return f"#{int(r * 255):02x}{int(g * 255):02x}{int(b * 255):02x}"


def _fmt_exp(v):
    try:
        f = float(v)
        return str(int(f)) if f.is_integer() else str(v)
    except (TypeError, ValueError):
        return str(v)


def _sorted_replicates(g):
    """Rows of one condition in a stable, readable order: by session
    (chronological), then sample ID."""
    rows = [r for _, r in g.iterrows()]
    if DATE_COL in g.columns:
        rows.sort(key=lambda r: (_session_sort_key(r[DATE_COL]) if r[DATE_COL]
                                 else (2, pd.Timestamp.min, ""), str(r[SAMPLE_COL])))
    else:
        rows.sort(key=lambda r: str(r[SAMPLE_COL]))
    return rows


def _condition_tooltip_lines(g, mag, w0, model):
    """Hover text (one line per list item) for ALL measurements taken at one
    exact condition -- one line per replicate, so a replicate never hides
    behind another marker. Shared by the 2-D and 3-D interactive plots."""
    rows = _sorted_replicates(g)
    ph, hx, n = float(rows[0][PH]), float(rows[0][HEX]), len(rows)
    # The exact condition (a row can sit in the nearest panel without being
    # at that panel's 10MAG / W0 -- see PANEL_LEVEL_MIN_FRACTION).
    mag, w0 = rows[0][MAG], rows[0][W0]
    conc = rows[0][PROTEIN_COL] if PROTEIN_COL in g.columns else np.nan
    fitted = bool(rows[0]["_fitted"]) if "_fitted" in g.columns else True
    has_date, has_exp = DATE_COL in g.columns, EXP_COL in g.columns
    adjusted = _SESSION_STATE["reference"] is not None

    if n == 1:
        lines = ["Measured condition"]
    else:
        kind = ""
        if has_date:
            n_dates = len({r[DATE_COL] for r in rows})
            kind = (f" -- inter-assay ({n_dates} sessions)" if n_dates > 1
                    else " -- intra-assay (same session)")
        lines = [f"{n} replicate measurements at this condition{kind}"]
    lines.append(f"pH {ph:.2f} | 10MAG {mag:g} mM | W0 {w0:g} | Hexanol {hx:g} mM")
    if pd.notna(conc):
        lines.append(f"[{PROTEIN_NAME}] = {conc:g} \u00b5M"
                     + ("" if fitted else " -- shown for comparison, not used in the GP fit"))
    for r in rows:
        meta = []
        if has_date and r[DATE_COL]:
            meta.append(str(r[DATE_COL]))
        if has_exp and pd.notna(r[EXP_COL]):
            meta.append(f"Exp {_fmt_exp(r[EXP_COL])}")
        label = f"Sample {r[SAMPLE_COL]}" + (f" ({', '.join(meta)})" if meta else "")
        val = f"{r[MEASURED_COL]:.3f}"
        if adjusted and abs(r[MEASURED_COL] - r[RESPONSE_COL]) > 5e-4:
            val += f"  [session-adjusted: {r[RESPONSE_COL]:.3f}]"
        lines.append(("\u2022 " if n > 1 else "") + f"{label}: {val}")
    if n > 1:
        vals = np.array([r[MEASURED_COL] for r in rows], dtype=float)
        lines.append(f"Replicate mean {vals.mean():.3f}; spread (max - min) "
                     f"{vals.max() - vals.min():.3f}")
    if model is not None:
        mu, sd_t, sd_n = (a[0] for a in model.predict([[ph, mag, w0, hx]]))
        where = ("GP surface here" if fitted else
                 f"GP surface here (fit to the {_PROTEIN_STATE['fit_um']:g} \u00b5M data)")
        lines.append(f"{where}: {mu:.3f}  (sd_true_value {sd_t:.3f}; "
                     f"sd_new_measurement {sd_n:.3f})")
    return lines


def _pie_slices_css(colors, gap_deg=7):
    """conic-gradient stops: one equal slice per color, clockwise from 12
    o'clock, separated by thin white dividers so the split stays visible
    even when neighboring slices are nearly the same color."""
    k, parts = len(colors), []
    for i, c in enumerate(colors):
        a0, a1 = i * 360 / k, (i + 1) * 360 / k
        parts.append(f"{c} {a0 + gap_deg / 2:.1f}deg {a1 - gap_deg / 2:.1f}deg")
        parts.append(f"#ffffff {a1 - gap_deg / 2:.1f}deg {a1 + gap_deg / 2:.1f}deg")
    # the first slice's leading divider (just after 12 o'clock)
    return f"#ffffff 0deg {gap_deg / 2:.1f}deg, " + ", ".join(parts)


def plot_interactive(grid, gp, xscaler, y_mean, y_std, optima,
                      out_path="gp_surface_interactive.html", n_grid=70, model=None):
    if model is None:
        model = SurfaceModel(gp, xscaler, y_mean, y_std)
    mag_levels, w0_levels = panel_levels(grid)
    ph_range, hex_range = plot_window(grid)
    ph_lin = np.linspace(*ph_range, n_grid)
    hex_lin = np.linspace(*hex_range, n_grid)
    PHg, HEXg = np.meshgrid(ph_lin, hex_lin)

    y_all = _display_points(grid)[RESPONSE_COL].values
    vmin, vmax = response_limits(grid)
    norm = plt.Normalize(vmin=vmin, vmax=vmax)
    cmap = plt.get_cmap("coolwarm")

    def esc(s):
        # HTML-attribute escaping for the tooltip text; newlines are encoded
        # so they survive as line breaks in the tooltip.
        return (s.replace("&", "&amp;").replace('"', "&quot;")
                 .replace("<", "&lt;").replace(">", "&gt;").replace("\n", "&#10;"))

    n_rep_conditions = 0
    panel_html_blocks = []
    for mag in mag_levels:
        for w0 in w0_levels:
            pts = np.column_stack([PHg.ravel(), np.full(PHg.size, mag),
                                    np.full(PHg.size, w0), HEXg.ravel()])
            mu = model.predict(pts)[0].reshape(PHg.shape)
            img_b64 = _panel_png_base64(mu, ph_range, hex_range, norm, cmap, grid=grid)

            sub = _panel_rows(_display_points(grid), mag, w0, mag_levels, w0_levels)
            markers_html = []
            # One marker per exact condition and [ecDHFR]. Within a 10MAG x W0
            # panel, rows sharing (pH, Hexanol) and [ecDHFR] are replicates of
            # the same 4-D condition, so they'd otherwise be drawn exactly on
            # top of each other with only the top one hoverable. Markers that
            # would still land on one spot (same pH and Hexanol, but another
            # [ecDHFR] or an off-panel 10MAG/W0) are spread side by side,
            # centred on the true position; rings mark [ecDHFR].
            panel_stars = [o for o in optima if
                           min(mag_levels, key=lambda v: abs(v - o[MAG])) == mag and
                           min(w0_levels, key=lambda v: abs(v - o[W0])) == w0]
            covered_stars = set()
            for (ph, hx), markers in _marker_groups(sub):
                left, top = _data_to_css_pct(ph, hx, *axes_window(grid))
                spacing = max((24 if len(g) > 1 else 14) + 8 * min(r, 3)
                              for g, r in markers) + 4
                grouped = len(markers) > 1 or any(r > 0 for _, r in markers)
                near = ([o for o in panel_stars
                         if abs(o[PH] - ph) <= 0.03 and abs(o[HEX] - hx) <= 6]
                        if grouped else [])
                covered_stars.update(id(o) for o in near)
                star_note = "".join(
                    f"\n\u2605 Local maximum of the fitted surface at this spot (the star "
                    f"drawn over these markers): pH {o[PH]:.2f}, Hexanol {o[HEX]:.1f} mM, "
                    f"predicted {o['predicted_' + RESPONSE_COL]:.3f}"
                    + (f", chance of being the best of the {len(optima)} maxima "
                       f"{100 * o['prob_best']:.0f}%" if "prob_best" in o else "")
                    for o in near)
                for k_m, (g, rings) in enumerate(markers):
                    dx = (k_m - (len(markers) - 1) / 2) * spacing
                    x_css = f"{left:.2f}%" if dx == 0 else f"calc({left:.2f}% + {dx:.1f}px)"
                    ring_css = _ring_box_shadow(rings)
                    tip = "\n".join(_condition_tooltip_lines(g, mag, w0, model)) + star_note
                    rows = _sorted_replicates(g)
                    if len(rows) == 1:
                        color = _to_hex_color(rows[0][RESPONSE_COL], norm, cmap)
                        markers_html.append(
                            f'<div class="pt" style="left:{x_css}; top:{top:.2f}%; '
                            f'background:{color};{ring_css}" data-tip="{esc(tip)}"></div>')
                    else:
                        # Split marker: one pie slice per replicate, each colored
                        # by that replicate's own value (clockwise from 12
                        # o'clock, in the same order as the tooltip lists them).
                        # Matching slice colors = replicates agree; clashing
                        # colors = they don't.
                        n_rep_conditions += 1
                        slices = _pie_slices_css(
                            [_to_hex_color(r[RESPONSE_COL], norm, cmap) for r in rows])
                        markers_html.append(
                            f'<div class="pt rep" style="left:{x_css}; top:{top:.2f}%; '
                            f'background:conic-gradient({slices});{ring_css}" '
                            f'data-tip="{esc(tip)}"><span class="badge">{len(rows)}</span></div>')

            panel_optima = [o for o in optima if
                             min(mag_levels, key=lambda v: abs(v - o[MAG])) == mag and
                             min(w0_levels, key=lambda v: abs(v - o[W0])) == w0]
            for o in panel_optima:
                left, top = _data_to_css_pct(o[PH], o[HEX], *axes_window(grid))
                lines = [
                    "Local maximum of the fitted surface (gp_surface_maxima.csv)",
                    f"pH {o[PH]:.2f} | 10MAG {o[MAG]:.1f} mM | W0 {o[W0]:.1f} | "
                    f"Hexanol {o[HEX]:.1f} mM",
                    f"Predicted {RESPONSE_COL}: {o['predicted_' + RESPONSE_COL]:.3f}",
                    f"sd_true_value {o['sd_true_value']:.3f}; "
                    f"sd_new_measurement {o['sd_new_measurement']:.3f}",
                ]
                if "prob_best" in o:
                    lines.append(f"Chance of being the best of the {len(optima)} "
                                 f"surface maxima: {100 * o['prob_best']:.0f}%")
                if o["at_edge_of_tested_range"]:
                    lines.append("At the edge of the tested range on at least one "
                                 "axis -- the true peak may lie beyond it.")
                markers_html.append(
                    f'<div class="star" style="left:{left:.2f}%; top:{top:.2f}%;'
                    f'{" pointer-events:none;" if id(o) in covered_stars else ""}" '
                    f'data-tip="{esc(chr(10).join(lines))}">&#9733;</div>'
                )

            panel_html_blocks.append(f"""
  <div class="panel">
    <div class="panel-header">10MAG={mag}, W0={w0} ({_n_label(sub)})</div>
    <div class="imgwrap">
      <img src="data:image/png;base64,{img_b64}" width="380" height="330">
      {''.join(markers_html)}
    </div>
  </div>""")

    # Legend: CSS gradient sampled from the same colormap/norm, so it is
    # guaranteed to match the panels exactly.
    n_stops = 12
    stops = []
    for k in range(n_stops + 1):
        v = vmax - (vmax - vmin) * k / n_stops  # top of bar = vmax
        stops.append(f"{_to_hex_color(v, norm, cmap)} {k / n_stops * 100:.1f}%")
    gradient_css = ", ".join(stops)
    tick_vals = np.linspace(vmax, vmin, 6)
    legend_ticks = "".join(
        f'<div class="ltick" style="top:{i / 5 * 100:.1f}%">{v:.2f}</div>'
        for i, v in enumerate(tick_vals)
    )
    key_single = _to_hex_color(vmin + 0.75 * (vmax - vmin), norm, cmap)
    key_a = _to_hex_color(vmax, norm, cmap)
    key_b = _to_hex_color(vmin + 0.45 * (vmax - vmin), norm, cmap)

    # Hover uses a small amount of INLINE JavaScript (nothing fetched
    # externally) to show a custom tooltip instantly on mouseenter -- the
    # browser's native `title` tooltip was tried first and is too slow and
    # inconsistent for small markers.
    css = f"""
  body {{ font-family: Arial, Helvetica, sans-serif; margin: 18px; color: #222; }}
  #note {{ max-width: 950px; color: #444; font-size: 13px; margin-bottom: 10px; }}
  .key {{ font-size: 12px; color: #333; margin-bottom: 14px; display: flex;
          gap: 22px; align-items: center; flex-wrap: wrap; }}
  .key span.item {{ display: inline-flex; align-items: center; gap: 7px; }}
  .kdot {{ display: inline-block; width: 14px; height: 14px; border-radius: 50%;
           border: 1.6px solid black; box-sizing: border-box; position: relative; }}
  .kdot.rep {{ width: 24px; height: 24px; border: 2px solid black; }}
  h2 {{ margin-bottom: 4px; }}
  .layout {{ display: flex; align-items: flex-start; gap: 24px; }}
  .grid {{ display: grid; grid-template-columns: repeat({len(w0_levels)}, 380px);
           gap: 14px 10px; }}
  .panel-header {{ font-size: 12px; text-align: center; margin-bottom: 2px; }}
  .imgwrap {{ position: relative; width: 380px; height: 330px; }}
  .imgwrap img {{ position: absolute; top: 0; left: 0; }}
  .pt {{ position: absolute; width: 14px; height: 14px; border-radius: 50%;
         border: 1.6px solid black; transform: translate(-50%, -50%);
         cursor: pointer; box-sizing: border-box; }}
  .pt.rep {{ width: 24px; height: 24px; border: 2px solid black; z-index: 2;
             box-shadow: 0 0 0 1.5px #fff; }}
  .badge {{ position: absolute; right: -11px; top: -11px; font-size: 9px;
            font-weight: bold; line-height: 11px; padding: 0 3px; background: #fff;
            border: 1px solid #000; border-radius: 6px; pointer-events: none; }}
  .pt:hover, .star:hover {{ outline: 2px solid #333; outline-offset: 1px; }}
  .star {{ position: absolute; transform: translate(-50%, -50%); color: purple;
           font-size: 24px; text-shadow: 0 0 2px black, 0 0 2px black;
           cursor: pointer; line-height: 1; padding: 4px; margin: -4px; z-index: 3; }}
  .legend {{ position: relative; width: 46px; height: 330px; margin-top: 24px; flex: none; }}
  .lbar {{ position: absolute; left: 0; top: 0; width: 22px; height: 100%;
           background: linear-gradient(to bottom, {gradient_css});
           border: 1px solid #888; }}
  .ltick {{ position: absolute; left: 26px; transform: translateY(-50%);
            font-size: 11px; white-space: nowrap; }}
  .legend-title {{ position: absolute; left: 0; top: -34px; font-size: 12px;
                    font-weight: bold; white-space: nowrap; }}
  #tooltip {{ position: fixed; display: none; background: #222; color: #fff;
              font-size: 12px; padding: 7px 10px; border-radius: 4px;
              pointer-events: none; max-width: 460px; line-height: 1.45;
              white-space: pre-line; z-index: 1000; box-shadow: 0 2px 8px rgba(0,0,0,0.3); }}
"""
    scale_note = _scale_note()
    hatch_key = ("""
  <span class="item"><span class="kdot" style="border-radius:2px;background:
    repeating-linear-gradient(45deg,#888 0 1.5px,#fff 1.5px 5px)"></span>
    hatched = outside the range tested in this dataset (model extrapolation)</span>"""
                 if _is_partly_untested(grid) else "")
    color_basis = ("session-adjusted value (hover shows both the as-measured and "
                   "the adjusted value)" if scale_note else "measured value")
    ring_key = "".join(
        f'\n  <span class="item"><span class="kdot" style="background:{key_single};'
        f'{_ring_box_shadow(r)} margin:0 {4 * min(r, 3)}px"></span>\n    '
        f'{_ring_label(c, f)}</span>'
        for c, r, f in _ring_legend_entries(grid))
    ring_sentence = (f" Concentric rings mark [{PROTEIN_NAME}]: {_ring_note(grid)}. "
                     f"Markers that would sit on the same spot are drawn side by "
                     f"side, centred on it." if ring_key else "")

    html = f"""<!DOCTYPE html>
<html>
<head>
<meta charset="utf-8">
<title>GP response surface -- {RESPONSE_COL}</title>
<style>{css}</style>
</head>
<body>
<h2>GP-predicted Normalized Sum: pH x Hexanol, faceted by 10MAG x W0</h2>
<div id="note">
  Each panel is the Gaussian-process-predicted Normalized Sum surface over
  Surfactant pH (x-axis) and Hexanol Concentration (y-axis), at one of the
  tested 10MAG x W0 combinations. Color = predicted value (blue = low,
  red = high; identical scale in every panel and in the legend, spanning
  {vmin:.3f} to {vmax:.3f}, {_limits_note()}). Black-outlined dots = tested
  conditions, colored by their {color_basis}. Hover over any marker for
  its sample(s), condition, value(s), and the GP's prediction at that
  spot.{ring_sentence} {scale_note + "." if scale_note else ""} This page has no external
  dependencies and needs no internet connection to display correctly.
</div>
<div class="key">
  <span class="item"><span class="kdot" style="background:{key_single}"></span>
    one measurement</span>
  <span class="item"><span class="kdot rep" style="background:conic-gradient({_pie_slices_css([key_a, key_b])})"></span>
    replicates at one condition ({n_rep_conditions} on this page): one slice per
    replicate, each colored by its own value, small number = how many; clashing
    slice colors = the replicates disagree</span>
  <span class="item"><span style="color:purple;font-size:20px;text-shadow:0 0 2px black">&#9733;</span>
    local maximum of the fitted surface</span>{hatch_key}{ring_key}
</div>
<div class="layout">
  <div class="grid">{''.join(panel_html_blocks)}
  </div>
  <div class="legend">
    <div class="legend-title">{RESPONSE_COL}</div>
    <div class="lbar"></div>
    {legend_ticks}
  </div>
</div>
<div id="tooltip"></div>
<script>
  (function() {{
    var tip = document.getElementById('tooltip');
    var markers = document.querySelectorAll('.pt, .star');
    markers.forEach(function(m) {{
      m.addEventListener('mouseenter', function() {{
        tip.textContent = m.getAttribute('data-tip');
        tip.style.display = 'block';
      }});
      m.addEventListener('mousemove', function(e) {{
        var x = e.clientX + 14, y = e.clientY + 14;
        var maxX = window.innerWidth - tip.offsetWidth - 10;
        var maxY = window.innerHeight - tip.offsetHeight - 10;
        tip.style.left = Math.max(4, Math.min(x, maxX)) + 'px';
        tip.style.top = Math.max(4, Math.min(y, maxY)) + 'px';
      }});
      m.addEventListener('mouseleave', function() {{
        tip.style.display = 'none';
      }});
    }});
  }})();
</script>
</body>
</html>
"""
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(html)
    print(f"Saved interactive figure -> {out_path}  (self-contained, no external "
          f"dependencies; color scale: {vmin:.3f} to {vmax:.3f}; "
          f"{n_rep_conditions} replicate condition(s) shown as split markers)")


# --------------------------------------------------------------------------
# PART B2 -- robustness to held-out data. Answers a different question than
# the LOO-CV numbers in compare_models(): LOO-CV asks "how well does the
# model predict ONE point it hasn't seen, given everything else." This
# asks "if I'd collected a slightly different (smaller) dataset, how
# different would the model and its conclusions have been" -- a direct
# measure of how much to trust any single fit, including the one used for
# every other plot/CSV in this script.
#
# Method: repeated random subsampling. Many times over, hold out a random
# fraction of the training data, refit a fresh GP on what's left (same
# kernel family, fewer optimizer restarts for speed -- aggregating over
# many refits matters more here than any one of them being perfectly
# optimized), and record two things per refit: its predicted mean on the
# same pH x Hexanol mesh used everywhere else, and its own found global
# optimum. The spread across refits -- not any single model's own stated
# uncertainty -- is the actual answer to "how robust is this."
# --------------------------------------------------------------------------
def run_robustness_analysis(grid, mag_levels, w0_levels, ph_range, hex_range,
                             n_grid=40, n_repeats=400, holdout_frac=0.15,
                             n_restarts_refit=5, n_starts_optimum=60,
                             random_state=0):
    X_full = grid[IV_COLS].values.astype(float)
    y_full_raw = grid[RESPONSE_COL].values.astype(float)
    n = len(X_full)
    n_holdout = max(1, int(round(n * holdout_frac)))

    ph_lin = np.linspace(*ph_range, n_grid)
    hex_lin = np.linspace(*hex_range, n_grid)
    PHg, HEXg = np.meshgrid(ph_lin, hex_lin)

    preds = {(mag, w0): [] for mag in mag_levels for w0 in w0_levels}
    summary_rows = []

    rng = np.random.default_rng(random_state)
    print(f"Running {n_repeats} hold-out refits (each holding out "
          f"{n_holdout}/{n} points, ~{100*holdout_frac:.0f}%)...")
    for rep in range(n_repeats):
        holdout_idx = rng.choice(n, size=n_holdout, replace=False)
        keep_mask = np.ones(n, dtype=bool)
        keep_mask[holdout_idx] = False
        X_sub, y_sub_raw = X_full[keep_mask], y_full_raw[keep_mask]

        sub_mean, sub_std = y_sub_raw.mean(), y_sub_raw.std()
        y_sub = (y_sub_raw - sub_mean) / sub_std
        sub_scaler = StandardScaler().fit(X_sub)
        Xs_sub = sub_scaler.transform(X_sub)

        kernel = (
            C(1.0, (1e-2, 1e2))
            * Matern(length_scale=[1.0] * len(IV_COLS),
                     length_scale_bounds=(1e-2, 1e2), nu=2.5)
            + WhiteKernel(noise_level=1e-3, noise_level_bounds=(1e-6, 1e0))
        )
        gp_sub = GaussianProcessRegressor(
            kernel=kernel, n_restarts_optimizer=n_restarts_refit,
            normalize_y=False, alpha=0.0, random_state=rep,
        )
        gp_sub.fit(Xs_sub, y_sub)

        for mag in mag_levels:
            for w0 in w0_levels:
                pts = np.column_stack([PHg.ravel(), np.full(PHg.size, mag),
                                        np.full(PHg.size, w0), HEXg.ravel()])
                mu = (gp_sub.predict(sub_scaler.transform(pts)).reshape(PHg.shape)
                      * sub_std + sub_mean)
                preds[(mag, w0)].append(mu)

        opts, _ = find_surface_maxima(gp_sub, sub_scaler, X_sub, sub_mean, sub_std,
                                       n_starts=n_starts_optimum, random_state=rep)
        if opts:
            best = max(opts, key=lambda o: o["predicted_" + RESPONSE_COL])
            matern_sub = gp_sub.kernel_.k1.k2
            summary_rows.append({
                "repeat": rep, "n_holdout": n_holdout,
                PH: best[PH], MAG: best[MAG], W0: best[W0], HEX: best[HEX],
                "predicted_" + RESPONSE_COL: best["predicted_" + RESPONSE_COL],
                "length_scale_" + PH: matern_sub.length_scale[0],
                "length_scale_" + MAG: matern_sub.length_scale[1],
                "length_scale_" + W0: matern_sub.length_scale[2],
                "length_scale_" + HEX: matern_sub.length_scale[3],
            })

    variability = {key: np.stack(mus, axis=0).std(axis=0) for key, mus in preds.items()}
    summary_df = pd.DataFrame(summary_rows)
    return variability, summary_df, ph_lin, hex_lin


def report_robustness_summary(summary_df, n_repeats):
    n_ok = len(summary_df)
    print(f"\nFound an optimum in {n_ok}/{n_repeats} refits. Across those refits, "
          f"the found optimum varied as follows (mean +/- std across refits):")
    for col, label in [(PH, PH), (MAG, MAG), (W0, W0), (HEX, HEX),
                        ("predicted_" + RESPONSE_COL, "predicted " + RESPONSE_COL)]:
        vals = summary_df[col].values
        print(f"  {label:<28s} {vals.mean():.3f} +/- {vals.std():.3f}   "
              f"(range {vals.min():.3f} to {vals.max():.3f})")
    print("\nLearned length-scale ranking, per refit (smaller = more influential) "
          "-- how often each variable ranked MOST influential:")
    ls_cols = ["length_scale_" + c for c in IV_COLS]
    ranks = summary_df[ls_cols].rank(axis=1, method="min")
    for c, label in zip(ls_cols, IV_COLS):
        most_important_pct = 100 * (ranks[c] == 1).mean()
        print(f"  {label:<28s} ranked most influential in {most_important_pct:.0f}% of refits")
    print()


def plot_robustness_variability(grid, variability, ph_lin, hex_lin,
                                 mag_levels, w0_levels, optima,
                                 out_path="gp_robustness_refit_variability.png",
                                 std_range=(0.0, 1.0)):
    ph_range = (float(ph_lin.min()), float(ph_lin.max()))
    hex_range = (float(hex_lin.min()), float(hex_lin.max()))
    y_all = _display_points(grid)[RESPONSE_COL].values
    vmin, vmax = response_limits(grid)
    norm = plt.Normalize(vmin=vmin, vmax=vmax)
    cmap = plt.get_cmap("coolwarm")
    std_norm = plt.Normalize(vmin=std_range[0], vmax=std_range[1])
    # (ph_lin / hex_lin come from run_robustness_analysis, which main() runs
    # over plot_window(grid), so this figure shares the standard window.)

    fig, axes = plt.subplots(len(mag_levels), len(w0_levels),
                              figsize=(5 * len(w0_levels), 4.3 * len(mag_levels)),
                              constrained_layout=True, squeeze=False)
    im = None
    for i, mag in enumerate(mag_levels):
        for j, w0 in enumerate(w0_levels):
            ax = axes[i, j]
            im = ax.imshow(variability[(mag, w0)], extent=[*ph_range, *hex_range],
                            origin="lower", aspect="auto", cmap=cmap, norm=std_norm,
                            interpolation="bilinear")
            _hatch_untested(ax, grid)
            _pad_axes(ax, grid)
            sub = _panel_rows(_display_points(grid), mag, w0, mag_levels, w0_levels)
            _scatter_data(ax, sub, norm, cmap, s=55, linewidth=1.2, zorder=3,
                          stars=_panel_star_xy(optima, mag, w0, mag_levels, w0_levels))
            for opt in optima:
                if (min(mag_levels, key=lambda v: abs(v - opt[MAG])) == mag and
                        min(w0_levels, key=lambda v: abs(v - opt[W0])) == w0):
                    ax.scatter([opt[PH]], [opt[HEX]], marker="*", s=380, c="purple",
                               edgecolor="k", linewidth=1, zorder=4)
            ax.set_title(f"10MAG={mag}, W0={w0}  ({_n_label(sub)})", fontsize=10)
            if i == len(mag_levels) - 1:
                ax.set_xlabel(PH)
            if j == 0:
                ax.set_ylabel(HEX)

    fig.colorbar(im, ax=axes, shrink=0.6,
                 label=f"SD of predicted {RESPONSE_COL} across refits")
    fig.suptitle(
        "Refit variability: std-dev of the GP's predicted mean across repeated\n"
        "random hold-out refits (same 0-1 scale as gp_surface_static_std.png, "
        "directly comparable -- higher = less robust to exactly which data you "
        "happened to collect)"
        + _title_extra(grid),
        fontsize=12,
    )
    _add_ring_legend(fig, grid)
    _save_figure(fig, out_path, dpi=150)
    plt.close(fig)
    print(f"Saved -> {out_path}")


# --------------------------------------------------------------------------
# 6. Per-panel mean/std surfaces, precomputed once for Parts C and D below
# --------------------------------------------------------------------------
def build_panels(grid, gp, xscaler, y_mean, y_std, n_grid=80, model=None):
    """Per panel: "mu" (predicted mean), "sigma" (sd_true_value -- what the
    Part D acquisition score uses), "sigma_new" (sd_new_measurement), all on
    an n_grid x n_grid mesh spanning the standard figure window
    (plot_window), plus "tested": a (row slice, column slice) pair selecting
    the part of that mesh inside the range actually tested in this dataset.
    Parts C and D search only that part."""
    if model is None:
        model = SurfaceModel(gp, xscaler, y_mean, y_std)
    mag_levels, w0_levels = panel_levels(grid)
    ph_range, hex_range = plot_window(grid)
    ph_lin = np.linspace(*ph_range, n_grid)
    hex_lin = np.linspace(*hex_range, n_grid)
    PHg, HEXg = np.meshgrid(ph_lin, hex_lin)

    def _inside(lin, lo, hi):
        tol = 1e-9 * max(1.0, lin[-1] - lin[0])
        idx = np.where((lin >= lo - tol) & (lin <= hi + tol))[0]
        if len(idx) == 0:  # tested range narrower than one grid step
            idx = np.array([int(np.argmin(np.abs(lin - (lo + hi) / 2)))])
        return slice(int(idx[0]), int(idx[-1]) + 1)

    (tp0, tp1), (th0, th1) = tested_window(grid)
    tested = (_inside(hex_lin, th0, th1), _inside(ph_lin, tp0, tp1))  # (rows, cols)

    panels = {}
    for mag in mag_levels:
        for w0 in w0_levels:
            pts = np.column_stack([PHg.ravel(), np.full(PHg.size, mag),
                                    np.full(PHg.size, w0), HEXg.ravel()])
            mu, sd_true, sd_new = model.predict(pts)
            panels[(mag, w0)] = {"mu": mu.reshape(PHg.shape),
                                 "sigma": sd_true.reshape(PHg.shape),
                                 "sigma_new": sd_new.reshape(PHg.shape),
                                 "tested": tested}

    return panels, mag_levels, w0_levels, ph_range, hex_range, ph_lin, hex_lin, PHg, HEXg


# --------------------------------------------------------------------------
# Part C: per-panel local maxima
# --------------------------------------------------------------------------
def find_panel_local_maxima(panels, ph_lin, hex_lin, min_distance=10):
    """Peaks are searched only within the range actually tested in this
    dataset (each panel's "tested" part -- see build_panels), never in the
    extrapolated part of the figure window. min_distance is in GRID CELLS
    (80 per axis by default) -- two peaks closer together than this are
    treated as the same peak. Over pH 7-8 x Hexanol 0-200 mM, 10 cells ~=
    0.13 pH units or ~25 mM Hexanol, a reasonable "these are genuinely
    different conditions" gap. at_panel_edge = within 1 cell of the edge of
    the tested range."""
    edge_tol = 1  # grid cells from the boundary counts as "at edge"
    records = []
    for (mag, w0), d in panels.items():
        rs, cs = d.get("tested", (slice(None), slice(None)))
        mu = d["mu"][rs, cs]
        sig, sig_new = d["sigma"][rs, cs], d["sigma_new"][rs, cs]
        ph_t, hex_t = ph_lin[cs], hex_lin[rs]
        n_r, n_c = mu.shape
        coords = peak_local_max(mu, min_distance=min_distance, exclude_border=False)
        peaks = [(r, c, mu[r, c]) for r, c in coords]
        peaks.sort(key=lambda t: -t[2])
        for rank, (r, c, v) in enumerate(peaks, 1):
            at_edge = (r <= edge_tol or r >= n_r - 1 - edge_tol or
                       c <= edge_tol or c >= n_c - 1 - edge_tol)
            records.append({
                MAG: mag, W0: w0, "rank_in_panel": rank,
                PH: ph_t[c], HEX: hex_t[r],
                "predicted_" + RESPONSE_COL: v,
                "sd_true_value": sig[r, c],
                "sd_new_measurement": sig_new[r, c],
                "at_panel_edge": at_edge,
            })
    return pd.DataFrame(records)


def plot_panel_local_maxima(grid, panels, maxima_df, mag_levels, w0_levels,
                             ph_range, hex_range, out_path="panel_local_maxima.png"):
    y_all = _display_points(grid)[RESPONSE_COL].values
    vmin, vmax = response_limits(grid)
    norm = plt.Normalize(vmin=vmin, vmax=vmax)
    cmap = plt.get_cmap("coolwarm")

    fig, axes = plt.subplots(len(mag_levels), len(w0_levels),
                              figsize=(5 * len(w0_levels), 4.3 * len(mag_levels)),
                              constrained_layout=True, squeeze=False)
    im = None
    for i, mag in enumerate(mag_levels):
        for j, w0 in enumerate(w0_levels):
            ax = axes[i, j]
            mu = panels[(mag, w0)]["mu"]
            im = ax.imshow(mu, extent=[*ph_range, *hex_range], origin="lower",
                            aspect="auto", cmap=cmap, norm=norm, interpolation="bilinear")
            _hatch_untested(ax, grid)
            _pad_axes(ax, grid)

            sub = _panel_rows(_display_points(grid), mag, w0, mag_levels, w0_levels)
            _scatter_data(ax, sub, norm, cmap, s=45, linewidth=1.0, zorder=3,
                          stars=_peak_xy(maxima_df, mag, w0), star_s=340)

            peaks = maxima_df[(maxima_df[MAG] == mag) & (maxima_df[W0] == w0)]
            for _, p in peaks.iterrows():
                ax.scatter([p[PH]], [p[HEX]], marker="*", s=340, c="purple",
                           edgecolor="k", linewidth=1, zorder=4)
                ax.annotate(
                    f"{int(p['rank_in_panel'])}", (p[PH], p[HEX]),
                    xytext=(6, 6), textcoords="offset points",
                    fontsize=9, fontweight="bold", color="purple",
                )

            ax.set_title(f"10MAG={mag}, W0={w0}  ({_n_label(sub)}, "
                         f"{len(peaks)} local maxim{'a' if len(peaks) != 1 else 'um'})",
                         fontsize=10)
            if i == len(mag_levels) - 1:
                ax.set_xlabel(PH)
            if j == 0:
                ax.set_ylabel(HEX)

    fig.colorbar(im, ax=axes, shrink=0.6, label=RESPONSE_COL)
    fig.suptitle(
        "Local maxima of each panel's OWN fitted surface (not the global 4-D search)\n"
        "Numbers rank peaks within their panel by predicted Normalized Sum "
        "(1 = highest); see panel_local_maxima.csv for exact values"
        + _title_extra(grid),
        fontsize=12,
    )
    _add_ring_legend(fig, grid)
    _save_figure(fig, out_path, dpi=150)
    plt.close(fig)
    print(f"Saved -> {out_path}")


# --------------------------------------------------------------------------
# Part D: follow-up screening regions (acquisition = mean + kappa * std)
# --------------------------------------------------------------------------
def compute_acquisition(panels, kappa=1.5):
    for d in panels.values():
        d["acq"] = d["mu"] + kappa * d["sigma"]
    return panels


def region_summary(panels, mag_levels, w0_levels, ph_lin, hex_lin, threshold):
    """Per panel, the part of the TESTED range whose acquisition score is
    above threshold (area_fraction_of_panel = fraction of the tested range)."""
    rows = []
    for mag in mag_levels:
        for w0 in w0_levels:
            d = panels[(mag, w0)]
            win = d.get("tested", (slice(None), slice(None)))
            acq = d["acq"][win]
            ph_t, hex_t = ph_lin[win[1]], hex_lin[win[0]]
            mask = acq >= threshold
            if not mask.any():
                rows.append({MAG: mag, W0: w0, "region_present": False})
                continue
            rs, cs = np.where(mask)
            r_peak, c_peak = np.unravel_index(np.argmax(acq), acq.shape)
            rows.append({
                MAG: mag, W0: w0, "region_present": True,
                "area_fraction_of_panel": mask.mean(),
                PH + "_range": f"{ph_t[cs].min():.2f}-{ph_t[cs].max():.2f}",
                HEX + "_range": f"{hex_t[rs].min():.0f}-{hex_t[rs].max():.0f}",
                "peak_acquisition_score": acq.max(),
                "peak_at_" + PH: ph_t[c_peak],
                "peak_at_" + HEX: hex_t[r_peak],
                "peak_predicted_" + RESPONSE_COL: d["mu"][win][r_peak, c_peak],
                "peak_sd_true_value": d["sigma"][win][r_peak, c_peak],
                "peak_sd_new_measurement": d["sigma_new"][win][r_peak, c_peak],
            })
    df = pd.DataFrame(rows)
    if "peak_acquisition_score" in df.columns:
        df = df.sort_values("peak_acquisition_score", ascending=False, na_position="last")
    return df


def plot_followup_regions(grid, panels, optima, mag_levels, w0_levels,
                           ph_range, hex_range, PHg, HEXg, threshold, kappa,
                           top_frac=0.10, out_path="followup_screening_regions.png"):
    y_all = _display_points(grid)[RESPONSE_COL].values
    vmin, vmax = response_limits(grid)
    norm = plt.Normalize(vmin=vmin, vmax=vmax)
    cmap = plt.get_cmap("coolwarm")

    fig, axes = plt.subplots(len(mag_levels), len(w0_levels),
                              figsize=(5 * len(w0_levels), 4.3 * len(mag_levels)),
                              constrained_layout=True, squeeze=False)
    im = None
    for i, mag in enumerate(mag_levels):
        for j, w0 in enumerate(w0_levels):
            ax = axes[i, j]
            mu = panels[(mag, w0)]["mu"]
            # Regions are only ever drawn inside the tested range.
            win = panels[(mag, w0)].get("tested", (slice(None), slice(None)))
            acq = np.full_like(panels[(mag, w0)]["acq"], np.nan)
            acq[win] = panels[(mag, w0)]["acq"][win]
            acq = np.ma.masked_invalid(acq)
            im = ax.imshow(mu, extent=[*ph_range, *hex_range], origin="lower",
                            aspect="auto", cmap=cmap, norm=norm, interpolation="bilinear")
            _hatch_untested(ax, grid)
            _pad_axes(ax, grid)

            if acq.max() >= threshold:
                ax.contourf(PHg, HEXg, acq, levels=[threshold, acq.max() + 1e-9],
                            colors=["black"], alpha=0.16, zorder=2)
                ax.contour(PHg, HEXg, acq, levels=[threshold], colors="black",
                           linestyles="dashed", linewidths=2.2, zorder=3)

            sub = _panel_rows(_display_points(grid), mag, w0, mag_levels, w0_levels)
            _scatter_data(ax, sub, norm, cmap, s=45, linewidth=1.0, zorder=4,
                          stars=_panel_star_xy(optima, mag, w0, mag_levels, w0_levels),
                          star_s=300, star_color="gold")

            for opt in optima:
                if (min(mag_levels, key=lambda v: abs(v - opt[MAG])) == mag and
                        min(w0_levels, key=lambda v: abs(v - opt[W0])) == w0):
                    ax.scatter([opt[PH]], [opt[HEX]], marker="*", s=300, c="gold",
                               edgecolor="k", linewidth=1, zorder=5)

            has_region = acq.max() >= threshold
            ax.set_title(f"10MAG={mag}, W0={w0}  ({_n_label(sub)})"
                         + ("" if has_region else "  -- no region above threshold"),
                         fontsize=10)
            if i == len(mag_levels) - 1:
                ax.set_xlabel(PH)
            if j == 0:
                ax.set_ylabel(HEX)

    fig.colorbar(im, ax=axes, shrink=0.6, label=RESPONSE_COL)
    fig.suptitle(
        f"Recommended follow-up screening regions (dashed outline, shaded)\n"
        f"acquisition = predicted mean + {kappa:g} x sd_true_value, "
        f"threshold = top {100 * top_frac:g}% globally (acquisition >= {threshold:.3f})\n"
        f"Gold stars = the global optima from gp_surface_maxima.csv, shown for reference"
        + _title_extra(grid),
        fontsize=12,
    )
    _add_ring_legend(fig, grid)
    _save_figure(fig, out_path, dpi=150)
    plt.close(fig)
    print(f"Saved -> {out_path}")


# --------------------------------------------------------------------------
# PART E -- grid-neighbor local maxima (the original, model-free companion
# analysis: compares each RAW tested condition only to its immediate
# neighbors in the ordinal 4-D grid, rather than fitting a GP surface).
# "Neighbors" are conditions one tested level away on each axis. A condition
# counts as a local maximum if it beats every sampled neighbor. Two neighbor
# definitions are reported: "moore" (any combination of one-level steps
# across the 4 axes, up to 80 neighbors) and "von_neumann" (one axis at a
# time, up to 8). The functions use "neighbor_*" names so nothing collides
# with the GP-based functions above.
# --------------------------------------------------------------------------
def build_neighbor_grid(df, iv_cols=IV_COLS, response_col=RESPONSE_COL, sample_col=SAMPLE_COL):
    dup_mask = df.duplicated(subset=iv_cols, keep=False)
    if dup_mask.any():
        print(f"NOTE: {dup_mask.sum()} rows are EXACT replicate conditions "
              f"(identical values for all 4 independent variables).")
        print("Averaging replicate Normalized Sum values into one grid node "
              "each (originals are untouched in the input file):")
        rep_view = (df[dup_mask].sort_values(iv_cols)
                    [[sample_col] + iv_cols + [response_col]])
        print(rep_view.to_string(index=False))
        print()

    grid = (
        df.groupby(iv_cols, as_index=False)
          .agg(**{
              response_col: (response_col, "mean"),
              sample_col: (sample_col, lambda s: "/".join(s)),
              "n_replicates": (sample_col, "count"),
          })
    )

    # Rank-based (ordinal) index per axis -- required because axis spacing
    # (esp. Hexanol) is not uniform.
    axis_levels = {c: sorted(grid[c].unique()) for c in iv_cols}
    for c in iv_cols:
        level_to_idx = {v: i for i, v in enumerate(axis_levels[c])}
        grid[f"idx_{c}"] = grid[c].map(level_to_idx)

    return grid, axis_levels


def neighbor_offsets(n_dims, mode="moore"):
    if mode == "moore":
        # Every axis independently -1/0/+1, excluding the all-zero vector.
        # 4 axes -> 3**4 - 1 = 80 possible neighbor positions.
        return [off for off in product((-1, 0, 1), repeat=n_dims) if any(off)]
    elif mode == "von_neumann":
        # Exactly one axis moves by +-1 at a time. 4 axes -> 2*4 = 8.
        offs = []
        for axis in range(n_dims):
            for step in (-1, 1):
                off = [0] * n_dims
                off[axis] = step
                offs.append(tuple(off))
        return offs
    raise ValueError("mode must be 'moore' or 'von_neumann'")


def find_neighbor_local_maxima(grid, iv_cols=IV_COLS, response_col=RESPONSE_COL, mode="moore"):
    idx_cols = [f"idx_{c}" for c in iv_cols]
    coord_lookup = {tuple(row[idx_cols]): row for _, row in grid.iterrows()}
    offsets = neighbor_offsets(len(iv_cols), mode)

    n_neighbors_list, is_max_list, neighbor_samples_list = [], [], []
    for _, row in grid.iterrows():
        coord = tuple(row[idx_cols])
        val = row[response_col]
        nb_vals, nb_samples = [], []
        for off in offsets:
            ncoord = tuple(c + o for c, o in zip(coord, off))
            if ncoord in coord_lookup:
                nb = coord_lookup[ncoord]
                nb_vals.append(nb[response_col])
                nb_samples.append(nb[SAMPLE_COL])
        n_neighbors_list.append(len(nb_vals))
        neighbor_samples_list.append(";".join(nb_samples))
        if len(nb_vals) == 0:
            is_max_list.append(np.nan)  # cannot be evaluated
        else:
            is_max_list.append(bool(val > max(nb_vals)))

    out = grid.copy()
    out[f"n_neighbors_{mode}"] = n_neighbors_list
    out[f"is_local_max_{mode}"] = is_max_list
    out[f"neighbor_samples_{mode}"] = neighbor_samples_list
    return out


def plot_neighbor_static(results, iv_cols=IV_COLS, response_col=RESPONSE_COL,
                          mode="moore", out_path="grid_maxima_static.png"):
    ph_col, mag_col, w0_col, hex_col = iv_cols
    ph_levels = sorted(results[ph_col].unique())
    is_max_col = f"is_local_max_{mode}"

    vmin, vmax = results[response_col].min(), results[response_col].max()
    cmap = plt.get_cmap("coolwarm")

    ncols = 3
    nrows = int(np.ceil(len(ph_levels) / ncols))
    # constrained_layout (as in every other static plot here) handles 3-D
    # subplots cleanly; tight_layout would print a "not compatible with
    # tight_layout" warning for 3-D axes.
    fig, axes = plt.subplots(nrows, ncols, figsize=(6 * ncols, 5.5 * nrows),
                              constrained_layout=True, squeeze=False,
                              subplot_kw={"projection": "3d"})

    sc = None
    for i, ph in enumerate(ph_levels):
        ax = axes[i // ncols, i % ncols]
        sub = results[results[ph_col] == ph]
        normal = sub[sub[is_max_col] != True]   # noqa: E712 (keep NaN rows here)
        maxima = sub[sub[is_max_col] == True]   # noqa: E712

        sc = ax.scatter(
            normal[mag_col], normal[w0_col], normal[hex_col],
            c=normal[response_col], cmap=cmap, vmin=vmin, vmax=vmax,
            s=70, edgecolor="k", linewidth=0.4,
        )
        if len(maxima):
            ax.scatter(
                maxima[mag_col], maxima[w0_col], maxima[hex_col],
                c="purple", s=180, marker="D", edgecolor="k", linewidth=0.8,
                label="local maximum",
            )
            for _, r in maxima.iterrows():
                ax.text(r[mag_col], r[w0_col], r[hex_col], f"  {r[SAMPLE_COL]}",
                        fontsize=7, color="purple")

        ax.set_title(f"Surfactant pH = {ph}  (n={len(sub)})")
        ax.set_xlabel(mag_col)
        ax.set_ylabel(w0_col)
        ax.set_zlabel(hex_col)

    # Hide any unused trailing subplot slots (harmless no-op when the pH
    # count divides evenly into the 3-column grid, as it does today).
    for k in range(len(ph_levels), nrows * ncols):
        axes[k // ncols, k % ncols].set_visible(False)

    fig.suptitle(
        f"Normalized Sum across the independent-variable grid, faceted by pH\n"
        f"(color = Normalized Sum, blue=low -> red=high; purple diamond = "
        f"local maximum, '{mode}' neighbor definition)",
        fontsize=13,
    )
    fig.colorbar(sc, ax=axes, shrink=0.6, label=response_col)
    _save_figure(fig, out_path, dpi=160)
    plt.close(fig)
    print(f"Saved static figure -> {out_path}")


# --------------------------------------------------------------------------
# PART F -- interactive 3-D SURFACE plot (Plotly). The Python plotly
# package supplies Plotly.js, which is included in the generated HTML
# so the interactive report works offline.
#
# The surface is the same GP mean used everywhere else (Part A), shown as
# an interactive 3-D landscape instead of a flat heatmap. Being a fitted
# model (not an interpolation that must pass through every point), it
# separates signal from noise, and it is smooth right to the edges of the
# tested range.
# The local maxima shown here are NOT recomputed -- they're exactly Part
# C's panel_local_maxima.csv rows for this panel, reused as-is. Both are
# peaks of the identical GP mean surface, so computing them twice would
# only risk the two disagreeing; sharing one source guarantees they can't.
# --------------------------------------------------------------------------
def _nan_to_none(a):
    """2-D array -> nested lists with NaN as None (JSON null), which Plotly
    draws as a gap in the surface."""
    return [[None if np.isnan(v) else float(v) for v in row] for row in a]


def plot_gp_interactive_surface(grid, panels, maxima_df, mag_levels, w0_levels,
                                 ph_range, hex_range, ph_lin, hex_lin,
                                 response_col=RESPONSE_COL,
                                 out_path="grid_maxima_interactive.html", model=None):

    ph_col, mag_col, w0_col, hex_col = PH, MAG, W0, HEX
    y_all = _display_points(grid)[response_col].values
    vmin, vmax = response_limits(grid)
    partly_untested = _is_partly_untested(grid)

    nrows, ncols = len(mag_levels), len(w0_levels)
    gap = 0.035
    panel_w = (1.0 - (ncols - 1) * gap) / ncols
    panel_h = (1.0 - (nrows - 1) * gap) / nrows
    camera = {"eye": {"x": 1.5, "y": -1.9, "z": 0.8}}

    traces, annotations, scenes = [], [], {}
    panel_idx = 0
    for ri, mag in enumerate(mag_levels):
        for ci, w0 in enumerate(w0_levels):
            panel_idx += 1
            scene_id = "scene" if panel_idx == 1 else f"scene{panel_idx}"
            Z = panels[(mag, w0)]["mu"]
            sub = _panel_rows(_display_points(grid), mag, w0, mag_levels, w0_levels)
            peaks = maxima_df[(maxima_df[mag_col] == mag) & (maxima_df[w0_col] == w0)]

            # The tested part of the surface is drawn solid; any part of the
            # standard window outside the tested range is drawn faded (it is
            # extrapolation). The faded piece keeps the tested range's border
            # row/column so the two pieces join without a gap.
            rs, cs = panels[(mag, w0)].get("tested",
                                           (slice(0, Z.shape[0]), slice(0, Z.shape[1])))
            Z_in = np.full(Z.shape, np.nan)
            Z_in[rs, cs] = Z[rs, cs]
            is_last = bool(ri == nrows - 1 and ci == ncols - 1)
            traces.append({
                "type": "surface", "scene": scene_id,
                "x": ph_lin.tolist(), "y": hex_lin.tolist(), "z": _nan_to_none(Z_in),
                "colorscale": "Bluered", "cmin": vmin, "cmax": vmax,
                "showscale": is_last,
                "colorbar": ({"title": {"text": response_col}, "x": 1.02,
                              "len": 0.9, "y": 0.5} if is_last else None),
                "opacity": 0.96, "hoverinfo": "skip",
                "contours": {"z": {"show": True, "usecolormap": True, "project": {"z": True}}},
            })
            if partly_untested:
                Z_out = Z.copy()
                Z_out[rs.start + 1:rs.stop - 1, cs.start + 1:cs.stop - 1] = np.nan
                traces.append({
                    "type": "surface", "scene": scene_id,
                    "x": ph_lin.tolist(), "y": hex_lin.tolist(), "z": _nan_to_none(Z_out),
                    "colorscale": "Bluered", "cmin": vmin, "cmax": vmax,
                    "showscale": False, "opacity": 0.3, "hoverinfo": "skip",
                })
            # Data points. Replicates at one condition share (pH, Hexanol) but
            # sit at their own heights; each one's hover lists ALL of that
            # condition's replicates, they're drawn in orange, and a vertical
            # line joins them so the spread between replicates is visible.
            single = {"x": [], "y": [], "z": [], "text": []}
            reps = {"x": [], "y": [], "z": [], "text": []}
            spread = {"x": [], "y": [], "z": []}
            ring_pts = {k: {"x": [], "y": [], "z": []} for k in (1, 2, 3)}
            for (ph, hx), markers in _marker_groups(sub):
                for g, rings in markers:
                    text = "<br>".join(_condition_tooltip_lines(g, mag, w0, model))
                    target = single if len(g) == 1 else reps
                    for z in g[response_col].values:
                        target["x"].append(float(ph)); target["y"].append(float(hx))
                        target["z"].append(float(z)); target["text"].append(text)
                        for k in range(1, min(rings, 3) + 1):
                            ring_pts[k]["x"].append(float(ph))
                            ring_pts[k]["y"].append(float(hx))
                            ring_pts[k]["z"].append(float(z))
                    if len(g) > 1:
                        spread["x"] += [float(ph), float(ph), None]
                        spread["y"] += [float(hx), float(hx), None]
                        spread["z"] += [float(g[response_col].min()),
                                        float(g[response_col].max()), None]
            if single["x"]:
                traces.append({
                    "type": "scatter3d", "mode": "markers", "scene": scene_id,
                    **single, "marker": {"size": 4, "color": "black"},
                    "hoverinfo": "text", "showlegend": False,
                })
            if reps["x"]:
                traces.append({
                    "type": "scatter3d", "mode": "lines", "scene": scene_id, **spread,
                    "line": {"color": "darkorange", "width": 5},
                    "hoverinfo": "skip", "showlegend": False,
                })
                traces.append({
                    "type": "scatter3d", "mode": "markers", "scene": scene_id,
                    **reps, "marker": {"size": 5, "color": "darkorange",
                                       "line": {"color": "black", "width": 1}},
                    "hoverinfo": "text", "showlegend": False,
                })
            # [ecDHFR] rings: open circles around the dot (hover stays on the dot).
            for k in (1, 2, 3):
                if ring_pts[k]["x"]:
                    traces.append({
                        "type": "scatter3d", "mode": "markers", "scene": scene_id,
                        **ring_pts[k], "marker": {"size": 5 + 5 * k, "symbol": "circle-open",
                                                  "color": "black"},
                        "hoverinfo": "skip", "showlegend": False,
                    })
            if len(peaks):
                def _peak_text(r):
                    t = (f"SURFACE LOCAL MAX (rank {int(r['rank_in_panel'])} in panel)"
                         f"<br>pH={r[ph_col]:.2f}, Hexanol={r[hex_col]:.0f}<br>"
                         f"predicted {response_col}={r['predicted_' + response_col]:.3f}")
                    if "sd_true_value" in r:
                        t += (f"<br>sd_true_value {r['sd_true_value']:.3f}; "
                              f"sd_new_measurement {r['sd_new_measurement']:.3f}")
                    if "prob_best_in_panel" in r:
                        t += (f"<br>chance of being best: {100 * r['prob_best_in_panel']:.0f}% "
                              f"within this panel, {100 * r['prob_best_overall']:.0f}% "
                              f"among all panel maxima")
                    return t + ("<br>(at panel edge)" if r["at_panel_edge"] else "")
                traces.append({
                    "type": "scatter3d", "mode": "markers", "scene": scene_id,
                    "x": peaks[ph_col].tolist(), "y": peaks[hex_col].tolist(),
                    "z": peaks["predicted_" + response_col].tolist(),
                    "marker": {"size": 9, "color": "purple", "symbol": "diamond",
                               "line": {"color": "black", "width": 1.5}},
                    "text": [_peak_text(r) for _, r in peaks.iterrows()],
                    "hoverinfo": "text", "showlegend": False,
                })

            x0 = ci * (panel_w + gap)
            y_top = 1 - ri * (panel_h + gap)
            annotations.append({
                "text": f"{mag_col} = {mag}, {w0_col} = {w0} ({_n_label(sub)})",
                "showarrow": False,
                "x": x0 + panel_w / 2, "y": y_top + 0.015, "xref": "paper", "yref": "paper",
                "xanchor": "center", "font": {"size": 10},
            })
            scenes[scene_id] = {
                "xaxis": {"title": {"text": ph_col}, "range": list(ph_range)},
                "yaxis": {"title": {"text": hex_col}, "range": list(hex_range)},
                "zaxis": {"title": {"text": response_col},
                          "range": [min(vmin, float(y_all.min()) - 0.02),
                                    max(vmax, float(y_all.max()) + 0.02)]
                          if (y_all.min() < vmin or y_all.max() > vmax) else [vmin, vmax]},
                "camera": camera,
                "domain": {"x": [x0, x0 + panel_w], "y": [y_top - panel_h, y_top]},
            }

    layout = {
        "title": {"text": (f"GP-predicted {response_col} surface, one panel per 10MAG x W0 "
                            f"(purple diamonds = local maxima; black = measurements; "
                            f"orange = replicates)"
                            + (f"<br>{_scale_note()}" if _scale_note() else "")
                            + ("<br>Faded surface = outside the range tested in this "
                               "dataset (model extrapolation)" if partly_untested else "")
                            + (f"<br>Rings mark [{PROTEIN_NAME}]: {_ring_note(grid)}"
                               if _ring_note(grid) else "")),
                  "font": {"size": 14}},
        "annotations": annotations,
        "height": 1180, "width": 1300, "margin": {"l": 0, "r": 90, "b": 0, "t": 100 + (24 if _ring_note(grid) else 0)},
        **scenes,
    }

    plotly_js_tag = f"<script>{get_plotlyjs()}</script>"
    ring_note_3d = (f" Rings around a dot mark its [{PROTEIN_NAME}]: {_ring_note(grid)}."
                    if _ring_note(grid) else "")
    faded_note = (" Faded parts of the surface lie outside the pH/Hexanol range "
                  "tested in this dataset: they are model extrapolation, not data."
                  if partly_untested else "")

    html = f"""<!DOCTYPE html>
<html>
<head>
<meta charset="utf-8">
<title>GP response surface (interactive 3-D) -- {response_col}</title>
{plotly_js_tag}
<style>
  body {{ font-family: Arial, Helvetica, sans-serif; margin: 16px; }}
  #note {{ max-width: 1000px; color: #444; font-size: 13px; margin-bottom: 10px; }}
</style>
</head>
<body>
<div id="note">
  One independently rotatable/zoomable panel per 10MAG x W0 combination
  (drag to orbit, scroll to zoom), covering the full pH {list(ph_range)} x
  Hexanol {list(hex_range)} mM range as the SAME heteroscedastic-noise GP
  surface used everywhere else in this script (see Part A), rendered here
  as height rather than color. Normalized Sum is the height, colored the
  same way as its height (blue = low, red = high, one shared scale and
  colorbar for every panel). Black dots are every real measurement in that
  panel, plotted at their true height -- since this is a fitted model, not
  an exact interpolation, they won't all sit exactly on the surface, and
  how far off they sit is informative (a point far from the surface is one
  the model doesn't fully trust -- an outlier, or a point in a region it
  considers noisy). Orange dots joined by a
  vertical orange line = replicate measurements of one condition (the
  line's length is their spread); hovering any of them lists every
  replicate at that condition. Purple diamonds = local
  maxima of this exact surface, reused directly from panel_local_maxima.csv
  rather than recomputed, so the two always agree.{faded_note}{ring_note_3d} This page has no
  external dependencies and needs no internet connection to display
  correctly.
</div>
<div id="plot"></div>
<script>
  var data = {json.dumps(traces)};
  var layout = {json.dumps(layout)};
  Plotly.newPlot('plot', data, layout, {{responsive: true}});
</script>
</body>
</html>
"""
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(html)
    print(f"Saved interactive figure -> {out_path}")


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------
def main(xlsx_path, kappa=1.5, top_frac=0.10, min_distance=10,
         session_offsets=None, n_repeats=400):
    """session_offsets: fit per-session offsets when the input has a
    Date Collected column with 2+ sessions (False = treat every session as
    directly comparable; None = use SESSION_OFFSETS at the top of the file).
    n_repeats: number of Part B2 hold-out refits (see the comment there)."""
    if session_offsets is None:
        session_offsets = SESSION_OFFSETS
    # Start from a clean slate, so a second main() call in the same Python
    # session never inherits the previous run's session-adjusted labels.
    _SESSION_STATE["reference"] = None

    # ---- Part A: fit and describe the surface ----
    grid = load_and_prepare(xlsx_path)
    report_plot_window(grid)
    report_panel_levels(grid)
    y_measured = grid[MEASURED_COL].values.astype(float)

    use_sessions = (session_offsets and SESSION_COL in grid.columns
                    and len(ordered_sessions(grid)) > 1)
    if use_sessions and not _offset_sessions(grid)[1]:
        print("NOTE: no collection session shares a condition with another one, so "
              "no session offsets are fitted (see OFFSET_REQUIRES_BRIDGE): every "
              "value is used exactly as measured.\n")
        use_sessions = False
    if use_sessions:
        grid, fit, fit_no_offset, sess = fit_session_offset_gp(grid)
        _SESSION_STATE["reference"] = sess["reference"]
        report_session_offsets(sess)
        _adjust_overlay_for_sessions(sess)
        row_offset = sess["row_offset"]
        session_for_model = {"B": sess["B"], "cov_beta": sess["cov_beta"]}
    else:
        if (not session_offsets and SESSION_COL in grid.columns
                and len(ordered_sessions(grid)) > 1):
            print("NOTE: session offsets switched off (SESSION_OFFSETS = False) -- "
                  "all sessions treated as directly comparable.\n")
        fit = fit_heteroscedastic_gp(grid)
        fit_no_offset, row_offset, session_for_model = None, None, None

    (gp, xscaler, y_mean, y_std, X, y_raw, y,
     noise_gp, baseline_log_noise_var, gp_homo) = fit
    model = SurfaceModel(gp, xscaler, y_mean, y_std, noise_gp=noise_gp,
                         baseline_log_noise_var=baseline_log_noise_var,
                         session=session_for_model)
    print("Fitted kernel:", gp.kernel_, "\n")

    report_ard_importance(gp)
    report_noise_diagnostic(gp, y_std)
    report_heteroscedastic_diagnostic(grid, noise_gp, baseline_log_noise_var, xscaler, y_std)

    off = np.zeros(len(grid)) if row_offset is None else row_offset
    sess_tag = ", + session offsets" if use_sessions else ""
    gp_fits = [
        (f"Gaussian Process (Matern, ARD, heteroscedastic noise{sess_tag})",
         gp, y, y_mean, y_std, off),
        (f"Gaussian Process (homoscedastic{sess_tag} -- for comparison)",
         gp_homo, y, y_mean, y_std, off),
    ]
    if fit_no_offset is not None:
        g0, _, m0, s0, _, _, y0 = fit_no_offset[:7]
        gp_fits.append(("Gaussian Process (heteroscedastic, NO session offsets -- for comparison)",
                        g0, y0, m0, s0, np.zeros(len(grid))))
    compare_models(X, y_measured, gp_fits, row_offset=row_offset)

    optima, _ = find_surface_maxima(gp, xscaler, X, y_mean, y_std, model=model)
    optima = annotate_nearest_sample(optima, grid, xscaler)
    if len(optima) > 1:
        pb = prob_best(model, [[o[PH], o[MAG], o[W0], o[HEX]] for o in optima])
        for o, p in zip(optima, pb):
            o["prob_best"] = p
    elif optima:
        optima[0]["prob_best"] = 1.0

    print(f"Found {len(optima)} distinct local maxima of the fitted surface "
          f"(ranked by predicted Normalized Sum):")
    col_order = [PH, MAG, W0, HEX, "predicted_" + RESPONSE_COL, "sd_true_value",
                 "sd_new_measurement", "prob_best", "at_edge_of_tested_range"]
    opt_df = pd.DataFrame([
        {k: v for k, v in o.items() if not k.startswith("_")} for o in optima
    ])
    opt_df = opt_df[[c for c in col_order if c in opt_df.columns]
                    + [c for c in opt_df.columns if c not in col_order]]
    with pd.option_context("display.width", 250, "display.max_columns", None):
        print(opt_df.round(3).to_string(index=False))
    print()
    print("COLUMNS:\n"
          "  sd_true_value      -- uncertainty about the TRUE value at that condition. "
          "Use this to judge whether two conditions really differ.\n"
          "  sd_new_measurement -- spread to expect if you prepare and measure that "
          "condition once more (adds measurement noise, including local replicate "
          "scatter, to sd_true_value).\n"
          "  prob_best          -- chance this is the highest of the maxima listed here, "
          "given the model's uncertainty (accounts for nearby maxima being correlated; "
          "does not cover the model itself being wrong).\n"
          + (f"  Predicted values are on the {_SESSION_STATE['reference']} scale; "
             f"nearest_sample_measured_{RESPONSE_COL} is as measured.\n" if use_sessions else "")
          + "NOTE: entries flagged 'at_edge_of_tested_range = True' sit at the "
          "boundary of what was actually tested along at least one axis -- "
          "the GP cannot rule out an even better condition beyond that "
          "boundary, since it has no data there. Treat those as directional "
          "leads, not confirmed optima.")

    opt_df.to_csv("gp_surface_maxima.csv", index=False)
    print("\nSaved -> gp_surface_maxima.csv\n")

    # ---- Part B: visualize the surface ----
    plot_static(grid, gp, xscaler, y_mean, y_std, optima)
    plot_static_std(grid, gp, xscaler, y_mean, y_std, optima, model=model)
    plot_interactive(grid, gp, xscaler, y_mean, y_std, optima, model=model)

    # ---- Part B2: robustness to held-out data ----
    # n_repeats=30 was checked empirically and found NOT reliable enough:
    # rerunning this whole analysis with different random seeds at n=30
    # gave wildly different spread estimates from one run to the next (the
    # found optimum's W0 std, for example, came out anywhere from 0.0 to
    # 4.8 across 3 seeds -- not a rounding difference, a qualitatively
    # different answer). At n=100, independent seeds agree to within
    # ~10% (e.g. W0 std: 3.45 vs 3.76). Following that same 1/sqrt(N)
    # relationship out further (confirmed empirically by sub-sampling a
    # pool of 200 refits): n=400 tightens the worst-case wobble to
    # roughly ~3.5%, at a real cost -- about 10 minutes on this dataset,
    # vs ~2.5 min at 100. Drop back to 30-50 for a quick sanity check
    # while iterating on something else, not for a number you intend to
    # report.
    mag_levels_r, w0_levels_r = panel_levels(grid)
    ph_range_r, hex_range_r = plot_window(grid)
    # (With session offsets in use, these refits use the offsets estimated
    # above, held fixed -- re-estimating them inside every refit would
    # multiply the runtime for little benefit.)
    variability, robustness_df, rph_lin, rhex_lin = run_robustness_analysis(
        grid, mag_levels_r, w0_levels_r, ph_range_r, hex_range_r, n_repeats=n_repeats)
    robustness_df.to_csv("gp_robustness_summary.csv", index=False)
    print("Saved -> gp_robustness_summary.csv")
    report_robustness_summary(robustness_df, n_repeats)
    plot_robustness_variability(grid, variability, rph_lin, rhex_lin,
                                 mag_levels_r, w0_levels_r, optima)

    # ---- Precompute per-panel surfaces once, reused by Parts C and D ----
    (panels, mag_levels, w0_levels, ph_range, hex_range,
     ph_lin, hex_lin, PHg, HEXg) = build_panels(grid, gp, xscaler, y_mean, y_std,
                                                 model=model)

    # ---- Part C: per-panel local maxima ----
    maxima_df = find_panel_local_maxima(panels, ph_lin, hex_lin, min_distance=min_distance)
    if len(maxima_df):
        panel_key = [f"{a}|{b}" for a, b in zip(maxima_df[MAG], maxima_df[W0])]
        overall, within = prob_best(model, maxima_df[[PH, MAG, W0, HEX]].values,
                                    groups=panel_key)
        maxima_df["prob_best_in_panel"] = within
        maxima_df["prob_best_overall"] = overall
    maxima_df.to_csv("panel_local_maxima.csv", index=False)
    print(f"\nFound {len(maxima_df)} local maxima across the {len(panels)} panels "
          f"(saved -> panel_local_maxima.csv):")
    with pd.option_context("display.width", 220, "display.max_rows", None,
                           "display.max_columns", None):
        print(maxima_df.round(3).to_string(index=False))
    print("  prob_best_in_panel = chance each is the highest peak of its own panel; "
          "prob_best_overall = chance it's the highest of ALL the peaks listed.")
    plot_panel_local_maxima(grid, panels, maxima_df, mag_levels, w0_levels,
                             ph_range, hex_range)

    # ---- Part D: follow-up screening regions ----
    panels = compute_acquisition(panels, kappa=kappa)
    all_acq = np.concatenate([d["acq"][d["tested"]].ravel() for d in panels.values()])
    threshold = float(np.percentile(all_acq, 100 * (1 - top_frac)))
    print(f"\nAcquisition threshold (top {top_frac*100:.0f}% globally, kappa={kappa:g}): "
          f"{threshold:.4f}")

    reg_df = region_summary(panels, mag_levels, w0_levels, ph_lin, hex_lin, threshold)
    reg_df.to_csv("followup_screening_regions.csv", index=False)
    print("Follow-up region summary per panel (saved -> followup_screening_regions.csv):")
    with pd.option_context("display.width", 160, "display.max_rows", None):
        print(reg_df.round(3).to_string(index=False))

    plot_followup_regions(grid, panels, optima, mag_levels, w0_levels,
                           ph_range, hex_range, PHg, HEXg, threshold, kappa,
                           top_frac=top_frac)

    # ---- Part E: grid-neighbor local maxima (raw-data companion analysis) ----
    # Model-free by design: uses the values exactly as measured, with no
    # session offsets applied.
    df_raw = _fit_rows_only(read_screen_excel(xlsx_path))
    neighbor_grid, _ = build_neighbor_grid(df_raw)
    print(f"\n[Part E] {len(df_raw)} raw rows -> {len(neighbor_grid)} unique grid "
          f"conditions after averaging exact replicates.")

    neighbor_results = find_neighbor_local_maxima(neighbor_grid, mode="moore")
    neighbor_results = find_neighbor_local_maxima(neighbor_results, mode="von_neumann")

    for mode in ("moore", "von_neumann"):
        col = f"is_local_max_{mode}"
        n_max = int((neighbor_results[col] == True).sum())  # noqa: E712
        n_unev = int(neighbor_results[col].isna().sum())
        print(f"[{mode}] grid-neighbor local maxima found: {n_max}  |  "
              f"conditions with 0 sampled neighbors (unevaluable): {n_unev}")

    out_cols = ([SAMPLE_COL] + IV_COLS + [RESPONSE_COL, "n_replicates"] +
                [f"idx_{c}" for c in IV_COLS] +
                ["n_neighbors_moore", "is_local_max_moore", "neighbor_samples_moore",
                 "n_neighbors_von_neumann", "is_local_max_von_neumann",
                 "neighbor_samples_von_neumann"])
    neighbor_results[out_cols].to_csv("grid_maxima_results.csv", index=False)
    print("Saved -> grid_maxima_results.csv")

    plot_neighbor_static(neighbor_results, mode="moore")

    # ---- Part F: interactive 3-D surface plot (same heteroscedastic GP as
    # everywhere else, rendered as an interactive height-surface) ----
    plot_gp_interactive_surface(grid, panels, maxima_df, mag_levels, w0_levels,
                                 ph_range, hex_range, ph_lin, hex_lin, model=model)

    return gp, grid, optima, maxima_df, reg_df, neighbor_results

