#!/usr/bin/env python
"""Draw Fig. S10: SLP-based analog (ClimaMeter-ERA5) maps for Hurricane Milton, LMI and landfall.

Reads the derived product written by ``scripts/slp_based_era5_maps.py``
(``data/outputs/slp_based/slp_based_era5_maps.nc``) and writes
``paper_figures/extra/{pdf,png}/map_slp_based_era5_analogs.*`` when run on its own. The paper's file, ``figS10``, is
written by notebooks/figures.ipynb.

Two rows (LMI, 7 Oct 2024; landfall, 10 Oct 2024) x four panels:
(a, e) SLP anomaly on the event day; (b, f) present - past SLP-anomaly composite change, colored only where
significant under the standard ClimaMeter resampling (gray otherwise; ``--significance permutation`` draws the
two-sample permutation test instead, as ``*_permutation``); (c, g) 10 m wind speed on the event day; (d, h) present - past 10 m wind change,
significant only. Star = IBTrACS LMI (18Z 7 Oct), circle = IBTrACS 00Z 10 Oct point.

Style mirrors ``notebooks/figures.ipynb`` (SCALE = 2, FONT_SIZE = 16, base_map / cbar / panel_labels /
save conventions) without importing from it. Run with the ``att`` python. The figures notebook draws the same figure by calling
``draw_slp_based_era5_maps()`` with its own knobs and saving it with its own ``save()``; importing this module does not
change the matplotlib backend or rcParams.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from matplotlib.colors import ListedColormap

REPO_ROOT = Path(__file__).resolve().parents[1]


PRODUCT = REPO_ROOT / "data/outputs/slp_based/slp_based_era5_maps.nc"
NAME = "map_slp_based_era5_analogs"

# --- Style constants mirrored from notebooks/figures.ipynb (setup cells) --------------------------------
SCALE = 2.0
DPI = 300
PNG_DPI = 300
PNG_MAX_MPIX = 25
FONT_SIZE = 16
DOUBLE_COL_W = 7.2 * SCALE
COAST_LW = 0.5 * SCALE
NE_RES = "50m"
CBAR_STEPS = (0.25, 0.5, 1, 5, 10)
CBAR_MAX_TICKS = 7
LMI_LAT, LMI_LON = 21.70, -91.30          # IBTrACS LMI, 18Z 7 Oct (locked convention)
LF_LAT, LF_LON = 27.30, -82.70            # IBTrACS 00Z 10 Oct point (cross-method landfall sample)
STAR_MS, DOT_MS = 14 * SCALE, 8 * SCALE
NOSIG_GRAY = "0.85"                        # not-significant cells
RC = {
    "font.size": FONT_SIZE, "axes.labelsize": FONT_SIZE, "axes.titlesize": FONT_SIZE + 2,
    "xtick.labelsize": FONT_SIZE - 2, "ytick.labelsize": FONT_SIZE - 2, "legend.fontsize": FONT_SIZE - 2,
    "lines.linewidth": 1.5 * SCALE, "patch.linewidth": 1.0 * SCALE, "axes.linewidth": 0.8 * SCALE,
    "xtick.major.width": 0.8 * SCALE, "ytick.major.width": 0.8 * SCALE,
    "xtick.major.size": 3.5 * SCALE, "ytick.major.size": 3.5 * SCALE,
    "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": DPI,
}  # applied by main() only; the figures notebook sets the same values in its setup cell

# Per-panel colormaps and symmetric/positive limits (rounded up from the data)
PANELS = [  # (variable, title, units, cmap, kind)
    ("msl_anom_event", "SLP anomaly", "hPa", "RdBu_r", "div"),
    ("d_msl", "ΔSLP, present − past", "hPa", "RdBu_r", "div_sig"),
    ("wind_event", "10 m wind", "m s$^{-1}$", "YlOrRd", "seq"),
    ("d_wind", "Δwind, present − past", "m s$^{-1}$", "PuOr_r", "div_sig"),
]
ROWS = [("lmi", "LMI, 7 Oct 2024"), ("landfall", "Landfall, 10 Oct 2024")]


def nice_ticks(lo, hi, max_ticks=CBAR_MAX_TICKS):
    """Round colorbar ticks (as the figures notebook's nice_ticks)."""
    count = lambda st: int(np.floor(hi / st + 1e-9) - np.ceil(lo / st - 1e-9)) + 1
    steps = list(CBAR_STEPS) + [10 * k for k in (2, 5, 10, 20, 50)]
    step = next(st for st in steps if count(st) <= max_ticks)
    for fine in (0.1, 0.05, 0.02):
        if step <= CBAR_STEPS[0] and count(step) < 3:
            step = fine
    t = np.arange(np.ceil(lo / step - 1e-9), np.floor(hi / step + 1e-9) + 1) * step
    dec = 2 if step in (0.25, 0.05, 0.02) else 1 if step < 1 else 0
    return t + 0.0, "{:.%df}" % dec


def cbar(fig, mappable, ax, label, lo, hi, shrink=0.8):
    t, fmt = nice_ticks(lo, hi)
    cb = fig.colorbar(mappable, ax=ax, shrink=shrink, pad=0.03, ticks=t)
    cb.ax.set_yticklabels([fmt.format(v).replace("-", "\u2212") for v in t])
    cb.set_label(label)
    return cb


def base_map(ax, extent, left_labels=True):
    """Coastlines, states and lat/lon labels (fields fill the domain, so no land/ocean fill under them)."""
    ax.set_extent(extent, crs=ccrs.PlateCarree())
    ax.add_feature(cfeature.NaturalEarthFeature("physical", "coastline", NE_RES), facecolor="none",
                   edgecolor="0.15", lw=COAST_LW, zorder=3.5)
    ax.add_feature(cfeature.NaturalEarthFeature("cultural", "admin_0_boundary_lines_land", NE_RES),
                   facecolor="none", edgecolor="0.4", lw=COAST_LW * 0.6, zorder=3)
    ax.add_feature(cfeature.NaturalEarthFeature("cultural", "admin_1_states_provinces_lakes", "50m"),
                   facecolor="none", edgecolor="0.5", lw=COAST_LW * 0.6, zorder=3)
    gl = ax.gridlines(draw_labels=True, lw=0.3 * SCALE, color="0.5", alpha=0.6, linestyle=":",
                      xlocs=np.arange(-100, -70, 4), ylocs=np.arange(14, 36, 4))
    gl.top_labels = gl.right_labels = False
    gl.left_labels = left_labels
    gl.xlabel_style = gl.ylabel_style = {"size": FONT_SIZE - 2}


def nice_limit(x, steps=(0.1, 0.2, 0.25, 0.5, 1, 2, 2.5, 5, 10)):
    """Colorbar limit: x rounded up to a multiple of the smallest step >= x / 8."""
    step = next(st for st in steps if st >= x / 8)
    return float(np.ceil(x / step - 1e-9) * step)


def edges(c):
    c = np.asarray(c, float)
    d = np.diff(c).mean()
    return np.concatenate([c - d / 2, [c[-1] + d / 2]])


def draw_slp_based_era5_maps(ds: xr.Dataset | None = None, *, significance: str = "climameter",
                             limits: dict | None = None, cmaps: dict | None = None, figsize=None,
                             wspace: float = 0.42, hspace: float = 0.22, nosig_gray: str = NOSIG_GRAY,
                             star_ms: float = STAR_MS, dot_ms: float = DOT_MS, title_size: float = FONT_SIZE - 1,
                             row_label_size: float = FONT_SIZE + 2):
    """Draw Fig. S10 and return the figure (not saved).

    significance: "climameter" (the standard ClimaMeter resampling, ``sig_*_alt``; the S10 figure)
    or "permutation" (two-sample permutation test, ``sig_*``; spreads ~sqrt(2) wider).
    limits: {variable: (vmin, vmax)} overrides of the color limits, which are otherwise rounded up from the data
    (symmetric for the anomaly and change panels). cmaps: {variable: colormap} overrides. Variables:
    msl_anom_event, d_msl, wind_event, d_wind. figsize defaults to (1.45, 0.525) x DOUBLE_COL_W.
    """
    if significance not in ("climameter", "permutation"):
        raise ValueError(f"significance must be 'climameter' or 'permutation', not {significance!r}")
    sig_suffix = "_alt" if significance == "climameter" else ""
    limits, cmaps = limits or {}, cmaps or {}
    ds = xr.open_dataset(PRODUCT) if ds is None else ds
    pc = ccrs.PlateCarree()
    fig, axes = plt.subplots(2, 4, figsize=figsize or (DOUBLE_COL_W * 1.45, 0.5 * DOUBLE_COL_W * 1.05),
                             subplot_kw={"projection": pc})
    fig.subplots_adjust(wspace=wspace, hspace=hspace)
    letters = iter("abcdefgh")
    for i, (case, row_label) in enumerate(ROWS):
        c = ds.sel(case=case)
        lon0, lon1, lat0, lat1 = (float(v) for v in c.domain.values)
        inside = ((ds.lat >= lat0) & (ds.lat <= lat1)).values[:, None] & ((ds.lon >= lon0) & (ds.lon <= lon1)).values[None, :]
        la, lo = ds.lat.values[inside.any(1)], ds.lon.values[inside.any(0)]
        xe, ye = edges(lo), edges(la)
        extent = [xe[0], xe[-1], ye[0], ye[-1]]
        for j, (var, title, units, cmap, kind) in enumerate(PANELS):
            ax = axes[i, j]
            base_map(ax, extent, left_labels=(j == 0))
            z = c[var].sel(lat=la, lon=lo).values
            if var in limits:
                vmin, vmax = limits[var]
            elif kind == "seq":
                vmin, vmax = 0.0, nice_limit(np.nanmax(z))
            else:
                vmax = nice_limit(np.nanmax(np.abs(z)))
                vmin = -vmax
            if kind == "div_sig":
                sig = c["sig_" + var[2:] + sig_suffix].sel(lat=la, lon=lo).values.astype(bool)
                ax.pcolormesh(xe, ye, np.where(sig, np.nan, 0.0), cmap=ListedColormap([nosig_gray]), transform=pc,
                              zorder=1, shading="flat")
                z = np.where(sig, z, np.nan)
            m = ax.pcolormesh(xe, ye, z, cmap=cmaps.get(var, cmap), vmin=vmin, vmax=vmax, transform=pc, zorder=1,
                              shading="flat")
            cbar(fig, m, ax, units, vmin, vmax)
            mk, mla, mlo, ms = ("*", LMI_LAT, LMI_LON, star_ms) if case == "lmi" else ("o", LF_LAT, LF_LON, dot_ms)
            ax.plot(mlo, mla, mk, ms=ms, mfc="none" if mk == "o" else "k", mec="k", mew=1.2 * SCALE, transform=pc,
                    zorder=5)
            ax.set_title(f"({next(letters)}) {title}", loc="left", fontsize=title_size)
        axes[i, 0].text(-0.3, 0.5, row_label, transform=axes[i, 0].transAxes, rotation=90, ha="center",
                        va="center", fontsize=row_label_size, fontweight="bold")
    return fig


def output_name(significance: str = "climameter") -> str:
    """File stem: NAME for the ClimaMeter resampling (S10), NAME + "_permutation" for the permutation test."""
    return NAME if significance == "climameter" else NAME + "_permutation"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--product", type=Path, default=PRODUCT)
    p.add_argument("--out-dir", type=Path, default=REPO_ROOT / "paper_figures/extra")
    p.add_argument("--significance", choices=["climameter", "permutation"], default="climameter",
                   help="climameter: the standard ClimaMeter resampling of the pooled analogs (default; the S10 "
                        "figure); permutation: two-sample permutation test, "
                        "spreads ~sqrt(2) wider (writes *_permutation; sensitivity)")
    args = p.parse_args(argv)
    matplotlib.use("Agg")
    plt.rcParams.update(RC)
    fig = draw_slp_based_era5_maps(xr.open_dataset(args.product), significance=args.significance)
    name = output_name(args.significance)
    pdf_dir, png_dir = args.out_dir / "pdf", args.out_dir / "png"
    pdf_dir.mkdir(parents=True, exist_ok=True)
    png_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(pdf_dir / f"{name}.pdf", dpi=DPI, bbox_inches="tight")
    fig.canvas.draw()
    bb = fig.get_tightbbox(fig.canvas.get_renderer()).padded(0.1)
    dpi = min(PNG_DPI, int((PNG_MAX_MPIX * 1e6 / (bb.width * bb.height)) ** 0.5))
    fig.savefig(png_dir / f"{name}.png", dpi=dpi, bbox_inches="tight", facecolor="white")
    print("saved", pdf_dir / f"{name}.pdf", "and", png_dir / f"{name}.png", f"({dpi} dpi)")


if __name__ == "__main__":
    main()
