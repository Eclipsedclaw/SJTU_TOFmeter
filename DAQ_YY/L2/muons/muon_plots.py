#!/usr/bin/env python3
"""
muon_plots.py  -  L2 muons, step 2: the muon plots and summary

Draws the plots of the muon reconstruction (one plot per file, in plots/) and
writes muons_summary.txt (the main numbers, then tracks_summary.txt). Reads
tracks.root (step 1) and its mean calibration.

Usage:
    python3 muon_plots.py /path/to/run00073/L2/muons
    python3 muon_plots.py /data/data/jiancheng/DAQ_yy_data/combined/run00073-00090_16runs/L2/muons

Plots (plots/<name>.png):
    coincidences_<a>_<b>   tracks per paddle pair, measured and expected (toy)
    tracks_3d              every track in 3D: its fitted line and the hit points it went through, over the
                           paddles (PNG at 300 dpi)
    zenith, azimuth        track angles against the toy expectation
    tof_residual           measured time of flight minus s / c (no time offsets applied)
    beta                   beta of the tracks over its whole range, shaded where no particle going
                           down can be, against the Geant4 lead scan (EXPACS sea-level muons, tracks built like
                           the data's, leadscan_compare.py) measured with the data's time resolution and scaled
                           to the data's tracks
    muon_energy            kinetic energy from each track's measured beta (as a muon, 0 < beta < 1), E dJ/dE in
                           cm^-2 s^-1 (effective area from the toy) on log-log axes, against the Geant4 lead scan
                           (leadscan_compare.py): its muons measured the same way, and its input (dashed: the
                           EXPACS sea-level muons at the primary energy, above the lead roof)
    muon_energy_dJdE       the same spectra as dJ/dE in cm^-2 s^-1 GeV^-1
    energy_deposit_<layer> the tracks' signal per paddle as measured (ADC), one plot per layer
    energy_deposit_sim     simulation: the energy muons lose in the paddles (MeV, known values)
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import math
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, os.pardir, "common"))
import muon_common as mc  # noqa: E402
from muon_common import (INK, INK2, MUTED, GRID, AXIS, SURFACE, CATEGORICAL, FIT_COLOR,  # noqa: E402,F401
                         note, stairs, points, figure, fmt_err)
import tracks as tk  # noqa: E402

DATA_COLOR = INK
MAX_3D_TRACKS = 2000       # tracks_3d draws at most this many (a random sample beyond: more only hide each other)
PADDLE_COLORS = CATEGORICAL[:7] + ["#555555", "#8c564b"]   # nine distinct colours (CATEGORICAL 1 and 7 look alike)
MUON_MASS = 105.658        # MeV (as in correction_model.py): muon_energy turns a measured speed into a kinetic energy


class Context(mc.PlotContext):
    """tracks.root of step 1 and its mean calibration."""

    def __init__(self, folder, setup_path=None):
        tp = mc.need_file(folder, mc.TRACKS_FILE, "tracks.py")
        self.tinfo = mc.read_info(tp)
        self.setup = mc.setup_of(folder, setup_path)
        self.Tr = mc.read_tree(tp, "tracks")
        self.has_tracks = True
        self.toy = mc.read_tree(tp, "toy") if self.tinfo.get("expected") else None
        self.Pts = mc.read_tree(tp, "points")
        cal = os.path.join(folder, tk.MEAN_CALIB)
        self.calib = mc.read_json(cal if os.path.isfile(cal) else mc.current_path(self.tinfo["calibrations"][0]))
        self.einfo = {}
        self.n_runs = len(self.tinfo.get("l1_folders", []))
        self.run = self.tinfo["run"]
        self.short = mc.short_run(self.run)
        self.span_s = self.tinfo["span_ns"] * 1e-9
        super().__init__(folder, f"{self.run}  ·  setup {self.setup.name}  ·  {self.span_s:.1f} s  ·  L2 muons")


# ---- track plots ----

def plot_coincidences(c, la, lb):
    exp = (c.tinfo.get("expected") or {}).get("pairs", {}) if c.has_tracks else {}
    rows, cols = la.paddles, lb.paddles
    M = np.zeros((len(rows), len(cols)))
    X = np.full((len(rows), len(cols)), np.nan)
    for i, pa in enumerate(rows):
        for j, pb in enumerate(cols):
            if c.has_tracks:
                M[i, j] = ((c.Tr[f"paddle_{la.name}"] == pa.index) & (c.Tr[f"paddle_{lb.name}"] == pb.index)).sum()
            else:
                M[i, j] = c.einfo.get("pair_counts", {}).get(f"{pa.name}+{pb.name}", 0)
            key = f"{pa.name}+{pb.name}"
            if key in exp:
                X[i, j] = exp[key]["expected_count"]
    fig, ax = figure(1.4 * len(cols) + 2.8, 0.95 * len(rows) + 1.9)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(X > 0, M / X, np.nan)
    if np.isfinite(ratio).any():          # the pattern of measured / toy shows the efficiency
        from matplotlib.colors import LinearSegmentedColormap
        cmap = LinearSegmentedColormap.from_list("ratio", [CATEGORICAL[1], "#ececec", CATEGORICAL[0]])
        im = ax.imshow(ratio, cmap=cmap, vmin=0, vmax=2, aspect="auto")
    else:
        im = ax.imshow(M, cmap=mc.SEQUENTIAL, vmin=0, vmax=max(M.max(), 1), aspect="auto")
    for i in range(len(rows)):
        for j in range(len(cols)):
            dark = (abs(ratio[i, j] - 1) > 0.6) if np.isfinite(ratio[i, j]) else M[i, j] > 0.55 * max(M.max(), 1)
            text = f"{M[i, j]:.0f}"
            if np.isfinite(X[i, j]):
                text += f"\ntoy {X[i, j]:.1f}" + (f"\nratio {M[i, j] / X[i, j]:.2f}" if X[i, j] > 0 else "")
            ax.text(j, i, text, ha="center", va="center", fontsize=7.5, color="#ffffff" if dark else INK)
    ax.set_xticks(range(len(cols)), [p.name for p in cols])
    ax.set_yticks(range(len(rows)), [p.name for p in rows])
    ax.set_xlabel(f"{lb.name} layer")
    ax.set_ylabel(f"{la.name} layer")
    ax.grid(False)
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03)
    cb.set_label("measured / toy" if np.isfinite(ratio).any() else "tracks measured", color=INK2)
    cb.outline.set_visible(False)
    flux = c.setup.flux
    mc.title(ax, f"Tracks per paddle pair: {c.short}")
    if exp:
        cp = flux["cos_power"]
        mc.caption(ax, f"Cell: tracks measured, toy expectation, ratio. Toy: muons with I = I0 cos{'²' if cp == 2 else '^' + format(cp, 'g')}θ, "
                       f"I0 = {flux['vertical_intensity']:g} /(m² s sr) (sea level, PDG), straight through the "
                       "paddles, every crossing counted (no threshold, no efficiency), × the run time. A track through "
                       "three layers counts in each of its pairs.")
    c.save(fig, f"coincidences_{la.name}_{lb.name}")


def box_faces(cx, cy, cz, sx, sy, sz):
    """The six faces of a box (centre, sizes) for a Poly3DCollection."""
    xs, ys, zs = (cx - sx / 2, cx + sx / 2), (cy - sy / 2, cy + sy / 2), (cz - sz / 2, cz + sz / 2)
    k = [(xs[i], ys[j], zs[m]) for i in (0, 1) for j in (0, 1) for m in (0, 1)]      # index 4i + 2j + m
    return [[k[a] for a in f] for f in ((0, 1, 3, 2), (4, 5, 7, 6), (0, 1, 5, 4), (2, 3, 7, 6), (0, 2, 6, 4),
                                        (1, 3, 7, 5))]


def plot_tracks_3d(c):
    """Every track in 3D: its fitted straight line and the hit point of each layer it was fitted through
    (the points the track fit used: as measured, as in L1's heat maps, unless the setup's [tracks] points =
    "inside"), over the paddles and their readout ends. The tracks with a hit beyond a paddle's end (not
    possible for a real muon: the resolution put the hit there) are drawn lighter than the others, in a pale
    colour under them: visible where they run alone, never the eye-catcher.
    tracks_3d.png (300 dpi, for slides)."""
    from matplotlib.colors import to_rgba
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MultipleLocator
    from mpl_toolkits.mplot3d.art3d import Line3DCollection, Poly3DCollection
    s, T = c.setup, c.Tr
    ok = np.isfinite(T["ax"]) & np.isfinite(T["bx"]) & np.isfinite(T["ay"]) & np.isfinite(T["by"])
    n = n_all = int(ok.sum())
    if not n:
        return
    if n > MAX_3D_TRACKS:        # several runs: a random sample (all would hide each other, and take hours)
        keep = np.zeros(len(ok), dtype=bool)
        keep[np.random.default_rng(3).choice(np.flatnonzero(ok), MAX_3D_TRACKS, replace=False)] = True
        ok, n = keep, MAX_3D_TRACKS
    readout = 2.0                                                    # cm, as on the event pages
    layers = sorted(s.layers, key=lambda L: L.z)                     # bottom first
    reach = max(max(abs(p.x) + 0.5 * p.size_x, abs(p.y) + 0.5 * p.size_y) for p in s.paddles) + readout + 6.0
    hits = np.array([T[f"{q}_{L.name}"][ok] for L in s.layers for q in ("x", "y")])
    if np.isfinite(hits).any():                                      # measured points can lie beyond the ends
        reach = max(reach, float(np.nanmax(np.abs(hits))) + 1.0)
    z_lo, z_hi = layers[0].z - 8.0, layers[-1].z + 8.0
    beyond = np.zeros(n, dtype=bool)                                 # tracks with a hit beyond its paddle's end
    for L in s.layers:
        k = T[f"paddle_{L.name}"][ok].astype(int)
        half = np.array([0.5 * s.paddles[i].length if i >= 0 else np.inf for i in k])
        beyond |= np.abs(np.nan_to_num(T[f"u_{L.name}"][ok], nan=0.0)) > half
    n_out = int(beyond.sum())

    def segments(za, zb, sel):
        """The tracks sel between the heights za < zb, cut to the drawn volume |x|, |y| <= reach."""
        a_x, b_x, a_y, b_y, z0 = (v[sel] for v in (T["ax"][ok], T["bx"][ok], T["ay"][ok], T["by"][ok], T["z0"][ok]))
        lo, hi = np.full(len(z0), za), np.full(len(z0), zb)
        for a, b in ((a_x, b_x), (a_y, b_y)):
            with np.errstate(divide="ignore", invalid="ignore"):
                t1, t2 = z0 + (-reach - a) / b, z0 + (reach - a) / b
            steep = np.abs(b) < 1e-9
            lo = np.maximum(lo, np.where(steep, -np.inf, np.minimum(t1, t2)))
            hi = np.minimum(hi, np.where(steep, np.inf, np.maximum(t1, t2)))
        k = hi > lo
        ends = [np.stack([a_x[k] + b_x[k] * (zz - z0[k]), a_y[k] + b_y[k] * (zz - z0[k]), zz], axis=1)
                for zz in (lo[k], hi[k])]
        return np.stack(ends, axis=1)

    fig = plt.figure(figsize=(7.2, 7.4))
    ax = fig.add_axes([0.0, 0.075, 1.0, 0.76], projection="3d", computed_zorder=False)   # legend band above it
    # light lines, the more transparent the more tracks: where many overlap the bundle darkens
    alpha = float(np.clip(5.0 / math.sqrt(n), 0.05, 0.5))
    lines = dict(colors=INK2, linewidths=0.4, alpha=alpha)
    # the tracks with a hit beyond a paddle's end: the third palette colour mixed half with the background, at
    # 2.4 x the alpha, so each line is lighter than a normal one (run 59: L* 94 against 93; background 99)
    out_col = to_rgba(tuple(0.5 * a + 0.5 * b for a, b in zip(to_rgba(CATEGORICAL[2])[:3], to_rgba(SURFACE)[:3])))
    out_lines = dict(colors=out_col, linewidths=0.4, alpha=min(2.4 * alpha, 0.6))
    # drawn from the bottom up: what is higher is nearer to a camera above the setup
    heights = [z_lo] + [L.z for L in layers] + [z_hi]
    order = 1
    for i, (za, zb) in enumerate(zip(heights[:-1], heights[1:])):
        if n_out:                                                    # under the others in the same height range
            ax.add_collection3d(Line3DCollection(segments(za, zb, beyond), zorder=order, **out_lines))
        ax.add_collection3d(Line3DCollection(segments(za, zb, ~beyond), zorder=order, **lines))
        order += 1
        if i == len(layers):
            break
        L = layers[i]
        col = mc.layer_color(L.index)
        for p in L.paddles:
            ax.add_collection3d(Poly3DCollection(box_faces(p.x, p.y, p.z, p.size_x, p.size_y, p.thickness),
                                                 facecolor=to_rgba(col, 0.16), edgecolor=to_rgba(col, 0.9),
                                                 linewidths=0.6, zorder=order))
            for sign in (1, -1):                                     # the readout at both ends
                off = sign * (0.5 * p.length + 0.5 * readout)
                cx, cy = (p.x + off, p.y) if p.axis == "x" else (p.x, p.y + off)
                sx, sy = (readout, p.width) if p.axis == "x" else (p.width, readout)
                ax.add_collection3d(Poly3DCollection(box_faces(cx, cy, p.z, sx, sy, p.thickness),
                                                     facecolor=to_rgba(MUTED, 0.55), edgecolor=to_rgba(INK2, 0.8),
                                                     linewidths=0.5, zorder=order))
        x, y, z = (T[f"{q}_{L.name}"][ok] for q in ("x", "y", "z"))
        m = np.isfinite(x) & np.isfinite(y) & np.isfinite(z)
        ax.scatter(x[m], y[m], z[m], s=4, color=col, alpha=0.7, linewidths=0, depthshade=False, zorder=order + 1)
        order += 2
    ax.set_xlim(-reach, reach)
    ax.set_ylim(-reach, reach)
    ax.set_zlim(z_lo, z_hi)
    ax.set_box_aspect((2 * reach, 2 * reach, z_hi - z_lo), zoom=1.02)     # true proportions
    for axis, name in ((ax.xaxis, "x"), (ax.yaxis, "y"), (ax.zaxis, "z")):
        axis.set_pane_color(to_rgba(SURFACE, 0.0))
        axis.set_label_text(f"{name} (cm)", color=INK2, fontsize=8)
        axis.set_major_locator(MultipleLocator(10))
    ax.tick_params(labelsize=7, colors=INK2, pad=1)
    ax.view_init(elev=22, azim=-58)
    fig.text(0.04, 0.978, f"All {n} tracks of {c.short}" if n == n_all else
             f"{n} of the {n_all} tracks of {c.short}, drawn at random", ha="left", va="top", fontsize=11, color=INK)
    fig.text(0.04, 0.944, "each line: a track's straight-line fit through its hit points (dots), "
                          + ("the best estimate inside\nthe paddle along it, across it on the paddle's centre line"
                             if s.tracks["points"] == "inside" else
                             "as measured:\nalong the paddle from tA - tB (near an end some lie beyond it), "
                             "across it on the paddle's centre line"),
             ha="left", va="top", fontsize=7.5, color=INK2, linespacing=1.4)
    handles = [Line2D([], [], color=INK2, lw=0.9, alpha=0.8, label="fitted tracks")] + \
        ([Line2D([], [], color=out_col, lw=1.4,
                 label=f"tracks with a measured position beyond a paddle end, by any amount ({n_out})")]
         if n_out else []) + \
        [Line2D([], [], ls="none", marker="o", ms=4, color=mc.layer_color(L.index), label=f"{L.name} layer hit points")
         for L in reversed(layers)] + \
        [Line2D([], [], ls="none", marker="s", ms=6, mfc=to_rgba(MUTED, 0.55), mec=INK2, mew=0.5, label="readout ends")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.03, 0.893), ncol=2, fontsize=7.5, frameon=False,
               columnspacing=1.6, handletextpad=0.6)
    fig.text(0.01, 0.008, c.footer, ha="left", va="bottom", fontsize=6.5, color=MUTED)
    png = os.path.join(c.plots, "tracks_3d.png")
    fig.savefig(png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    c.made.append(png)


def plot_angle(c, key, name, unit_range, step_small, step_large):
    ok = np.isfinite(c.Tr[key])
    vals = c.Tr[key][ok]
    if not len(vals):
        return
    step = step_small if len(vals) >= 200 else step_large
    bins = np.arange(unit_range[0], unit_range[1] + step, step)
    fig, ax = figure()
    if c.toy is not None and len(c.toy["weight_hz"]):
        w = c.toy["weight_hz"]
        k, e = np.histogram(c.toy[key], bins=bins, weights=w)
        scale = len(vals) / k.sum() if k.sum() > 0 else 0
        ax.stairs(k * scale, e, color=mc.EXPECTED_COLOR, lw=1.3,
                  label="toy (cos²θ, every crossing counted), scaled to the data")
    points(ax, vals, bins, label=f"{len(vals)} tracks")
    ax.set_xlim(*unit_range)
    ax.set_ylim(0, None)
    mc.headroom(ax)
    ax.set_xlabel(name)
    ax.set_ylabel(f"tracks per {step:g}°")
    ax.legend(loc="upper right")
    return fig, ax


def plot_zenith(c):
    out = plot_angle(c, "theta_deg", "zenith angle θ (degrees from the vertical)", (0, 90), 5, 5)
    if out:
        fig, ax = out
        from matplotlib.ticker import MultipleLocator
        ax.xaxis.set_minor_locator(MultipleLocator(5))
        ax.set_xlim(0, 75)
        mc.title(ax, f"Zenith angle of the tracks: {c.short}")
        mc.caption(ax, "5° bins. The toy is reconstructed like the data (positions smeared, across a paddle at its "
                       "centre line) but counts every crossing: thresholds near the muon peak favour inclined tracks "
                       "(more plastic, more light), so the data can be wider.")
        c.save(fig, "zenith")


def plot_azimuth(c):
    out = plot_angle(c, "phi_deg", "azimuth φ of the arrival direction (0 = from +x, 90 = from +y)", (0, 360), 5, 5)
    if out:
        fig, ax = out
        ax.set_xticks(range(0, 361, 45))
        mc.title(ax, f"Azimuth of the tracks: {c.short}")
        mc.caption(ax, "5° bins. Spikes at 90° and 270°: two layers whose paddles run the same way give the position "
                       "across them only as the paddle's centre line, so a track through paddles stacked right above "
                       "each other has exactly no step across them.")
        c.save(fig, "azimuth")


def resolution_tof(c):
    """Expected sigma of the time of flight from the paddles' mean-time resolutions."""
    sig = [c.calib["paddles"].get(p.name, {}).get("mean_time_sigma_ns") for p in c.setup.paddles]
    sig = [s for s in sig if s and np.isfinite(s)]
    return math.sqrt(2) * float(np.median(sig)) if sig else float("nan")


def plot_tof(c):
    poor = (c.Tr["flags"] & mc.TRACK_POOR_TIME) != 0
    ok = np.isfinite(c.Tr["tof_ns"]) & np.isfinite(c.Tr["s_cm"]) & ~poor
    d = (c.Tr["tof_ns"] - c.Tr["tof_expected_ns"])[ok]
    if not len(d):
        return
    fig, ax = figure()
    lim = max(4.0, np.percentile(np.abs(d), 98) * 1.3)
    bw = 0.25 if len(d) >= 100 else 0.5
    bins = np.arange(-lim, lim + bw, bw)
    points(ax, d, bins, label=f"{len(d)} tracks (measured)")
    s_exp = resolution_tof(c)
    if np.isfinite(s_exp):            # normalised to the tracks within 2 sigma (0.954 of a Gaussian)
        x = np.linspace(-lim, lim, 400)
        core = (np.abs(d - np.median(d)) < 2 * s_exp).sum() / 0.9545
        ax.plot(x, core * bw * np.exp(-0.5 * ((x - np.median(d)) / s_exp) ** 2) / (s_exp * math.sqrt(2 * math.pi)),
                color=mc.EXPECTED_COLOR, lw=1.3,
                label=f"expectation for β = 1: Gaussian, σ = {mc.to_ps(s_exp):.0f} ps (paddles' resolutions)")
    robust = 1.4826 * np.median(np.abs(d - np.median(d)))
    ax.set_xlabel("measured time of flight - s / c (ns); no layer time offsets applied")
    ax.set_ylabel(f"tracks per {bw:g} ns")
    ax.set_ylim(0, None)
    mc.headroom(ax)
    ax.legend(loc="upper right")
    mc.title(ax, f"Time of flight between the layers: {c.short}")
    n_out = int((np.abs(d) >= lim).sum())
    names = ", ".join(p.name for p in c.setup.paddles if (c.calib["paddles"].get(p.name) or {}).get("timing_poor"))
    mc.caption(ax, f"Median {np.median(d):+.3f} ns, robust σ {mc.to_ps(robust):.0f} ps (1.4826 × the median absolute "
                   f"deviation); median s/c {np.median(c.Tr['tof_expected_ns'][ok]):.3f} ns. s = path between the "
                   "highest and the lowest hit point; the paddles' cable delays are not known, so the median may be "
                   f"off 0. The curve is centred on the median and scaled to the tracks within ±2σ."
                   + (f" {n_out} tracks beyond ±{lim:.1f} ns not shown." if n_out else "")
                   + (f" {int((poor & np.isfinite(c.Tr['tof_ns'])).sum())} tracks through {names} (poor timing, "
                      "L1) left out." if poor.any() else ""))
    c.save(fig, "tof_residual")


def leadscan(c):
    """The Geant4 lead scan of leadscan_compare.py (EXPACS sea-level muons through the lab's lead, tracks built like
    the data's), read once for beta and muon_energy; None without a track at 0 < beta < 1, .sim None without it."""
    if not hasattr(c, "lead_scan"):
        import leadscan_compare as lc
        c.lead_scan = lc.analyse(c.folder, c.setup, c.tinfo, c.calib, c.Tr["beta"], c.Tr["s_cm"])
    return c.lead_scan


def beta_fold(tof, s, w, edges, sigma):
    """Tracks of true flight times tof (ns) on paths s (cm) measured with a Gaussian timing error sigma (ns): the
    sums of w over the measured beta = s / (c T) per bin of edges, below the first edge and above the last, from
    the probabilities of that error (no random draws; T < 0 gives beta < 0)."""
    from scipy.special import ndtr
    back = ndtr(-tof / sigma)                                        # P(T < 0)

    def below(b):                                                    # sum of w x P(measured beta < b)
        if b == 0:
            return float((w * back).sum())
        cut = ndtr((s / (mc.C_CM_PER_NS * b) - tof) / sigma)         # P(T < s / (c b))
        return float((w * (back + 1.0 - cut if b > 0 else back - cut)).sum())

    cdf = np.array([below(b) for b in edges])
    return np.diff(cdf), cdf[0], float(w.sum()) - cdf[-1]


def plot_beta(c):
    """beta = path / (c x time of flight) as measured, over its whole range: shaded where no
    particle going down can be (beta > 1: faster than light; beta < 0: the lower layer first), against the Geant4
    lead scan (EXPACS sea-level muons, tracks built like the data's) measured with the data's time resolution."""
    ok = np.isfinite(c.Tr["beta"]) & np.isfinite(c.Tr["s_cm"])
    b = c.Tr["beta"][ok]
    if not len(b):
        return
    s = c.Tr["s_cm"][ok]
    lo, hi = -1.0, 3.0
    width = 0.05 if len(b) >= 200 else 0.1
    edges = np.arange(lo, hi + width / 2, width)

    def counts(values, weights=None):
        w = np.ones(len(values)) if weights is None else weights
        inside = (values >= lo) & (values < hi)
        k, _ = np.histogram(values[inside], bins=edges, weights=w[inside])
        return k, float(w[values < lo].sum()), float(w[values >= hi].sum())

    k, under, over = counts(b)
    fig, ax = figure(7.4, 4.4)
    ax.axvspan(lo - 4 * width, 0, color=GRID, alpha=0.55, lw=0)
    ax.axvspan(1, hi + 4 * width, color=AXIS, alpha=0.35, lw=0)
    x_under, x_over = lo - 2.5 * width, hi + 2.5 * width
    centres = 0.5 * (edges[1:] + edges[:-1])
    allc = np.concatenate([[under], k, [over]])
    allx = np.concatenate([[x_under], centres, [x_over]])
    down, up = mc.poisson_band(allc)
    m = allc > 0
    ax.errorbar(allx[m], allc[m], yerr=[down[m], up[m]], fmt="o", ms=3.6, color=DATA_COLOR, mec=SURFACE, mew=0.8,
                elinewidth=0.8, capsize=0, label=f"{len(b)} tracks (measured, no layer time offsets)", zorder=4)
    s_exp = resolution_tof(c)
    r = leadscan(c)
    notes = ["no simulation: no lead scan, or no mean-time resolutions in the calibration"]
    if r is not None and r.sim is not None:   # the simulated tracks' flight times with the data's timing error
        sim = r.sim
        scale = len(b) / r.rate                                   # simulated tracks per second -> the data's tracks
        si, su, so = (x * scale for x in beta_fold(sim["tof"], sim["s"], sim["w"], edges, r.sigma))
        ax.stairs(si, edges, color=mc.EXPECTED_COLOR, lw=1.3,
                  label=f"simulation: EXPACS sea-level muons, measured with σ(tof) = {mc.to_ps(r.sigma):.0f} ps")
        for x0, val in ((x_under, su), (x_over, so)):
            ax.plot([x0 - width / 2, x0 + width / 2], [val, val], color=mc.EXPECTED_COLOR, lw=1.3)
        _, sim_back, sim_fast = beta_fold(sim["tof"], sim["s"], sim["w"], np.array([0.0, 1.0]), r.sigma)
        notes = [f"simulation: Geant4 lead scan (leadscan_compare.py), EXPACS sea-level μ⁺ + μ⁻ through the "
                 f"{r.lead:g} cm lead roof + walls, no building; {len(sim['w'])} tracks built like the data's (bars > "
                 f"{r.thr:.2f} MeV, within {r.window:g} ns), each true flight time with a Gaussian error of "
                 f"{mc.to_ps(r.sigma):.0f} ps (bin probabilities, no random draws)",
                 f"scaled to the data's {len(b)} tracks: data / simulation rate = {len(b) / r.span / r.rate:.2f}; "
                 f"β > 1: data {(b > 1).mean():.1%}, simulation {sim_fast / r.rate:.1%}; β < 0: data "
                 f"{(b < 0).mean():.1%}, simulation {sim_back / r.rate:.1%}"]
        if r.nst > 2:
            notes.append("three layers: between the middle and bottom layers the lab has a 20 x 20 x 4 cm Al block "
                         "(and the LYSO panel), the simulation a 1 cm Al target and a Si/YSO stack")
    ax.axvline(1, color=MUTED, lw=0.9)
    ax.axvline(0, color=MUTED, lw=0.9)
    ticks = [-0.5, 0, 0.5, 1, 1.5, 2, 2.5]
    ax.set_xticks(ticks + [x_under, x_over], [f"{t:g}" for t in ticks] + [f"< {lo:g}", f"> {hi:g}"])
    ax.set_xlim(lo - 4 * width, hi + 4 * width)
    ax.set_ylim(0, None)
    mc.headroom(ax, 1.45)
    ytop = ax.get_ylim()[1]
    ax.text(1 + 0.04, ytop * 0.97, "β > 1: faster than light,\nonly the time resolution", fontsize=7, color=INK2,
            va="top")
    ax.text(lo - 3.6 * width, ytop * 0.97, "β < 0: the lower\nlayer first", fontsize=7,
            color=INK2, va="top")
    ax.set_xlabel(f"β = path / (c x time of flight); the outer bins hold the tracks below {lo:g} and above {hi:g}")
    ax.set_ylabel(f"tracks per {width:g}")
    ax.legend(loc="upper right", bbox_to_anchor=(1.0, 0.86))
    n_fast, n_neg = int((b > 1).sum()), int((b < 0).sum())
    mc.title(ax, f"Speed of the tracks: {c.short}",
             f"{n_fast} of {len(b)} tracks ({n_fast / len(b):.0%}) measured at β > 1, {n_neg} below 0:\nthe flight "
             f"({np.median(s) / mc.C_CM_PER_NS:.2f} ns) is only ~{(np.median(s) / mc.C_CM_PER_NS) / s_exp:.0f} x the "
             f"time resolution")
    n_poor = int(((c.Tr["flags"] & mc.TRACK_POOR_TIME) != 0).sum())
    if n_poor:
        notes.append(f"{n_poor} tracks through paddles with poor timing (L1: "
                     + ", ".join(p.name for p in c.setup.paddles
                                 if (c.calib["paddles"].get(p.name) or {}).get("timing_poor"))
                     + ") have no β and are not in the data; the simulation keeps every paddle (an ideal detector)")
    mc.caption(ax, "\n".join(notes))
    c.save(fig, "beta")


def kinetic_energy(beta):
    """Kinetic energy (MeV) of a muon at speed beta (0 < beta < 1): T = m (gamma - 1), gamma = 1 / sqrt(1 - beta^2)."""
    return MUON_MASS * (1.0 / np.sqrt(1.0 - beta * beta) - 1.0)


def effective_area(folder, setup, poor=()):
    """Area x acceptance (cm^2) of the tracks: the toy's expected track rate (Hz, 100 % efficient paddles, tree 'toy'
    of tracks.root) over the toy model's flux through a horizontal plane, I0 x 2 pi / (n + 2) for I0 cos^n(theta).
    tracks / s / A_eff is then a flux through a horizontal surface; it assumes the cos^n angle shape (I0 cancels)
    and corrects no efficiency. poor: paddle names whose tracks are left out of the time of flight (L1 poor
    timing): toy tracks with their highest or lowest point in one of them are left out too. NaN without a toy."""
    tp = os.path.join(folder, mc.TRACKS_FILE)
    if not mc.read_info(tp).get("expected"):
        return float("nan")
    T = mc.read_tree(tp, "toy", ["weight_hz"] + [f"paddle_{L.name}" for L in setup.layers])
    w = T["weight_hz"]
    if len(poor):                   # the paddles at the track's highest and lowest point
        P = np.stack([T[f"paddle_{L.name}"] for L in sorted(setup.layers, key=lambda L: -L.z)], axis=1)
        has, r, idx = P >= 0, np.arange(len(P)), [p.index for p in setup.paddles if p.name in poor]
        hi, lo = np.argmax(has, axis=1), P.shape[1] - 1 - np.argmax(has[:, ::-1], axis=1)
        w = w[~(np.isin(P[r, hi], idx) | np.isin(P[r, lo], idx))]
    rate = float(w.sum())
    flux = float(setup.flux["vertical_intensity"]) * 1e-4 * 2 * math.pi / (float(setup.flux["cos_power"]) + 2)
    return rate / flux if rate > 0 else float("nan")


def plot_muon_energy(c):
    """Energy spectrum from the measured speed against the Geant4 lead scan (leadscan_compare.py, default scan and
    roof): E dJ/dE (cm^-2 s^-1) of the kinetic energy each track at 0 < beta < 1 has as a muon, as measured (no
    time offsets, no efficiencies, nothing else corrected; effective area from the toy), against the simulated
    muons measured the same way (absolute) and the simulation's input spectrum (dashed: EXPACS muons at the primary
    energy); the notes under the plot. muon_energy_dJdE: the
    same as dJ/dE (cm^-2 s^-1 GeV^-1)."""
    import leadscan_compare as lc
    r = leadscan(c)
    if r is None:
        return
    for per_gev, tag in ((False, ""), (True, "_dJdE")):
        lc.plot(c, r, "muon_energy" + tag, f"Muon energy spectrum from the measured speed: {c.short}",
                f"{r.slow} of {r.n_data} tracks ({r.slow / r.n_data:.0%}) measured slower than light get an energy; "
                f"against the Geant4 lead scan ({r.lead:g} cm lead)", per_gev)


def plot_energy_deposit(c):
    """The tracks' signal in each paddle, as measured (ADC): energy deposit x light yield x gain. One plot per layer
    (energy_deposit_<layer>) with every paddle of it; a 9th paddle takes the first colour again, dashed."""
    for layer in c.setup.layers:
        L = layer.name
        vals = {}
        for p in layer.paddles:
            sel = (c.Tr[f"paddle_{L}"] == p.index) & ((c.Tr["flags"] & (mc.TRACK_ADJACENT | mc.TRACK_AMBIGUOUS)) == 0)
            v = c.Tr[f"hgeo_{L}"][sel]
            vals[p.name] = v[np.isfinite(v)]
        allv = np.concatenate(list(vals.values())) if vals else np.zeros(0)
        if not len(allv):
            continue
        fig, ax = figure()
        top = np.percentile(allv, 98) * 1.25
        bins = np.linspace(0, top, 41 if len(allv) >= 400 else 21)
        lines = []
        for k, p in enumerate(layer.paddles):
            v = vals[p.name]
            if not len(v):
                continue
            counts, edges = np.histogram(np.clip(v, 0, top * 0.999), bins=bins)
            ax.stairs(counts, edges, color=PADDLE_COLORS[k % len(PADDLE_COLORS)], lw=1.1,
                      ls="-" if k < len(PADDLE_COLORS) else "--", label=f"{p.name} ({len(v)} tracks)")
            mpv = c.calib["paddles"].get(p.name, {}).get("mip_adc")
            if mpv:
                lines.append(f"{p.name} {mpv:.0f}")
        sim = c.tinfo.get("energy_sim_mpv_mev") if c.has_tracks else None
        note_text = ("Most probable signal (calibration, ADC): " + ", ".join(lines) + "." if lines else "")
        if sim:
            note_text += (" Simulation (known muon values): muons here lose most probably "
                          + ", ".join(f"{k} {v:.2f}" for k, v in sim.items()) + " MeV (energy_deposit_sim.png); "
                          "ADC to MeV needs an energy calibration, e.g. a gamma source.")
        ax.set_xlabel("√(hA × hB) of the track's hit, ADC (as measured, no angle correction)")
        ax.set_ylabel(f"tracks per {bins[1] - bins[0]:.0f} ADC")
        n_over = int((allv >= top).sum())
        note_text += (f" hA, hB = the pulse heights at the paddle's two ends; signal = deposited energy × light yield"
                      f" × gain, each paddle its own scale. Tracks with ADJACENT or AMBIGUOUS hits left out."
                      + (f" The last bin holds the {n_over} tracks above {top:.0f} ADC." if n_over else ""))
        ax.set_ylim(0, None)
        mc.headroom(ax, 1.5)
        ax.legend(loc="upper right", ncol=2 if len(layer.paddles) > 5 else 1)
        mc.title(ax, f"Energy deposit of the tracks, {L} layer, measured signal: {c.short}")
        mc.caption(ax, note_text.strip())
        c.save(fig, f"energy_deposit_{L}")


def energy_simulation(c, seed=4):
    """Energy the toy muons lose in each layer's paddle (MeV): PDG Landau most probable loss and width for
    the path thickness / cos(theta) through plastic, a Moyal-shaped spread. Weighted like the toy."""
    if c.toy is None or not len(c.toy["weight_hz"]):
        return None
    rng = np.random.default_rng(seed)
    out = {}
    cos_t = np.cos(np.radians(c.toy["theta_true_deg"]))
    for layer in c.setup.layers:
        sel = c.toy[f"paddle_{layer.name}"] >= 0
        if not sel.any():
            continue
        thick = np.array([c.setup.paddles[k].thickness for k in c.toy[f"paddle_{layer.name}"][sel]])
        path = thick / cos_t[sel]
        e = mc.sample_moyal(rng, mc.landau_mpv_mev(path), mc.landau_xi_mev(path))
        out[layer.name] = (e, c.toy["weight_hz"][sel])
    return out


def plot_energy_sim(c):
    sim = energy_simulation(c)
    if not sim:
        return
    fig, ax = figure()
    bins = np.linspace(0.5, 2.5, 41)
    mpvs = {}
    for layer in c.setup.layers:
        if layer.name not in sim:
            continue
        e, w = sim[layer.name]
        k, _ = np.histogram(np.clip(e, 0.5, 2.499), bins=bins, weights=w)
        k = k / max(k.sum(), 1e-30)
        ax.stairs(k, bins, color=mc.layer_color(layer.index), lw=1.3, ls=("-", "--", ":")[layer.index % 3],
                  label=f"{layer.name} layer")
        j = int(np.argmax(k))
        mpvs[layer.name] = 0.5 * (bins[j] + bins[j + 1])
    t0 = c.setup.paddles[0].thickness
    ax.set_xlabel("energy lost in the paddle (MeV)")
    ax.set_ylabel("fraction of the tracks per 0.05 MeV")
    ax.set_ylim(0, None)
    mc.headroom(ax, 1.5)
    ax.legend(loc="upper left")
    mc.title(ax, f"Expected energy deposit of muon tracks (simulation): {c.short}")
    mc.caption(ax, f"The toy's tracks through the setup; compare the shape, not the scale, with "
                   f"energy_deposit_<layer>.png; the outer bins hold the tracks beyond 0.5-2.5 MeV. "
                   f"SIMULATION with known muon values: minimum-ionising muons (βγ = 20), PDG Landau formula; "
                   f"a vertical muon in {t0:g} cm of plastic: most probable {mc.landau_mpv_mev(t0):.2f} MeV; "
                   f"paths = thickness / cos θ of the toy's tracks; no light yield, photo-statistics or noise.")
    c.save(fig, "energy_deposit_sim")


def sim_mpv(c):
    """Most probable simulated energy loss per layer (MeV), quoted as text on the data plot."""
    sim = energy_simulation(c)
    if not sim:
        return
    out = {}
    bins = np.linspace(0, 3.0, 121)
    for name, (e, w) in sim.items():
        k, _ = np.histogram(e, bins=bins, weights=w)
        j = int(np.argmax(k))
        out[name] = 0.5 * (bins[j] + bins[j + 1])
    c.tinfo["energy_sim_mpv_mev"] = out


# ---- summary ----

def headline(c):
    lines = [f"L2 muons of the paddle analysis: {c.run}", "=" * (36 + len(c.run)), ""]
    tr = c.Tr
    ok = np.isfinite(tr["theta_deg"])
    exp = c.tinfo.get("expected") or {}
    lines.append(f"Runs      : {c.n_runs}, {c.span_s:.1f} s of data")
    lines.append(f"Tracks    : {c.tinfo['n_tracks']}; zenith mean "
                 f"{np.mean(tr['theta_deg'][ok]) if ok.any() else float('nan'):.1f}°"
                 + (f" (toy {exp['toy_mean_theta_deg']:.1f}°)" if exp else ""))
    lines.append("  by L1 tag: " + ", ".join(f"{name} {int((tr['tag'] == code).sum())}" for code, name, _ in
                                             mc.EVENT_TAGS if (tr["tag"] == code).any()))
    if exp:
        lines.append(f"Expected  : {exp['total_hz'] * c.span_s:.1f} tracks for fully efficient paddles; "
                     f"measured / expected = {exp['ratio']:.2f} ± {exp['ratio_err']:.2f}")
    good = np.isfinite(tr["tof_ns"]) & ((tr["flags"] & mc.TRACK_POOR_TIME) == 0)
    n_poor = int(((tr["flags"] & mc.TRACK_POOR_TIME) != 0).sum())
    if n_poor:
        lines.append(f"Timing    : {n_poor} tracks through paddles with poor timing (L1: "
                     + ", ".join(f"{p.name} {(c.calib['paddles'].get(p.name) or {}).get('timing_note', '')}"
                                 for p in c.setup.paddles if (c.calib["paddles"].get(p.name) or {}).get("timing_poor"))
                     + ") left out of TOF and β")
    if good.any():
        d = (tr["tof_ns"] - tr["tof_expected_ns"])[good]
        lines.append(f"TOF       : measured tof - s/c median {np.median(d):+.2f} ns, robust σ "
                     f"{mc.to_ps(1.4826 * np.median(np.abs(d - np.median(d)))):.0f} ps (expected for β = 1 from "
                     f"the paddles' resolutions: σ {mc.to_ps(resolution_tof(c)):.0f} ps) over a median path of "
                     f"{np.median(tr['s_cm'][good]):.1f} cm; no layer time offsets applied")
        lines.append(f"β         : median {np.nanmedian(tr['beta'][good]):.2f}; "
                     f"{int((tr['beta'][good] >= 1).sum())} of {int(good.sum())} tracks measured at β ≥ 1, "
                     f"{int((tr['beta'][good] < 0).sum())} below 0 (the lower layer first)")
    for r in c.tinfo.get("map_check", []):
        lines.append(f"Map check : {r['layer']} layer {r['axis']} ({r['method']}) by {r['by_layer']} paddle: "
                     f"slope {r['slope']:+.2f} ± {r['slope_err']:.2f} (+1 expected), shift "
                     f"{r['shift_cm']:+.1f} ± {r['shift_err_cm']:.1f} cm -> {r['verdict']}")
    lines.append("")
    lines.append(f"Plots     : {len(c.made)} files in {c.plots}")
    return lines


def write_summary(c):
    parts = headline(c)
    for name in ("tracks_summary.txt",):
        path = os.path.join(c.folder, name)
        if os.path.isfile(path):
            with open(path, encoding="utf-8") as f:
                parts += ["", "", f"---- {name} " + "-" * max(0, 60 - len(name)), "", f.read().rstrip()]
    path = os.path.join(c.folder, "muons_summary.txt")
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(parts) + "\n")
    print("\n".join(headline(c)))
    return path


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", help="L2 muons folder with tracks.root")
    ap.add_argument("--setup", default=None, help="Setup file (default: the one L0 used)")
    args = ap.parse_args()
    run(os.path.realpath(args.folder), args.setup)


def run(folder, setup_path=None):
    """Step 2 of L2 muons for one folder; returns the list of plot files."""
    c = Context(folder, setup_path)
    s = c.setup
    jobs = []
    for i, la in enumerate(s.layers):
        for lb in s.layers[i + 1:]:
            jobs.append((f"{la.name}-{lb.name} pairs", lambda la=la, lb=lb: plot_coincidences(c, la, lb)))
    if len(c.Tr["event"]):
        jobs += [("3D tracks", lambda: plot_tracks_3d(c)), ("zenith", lambda: plot_zenith(c)),
                 ("azimuth", lambda: plot_azimuth(c)), ("time of flight", lambda: plot_tof(c)),
                 ("beta", lambda: plot_beta(c)), ("muon energy", lambda: plot_muon_energy(c)),
                 ("energy (simulation)", lambda: sim_mpv(c)),
                 ("energy deposit", lambda: plot_energy_deposit(c)), ("energy simulation", lambda: plot_energy_sim(c))]
    bar = mc.Progress("Muon plots", len(jobs))
    for name, job in jobs:
        job()
        bar.update(1, name)
    bar.close()
    path = write_summary(c)
    print(f"Saved {len(c.made)} plots in {c.plots} and {path}")
    return c.made


if __name__ == "__main__":
    main()
