#!/usr/bin/env python3
"""
muon_plots.py  -  L2 muons, step 2: the muon plots and summary

Draws the plots of the muon reconstruction (one plot per file, in plots/) and
writes muons_summary.txt (the main numbers, then tracks_summary.txt). Reads
tracks.root (step 1), its mean calibration, and L1's hits of the runs.

Usage:
    python3 muon_plots.py /path/to/run00073/L2/muons
    python3 muon_plots.py /data/data/jiancheng/DAQ_yy_data/combined/run00073-00090_16runs/L2/muons

Plots (plots/<name>.png):
    coincidences_<a>_<b>   tracks per paddle pair, measured and expected (toy)
    track_tdiff            tA - tB of every paddle for the hits of single tracks, against the toy
    tracks_3d              every track in 3D: its fitted line and the hit points it went through, over the
                           paddles (PNG at 300 dpi, and tracks_3d.gif: the view turning once around)
    zenith, azimuth        track angles against the toy expectation
    tof_residual           measured time of flight minus s / c (no time offsets applied)
    beta                   beta of the tracks over its whole range, shaded where no particle going
                           down can be, against the simulation of beta = 1 particles
    energy_deposit         the tracks' signal per paddle as measured (ADC)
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
MAX_3D_TRACKS = 40000      # tracks_3d draws at most this many (a random sample beyond: more only hide each other)


class Context(mc.PlotContext):
    """tracks.root of step 1, its mean calibration, and the runs' L1 hits of single tracks (track_tdiff)."""

    def __init__(self, folder, setup_path=None):
        tp = mc.need_file(folder, mc.TRACKS_FILE, "tracks.py")
        self.tinfo = mc.read_info(tp)
        self.setup = mc.setup_of(folder, setup_path)
        self.Tr = mc.read_tree(tp, "tracks")
        self.has_tracks = True
        self.toy = mc.read_tree(tp, "toy") if self.tinfo.get("expected") else None
        self.Pts = mc.read_tree(tp, "points")
        cal = os.path.join(folder, tk.MEAN_CALIB)
        self.calib = mc.read_json(cal if os.path.isfile(cal) else self.tinfo["calibrations"][0])
        self.einfo = {}
        l1s = self.tinfo.get("l1_folders", [])
        self.n_runs = len(l1s)
        parts, n_single = [], 0
        for l1 in l1s:
            hp = os.path.join(l1, mc.L1_FILE)
            h = mc.read_tree(hp, "hits", ["event", "paddle", "kind", "tdiff_ns"])
            ev = mc.read_tree(hp, "events", ["event", "tag"])
            single = ev["tag"] == mc.TAG_SINGLE
            n_single += int(single.sum())
            row = np.searchsorted(ev["event"], h["event"])
            h["single"] = (h["kind"] == mc.HIT_AB) & single[row]
            parts.append(h)
        self.H = {k: np.concatenate([p[k] for p in parts]) for k in ("paddle", "kind", "tdiff_ns", "single")} \
            if parts else {"paddle": np.zeros(0, int), "kind": np.zeros(0, int), "tdiff_ns": np.zeros(0),
                           "single": np.zeros(0, bool)}
        self.single_ab = self.H["single"]
        self.n_single = n_single
        self.run = self.tinfo["run"]
        self.short = mc.short_run(self.run)
        self.span_s = self.tinfo["span_ns"] * 1e-9
        super().__init__(folder, f"{self.run}  ·  setup {self.setup.name}  ·  {self.span_s:.1f} s  ·  L2 muons")


# ---- track plots ----

def plot_track_tdiff(c):
    """tA - tB of every paddle for the hits of tracks with one paddle per layer (two layers: the events with
    exactly two two-end hits, one in each layer). A plain histogram per paddle, one row per layer, no fit.
    Tracks through two layers cross a paddle mostly where the layers overlap, so the distribution is not the
    flat box of all hits; the simulation (toy muons through the same paddles, true positions turned into
    tA - tB with this run's v, offset and resolution) shows the shape working timing should give."""
    from scipy.special import ndtr
    s, H = c.setup, c.H
    sel = c.single_ab
    layers = [L for L in s.layers if any(p.both_ends for p in L.paddles)]
    if not layers or not sel.any():
        return
    ncol = min(max(sum(p.both_ends for p in L.paddles) for L in layers), 3)   # at most 3 paddles per row
    rows_of = [math.ceil(sum(p.both_ends for p in L.paddles) / ncol) for L in layers]
    nrow = sum(rows_of)
    half = max(p.length / c.calib["paddles"].get(p.name, {}).get("v_eff_cm_per_ns", 15.0)
               + abs(c.calib["paddles"].get(p.name, {}).get("tdiff_offset_ns", 0.0)) for L in layers for p in L.paddles)
    half = math.ceil(half + 2.0)
    width = 0.25
    bins = np.arange(-half, half + width / 2, width)
    fig_h = 2.9 * nrow + 1.5
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.6 * ncol + 0.8, fig_h), sharex=True, sharey=True,
                             squeeze=False)
    fig.subplots_adjust(top=1 - 1.25 / fig_h, hspace=0.32, wspace=0.08)
    for r, L in enumerate(layers):
        paddles = [p for p in L.paddles if p.both_ends]
        r0 = sum(rows_of[:r])
        for k in range(rows_of[r] * ncol):
            row = r0 + k // ncol
            ax = axes[row, k % ncol]
            if k >= len(paddles):
                ax.set_visible(False)
                continue
            p = paddles[k]
            td = H["tdiff_ns"][sel & (H["paddle"] == p.index)]
            cal = c.calib["paddles"].get(p.name, {})
            text = f"{len(td)} hits"
            if str(cal.get("tdiff_status", "")).startswith("fitted"):
                for i, edge in enumerate((cal["tdiff_lo_ns"], cal["tdiff_hi_ns"])):
                    ax.axvline(edge, color=MUTED, lw=0.9, ls="--",
                               label="the paddle's ends (box edges of the calibration)" if i == 0 else None)
                text += f", resolution σ {mc.to_ps(cal['tdiff_sigma_ns']):.0f} ps"
                toy = c.toy
                if toy is not None and f"u_true_{L.name}" in toy and len(td):
                    tsel = (toy[f"paddle_{L.name}"] == p.index) & (toy["multi"] == 0)
                    t0 = -2.0 * toy[f"u_true_{L.name}"][tsel] / cal["v_eff_cm_per_ns"] + cal["tdiff_offset_ns"]
                    w = toy["weight_hz"][tsel]
                    if w.sum() > 0:   # expected per bin: each toy muon's Gaussian of width sigma, integrated
                        cdf = (w[:, None] * ndtr((bins[None, :] - t0[:, None]) / cal["tdiff_sigma_ns"])).sum(0)
                        expect = np.diff(cdf) * len(td) / w.sum()
                        ax.stairs(expect, bins, fill=True, color=mc.EXPECTED_COLOR, alpha=0.10, lw=0)
                        ax.stairs(expect, bins, color=mc.EXPECTED_COLOR, lw=1.3,
                                  label="simulation: cos²θ muons through both layers, 100 % efficient,\n"
                                        + ("this run's v, offset and σ; scaled to the data" if c.n_runs == 1 else
                                           "the runs' mean v, offset and σ; scaled to the data"))
                        shift = np.mean(td) - np.average(t0, weights=w)
                        err = np.std(td) / math.sqrt(len(td))
                        text += (f"\nmean, data - simulation: {shift:+.2f} ± {err:.2f} ns"
                                 f"\n  (= {-0.5 * cal['v_eff_cm_per_ns'] * shift:+.1f} cm along the paddle)")
            points(ax, td, bins, label="data: the paddle's hits in these events")
            out = int((np.abs(td) > half).sum())
            if out:
                text += f"\n{out} beyond ±{half:g} ns"
            note(ax, text, loc="upper right", align="left")
            ax.set_title(f"{p.name} ({L.name} layer)", loc="left", fontsize=8.5, color=INK2)
            if row == nrow - 1:
                ax.set_xlabel("tA - tB (ns)")
            if k % ncol == 0:
                ax.set_ylabel(f"hits per {width:g} ns")
    axes[0, 0].set_ylim(0, None)
    mc.headroom(axes[0, 0], 1.6)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper right", bbox_to_anchor=(0.985, 1 - 0.3 / fig_h), fontsize=7)
    fig.text(0.125, 1 - 0.12 / fig_h, f"Time difference of the two ends in the tracks' hits: {c.short}", ha="left",
             va="top", fontsize=9.5, color=INK)
    fig.text(0.125, 1 - 0.42 / fig_h, f"{c.n_single} events with one two-end hit in each layer (L1 tag single).\n"
             "A track must cross both layers, which overlap only near the paddles'\n"
             "centres, so the hits gather there (all hits: a flat box, tdiff_resolution_<paddle>)", ha="left", va="top",
             fontsize=8, color=INK2)
    c.save(fig, "track_tdiff")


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
    im = ax.imshow(M, cmap=mc.SEQUENTIAL, vmin=0, vmax=max(M.max(), 1), aspect="auto")
    for i in range(len(rows)):
        for j in range(len(cols)):
            dark = M[i, j] > 0.55 * max(M.max(), 1)
            text = f"{M[i, j]:.0f}"
            if np.isfinite(X[i, j]):
                text += f"\nsimulation {X[i, j]:.1f}" + (f"\nratio {M[i, j] / X[i, j]:.2f}" if X[i, j] > 0 else "")
            ax.text(j, i, text, ha="center", va="center", fontsize=7.5, color="#ffffff" if dark else INK)
    ax.set_xticks(range(len(cols)), [p.name for p in cols])
    ax.set_yticks(range(len(rows)), [p.name for p in rows])
    ax.set_xlabel(f"{lb.name} layer")
    ax.set_ylabel(f"{la.name} layer")
    ax.grid(False)
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03)
    cb.set_label("tracks measured", color=INK2)
    cb.outline.set_visible(False)
    flux = c.setup.flux
    mc.title(ax, f"Tracks per paddle pair: {c.short}",
             (f"simulation (known values): muons with I = I0 cos{'²' if flux['cos_power'] == 2 else '^' + format(flux['cos_power'], 'g')}θ, I0 = "
              f"{flux['vertical_intensity']:g} /(m² s sr) (sea level, PDG),\nstraight through the setup's paddles, every "
              f"paddle fully efficient, x the run time; ratio = measured / simulation") if exp else None)
    c.save(fig, f"coincidences_{la.name}_{lb.name}")


def box_faces(cx, cy, cz, sx, sy, sz):
    """The six faces of a box (centre, sizes) for a Poly3DCollection."""
    xs, ys, zs = (cx - sx / 2, cx + sx / 2), (cy - sy / 2, cy + sy / 2), (cz - sz / 2, cz + sz / 2)
    k = [(xs[i], ys[j], zs[m]) for i in (0, 1) for j in (0, 1) for m in (0, 1)]      # index 4i + 2j + m
    return [[k[a] for a in f] for f in ((0, 1, 3, 2), (4, 5, 7, 6), (0, 1, 5, 4), (2, 3, 7, 6), (0, 2, 6, 4),
                                        (1, 3, 7, 5))]


def plot_tracks_3d(c, frames=72, fps=12):
    """Every track in 3D: its fitted straight line and the hit point of each layer it was fitted through
    (the points the track fit used: as measured, as in the hit maps, unless the setup's [tracks] points =
    "inside"), over the paddles and their readout ends. The tracks with a hit beyond a paddle's end (not
    possible for a real muon: the resolution put the hit there) are drawn lighter than the others, in a pale
    colour under them: visible where they run alone, never the eye-catcher.
    tracks_3d.png (300 dpi, for slides) and tracks_3d.gif (the view turning once around the vertical)."""
    from matplotlib import animation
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

    fig = plt.figure(figsize=(7.2, 6.6))
    ax = fig.add_axes([0.0, 0.02, 1.0, 0.88], projection="3d", computed_zorder=False)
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
    fig.text(0.04, 0.975, f"All {n} tracks of {c.short}" if n == n_all else
             f"{n} of the {n_all} tracks of {c.short}, drawn at random", ha="left", va="top", fontsize=11, color=INK)
    fig.text(0.04, 0.937, "each line: a track's straight-line fit through its hit points (dots), "
                          + ("the best estimate inside\nthe paddle along it, across it on the paddle's centre line"
                             if s.tracks["points"] == "inside" else
                             "as measured:\nalong the paddle from tA - tB (near an end some lie beyond it), "
                             "across it on the paddle's centre line"),
             ha="left", va="top", fontsize=7.5, color=INK2, linespacing=1.4)
    handles = [Line2D([], [], color=INK2, lw=0.9, alpha=0.8, label="fitted tracks")] + \
        ([Line2D([], [], color=out_col, lw=1.4, label=f"tracks with a hit beyond a paddle end ({n_out})")]
         if n_out else []) + \
        [Line2D([], [], ls="none", marker="o", ms=4, color=mc.layer_color(L.index), label=f"{L.name} layer hit points")
         for L in reversed(layers)] + \
        [Line2D([], [], ls="none", marker="s", ms=6, mfc=to_rgba(MUTED, 0.55), mec=INK2, mew=0.5, label="readout ends")]
    fig.legend(handles=handles, loc="upper right", bbox_to_anchor=(0.985, 0.875), fontsize=7.5, frameon=False)
    fig.text(0.01, 0.008, c.footer, ha="left", va="bottom", fontsize=6.5, color=MUTED)
    png, gif = (os.path.join(c.plots, f"tracks_3d.{x}") for x in ("png", "gif"))
    fig.savefig(png, dpi=300, bbox_inches="tight")
    anim = animation.FuncAnimation(fig, lambda k: ax.view_init(elev=22, azim=-58 + 360.0 * k / frames),
                                   frames=frames, blit=False)
    anim.save(gif, writer=animation.PillowWriter(fps=fps), dpi=150)
    plt.close(fig)
    c.made += [png, gif]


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
        ax.stairs(k * scale, e, color=mc.EXPECTED_COLOR, lw=1.3, label="toy cosmic muons, scaled to the data")
        ax.stairs(k * scale, e, fill=True, color=mc.EXPECTED_COLOR, alpha=0.10, lw=0)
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
        mc.title(ax, f"Zenith angle of the tracks: {c.short}",
                 "5° bins; the toy is reconstructed like the data\n"
                 "(positions smeared, across a paddle at its centre)")
        c.save(fig, "zenith")


def plot_azimuth(c):
    out = plot_angle(c, "phi_deg", "azimuth φ of the arrival direction (0 = from +x, 90 = from +y)", (0, 360), 5, 5)
    if out:
        fig, ax = out
        ax.set_xticks(range(0, 361, 45))
        mc.title(ax, f"Azimuth of the tracks: {c.short}",
                 "5° bins; the setup's square acceptance favours the diagonals a little (see the simulation)")
        c.save(fig, "azimuth")


def resolution_tof(c):
    """Expected sigma of the time of flight from the paddles' mean-time resolutions."""
    sig = [c.calib["paddles"].get(p.name, {}).get("mean_time_sigma_ns") for p in c.setup.paddles]
    sig = [s for s in sig if s and np.isfinite(s)]
    return math.sqrt(2) * float(np.median(sig)) if sig else float("nan")


def plot_tof(c):
    ok = np.isfinite(c.Tr["tof_ns"]) & np.isfinite(c.Tr["s_cm"])
    d = (c.Tr["tof_ns"] - c.Tr["tof_expected_ns"])[ok]
    if not len(d):
        return
    fig, ax = figure()
    lim = max(4.0, np.percentile(np.abs(d), 98) * 1.3)
    bw = 0.25 if len(d) >= 100 else 0.5
    bins = np.arange(-lim, lim + bw, bw)
    points(ax, np.clip(d, -lim, lim - 1e-6), bins, label=f"{len(d)} tracks (measured)")
    s_exp = resolution_tof(c)
    if np.isfinite(s_exp):
        x = np.linspace(-lim, lim, 400)
        ax.plot(x, len(d) * bw * np.exp(-0.5 * (x / s_exp) ** 2) / (s_exp * math.sqrt(2 * math.pi)),
                color=mc.EXPECTED_COLOR, lw=1.3,
                label=f"simulation: β = 1, smeared by the measured resolution σ = {mc.to_ps(s_exp):.0f} ps")
    robust = 1.4826 * np.median(np.abs(d - np.median(d)))
    note(ax, f"median {np.median(d):+.3f} ns\nrobust σ {mc.to_ps(robust):.0f} ps\n"
             f"median s/c {np.median(c.Tr['tof_expected_ns'][ok]):.3f} ns",
         loc="upper left")
    ax.set_xlabel("measured time of flight - s / c (ns); no layer time offsets applied")
    ax.set_ylabel(f"tracks per {bw:g} ns")
    ax.set_ylim(0, None)
    mc.headroom(ax)
    ax.legend(loc="upper right")
    mc.title(ax, f"Time of flight between the layers: {c.short}",
             "s = path between the two hit points; the paddles' cable delays are not known, so the median may be off 0")
    c.save(fig, "tof_residual")


def plot_beta(c):
    """beta = path / (c x time of flight) as measured, over its whole range: shaded where no
    particle going down can be (beta > 1: faster than light; beta < 0: the lower layer first)."""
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
    if np.isfinite(s_exp):   # simulation: beta = 1 particles on the same paths, measured with this resolution
        rng = np.random.default_rng(3)
        reps = int(max(1, min(400, 20_000_000 // len(s))))    # at most 2e7 samples (16 runs: ~11 GiB with 400)
        ss = np.repeat(s, reps)
        tof = ss / mc.C_CM_PER_NS + rng.normal(0, s_exp, len(ss))
        si, su, so = counts(ss / (mc.C_CM_PER_NS * tof), np.full(len(ss), 1.0 / reps))
        ax.stairs(si, edges, color=mc.EXPECTED_COLOR, lw=1.3,
                  label=f"simulation: β = 1, measured with σ(tof) = {mc.to_ps(s_exp):.0f} ps")
        for x0, val in ((x_under, su), (x_over, so)):
            ax.plot([x0 - width / 2, x0 + width / 2], [val, val], color=mc.EXPECTED_COLOR, lw=1.3)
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
    ax.text(lo - 3.6 * width, ytop * 0.97, "β < 0: lower layer first\n(upward, or resolution)", fontsize=7,
            color=INK2, va="top")
    ax.set_xlabel(f"β = path / (c x time of flight); the outer bins hold the tracks below {lo:g} and above {hi:g}")
    ax.set_ylabel(f"tracks per {width:g}")
    ax.legend(loc="upper right", bbox_to_anchor=(1.0, 0.86))
    n_fast, n_neg = int((b > 1).sum()), int((b < 0).sum())
    mc.title(ax, f"Speed of the tracks: {c.short}",
             f"{n_fast} of {len(b)} tracks ({n_fast / len(b):.0%}) measured at β > 1, {n_neg} below 0: the flight "
             f"({np.median(s) / mc.C_CM_PER_NS:.2f} ns) is only ~{(np.median(s) / mc.C_CM_PER_NS) / s_exp:.0f} x the "
             f"time resolution")
    c.save(fig, "beta")


def plot_energy_deposit(c):
    """The tracks' signal in each paddle, as measured (ADC): energy deposit x light yield x gain."""
    fig, ax = figure()
    vals = {}
    for p in c.setup.paddles[:len(CATEGORICAL)]:
        L = p.layer.name
        sel = (c.Tr[f"paddle_{L}"] == p.index) & ((c.Tr["flags"] & (mc.TRACK_ADJACENT | mc.TRACK_AMBIGUOUS)) == 0)
        v = c.Tr[f"hgeo_{L}"][sel]
        vals[p.name] = v[np.isfinite(v)]
    allv = np.concatenate(list(vals.values())) if vals else np.zeros(0)
    if not len(allv):
        plt.close(fig)
        return
    top = np.percentile(allv, 98) * 1.25
    bins = np.linspace(0, top, 41 if len(allv) >= 400 else 21)
    lines = []
    for k, p in enumerate(c.setup.paddles[:len(CATEGORICAL)]):
        v = vals[p.name]
        if not len(v):
            continue
        stairs(ax, np.clip(v, 0, top * 0.999), bins, CATEGORICAL[k], label=f"{p.name} ({len(v)} tracks)", wash=False)
        mpv = c.calib["paddles"].get(p.name, {}).get("mip_adc")
        if mpv:
            lines.append(f"{p.name}: most probable {mpv:.0f} ADC")
    sim = c.tinfo.get("energy_sim_mpv_mev") if c.has_tracks else None
    if sim:
        lines.append("simulation (known muon values): muons here lose")
        lines.append("most probably " + ", ".join(f"{k} {v:.2f}" for k, v in sim.items()) + " MeV")
        lines.append("(energy_deposit_sim.png); ADC to MeV needs an")
        lines.append("energy calibration, e.g. a gamma source")
    note(ax, "\n".join(lines), loc="upper right")
    ax.set_xlabel("sqrt(hA x hB) of the track's hit, ADC (as measured, no angle correction)")
    ax.set_ylabel("tracks per bin")
    ax.set_ylim(0, None)
    mc.headroom(ax, 1.5)
    ax.legend(loc="upper left")
    mc.title(ax, f"Energy deposit of the tracks, measured signal: {c.short}",
             "signal = deposited energy x light yield x gain: each paddle has its own scale")
    c.save(fig, "energy_deposit")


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
    bins = np.linspace(0, 3.0, 61)
    mpvs = {}
    for layer in c.setup.layers:
        if layer.name not in sim:
            continue
        e, w = sim[layer.name]
        k, _ = np.histogram(np.clip(e, 0, 2.999), bins=bins, weights=w)
        k = k / max(k.sum(), 1e-30)
        ax.stairs(k, bins, color=mc.layer_color(layer.index), lw=1.3, label=f"{layer.name} layer")
        j = int(np.argmax(k))
        mpvs[layer.name] = 0.5 * (bins[j] + bins[j + 1])
    t0 = c.setup.paddles[0].thickness
    note(ax, f"SIMULATION with known muon values:\nminimum-ionising muons (βγ = 20), PDG Landau formula;\n"
             f"a vertical muon in {t0:g} cm of plastic: most probable {mc.landau_mpv_mev(t0):.2f} MeV;\n"
             f"paths = thickness / cos θ of the toy's tracks;\nno light yield, photo-statistics or noise",
         loc="upper right")
    ax.set_xlabel("energy lost in the paddle (MeV)")
    ax.set_ylabel("fraction of the tracks per 0.05 MeV")
    ax.set_ylim(0, None)
    mc.headroom(ax, 1.5)
    ax.legend(loc="upper left")
    mc.title(ax, f"Expected energy deposit of muon tracks (simulation): {c.short}",
             "the toy's tracks through the setup; compare the shape, not the scale, with energy_deposit.png")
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
    good = np.isfinite(tr["tof_ns"])
    if good.any():
        d = (tr["tof_ns"] - tr["tof_expected_ns"])[good]
        lines.append(f"TOF       : measured tof - s/c median {np.median(d):+.2f} ns, robust σ "
                     f"{mc.to_ps(1.4826 * np.median(np.abs(d - np.median(d)))):.0f} ps (simulation of β = 1 with "
                     f"the measured resolution: σ {mc.to_ps(resolution_tof(c)):.0f} ps) over a median path of "
                     f"{np.median(tr['s_cm'][good]):.1f} cm; no layer time offsets applied")
        lines.append(f"β         : median {np.nanmedian(tr['beta'][good]):.2f}; "
                     f"{int((tr['beta'][good] >= 1).sum())} of {int(good.sum())} tracks measured at β ≥ 1, "
                     f"{int((tr['beta'][good] < 0).sum())} below 0 (time resolution)")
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
    jobs.append(("track tA-tB", lambda: plot_track_tdiff(c)))
    if len(c.Tr["event"]):
        jobs += [("3D tracks", lambda: plot_tracks_3d(c)), ("zenith", lambda: plot_zenith(c)),
                 ("azimuth", lambda: plot_azimuth(c)), ("time of flight", lambda: plot_tof(c)),
                 ("beta", lambda: plot_beta(c)), ("energy (simulation)", lambda: sim_mpv(c)),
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
