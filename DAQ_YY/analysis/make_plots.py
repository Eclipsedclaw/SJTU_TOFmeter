#!/usr/bin/env python3
"""
make_plots.py  -  step 5 of the paddle muon analysis

Draws the plots of the analysis (one plot per file, in plots/) and writes
analysis_summary.txt, which starts with the main numbers of the run and then
repeats the summaries of steps 1-4. Reads everything the earlier steps wrote.

Usage:
    python3 make_plots.py                      # asks for the analysis folder
    python3 make_plots.py /path/to/run00056_..._muon

Plots (plots/<name>.png):
    setup_top_view         TOP view of the setup file: paddle names, readout ends with channel ids, the wall
    baseline_noise         baseline noise per channel (median, 68 % and 95 % ranges)
    position_<paddle>      measured position along the paddle; why some lie beyond its ends
    tdiff_vs_ratio_<paddle> ln(hA / hB) against tA - tB, both raw: no calibration at all
    mip_<paddle>           sqrt(hA x hB) with the muon-peak fit
    layer_delay_<a>_<b>    time between two-end hits of two layers, +-1000 ns and a zoom of +-10 ns
    neighbour_times        time between the hits of two paddles side by side in one event: the paddles'
                           own delays, and across a board boundary a check of the board offsets
    resolutions            every paddle's sigma(tA - tB) in ps and relative width of the muon peak (FWHM / MPV)
    event_tags             every event in one class by its layers, every track by its tags (track flags)
    event_types            events by the layers with a two-end hit
    event_quality          selection steps: all events, a paddle at both ends, a track, one
                           paddle per layer or several paddles of one layer
    coincidences_<a>_<b>   events per paddle pair, measured and expected
    rates_vs_time          hit rate per layer and coincidence rate over the run
    hitmap_<layer>         where the tracks cross each layer (top view)
    heatmap_<layer>        TOP view heat map of the tracks' hits: cells = paddle width x position resolution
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

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

import muon_common as mc
from muon_common import INK, INK2, MUTED, GRID, AXIS, SURFACE, CATEGORICAL, FIT_COLOR

DATA_COLOR = INK


class Context:
    """Everything the earlier steps wrote, loaded once."""

    def __init__(self, folder, setup_path=None):
        self.folder = folder
        self.plots = os.path.join(folder, mc.PLOTS_DIR)
        os.makedirs(self.plots, exist_ok=True)
        pp = mc.need_file(folder, mc.PULSES_FILE, "extract_pulses.py")
        ep = mc.need_file(folder, mc.EVENTS_FILE, "build_events.py")
        self.setup = mc.setup_of(folder, setup_path)
        self.pinfo = mc.read_info(pp)
        self.P = mc.read_tree(pp, "pulses")
        self.shapes = mc.read_tree(pp, "shapes")
        f = mc.open_root(pp)
        has_templates = bool(f.Get("templates"))
        f.Close()
        self.templates = mc.read_tree(pp, "templates") if has_templates else None
        self.einfo = mc.read_info(ep)
        self.H = mc.read_tree(ep, "hits")
        self.E = mc.read_tree(ep, "events")
        tp = os.path.join(folder, mc.TRACKS_FILE)
        self.has_tracks = os.path.isfile(tp)
        self.Pts = None
        # the calibration the reconstruction used (maybe another run's), else this folder's
        cal_path = os.path.join(folder, mc.CALIB_FILE)
        if self.has_tracks:
            self.tinfo = mc.read_info(tp)
            self.Tr = mc.read_tree(tp, "tracks")
            self.toy = mc.read_tree(tp, "toy") if self.tinfo.get("expected") else None
            f = mc.open_root(tp)
            has_points = bool(f.Get("points"))
            f.Close()
            self.Pts = mc.read_tree(tp, "points") if has_points else None
            if self.tinfo.get("calibration") and os.path.isfile(self.tinfo["calibration"]):
                cal_path = self.tinfo["calibration"]
        if not os.path.isfile(cal_path):
            mc.need_file(folder, mc.CALIB_FILE, "calibrate.py")
        self.calib = mc.read_json(cal_path)
        self.calib_path = cal_path
        self.run = self.pinfo["run"]
        self.short = mc.short_run(self.run)
        self.span_s = self.pinfo["span_ns"] * 1e-9
        self.footer = f"{self.run}  ·  setup {self.setup.name}  ·  {self.span_s:.1f} s"
        self.made = []

    def save(self, fig, name):
        mc.footer(fig, self.footer)
        path = os.path.join(self.plots, f"{name}.png")
        mc.save_figure(fig, path)
        self.made.append(path)


# ---- drawing helpers ----

def note(ax, text, loc="upper right", align=None):
    x, ha = (0.98, "right") if "right" in loc else (0.02, "left")
    y, va = (0.97, "top") if "upper" in loc else (0.03, "bottom")
    ax.text(x, y, text, transform=ax.transAxes, ha=ha, va=va, fontsize=7, color=INK2, linespacing=1.4,
            multialignment=align or ha, bbox=dict(boxstyle="round,pad=0.45", fc=SURFACE, ec=GRID, lw=0.6), zorder=5)


def stairs(ax, values, bins, color, label=None, weights=None, wash=True, lw=1.1):
    counts, edges = np.histogram(values, bins=bins, weights=weights)
    if wash:
        ax.stairs(counts, edges, fill=True, color=color, alpha=0.10, lw=0)
    ax.stairs(counts, edges, color=color, lw=lw, label=label)
    return counts, edges


def points(ax, values, bins, label="data"):
    """Counts as points with approximate Poisson 68 % error bars; empty bins are not drawn."""
    counts, edges = np.histogram(values, bins=bins)
    centres = 0.5 * (edges[1:] + edges[:-1])
    down, up = mc.poisson_band(counts)
    m = counts > 0
    ax.errorbar(centres[m], counts[m], yerr=[down[m], up[m]], fmt="o", ms=4, color=DATA_COLOR, mec=SURFACE,
                mew=1.0, elinewidth=0.9, capsize=0, label=label, zorder=4)
    return counts, edges


def figure(w=6.4, h=4.2):
    return plt.subplots(figsize=(w, h))


def fmt_err(value, err, digits=2):
    if err is None or not np.isfinite(err):
        return f"{value:.{digits}f}"
    return f"{value:.{digits}f} ± {err:.{digits}f}"


# ---- pulse plots ----

def plot_baseline_noise(c):
    chans = sorted(int(k) for k in c.pinfo["channels"])
    fig, ax = figure(6.4, 0.32 * len(chans) + 1.3)
    y = np.arange(len(chans))[::-1]
    for yi, ch in zip(y, chans):
        r = c.P["baseline_rms"][c.P["channel"] == ch]
        if not len(r):
            continue
        q = np.percentile(r, [2.5, 16, 50, 84, 97.5])
        ax.plot([q[0], q[4]], [yi, yi], color=CATEGORICAL[0], lw=1.0, solid_capstyle="round")
        ax.plot([q[1], q[3]], [yi, yi], color=CATEGORICAL[0], lw=4.0, solid_capstyle="round", alpha=0.45)
        ax.plot(q[2], yi, "o", ms=5, color=CATEGORICAL[0], mec=SURFACE, mew=1.2)
        ax.text(q[4], yi, f"  {q[2]:.1f}", va="center", fontsize=7, color=INK2)
    limit = float(c.pinfo["pulse_settings"]["max_baseline_rms"])
    ax.axvline(limit, color=MUTED, lw=0.9, ls="--")
    ax.set_yticks(y, [f"ch{ch}  {c.setup.channel_label(ch)}" for ch in chans])
    ax.set_xlabel("baseline noise (rms of the baseline samples, ADC)")
    ax.set_xlim(0, None)
    ax.grid(axis="y", visible=False)
    mc.title(ax, f"Baseline noise per waveform: {c.short}",
             f"dot = median, thick = 68 % of the waveforms, thin = 95 %; dashed: NOISY flag ({limit:g} ADC); "
             f"the card alone gives ~2.2 ADC")
    c.save(fig, "baseline_noise")


def fitted_hits(c, p, cal):
    """The paddle's two-end hits, and which of them the calibration's speed fit used."""
    sel = (c.H["paddle"] == p.index) & (c.H["kind"] == mc.HIT_AB)
    cut = cal.get("speed_cut_adc")
    geo = np.sqrt(c.H["hA"][sel] * c.H["hB"][sel])
    used = geo > cut if cut else np.ones(sel.sum(), dtype=bool)
    return sel, used, cut


def plot_tdiff_resolution(c, p):
    """How sigma(tA - tB) is measured, step by step, on the hits and the fit of calibrate.py:
    1. the measured tA - tB with the model's parts: muons evenly along the paddle fill a box with sharp ends at
       lo and hi, the time resolution (a Gaussian of sigma) blurs its edges, plus a small flat background;
    2., 3. each edge zoomed: the model rises from 16 % to 50 % to 84 % of its step at edge - sigma, edge and
       edge + sigma, so sigma is the width of the edge; the same edge drawn with sigma / 2 and 1.5 sigma;
    4. the likelihood of the fit against sigma, the other parameters refitted at each sigma: its minimum is the
       fitted sigma and -2 dlnL = 1 its 68 % error."""
    from matplotlib.gridspec import GridSpec
    from scipy.optimize import minimize
    cal = c.calib["paddles"].get(p.name, {})
    status = str(cal.get("tdiff_status", ""))
    if not status.startswith("fitted"):
        return
    sel, used, cut = fitted_hits(c, p, cal)
    r0, r1 = cal["tdiff_fit_range_ns"]
    td = c.H["tdiff_ns"][sel][used]
    td = td[(td >= r0) & (td <= r1)]
    n = len(td)
    if n < 20:
        return
    lo, hi, sg, bkg = (float(cal[k]) for k in ("tdiff_lo_ns", "tdiff_hi_ns", "tdiff_sigma_ns", "tdiff_background"))

    def model(t, s=sg):
        return mc.box_pdf(t, lo, hi, s, bkg, r0, r1)

    def nll(a, b, s, f):
        if not (r0 <= a < b <= r1) or s < 0.02 or not 0 <= f < 0.9:
            return 1e30
        return -np.sum(np.log(np.maximum(mc.box_pdf(td, a, b, s, f, r0, r1), 1e-300)))

    # 4.: the likelihood against sigma, lo / hi / b refitted at every sigma (only the centre and b with a shared speed)
    shared, half = "shared" in status, 0.5 * (hi - lo)
    err = cal.get("tdiff_sigma_err_ns")
    step = max(err if err and np.isfinite(err) and err > 0 else 0.03 * sg, 0.002)
    grid = sg + np.linspace(-4.5, 4.5, 19) * step
    grid = grid[grid > 0.03]
    prof = []
    for s in grid:
        if shared:
            res = minimize(lambda q: nll(q[0] - half, q[0] + half, s, q[1]), [0.5 * (lo + hi), bkg],
                           method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-6, "maxiter": 4000})
        else:
            res = minimize(lambda q: nll(q[0], q[1], s, q[2]), [lo, hi, bkg], method="Nelder-Mead",
                           options={"xatol": 1e-5, "fatol": 1e-6, "maxiter": 4000})
        prof.append(res.fun)
    prof = np.array(prof)
    d2 = 2 * (prof - min(prof.min(), nll(lo, hi, sg, bkg)))

    def crossing(side):
        idx = np.where(grid < sg)[0][::-1] if side < 0 else np.where(grid > sg)[0]
        for i in idx:
            j = i + 1 if side < 0 else i - 1
            if d2[i] >= 1 > d2[j]:
                return grid[j] + (1 - d2[j]) / (d2[i] - d2[j]) * (grid[i] - grid[j])
        return float("nan")

    s_lo, s_hi = crossing(-1), crossing(+1)

    fig = plt.figure(figsize=(13.4, 9.0))
    gs = GridSpec(2, 3, figure=fig, height_ratios=[1.1, 1], hspace=0.45, wspace=0.27, top=0.855, bottom=0.07,
                  left=0.06, right=0.985)
    ax = fig.add_subplot(gs[0, :])
    ae = [fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])]
    al = fig.add_subplot(gs[1, 2])

    # 1. the whole distribution and the model's parts
    wt = (r1 - r0) / 64
    bins = np.arange(r0, r1 + wt / 2, wt)
    for e in (lo, hi):
        ax.axvspan(e - 3 * sg, e + 3 * sg, color=GRID, alpha=0.6, lw=0)
    t = np.linspace(r0, r1, 1500)
    B, P = n * wt * bkg / (r1 - r0), n * wt * float(model(np.array([0.5 * (lo + hi)]))[0])
    ax.plot([r0, lo, lo, hi, hi, r1], [B, B, P, P, B, B], color=MUTED, lw=1.2, ls="--",
            label="1. muons evenly along the paddle: a box with sharp ends at lo and hi")
    ax.plot(t, n * wt * model(t), color=FIT_COLOR, lw=1.6,
            label=f"2. its edges blurred by the time resolution (Gaussian σ), 3. plus a flat background "
                  f"b = {100 * bkg:.1f} %: the fitted model")
    points(ax, td, bins, label=f"data: {n} two-end hits with √(hA·hB) > {cut:.0f} ADC" if cut else f"data: {n} hits")
    for e, name in ((lo, "left edge: panel 2"), (hi, "right edge: panel 3")):
        ax.text(e, P * 1.1, name, ha="center", va="bottom", fontsize=7.5, color=INK2)
    ax.set_xlim(r0, r1)
    ax.set_ylim(0, P * 1.62)
    ax.set_xlabel("tA - tB (ns)")
    ax.set_ylabel(f"hits per {wt:.3g} ns")
    ax.legend(loc="upper left", fontsize=7.5)
    v_txt = f"v = 2L/(hi - lo) = {2 * p.length / (hi - lo):.1f} cm/ns, offset = (lo + hi)/2 = {0.5 * (lo + hi):+.3f} ns"
    note(ax, f"unbinned likelihood fit of every hit (no bins), free: lo, hi, σ, b\n"
             f"lo = {lo:+.3f} ns, hi = {hi:+.3f} ns (the paddle's ends): {v_txt}\n"
             f"σ = {fmt_err(mc.to_ps(sg), mc.to_ps(cal.get('tdiff_sigma_err_ns')), 0)} ps: "
             "the time resolution of tA - tB",
         loc="upper right", align="left")
    ax.set_title("1. The measured tA - tB and the model fitted to it", loc="left", fontsize=9, color=INK)

    # 2., 3. the edges: sigma is their width
    we = max(0.02, round(sg / 4, 2))
    if n * we / (hi - lo) < 15:
        we = min(sg, 15 * (hi - lo) / n)
    for k, (axe, e, sign) in enumerate(zip(ae, (lo, hi), (+1, -1))):
        be = np.arange(e - 4.5 * sg, e + 4.5 * sg + we / 2, we)
        tt = np.linspace(be[0], be[-1], 600)
        Be, Pe = n * we * bkg / (r1 - r0), n * we * float(model(np.array([0.5 * (lo + hi)]))[0])
        for f_s, ls in ((0.5, ":"), (1.5, "-.")):
            axe.plot(tt, n * we * model(tt, sg * f_s), color=AXIS, lw=1.1, ls=ls,
                     label=f"the same edge with {'σ / 2: too sharp' if f_s < 1 else '1.5 σ: too soft'}")
        axe.plot(tt, n * we * model(tt), color=FIT_COLOR, lw=1.7, label=f"fit: σ = {mc.to_ps(sg):.0f} ps")
        points(axe, td, be, label="data")
        xs = np.array([e - sg, e, e + sg])
        for x in xs:
            axe.axvline(x, color=MUTED, lw=0.7, ls=":")
        for f_l, name in ((0.1587, "16 %"), (0.5, "50 %"), (0.8413, "84 %")):
            yl = Be + f_l * (Pe - Be)
            axe.axhline(yl, color=MUTED, lw=0.7, ls=":")
            axe.text(be[0] if sign > 0 else be[-1], yl, f" {name} ", ha="left" if sign > 0 else "right",
                     va="bottom", fontsize=7, color=INK2)   # on the side where the model is near zero
        axe.plot(xs, n * we * model(xs), "o", ms=6, color=FIT_COLOR, mec=SURFACE, mew=1.2, zorder=6)
        ya = Be + 0.5 * (Pe - Be)
        axe.annotate("", xy=(e + sign * sg, ya), xytext=(e, ya),
                     arrowprops=dict(arrowstyle="<->", color=INK, lw=1.1, shrinkA=0, shrinkB=0))
        axe.text(e + 0.5 * sign * sg, ya - 0.03 * Pe, "σ", ha="center", va="top", fontsize=10, color=INK)
        axe.set_xlim(be[0], be[-1])
        axe.set_ylim(0, Pe * 1.5)
        axe.set_xlabel("tA - tB (ns)")
        axe.set_ylabel(f"hits per {we:.2g} ns")
        axe.legend(loc="upper left" if sign > 0 else "upper right", fontsize=6.5)
        end = "lo" if sign > 0 else "hi"
        axe.set_title(f"{k + 2}. {'Left' if sign > 0 else 'Right'} edge: {'16' if sign > 0 else '84'} % at {end} - σ, "
                      f"50 % at {end}, {'84' if sign > 0 else '16'} % at {end} + σ", loc="left", fontsize=8.5,
                      color=INK)

    # 4. the likelihood against sigma
    al.plot(mc.PS_PER_NS * grid, d2, "o-", ms=3.5, lw=1.1, color=CATEGORICAL[0], mec=SURFACE, mew=0.6)
    al.axhline(1, color=MUTED, lw=0.8, ls="--")
    al.axvline(mc.to_ps(sg), color=FIT_COLOR, lw=1.1)
    for x in (s_lo, s_hi):
        if np.isfinite(x):
            al.axvline(mc.to_ps(x), color=FIT_COLOR, lw=0.8, ls=":")
    al.set_ylim(0, max(4.0, min(float(np.nanmax(d2)), 25.0)) * 1.08)
    al.set_xlabel("σ tried (ps)")
    al.set_ylabel("-2 Δln L (lo, hi, b refitted at each σ)")
    note(al, f"best σ = {mc.to_ps(sg):.0f} ps\n68 %: {mc.to_ps(s_lo):.0f} … {mc.to_ps(s_hi):.0f} ps\n"
             "(where -2 Δln L = 1, dashed)",
         loc="upper right", align="left")
    al.set_title("4. The fit: how well each σ describes every hit", loc="left", fontsize=8.5, color=INK)

    fig.text(0.06, 0.985, f"How the time resolution of {p.name} is measured: {c.short}", ha="left", va="top",
             fontsize=10.5, color=INK)
    fig.text(0.06, 0.955, "Muons cross a paddle evenly along it, so tA - tB fills a box between the two ends; the time "
             "resolution blurs the box's edges, and how much is σ.\nModel for each hit: f(t) = (1 - b) · [Φ((t - lo)/σ) "
             "- Φ((t - hi)/σ)] / (hi - lo) + b / (range), Φ = the Gaussian's integral; lo, hi, σ, b are chosen to "
             "make the observed hits most likely.", ha="left", va="top", fontsize=8.2, color=INK2)
    c.save(fig, f"tdiff_resolution_{p.name}")


def plot_tdiff_vs_ratio(c, p):
    """Light sharing against timing with no calibration at all: ln(hA / hB) against tA - tB of
    every two-end hit. If the light fades along the paddle, the end nearer the hit sees more
    light and sees it earlier, so the two raw measurements must follow each other."""
    from matplotlib.colors import LogNorm
    from scipy.stats import spearmanr
    sel = (c.H["paddle"] == p.index) & (c.H["kind"] == mc.HIT_AB) & (c.H["hA"] > 0) & (c.H["hB"] > 0)
    td = c.H["tdiff_ns"][sel]
    lr = np.log(c.H["hA"][sel] / c.H["hB"][sel])
    if len(td) < 20:
        return
    fig, ax = figure(6.8, 4.8)
    xr = np.percentile(td, [0.3, 99.7]) + np.array([-0.5, 0.5])
    yr = np.percentile(lr, [0.3, 99.7]) + np.array([-0.3, 0.3])
    nb = int(np.clip(math.sqrt(len(td)) / 2, 20, 70))
    H2, xe, ye = np.histogram2d(td, lr, bins=[np.linspace(*xr, nb + 1), np.linspace(*yr, nb + 1)])
    im = ax.pcolormesh(xe, ye, np.where(H2 > 0, H2, np.nan).T, cmap=mc.SEQUENTIAL,
                       norm=LogNorm(vmin=1, vmax=max(H2.max(), 2)), shading="flat", rasterized=True)
    cb = fig.colorbar(im, ax=ax, fraction=0.045, pad=0.12)
    cb.set_label("hits per cell", color=INK2)
    cb.outline.set_visible(False)
    # profile: median ln(hA/hB) in slices of tA - tB
    pe = np.linspace(*xr, 25)
    px, py, pyerr = [], [], []
    for a, b in zip(pe[:-1], pe[1:]):
        s = (td >= a) & (td < b)
        if s.sum() >= 20:
            med = np.median(lr[s])
            px.append(0.5 * (a + b))
            py.append(med)
            pyerr.append(1.2533 * 1.4826 * np.median(np.abs(lr[s] - med)) / math.sqrt(s.sum()))
    ax.errorbar(px, py, yerr=pyerr, fmt="o", ms=4, color=INK, mec=SURFACE, mew=1.0, elinewidth=0.9, capsize=0,
                label="median in slices of tA - tB", zorder=4)
    rho = spearmanr(td, lr)[0]
    r = np.corrcoef(td, lr)[0, 1]
    note(ax, f"{len(td)} two-end hits\nrank correlation ρ = {rho:+.3f}\nlinear correlation r = {r:+.3f}\n"
             f"(no calibration used)", loc="upper right")
    ax.set_xlim(*xr)
    ax.set_ylim(*yr)
    ax.grid(False)
    sec = ax.secondary_yaxis("right", functions=(np.exp, lambda q: np.log(np.maximum(q, 1e-9))))
    ticks = [t for t in (0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20) if yr[0] <= math.log(t) <= yr[1]]
    sec.set_yticks(ticks, [f"{t:g}" for t in ticks])
    sec.set_ylabel("hA / hB", color=INK2)
    ax.set_xlabel("tA - tB (ns), as measured")
    ax.set_ylabel("ln(hA / hB), as measured")
    ax.legend(loc="lower left")
    mc.title(ax, f"Light sharing against timing, {p.name}: {c.short}",
             "a hit nearer end A gives A more light (up) and gives it earlier (left): both raw measurements see the position")
    c.save(fig, f"tdiff_vs_ratio_{p.name}")


def plot_mip(c, p):
    """sqrt(hA hB) of all two-end hits and of the tracks' hits (as measured), with the
    fit the calibration made, every histogram as a fraction of its hits."""
    sel = (c.H["paddle"] == p.index) & (c.H["kind"] == mc.HIT_AB)
    geo_all = np.sqrt(c.H["hA"][sel] * c.H["hB"][sel])
    cal = c.calib["paddles"].get(p.name, {})
    if not len(geo_all):
        return
    geo_mu = np.zeros(0)
    if c.has_tracks:
        L = p.layer.name
        tsel = (c.Tr[f"paddle_{L}"] == p.index) & ((c.Tr["flags"] & (mc.TRACK_ADJACENT | mc.TRACK_AMBIGUOUS)) == 0)
        geo_mu = c.Tr[f"hgeo_{L}"][tsel]
        geo_mu = geo_mu[np.isfinite(geo_mu)]
    fig, ax = figure()
    top = np.percentile(geo_all, 99) * 1.2
    bins = np.linspace(0, top, 50 if len(geo_mu) >= 200 or not len(geo_mu) else 30)
    width = bins[1] - bins[0]
    ax.stairs(np.histogram(np.clip(geo_all, 0, top * 0.999), bins=bins)[0] / len(geo_all), bins,
              color=AXIS, lw=1.2, label=f"all two-end hits ({len(geo_all)}): also electrons, gammas, noise")
    fitted_on = cal.get("mip_sample", "all")
    if len(geo_mu):
        stairs(ax, np.clip(geo_mu, 0, top * 0.999), bins, CATEGORICAL[0], weights=np.full(len(geo_mu), 1 / len(geo_mu)),
               label=f"hits of tracks (two layers), as measured ({len(geo_mu)})")
    if cal.get("mip_status") == "fitted":
        lo, hi = cal["mip_fit_range_adc"]
        x = np.linspace(lo, hi, 400)
        norm = mc.moyal_cdf(hi, cal["mip_adc"], cal["mip_width_adc"]) - mc.moyal_cdf(lo, cal["mip_adc"], cal["mip_width_adc"])
        n_ref = len(geo_mu) if fitted_on == "muons" and len(geo_mu) else len(geo_all)
        ax.plot(x, cal["mip_n"] / n_ref * width * mc.moyal_pdf(x, cal["mip_adc"], cal["mip_width_adc"]) / norm,
                color=FIT_COLOR, lw=1.3,
                label=f"Moyal (Landau-like) fit to the {'tracks' if fitted_on == 'muons' else 'two-end hits'}, "
                      f"{lo:.0f}-{hi:.0f} ADC")
        note(ax, f"most probable signal (MPV) = {fmt_err(cal['mip_adc'], cal.get('mip_err_adc'), 0)} ADC\n"
                 f"width = {cal['mip_width_adc']:.0f} ADC\nfrom: {'the tracks' if fitted_on == 'muons' else 'all two-end hits'}",
             loc="upper left")
    ax.set_xlabel("sqrt(hA x hB), ADC (does not depend on where the paddle was crossed)")
    ax.set_ylabel("fraction of the hits per bin")
    ax.set_ylim(0, None)
    mc.headroom(ax, 1.45)
    ax.legend(loc="upper right")
    mc.title(ax, f"Signal of the paddle, {p.name}: {c.short}")
    c.save(fig, f"mip_{p.name}")


def plot_position(c, p):
    """Measured position along the paddle (from tA - tB): why some lie beyond the ends."""
    cal = c.calib["paddles"].get(p.name, {})
    if not str(cal.get("tdiff_status", "")).startswith("fitted"):
        return
    sel, used, cut = fitted_hits(c, p, cal)
    v, off, sig = cal["v_eff_cm_per_ns"], cal["tdiff_offset_ns"], cal["tdiff_sigma_ns"]
    u = -0.5 * v * (c.H["tdiff_ns"][sel][used] - off)
    s_u = 0.5 * v * sig
    half = 0.5 * p.length
    r0, r1 = cal["tdiff_fit_range_ns"]
    umax = 0.5 * v * max(abs(r0), abs(r1))
    fig, ax = figure()
    bins = np.linspace(-umax, umax, int(np.clip(len(u) / 40, 30, 90)) + 1)
    width = bins[1] - bins[0]
    stairs(ax, u, bins, CATEGORICAL[0], label=f"{len(u)} two-end hits" + (" (fitted)" if cut else ""))
    # the fitted model, an even spread over the paddle smeared by the resolution, in cm
    uu = np.linspace(-umax, umax, 800)
    tt = off - 2 * uu / v
    pdf_t = mc.box_pdf(tt, cal["tdiff_lo_ns"], cal["tdiff_hi_ns"], sig, cal["tdiff_background"], r0, r1)
    ax.plot(uu, len(u) * width * pdf_t * 2 / v, color=FIT_COLOR, lw=1.3,
            label=f"even along it, smeared by σ = {s_u:.1f} cm")
    for sgn in (-1, 1):
        ax.axvspan(sgn * half, sgn * umax, color=GRID, alpha=0.5, lw=0)
        ax.axvline(sgn * half, color=MUTED, lw=0.9, ls="--")
    # fractions beyond the ends: data, and the smearing alone (the fit without its flat part)
    grid = np.linspace(r0, r1, 20001)
    dens = mc.box_pdf(grid, cal["tdiff_lo_ns"], cal["tdiff_hi_ns"], sig, 0.0, r0, r1)
    ug = -0.5 * v * (grid - off)
    step = grid[1] - grid[0]
    exp_out = float(np.sum(dens[np.abs(ug) > half]) * step)
    exp_far = float(np.sum(dens[np.abs(ug) > half + 3 * s_u]) * step)
    out = float(np.mean(np.abs(u) > half))
    far = float(np.mean(np.abs(u) > half + 3 * s_u))
    note(ax, f"beyond the ends: {out:.1%}\n  smearing alone: {exp_out:.1%}\n"
             f"beyond the ends + 3σ: {far:.2%}\n  smearing alone: {exp_far:.3%}", loc="upper left")
    ax.set_xlim(-umax, umax)
    ax.set_ylim(0, None)
    mc.headroom(ax, 1.6)
    ax.set_xlabel(f"measured position along the paddle u (cm, + towards the A end at {p.a_end})")
    ax.set_ylabel("hits per bin")
    ax.legend(loc="upper right")
    mc.title(ax, f"Measured position along {p.name}: {c.short}",
             "grey: beyond the paddle's ends, reached only through the time resolution; tracks use "
             + ("the best estimate inside the paddle" if c.setup.tracks["points"] == "inside" else
                "these positions as they are"))
    c.save(fig, f"position_{p.name}")


def event_quality(c):
    """Selection steps of the events, each with its count: [(label, count, kind)]; kind
    'step' for the chain, 'clean' / 'several' for the split of the tracks."""
    E, s = c.E, c.setup
    names = [layer.name for layer in s.layers]
    n_ab = sum(E[f"n_ab_{nm}"].astype(np.int64) for nm in names)
    rows = [("all events", len(E["event"]), "step"),
            ("a paddle seen at both ends", int((n_ab >= 1).sum()), "step")]
    multi = E["n_layers_ab"] >= 2
    both = " and ".join(names) if len(names) == 2 else "two layers or more"
    rows.append((f"both ends in the {both} layers (a track)" if len(names) == 2 else
                 f"both ends in {both} (a track)", int(multi.sum()), "step"))
    if len(names) > 2:
        rows.append(("... in every layer", int((E["n_layers_ab"] == len(names)).sum()), "step"))
    one = multi.copy()
    for nm in names:
        one &= E[f"n_ab_{nm}"] <= 1
    flags = np.zeros(len(E["event"]), dtype=np.int64)
    if c.has_tracks and len(c.Tr["event"]):
        flags[c.Tr["event"]] = c.Tr["flags"]
    inside = one & ((flags & mc.TRACK_OUTSIDE) == 0)
    adjacent = multi & ~one & ((flags & mc.TRACK_AMBIGUOUS) == 0)
    apart = multi & ~one & ((flags & mc.TRACK_AMBIGUOUS) != 0)
    rows += [("one paddle per layer", int(one.sum()), "clean"),
             ("one paddle per layer, every hit < 3σ beyond its paddle", int(inside.sum()), "clean"),
             ("several paddles of one layer, side by side", int(adjacent.sum()), "several"),
             ("several paddles of one layer, not side by side", int(apart.sum()), "several")]
    return rows


def record_chain(c):
    """From the DAQ's records to the events: records (one per channel that crossed its threshold), trigger time
    tags (records of one board in the same 2 ns tick share one: the DAQ's trigger count), pulses used, hits."""
    P = c.P
    tags = sum(len(np.unique(P["ttt"][P["board"] == b])) for b in np.unique(P["board"]))
    return {"records": len(P["ttt"]), "tags": int(tags), "pulses": int(((P["flags"] & mc.REJECT_MASK) == 0).sum()),
            "hits": len(c.H["kind"]), "events": len(c.E["event"])}


def plot_event_quality(c):
    rows = event_quality(c)
    n_all = max(rows[0][1], 1)
    ch = record_chain(c)
    fig, ax = figure(7.2, 0.42 * len(rows) + 1.5)
    y = np.arange(len(rows))[::-1]
    colors = {"step": CATEGORICAL[0], "clean": CATEGORICAL[2], "several": CATEGORICAL[1]}
    for yi, (label, n, kind) in zip(y, rows):
        ax.barh(yi, max(n, 0.5), height=0.6, color=colors[kind], edgecolor=SURFACE, lw=1.0)
        ax.text(max(n, 0.5), yi, f"  {n}  ({100 * n / n_all:.3g} %)", va="center", fontsize=7, color=INK2)
    ax.set_yticks(y, [("    " if kind != "step" else "") + label for label, n, kind in rows])
    ax.set_xscale("log")
    ax.set_xlim(0.4, n_all * 12)
    ax.set_xlabel("events (log scale); in brackets: % of all events")
    ax.grid(axis="y", visible=False)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=colors["step"], label="selection steps, each inside the one above"),
                       Patch(color=colors["clean"], label="tracks: one paddle per layer"),
                       Patch(color=colors["several"], label="tracks: several paddles of one layer")],
              loc="lower right")
    mc.title(ax, f"Event quality: {c.short}",
             f"DAQ: {ch['records']} records, {ch['tags']} triggers (records in one 2 ns tick count once)\n"
             f"→ {ch['pulses']} pulses used → {ch['hits']} hits → {n_all} events (hits within "
             f"{c.setup.events['window_ns']:g} ns)\nmost events have one end of one paddle only")
    c.save(fig, "event_quality")


# ---- event plots ----

def plot_layer_delay(c, la, lb):
    ab = c.H["kind"] == mc.HIT_AB
    t1 = np.sort(c.H["t_ns"][ab & (c.H["layer"] == la.index)])
    t2 = np.sort(c.H["t_ns"][ab & (c.H["layer"] == lb.index)])
    if not len(t1) or not len(t2):
        return
    span = 1000.0
    lo = np.searchsorted(t2, t1 - span, "left")
    hi = np.searchsorted(t2, t1 + span, "right")
    dts = np.concatenate([t2[l:h] - t for t, l, h in zip(t1, lo, hi)]) if len(t1) else np.zeros(0)
    window = float(c.setup.events["window_ns"])
    fig = plt.figure(figsize=(11.6, 4.4))
    from matplotlib.gridspec import GridSpec
    gs = GridSpec(1, 2, figure=fig, wspace=0.22, top=0.84)
    ax, az = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    width = 4.0
    bins = np.arange(-span, span + width, width)
    stairs(ax, dts, bins, CATEGORICAL[0], label=f"{len(dts)} pairs of two-end hits")
    chance = len(t1) * len(t2) * width * 1e-9 / c.span_s
    if chance >= 0.05:
        ax.axhline(chance, color=FIT_COLOR, lw=1.2, label=f"chance level: N1 N2 x bin / T = {chance:.2g} per bin")
    else:
        note(ax, f"chance level N1 N2 x bin / T = {chance:.1e} per bin:\nbelow the axis, no chance pairs expected",
             loc="upper left")
    for w in (-window, window):
        ax.axvline(w, color=MUTED, lw=0.8, ls="--")
    ax.set_yscale("log")
    ax.set_ylim(min(chance, 0.5) * 0.3 if chance >= 0.05 else 0.5, None)
    mc.headroom(ax, log=True)
    ax.set_xlabel(f"t({lb.name}) - t({la.name}) of two-end hits (ns)")
    ax.set_ylabel(f"pairs per {width:g} ns")
    ax.legend(loc="upper right")
    ax.set_title(f"±{span:g} ns; dashed: the event window ±{window:g} ns", loc="left", fontsize=8, color=INK2)
    # zoom on the peak
    near = dts[np.abs(dts) < 10]
    zw = 0.2 if len(near) >= 300 else 0.5
    zb = np.arange(-10, 10 + zw, zw)
    stairs(az, near, zb, CATEGORICAL[0], label=f"{len(near)} pairs within ±10 ns")
    if len(near):
        med = np.median(near)
        rob = 1.4826 * np.median(np.abs(near - med))
        dz = abs(np.mean([p.z for p in la.paddles]) - np.mean([p.z for p in lb.paddles]))
        az.axvline(dz / mc.C_CM_PER_NS, color=FIT_COLOR, lw=1.1, ls="--",
                   label=f"light over the {dz:g} cm between the layers: {dz / mc.C_CM_PER_NS:.2f} ns")
        note(az, f"median {med:+.2f} ns\nrobust σ {mc.to_ps(rob):.0f} ps\n"
                 "(mean times (tA + tB)/2,\nno offsets, no path)",
             loc="upper left")
    az.set_xlim(-10, 10)
    az.set_ylim(0, None)
    mc.headroom(az, 1.35)
    az.set_xlabel(f"t({lb.name}) - t({la.name}) of two-end hits (ns)")
    az.set_ylabel(f"pairs per {zw:g} ns")
    az.legend(loc="upper right")
    az.set_title("zoom: the peak of particles crossing both layers", loc="left", fontsize=8, color=INK2)
    fig.text(0.125, 0.975, f"Time between the {la.name} and {lb.name} layers: {c.short}", ha="left", va="top",
             fontsize=9.5, color=INK)
    fig.text(0.125, 0.935, "every pair of two-end hits in the two layers; particles crossing both make the peak",
             ha="left", va="top", fontsize=8, color=INK2)
    c.save(fig, f"layer_delay_{la.name}_{lb.name}")


def plot_neighbour_times(c):
    """Median t(second) - t(first) of the hits of one event in two paddles side by side (calibrate.py):
    the paddles' own delay differences; across a board boundary, a check of the board offsets."""
    rows = (c.calib.get("neighbours") or {}).get("pairs") or []
    if not rows:
        return
    fig, ax = figure(7.8, 4.6)
    xs, labels, x, last = [], [], 0.0, None
    for r in rows:
        if last is not None and r["layer"] != last:
            ax.axvline(x + 0.25, color=AXIS, lw=0.8, ls="--")
            x += 0.5
        if r["layer"] != last:
            ax.text(x, 1.0, f"{r['layer']} layer", transform=ax.get_xaxis_transform(), ha="left", va="bottom",
                    fontsize=8, color=INK2)
        xs.append(x)
        labels.append(f"{r['p']}\n{r['q']}\n({r['n']})")
        last = r["layer"]
        x += 1.0
    xs = np.array(xs)
    med = np.array([r["median_ns"] for r in rows])
    err = np.array([r["median_err_ns"] for r in rows])
    cross = np.array([r["cross_board"] for r in rows])
    spread = (c.calib.get("neighbours") or {}).get("same_board_spread_ns", float("nan"))
    if np.isfinite(spread) and (~cross).any():
        centre = float(np.mean(med[~cross]))
        ax.axhspan(centre - spread, centre + spread, color=GRID, alpha=0.7, lw=0,
                   label=f"same-board pairs: mean ± spread ({spread:.2f} ns), the paddles' own delays")
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.errorbar(xs[~cross], med[~cross], yerr=err[~cross], fmt="o", ms=4.5, color=DATA_COLOR, mec=SURFACE, mew=0.8,
                elinewidth=0.9, capsize=0, label="paddles on the same board", zorder=4)
    subtracted = any(abs(r["offsets_subtracted_ns"]) > 0 for r in rows if r["cross_board"])
    if cross.any():
        ax.errorbar(xs[cross], med[cross], yerr=err[cross], fmt="D", ms=5, color=CATEGORICAL[1], mec=SURFACE,
                    mew=0.8, elinewidth=0.9, capsize=0, zorder=5,
                    label="on two boards " + ("(board offsets subtracted)" if subtracted
                                              else "(no board offsets in the setup)"))
    lo = float(np.nanmin(med - err)) if len(med) else -1.0
    hi = float(np.nanmax(med + err)) if len(med) else 1.0
    pad = max(0.3, 0.25 * (hi - lo))
    ax.set_ylim(lo - pad, hi + 2.2 * pad)
    for xi, r in zip(xs, rows):
        if r["cross_board"]:
            b = "|".join("+".join(str(v) for v in r[k]) for k in ("boards_p", "boards_q"))
            raw = (f"\nwithout offsets\n{r['median_ns'] + r['offsets_subtracted_ns']:+.2f} ns"
                   if r["offsets_subtracted_ns"] else "")
            ax.annotate(f"boards {b}{raw}",
                        (xi, r["median_ns"] + r["median_err_ns"]), xytext=(0, 8), textcoords="offset points",
                        ha="center", va="bottom", fontsize=6.5, color=INK2)
    ax.set_xticks(xs, labels, fontsize=7)
    ax.set_xlim(xs.min() - 0.7, xs.max() + 0.7)
    ax.set_xlabel("neighbouring paddles: first, second (events with a two-end hit in both)")
    ax.set_ylabel("median t(second) − t(first) (ns)")
    ax.legend(loc="upper right", fontsize=7)
    mc.title(ax, f"Neighbouring paddles: time between their hits: {c.short}",
             "same height, so one particle gives the same time at any speed: the paddles' delays; "
             "across boards a check of the board offsets")
    c.save(fig, "neighbour_times")


def plot_track_tdiff(c):
    """tA - tB of every paddle for the hits of tracks with one paddle per layer (two layers: the events with
    exactly two two-end hits, one in each layer). A plain histogram per paddle, one row per layer, no fit.
    Tracks through two layers cross a paddle mostly where the layers overlap, so the distribution is not the
    flat box of all hits; the simulation (toy muons through the same paddles, true positions turned into
    tA - tB with this run's v, offset and resolution) shows the shape working timing should give."""
    from scipy.special import ndtr
    s, E, H = c.setup, c.E, c.H
    one = E["n_layers_ab"] >= 2
    for layer in s.layers:
        one &= E[f"n_ab_{layer.name}"] <= 1
    sel = (H["kind"] == mc.HIT_AB) & one[H["event"]]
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
                                        "this run's v, offset and σ; scaled to the data")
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
    fig.text(0.125, 1 - 0.42 / fig_h, f"{int(one.sum())} events with one two-end hit in each layer (2 hits).\n"
             "A track must cross both layers, which overlap only near the paddles'\n"
             "centres, so the hits gather there (all hits: a flat box, tdiff_resolution_<paddle>)", ha="left", va="top",
             fontsize=8, color=INK2)
    c.save(fig, "track_tdiff")


def plot_event_types(c):
    cats = c.einfo["categories"]
    names = list(cats)
    counts = np.array([cats[k] for k in names])
    fig, ax = figure(6.4, 0.38 * len(names) + 1.3)
    y = np.arange(len(names))[::-1]
    ax.barh(y, counts, height=0.6, color=CATEGORICAL[0])
    for yi, k in zip(y, counts):
        ax.text(k, yi, f"  {k}  ({k / c.span_s:.3g} Hz)", va="center", fontsize=7, color=INK2)
    ax.set_yticks(y, names)
    ax.set_xscale("log")
    ax.set_xlim(0.8, counts.max() * 8 if len(counts) else 10)
    ax.set_xlabel("events")
    ax.grid(axis="y", visible=False)
    mc.title(ax, f"Events by the layers with a two-end hit: {c.short}",
             f"{c.einfo['n_events']} events; one-end hits only = no paddle fired at both ends")
    c.save(fig, "event_types")


def paddle_axis(c, pads):
    """x of every paddle (layers side by side, a gap between them) and (first x, last x, layer) per layer."""
    xs, groups, x = {}, [], 0.0
    for L in c.setup.layers:
        mine = [p for p in pads if p.layer is L]
        if not mine:
            continue
        if xs:
            x += 0.8
        first = x
        for p in mine:
            xs[p.index] = x
            x += 1.0
        groups.append((first, x - 1.0, L))
    return xs, groups


def plot_resolutions(c):
    """Every paddle's resolutions from this run's fits: sigma(tA - tB) of the box fit (pulse times from the rising-edge
    fit; hollow: the 20 % crossing on the same hits), and the relative width of the muon peak, FWHM / MPV of the
    Moyal fit of sqrt(hA hB) of the tracks' hits, as measured. That width is energy-loss fluctuations + light
    statistics + the spread of path lengths (no angle correction): the energy-loss fluctuations alone (simulation:
    Landau, PDG formula, FWHM = 4.018 xi) are drawn for scale."""
    cal = c.calib["paddles"]
    pads = [p for p in c.setup.paddles if p.both_ends and cal.get(p.name, {}).get("tdiff_status", "").startswith("fitted")]
    if not pads:
        return
    xs, groups = paddle_axis(c, pads)
    fig, (at, ae) = plt.subplots(2, 1, figsize=(max(7.4, 0.42 * len(pads) + 2.8), 7.0), sharex=True)
    fig.subplots_adjust(hspace=0.16, top=0.85, bottom=0.1)
    X = np.array([xs[p.index] for p in pads])
    get = lambda key: np.array([cal[p.name].get(key, np.nan) or np.nan for p in pads], dtype=float)  # noqa: E731
    s, se = (mc.PS_PER_NS * get(k) for k in ("tdiff_sigma_ns", "tdiff_sigma_err_ns"))            # ps
    sc, sce = (mc.PS_PER_NS * get(k) for k in ("tdiff_sigma_cfd_ns", "tdiff_sigma_cfd_err_ns"))
    if np.isfinite(sc).any():
        at.errorbar(X + 0.12, sc, yerr=sce, fmt="o", ms=4.5, mfc="none", mec=MUTED, color=MUTED, elinewidth=0.8,
                    capsize=0, label="20 % crossing between two samples,\nthe same hits", zorder=3)
    at.errorbar(X, s, yerr=se, fmt="o", ms=5, color=DATA_COLOR, mec=SURFACE, mew=0.8, elinewidth=0.9, capsize=0,
                label="rising-edge fit\n(the pulse times the analysis uses)", zorder=4)
    pos = get("position_sigma_cm")
    note(at, f"median σ {np.nanmedian(s):.0f} ps (range {np.nanmin(s):.0f}–{np.nanmax(s):.0f})\nmean time: σ / 2\n"
             f"position: (v / 2) σ = {np.nanmin(pos):.1f}–{np.nanmax(pos):.1f} cm", loc="upper left")
    at.set_ylabel("σ(tA − tB) (ps)")
    at.set_ylim(0, None)
    mc.headroom(at, 1.7)
    at.legend(loc="upper right", fontsize=7)
    w, we, m, me = get("mip_width_adc"), get("mip_width_err_adc"), get("mip_adc"), get("mip_err_adc")
    ok = np.array([cal[p.name].get("mip_status") == "fitted" for p in pads]) & np.isfinite(w) & np.isfinite(m)
    r = 3.591 * w / m                                       # FWHM of a Moyal function = 3.591 x its width
    re = r * np.sqrt(np.where(np.isfinite(we), we / w, 0.0) ** 2 + (me / m) ** 2)
    ae.errorbar(X[ok], r[ok], yerr=np.where(np.isfinite(we[ok]), re[ok], 0.0), fmt="o", ms=5, color=DATA_COLOR,
                mec=SURFACE, mew=0.8, elinewidth=0.9, capsize=0, label="muon peak of the tracks' hits, as measured",
                zorder=4)
    thick = float(np.median([p.thickness for p in pads]))
    landau = 4.018 * mc.landau_xi_mev(thick) / mc.landau_mpv_mev(thick)
    ae.axhline(landau, color=mc.EXPECTED_COLOR, lw=1.3, ls="--",
               label=f"simulation: energy-loss fluctuations alone\n({thick:g} cm of plastic, Landau, PDG): {landau:.2f}")
    if ok.any():
        note(ae, f"median FWHM / MPV {np.median(r[ok]):.2f}\nMPV {np.min(m[ok]):.0f}–{np.max(m[ok]):.0f} ADC",
             loc="upper left")
    ae.set_ylabel("muon peak FWHM / MPV")
    ae.set_ylim(0, None)
    mc.headroom(ae, 1.7)
    ae.legend(loc="upper right", fontsize=7)
    ae.set_xticks(X, [p.name for p in pads], fontsize=7.5)
    for first, last, L in groups:
        at.text(0.5 * (first + last), 1.01, f"{L.name} layer", transform=at.get_xaxis_transform(), ha="center",
                va="bottom", fontsize=8, color=INK2)
    for (f1, l1, _), (f2, _, _) in zip(groups, groups[1:]):
        for ax in (at, ae):
            ax.axvline(0.5 * (l1 + f2), color=AXIS, lw=0.8, ls="--")
    ae.set_xlim(X.min() - 0.7, X.max() + 0.7)
    fig.text(0.125, 0.975, f"Resolutions of every paddle, from this run's fits: {c.short}", ha="left", va="top",
             fontsize=9.5, color=INK)
    fig.text(0.125, 0.945, "top: time difference of the two ends (box fit of tA − tB); bottom: relative width of the "
             "muon peak (Moyal fit of √(hA·hB)):\nenergy-loss fluctuations + light statistics + path length (tracks "
             "not corrected for their angle)", ha="left", va="top", fontsize=8, color=INK2)
    c.save(fig, "resolutions")


def plot_event_tags(c):
    """Every event in one class, by the layers with a two-end hit, and every track (two-end hits in two layers or
    more) by its tags (the track flags): none, or each combination that occurs; each tag shown, also at 0."""
    groups = []
    cats = c.einfo.get("categories") or {}
    if cats:
        groups.append((f"events, by the layers with a two-end hit (all {sum(cats.values())})", list(cats.items()),
                       CATEGORICAL[0]))
    if c.has_tracks and len(c.Tr["event"]):
        flags = c.Tr["flags"].astype(np.int64)
        known = {bit: name for bit, name, _ in mc.TRACK_FLAGS}
        rows = {}
        for f in sorted(np.unique(flags)):
            names = [known[b] for b in sorted(known) if f & b] + ([f"other {f & ~sum(known):#x}"] if f & ~sum(known) else [])
            rows[" + ".join(names) if names else "no tag"] = int((flags == f).sum())
        for bit, name in known.items():
            rows.setdefault(name, 0)
        order = sorted(rows, key=lambda k: (k != "no tag", k.count("+"), k))
        groups.append((f"tracks, by their tags (all {len(flags)})", [(k, rows[k]) for k in order], CATEGORICAL[2]))
    if not groups:
        return
    n_rows = sum(len(g[1]) + 1 for g in groups)
    fig, ax = figure(7.6, 0.34 * n_rows + 2.2)
    y, labels, ticks = 0.0, [], []
    top = max(n for _, rows, _ in groups for _, n in rows)
    for title_text, rows, col in groups:
        ax.text(0.85, y, title_text, ha="left", va="center", fontsize=8, color=INK, fontweight="bold")
        y -= 1.0
        total = sum(n for _, n in rows) or 1
        for label, n in rows:
            if n > 0:
                ax.barh(y, n, height=0.62, color=col, left=0.0, zorder=3)
            ax.text(max(n, 0.9) * 1.12, y, f"{n}  ({100 * n / total:.1f} %, {n / c.span_s:.3g} Hz)", va="center",
                    fontsize=7, color=INK2)
            ticks.append(y)
            labels.append(label)
            y -= 1.0
        y -= 0.4
    ax.set_xscale("log")
    ax.set_xlim(0.8, top * 30)
    ax.set_yticks(ticks, labels, fontsize=7.5)
    ax.set_ylim(y + 0.6, 0.6)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("events (log scale)")
    import textwrap
    desc = "\n".join(textwrap.fill(f"{name}: {text}", 58, subsequent_indent="   ") for _, name, text in mc.TRACK_FLAGS)
    ax.text(0.985, 0.03, "the tags of a track:\n" + desc, transform=ax.transAxes, ha="right", va="bottom", fontsize=6.8,
            color=INK2, linespacing=1.35, bbox=dict(boxstyle="round,pad=0.45", fc=SURFACE, ec=GRID, lw=0.6))
    mc.title(ax, f"Event tags: {c.short}",
             "every event in one class; a track = two-end hits in two layers or more;\n\"no tag\": one paddle per "
             "layer, every hit within 3σ of its paddle")
    c.save(fig, "event_tags")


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


def plot_rates_vs_time(c):
    ab = c.H["kind"] == mc.HIT_AB
    nb = int(np.clip(c.span_s / 2, 4, 100))
    edges = np.linspace(0, c.span_s, nb + 1)
    width = edges[1] - edges[0]
    fig, ax = figure()
    for layer in c.setup.layers:
        t = c.H["t_ns"][ab & (c.H["layer"] == layer.index)] * 1e-9
        k, _ = np.histogram(t, bins=edges)
        ax.stairs(k / width, edges, color=mc.layer_color(layer.index), lw=1.2,
                  label=f"{layer.name} layer, two-end hits ({len(t) / c.span_s:.2f} Hz)")
    multi = c.E["n_layers_ab"] >= 2
    tc = c.E["t_ns"][multi] * 1e-9
    if len(tc):
        nc = int(np.clip(len(tc) // 5, 1, nb))
        ec = np.linspace(0, c.span_s, nc + 1)
        k, _ = np.histogram(tc, bins=ec)
        w = ec[1] - ec[0]
        down, up = mc.poisson_band(k)
        ax.errorbar(0.5 * (ec[1:] + ec[:-1]), k / w, xerr=0.5 * w, yerr=[down / w, up / w], fmt="o", ms=4,
                    color=DATA_COLOR, mec=SURFACE, mew=1.0, elinewidth=0.9, capsize=0,
                    label=f"coincidences of two layers or more ({len(tc) / c.span_s:.3f} Hz)")
    ax.set_yscale("log")
    ax.set_xlabel("time in the run (s)")
    ax.set_ylabel("rate (Hz)")
    ax.set_xlim(0, c.span_s)
    mc.headroom(ax, log=True)
    ax.legend(loc="center right")
    mc.title(ax, f"Rates over the run: {c.short}")
    c.save(fig, "rates_vs_time")


# ---- track plots ----

def outline(ax, p, color, fill=False, lw=0.8):
    rect = Rectangle((p.x - 0.5 * p.size_x, p.y - 0.5 * p.size_y), p.size_x, p.size_y, fill=False,
                     edgecolor=color, lw=lw)
    ax.add_patch(rect)
    if fill:
        ax.add_patch(Rectangle((p.x - 0.5 * p.size_x, p.y - 0.5 * p.size_y), p.size_x, p.size_y,
                               facecolor=color, alpha=0.10, lw=0))


def plot_hitmap(c, layer):
    """Where the tracks cross the layer, each hit as measured: along its paddle at the position from tA - tB
    alone (u_meas; the time resolution scatters it by sigma_u, so hits near an end can lie beyond it), across
    the paddle on its centre line (not measured). A track through two neighbouring paddles of the layer shows
    each paddle's own hit (never a point between them). The track fit uses the same points (setup [tracks]
    points = "measured"; with "inside" the best estimate inside the paddle, tracks.root u_inside)."""
    fig, ax = figure(6.4, 6.4)
    for p in c.setup.paddles:
        outline(ax, p, mc.layer_color(layer.index), fill=True, lw=1.0) if p.layer is layer else \
            outline(ax, p, AXIS, lw=0.7)
    if c.Pts is not None:
        sel = c.Pts["layer"] == layer.index
        track, pad, um = c.Pts["track"][sel], c.Pts["paddle"][sel], c.Pts["u_meas"][sel]
        ids, counts = np.unique(track, return_counts=True)
        multi = np.isin(track, ids[counts > 1])
        n_multi = int((counts > 1).sum())
    else:   # older tracks.root without the points tree
        pad, um = c.Tr[f"paddle_{layer.name}"], c.Tr[f"u_meas_{layer.name}"]
        pad, um = pad[pad >= 0], um[pad >= 0]
        multi, n_multi = np.zeros(len(pad), dtype=bool), 0
    x, y = np.full(len(um), np.nan), np.full(len(um), np.nan)
    lines = []
    for p in layer.paddles:
        m = (pad == p.index) & np.isfinite(um)
        if not m.any():
            continue
        x[m], y[m], _ = p.point(um[m])
        beyond = int((np.abs(um[m]) > 0.5 * p.length).sum())
        sig = c.calib["paddles"].get(p.name, {}).get("position_sigma_cm")
        lines.append(f"{p.name}: {beyond} of {int(m.sum())} hits beyond its ends\n"
                     f"   ({100 * beyond / m.sum():.1f} %)" + (f"; resolution σ {sig:.1f} cm" if sig else ""))
    ok = np.isfinite(x)
    n_ok = int(ok.sum())
    alpha = 0.7 if n_ok < 300 else 0.4 if n_ok < 2000 else 0.25    # see-through: dense places look darker
    ax.plot(x[ok & ~multi], y[ok & ~multi], "o", ms=3.6, color=DATA_COLOR, alpha=alpha, mew=0, zorder=4,
            label=f"{int((ok & ~multi).sum())} tracks, one paddle of this layer")
    if (ok & multi).any():
        ax.plot(x[ok & multi], y[ok & multi], "o", ms=3.6, color=CATEGORICAL[1], alpha=max(alpha, 0.6), mew=0,
                zorder=5, label=f"{n_multi} tracks through two neighbouring\npaddles: each paddle's hit")
    # alongside each outermost paddle of the layer: its hits per cm along it (bars away from the layer), so the
    # density and the tails beyond the ends show where points pile up; other paddles keep a label at their end
    mine = [p for p in layer.paddles]
    across = {p.index: (p.y if p.axis == "x" else p.x) for p in mine}
    side = {}
    if mine and len({p.axis for p in mine}) == 1:
        lo_p, hi_p = min(mine, key=lambda p: across[p.index]), max(mine, key=lambda p: across[p.index])
        side = {lo_p.index: -1, hi_p.index: +1} if lo_p is not hi_p else {lo_p.index: +1}
    wb = 1.0 if n_ok >= 400 else 2.0
    hists = {}
    for p in mine:
        if p.index in side:
            u_p = um[(pad == p.index) & np.isfinite(um)]
            reach = max(0.5 * p.length + 16, float(np.abs(u_p).max()) + wb if len(u_p) else 0.0)   # every hit
            edges = np.arange(-math.ceil(reach), math.ceil(reach) + wb / 2, wb)
            hists[p.index] = (edges, np.histogram(u_p, bins=edges)[0])
    cmax = max([h[1].max() for h in hists.values()] + [1])
    strip = 8.0                      # cm on the map for the highest bin
    # labels of the paddles without a strip: just past their + end, or past 3 sigma of the hits beyond it
    sig_u = [c.calib["paddles"].get(q.name, {}).get("position_sigma_cm") or 0.0 for q in mine]
    gap = 0.6 if len(mine) <= 2 else 0.6 + 3.0 * max(sig_u + [0.0])
    for p in mine:
        col = mc.layer_color(layer.index)
        along0 = p.x if p.axis == "x" else p.y
        if p.index not in hists:
            ax.text(*((p.x + 0.5 * p.size_x + gap, p.y) if p.axis == "x" else (p.x, p.y + 0.5 * p.size_y + gap)),
                    p.name, fontsize=6.5, color=INK2, ha="left" if p.axis == "x" else "center",
                    va="center" if p.axis == "x" else "bottom", rotation=0 if p.axis == "x" else 90, zorder=2)
            continue
        edges, cnt = hists[p.index]
        nz = np.nonzero(cnt)[0]           # the strip ends a bin after its last hit, at least 2 cm beyond the ends
        first = min(nz[0] - 1 if len(nz) else 0, int(np.searchsorted(edges, -0.5 * p.length - 2.0)))
        last = max(nz[-1] + 1 if len(nz) else len(cnt) - 1, int(np.searchsorted(edges, 0.5 * p.length + 2.0)))
        first, last = max(first, 0), min(last, len(cnt) - 1)
        edges, cnt = edges[first:last + 2], cnt[first:last + 1]
        s = side[p.index]
        base = across[p.index] + s * (0.5 * p.width + 1.0)
        pos = along0 + p.a_sign * edges
        steps = np.repeat(pos, 2)[1:-1]
        bars = base + s * np.repeat(cnt / cmax * strip, 2)
        if steps[0] > steps[-1]:
            steps, bars = steps[::-1], bars[::-1]
        if p.axis == "x":
            ax.fill_between(steps, base, bars, color=col, alpha=0.25, lw=0, zorder=3)
            ax.plot(steps, bars, color=col, lw=0.9, zorder=3)
        else:
            ax.fill_betweenx(steps, base, bars, color=col, alpha=0.25, lw=0, zorder=3)
            ax.plot(bars, steps, color=col, lw=0.9, zorder=3)
        for e in (-0.5 * p.length, 0.5 * p.length):   # the paddle's ends, carried across its strip
            a = along0 + p.a_sign * e
            seg = ([a, a], [base, base + s * strip]) if p.axis == "x" else ([base, base + s * strip], [a, a])
            ax.plot(*seg, color=MUTED, lw=0.8, ls="--", zorder=3)
        tip = base + s * (strip + 0.8)
        ax.text(*((along0, tip) if p.axis == "x" else (tip, along0)), p.name, fontsize=7, color=INK2,
                ha="center", va=("bottom" if s > 0 else "top") if p.axis == "x" else "center",
                rotation=0 if p.axis == "x" else 90, zorder=3)
    if hists:
        who = (f"strips alongside: each paddle's hits\nper {wb:g} cm along it" if len(hists) == len(mine) else
               "strips beside the outer paddles " + " and ".join(c.setup.paddles[i].name for i in hists)
               + f":\ntheir hits per {wb:g} cm along them")
        lines.append(f"{who} (longest bar {cmax});\ndashed: the paddle's ends")
    ax.set_aspect("equal")
    ax.set_xlabel("x (cm)")
    ax.set_ylabel("y (cm)")
    ax.margins(0.06)
    # the legend and the numbers beside the map, so that they hide no hit
    ax.legend(loc="upper left", bbox_to_anchor=(1.03, 1.0), fontsize=7, borderaxespad=0)
    if lines:
        ax.text(1.03, 0.80, "\n".join(lines), transform=ax.transAxes, ha="left", va="top", fontsize=7,
                color=INK2, linespacing=1.45, bbox=dict(boxstyle="round,pad=0.45", fc=SURFACE, ec=GRID, lw=0.6))
    mc.title(ax, f"Where the tracks cross the {layer.name} layer: {c.short}",
             f"each hit as measured: along its paddle from tA - tB alone (it scatters by the resolution σ,\n"
             f"so hits near an end can lie beyond it), across it on the centre line (not measured); "
             f"filled: {layer.name} paddles")
    c.save(fig, f"hitmap_{layer.name}")


def plot_heatmap(c, layer):
    """TOP view heat map of where the tracks cross the layer, each paddle's hit as measured (along the paddle from
    tA - tB alone, as the hit maps): one column of cells per paddle, as wide as the paddle (across is not
    measured), its length cut into round(L / sigma_u) equal cells, about one position resolution long; colour =
    track hits per cm2 (cells differ between paddles), the count written in each cell. Hits beyond an end go into
    one hatched cell past it. Turned like the other TOP views ([display] top_up)."""
    from matplotlib.colors import Normalize
    from matplotlib.cm import ScalarMappable
    if c.Pts is not None:
        sel = c.Pts["layer"] == layer.index
        pad, um = c.Pts["paddle"][sel], c.Pts["u_meas"][sel]
    else:
        pad, um = c.Tr[f"paddle_{layer.name}"], c.Tr[f"u_meas_{layer.name}"]
    top = mc.TopView(c.setup)
    cells = []                                       # (page x0, y0, w, h, count, per cm2, beyond)
    labels = []
    for p in layer.paddles:
        sig = c.calib["paddles"].get(p.name, {}).get("position_sigma_cm")
        if not sig or not np.isfinite(sig):
            continue
        n = max(1, int(round(p.length / sig)))
        edges = np.linspace(-0.5 * p.length, 0.5 * p.length, n + 1)    # u: + towards end A
        step = edges[1] - edges[0]
        u = um[(pad == p.index) & np.isfinite(um)]
        cnt = list(np.histogram(u, bins=edges)[0])
        spans = list(zip(edges[:-1], edges[1:]))
        beyond = [False] * n
        for side, k in ((-1, int((u < edges[0]).sum())), (1, int((u > edges[-1]).sum()))):
            if k:
                spans.append((0.5 * p.length, 0.5 * p.length + step) if side > 0 else
                             (-0.5 * p.length - step, -0.5 * p.length))
                cnt.append(k)
                beyond.append(True)
        along0, across0 = (p.x, p.y) if p.axis == "x" else (p.y, p.x)
        for (u0, u1), k, out in zip(spans, cnt, beyond):
            a0, a1 = sorted((along0 + p.a_sign * u0, along0 + p.a_sign * u1))
            b0, b1 = across0 - 0.5 * p.width, across0 + 0.5 * p.width
            corners = [(a0, b0), (a1, b1)] if p.axis == "x" else [(b0, a0), (b1, a1)]
            (x0, y0), (x1, y1) = [top.page(*xy) for xy in corners]
            cells.append((min(x0, x1), min(y0, y1), abs(x1 - x0), abs(y1 - y0), int(k),
                          k / ((u1 - u0) * p.width), out))
        tail = 0.5 * p.length + step + 1.2                  # the name past the B end and its cell
        b_along = along0 - p.a_sign * tail
        labels.append((top.page(*((b_along, across0) if p.axis == "x" else (across0, b_along))), p))
    if not cells:
        return
    fig, ax = figure(7.6, 7.0)
    vmax = max(cl[5] for cl in cells) or 1.0
    norm, cmap = Normalize(0.0, vmax), mc.SEQUENTIAL
    for x0, y0, w, h, k, dens, out in cells:
        ax.add_patch(Rectangle((x0, y0), w, h, facecolor=cmap(norm(dens)) if k else SURFACE, edgecolor=SURFACE,
                               lw=0.6, hatch="////" if out else None, alpha=0.75 if out else 1.0, zorder=2))
        if k:
            ax.text(x0 + 0.5 * w, y0 + 0.5 * h, str(k), ha="center", va="center", fontsize=5.6, zorder=3,
                    color=SURFACE if norm(dens) > 0.55 else INK, rotation=90 if w < 1.6 < h else 0)
    col = mc.layer_color(layer.index)
    for q in top.paddles:
        if q.layer.index == layer.index:
            ax.add_patch(Rectangle((q.x - 0.5 * q.size_x, q.y - 0.5 * q.size_y), q.size_x, q.size_y, fill=False,
                                   edgecolor=col, lw=1.0, zorder=4))
    for (lx, ly), p in labels:
        q = top.paddles[p.index]
        ax.text(lx, ly, p.name, fontsize=6.5, color=INK2, ha="center", va="center", rotation=90 if q.axis == "y" else 0)
    xs = [cl[0] for cl in cells] + [cl[0] + cl[2] for cl in cells] + [xy[0] for xy, _ in labels]
    ys = [cl[1] for cl in cells] + [cl[1] + cl[3] for cl in cells] + [xy[1] for xy, _ in labels]
    ext = max(map(abs, xs + ys)) + 3.0
    side, label = top.side(c.setup.display.get("side", "")), c.setup.display.get("side_label", "")
    if side in mc.UNIT and label:
        sgn, band = (1 if side[0] == "+" else -1), 1.6
        edge = sgn * ext - (band if sgn > 0 else 0)
        if side[1] == "x":
            ax.add_patch(Rectangle((edge, -ext), band, 2 * ext, color=AXIS, lw=0, zorder=1))
            ax.text(edge + 0.5 * band, 0, label, rotation=90, ha="center", va="center", fontsize=7.5, color=INK)
        else:
            ax.add_patch(Rectangle((-ext, edge), 2 * ext, band, color=AXIS, lw=0, zorder=1))
            ax.text(0, edge + 0.5 * band, label, ha="center", va="center", fontsize=7.5, color=INK)
    ax.set_xlim(-ext, ext)
    ax.set_ylim(-ext, ext)
    ax.set_aspect("equal")
    ax.grid(False)
    top.label_axes(ax)
    fig.colorbar(ScalarMappable(norm, cmap), ax=ax, shrink=0.75, pad=0.02, label="track hits per cm²")
    n_out = sum(k for *_, k, _, out in cells if out)
    total = sum(k for *_, k, _, _ in cells)
    mc.title(ax, f"Heat map of the {layer.name} layer, TOP view: {c.short}",
             f"{total} track hits as measured (along the paddle: from tA − tB); a cell = the paddle's width x about its "
             f"position\nresolution σ; hatched: the {n_out} hits beyond an end, one cell past it"
             + (f"; turned: {top.up} up" if top.turned else ""))
    c.save(fig, f"heatmap_{layer.name}")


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
    n = int(ok.sum())
    if not n:
        return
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
    fig.text(0.04, 0.975, f"All {n} tracks of {c.short}", ha="left", va="top", fontsize=11, color=INK)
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
        reps = 400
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
    s = c.setup
    lines = [f"Paddle muon analysis of {c.run}", "=" * (29 + len(c.run)), ""]
    conf = c.pinfo.get("conf") or {}
    raw = c.pinfo.get("raw_files") or [c.pinfo["raw_file"]]
    lines.append(f"Data      : {raw[0]}" + (f" + {len(raw) - 1} more file{'s' if len(raw) > 2 else ''}: "
                                            + ", ".join(os.path.basename(f) for f in raw[1:]) if len(raw) > 1 else ""))
    lines.append(f"Setup     : {s.name} ({len(s.paddles)} paddles, {len(s.channels)} channels, "
                 f"{len(s.layers)} layers)")
    if s.geometry_source:
        lines.append(f"Geometry  : {s.geometry_source}")
    lines.append(f"Run       : {c.span_s:.2f} s of data (daqruntime {conf.get('daqruntime', '?')} s), trigmode "
                 f"{conf.get('trigmode', '?')}, started {conf.get('started', '?')}")
    if conf.get("note"):
        lines.append(f"Note      : {conf['note']}")
    lines.append("")
    rej = sum(v["records"] - v["used"] for v in c.pinfo["channels"].values())
    tot = sum(v["records"] for v in c.pinfo["channels"].values())
    lines.append(f"Pulses    : {tot} waveforms, {tot - rej} used, {rej} rejected (mostly noise bursts)")
    ps = c.pinfo["pulse_settings"]
    if ps.get("timing") == "fit":
        st = [v.get("timing") or {} for v in c.pinfo["channels"].values()]
        n_fit = sum(x.get("fitted", 0) for x in st)
        n_x = sum(x.get("with_crossing", 0) for x in st)
        cmp = [f"{p.name} {mc.to_ps(c.calib['paddles'][p.name]['tdiff_sigma_free_ns']):.0f}/"
               f"{mc.to_ps(c.calib['paddles'][p.name]['tdiff_sigma_cfd_ns']):.0f}" for p in s.paddles
               if "tdiff_sigma_cfd_ns" in c.calib["paddles"].get(p.name, {})]
        lines.append(f"Timing    : rising-edge template fit, samples {int(ps['fit_window'][0]):+d} .. "
                     f"{int(ps['fit_window'][1]):+d} ({100 * n_fit / max(n_x, 1):.2f} % of the pulses fitted, the rest "
                     f"keep the {float(ps['cfd_fraction']):.0%} crossing)")
        if cmp:
            lines.append("            σ(tA-tB) fit / crossing on the same hits, ps: " + ", ".join(cmp))
    else:
        lines.append(f"Timing    : {float(ps['cfd_fraction']):.0%} crossing between two samples")
    for p in s.paddles:
        e = c.einfo["paddles"].get(p.name, {})
        cal = c.calib["paddles"].get(p.name, {})
        thr = []
        for end, chid in p.channels.items():
            cc = c.calib.get("channels", {}).get(str(chid), {})
            if "threshold_mip" in cc:
                thr.append(f"{end} {cc['threshold_mip']:.2f}")
        lines.append(f"  {p.name:<6} two-end hits {e.get('AB', 0):>6} ({e.get('AB_rate_hz', float('nan')):.2f} Hz, "
                     f"{e.get('both_percent', float('nan')):.0f} % of its hits), v = {cal.get('v_eff_cm_per_ns', float('nan')):.1f} cm/ns, "
                     f"σ(tA-tB) = {mc.to_ps(cal.get('tdiff_sigma_ns', float('nan'))):.0f} ps, position σ = "
                     f"{cal.get('position_sigma_cm', float('nan')):.1f} cm, muon peak {cal.get('mip_adc') or float('nan'):.0f} ADC"
                     + (f", threshold/peak {', '.join(thr)}" if thr else ""))
    sp = c.calib.get("speed", {})
    if sp.get("mode") != "shared":
        lines.append("Speed     : each paddle its own signal speed: " + ", ".join(
            f"{p.name} {c.calib['paddles'][p.name]['v_eff_cm_per_ns']:.1f} ± "
            f"{c.calib['paddles'][p.name].get('v_eff_err_cm_per_ns', float('nan')):.1f}"
            for p in s.paddles if p.name in c.calib["paddles"]) + " cm/ns")
    if sp.get("mode") == "shared":
        lines.append(f"Speed     : one signal speed for {sp['paddles']} paddles, {sp['v_eff_cm_per_ns']:.2f} ± "
                     f"{sp['err']:.2f} cm/ns; each alone: " +
                     ", ".join(f"{p.name} {c.calib['paddles'][p.name]['v_free_cm_per_ns']:.1f}"
                               for p in s.paddles if c.calib['paddles'].get(p.name, {}).get('v_free_cm_per_ns')))
    rhos = []
    from scipy.stats import spearmanr
    for p in s.paddles:
        sel = (c.H["paddle"] == p.index) & (c.H["kind"] == mc.HIT_AB) & (c.H["hA"] > 0) & (c.H["hB"] > 0)
        if sel.sum() >= 20:
            rhos.append(f"{p.name} {spearmanr(c.H['tdiff_ns'][sel], np.log(c.H['hA'][sel] / c.H['hB'][sel]))[0]:+.2f}")
    if rhos:
        lines.append("Light/time: rank correlation of ln(hA/hB) with tA - tB, raw (no calibration): " + ", ".join(rhos))
    for w in c.calib.get("warnings", []):
        lines.append(f"WARNING   : {w}")
    lines.append("")
    rows = event_quality(c)
    n_all = max(rows[0][1], 1)
    ch = record_chain(c)
    lines.append(f"From the DAQ: {ch['records']} records = one per channel over its threshold; {ch['tags']} triggers ="
                 f" distinct trigger times (records in the same 2 ns tick count once)")
    lines.append(f"  -> {ch['pulses']} pulses used -> {ch['hits']} hits (a paddle's two ends paired, or one end alone) "
                 f"-> {ch['events']} events (hits within {c.setup.events['window_ns']:g} ns)")
    lines.append("Event quality (each step inside the one above; the indented lines split the tracks):")
    for label, n, kind in rows:
        lines.append(f"  {('  ' if kind != 'step' else '') + label:<62}{n:>8}  {100 * n / n_all:7.3f} %")
    lines.append("")
    for key, co in c.einfo.get("coincidences", {}).items():
        lines.append(f"Coincid.  : {key}: {co['events']} events = {co['rate_hz']:.3f} ± "
                     f"{math.sqrt(co['events']) / c.span_s:.3f} Hz (by chance {co['chance_calculated']:.2g})")
    if c.has_tracks:
        tr = c.Tr
        ok = np.isfinite(tr["theta_deg"])
        exp = c.tinfo.get("expected") or {}
        lines.append(f"Tracks    : {c.tinfo['n_tracks']}; zenith mean {np.mean(tr['theta_deg'][ok]) if ok.any() else float('nan'):.1f}°"
                     + (f" (toy {exp['toy_mean_theta_deg']:.1f}°)" if exp else ""))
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
    for name in ("pulses_summary.txt", "events_summary.txt", "calibration_summary.txt", "tracks_summary.txt"):
        path = os.path.join(c.folder, name)
        if os.path.isfile(path):
            with open(path, encoding="utf-8") as f:
                parts += ["", "", f"---- {name} " + "-" * max(0, 60 - len(name)), "", f.read().rstrip()]
    path = os.path.join(c.folder, "analysis_summary.txt")
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(parts) + "\n")
    print("\n".join(headline(c)))
    return path


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", nargs="?", default=None,
                    help="Analysis folder with the outputs of steps 1-4 (asked for if left out)")
    ap.add_argument("--setup", default=None, help="Setup file (default: the one step 1 used)")
    args = ap.parse_args()
    folder = mc.ask_analysis_folder(args.folder, mc.EVENTS_FILE, "build_events.py")
    run(folder, args.setup)


def run(folder, setup_path=None):
    """Step 5 for one analysis folder; returns the list of plot files."""
    c = Context(folder, setup_path)
    s = c.setup
    jobs = [("TOP view", lambda: c.save(mc.draw_top_view(s), "setup_top_view")),
            ("baseline noise", lambda: plot_baseline_noise(c))]
    for p in s.paddles:
        if p.both_ends:
            jobs += [(f"{p.name} resolution", lambda p=p: plot_tdiff_resolution(c, p)),
                     (f"{p.name} position", lambda p=p: plot_position(c, p)),
                     (f"{p.name} light vs timing", lambda p=p: plot_tdiff_vs_ratio(c, p)),
                     (f"{p.name} muon peak", lambda p=p: plot_mip(c, p))]
    for i, la in enumerate(s.layers):
        for lb in s.layers[i + 1:]:
            jobs.append((f"{la.name}-{lb.name} delay", lambda la=la, lb=lb: plot_layer_delay(c, la, lb)))
            jobs.append((f"{la.name}-{lb.name} pairs", lambda la=la, lb=lb: plot_coincidences(c, la, lb)))
    jobs.append(("neighbours", lambda: plot_neighbour_times(c)))
    jobs += [("resolutions", lambda: plot_resolutions(c)), ("event tags", lambda: plot_event_tags(c))]
    jobs += [("event types", lambda: plot_event_types(c)), ("event quality", lambda: plot_event_quality(c)),
             ("track tA-tB", lambda: plot_track_tdiff(c)), ("rates", lambda: plot_rates_vs_time(c))]
    if c.has_tracks and len(c.Tr["event"]):
        for layer in s.layers:
            jobs.append((f"{layer.name} hit map", lambda layer=layer: plot_hitmap(c, layer)))
            jobs.append((f"{layer.name} heat map", lambda layer=layer: plot_heatmap(c, layer)))
        jobs += [("3D tracks", lambda: plot_tracks_3d(c)), ("zenith", lambda: plot_zenith(c)), ("azimuth", lambda: plot_azimuth(c)),
                 ("time of flight", lambda: plot_tof(c)), ("beta", lambda: plot_beta(c)),
                 ("energy (simulation)", lambda: sim_mpv(c)), ("energy deposit", lambda: plot_energy_deposit(c)),
                 ("energy simulation", lambda: plot_energy_sim(c))]
    bar = mc.Progress("Plotting", len(jobs))
    for name, job in jobs:
        job()
        bar.update(1, name)
    bar.close()
    path = write_summary(c)
    print(f"Saved {len(c.made)} plots in {c.plots} and {path}")
    return c.made


if __name__ == "__main__":
    main()
