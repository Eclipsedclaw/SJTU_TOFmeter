#!/usr/bin/env python3
"""
l1_plots.py  -  L1 step 3 of the paddle muon analysis: paddle plots and summary

Draws the L1 plots (one plot per file, in plots/): how every paddle was calibrated
(tA - tB edges and the time resolution, muon peak), the light sharing of all paddles
together, the resolutions of all paddles, the neighbour check of the paddles' delays,
the event tags, and where the track events cross each layer (heat maps). Writes
l1_summary.txt: the main numbers, then the summaries of L1's steps 1 and 2.
Reads l0.root (L0: the edge table of every two-end hit, the run's information),
calibration.json and l1.root (L1 steps 1 and 2).

Usage:
    python3 l1_plots.py                        # asks for the run
    python3 l1_plots.py /path/to/run00073      # its L0 and L1 folders

Plots (plots/<name>.png):
    tdiff_resolution_<paddle>  how sigma(tA - tB) is measured: the box of tA - tB of every two-end hit,
                           its blurred edges, the likelihood against sigma
    tdiff_vs_ratio         ln(hA / hB) against tA - tB of every paddle's two-end hits together, both raw:
                           no calibration at all (each paddle's correlation: l1_summary.txt)
    mip_<paddle>           sqrt(hA x hB) with the muon-peak fit
    resolutions            every paddle's sigma(tA - tB) in ps and relative width of the muon peak (FWHM / MPV)
    neighbour_times        time between the hits of two paddles side by side in one event: the paddles'
                           own delays, and across a board boundary a check of the board offsets
    event_tags             every event in one class by its layers (L0), every track event by its L1 tag
    heatmap_<layer>        where the track events cross each layer: TOP view heat map of the hits as
                           measured, cells = paddle width x position resolution
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import json
import math
import selectors
import sys
import traceback

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "common"))
import muon_common as mc  # noqa: E402
from muon_common import (INK, INK2, MUTED, GRID, AXIS, SURFACE, CATEGORICAL, FIT_COLOR,  # noqa: E402,F401
                         note, stairs, points, figure, fmt_err)

DATA_COLOR = INK
try:                # the plots are drawn side by side in this many forked processes (draw_jobs); in
    PLOT_PROCS = max(1, min(4, int(os.environ.get("DAQYY_PQRS_THREADS", 4))))   # combine_run_analysis.sh
except ValueError:  # --parallel N: 10/N - 1 (N runs share the cores)
    PLOT_PROCS = 4


class Context(mc.PlotContext):
    """What the L1 plots read: L0's edge table and information, the calibration, L1's hits and tags."""

    def __init__(self, folder, l0, setup_path=None):
        lp = mc.need_file(l0, mc.L0_FILE, "../L0/run_l0.py")
        hp = mc.need_file(folder, mc.L1_FILE, "hits.py")
        self.setup = mc.setup_of(l0, setup_path)
        self.info0 = mc.read_info(lp)
        self.info = mc.read_info(hp)
        self.pinfo = self.einfo = self.info0
        cal_path = mc.calibration_of(folder, self.info)
        if not os.path.isfile(cal_path):
            cal_path = mc.need_file(folder, mc.CALIB_FILE, "calibrate.py")
        self.calib = mc.read_json(cal_path)
        self.calib_path = cal_path
        # every two-end hit of the run (L0's edge table), in the form of a hits table
        e = mc.read_tree(lp, "edges", ["paddle", "tdiff_ns", "hA", "hB"])
        self.H = {"paddle": e["paddle"], "kind": np.full(len(e["paddle"]), mc.HIT_AB, dtype=np.int32),
                  "tdiff_ns": e["tdiff_ns"], "hA": e["hA"].astype(np.float64), "hB": e["hB"].astype(np.float64)}
        # L1's hits of the track events and the events' tags
        self.hits = mc.read_tree(hp, "hits", ["event", "paddle", "layer", "kind", "u_meas", "hgeo", "flagsA", "flagsB"])
        self.ev = mc.read_tree(hp, "events", ["event", "tag", "n_layers_ab"]
                               + [f"n_ab_{L.name}" for L in self.setup.layers])
        row = np.searchsorted(self.ev["event"], self.hits["event"])
        ab = self.hits["kind"] == mc.HIT_AB
        self.single_ab = ab & (self.ev["tag"][row] == mc.TAG_SINGLE)
        # the calibration's muon sample (calibrate.py): one two-end hit in each of two layers or more and none with
        # several; hits without a SATURATED or PILEUP pulse. The muon peak was fitted to these (any number of layers)
        n_ab = np.array([self.ev[f"n_ab_{L.name}"] for L in self.setup.layers])
        muon_ev = (n_ab <= 1).all(axis=0) & ((n_ab == 1).sum(axis=0) >= 2)
        bad = mc.FLAG_SATURATED | mc.FLAG_PILEUP
        self.muon_ab = ab & muon_ev[row] & (((self.hits["flagsA"] | self.hits["flagsB"]) & bad) == 0)
        track = ab & (self.ev["n_layers_ab"][row] >= 2)
        self.Pts = {"layer": self.hits["layer"][track], "track": self.hits["event"][track],
                    "paddle": self.hits["paddle"][track], "u_meas": self.hits["u_meas"][track]}
        self.run = self.info0["run"]
        self.short = mc.short_run(self.run)
        self.span_s = self.info0["span_ns"] * 1e-9
        super().__init__(folder, f"{self.run}  ·  setup {self.setup.name}  ·  {self.span_s:.1f} s  ·  L1")


# ---- paddle plots ----

def fitted_hits(c, p, cal):
    """The paddle's two-end hits, and which of them the calibration's speed fit used."""
    sel = (c.H["paddle"] == p.index) & (c.H["kind"] == mc.HIT_AB)
    cut = cal.get("speed_cut_adc")
    geo = np.sqrt(c.H["hA"][sel] * c.H["hB"][sel])
    used = geo > cut if cut else np.ones(sel.sum(), dtype=bool)
    return sel, used, cut


def plot_tdiff_nofit(c, p, cal, why):
    """A paddle without a box fit in this run: its two-end hits' tA - tB as measured and the defaults L1 uses
    instead (written under the same name, so an earlier run's fit plot does not stay next to this run's files)."""
    sel = (c.H["paddle"] == p.index) & (c.H["kind"] == mc.HIT_AB)
    td = c.H["tdiff_ns"][sel]
    td = td[np.isfinite(td)]
    r = p.length / float(c.setup.calibration["v_eff_cm_per_ns"]) + float(c.setup.events["pair_margin_ns"])
    fig, ax = figure(7.4, 4.0)
    if len(td):
        points(ax, td, np.arange(-r, r + 0.125, 0.25), label=f"data: {len(td)} two-end hits, as measured")
        ax.set_ylim(0, None)
        mc.headroom(ax, 1.35)
        ax.legend(loc="upper right", fontsize=7.5)
    ax.set_xlim(-r, r)
    ax.set_xlabel("tA - tB (ns)")
    ax.set_ylabel("hits per 0.25 ns")
    mc.title(ax, f"Time difference of the two ends of {p.name}: no box fit in {c.short}")
    sg, v = (float(cal.get(k) or np.nan) for k in ("tdiff_sigma_ns", "v_eff_cm_per_ns"))
    mc.caption(ax, f"Box fit of tA - tB: {why.removeprefix('default: ')}.\nL1 uses the defaults instead: σ(tA - tB) = {mc.to_ps(sg):.0f} ps, "
                   f"v = {v:.1f} cm/ns.")
    c.save(fig, f"tdiff_resolution_{p.name}")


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
        return plot_tdiff_nofit(c, p, cal, status)
    sel, used, cut = fitted_hits(c, p, cal)
    r0, r1 = cal["tdiff_fit_range_ns"]
    td = c.H["tdiff_ns"][sel][used]
    td = td[(td >= r0) & (td <= r1)]
    n = len(td)
    if n < 20:
        return plot_tdiff_nofit(c, p, cal, f"{status}, but only {n} of its hits in the fit range")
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
    if len(grid) < 3:                                 # sigma near the fit's limit: scan a fixed range instead
        grid = np.linspace(0.03, max(0.2, 3 * sg), 19)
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
    gs = GridSpec(2, 3, figure=fig, height_ratios=[1.1, 1], hspace=0.62, wspace=0.27, top=0.855, bottom=0.07,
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
    cnt, _ = points(ax, td, bins, label=f"data: {n} two-end hits with √(hA·hB) > {cut:.0f} ADC" if cut else f"data: {n} hits")
    for e, name in ((lo, "left edge: panel 2"), (hi, "right edge: panel 3")):
        ax.text(e, P * 1.1, name, ha="center", va="bottom", fontsize=7.5, color=INK2)
    ax.set_xlim(r0, r1)
    ax.set_ylim(0, max(P * 1.62, float((cnt + np.sqrt(cnt)).max()) / 0.68))   # few hits: points below the legend
    ax.set_xlabel("tA - tB (ns)")
    ax.set_ylabel(f"hits per {wt:.3g} ns")
    ax.legend(loc="upper left", fontsize=7.5)
    v_txt = f"v = 2L/(hi - lo) = {2 * p.length / (hi - lo):.1f} cm/ns, offset = (lo + hi)/2 = {0.5 * (lo + hi):+.3f} ns"
    mc.caption(ax, f"Unbinned likelihood fit of every hit (no bins), free: lo, hi, σ, b. "
                   f"lo = {lo:+.3f} ns, hi = {hi:+.3f} ns (the paddle's ends): {v_txt}.\n"
                   f"σ = {fmt_err(mc.to_ps(sg), mc.to_ps(cal.get('tdiff_sigma_err_ns')), 0)} ps: "
                   "the time resolution of tA - tB. Grey bands: the ranges of panels 2 and 3."
               + (f"\nPoor timing: {cal['timing_note']}; L2 leaves the tracks through {p.name} out of the time of "
                  "flight (its hits are kept as measured)." if cal.get("timing_poor") else ""))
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
        ce, _ = points(axe, td, be, label="data")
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
        axe.set_ylim(0, max(Pe * 1.5, float((ce + np.sqrt(ce)).max()) / 0.68))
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
    rng = (f"68 % range {mc.to_ps(s_lo):.0f} … {mc.to_ps(s_hi):.0f} ps (dotted), where -2 Δln L = 1 (dashed)"
           if np.isfinite(s_lo) and np.isfinite(s_hi) else "-2 Δln L does not reach 1 (dashed) on both sides of it")
    mc.caption(al, f"Best σ = {mc.to_ps(sg):.0f} ps; {rng}.")
    al.set_title("4. The fit: how well each σ describes every hit", loc="left", fontsize=8.5, color=INK)

    fig.text(0.06, 0.985, f"How the time resolution of {p.name} is measured: {c.short}", ha="left", va="top",
             fontsize=10.5, color=INK)
    fig.text(0.06, 0.955, "Muons cross a paddle evenly along it, so tA - tB fills a box between the two ends; the time "
             "resolution blurs the box's edges, and how much is σ.\nModel for each hit: f(t) = (1 - b) · [Φ((t - lo)/σ) "
             "- Φ((t - hi)/σ)] / (hi - lo) + b / (range), Φ = the Gaussian's integral; lo, hi, σ, b are chosen to "
             "make the observed hits most likely.", ha="left", va="top", fontsize=8.2, color=INK2)
    c.save(fig, f"tdiff_resolution_{p.name}")


def plot_tdiff_vs_ratio(c):
    """Light sharing against timing with no calibration at all: ln(hA / hB) against tA - tB of every two-end
    hit of every paddle, all together. If the light fades along a paddle, the end nearer the hit sees more
    light and sees it earlier, so the two raw measurements must follow each other. Each paddle's own cable
    delays and gain ratio shift its band a little (its correlation alone: in the note and l1_summary.txt)."""
    from matplotlib.colors import LogNorm
    from scipy.stats import spearmanr
    sel = (c.H["kind"] == mc.HIT_AB) & (c.H["hA"] > 0) & (c.H["hB"] > 0)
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
    pad = c.H["paddle"][sel]
    each = {q.name: spearmanr(td[pad == q.index], lr[pad == q.index])[0] for q in c.setup.paddles
            if (pad == q.index).sum() >= 20}
    lo, hi = (min(each, key=each.get), max(each, key=each.get)) if each else (None, None)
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
    mc.caption(ax, f"{len(td)} two-end hits of {len(each)} paddles, no calibration used: rank correlation "
                   f"ρ = {rho:+.3f}, linear correlation r = {r:+.3f}"
                   + (f"; each paddle alone ρ {each[lo]:+.2f} ({lo}) … {each[hi]:+.2f} ({hi}), every paddle in "
                      "l1_summary.txt" if each else ""))
    mc.title(ax, f"Light sharing against timing, all paddles: {c.short}",
             "a hit nearer end A gives A more light (up), and earlier (left): both raw measurements see the position\n"
             "all paddles together: each one's own cable delays and gain ratio shift its band")
    c.save(fig, "tdiff_vs_ratio")


def plot_mip(c, p):
    """sqrt(hA hB) of all two-end hits and of the tracks' hits (as measured), with the
    fit the calibration made, every histogram as a fraction of its hits."""
    sel = (c.H["paddle"] == p.index) & (c.H["kind"] == mc.HIT_AB)
    geo_all = np.sqrt(c.H["hA"][sel] * c.H["hB"][sel])
    cal = c.calib["paddles"].get(p.name, {})
    if not len(geo_all):
        return
    geo_mu = c.hits["hgeo"][c.muon_ab & (c.hits["paddle"] == p.index)]    # the sample the calibration fitted
    geo_mu = geo_mu[np.isfinite(geo_mu)]
    fig, ax = figure()
    top = np.percentile(geo_all, 99) * 1.2
    bins = np.linspace(0, top, 50 if len(geo_mu) >= 200 or not len(geo_mu) else 30)
    width = bins[1] - bins[0]
    ax.stairs(np.histogram(geo_all, bins=bins)[0] / len(geo_all), bins,
              color=AXIS, lw=1.2, label=f"all two-end hits ({len(geo_all)}): also electrons, gammas, noise")
    fitted_on = cal.get("mip_sample", "all")
    if len(geo_mu):
        k = np.histogram(geo_mu, bins=bins)[0]
        down, up = mc.poisson_band(k)
        m = k > 0
        ax.errorbar(0.5 * (bins[1:] + bins[:-1])[m], k[m] / len(geo_mu), yerr=[down[m] / len(geo_mu),
                    up[m] / len(geo_mu)], fmt="o", ms=4, color=DATA_COLOR, mec=SURFACE, mew=0.8, elinewidth=0.9,
                    capsize=0, zorder=4, label=f"hits of muon tracks (one two-end hit in each of two layers or "
                                                f"more), as measured ({len(geo_mu)})")
    over_all, over_mu = int((geo_all >= top).sum()), int((geo_mu >= top).sum())
    if cal.get("mip_status") == "fitted":
        lo, hi = cal["mip_fit_range_adc"]
        x = np.linspace(lo, hi, 400)
        norm = mc.moyal_cdf(hi, cal["mip_adc"], cal["mip_width_adc"]) - mc.moyal_cdf(lo, cal["mip_adc"], cal["mip_width_adc"])
        n_ref = len(geo_mu) if fitted_on == "muons" and len(geo_mu) else len(geo_all)
        ax.plot(x, cal["mip_n"] / n_ref * width * mc.moyal_pdf(x, cal["mip_adc"], cal["mip_width_adc"]) / norm,
                color=FIT_COLOR, lw=1.3,
                label=f"Moyal (Landau-like) fit to the {'tracks' if fitted_on == 'muons' else 'two-end hits'}, "
                      f"{lo:.0f}-{hi:.0f} ADC")
    ax.set_xlabel("√(hA × hB) (ADC): nearly independent of where the paddle was crossed")
    ax.set_ylabel("fraction of the hits per bin")
    ax.set_ylim(0, None)
    mc.headroom(ax, 1.45)
    ax.legend(loc="upper right")
    mc.title(ax, f"Signal of the paddle, {p.name}: {c.short}")
    fit_txt = (f"Most probable signal (MPV) = {fmt_err(cal['mip_adc'], cal.get('mip_err_adc'), 0)} ADC, "
               f"width (the Moyal scale) = {cal['mip_width_adc']:.0f} ADC, FWHM = 3.591 × width = "
               f"{3.591 * cal['mip_width_adc']:.0f} ADC, from "
               f"{'the muon tracks (no saturated or pile-up pulse)' if fitted_on == 'muons' else 'all two-end hits'}. "
               if cal.get("mip_status") == "fitted" else "No fit. ")
    mc.caption(ax, fit_txt + f"Above {top:.0f} ADC (not drawn): {over_all} of all hits, {over_mu} of the tracks' "
                             "hits. Each histogram as a fraction of its own hits.")
    c.save(fig, f"mip_{p.name}")


def plot_neighbour_times(c):
    """Median t(second) - t(first) of the hits of one event in two paddles side by side (calibrate.py):
    the paddles' own delay differences; across a board boundary, a check of the board offsets."""
    rows = (c.calib.get("neighbours") or {}).get("pairs") or []
    if not rows:
        return
    fig, ax = figure(8.8, 4.6)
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
        centre = float(np.median(med[~cross]))
        ax.axhline(centre - spread, color=MUTED, lw=0.8, ls=":")
        ax.axhline(centre + spread, color=MUTED, lw=0.8, ls=":",
                   label=f"same-board pairs: median ± robust spread ({1000 * spread:.0f} ps)")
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
        if r.get("blame") or (np.isfinite(r.get("pull", np.nan)) and abs(r["pull"]) >= 3):
            ax.annotate(r.get("blame") or "off", (xi, r["median_ns"]), xytext=(7, 0), textcoords="offset points",
                        ha="left", va="center", fontsize=7, color=INK)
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
    ax.legend(loc="lower right", fontsize=7)
    ax.set_title(f"Neighbouring paddles: time between their hits: {c.short}", loc="left", fontsize=9, pad=16)
    off = [r for r in rows if np.isfinite(r.get("pull", np.nan)) and abs(r["pull"]) >= 3]
    mc.caption(ax, "Same height, so one particle gives the same time at any speed: the difference of the paddles' own "
                   "delays; across boards also a check of the board offsets. Robust spread = 1.4826 × the median "
                   "absolute deviation of the same-board medians, so one late paddle does not widen it. "
                   + (f"Off by 3 or more (error and spread): {', '.join(r['p'] + '|' + r['q'] for r in off)}; "
                      "named where one paddle is late against both neighbours or has poor timing (L1)."
                      if off else "No pair is off by 3 or more (error and spread)."))
    c.save(fig, "neighbour_times")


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
    missing = [p.name for p in c.setup.paddles if p.both_ends and p not in pads]
    if not pads:                       # still written: an earlier run's file of this name must not stay
        fig, ax = figure(7.4, 2.2)
        ax.axis("off")
        ax.text(0.0, 0.6, f"No paddle has a box fit of tA - tB in this run (too few two-end hits):\nL1 uses the "
                "default resolutions for all of them, so there is nothing to compare.", ha="left", va="center",
                fontsize=9, color=INK2, transform=ax.transAxes)
        mc.title(ax, f"Resolutions of every paddle, from this run's fits: {c.short}")
        c.save(fig, "resolutions")
        return
    xs, groups = paddle_axis(c, pads)
    fig, (at, ae) = plt.subplots(2, 1, figsize=(max(7.4, 0.42 * len(pads) + 2.8), 7.0), sharex=True)
    fig.subplots_adjust(hspace=0.16, top=0.85, bottom=0.1)
    X = np.array([xs[p.index] for p in pads])
    get = lambda key: np.array([cal[p.name].get(key, np.nan) or np.nan for p in pads], dtype=float)  # noqa: E731
    s, se = (mc.PS_PER_NS * get(k) for k in ("tdiff_sigma_ns", "tdiff_sigma_err_ns"))            # ps
    sc, sce = (mc.PS_PER_NS * get(k) for k in ("tdiff_sigma_cfd_ns", "tdiff_sigma_cfd_err_ns"))
    stuck = [p.name for p, v in zip(pads, sc) if np.isfinite(v) and v <= 21.0]   # on box_fit's 20 ps limit: failed
    sc = np.where(sc > 21.0, sc, np.nan)
    if np.isfinite(sc).any():
        at.errorbar(X + 0.12, sc, yerr=sce, fmt="o", ms=4.5, mfc="none", mec=MUTED, color=MUTED, elinewidth=0.8,
                    capsize=0, label="20 % crossing between two samples,\nthe same hits", zorder=3)
    at.errorbar(X, s, yerr=se, fmt="o", ms=5, color=DATA_COLOR, mec=SURFACE, mew=0.8, elinewidth=0.9, capsize=0,
                label="rising-edge fit\n(the pulse times the analysis uses)", zorder=4)
    pos = get("position_sigma_cm")
    notes = [f"Top: median σ {np.nanmedian(s):.0f} ps (range {np.nanmin(s):.0f}–{np.nanmax(s):.0f}); the mean time "
             f"(tA + tB)/2 has σ / 2; position along the paddle: (v / 2) σ = {np.nanmin(pos):.1f}–"
             f"{np.nanmax(pos):.1f} cm."]
    poor = [f"{p.name} ({cal[p.name]['timing_note']})" for p in pads if cal[p.name].get("timing_poor")]
    if poor:
        notes.append(f"Poor timing (L2 leaves the tracks through them out of the time of flight): {', '.join(poor)}.")
    if missing:
        notes.append(f"Not shown (no box fit; L1 uses the default σ): {', '.join(missing)}.")
    if stuck:
        notes.append(f"Not drawn: the 20 % crossing fit of {', '.join(stuck)} (σ on the fit's 20 ps limit: failed).")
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
               label=f"expected from energy-loss fluctuations alone\n({thick:g} cm of plastic, Landau, PDG formula): "
                     f"{landau:.2f}")
    if ok.any():
        notes.append(f"Bottom: median FWHM / MPV {np.median(r[ok]):.2f}, MPV {np.min(m[ok]):.0f}–{np.max(m[ok]):.0f} "
                     "ADC; FWHM = 3.591 × the Moyal width.")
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
    mc.caption(ae, "\n".join(notes))
    fig.text(0.125, 0.975, f"Resolutions of every paddle, from this run's fits: {c.short}", ha="left", va="top",
             fontsize=9.5, color=INK)
    fig.text(0.125, 0.945, "top: time difference of the two ends (box fit of tA − tB); bottom: relative width of the "
             "muon peak (Moyal fit of √(hA·hB)):\nenergy-loss fluctuations + light statistics + path length (tracks "
             "not corrected for their angle)", ha="left", va="top", fontsize=8, color=INK2)
    c.save(fig, "resolutions")


def plot_event_tags(c):
    """Every event of the run in one class by the layers with a two-end hit (L0), and every track event by its L1
    tag; each tag shown, also at 0."""
    groups = []
    cats = c.info0.get("categories") or {}
    if cats:
        groups.append((f"all events of the run, by the layers with a two-end hit (L0, {sum(cats.values())})",
                       list(cats.items()), CATEGORICAL[0]))
    rows = [(name, int((c.ev["tag"] == code).sum())) for code, name, _ in mc.EVENT_TAGS]
    groups.append((f"track events, by their L1 tag (all {len(c.ev['tag'])})", rows, CATEGORICAL[2]))
    n_rows = sum(len(g[1]) + 1 for g in groups)
    fig, ax = figure(7.6, 0.34 * n_rows + 2.0)
    y, labels, ticks = 0.0, [], []
    top = max([n for _, rows_, _ in groups for _, n in rows_] + [1])
    for title_text, rows_, col in groups:
        ax.text(0.85, y, title_text, ha="left", va="center", fontsize=8, color=INK, fontweight="bold")
        y -= 1.0
        total = sum(n for _, n in rows_) or 1
        for label, n in rows_:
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
    desc = "\n".join(textwrap.fill(f"{name}: {text}", 110, subsequent_indent="   ") for _, name, text in mc.EVENT_TAGS)
    ax.text(0.0, -0.11, "the L1 tags:\n" + desc, transform=ax.transAxes, ha="left", va="top", fontsize=6.8,
            color=INK2, linespacing=1.35)       # below the plot: it hides no bar
    mc.title(ax, f"Event tags: {c.short}",
             "every event in one class (L0); the track events L0 keeps (two layers or more, or one_layer),\n"
             "tagged by L1 from their two-end hits per layer")
    c.save(fig, "event_tags")


def plot_heatmap(c, layer):
    """TOP view heat map of where the track events cross the layer, each paddle's hit as measured (along the paddle from
    tA - tB alone): one column of cells per paddle, as wide as the paddle (across is not
    measured), its length cut into round(L / sigma_u) equal cells, about one position resolution long; colour =
    track hits per cm2 (cells differ between paddles), the count written in each cell. Hits beyond an end go into
    one hatched cell past it. Turned like the other TOP views ([display] top_up)."""
    from matplotlib.colors import Normalize
    from matplotlib.cm import ScalarMappable
    sel = c.Pts["layer"] == layer.index
    pad, um = c.Pts["paddle"][sel], c.Pts["u_meas"][sel]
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
    mc.title(ax, f"Heat map of the {layer.name} layer, TOP view: {c.short}")
    mc.caption(ax, f"{total} hits of the track events (L1 points, two-end hits), as measured (along the paddle: from "
             f"tA − tB); a cell = the paddle's width x about its "
             f"position resolution σ; hatched: the {n_out} hits beyond an end, one cell past it"
             + (f"; turned: {top.up} up" if top.turned else ""))
    c.save(fig, f"heatmap_{layer.name}")


# ---- summary ----

def headline(c):
    s = c.setup
    lines = [f"L1 of the paddle muon analysis: {c.run}", "=" * (38 + len(c.run)), ""]
    lines.append(f"Setup     : {s.name} ({len(s.paddles)} paddles, {len(s.layers)} layers)")
    lines.append(f"Calibrated: {c.calib_path}" + ("" if os.path.dirname(c.calib_path) == os.path.abspath(c.folder)
                                                  else f" (from run {c.calib.get('info', {}).get('run', '?')})"))
    if "tdiff_sigma_cfd_ns" in str(c.calib):
        cmp = [f"{p.name} {mc.to_ps(c.calib['paddles'][p.name]['tdiff_sigma_free_ns']):.0f}/"
               f"{mc.to_ps(c.calib['paddles'][p.name]['tdiff_sigma_cfd_ns']):.0f}" for p in s.paddles
               if "tdiff_sigma_cfd_ns" in c.calib["paddles"].get(p.name, {})]
        if cmp:
            lines.append("Timing    : σ(tA-tB) edge fit / 20 % crossing on the same hits, ps: " + ", ".join(cmp))
    for p in s.paddles:
        cal = c.calib["paddles"].get(p.name, {})
        thr = []
        for end, chid in p.channels.items():
            cc = c.calib.get("channels", {}).get(str(chid), {})
            if "threshold_mip" in cc:
                thr.append(f"{end} {cc['threshold_mip']:.2f}")
        lines.append(f"  {p.name:<6} v = {cal.get('v_eff_cm_per_ns', float('nan')):.1f} cm/ns, "
                     f"σ(tA-tB) = {mc.to_ps(cal.get('tdiff_sigma_ns', float('nan'))):.0f} ps, position σ = "
                     f"{cal.get('position_sigma_cm', float('nan')):.1f} cm, λ = "
                     + (f"{cal['attenuation_cm']:.0f} cm" if cal.get("attenuation_cm") else "-")
                     + f", muon peak {cal.get('mip_adc') or float('nan'):.0f} ADC"
                     + (f", threshold/peak {', '.join(thr)}" if thr else ""))
    sp = c.calib.get("speed", {})
    if sp.get("mode") == "shared":
        lines.append(f"Speed     : one signal speed for {sp['paddles']} paddles, {sp['v_eff_cm_per_ns']:.2f} ± "
                     f"{sp['err']:.2f} cm/ns")
    from scipy.stats import spearmanr
    rhos = []
    for p in s.paddles:
        sel = (c.H["paddle"] == p.index) & (c.H["hA"] > 0) & (c.H["hB"] > 0)
        if sel.sum() >= 20:
            rhos.append(f"{p.name} {spearmanr(c.H['tdiff_ns'][sel], np.log(c.H['hA'][sel] / c.H['hB'][sel]))[0]:+.2f}")
    if rhos:
        lines.append("Light/time: rank correlation of ln(hA/hB) with tA - tB, raw (no calibration): " + ", ".join(rhos))
    for w in c.calib.get("warnings", []):
        lines.append(f"WARNING   : {w}")
    tof = c.calib.get("tof", {})
    if tof.get("n_pairs"):
        lines.append(f"Layers    : measured t(lower) - t(upper) - s/c median {tof['residual_raw_median_ns']:+.3f} ns, "
                     f"robust σ {mc.to_ps(tof['residual_raw_sigma_ns']):.0f} ps (no time offsets applied)")
    lines.append("")
    tags = c.info.get("tags", {})
    n = max(sum(tags.values()), 1)
    lines.append(f"Tags      : {c.info.get('n_events', 0)} track events: "
                 + ", ".join(f"{name} {k} ({100 * k / n:.1f} %)" for name, k in tags.items()))
    lines.append(f"Muon candidates of L2 (two-end hits in two layers or more): {c.info.get('trackable', 0)}")
    lines.append("")
    lines.append(f"Plots     : {len(c.made)} files in {c.plots}")
    return lines


def write_summary(c):
    parts = headline(c)
    for name in ("calibration_summary.txt", "hits_summary.txt"):
        path = os.path.join(c.folder, name)
        if os.path.isfile(path):
            with open(path, encoding="utf-8") as f:
                parts += ["", "", f"---- {name} " + "-" * max(0, 60 - len(name)), "", f.read().rstrip()]
    path = os.path.join(c.folder, "l1_summary.txt")
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(parts) + "\n")
    print("\n".join(headline(c)))
    return path


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", nargs="?", default=None,
                    help="The run: its folder, a file of it or its L0 / L1 folder (asked for if left out)")
    ap.add_argument("--out", default=None, help="L1 folder (default: the run's L1 folder, runNNNNN/L1)")
    ap.add_argument("--setup", default=None, help="Setup file (default: the one L0 used)")
    args = ap.parse_args()
    l0 = mc.ask_analysis_folder(mc.l0_of(args.run) if args.run else None, mc.L0_FILE, "../L0/run_l0.py")
    out = os.path.realpath(os.path.expanduser(args.out)) if args.out else mc.level_of(l0, "L1")
    run(out, l0, args.setup)


def run(folder, l0, setup_path=None):
    """Step 3 of L1 for one run; returns the list of plot files."""
    c = Context(folder, l0, setup_path)
    s = c.setup
    jobs = []
    for p in s.paddles:
        if p.both_ends:
            jobs += [(f"{p.name} resolution", lambda p=p: plot_tdiff_resolution(c, p)),
                     (f"{p.name} muon peak", lambda p=p: plot_mip(c, p))]
    jobs += [("light vs timing", lambda: plot_tdiff_vs_ratio(c)), ("resolutions", lambda: plot_resolutions(c)),
             ("neighbours", lambda: plot_neighbour_times(c)), ("event tags", lambda: plot_event_tags(c))]
    if len(c.Pts["track"]):
        for layer in s.layers:
            jobs.append((f"{layer.name} heat map", lambda layer=layer: plot_heatmap(c, layer)))
    bar = mc.Progress("L1 plots", len(jobs))
    draw_jobs(c, jobs, bar)
    bar.close()
    path = write_summary(c)
    print(f"Saved {len(c.made)} plots in {c.plots} and {path}")
    return c.made


def draw_jobs(c, jobs, bar):
    """The plot jobs [(name, function)] in PLOT_PROCS forked processes, every PLOT_PROCS-th job in each (one after the
    other they took ~1.5 min of a run's ~2.5-min L1; the plots only read c): the same files, and c.made in the order
    of the jobs. Each process tells the parent through its pipe which files a job made, one line per job."""
    procs = min(PLOT_PROCS, len(jobs))
    if procs <= 1:
        for name, job in jobs:
            job()
            bar.update(1, name)
        return
    sys.stdout.flush()
    sys.stderr.flush()
    sel, pids = selectors.DefaultSelector(), []
    for w in range(procs):
        r, wr = os.pipe()
        pid = os.fork()
        if pid == 0:                                 # the child: its jobs, then out without ROOT's exit handlers
            os.close(r)
            code = 0
            try:
                for k in range(w, len(jobs), procs):
                    before = len(c.made)
                    jobs[k][1]()
                    os.write(wr, (json.dumps([k, c.made[before:]]) + "\n").encode())
            except BaseException:                    # noqa: BLE001 - printed; the parent stops
                traceback.print_exc()
                code = 1
            sys.stdout.flush()
            sys.stderr.flush()
            os._exit(code)
        os.close(wr)
        pids.append(pid)
        sel.register(r, selectors.EVENT_READ, [b""])
    made = {}
    while sel.get_map():
        for key, _ in sel.select():
            chunk = os.read(key.fd, 65536)
            if not chunk:                            # the child is done (or died)
                sel.unregister(key.fd)
                os.close(key.fd)
                continue
            lines = (key.data[0] + chunk).split(b"\n")
            key.data[0] = lines.pop()
            for line in lines:
                k, paths = json.loads(line)
                made[k] = paths
                bar.update(1, jobs[k][0])
    sel.close()
    failed = sum(1 for pid in pids if os.waitpid(pid, 0)[1] != 0)
    if failed or len(made) != len(jobs):
        sys.exit(f"ERROR: {failed} of the {len(pids)} plot processes failed, {len(jobs) - len(made)} plot(s) not made "
                 "(see above)")
    c.made.extend(path for k in sorted(made) for path in made[k])


if __name__ == "__main__":
    main()
