"""
correction_plots.py  -  the plots of the track correction (one plot per file, in <out>/plots)

Run (the split the data prefer, unless the plot compares the two):
    position_<layer>       points along the paddles: as measured, and corrected by each algorithm; the unfolded density
    position_fit_<layer>   each paddle: measured points, the fitted model (density x resolution), the unfolded density
    speed                  1/beta: as measured (with the fitted cable constants) and corrected by each algorithm
    speed_unfolded         the speeds unfolded from the run (bulk, slow tail, going up): both splits, with and without
                           cable constants
    zenith, path           zenith and path: as measured and corrected
    tof_vs_position_<layer>  data test: time of flight minus path/c against the measured point
    tof_vs_path            data test: time of flight against path/c inside each paddle pair (slope 1 = light speed)
    time_offsets           fitted cable constants per paddle, both splits, and L0's quoted beta = 1 constants
    time_zero_profile      log-likelihood against the common level of the cable constants
    resolution             position resolution against the measured point, both splits
Simulation (truth shared the split the data prefer; corrected with the same split):
    sim_position_error, sim_position_bias, sim_positions, sim_zenith, sim_speed, sim_time_offsets
"""

import os

import numpy as np

import correction_data as cd
import correction_model as cm
from correction_data import mc
from muon_common import INK, INK2, MUTED, CATEGORICAL

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

COLORS = {"measured": INK, "flat": CATEGORICAL[1], "unfolded": CATEGORICAL[0], "map": CATEGORICAL[2],
          "truth": MUTED, "unfolded_zero": CATEGORICAL[6]}
SPLIT_COLOR = {"equal": CATEGORICAL[0], "height": CATEGORICAL[1]}
SHADE = "#e9e9ef"
LABEL = {"measured": "as measured", "flat": "flat priors (bounds only)", "unfolded": "priors unfolded from the run",
         "map": "distribution-preserving map", "truth": "truth (simulation)"}


def _save(fig, out, name):
    mc.save_figure(fig, os.path.join(out, "plots", name + ".png"))


def _stairs(ax, x, edges, color, label, lw=1.3, ls="-", fill=False, clip=True):
    x = np.asarray(x)
    x = x[np.isfinite(x)]
    if clip:
        x = np.clip(x, edges[0], edges[-1] - 1e-9)
    h, _ = np.histogram(x, edges)
    if fill:
        ax.stairs(h, edges, color=color, alpha=0.25, fill=True, label=label)
    else:
        ax.stairs(h, edges, color=color, lw=lw, ls=ls, label=label)
    return h


def _measured_points(ax, x, edges, label, clip=True):
    x = np.asarray(x)
    x = x[np.isfinite(x)]
    if clip:
        x = np.clip(x, edges[0], edges[-1] - 1e-9)
    h, _ = np.histogram(x, edges)
    c = 0.5 * (edges[1:] + edges[:-1])
    down, up = mc.poisson_band(h)
    m = h > 0
    ax.errorbar(c[m], h[m], yerr=[down[m], up[m]], fmt="o", ms=2.8, color=INK, mec="white", mew=0.5, elinewidth=0.7,
                capsize=0, label=label, zorder=6)
    return h


def _pct(x):
    return f"{100 * x:.1f} %" if x >= 0.001 or x == 0 else f"{100 * x:.2f} %"


# =====================================================================
# run
# =====================================================================

def plot_positions(out, foot, ts, pads, r, layer):
    key = "u_top" if layer == 0 else "u_middle"
    pid = ts.pid_t if layer == 0 else ts.pid_m
    name = pads.layer_names[layer]
    L = pads.geom.length[pid]
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    half = 0.5 * float(np.max(L))
    edges = np.arange(-half - 12, half + 12.01, 1.0)
    ax.axvspan(edges[0], -half, color=SHADE, zorder=0)
    ax.axvspan(half, edges[-1], color=SHADE, zorder=0)
    m = r.est["measured"][key]
    beyond = np.mean(np.abs(m) > 0.5 * L)
    _measured_points(ax, m, edges, f"as measured: {_pct(beyond)} beyond the paddle ends")
    for a in ("flat", "unfolded", "map"):
        e = r.est[a][key]
        _stairs(ax, e, edges, COLORS[a], f"{LABEL[a]}: {_pct(np.mean(np.abs(e) > 0.5 * L))} beyond")
    # the unfolded densities, summed over the layer's paddles, in tracks per cm
    grid = None
    tot = None
    for p, pp in r.priors.items():
        if pads.geom.layer[p] != layer:
            continue
        n_p = int(np.sum(pid == p))
        f = pp.density() * n_p
        grid = pp.grid if grid is None else grid
        tot = f if tot is None else tot + f
    if tot is not None:
        ax.plot(grid, tot, color=COLORS["unfolded"], ls="--", lw=1.0, label="unfolded true density (sum of the paddles)")
    ax.set_xlim(edges[0], edges[-1])
    ax.set_xlabel(f"position along the {name} paddles (cm from the centre, + towards the A end)")
    ax.set_ylabel("tracks per cm")
    mc.headroom(ax, 1.45)
    ax.legend(loc="upper center", fontsize=6.6, ncol=1)
    ax.text(edges[0] + 0.5, ax.get_ylim()[1] * 0.97, "beyond\nthe end", fontsize=6.5, color=MUTED, va="top")
    mc.title(ax, f"Track points along the {name} paddles: as measured and corrected ({cm.SPLIT_TEXT[r.split]})",
             f"{len(ts)} clean tracks; corrections move each point by its own posterior, nothing is clipped")
    mc.footer(fig, foot)
    _save(fig, out, f"position_{name}")


def plot_position_fits(out, foot, ts, pads, r, layer):
    ids = [p for p in (pads.top if layer == 0 else pads.middle) if p in r.priors]
    name = pads.layer_names[layer]
    pid = ts.pid_t if layer == 0 else ts.pid_m
    um = ts.um_t if layer == 0 else ts.um_m
    sig = r.hit["sigma_t"] if layer == 0 else r.hit["sigma_m"]
    ncol = 3
    nrow = int(np.ceil(len(ids) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(9.6, 2.35 * nrow + 0.6), sharex=True, squeeze=False)
    for ax in axes.ravel()[len(ids):]:
        ax.axis("off")
    for ax, p in zip(axes.ravel(), ids):
        pp = r.priors[p]
        sel = pid == p
        half = 0.5 * pp.length
        edges = np.arange(-half - 12, half + 12.01, 2.0)
        ax.axvspan(edges[0], -half, color=SHADE, zorder=0)
        ax.axvspan(half, edges[-1], color=SHADE, zorder=0)
        h = _measured_points(ax, um[sel], edges, "measured")
        xs = np.linspace(edges[0], edges[-1], 400)
        # the model's expected counts: the measured-point density averaged over this paddle's resolutions
        sel_idx = np.where(sel)[0]
        take = sel_idx[:: max(1, len(sel_idx) // 400)]
        dens = np.mean([pp.measured_density(xs, np.full(len(xs), s)) for s in sig[take]], axis=0) * sel.sum()
        ax.plot(xs, dens * 2.0, color=COLORS["unfolded"], lw=1.1, label="fit: density x resolution")
        ax.plot(pp.grid, pp.density() * sel.sum() * 2.0, color=COLORS["unfolded"], ls="--", lw=0.9,
                label="unfolded density")
        mid = 0.5 * (edges[1:] + edges[:-1])
        exp = np.interp(mid, xs, dens * 2.0)
        chi2 = float(np.sum((h - exp) ** 2 / np.maximum(exp, 1.0)))
        ax.set_title(f"{pads.names[p]}: σ {np.median(sig[sel]):.2f} cm, b {100 * pp.b:.1f} %, χ² {chi2:.0f}/{len(h)}",
                     fontsize=7.5, loc="left")
        ax.tick_params(labelsize=6.5)
        ax.set_ylim(0, None)
    axes[0, 0].legend(fontsize=5.8, loc="lower center")
    for ax in axes[-1]:
        ax.set_xlabel("measured position (cm)", fontsize=7)
    fig.suptitle(f"Position fit of each {name} paddle ({cm.SPLIT_TEXT[r.split]}): measured points per 2 cm, the fit, "
                 f"and the true density it unfolds", fontsize=9, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0.02, 1, 0.97))
    mc.footer(fig, foot)
    _save(fig, out, f"position_fit_{name}")


def plot_speed(out, foot, ts, r, name="speed", truth=None):
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    edges = np.concatenate([np.arange(-3.0, 4.0001, 0.05)])
    ax.axvspan(-1.0, 1.0, color=SHADE, zorder=0)
    if truth is not None:
        _stairs(ax, truth, edges, COLORS["truth"], LABEL["truth"], fill=True)
    m = r.est["measured"]["kappa"]
    faster = np.mean(np.abs(m) < 1.0)
    _measured_points(ax, m, edges, f"as measured (with the fitted cable constants): {_pct(faster)} faster than light")
    for a in ("flat", "unfolded", "map"):
        e = r.est[a]["kappa"]
        _stairs(ax, e, edges, COLORS[a], f"{LABEL[a]}: {_pct(np.mean(np.abs(e) < 1.0))} faster than light")
    ax.set_yscale("log")
    ax.set_ylim(0.5, None)
    mc.headroom(ax, log=True)
    ax.set_xlim(edges[0], edges[-1])
    ax.text(0.0, 0.62, "faster than light: |1/β| < 1", ha="center", va="bottom", fontsize=7, color=MUTED)
    ax.set_xlabel("1/β  (negative: going up, middle layer first);  outer bins hold the tracks beyond")
    ax.set_ylabel("tracks per 0.05")
    ax.legend(loc="upper right", fontsize=6.4)
    what = "simulated tracks" if truth is not None else "clean tracks"
    mc.title(ax, f"Speed of the {what}: as measured and corrected ({cm.SPLIT_TEXT[r.split]})",
             "each track's 1/β from its own posterior; the bound |1/β| ≥ 1 is part of the model, not a clip")
    mc.footer(fig, foot)
    _save(fig, out, name)


def plot_speed_unfolded(out, foot, results):
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    ax.axvspan(-1.0, 1.0, color=SHADE, zorder=0)
    jb = len(cm.UP_GRID)
    for k, (split, r) in enumerate(results.items()):
        for fit, filled, what, dx in ((r.fit, True, "fitted cable constants", -0.012),
                                      (r.fit0, False, "no cable constants", 0.012)):
            x = fit.grid + dx + (k - 0.5) * 0.024
            y = np.maximum(fit.g, 1e-7)
            col = SPLIT_COLOR[split]
            ax.vlines(x, 1e-7, y, color=col, lw=0.8, alpha=0.8 if filled else 0.5)
            ax.plot(x, y, "o", ms=3.6, color=col, mfc=col if filled else "white", mec=col, ls="none",
                    label=f"{cm.SPLIT_TEXT[split]}, {what}: bulk {100 * fit.g[jb]:.2f} % at 1/β = {fit.kappa_bulk:.3f}, "
                          f"slow tail {100 * fit.share(cm.KAPPA_SLOW):.2f} %, going up {100 * fit.share(hi=0):.2f} %")
    for kk in (cm.BULK_MAX, cm.TAIL_GRID[0]):
        ax.axvline(kk, color=MUTED, lw=0.8, ls="--")
    ax.text(cm.BULK_MAX - 0.04, 2e-6, f"bulk ≤ {cm.BULK_MAX:g}", fontsize=6.5, color=MUTED, rotation=90, va="bottom",
            ha="right")
    ax.text(cm.TAIL_GRID[0] + 0.04, 2e-6, f"slow tail from {cm.TAIL_GRID[0]:g}", fontsize=6.5, color=MUTED, rotation=90,
            va="bottom")
    ax.set_yscale("log")
    ax.set_ylim(1e-6, 30)
    ax.set_xlim(-4.2, 4.2)
    ax.set_xlabel("1/β  (negative: going up)")
    ax.set_ylabel("share of the tracks")
    ax.legend(loc="upper left", fontsize=5.8)
    mc.title(ax, "The speeds unfolded from the run",
             f"one speed for the main peak (1 to {cm.BULK_MAX:g}), free weights in the slow tail and going up;\n"
             f"the slow tail holds the muons truly slower than about 1/β = {cm.BULK_MAX:g} (simulation)")
    mc.footer(fig, foot)
    _save(fig, out, "speed_unfolded")


def plot_simple(out, foot, r, key, edges, xlabel, title, name, truth=None, unit=""):
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    if truth is not None:
        _stairs(ax, truth, edges, COLORS["truth"], f"{LABEL['truth']}: median {np.median(truth):.2f}{unit}", fill=True)
    m = r.est["measured"][key]
    _measured_points(ax, m, edges, f"as measured: median {np.median(m):.2f}{unit}")
    for a in ("flat", "unfolded", "map"):
        e = r.est[a][key]
        _stairs(ax, e, edges, COLORS[a], f"{LABEL[a]}: median {np.median(e):.2f}{unit}")
    ax.set_xlim(edges[0], edges[-1])
    ax.set_xlabel(xlabel)
    ax.set_ylabel(f"tracks per {edges[1] - edges[0]:g}{unit}")
    mc.headroom(ax, 1.3)
    ax.legend(loc="upper right", fontsize=6.6)
    mc.title(ax, title + f" ({cm.SPLIT_TEXT[r.split]})", "outer bins hold the tracks beyond")
    mc.footer(fig, foot)
    _save(fig, out, name)


def tof_profile(x, y, edges):
    out = []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (x >= a) & (x < b) & np.isfinite(y)
        if m.sum() < 15:
            out.append((np.nan, np.nan, int(m.sum())))
            continue
        out.append((float(np.mean(y[m])), float(np.std(y[m]) / np.sqrt(m.sum())), int(m.sum())))
    return np.array(out)


TEST_EDGES = np.array([-40, -24, -20, -16, -8, 0, 8, 16, 20, 24, 40], dtype=float)


def data_test(ts, results, layer):
    """Mean of (tof - cable constants - what the points predict at c) in bins of the measured point, per variant."""
    um = ts.um_t if layer == 0 else ts.um_m
    rows = {}
    any_r = next(iter(results.values()))
    rows["measured"] = tof_profile(um, any_r.test["measured"], TEST_EDGES)
    for split, r in results.items():
        rows[f"corrected_{split}"] = tof_profile(um, r.test["corrected"], TEST_EDGES)
        if split == "height":
            rows["shift_height"] = tof_profile(um, r.test["shift"], TEST_EDGES)
    return rows


def flatness(prof):
    m = np.isfinite(prof[:, 0]) & (prof[:, 1] > 0)
    if m.sum() < 2:
        return float("nan"), 0
    w = 1 / prof[m, 1] ** 2
    mean = np.sum(w * prof[m, 0]) / np.sum(w)
    return float(np.sum(w * (prof[m, 0] - mean) ** 2)), int(m.sum() - 1)


def plot_tof_vs_position(out, foot, ts, pads, results, layer):
    rows = data_test(ts, results, layer)
    name = pads.layer_names[layer]
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    c = 0.5 * (TEST_EDGES[1:] + TEST_EDGES[:-1])
    half = 20.0
    ax.axvspan(TEST_EDGES[0], -half, color=SHADE, zorder=0)
    ax.axvspan(half, TEST_EDGES[-1], color=SHADE, zorder=0)
    ax.axhline(0, color=MUTED, lw=0.7)
    styles = {"measured": (INK, "o", "as measured (points and path from the measured points)"),
              "corrected_equal": (SPLIT_COLOR["equal"], "s", "corrected: points from the posterior, equal ends"),
              "corrected_height": (SPLIT_COLOR["height"], "D", "corrected: points and time shift, split by pulse height")}
    for k, (col, mk, lab) in styles.items():
        if k not in rows:
            continue
        p = rows[k]
        chi2, ndf = flatness(p)
        off = {"measured": -0.6, "corrected_equal": 0.0, "corrected_height": 0.6}[k]
        ax.errorbar(c + off, 1000 * p[:, 0], yerr=1000 * p[:, 1], fmt=mk, ms=3.5, color=col, mec="white", mew=0.5,
                    elinewidth=0.8, capsize=0, label=f"{lab}: χ² {chi2:.0f}/{ndf} against flat")
    if "shift_height" in rows:
        p = rows["shift_height"]
        ax.plot(c, 1000 * p[:, 0], color=SPLIT_COLOR["height"], lw=0.9, ls="--",
                label="time shift the pulse-height split predicts (included in its points)")
    ax.set_xlim(TEST_EDGES[0], TEST_EDGES[-1])
    ax.set_xlabel(f"measured position along the {name} paddle (cm; bins {', '.join(f'{e:g}' for e in TEST_EDGES[1:-1])})")
    ax.set_ylabel("mean of  tof − cable constants − path/c  (ps)")
    mc.headroom(ax, 1.6)
    ax.legend(loc="upper center", fontsize=6.4)
    mc.title(ax, f"Data test: do tracks look faster when their {name} point is beyond the end?",
             "0 everywhere = the model explains it; the measured points make paths too long near and beyond the ends")
    mc.footer(fig, foot)
    _save(fig, out, f"tof_vs_position_{name}")


def pair_slope(ts, path_time, tof):
    pair = ts.pid_t * 1000 + ts.pid_m
    y = tof.copy()
    x = path_time.copy()
    for p in np.unique(pair):
        m = pair == p
        y[m] -= np.median(y[m])
        x[m] -= np.mean(x[m])
    core = np.abs(y) < 0.6
    slope = float(np.sum(x[core] * y[core]) / np.sum(x[core] ** 2))
    err = float(np.std(y[core]) / np.sqrt(np.sum(x[core] ** 2)))
    return slope, err, x, y, core


def plot_tof_vs_path(out, foot, ts, results):
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    edges = np.arange(-0.25, 0.2501, 0.05)
    c = 0.5 * (edges[1:] + edges[:-1])
    any_r = next(iter(results.values()))
    variants = [("measured", INK, "o", any_r.est["measured"]["s"] / cm.C_CM_PER_NS)]
    for split, r in results.items():
        variants.append((f"corrected, {cm.SPLIT_TEXT[split]}", SPLIT_COLOR[split], "s" if split == "equal" else "D",
                         r.tm_m_mean))
    ax.plot(edges, 1000 * edges, color=MUTED, lw=0.9, ls="--", label="slope 1: tracks at the speed of light")
    for k, (lab, col, mk, x) in enumerate(variants):
        slope, err, xx, yy, core = pair_slope(ts, x, ts.tof)
        prof = tof_profile(xx[core], yy[core], edges)
        ax.errorbar(c + (k - 1) * 0.004, 1000 * prof[:, 0], yerr=1000 * prof[:, 1], fmt=mk, ms=3.5, color=col,
                    mec="white", mew=0.5, elinewidth=0.8, capsize=0, label=f"{lab}: slope {slope:.2f} ± {err:.2f}")
    ax.set_xlabel("path/c − its paddle pair's mean (ns)")
    ax.set_ylabel("time of flight − its pair's median (ps)")
    ax.set_xlim(edges[0], edges[-1])
    ax.legend(loc="upper left", fontsize=6.6)
    mc.title(ax, "Data test: time of flight against path length inside each paddle pair",
             "a particle at speed v gives slope c/v ≥ 1; below 1: paths too long (positions) or times too short "
             "(timing); |res| < 0.6 ns")
    mc.footer(fig, foot)
    _save(fig, out, "tof_vs_path")


def plot_time_offsets(out, foot, pads, results):
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    x = np.arange(len(pads))
    q = pads.l0_offsets - np.nanmean(pads.l0_offsets[pads.top])
    ax.plot(x, 1000 * q, "x", color=MUTED, ms=5, label="L0's quoted constants (beta = 1 per paddle pair, not applied)")
    for k, (split, r) in enumerate(results.items()):
        ax.errorbar(x + (k - 0.5) * 0.2, 1000 * r.fit.o, yerr=1000 * r.fit.o_err, fmt="o", ms=3.5,
                    color=SPLIT_COLOR[split], mec="white", mew=0.5, elinewidth=0.8, capsize=0,
                    label=f"fitted, {cm.SPLIT_TEXT[split]}: time zero {1000 * r.fit.common:+.1f} ps")
    ax.axvline(len(pads.top) - 0.5, color=MUTED, lw=0.7)
    ax.axhline(0, color=MUTED, lw=0.6)
    ax.set_xticks(x)
    ax.set_xticklabels(pads.names, fontsize=6.5, rotation=90)
    ax.set_ylabel("time constant added to the paddle's times (ps)")
    ax.set_xlabel(f"paddle ({pads.layer_names[0]} | {pads.layer_names[1]}); only differences count: "
                  f"the {pads.layer_names[0]} paddles' mean is set to 0")
    mc.headroom(ax, 1.4)
    ax.legend(loc="upper right", fontsize=6.4)
    mc.title(ax, "Cable constants fitted with the speed distribution (one per paddle, for the whole run)",
             "time zero = mean of the middle paddles minus mean of the top ones")
    mc.footer(fig, foot)
    _save(fig, out, "time_offsets")


def plot_time_zero_profile(out, foot, results):
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    for split, r in results.items():
        prof = r.fit.profile
        if not prof:
            continue
        xs = 1000 * (np.array(prof["level_ns"]) - r.fit.common)
        ys = 2 * (r.fit.loglik - np.array(prof["loglik"]))
        ax.plot(xs, ys, "o-", ms=3.5, lw=1.0, color=SPLIT_COLOR[split],
                label=f"{cm.SPLIT_TEXT[split]}: best {1000 * r.fit.common:+.1f} ps")
    ax.axhline(1.0, color=MUTED, lw=0.8, ls="--")
    ax.set_yscale("symlog", linthresh=1.0)
    ax.set_ylim(0.0, None)
    ax.text(ax.get_xlim()[0], 1.05, " 1 σ", fontsize=6.5, color=MUTED, va="bottom")
    ax.set_xlabel("time zero (cable level middle − top) − the best one (ps)")
    ax.set_ylabel("−2 Δ log-likelihood")
    ax.legend(loc="upper center", fontsize=6.8)
    mc.title(ax, "How well the run fixes its time zero",
             "every point refits the speed distribution, the timing and the other cable constants")
    mc.footer(fig, foot)
    _save(fig, out, "time_zero_profile")


def plot_resolution(out, foot, ts, pads, results):
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    edges = np.arange(-30, 30.01, 2.5)
    c = 0.5 * (edges[1:] + edges[:-1])
    for split, r in results.items():
        for layer, ls in ((0, "-"), (1, "--")):
            um = ts.um_t if layer == 0 else ts.um_m
            sig = r.hit["sigma_t"] if layer == 0 else r.hit["sigma_m"]
            med = [np.median(sig[(um >= a) & (um < b)]) if np.sum((um >= a) & (um < b)) > 20 else np.nan
                   for a, b in zip(edges[:-1], edges[1:])]
            ax.plot(c, med, ls=ls, color=SPLIT_COLOR[split], lw=1.2,
                    label=f"{cm.SPLIT_TEXT[split]}, {pads.layer_names[layer]} layer")
    ax.axvspan(edges[0], -20, color=SHADE, zorder=0)
    ax.axvspan(20, edges[-1], color=SHADE, zorder=0)
    ax.set_xlim(edges[0], edges[-1])
    ax.set_ylim(0, None)
    ax.set_xlabel("measured position along the paddle (cm)")
    ax.set_ylabel("median position resolution σ_u (cm)")
    mc.headroom(ax, 1.4)
    ax.legend(loc="upper center", fontsize=6.6, ncol=2)
    mc.title(ax, "Position resolution of the hits, as each split of the time error gives it",
             "fitted per paddle from how far the points leak past the ends; L0's box-fit values: "
             f"{np.median(pads.sigma_l0):.2f} cm median")
    mc.footer(fig, foot)
    _save(fig, out, "resolution")


# =====================================================================
# simulation
# =====================================================================

def plot_sim_position(out, foot, ts, r, kind):
    t = ts.truth
    ut = np.concatenate([t["u_top"], t["u_middle"]])
    edges = np.arange(-20, 20.01, 2.0)
    c = 0.5 * (edges[1:] + edges[:-1])
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    for a in ("measured", "flat", "unfolded", "map"):
        e = np.concatenate([r.est[a]["u_top"], r.est[a]["u_middle"]])
        d = e - ut
        vals = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = (ut >= lo) & (ut < hi)
            vals.append(np.sqrt(np.mean(d[m] ** 2)) if kind == "error" else np.mean(d[m]))
        ax.plot(c, vals, "o-", ms=3, lw=1.1, color=COLORS[a], label=f"{LABEL[a]}: all "
                f"{np.sqrt(np.mean(d ** 2)) if kind == 'error' else np.mean(np.abs(d)):.2f} cm")
    if kind == "bias":
        ax.axhline(0, color=MUTED, lw=0.7)
    ax.set_xlim(-20, 20)
    ax.set_xlabel("true position along the paddle (cm; both layers)")
    ax.set_ylabel("rms of (estimate − truth) (cm)" if kind == "error" else "mean of (estimate − truth) (cm)")
    if kind == "error":
        ax.set_ylim(0, None)
    mc.headroom(ax, 1.4)
    ax.legend(loc="upper center", fontsize=6.6)
    mc.title(ax, f"Simulation: position {'error' if kind == 'error' else 'bias'} of each algorithm against the truth",
             f"Geant4 tracks blurred like the run ({cm.SPLIT_TEXT[ts.truth['split']]}), corrected with "
             f"{cm.SPLIT_TEXT[r.split]}" + ("; legend: mean |error|" if kind == "bias" else ""))
    mc.footer(fig, foot)
    _save(fig, out, f"sim_position_{kind}")


def plot_sim_positions(out, foot, ts, r):
    t = ts.truth
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    edges = np.arange(-32, 32.01, 1.0)
    ax.axvspan(edges[0], -20, color=SHADE, zorder=0)
    ax.axvspan(20, edges[-1], color=SHADE, zorder=0)
    _stairs(ax, np.concatenate([t["u_top"], t["u_middle"]]), edges, COLORS["truth"], LABEL["truth"], fill=True)
    _measured_points(ax, np.concatenate([r.est["measured"]["u_top"], r.est["measured"]["u_middle"]]), edges,
                     LABEL["measured"])
    for a in ("flat", "unfolded", "map"):
        _stairs(ax, np.concatenate([r.est[a]["u_top"], r.est[a]["u_middle"]]), edges, COLORS[a], LABEL[a])
    ax.set_xlim(edges[0], edges[-1])
    ax.set_xlabel("position along the paddle (cm; both layers)")
    ax.set_ylabel("points per cm")
    mc.headroom(ax, 1.4)
    ax.legend(loc="upper center", fontsize=6.6)
    mc.title(ax, "Simulation: where the corrected points end up, against the truth",
             "posterior means pile up a little inside the ends (each the best value alone); the map keeps the shape")
    mc.footer(fig, foot)
    _save(fig, out, "sim_positions")


def plot_sim_offsets(out, foot, pads, sims):
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    x = np.arange(len(pads))
    for k, (key, (ts, r)) in enumerate(sims.items()):
        tr = ts.truth["offsets"]
        d = 1000 * (r.fit.o - tr)
        ax.errorbar(x + (k - 1.5) * 0.15, d, yerr=1000 * r.fit.o_err, fmt="o", ms=3, elinewidth=0.7, capsize=0,
                    color=CATEGORICAL[k % len(CATEGORICAL)],
                    label=f"truth {cm.SPLIT_TEXT[key[0]]}, fit {cm.SPLIT_TEXT[key[1]]}: rms {np.sqrt(np.mean(d ** 2)):.1f} "
                          f"ps, time zero {1000 * (r.fit.common - (np.mean(tr[pads.middle]) - np.mean(tr[pads.top]))):+.1f} ps")
    ax.axhline(0, color=MUTED, lw=0.7)
    ax.axvline(len(pads.top) - 0.5, color=MUTED, lw=0.7)
    ax.set_xticks(x)
    ax.set_xticklabels(pads.names, fontsize=6.5, rotation=90)
    ax.set_ylabel("fitted − true cable constant (ps)")
    mc.headroom(ax, 1.6)
    ax.legend(loc="upper center", fontsize=6.0)
    mc.title(ax, "Simulation: the cable constants found again", "random true constants (σ 80 ps, time zero −50 ps)")
    mc.footer(fig, foot)
    _save(fig, out, "sim_time_offsets")
