#!/usr/bin/env python3
"""
trident_plots.py  -  step 2 of the trident candidate selection (L2): plots to look for patterns

Reads trident.root (trident_select.py) and draws one plot per file into plots/ of the trident folder.

Usage:
    python3 trident_plots.py /data/data/jiancheng/DAQ_yy_data/raw/run00073/trident
    python3 trident_plots.py /data/data/jiancheng/DAQ_yy_data/raw/run00073          # the same: the run folder

Plots (plots/<name>.png):
    cut_flow               the selection steps and their events, kept and rejected
    multiplicity_<a>_<b>   two-end hits per layer in the track events (layers a and b)
    time_in_layer          time between two hits of one layer: one group of particles, against unrelated
                           hits at random times (chance level from the hit rates)
    edge_test              the three tests of an edge double, on the events with two neighbouring hits in
                           a layer: summed signal, position along, slope across
    layer_signals          summed signal of each layer (top against middle), by class
    hit_signals            each hit's signal: single muons against the hits of the kept events
    paddle_pairs_<layer>   which paddles of a layer fire together in the candidates
    spread                 how far apart the hits of a layer lie, top against middle, in the candidates
    patterns               the kept events by pattern: hits side by side or apart
    kept_vs_time           kept events over the run (at least 10 time bins), against the single muons
Signals in MIP: sqrt(hA hB) / the paddle's muon peak (1 = a typical muon of the run).
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

import trident_common as tc
from trident_common import mc
from muon_common import INK, INK2, MUTED, GRID, AXIS, SURFACE, CATEGORICAL
from muon_common import note, stairs     # the shared plot helpers: the same look as L0-L2


class Context:
    """trident.root, loaded once."""

    def __init__(self, folder):
        self.folder = folder
        path = mc.need_file(folder, tc.SELECT_FILE, "trident_select.py")
        self.info = mc.read_info(path)
        self.E = mc.read_tree(path, "events")
        self.Hh = mc.read_tree(path, "hits")
        l0 = mc.current_path(self.info["l0_folder"])
        self.setup = mc.setup_of(l0) if os.path.isdir(l0) \
            else mc.load_setup(self.info["setup"]["path"])
        self.names = self.info["layers"]
        self.st = self.info["settings"]
        self.run = self.info["run"]
        self.short = mc.short_run(self.run)
        self.span_s = self.info["span_s"]
        self.per_h = 3600.0 / self.span_s
        self.plots = os.path.join(folder, tc.PLOTS_DIR)
        os.makedirs(self.plots, exist_ok=True)
        self.footer = f"{self.run}  ·  setup {self.setup.name}  ·  {self.span_s:.1f} s  ·  trident selection (L2)"
        cal = self.info.get("calibration")                # the paddles with poor timing (L1), in any of the runs
        paths = list(cal.values()) if isinstance(cal, dict) else cal if isinstance(cal, list) else [cal] if cal else []
        poor = set()
        for p in paths:
            p = mc.current_path(p)
            if p and os.path.isfile(p):
                poor |= {n for n, v in (mc.read_json(p).get("paddles") or {}).items() if v.get("timing_poor")}
        self.poor = [q.name for q in self.setup.paddles if q.name in poor]
        self.poor_index = [q.index for q in self.setup.paddles if q.name in poor]
        self.made = []

    def save(self, fig, name):
        mc.footer(fig, self.footer)
        path = os.path.join(self.plots, f"{name}.png")
        mc.save_figure(fig, path)
        self.made.append(path)

    def of(self, name):
        return self.E["cls"] == tc.CODE[name]

    def kept(self):
        return np.isin(self.E["cls"], list(tc.KEPT))


def cell_text(ax, x, y, n, frac):
    ax.text(x, y, f"{n:.0f}", ha="center", va="center", fontsize=7, color=SURFACE if frac > 0.55 else INK)


def count_grid(ax, grid, labels_x, labels_y, cbar_label):
    """Counts per cell of an integer grid (rows y, columns x), log colour, the number in each cell."""
    G = np.where(grid > 0, grid, np.nan)
    vmax = max(np.nanmax(G), 2) if np.isfinite(G).any() else 2
    norm = LogNorm(vmin=1, vmax=vmax)
    im = ax.imshow(G, origin="lower", cmap=mc.SEQUENTIAL, norm=norm, aspect="auto")
    for (iy, ix), n in np.ndenumerate(grid):
        if n > 0:
            cell_text(ax, ix, iy, n, norm(n))
    ax.set_xticks(range(len(labels_x)), labels_x)
    ax.set_yticks(range(len(labels_y)), labels_y)
    ax.grid(False)
    cb = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cb.set_label(cbar_label, color=INK2, fontsize=8)
    cb.outline.set_visible(False)


def plot_cut_flow(c):
    n = {name: int(c.of(name).sum()) for _, name, _, _ in tc.CLASSES}
    total = len(c.E["event"])
    rows = [("track events: a two-end hit in two layers or more", total, None),
            (f"late hit: separate time groups (gap > {c.st['pileup_gap_ns']:g} ns)", n["late_hit"], "late_hit"),
            ("single muon: one paddle per layer", n["single"], "single"),
            (f"dense: one paddle per layer, ≥ {c.st['dense_min_mip']:g} MIP in each", n["dense"], "dense"),
            ("edge double: one muon through two neighbours", n["edge"], "edge"),
            ("candidates: several hits in a layer, the rest", n["candidate"], "candidate")]
    fig, ax = plt.subplots(figsize=(8.4, 3.7))
    y = np.arange(len(rows))[::-1]
    for yi, (label, k, name) in zip(y, rows):
        kept = name in ("dense", "candidate")
        color = INK2 if name is None else tc.CLASS_COLOR[name]
        ax.barh(yi, max(k, 0.8), height=0.62, color=color, alpha=1.0 if kept or name is None else 0.5)
        state = "" if name is None else ("  KEPT" if kept else "  rejected")
        ax.text(max(k, 0.8), yi, f"  {k}  ({k * c.per_h:.1f} per hour){state}", va="center", fontsize=7.5,
                color=INK)
    ax.set_yticks(y, [r[0] for r in rows], fontsize=8)
    ax.set_xscale("log")
    ax.set_xlim(0.8, total * 25)
    ax.set_xlabel("events")
    ax.grid(axis="y", visible=False)
    kept = n["dense"] + n["candidate"]
    mc.title(ax, f"Trident selection, step by step: {c.short}",
             f"each class is a part of the track events; kept for the next level: {kept} "
             f"({kept * c.per_h:.0f} per hour)")
    c.save(fig, "cut_flow")


def plot_multiplicity(c, A, B):
    na, nb = c.E[f"n_ab_{A}"], c.E[f"n_ab_{B}"]
    top = int(min(max(na.max(), nb.max(), 2), 8))
    lo = 0 if (na == 0).any() or (nb == 0).any() else 1
    grid = np.zeros((top + 1 - lo, top + 1 - lo))
    np.add.at(grid, (np.clip(nb, lo, top) - lo, np.clip(na, lo, top) - lo), 1)
    labels = [str(k) if k < top else f"{k}+" for k in range(lo, top + 1)]
    fig, ax = plt.subplots(figsize=(6.6, 5.6))
    count_grid(ax, grid, labels, labels, "track events")
    ax.set_xlabel(f"two-end hits in the {A} layer")
    ax.set_ylabel(f"two-end hits in the {B} layer")
    other = [nm for nm in c.names if nm not in (A, B)]
    mc.title(ax, f"Two-end hits per layer in the track events: {c.short}")
    mc.caption(ax, f"{len(na)} track events. (1, 1): one paddle in each of these two layers (single muons, dense); "
                   "0: no two-end hit in that layer; other cells: several hits in a layer."
               + (f" The {', '.join(other)} layer is not shown here (any number of hits)." if other else ""))
    c.save(fig, f"multiplicity_{A}_{B}")


def layer_pairs_dt(c, skip=()):
    """|t_i - t_j| (crossing times) of every pair of two-end hits in one layer of one event; hits of the paddles
    in skip left out."""
    keep = ~np.isin(c.Hh["paddle"], list(skip))
    Hh = {k: v[keep] for k, v in c.Hh.items()}
    key = Hh["row"] * len(c.names) + Hh["layer"]
    order = np.lexsort((Hh["t_ns"], key))
    k, t = key[order], Hh["t_ns"][order]
    starts = np.flatnonzero(np.r_[True, k[1:] != k[:-1]])
    ends = np.r_[starts[1:], len(k)]
    out = [np.abs(t[s:e][:, None] - t[s:e][None, :])[np.triu_indices(e - s, 1)] for s, e in zip(starts, ends)
           if e - s > 1]
    return np.concatenate(out) if out else np.zeros(0)


def plot_time_in_layer(c):
    d = layer_pairs_dt(c, c.poor_index)
    n_poor = len(layer_pairs_dt(c)) - len(d)
    if not len(d):
        return
    window = float(c.info["window_ns"])
    width = 0.25
    bins = np.arange(0, window + width / 2, width)
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    mc.points(ax, d, bins, label=f"{len(d)} pairs of two-end hits in one layer (one event)")
    n_track = len(c.E["event"])
    chance = n_track * sum(c.info["rate_ab_hz"].values()) * 2 * width * 1e-9
    ax.axhline(chance, color=mc.FIT_COLOR, lw=1.2, ls="--",
               label=f"chance: a hit at an unrelated time, N(track events) × rate × 2 × bin = {chance:.2g} per bin")
    gap = float(c.st["pileup_gap_ns"])
    ax.axvline(gap, color=MUTED, lw=0.9, ls=":", label=f"pileup_gap_ns = {gap:g}: a larger gap starts a new time group")
    core = d[d < 2.0]
    far = int((d > gap).sum())
    cap = (f"One group (< 2 ns): {len(core)} pairs, robust σ {mc.to_ps(1.4826 * np.median(core)):.0f} ps. "
                   f"Beyond {gap:g} ns: {far} ({100 * far / len(d):.2f} %), by chance "
                   f"{chance * (window - gap) / width:.2g}: the late pairs are not unrelated particles (slow "
                   "particles, or timing)."
               + (f" Hits of {', '.join(c.poor)} (poor timing, L1: late edges) left out: {n_poor} pairs."
                  if n_poor else "")
           + (f" {int((d >= window).sum())} pairs beyond {window:g} ns not shown." if (d >= window).any() else ""))
    ax.set_yscale("log")
    ax.set_ylim(min(chance, 0.5) * 0.3, None)
    mc.headroom(ax, log=True)
    ax.set_xlim(0, window)
    ax.set_xlabel("|t1 − t2| of two hits of one layer: their crossing times (ns)")
    ax.set_ylabel(f"pairs per {width:g} ns")
    ax.legend(loc="upper right", fontsize=7)
    mc.title(ax, f"Time between two hits of one layer: {c.short}",
             "particles of one group cross within ~1 ns; unrelated hits would spread evenly over the event window")
    mc.caption(ax, cap)
    c.save(fig, "time_in_layer")


def plot_edge_test(c):
    E = c.E
    topo = (E["edge_layer"] >= 0) & ((E["edge_flags"] & tc.EDGE_NEIGHBOURS) > 0)
    if not topo.any():
        return
    edge = topo & c.of("edge")
    single = c.of("single")
    ref = np.concatenate([E[f"sum_mip_{nm}"][single & (E[f"n_ab_{nm}"] > 0)] for nm in c.names])  # layers with a hit
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.6))
    fig.subplots_adjust(wspace=0.26, top=0.8)
    # 1. summed signal
    ax = axes[0]
    bins = np.arange(0, 8.0 + 0.05, 0.1)
    stairs(ax, np.clip(E["edge_sum_mip"][topo], 0, 8 - 1e-9), bins, CATEGORICAL[0],
           label=f"{int(topo.sum())} events: two neighbours in one layer")
    stairs(ax, np.clip(E["edge_sum_mip"][edge], 0, 8 - 1e-9), bins, tc.CLASS_COLOR["edge"],
           label=f"{int(edge.sum())} of them edge doubles (all three tests)")
    if len(ref):
        w = np.full(len(ref), topo.sum() / len(ref))
        stairs(ax, np.clip(ref, 0, 8 - 1e-9), bins, MUTED, weights=w, wash=False,
               label="single muons: one paddle's signal\n(scaled to the same number)")
    cut = float(c.st["edge_max_mip"])
    ax.axvline(cut, color=INK, lw=0.9, ls="--", label=f"edge_max_mip = {cut:g}")
    ax.set_xlabel("summed signal of the two neighbours (MIP)")
    ax.set_ylabel("events per 0.1 MIP")
    ax.set_xlim(0, 8)
    ax.set_ylim(0, None)
    mc.headroom(ax, 1.55)
    ax.legend(loc="upper right", fontsize=6.8)
    ax.set_title("1. One muon shares one path: at most a muon's signal", loc="left", fontsize=8.5, color=INK)
    # 2. position along
    ax = axes[1]
    bins = np.arange(0, 8.0 + 0.1, 0.2)
    stairs(ax, np.clip(E["edge_du_sig"][topo], 0, 8 - 1e-9), bins, CATEGORICAL[0], label="two neighbours")
    stairs(ax, np.clip(E["edge_du_sig"][edge], 0, 8 - 1e-9), bins, tc.CLASS_COLOR["edge"], label="edge doubles")
    cut = float(c.st["edge_du_nsigma"])
    ax.axvline(cut, color=INK, lw=0.9, ls="--", label=f"edge_du_nsigma = {cut:g}")
    ax.set_xlabel("|position along, paddle 1 − paddle 2| / its error σ")
    ax.set_ylabel("events per 0.2 σ")
    ax.set_xlim(0, 8)
    ax.set_ylim(0, None)
    mc.headroom(ax, 1.45)
    ax.legend(loc="upper right", fontsize=6.8)
    ax.set_title("2. Both measure the same point along them", loc="left", fontsize=8.5, color=INK)
    # 3. slope across
    ax = axes[2]
    s = np.abs(E["edge_slope"][topo])
    need = float(np.nanmedian(E["edge_need"][topo]))
    err = float(np.nanmedian(E["edge_slope_err"][topo]))
    bins = np.arange(0, 2.0 + 0.02, 0.04)
    stairs(ax, np.clip(s, 0, 2 - 1e-9), bins, CATEGORICAL[0], label="two neighbours")
    stairs(ax, np.clip(np.abs(E["edge_slope"][edge]), 0, 2 - 1e-9), bins, tc.CLASS_COLOR["edge"], label="edge doubles")
    ax.axvline(need, color=INK, lw=0.9, ls="--", label=f"needed to cross the gap: gap / thickness = {need:.2f}")
    ax.axvspan(0, max(need - float(c.st["edge_slope_nsigma"]) * err, 0), color=GRID, alpha=0.7, lw=0,
               label=f"too near vertical to cross, even with {c.st['edge_slope_nsigma']:g} × its error ({err:.2f}, median)")
    ax.set_xlabel("|slope across the two paddles| (from the other layer's hit)")
    ax.set_ylabel("events per 0.04")
    ax.set_xlim(0, 2)
    ax.set_ylim(0, None)
    mc.headroom(ax, 1.55)
    ax.legend(loc="upper right", fontsize=6.8)
    ax.set_title("3. Inclined enough to pass from one paddle into the other", loc="left", fontsize=8.5, color=INK)
    fig.text(0.125, 0.975, f"Edge doubles: one muon through two neighbouring paddles? {c.short}", ha="left",
             va="top", fontsize=10, color=INK)
    fig.text(0.125, 0.935, f"{int(topo.sum())} events with two neighbouring two-end hits in one layer and one hit in "
             f"the other(s); an edge double passes all three tests: {int(edge.sum())}; the others stay candidates",
             ha="left", va="top", fontsize=8, color=INK2)
    c.save(fig, "edge_test")


def plot_layer_signals(c):
    if len(c.names) < 2:
        return
    A, B = c.names[0], c.names[1]
    E = c.E
    fig, ax = plt.subplots(figsize=(7.0, 6.2))
    styles = [("single", 2, 0.25, "o"), ("candidate", 7, 0.7, "o"), ("edge", 9, 0.9, "s"),
              ("dense", 12, 0.95, "o"), ("late_hit", 16, 1.0, "D")]
    NOHIT = 0.06                                   # where an event without a two-end hit in the layer is drawn
    hi = 1.0
    for name, size, alpha, marker in styles:
        m = c.of(name)
        if not m.any():
            continue
        x = np.where(E[f"n_ab_{A}"][m] > 0, np.clip(E[f"sum_mip_{A}"][m], 0.1, None), NOHIT)
        y = np.where(E[f"n_ab_{B}"][m] > 0, np.clip(E[f"sum_mip_{B}"][m], 0.1, None), NOHIT)
        hi = max(hi, np.nanmax(x), np.nanmax(y))
        ax.scatter(x, y, s=size, alpha=alpha, marker=marker, color=tc.CLASS_COLOR[name], lw=0,
                   label=f"{name}: {int(m.sum())}", rasterized=name == "single", zorder=2 if name == "single" else 3)
    d = float(c.st["dense_min_mip"])
    ax.axvline(d, color=MUTED, lw=0.8, ls="--")
    ax.axhline(d, color=MUTED, lw=0.8, ls="--")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.045, hi * 1.6)
    ax.set_ylim(0.045, hi * 1.6)
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_ticks([NOHIT, 0.1, 1, 10] + ([100] if hi * 1.6 > 100 else []),
                       ["no hit", "0.1", "1", "10"] + (["100"] if hi * 1.6 > 100 else []))
    ax.axvline(0.08, color=GRID, lw=0.8)
    ax.axhline(0.08, color=GRID, lw=0.8)
    no_a, no_b = int((E[f"n_ab_{A}"] == 0).sum()), int((E[f"n_ab_{B}"] == 0).sum())
    ax.set_xlabel(f"summed signal in the {A} layer (MIP)")
    ax.set_ylabel(f"summed signal in the {B} layer (MIP)")
    ax.legend(loc="lower right", fontsize=7, markerscale=1.6)
    mc.title(ax, f"Signal of each layer, by class: {c.short}",
             "the two-end hits' √(hA·hB) / muon peak, summed over the layer; one dot per track event")
    other = [nm for nm in c.names if nm not in (A, B)]
    mc.caption(ax, f"Dashed: dense_min_mip = {d:g}; dense = one paddle per layer, above it in every layer with a hit. "
                   f"'no hit': no two-end hit in that layer ({no_a} events in the {A} layer, {no_b} in the {B} "
                   "layer); below 0.1 MIP drawn at 0.1."
                   + (f" The {', '.join(other)} layer is not shown (hit_signals)." if other else "")
                   + " Simulation (10 cm lead, other geometry): detectable tridents leave ~3 MIP in each layer.")
    c.save(fig, "layer_signals")


def plot_hit_signals(c):
    Hh, E = c.Hh, c.E
    cls_of_hit = E["cls"][Hh["row"]]
    fig, axes = plt.subplots(1, len(c.names), figsize=(6.2 * len(c.names), 4.4), sharey=True, squeeze=False)
    fig.subplots_adjust(wspace=0.08, top=0.8)
    fine, coarse = np.arange(0, 8.0 + 0.05, 0.1), np.arange(0, 8.0 + 0.25, 0.5)   # coarse: classes of < 2000 hits
    for L, (ax, nm) in enumerate(zip(axes[0], c.names)):
        for name, label in (("single", "single muons"), ("candidate", "hits of the candidates"),
                            ("dense", "hits of the dense events")):
            m = (Hh["layer"] == L) & (cls_of_hit == tc.CODE[name]) & np.isfinite(Hh["hmip"])
            if not m.any():
                continue
            v = np.clip(Hh["hmip"][m], 0, 8 - 1e-9)
            bins = coarse if m.sum() < 2000 else fine
            stairs(ax, v, bins, tc.CLASS_COLOR[name], weights=np.full(m.sum(), 0.1 / (bins[1] - bins[0]) / m.sum()),
                   wash=False, lw=1.3, label=f"{label}: {int(m.sum())} hits, median {np.median(Hh['hmip'][m]):.2f}"
                   + (" (0.5 MIP bins)" if bins is coarse else ""))
        ax.set_yscale("log")
        ax.set_xlim(0, 8)
        ax.set_xlabel("signal of one hit, sqrt(hA hB) / muon peak (MIP)")
        if L == 0:
            ax.set_ylabel("fraction of the class's hits per 0.1 MIP")
        ax.legend(loc="upper right", fontsize=7)
        ax.set_title(f"{nm} layer", loc="left", fontsize=8.5, color=INK2)
    fig.text(0.125, 0.975, f"Signal of each hit: single muons against the kept events: {c.short}", ha="left",
             va="top", fontsize=10, color=INK)
    fig.text(0.125, 0.935, "each class normalised to its own hits; a penetrating particle leaves about 1 MIP "
             "(Landau tail upwards), more where several particles share a paddle;\nthe last bin holds the hits "
             "above 8 MIP; a class of fewer than 2000 hits in 0.5 MIP bins (its fraction still per 0.1 MIP)",
             ha="left", va="top", fontsize=8, color=INK2)
    c.save(fig, "hit_signals")


def across_order(layer):
    return sorted(layer.paddles, key=lambda p: p.y if p.axis == "x" else p.x)


def plot_paddle_pairs(c, L):
    layer = c.setup.layers[L]
    pads = across_order(layer)
    pos = {p.index: k for k, p in enumerate(pads)}
    cand = np.flatnonzero(c.of("candidate"))
    if not len(cand):
        return
    Hh = c.Hh
    sel = np.isin(Hh["row"], cand) & (Hh["layer"] == L)
    rows, paddles = Hh["row"][sel], Hh["paddle"][sel]
    M = np.zeros((len(pads), len(pads)))
    order = np.argsort(rows, kind="stable")
    rows, paddles = rows[order], paddles[order]
    starts = np.flatnonzero(np.r_[True, rows[1:] != rows[:-1]])
    ends = np.r_[starts[1:], len(rows)]
    for s, e in zip(starts, ends):
        ks = sorted({pos[int(p)] for p in paddles[s:e] if int(p) in pos})
        for a in ks:
            M[a, a] += 1
            for b in ks:
                if b != a:
                    M[a, b] += 1
    names = [p.name for p in pads]
    fig, ax = plt.subplots(figsize=(7.0, 6.0))
    count_grid(ax, M, names, names, "candidate events")
    side = "y" if pads[0].axis == "x" else "x"
    ax.set_xlabel(f"{layer.name} layer paddle (across the layer, from −{side} to +{side})")
    ax.set_ylabel(f"{layer.name} layer paddle")
    mc.title(ax, f"{layer.name.capitalize()} layer: paddles that fire together in the candidates: {c.short}",
             "diagonal: candidates with a two-end hit in that paddle; off the diagonal: in both; neighbours lie "
             "next to the diagonal")
    c.save(fig, f"paddle_pairs_{layer.name}")


def plot_spread(c):
    if len(c.names) < 2:
        return
    A, B = c.names[0], c.names[1]
    cand = c.of("candidate")
    m = cand & (c.E[f"n_ab_{A}"] > 0) & (c.E[f"n_ab_{B}"] > 0)
    if not m.any():
        return
    pitch = {}
    for nm in (A, B):
        pads = across_order(next(L for L in c.setup.layers if L.name == nm))
        steps = [abs((q.y - p.y) if p.axis == "x" else (q.x - p.x)) for p, q in zip(pads, pads[1:])]
        pitch[nm] = float(np.median(steps)) if steps else 1.0
    ka = np.rint(np.nan_to_num(c.E[f"spread_cm_{A}"][m]) / pitch[A]).astype(int)
    kb = np.rint(np.nan_to_num(c.E[f"spread_cm_{B}"][m]) / pitch[B]).astype(int)
    top = int(max(ka.max(), kb.max(), 2))
    grid = np.zeros((top + 1, top + 1))
    np.add.at(grid, (kb, ka), 1)
    fig, ax = plt.subplots(figsize=(6.8, 5.8))
    count_grid(ax, grid, [str(k) for k in range(top + 1)], [str(k) for k in range(top + 1)], "candidate events")
    ax.set_xlabel(f"{A} layer: outermost hits apart, in paddles ({pitch[A]:.1f} cm each)")
    ax.set_ylabel(f"{B} layer: outermost hits apart, in paddles ({pitch[B]:.1f} cm each)")
    axes = {nm: next(L for L in c.setup.layers if L.name == nm).paddles[0].axis for nm in (A, B)}
    across = {nm: "y" if ax_ == "x" else "x" for nm, ax_ in axes.items()}
    mc.title(ax, f"How far apart the hits of a layer lie, in the candidates: {c.short}")
    mc.caption(ax, f"{int(m.sum())} candidates with two-end hits in both layers ({int((cand & ~m).sum())} without a "
                   f"hit in one of them not shown). 0 = one paddle hit in that layer, 1 = neighbouring paddles. The "
                   f"spread is measured across the paddles: along {across[A]} in the {A} layer, along {across[B]} "
                   f"in the {B} layer"
                   + (", so the two axes are different directions and the diagonal is no test of particles "
                      "spreading out." if across[A] != across[B] else "."))
    c.save(fig, "spread")


def plot_patterns(c, max_rows=14):
    kept = np.flatnonzero(c.kept())
    if not len(kept):
        return
    E = c.E
    counts = {}
    for r in kept:
        key = (tc.NAME[int(E["cls"][r])], tc.pattern_text([E[f"n_ab_{nm}"][r] for nm in c.names]))
        together = all(E[f"clusters_{nm}"][r] <= 1 for nm in c.names)
        counts.setdefault(key, [0, 0])
        counts[key][0 if together else 1] += 1
    keys = sorted(counts, key=lambda k: -sum(counts[k]))
    rest = keys[max_rows:]
    keys = keys[:max_rows]
    fig, ax = plt.subplots(figsize=(8.2, 0.36 * (len(keys) + bool(rest)) + 1.6))
    y = np.arange(len(keys))[::-1]
    a = np.array([counts[k][0] for k in keys], dtype=float)
    b = np.array([counts[k][1] for k in keys], dtype=float)
    ax.barh(y, a, height=0.62, color=CATEGORICAL[0], label="side by side in every layer")
    ax.barh(y, b, left=a, height=0.62, color=CATEGORICAL[6], label="apart in a layer (a gap between hit paddles)")
    for yi, k, n in zip(y, keys, a + b):
        ax.text(n, yi, f"  {int(n)} ({n * c.per_h:.1f}/h)", va="center", fontsize=7, color=INK)
    labels = [f"{name} {pat}" for name, pat in keys]
    ax.set_yticks(y, labels, fontsize=8)
    ax.set_xlim(0, max(a + b) * 1.25)
    ax.set_xlabel("kept events")
    ax.grid(axis="y", visible=False)
    ax.legend(loc="lower right", fontsize=7)
    sub = (f"pattern = two-end hits per layer ({' + '.join(c.names)})"
           + (f"; {sum(sum(counts[k]) for k in rest)} more events in {len(rest)} rarer patterns" if rest else ""))
    mc.title(ax, f"Kept events by pattern: {c.short}", sub)
    c.save(fig, "patterns")


def plot_kept_vs_time(c, bin_s=600.0):
    E = c.E
    kept = c.kept()
    if not kept.any():
        return
    nbin = max(int(round(c.span_s / bin_s)), 10)
    bin_s = c.span_s / nbin
    bins = np.linspace(0, c.span_s, nbin + 1)
    k, _ = np.histogram(E["t_s"][kept], bins=bins)
    s, _ = np.histogram(E["t_s"][c.of("single")], bins=bins)
    centres = 0.5 * (bins[1:] + bins[:-1]) / 60
    expect = s * k.sum() / max(s.sum(), 1)
    down, up = mc.poisson_band(k)
    fig, ax = plt.subplots(figsize=(7.6, 4.2))
    ax.errorbar(centres, k, yerr=[down, up], fmt="o", ms=4, color=INK, mec=SURFACE, mew=1.0, elinewidth=0.9,
                capsize=0, label=f"kept events (dense + candidates): {int(k.sum())}", zorder=4)
    ax.stairs(expect, bins / 60, baseline=None, color=tc.CLASS_COLOR["single"], lw=1.3,
              label="single muons in the same bins, scaled to the kept total")
    with np.errstate(divide="ignore", invalid="ignore"):
        chi2 = float(np.nansum((k - expect) ** 2 / np.where(expect > 0, expect, np.nan)))
    ax.set_xlim(0, c.span_s / 60)
    ax.set_ylim(0, None)
    mc.headroom(ax, 1.4)
    ax.set_xlabel("time into the run (min); several runs: one after the other")
    ax.set_ylabel(f"events per {bin_s / 60:.3g} min")
    ax.legend(loc="upper right", fontsize=7.5)
    mc.title(ax, f"Kept events over the run: {c.short}",
             "a burst or a drift that the muons do not show would point to noise or the environment")
    mc.caption(ax, f"A constant ratio kept / single gives χ² {chi2:.1f} for {nbin - 1} degrees of freedom.")
    c.save(fig, "kept_vs_time")


def run(folder):
    """Step 2 for one trident folder; returns the list of plot files."""
    c = Context(folder)
    jobs = [("cut flow", lambda: plot_cut_flow(c))]
    for a, b in zip(c.names, c.names[1:]):
        jobs.append((f"multiplicity {a}-{b}", lambda a=a, b=b: plot_multiplicity(c, a, b)))
    jobs += [("time in layer", lambda: plot_time_in_layer(c)), ("edge test", lambda: plot_edge_test(c)),
             ("layer signals", lambda: plot_layer_signals(c)), ("hit signals", lambda: plot_hit_signals(c))]
    for L, nm in enumerate(c.names):
        jobs.append((f"paddle pairs {nm}", lambda L=L: plot_paddle_pairs(c, L)))
    jobs += [("spread", lambda: plot_spread(c)), ("patterns", lambda: plot_patterns(c)),
             ("kept vs time", lambda: plot_kept_vs_time(c))]
    bar = mc.Progress("Trident plots", len(jobs))
    for name, job in jobs:
        job()
        bar.update(1, name)
    bar.close()
    print(f"Saved {len(c.made)} plots in {c.plots}")
    return c.made


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", help="The trident folder (with trident.root), or the run folder")
    args = ap.parse_args()
    folder = os.path.realpath(os.path.expanduser(args.folder))
    if not os.path.isfile(os.path.join(folder, tc.SELECT_FILE)):
        folder = tc.default_out(tc.find_run(folder))
    run(folder)


if __name__ == "__main__":
    main()
