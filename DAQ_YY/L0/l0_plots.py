#!/usr/bin/env python3
"""
l0_plots.py  -  L0 step 4 of the paddle muon analysis: quality plots and summary

Draws the L0 plots (one plot per file, in plots/) from the full intermediate files
of steps 1 and 2 (work/pulses.root, work/events.root: every waveform, hit and event
of the run, before step 3 kept the track events) and writes l0_summary.txt: the
main numbers of the run, then the summaries of steps 1 and 2. No calibration is
used: L0 shows the data as the DAQ recorded it and how the events were matched.

Usage:
    python3 l0_plots.py                        # asks for the L0 folder
    python3 l0_plots.py /path/to/run00073/L0

Plots (plots/<name>.png):
    setup_top_view         TOP view of the setup file: paddle names, readout ends with channel ids, the wall
    setup_3d               3D view of the setup file: the layers apart at their heights, A/B ends, the wall
    baseline_noise         baseline noise per channel of the pulses used (median, 68 % and 95 % ranges)
    event_types            events by the layers with a two-end hit (one dot per kind, log scale)
    layer_delay_<a>_<b>    time between two-end hits of two layers, +-1000 ns and a zoom of +-10 ns: the
                           coincidence peak against the event window
    rates_vs_time          two-end hit rate per layer and coincidence rate over the run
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

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "common"))
import muon_common as mc  # noqa: E402
from muon_common import INK, INK2, MUTED, AXIS, SURFACE, CATEGORICAL, FIT_COLOR, note, stairs, figure  # noqa: E402,F401


class Context(mc.PlotContext):
    """L0's full intermediate files (only the columns the plots use) and l0.root's information."""

    def __init__(self, folder, setup_path=None):
        pp = mc.need_file(folder, os.path.join(mc.WORK_DIR, mc.PULSES_FILE), "extract_pulses.py")
        ep = mc.need_file(folder, os.path.join(mc.WORK_DIR, mc.EVENTS_FILE), "build_events.py")
        lp = mc.need_file(folder, mc.L0_FILE, "l0_file.py")
        self.setup = mc.setup_of(folder, setup_path)
        self.info = mc.read_info(lp)
        self.pinfo = self.einfo = self.info              # l0.root's info holds what steps 1 and 2 recorded
        self.P = mc.read_tree(pp, "pulses", ["channel", "baseline_rms", "flags"])
        self.H = mc.read_tree(ep, "hits", ["layer", "kind", "t_ns"])
        self.E = mc.read_tree(ep, "events", ["t_ns", "n_layers_ab"]
                              + [f"n_ab_{layer.name}" for layer in self.setup.layers])
        self.run = self.info["run"]
        self.short = mc.short_run(self.run)
        self.span_s = self.info["span_ns"] * 1e-9
        raw = self.info.get("raw_files") or []
        more = f" + {len(raw) - 1} more file{'s' if len(raw) > 2 else ''}" if len(raw) > 1 else ""
        super().__init__(folder, f"{self.run}{more}  ·  setup {self.setup.name}  ·  {self.span_s:.1f} s  ·  L0")


# ---- pulse plots ----

def plot_baseline_noise(c):
    chans = sorted(int(k) for k in c.pinfo["channels"])
    fig, ax = figure(6.4, 0.32 * len(chans) + 1.3)
    y = np.arange(len(chans))[::-1]
    used = (c.P["flags"] & mc.REJECT_MASK) == 0
    for yi, ch in zip(y, chans):
        mine = c.P["channel"] == ch
        r = c.P["baseline_rms"][mine & used]
        if not len(r):
            continue
        q = np.percentile(r, [2.5, 16, 50, 84, 97.5])
        ax.plot([q[0], q[4]], [yi, yi], color=CATEGORICAL[0], lw=1.0, solid_capstyle="round")
        ax.plot([q[1], q[3]], [yi, yi], color=CATEGORICAL[0], lw=4.0, solid_capstyle="round", alpha=0.45)
        ax.plot(q[2], yi, "o", ms=5, color=CATEGORICAL[0], mec=SURFACE, mew=1.2)
        ax.text(1.02, yi, f"{q[2]:5.1f} {len(r):>7} of {int(mine.sum()):>7}", transform=ax.get_yaxis_transform(),
                va="center", fontsize=7, color=INK2, family="monospace")
    ax.text(1.02, len(chans) - 0.3, "median    used of records", transform=ax.get_yaxis_transform(), va="bottom",
            fontsize=7, color=INK2, family="monospace")
    limit = float(c.pinfo["pulse_settings"]["max_baseline_rms"])
    ax.axvline(limit, color=MUTED, lw=0.9, ls="--")
    ax.set_yticks(y, [f"ch{ch}  {c.setup.channel_label(ch)}" for ch in chans])
    ax.set_xlabel("baseline noise of each pulse used (rms of its raw baseline samples, ADC)")
    ax.set_xlim(0, None)
    ax.set_ylim(-0.7, len(chans) - 0.3)
    ax.grid(axis="y", visible=False)
    mc.title(ax, f"Baseline noise per channel: {c.short}")
    mc.caption(ax, "Dot = median, thick line = 68 %, thin line = 95 % of the pulses used; rejected records (noise "
                   "bursts, too low, no edge) are left out. Right: the median (ADC), then the pulses used of all the "
                   f"channel's records. Dashed: the NOISY flag ({limit:g} ADC; such pulses are kept). Raw samples "
                   "before the pulse, not filtered; the digitiser alone gives about 2.2 ADC (sync runs 39-50).")
    c.save(fig, "baseline_noise")


# ---- event plots ----

def event_quality(c):
    """From the events to what L0 keeps, each with its count, for l0_summary.txt: [(label, count, kind)]; kind
    'step' for the chain, 'kept' for the events l0.root keeps."""
    E, s = c.E, c.setup
    names = [layer.name for layer in s.layers]
    n_ab = sum(E[f"n_ab_{nm}"].astype(np.int64) for nm in names)
    kept = c.info.get("kept", {})
    both = " and ".join(names) if len(names) == 2 else "two layers or more"
    rows = [("all events", len(E["t_ns"]), "step"),
            ("a paddle seen at both ends", int((n_ab >= 1).sum()), "step"),
            (f"both ends in the {both} layers" if len(names) == 2 else f"both ends in {both}",
             int((E["n_layers_ab"] >= 2).sum()), "step"),
            ("kept: hits (either end) in two layers or more", int(kept.get("events_layers", 0)), "kept"),
            ("kept: two-end hits side by side in one layer only", int(kept.get("events_neighbours_only", 0)), "kept")]
    return rows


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
    mc.points(ax, dts, bins, label=f"{len(dts)} pairs of two-end hits")
    chance = len(t1) * len(t2) * width * 1e-9 / c.span_s
    if chance >= 0.05:
        ax.axhline(chance, color=FIT_COLOR, lw=1.2, label=f"chance level: {chance:.2g} pairs per bin")
    for w in (-window, window):
        ax.axvline(w, color=MUTED, lw=0.8, ls="--")
    ax.set_yscale("log")
    ax.set_xlim(-span, span)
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
    mc.points(az, near, zb, label=f"{len(near)} pairs within ±10 ns")
    az.set_xlim(-10, 10)
    az.set_ylim(0, None)
    mc.headroom(az, 1.35)
    az.set_xlabel(f"t({lb.name}) - t({la.name}) of two-end hits (ns)")
    az.set_ylabel(f"pairs per {zw:g} ns")
    az.legend(loc="upper right")
    az.set_title("zoom: the peak of particles crossing both layers", loc="left", fontsize=8, color=INK2)
    n_far = int((np.abs(dts) > 10).sum())
    mc.caption(ax, f"Chance pairs: N1 × N2 × bin / T = {chance:.2g} per {width:g}-ns bin (N1, N2 two-end hits of the "
                   f"layers, T the run time): {chance * 2 * span / width:.1f} expected over ±{span:g} ns, "
                   f"{chance * 2 * window / width:.2g} inside the event window. Seen beyond ±10 ns: {n_far} pairs, "
                   "some of them later hits of the same particle (e.g. the decay of a stopped muon).")
    dz = abs(np.mean([p.z for p in la.paddles]) - np.mean([p.z for p in lb.paddles]))
    text = (f"Mean times (tA + tB)/2 of all the paddle pairs together, no offsets, no path lengths: not a time "
            f"resolution. Layers {dz:g} cm apart (setup file). An event with two hits in a layer gives two pairs.")
    if len(near):
        med = np.median(near)
        rob = 1.4826 * np.median(np.abs(near - med))
        text = (f"Median {med:+.2f} ns, robust σ {mc.to_ps(rob):.0f} ps (1.4826 × the median absolute deviation). "
                + text)
    slow = slow_edges(c, (la, lb))
    if slow:
        text += (f" Slow rising edges, so the 20 % time comes late (from the template start against the median "
                 f"channel's): {slow}. They make side peaks.")
    mc.caption(az, text)
    fig.text(0.125, 0.975, f"Time between the {la.name} and {lb.name} layers: {c.short}", ha="left", va="top",
             fontsize=9.5, color=INK)
    fig.text(0.125, 0.935, "every pair of two-end hits in the two layers; particles crossing both make the peak",
             ha="left", va="top", fontsize=8, color=INK2)
    c.save(fig, f"layer_delay_{la.name}_{lb.name}")


def slow_edges(c, layers):
    """The channels of these layers whose template starts >= 0.5 ns before the median channel's (a slower rising
    edge, so the 20 % time comes later), as 'P22-A +1.9 ns, ...'."""
    st = {int(k): (v.get("timing") or {}).get("template_start_ns") for k, v in c.info["channels"].items()}
    st = {k: v for k, v in st.items() if v is not None and np.isfinite(v)}
    med = np.median(list(st.values())) if st else 0.0
    mine = {ch for L in layers for p in L.paddles for ch in p.channels.values()}
    return ", ".join(f"{c.setup.channel_label(ch)} {med - v:+.1f} ns" for ch, v in sorted(st.items())
                     if ch in mine and med - v >= 0.5)


def plot_event_types(c):
    cats = c.einfo["categories"]
    names = sorted(cats, key=lambda k: (-1 if k == "one-end hits only" else k.count("+"), list(cats).index(k)))
    counts = np.array([cats[k] for k in names])
    fig, ax = figure(6.4, 0.38 * len(names) + 1.3)
    y = np.arange(len(names))[::-1]
    ax.plot(counts, y, "o", ms=6, color=CATEGORICAL[0], mec=SURFACE, mew=1.2)
    for yi, k in zip(y, counts):
        ax.text(k, yi, f"    {k}  ({k / c.span_s:.3g} Hz)", va="center", fontsize=7, color=INK2)
    ax.set_yticks(y, names)
    ax.set_xscale("log")
    pos = counts[counts > 0]
    ax.set_xlim(pos.min() / 3 if len(pos) else 0.5, pos.max() * 8 if len(pos) else 10)
    ax.set_ylim(-0.7, len(names) - 0.3)
    ax.set_xlabel("events")
    ax.grid(axis="y", visible=False)
    mc.title(ax, f"Events by the layers with a two-end hit: {c.short}", f"{c.einfo['n_events']} events")
    mc.caption(ax, "Each event counted once, by the layers where a paddle fired at both ends (a two-end hit): 'top' = "
                   "two-end hits in the top layer only (the others may have one-end hits); 'one-end hits only' = no "
                   "paddle fired at both ends. Statistical errors (√N) are smaller than the dots.")
    c.save(fig, "event_types")


def plot_rates_vs_time(c):
    ab = c.H["kind"] == mc.HIT_AB
    nb = int(np.clip(c.span_s / 2, 4, 100))
    edges = np.linspace(0, c.span_s, nb + 1)
    width = edges[1] - edges[0]
    fig, ax = figure()
    top, w = 1.0, width
    for layer in c.setup.layers:
        t = c.H["t_ns"][ab & (c.H["layer"] == layer.index)] * 1e-9
        k, _ = np.histogram(t, bins=edges)
        down, up = mc.poisson_band(k)
        ax.errorbar(0.5 * (edges[1:] + edges[:-1]), k / width, yerr=[down / width, up / width], fmt="o", ms=3,
                    color=mc.layer_color(layer.index), mec=SURFACE, mew=0.6, elinewidth=0.8, capsize=0,
                    label=f"{layer.name} layer, two-end hits ({len(t) / c.span_s:.2f} Hz)")
        top = max(top, (k / width).max())
    multi = c.E["n_layers_ab"] >= 2
    tc = c.E["t_ns"][multi] * 1e-9
    if len(tc):
        nc = int(np.clip(len(tc) // 5, 1, nb))
        ec = np.linspace(0, c.span_s, nc + 1)
        k, _ = np.histogram(tc, bins=ec)
        w = ec[1] - ec[0]
        down, up = mc.poisson_band(k)
        ax.errorbar(0.5 * (ec[1:] + ec[:-1]), k / w, xerr=0.5 * w, yerr=[down / w, up / w], fmt="o", ms=4,
                    color=INK, mec=SURFACE, mew=1.0, elinewidth=0.9, capsize=0,
                    label=f"coincidences, two layers or more ({len(tc) / c.span_s:.2f} Hz)")
    ax.set_xlabel("time in the run (s)")
    ax.set_ylabel("rate (Hz)")
    ax.set_xlim(0, c.span_s)
    ax.set_ylim(0, top * 1.55)
    ax.legend(loc="upper center", ncol=2)
    mc.title(ax, f"Rates over the run: {c.short}")
    mc.caption(ax, f"Bins of {width:.0f} s" + (f" ({w:.0f} s for the coincidences)" if abs(w - width) > 0.5 else "")
                   + "; error bars: Poisson 68 %. Two-end hit = a paddle fired at both ends; coincidence = an event "
                     "with two-end hits in two layers or more.")
    c.save(fig, "rates_vs_time")


# ---- summary ----

def headline(c):
    s, info = c.setup, c.info
    lines = [f"L0 of the paddle muon analysis: {c.run}", "=" * (38 + len(c.run)), ""]
    conf = info.get("conf") or {}
    raw = info.get("raw_files") or [info["raw_file"]]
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
    tot = info["totals"]
    rej = tot["records"] - tot["pulses_used"]
    lines.append(f"Pulses    : {tot['records']} waveforms, {tot['pulses_used']} used, {rej} rejected (mostly noise "
                 f"bursts); {tot['triggers']} triggers = distinct trigger time tags ("
                 + ", ".join(f"board {b} {n}" for b, n in sorted(tot["triggers_per_board"].items(), key=lambda x: int(x[0])))
                 + ")")
    ps = info["pulse_settings"]
    if ps.get("timing") == "fit":
        st = [v.get("timing") or {} for v in info["channels"].values()]
        n_fit = sum(x.get("fitted", 0) for x in st)
        n_x = sum(x.get("with_crossing", 0) for x in st)
        lines.append(f"Timing    : rising-edge template fit, samples {int(ps['fit_window'][0]):+d} .. "
                     f"{int(ps['fit_window'][1]):+d} ({100 * n_fit / max(n_x, 1):.2f} % of the pulses fitted, the rest "
                     f"keep the {float(ps['cfd_fraction']):.0%} crossing)")
    else:
        lines.append(f"Timing    : {float(ps['cfd_fraction']):.0%} crossing between two samples")
    noise = [v.get("median_baseline_rms") for v in info["channels"].values() if v.get("median_baseline_rms")]
    if noise:
        lines.append(f"Noise     : median baseline rms {min(noise):.1f}-{max(noise):.1f} ADC over the channels "
                     f"(baseline_noise.png)")
    for p in s.paddles:
        e = info["paddles"].get(p.name, {})
        thr = [f"{end} {info['channels'].get(str(chid), {}).get('threshold')}" for end, chid in p.channels.items()]
        lines.append(f"  {p.name:<6} two-end hits {e.get('AB', 0):>7} ({e.get('AB_rate_hz', float('nan')):.2f} Hz, "
                     f"{e.get('both_percent', float('nan')):.0f} % of its hits); DAQ thresholds (ADC) {', '.join(thr)}")
    lines.append("")
    lines.append(f"From the DAQ: {tot['records']} records = one per channel over its threshold; {tot['triggers']} "
                 f"triggers = distinct trigger times (records in the same 2 ns tick count once)")
    lines.append(f"  -> {tot['pulses_used']} pulses used -> {tot['hits']} hits (a paddle's two ends paired, or one end "
                 f"alone) -> {tot['events']} events (hits within {s.events['window_ns']:g} ns)")
    rows = event_quality(c)
    n_all = max(rows[0][1], 1)
    lines.append("Event quality (each step inside the one above; 'kept' = the events of l0.root):")
    for label, n, kind in rows:
        lines.append(f"  {label:<62}{n:>8}  {100 * n / n_all:7.3f} %")
    lines.append("")
    for key, co in info.get("coincidences", {}).items():
        lines.append(f"Coincid.  : {key}: {co['events']} events = {co['rate_hz']:.3f} ± "
                     f"{math.sqrt(co['events']) / c.span_s:.3f} Hz ({co['chance_calculated']:.2g} events expected "
                     f"by chance)")
    kept = info.get("kept", {})
    size = os.path.getsize(os.path.join(c.folder, mc.L0_FILE)) / 2 ** 20
    lines.append(f"l0.root   : {kept.get('events', 0)} events, {kept.get('hits', 0)} hits, {kept.get('pulses', 0)} "
                 f"pulses; edge table {kept.get('edges', 0)} two-end hits; {size:.1f} MiB")
    lines.append("")
    lines.append(f"Plots     : {len(c.made)} files in {c.plots}")
    return lines


def write_summary(c):
    parts = headline(c)
    for name in ("pulses_summary.txt", "events_summary.txt"):
        path = os.path.join(c.folder, name)
        if os.path.isfile(path):
            with open(path, encoding="utf-8") as f:
                parts += ["", "", f"---- {name} " + "-" * max(0, 60 - len(name)), "", f.read().rstrip()]
    path = os.path.join(c.folder, "l0_summary.txt")
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(parts) + "\n")
    print("\n".join(headline(c)))
    return path


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", nargs="?", default=None, help="L0 folder (asked for if left out)")
    ap.add_argument("--setup", default=None, help="Setup file (default: the one step 1 used)")
    args = ap.parse_args()
    folder = mc.ask_analysis_folder(args.folder, os.path.join(mc.WORK_DIR, mc.EVENTS_FILE), "build_events.py")
    run(folder, args.setup)


def run(folder, setup_path=None):
    """Step 4 for one L0 folder; returns the list of plot files."""
    c = Context(folder, setup_path)
    s = c.setup
    jobs = [("TOP view", lambda: c.save(mc.draw_top_view(s), "setup_top_view")),
            ("3D view", lambda: c.save(mc.draw_setup_3d(s), "setup_3d")),
            ("baseline noise", lambda: plot_baseline_noise(c))]
    for i, la in enumerate(s.layers):
        for lb in s.layers[i + 1:]:
            jobs.append((f"{la.name}-{lb.name} delay", lambda la=la, lb=lb: plot_layer_delay(c, la, lb)))
    jobs += [("event types", lambda: plot_event_types(c)), ("rates", lambda: plot_rates_vs_time(c))]
    bar = mc.Progress("L0 plots", len(jobs))
    for name, job in jobs:
        job()
        bar.update(1, name)
    bar.close()
    path = write_summary(c)
    print(f"Saved {len(c.made)} plots in {c.plots} and {path}")
    return c.made


if __name__ == "__main__":
    main()
