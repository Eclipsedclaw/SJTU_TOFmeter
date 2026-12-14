#!/usr/bin/env python3
"""
slow_muon_compare.py  -  slow muons in the measured time of flight, against the simulation

Time of flight tells the speed of a muon only when it is slow: over the 30 cm between the layers a 30 MeV muon
arrives ~650 ps after light, a 1 GeV muon 5 ps, and the measurement's resolution is ~300 ps. So the data cannot
give an energy spectrum, but slow muons leave a mark: the measurement error spreads the arrival times evenly to
both sides of the fast muons' peak, while slow muons can only arrive LATE. The late side minus the mirrored early
side counts them. This script compares that count, window by window, with Geant4 simulations of the setup
(SJTU_TOFmeter simulation, scripts/slow_muon_tof.sh: sea-level muons, EXPACS or Guan spectrum, the lead roof and
walls; by default no concrete above, the building's effect being unknown), passed through the same selection and
blurred with the measured resolution.

Data (L1 results of ../../L1/run_l1.py, only read; the tracks fitted as L2 muons fits them,
../../common/tracking.py): the clean tracks (one paddle per layer, every hit within 3 sigma of its paddle) with
zenith < --theta-max (35 deg); dt = time of flight - s/c, as measured (no time offsets), relative to
each paddle pair's own median (--center pair, the default: the pairs' cable delays differ by ~0.1-0.2 ns and would
make the mixture lopsided) or to the median of all (--center global). Simulation: events with one bar above --threshold (0.6 MeV, ~half a muon's signal) in the top and in
the middle layer, both crossed by the primary muon, and zenith < --theta-max; its true delay delta = (t_middle - t_top) - s/c (>= 0 for a particle
going down at v <= c), blurred with the data's resolution in two ways: a Gaussian of the data's robust sigma, and
the data's own early side mirrored (the resolution as measured, tails included). Each simulation is scaled to the
number of data tracks, so only the SHAPE (the share of late arrivals) is compared; the absolute rates are printed
apart.

Usage:
    python3 slow_muon_compare.py /data/data/jiancheng/DAQ_yy_data/raw/run00073
    python3 slow_muon_compare.py RUN --sim expacs_c60=/data/data/jiancheng/SJTU_TOFmeter-work/output/slow_muon_tof/expacs_c60
    python3 slow_muon_compare.py RUN --min-mip-middle 1.8    # only tracks with >= 1.8 MIP in the middle layer
    python3 slow_muon_compare.py --multi 73-76               # several runs as one data set (their L1 results)
With --multi the runs' clean tracks are taken together, each run centred on its own pairs' medians (each run has its
own L1 calibration), read one run at a time; output in <data>/combined/runAAAAA-BBBBB/L2/slow_muons.
Output (default runNNNNN/L2/slow_muons; with --min-mip-middle M its subfolder middle_mip_M):
slow_muons_summary.txt and plots/ (one plot per file):
    dt_distribution     the measured dt of the clean tracks against each simulation, blurred the same way
    late_minus_early    late minus early tracks per window of the resolution: data against the simulations
    sim_energy          the simulated tracks' kinetic energy at the top layer: all, and those that arrive late
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import glob
import math
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, os.pardir, os.pardir, "common")))
import muon_common as mc  # noqa: E402
from muon_common import INK, INK2, MUTED, CATEGORICAL  # noqa: E402
import tracking  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

SIM_DIR = "/data/data/jiancheng/SJTU_TOFmeter-work/output/slow_muon_tof"
DEFAULT_SIMS = ["expacs_c0", "guan_c0"]          # no concrete: its effect is unknown (2026-12-11); _c60 with --sim
WINDOWS = [(1, 2), (2, 3), (3, 4), (4, 6)]      # in units of the data's robust sigma
FIT_FROM = 1                                    # the fit of a uses WINDOWS[1:] (2-6 sigma), where the simulated slow
                                                # muons are; 1-2 sigma is shown apart (the resolution's own skew)
MUON_MASS = 105.658                             # MeV


def label(name):
    model, _, c = name.partition("_c")
    return f"{'EXPACS' if model == 'expacs' else 'Guan' if model == 'guan' else model}, " + \
        (f"{c} cm concrete" if c and c != "0" else "no concrete")


def find_run(path):
    """The run folder of a path (the run folder, one of its level folders, or a file of the run) with its L1."""
    p = os.path.realpath(os.path.expanduser(path))
    run = (mc.run_folder_of(p) if os.path.isdir(p) else None) or (p if os.path.isdir(p) else mc.run_files(p).folder)
    if not mc.done(run, "L1"):
        sys.exit(f"ERROR: no L1 results in {mc.l1_of(run)}: run ../../L1/run_l1.py first")
    return run


def run_tracks(run):
    """The run's tracks as L2 muons fits them, from its L1 hits and calibration."""
    l1 = mc.l1_of(run)
    info1 = mc.read_info(os.path.join(l1, mc.L1_FILE))
    calib = mc.read_json(mc.calibration_of(l1, info1))
    return tracking.run_tracks(l1, mc.setup_of(mc.l0_of(run)), calib, 0)[0]


def data_tracks(runs, theta_max, center="pair", min_pair=20, min_mip=0.0):
    """data_tracks_run of every run (one run at a time), joined; the median is that of all the runs' dt."""
    parts = [data_tracks_run(r, theta_max, center, min_pair, min_mip) for r in runs]
    meds = np.array([m for _, m, _ in parts])
    ns = np.array([k for _, _, k in parts], dtype=float)
    return np.concatenate([r for r, _, _ in parts]), float(np.average(meds, weights=np.maximum(ns, 1)))


def data_tracks_run(run, theta_max, center="pair", min_pair=20, min_mip=0.0):
    """dt = tof - s/c of the clean tracks, relative to its centre: each paddle pair's own median ("pair": the 81
    pairs' cable delays differ by ~0.1-0.2 ns, and their mixture need not be symmetric), or the median of all
    ("global"); pairs with fewer than min_pair tracks take the global median. Returns (dt, median, tracks)."""
    T = run_tracks(run)
    ok = np.isfinite(T["tof_ns"]) & (T["flags"] == 0) & (T["theta_deg"] < theta_max)
    d = (T["tof_ns"] - T["tof_expected_ns"])[ok]
    centre = np.full(len(d), np.median(d))
    if center == "pair":
        pair = (T["paddle_top"] * 1000 + T["paddle_middle"])[ok]
        for p in np.unique(pair):
            m = pair == p
            if m.sum() >= min_pair:
                centre[m] = np.median(d[m])
    r = d - centre
    if min_mip > 0:      # slow muons lose energy faster (~2-3x a fast muon's signal): a sample rich in them
        r = r[T["hmip_middle"][ok] >= min_mip]
        r = r - np.median(r)                          # its own centre (bigger pulses may be timed a little earlier)
    return r, float(np.median(d)), len(d)


def two_end_efficiency(runs):
    """Per layer: of the muons that fired at least one end there (tagged by one two-end hit in the other layer), the
    share that fired both ends; misses muons that fired neither end. Counted run by run (L1's hits: L0 keeps every
    event where both layers fired), summed over the runs."""
    setup = mc.setup_of(mc.l0_of(runs[0]))
    if len(setup.layers) != 2:
        return {}
    both, one = np.zeros(2), np.zeros(2)
    for r in runs:
        H = mc.read_tree(os.path.join(mc.l1_of(r), mc.L1_FILE), "hits", ["layer", "kind", "event"])
        n_ev = int(H["event"].max()) + 1
        ab = H["kind"] == mc.HIT_AB
        count = {(L, k): np.bincount(H["event"][(H["layer"] == L) & (ab if k else ~ab)], minlength=n_ev)
                 for L in (0, 1) for k in (True, False)}
        del H
        for L in (0, 1):
            tag = count[(1 - L, True)] == 1
            both[L] += int((tag & (count[(L, True)] == 1) & (count[(L, False)] == 0)).sum())
            one[L] += int((tag & (count[(L, True)] == 0) & (count[(L, False)] == 1)).sum())
    return {setup.layers[L].name: both[L] / max(both[L] + one[L], 1) for L in (0, 1)}


def sim_tracks(folder, threshold, theta_max):
    """delta (ns), the primary's kinetic energy at the top layer (MeV), the live time (s) of a simulation folder."""
    files = sorted(glob.glob(os.path.join(folder, "slow_*.root")))
    if not files:
        sys.exit(f"ERROR: no slow_*.root in {folder}")
    deltas, ke, e_mid, live = [], [], [], 0.0
    for path in files:
        f = mc.ROOT.TFile.Open(path)
        for r in f.Get("run"):
            live += float(r.live_time)
        for ev in f.Get("events"):
            top = [i for i in range(len(ev.bar_st)) if ev.bar_st[i] == 0 and ev.bar_e[i] > threshold]
            mid = [i for i in range(len(ev.bar_st)) if ev.bar_st[i] == 1 and ev.bar_e[i] > threshold]
            if len(top) != 1 or len(mid) != 1:
                continue
            a, b = top[0], mid[0]
            # the primary muon's own bars: a bar's time is its first deposit but its position the energy-weighted
            # mean, which a secondary elsewhere in the bar pulls by tens of cm (delays down to -1.2 ns); ~5 % of the
            # tracks, secondaries of showers in the lead, fast and without a slow-muon mark
            if int(ev.prim_top) != int(ev.bar_id[a]) or int(ev.prim_mid) != int(ev.bar_id[b]):
                continue
            dx, dy, dz = (ev.bar_x[a] - ev.bar_x[b], ev.bar_y[a] - ev.bar_y[b], ev.bar_z[a] - ev.bar_z[b])
            if dz <= 0 or math.degrees(math.atan2(math.hypot(dx, dy), dz)) >= theta_max:
                continue
            s = math.sqrt(dx * dx + dy * dy + dz * dz)
            deltas.append((ev.bar_t[b] - ev.bar_t[a]) - s / mc.C_CM_PER_NS)
            ke.append(float(ev.top_ke))
            e_mid.append(float(ev.bar_e[b]))
        f.Close()
    deltas, ke, e_mid = np.array(deltas), np.array(ke), np.array(e_mid)
    fit = mc.moyal_fit(e_mid)
    mip = fit["mpv"] if fit else float(np.median(e_mid))
    return deltas, ke, live, len(files), e_mid / mip


def windows(x):
    """late, early and late - early counts of x (in units of sigma, relative to the centre) per window."""
    out = []
    for lo, hi in WINDOWS:
        late = int(((x > lo) & (x <= hi)).sum())
        early = int(((x < -lo) & (x >= -hi)).sum())
        out.append((late, early))
    return out


class Folded:
    """A simulation's true delays blurred with a symmetric resolution, computed exactly (no sampling): the blurred
    distribution's cdf(t) = mean over the tracks of R(t - delta_i), R the resolution's cdf; its centre is its median,
    as the data's centre is theirs."""

    def __init__(self, delta, resolution_cdf):
        self.delta = np.sort(np.asarray(delta, dtype=float))
        self.R = resolution_cdf
        lo, hi = self.delta[0] - 10.0, self.delta[-1] + 10.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if self.cdf(mid) < 0.5 else (lo, mid)
        self.centre = 0.5 * (lo + hi)

    def cdf(self, t):
        return float(np.mean(self.R(t - self.delta)))

    def per_track(self, a, b, sigma):
        """Each track's probability to be measured in (centre + a sigma, centre + b sigma]."""
        return self.R(self.centre + b * sigma - self.delta) - self.R(self.centre + a * sigma - self.delta)

    def late_minus_early(self, lo, hi, sigma, n):
        """Expected late - early tracks in the window for n tracks, and its error from the simulated statistics."""
        c = self.per_track(lo, hi, sigma) - self.per_track(-hi, -lo, sigma)
        return n * float(np.mean(c)), n * float(np.std(c)) / math.sqrt(len(c))

    def counts(self, edges_sigma, sigma, n):
        """Expected tracks per bin; the outer bins also hold everything beyond them (as the data's, clipped)."""
        inner = [self.cdf(self.centre + e * sigma) for e in edges_sigma[1:-1]]
        return n * np.diff(np.concatenate([[0.0], inner, [1.0]]))


def resolutions(sigma, early):
    """The two resolution models as cdfs (ns): a Gaussian of the data's robust sigma, and the data's early side
    mirrored (symmetric)."""
    from scipy.special import ndtr
    e = np.sort(np.abs(early))

    def empirical(t):
        t = np.asarray(t, dtype=float)
        return 0.5 + 0.5 * np.sign(t) * np.searchsorted(e, np.abs(t), side="right") / len(e)

    return {"gauss": lambda t: ndtr(np.asarray(t, dtype=float) / sigma), "emp": empirical}


def run(runs, out, sims, threshold, theta_max, center="pair", min_mip=0.0):
    """runs: one run folder, or several (--multi) taken as one data set."""
    runs = [runs] if isinstance(runs, str) else list(runs)
    setups = [mc.setup_of(mc.l0_of(r)) for r in runs]
    if len({st.name for st in setups}) > 1:
        sys.exit("ERROR: the runs were analysed with different setups (" + ", ".join(sorted({st.name for st in setups}))
                 + "): give runs of one setup")
    if len(setups[0].layers) != 2:           # tof_ns runs from the highest to the lowest point; the simulation and the
        sys.exit(f"ERROR: the slow-muon comparison is built for two layers (top -> middle times and the simulation's "
                 f"top -> middle delays); the setup {setups[0].name} has {len(setups[0].layers)}")
    os.makedirs(os.path.join(out, "plots"), exist_ok=True)
    infos = [mc.read_info(os.path.join(mc.l0_of(r), mc.L0_FILE)) for r in runs]
    span = sum(i["span_ns"] for i in infos) * 1e-9
    run_name = infos[0]["run"] if len(runs) == 1 else mc.combined_name(runs)
    short = mc.short_run(run_name) if len(runs) == 1 else run_name.split(" ")[0]
    l1s = [mc.l1_of(r) for r in runs]
    l0 = l1s[0] if len(runs) == 1 else f"{len(runs)} L1 folders ({', '.join(l1s)})"
    d, med = data_tracks(runs, theta_max, center, min_mip=min_mip)
    sigma = float(1.4826 * np.median(np.abs(d)))
    x = d / sigma
    # the resolution's half as measured (fast muons dominate), within 6 sigma: further out the early side holds
    # particles going up (time of flight about -s/c, ~ -7 sigma), not resolution
    early = d[(d < 0) & (d > -6 * sigma)]
    n = len(d)
    eff = two_end_efficiency(runs)
    data_w = windows(x)
    res = resolutions(sigma, early)
    lines = []

    def report(text=""):
        lines.append(text)
        print(text)

    report(f"Slow muons in the time of flight: {run_name}")
    report("=" * 60)
    report()
    report(f"Data: {l0}: {n} clean tracks (one paddle per layer, inside) with zenith < {theta_max:g} deg"
           + (f" and a middle-layer signal >= {min_mip:g} MIP (slow muons lose energy faster)" if min_mip > 0 else "")
           + f" in {span:.0f} s = {n / span:.3f} per s")
    report(f"  dt = tof - s/c: median {1000 * med:+.0f} ps (no time offsets); centred on "
           + ("each paddle pair's own median" if center == "pair" else "the median of all tracks")
           + f": robust sigma {mc.to_ps(sigma):.0f} ps")
    if eff:
        report("  two-end efficiency (one-end method): " + ", ".join(f"{k} {v:.3f}" for k, v in eff.items())
               + f" -> rate for perfect paddles about {n / span / np.prod(list(eff.values())):.3f} per s")
    results = {}
    for name, folder in sims:
        if not os.path.isdir(folder) or not glob.glob(os.path.join(folder, "slow_*.root")):
            report(f"Simulation {name}: no files in {folder}, skipped")
            continue
        delta, ke, live, nfiles, mip_mid = sim_tracks(folder, threshold, theta_max)
        if min_mip > 0:
            keep = mip_mid >= min_mip
            delta, ke = delta[keep], ke[keep]
        results[name] = {"delta": delta, "ke": ke, "live": live, "files": nfiles,
                         "folded": {k: Folded(delta, R) for k, R in res.items()}}
    report()
    report(f"Simulations ({SIM_DIR}): one bar > {threshold:g} MeV in each layer, zenith < {theta_max:g} deg; rate "
           "per s (perfect paddles), and the share of tracks with the given true delay")
    report(f"  {'simulation':<30}{'files':>6}{'tracks':>8}{'live s':>9}{'rate /s':>9}{'data/sim':>10}"
           f"{'delay>100ps':>13}{'>300ps':>9}{'T_top<60MeV':>13}")
    for name, r in results.items():
        rate = len(r["delta"]) / r["live"]
        corr = n / span / (np.prod(list(eff.values())) if eff else 1.0)
        report(f"  {label(name):<30}{r['files']:>6}{len(r['delta']):>8}{r['live']:>9.1f}{rate:>9.3f}{corr / rate:>10.2f}"
               f"{100 * np.mean(r['delta'] > 0.1):>12.2f}%{100 * np.mean(r['delta'] > 0.3):>8.2f}%"
               f"{100 * np.mean((r['ke'] >= 0) & (r['ke'] < 60)):>12.2f}%")
    report("  (data/sim: the data's rate for perfect paddles over the simulation's; 1 = the right muon flux)")
    report()
    report("Late minus early tracks per window of sigma (data: counts; simulations scaled to the data's tracks):")
    head = f"  {'window':<10}{'data late':>10}{'early':>8}{'late-early':>16}"
    for name in results:
        head += f"{label(name)[:22]:>24}"
    report(head)
    for k, (lo, hi) in enumerate(WINDOWS):
        late, early_n = data_w[k]
        row = f"  {f'{lo}-{hi} sigma':<10}{late:>10}{early_n:>8}{late - early_n:>+9} ± {math.sqrt(late + early_n):<5.0f}"
        for name, r in results.items():
            g, ge = r["folded"]["gauss"].late_minus_early(lo, hi, sigma, n)
            e, ee = r["folded"]["emp"].late_minus_early(lo, hi, sigma, n)
            row += f"{g:>+7.0f} ±{ge:<3.0f}/{e:>+6.0f} ±{ee:<3.0f} "
        report(row)
    report("  (each simulation: Gaussian resolution / the data's early side mirrored)")
    # one number per simulation: data excess = a x simulated excess (least squares over the windows, data errors)
    report()
    report("Size of the data's late excess against each simulation (a = 1: as simulated, 0: no slow muons; fit over "
           f"{WINDOWS[FIT_FROM][0]}-{WINDOWS[-1][1]} sigma with the data's statistical errors, both resolution models):")
    fits = {}
    for name, r in results.items():
        line = f"  {label(name):<30}"
        for key in ("gauss", "emp"):
            pred = [r["folded"][key].late_minus_early(lo, hi, sigma, n) for lo, hi in WINDOWS[FIT_FROM:]]
            s = np.array([p[0] for p in pred])
            y = np.array([w[0] - w[1] for w in data_w[FIT_FROM:]], dtype=float)
            v = np.array([w[0] + w[1] for w in data_w[FIT_FROM:]], dtype=float) + np.array([p[1] for p in pred]) ** 2
            if np.sum(s * s / v) > 0:
                a = float(np.sum(s * y / v) / np.sum(s * s / v))
                ea = float(1 / math.sqrt(np.sum(s * s / v)))
                chi2 = float(np.sum((y - a * s) ** 2 / v))
                fits[(name, key)] = (a, ea)
                line += f"  a = {a:5.2f} ± {ea:4.2f} (chi2 {chi2:4.1f}/{len(y) - 1})"
        report(line + "   [Gaussian | data's resolution]")
    report()
    report("A late excess can also come from a resolution that is not symmetric (e.g. small pulses timed late); the "
           "early side of the data shows the resolution only if the fast muons dominate it, which they do (>99 %).")
    with open(os.path.join(out, "slow_muons_summary.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    footer = f"{run_name}  ·  slow muons: data against the simulation  ·  zenith < {theta_max:g}°"
    plot_distribution(out, short, footer, x, results, sigma)
    plot_windows(out, short, footer, data_w, results, sigma, n)
    plot_energy(out, short, footer, results, sigma)
    print(f"Saved {os.path.join(out, 'slow_muons_summary.txt')} and 3 plots in {os.path.join(out, 'plots')}")


def sim_colors(results):
    return {name: CATEGORICAL[k % len(CATEGORICAL)] for k, name in enumerate(results)}


def plot_distribution(out, short, footer, x, results, sigma):
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    bins = np.arange(-8, 8.01, 0.25)
    k, edges = np.histogram(np.clip(x, -8, 8 - 1e-9), bins=bins)
    centres = 0.5 * (edges[1:] + edges[:-1])
    down, up = mc.poisson_band(k)
    m = k > 0
    ax.errorbar(centres[m], k[m], yerr=[down[m], up[m]], fmt="o", ms=3.5, color=INK, mec="white", mew=0.6,
                elinewidth=0.8, capsize=0, label=f"data: {len(x)} clean tracks", zorder=5)
    for name, col in sim_colors(results).items():
        h = results[name]["folded"]["emp"].counts(edges, sigma, len(x))
        ax.stairs(h, edges, color=col, lw=1.2, label=f"simulation: {label(name)}, blurred with the data's resolution")
    ax.set_yscale("log")
    ax.set_ylim(0.3, None)
    mc.headroom(ax, log=True)
    ax.set_xlim(-8, 8)
    ax.set_xlabel(f"(time of flight − s/c − median) / σ,  σ = {mc.to_ps(sigma):.0f} ps;  later →")
    ax.set_ylabel("tracks per 0.25 σ")
    ax.legend(loc="upper right", fontsize=6.8)
    mc.title(ax, f"Time of flight of the clean tracks against the simulation: {short}",
             "slow muons can only arrive late: they would lift the right side above the mirror of the left; "
             "outer bins hold the tracks beyond ±8 σ")
    mc.footer(fig, footer)
    mc.save_figure(fig, os.path.join(out, "plots", "dt_distribution.png"))


def plot_windows(out, short, footer, data_w, results, sigma, n):
    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    xs = np.arange(len(WINDOWS))
    y = np.array([w[0] - w[1] for w in data_w], dtype=float)
    e = np.sqrt([w[0] + w[1] for w in data_w])
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.errorbar(xs, y, yerr=e, fmt="o", ms=6, color=INK, mec="white", mew=0.8, elinewidth=1.0, capsize=0,
                label="data: late − early tracks", zorder=5)
    colors = sim_colors(results)
    off = np.linspace(-0.25, 0.25, max(len(results), 1))
    for (name, r), dx in zip(results.items(), off):
        pred = [r["folded"]["emp"].late_minus_early(lo, hi, sigma, n) for lo, hi in WINDOWS]
        ax.errorbar(xs + dx, [p[0] for p in pred], yerr=[p[1] for p in pred], fmt="D", ms=5, color=colors[name],
                    mec="white", mew=0.6, elinewidth=0.9, capsize=0, label=f"simulation: {label(name)}", zorder=4)
    ax.set_xticks(xs, [f"{lo}–{hi} σ" for lo, hi in WINDOWS])
    ax.set_xlim(-0.6, len(WINDOWS) - 0.4)
    ax.set_xlabel("window: how many σ later (or earlier) than the fast muons' peak")
    ax.set_ylabel("tracks: late − early (mirror)")
    ax.legend(loc="upper right", fontsize=7)
    mc.headroom(ax, 1.3)
    mc.title(ax, f"Slow muons: late minus early tracks: {short}",
             "0 = no slow muons; the simulations blurred with the data's own resolution and scaled to its tracks")
    mc.footer(fig, footer)
    mc.save_figure(fig, os.path.join(out, "plots", "late_minus_early.png"))


def plot_energy(out, short, footer, results, sigma):
    if not results:
        return
    name = next(iter(results))
    r = results[name]
    ke = r["ke"][r["ke"] >= 0]
    late = r["ke"][(r["ke"] >= 0) & (r["delta"] > sigma)]
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    bins = np.logspace(0, 6, 61)
    ax.hist(ke, bins=bins, histtype="step", color=CATEGORICAL[0], lw=1.3,
            label=f"all clean tracks ({len(ke)})")
    ax.hist(late, bins=bins, histtype="stepfilled", color=CATEGORICAL[1], alpha=0.7, lw=0,
            label=f"true delay > 1 σ ({mc.to_ps(sigma):.0f} ps): {len(late)}")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("simulated kinetic energy of the muon entering the top layer (MeV)")
    ax.set_ylabel("simulated tracks per bin")
    ax.legend(loc="upper right", fontsize=7.5)
    mc.title(ax, f"Which muons arrive late: simulation {label(name)}",
             "only muons below ~60 MeV are slow enough to be seen in the time of flight")
    mc.footer(fig, footer)
    mc.save_figure(fig, os.path.join(out, "plots", "sim_energy.png"))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", nargs="?", default=None, help="The run folder, its L1 folder, or a data file of the run")
    ap.add_argument("--multi", nargs="*", default=None, metavar="RUN", help=mc.MULTI_HELP)
    ap.add_argument("--sim", action="append", default=[], metavar="NAME=FOLDER",
                    help=f"A simulation folder (repeatable; default: {', '.join(DEFAULT_SIMS)} in {SIM_DIR})")
    ap.add_argument("--out", default=None, help="Output folder (default: runNNNNN/L2/slow_muons)")
    ap.add_argument("--threshold", type=float, default=0.6, help="Simulated bar energy counted as a hit, MeV (0.6)")
    ap.add_argument("--theta-max", type=float, default=35.0, help="Zenith cut for data and simulation, deg (35)")
    ap.add_argument("--min-mip-middle", type=float, default=0.0,
                    help="Only tracks with at least this middle-layer signal (MIP: x the muon peak; data: L1's hmip, "
                         "simulation: the bar energy over its own muon peak); 0 = all (default)")
    ap.add_argument("--center", choices=("pair", "global"), default="pair",
                    help="Centre the data on each paddle pair's median (default) or on the median of all tracks")
    args = ap.parse_args()
    sims = [tuple(s.split("=", 1)) for s in args.sim] or [(nm, os.path.join(SIM_DIR, nm)) for nm in DEFAULT_SIMS]
    if args.multi is not None:
        runs = mc.select_runs(([args.run] if args.run else []) + args.multi, need="L1")
        out = mc.combined_out(runs, "L2/slow_muons", args.out) if len(runs) > 1 else \
            (args.out or os.path.join(mc.level_of(runs[0], "L2"), "slow_muons"))
    elif args.run:
        runs = [find_run(args.run)]
        out = args.out or os.path.join(mc.level_of(runs[0], "L2"), "slow_muons")
    else:
        sys.exit("ERROR: give the run (or several with --multi)")
    if args.min_mip_middle > 0 and not args.out:                 # the slow-muon-rich sample in its own subfolder
        out = os.path.join(out, f"middle_mip_{args.min_mip_middle:g}")
    run(runs, os.path.realpath(out), sims, args.threshold, args.theta_max, args.center, args.min_mip_middle)


if __name__ == "__main__":
    main()
