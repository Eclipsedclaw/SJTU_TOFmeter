#!/usr/bin/env python3
"""
lyso_mip_sim.py  -  the LYSO panel's muon peak in simulation: the reference energy of L3 muonic_xray's keV scale

muonic_xray.py turns the LYSO signal s (ADC x ns) into energy with a straight line through 0 and the muon peak: the
most probable s of straight through-going muons is set to the most probable energy such muons leave in the panel.
That energy comes from here, from Geant4 (known muon values only from simulation):
../../../simulation/scripts/lyso_mip_sim.sh runs sea-level cosmic muons (EXPACS spectrum, Guan zenith shape, no
Lu-176) through the setup (macro/geom_al_block_lyso.mac: the Al block and the 20 x 20 LYSO panel of 3 mm crystals
2 cm under it, the lead roof and walls, the three TOF stations).

Events, like the data's straight through-going muons in muonic_xray.py:
    one bar above --threshold (0.6 MeV, about half a muon's signal) in each TOF station (one particle), the top and
    the middle one crossed by the primary muon itself;
    the line through the top and the middle bar (their energy-weighted points) crosses the setup's LYSO object
    ([[objects]] LYSO of setups/<setup>.toml, at its middle height);
    the bottom bar's point lies within --straight-cm (4 cm) of where that line meets its height (a straight track);
    energy in the panel (all its pixels, the first microsecond) above 0.1 MeV.
Fit: muon_common.langaus_fit, the same Landau x Gauss fit (0.5 to 2 x the most frequent value) as muonic_xray.py's
fit of the data; its Landau's most probable value is the reference. The same fit of each muon's energy x cos(zenith)
(zenith from the top-middle line) gives the straight-down value, as a per-event angle correction would (0.2.0):
path_factor = most probable value along the muons' own paths / straight down. muonic_xray.py's muon point (since
0.9.0) is a measured straight-down value for 3 mm (the user's 6 mm LYSO paper, halved) times this path factor, since
the data's muons are not angle-corrected.

Usage (ROOT's environment, /usr/bin/python3):
    python3 lyso_mip_sim.py                    # the folder of lyso_mip_sim.sh for setup three_layer_2026-12-10
    python3 lyso_mip_sim.py <simulation folder> --setup three_layer_2026-12-10
Output:
    setups/simulation/<setup>_lyso_mip.toml   [lyso_mip] mpv_mev with its error, the fit's other numbers, the
                                              straight-down mpv_straight_mev and path_factor (0.2.0), the events,
                                              the simulation's folder and live time; muonic_xray.py reads it
    <simulation folder>/analysis/lyso_mip_sim_summary.txt
    <simulation folder>/analysis/plots/lyso_mip_sim.png   the panel energy of the selected muons with the fit
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import datetime
import glob
import math
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, os.pardir, os.pardir, "common")))
import muon_common as mc  # noqa: E402
from muon_common import INK, MUTED, CATEGORICAL  # noqa: E402
import muonic_xray as mx  # noqa: E402  (this folder: the reference's place, mip_path)

import matplotlib  # noqa: E402
matplotlib.use("Agg")

VERSION = "0.2.0"
SIM_ROOT = "/data/data/jiancheng/SJTU_TOFmeter-work/output/lyso_mip"
SETUP = "three_layer_2026-12-10"
SIM_Z_MIDDLE = 40.1         # cm: the simulation's middle TOF centre plane = z 0 of the DAQ_YY setups (x, y the same)
PANEL_MIN_MEV = 0.1         # energy in the panel that counts as a LYSO event
PANEL_WINDOW_NS = 1000.0    # the panel's deposits counted: the first microsecond of the event
BIN_MEV = 0.1


def lyso_box(setup):
    """The LYSO object's x and y edges and middle height in the simulation's frame."""
    objs = [o for o in setup.objects if o["kind"] == "detector" and "lyso" in o["name"].lower()]
    if len(objs) != 1:
        sys.exit(f"ERROR: setup {setup.name} needs exactly one [[objects]] of kind \"detector\" named LYSO")
    c, s = np.asarray(objs[0]["centre"], float), np.asarray(objs[0]["size"], float)
    return c[0] - 0.5 * s[0], c[0] + 0.5 * s[0], c[1] - 0.5 * s[1], c[1] + 0.5 * s[1], c[2] + SIM_Z_MIDDLE


def read(folder, box, threshold, straight_cm):
    """The selected muons' panel energy (MeV) and zenith angle (deg), the live time (s), the files and the counts."""
    files = sorted(glob.glob(os.path.join(folder, "mip_*.root")))
    if not files:
        sys.exit(f"ERROR: no mip_*.root in {folder} (run simulation/scripts/lyso_mip_sim.sh first)")
    x0, x1, y0, y1, zl = box
    energy, zenith, live = [], [], 0.0
    counts = dict.fromkeys(("events", "three", "own", "lyso", "straight", "panel"), 0)
    for path in files:
        f = mc.ROOT.TFile.Open(path)
        for r in f.Get("run"):
            live += float(r.live_time)
        for ev in f.Get("events"):
            counts["events"] += 1
            hits = {0: [], 1: [], 2: []}
            for i in range(len(ev.bar_st)):
                if ev.bar_e[i] > threshold and int(ev.bar_st[i]) in hits:
                    hits[int(ev.bar_st[i])].append(i)
            if any(len(v) != 1 for v in hits.values()):
                continue
            counts["three"] += 1
            a, b, c = hits[0][0], hits[1][0], hits[2][0]
            if int(ev.prim_top) != int(ev.bar_id[a]) or int(ev.prim_mid) != int(ev.bar_id[b]):
                continue
            counts["own"] += 1
            dz = ev.bar_z[a] - ev.bar_z[b]
            if dz <= 0:
                continue
            bx, by = (ev.bar_x[a] - ev.bar_x[b]) / dz, (ev.bar_y[a] - ev.bar_y[b]) / dz
            xl, yl = ev.bar_x[b] + bx * (zl - ev.bar_z[b]), ev.bar_y[b] + by * (zl - ev.bar_z[b])
            if not (x0 < xl < x1 and y0 < yl < y1):
                continue
            counts["lyso"] += 1
            xc, yc = ev.bar_x[b] + bx * (ev.bar_z[c] - ev.bar_z[b]), ev.bar_y[b] + by * (ev.bar_z[c] - ev.bar_z[b])
            if math.hypot(ev.bar_x[c] - xc, ev.bar_y[c] - yc) > straight_cm:
                continue
            counts["straight"] += 1
            e = sum(float(ev.czt_e[j]) for j in range(len(ev.czt_e)) if ev.czt_t[j] < PANEL_WINDOW_NS)
            if e <= PANEL_MIN_MEV:
                continue
            counts["panel"] += 1
            energy.append(e)
            zenith.append(math.degrees(math.atan(math.hypot(bx, by))))
        f.Close()
    return np.array(energy), np.array(zenith), live, files, counts


def geant4_version(folder):
    for log in sorted(glob.glob(os.path.join(folder, "log", "job*.log")))[:1]:
        with open(log, errors="replace") as f:
            for line in f:
                m = re.search(r"Geant4 version Name: (\S+)", line)
                if m:
                    return m.group(1)
    return "?"


def plot(ctx, e, fit, setup_name, live_h):
    fig, ax = mc.figure(6.4, 4.2)
    top = max(4.0 * fit["mpv"], float(np.percentile(e, 99)) * 1.1)
    bins = np.arange(0.0, top + BIN_MEV, BIN_MEV)
    counts, _ = mc.stairs(ax, e, bins, CATEGORICAL[0], label=f"simulated straight through-going muons: {len(e)}")
    lo, hi = fit["range"]
    u, f = mc.langaus_density(lo, hi, fit["mpv"], fit["xi"], fit["sigma"])
    keep = (u >= lo) & (u <= hi)
    ax.plot(u[keep], f[keep] * fit["n"] * BIN_MEV, color=INK, lw=1.2,
            label=f"Landau × Gauss fit, {lo:.2f}–{hi:.2f} MeV")
    ax.axvline(fit["mpv"], color=MUTED, lw=0.9, ls="--",
               label=f"most probable value: {fit['mpv']:.3f} ± {fit['mpv_err']:.3f} MeV")
    ax.set_xlim(0, bins[-1])
    mc.headroom(ax, 1.3)
    ax.set_xlabel("energy in the LYSO panel (MeV)")
    ax.set_ylabel(f"muons per {BIN_MEV * 1000:.0f} keV")
    ax.legend(loc="upper right", fontsize=7, frameon=False)
    mc.title(ax, "LYSO energy of straight through-going muons, simulation",
             f"Geant4, EXPACS cosmic muons through setup {setup_name} ({live_h:.2f} h)")
    sig = f"{fit['sigma']:.3f} ± {fit['sigma_err']:.3f}" if np.isfinite(fit["sigma_err"]) else f"{fit['sigma']:.3f}"
    mc.caption(ax, "Simulation (MC truth): energy deposited in all the panel's pixels, no light or electronics. Muons "
                   "as in the data: one bar above threshold in each TOF station, the line through the top and middle "
                   "bars crossing the LYSO, the bottom bar on that line. Fit: unbinned likelihood of a Landau "
                   f"(most probable value, width ξ = {mc.fmt_err(fit['xi'], fit['xi_err'], 3)} MeV) convolved with a "
                   f"Gaussian (σ = {sig} MeV: the spread of the paths through the 3 mm crystals), between 0.5 and 2 "
                   "times the most frequent value. Its most probable value is the reference that muonic_xray.py "
                   "sets the measured muon peak to (with 0) for its preliminary keV scale.")
    ctx.save(fig, "lyso_mip_sim")


def write_reference(path, fit, straight, info):
    lo, hi = fit["range"]
    text = (f"# LYSO muon (MIP) reference of setup {info['setup']} from simulation, for L3 muonic_xray's keV scale\n"
            f"# (muonic_xray.py 0.9.0 sets the most probable LYSO signal of straight through-going muons to the\n"
            f"# user's measured 6 mm LYSO value x 3/6 x path_factor, with 0 at 0; mpv_mev for comparison).\n"
            f"# Made {info['made']} by L3/muonic_xray/lyso_mip_sim.py {VERSION} from {info['folder']}\n"
            f"# ({info['files']} files, {info['live_h']:.2f} h of EXPACS cosmic muons, Geant4 {info['geant4']}):\n"
            f"# {fit['n_all']} straight through-going muons with energy in the panel, {fit['n']} in the fit range.\n"
            f"# Made by the script: do not edit by hand (run it again instead).\n\n"
            f"[lyso_mip]\n"
            f"mpv_mev = {fit['mpv']:.5f}         # Landau's most probable value of the Landau x Gauss fit\n"
            f"mpv_err_mev = {fit['mpv_err']:.5f}     # its statistical error\n"
            f"xi_mev = {fit['xi']:.5f}\n"
            f"sigma_mev = {fit['sigma']:.5f}\n"
            f"peak_mev = {fit['peak']:.5f}        # where the fitted curve is highest\n"
            f"mpv_straight_mev = {straight['mpv']:.5f}    # the same fit of each muon's energy x cos(zenith): "
            f"straight down\n"
            f"mpv_straight_err_mev = {straight['mpv_err']:.5f}\n"
            f"path_factor = {fit['mpv'] / straight['mpv']:.5f}         # mpv_mev / mpv_straight_mev: the muons' "
            f"slanted paths\n"
            f"median_mev = {info['median']:.5f}\n"
            f"events = {fit['n_all']}\n"
            f"events_in_fit = {fit['n']}\n"
            f"fit_range_mev = [{lo:.4f}, {hi:.4f}]\n"
            f"threshold_mev = {info['threshold']}\n"
            f"straight_cm = {info['straight_cm']}\n"
            f"live_time_h = {info['live_h']:.4f}\n"
            f"geant4 = \"{info['geant4']}\"\n"
            f"simulation = \"{info['folder']}\"\n"
            f"made = \"{info['made']}\"\n"
            f"script = \"lyso_mip_sim.py {VERSION}\"\n")
    tmp = f"{path}.{os.getpid()}.tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        f.write(text)
    os.replace(tmp, path)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", nargs="?", default=None,
                    help=f"Folder of the simulation's mip_*.root (default {SIM_ROOT}/<setup>)")
    ap.add_argument("--setup", default=SETUP, help=f"Setup (setups/<setup>.toml; default {SETUP})")
    ap.add_argument("--threshold", type=float, default=0.6, help="Bar energy that counts as a hit, MeV (0.6)")
    ap.add_argument("--straight-cm", type=float, default=4.0,
                    help="Largest distance of the bottom bar's point from the top-middle line, cm (4)")
    args = ap.parse_args()
    folder = os.path.realpath(args.folder or os.path.join(SIM_ROOT, args.setup))
    setup = mc.load_setup(os.path.join(mc.SETUPS, f"{args.setup}.toml"))
    e, zen, live, files, counts = read(folder, lyso_box(setup), args.threshold, args.straight_cm)
    fit = mc.langaus_fit(e)
    straight = mc.langaus_fit(e * np.cos(np.radians(zen)))      # each muon straight down (per-event angle correction)
    if fit is None or straight is None:
        sys.exit(f"ERROR: {len(e)} selected muons in {folder}: too few for the fit (run more jobs)")
    out = os.path.join(folder, "analysis")
    os.makedirs(out, exist_ok=True)
    live_h = live / 3600.0
    info = {"setup": setup.name, "folder": folder, "files": len(files), "live_h": live_h,
            "geant4": geant4_version(folder), "made": mc.now_text(), "median": float(np.median(e)),
            "threshold": args.threshold, "straight_cm": args.straight_cm}
    ctx = mc.PlotContext(out, f"{setup.name}  ·  L3 lyso_mip_sim.py {VERSION}  ·  {datetime.date.today():%Y-%m-%d}")
    plot(ctx, e, fit, setup.name, live_h)
    ref = mx.mip_path(setup.name)                   # where muonic_xray.py reads it
    os.makedirs(os.path.dirname(ref), exist_ok=True)
    write_reference(ref, fit, straight, info)
    steps = [("kept by the simulation (energy in the panel, a middle-TOF hit)", counts["events"]),
             (f"one bar above {args.threshold:g} MeV in each of the three TOF stations", counts["three"]),
             ("  the top and middle bars are the primary muon's own", counts["own"]),
             ("    the top-middle line crosses the LYSO object", counts["lyso"]),
             (f"      the bottom bar within {args.straight_cm:g} cm of the line (straight)", counts["straight"]),
             (f"        energy in the panel above {PANEL_MIN_MEV:g} MeV: the muon sample", counts["panel"])]
    lines = [f"lyso_mip_sim.py {VERSION}  ·  {info['made']}",
             f"Simulation: {folder} ({len(files)} files, {live_h:.3f} h of cosmic muons, Geant4 {info['geant4']})",
             f"Setup     : {setup.name}",
             "",
             "Events:"] + [f"  {text:76s} {n:8d}" for text, n in steps] + [
             "",
             f"Panel energy: median {np.median(e):.3f} MeV, mean {np.mean(e):.3f} MeV; zenith angle median "
             f"{np.median(zen):.1f} deg",
             f"Landau x Gauss fit ({fit['range'][0]:.3f} .. {fit['range'][1]:.3f} MeV, {fit['n']} muons): most "
             f"probable value {fit['mpv']:.4f} +- {fit['mpv_err']:.4f} MeV, xi {fit['xi']:.4f} MeV, sigma "
             f"{fit['sigma']:.4f} MeV, peak of the curve {fit['peak']:.4f} MeV"
             + "".join(f"; {k} at its limit" for k in fit.get("limits", [])),
             f"Straight down (each muon's energy x cos(zenith), the same fit): most probable value "
             f"{straight['mpv']:.4f} +- {straight['mpv_err']:.4f} MeV; path factor (along the muons' own paths / "
             f"straight down) {fit['mpv'] / straight['mpv']:.4f}"
             + "".join(f"; {k} at its limit" for k in straight.get("limits", [])),
             "",
             f"Reference written: {ref}",
             f"Plot: {os.path.join(ctx.plots, 'lyso_mip_sim.png')}"]
    text = "\n".join(lines) + "\n"
    with open(os.path.join(out, "lyso_mip_sim_summary.txt"), "w", encoding="utf-8") as f:
        f.write(text)
    print(text)


if __name__ == "__main__":
    main()
