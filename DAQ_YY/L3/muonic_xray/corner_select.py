#!/usr/bin/env python3
"""
corner_select.py  -  L3: choose the muonic X-ray events by hand from a corner plot of the muon candidates over the
Al block, as the simulation's analysis/muonic_xray_target_select.C does (its plot corner_after)

The idea: a negative muon that stops in the block makes its muonic X-rays at once, so they reach the LYSO panel at
the time of the muon's TOF track; the panel's own Lu-176 (and noise) comes at any time, and only a few of its events
fall by chance in the short prompt window of a track. The cuts then keep the tracks that look like a stopped muon.

The sample (the user, 2026-12-16): set 2 of L2 muonic's plot candidates_top_view, every accepted top + middle track
(one particle in each layer, the line onto the bottom layer inside its edges) that meets the block's top face within
the block's area + 10 cm, with a prompt LYSO event. One point per track.

Variables (their name in the cuts file; the simulation's counterpart in brackets, '-' for none):
  track     max(|x|, |y|) where the line meets the block's top face, from the block's centre (cm; its edge at 10)
            [track at the target: max(|x|, |y|) where the track crosses the target's centre plane]
  zenith    the zenith angle of the top-middle line (deg)                       [the track's zenith angle]
  top       the top-layer signal, x its paddle's measured muon peak (L1's hmip)  [top-TOF energy / its muon peak]
  middle    the middle-layer signal, the same                                   [middle-TOF energy / its muon peak]
  inv_beta  1/beta from the top to the middle layer: c x time of flight / path; none with a paddle of poor timing
            (L2's poor_time)                                                    [1 / its measured beta]
  energy    the prompt LYSO event's energy (keV), E = k x s on muonic_xray's scale (L3 lyso_energy's Lu-176);
            without four clean corners k x the corners that have a charge, so too low; none without a charge
                                                                                [the event's pixels summed]
  dt        the prompt LYSO event's time - the middle layer's time (ns), inside L2's prompt window      [-]
  bottom    hits in the bottom layer, two-end and one-end (3: 3 or more)        [a bottom-TOF hit: 0 or 1]
  delayed   the first later LYSO event, from the end of the prompt window up to 10 us after the track (L2's
            delayed window; us); none without                                   [-]
  corners   1: the prompt LYSO event has four clean corners, 0: not             [-]

Cuts: setups/<setup>_muonic.cuts, a line "name lo hi" per variable ('-': an open side), as the simulation's
analysis/cuts/*.cuts. A cut keeps lo <= value <= hi; a track without a value (none) fails a cut on that variable.
A missing file is written with every cut open (no cuts), to edit; the cut flow takes the cuts in the file's order.
Edit it, then run this script again (half a minute), or the combine (its step 7 runs muonic_xray and this).

The simulation (orange; --sim FILE, '--sim none' leaves it out): the TOFmeter skim of cosmic muons on the Al target
over the LYSO panel, the lab setup's run (output/lyso/analysis/al_lab, muonic_xray.SIM_DEFAULT, since 2026-12-18)
when it is there, else the 60 days with the 4 cm target 1 cm lower (al_60d); its events with a muonic X-ray of the target
(src bit 1) in a pixel within -5..+30 ns of the middle TOF, with the TOF trigger (top and middle), one per event.
Its top and middle energies are divided by the simulation's own muon peak of that layer (the most probable energy of
its triggered events with a bottom hit), so both read 'x the layer's muon peak'; its energy is the entry plus the
other pixels' energy (the panel's four corners add up every crystal). Its detector is not this one (each LYSO pixel
read out alone, its LYSO always recording, TOF stations of bars on a 4 cm pitch (4.2 cm in al_lab) with 300 ps
FWHM, a bottom hit 0 or 1): a guide, not a prediction.

Can the Al lines show? The summary, the corner plot's text and the cut flow give two rough numbers (a factor 2):
  Al X-ray events expected: the simulation's signal events a day x the TOF data's days (every run's first to last
      kept track) x the LYSO's live share for muons (L2: tracks crossing the panel 2 cm inside its edges that have a
      prompt LYSO event; a muon always gives one when the LYSO records); after a cut, x the share of the
      simulation's signal it keeps (cuts on the variables the simulation has)
  chance LYSO events expected (Lu-176 or noise in the prompt window): every accepted track in the block's area +
      10 cm, LYSO event or not (L2's 'tracks' there and its tree 'area_rest'; 0.1.3, before only those into the
      block: 40 % too few) x the LYSO events recorded a second x the window; after a cut on a track variable, of the
      tracks it keeps
  (after a cut the simulation cannot take, or on the LYSO event, the later numbers are upper limits)

Usage (ROOT's environment, /usr/bin/python3):
    python3 corner_select.py --multi 102-107 109-132              the runs' combined L2 muonic results
    python3 corner_select.py /data/data/jiancheng/DAQ_yy_data/combined/run_LYSO/L2/muonic
Options: --out DIR, --cuts FILE (default setups/<setup>_muonic.cuts), --sim FILE|none.
L3 muonic_xray.py runs it at its end with its own data (combine step 7, single-run step 5).
Output (L3/muonic_xray/corner, or --out):
    corner_select_summary.txt  the sample, the variables, the cuts, the cut flow, and the expected numbers
    corner_events.csv          every track of the sample: its variables, the cuts it passes, passes_all
    plots/ (one plot per file):
        corner            the variables in pairs (below the diagonal) and alone (on it): tracks passing every cut
                          ink, the others grey; what a cut rejects shaded; the simulation's signal orange
        cutflow           tracks left after each cut in turn, with the Al X-ray and chance events expected
        spectrum_before   the prompt LYSO energy, 20-500 keV in 5 keV bins, of the whole sample; Al lines dotted
        spectrum_after    the same after every cut
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import csv
import datetime
import math
import sys
import textwrap

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, os.pardir, os.pardir, "common")))
import muon_common as mc  # noqa: E402
from muon_common import INK, INK2, MUTED, CATEGORICAL  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.ticker import MaxNLocator  # noqa: E402

sys.path.insert(0, HERE)
import muonic_xray as mx  # noqa: E402  (the L2 file, the keV scale, the spectra)

VERSION = "0.1.5"
OUT_DIR = "corner"                     # in L3/muonic_xray: this script's results
CUTS_SUFFIX = "_muonic.cuts"           # setups/<setup>_muonic.cuts: the cuts, chosen by hand
AREA_MARGIN_CM = 10.0                  # set 2: the block's area + 10 cm (L2 muonic's TOP_VIEW_MARGIN_CM)
SIM_RUNS = (os.path.join(mx.SIM_DEFAULT, "xray_skim_slow.root"),          # the lab setup's run (2026-12-18),
            os.path.join(mx.SIM_ROOT, "al_60d", "xray_skim_slow.root"))   # else the 60-day run of 2026-11-06
SIM_DEFAULT = next((p for p in SIM_RUNS if os.path.isfile(p)), SIM_RUNS[-1])
SIM_WINDOW_NS = (-5.0, 30.0)           # the simulation's entries: in time with its middle TOF (as its corner plot)
SIM_BOTTOM_NS = (-5.0, 50.0)           # its bottom hit: this long around its middle TOF
SIM_PEAK_MEV = (0.3, 10.0)             # where its layers' muon peaks are looked for
SIM_PEAK_PER_DECADE = 200              # bins a decade for that (6 % bins found the same 1.09 MeV for both layers)
SIM_PEAK_SMOOTH = 9                    # bins of the running mean before the highest bin and the parabola through it
PASS_COLOR, FAIL_COLOR = INK, "#bdbdbd"
SIM_COLOR = CATEGORICAL[1]
SHADE_COLOR, SHADE_ALPHA = "#8c8c8c", 0.18
CONTOUR_SHARES = (0.5, 0.9)            # the simulation's contours enclose these shares of its signal events
CONTOUR_SMOOTH = 1.2                   # their smoothing: Gaussian sigma in bins of the 2-D histogram
JITTER = 0.28                          # integers and 'none': points spread this much (bin widths), to see them
PANEL_IN = 1.55                        # corner plot: inches per panel
SEED = 20261216                        # the spread of those points (the same picture every time)


# ---- the variables ----

def variable_specs(info, E):
    """The variables in the corner plot's order: key (the cuts file's name), label (axis), short (cut texts), unit,
    scale ('lin', 'log' or 'int'), lo, hi and nb (axis range and bins; int: the values 0..hi, plus: hi meaning hi or
    more), none (a bin for tracks without a value), sim (the simulation has it), lyso (a value of the LYSO event:
    no cut on it changes the chance events expected), what (summary)."""
    s = info.get("settings") or {}
    win = (info.get("lyso_offset") or {}).get("window")
    dt0, dt1 = (float(win[0]), float(win[1])) if win else (0.0, 60.0)
    dt0, dt1 = math.floor(dt0 * 2.0) / 2.0, math.ceil(dt1 * 2.0) / 2.0
    dly = float(s.get("delayed_us", 10.0)) + 0.25           # the delayed window ends at the offset + 10 us
    kev = bool(E.ok)
    return [
        dict(key="track", label="track at the block (cm)", short="track", unit="cm", scale="lin", lo=0.0, hi=20.0,
             nb=40, sim=True, what="max(|x|, |y|) where the line meets the block's top face, from its centre"),
        dict(key="zenith", label="zenith angle (deg)", short="zenith", unit="deg", scale="lin", lo=0.0, hi=60.0,
             nb=30, sim=True, what="the zenith angle of the top-middle line"),
        dict(key="top", label="top-layer signal\n(× muon peak)", short="top", unit="× peak", scale="log", lo=0.2,
             hi=20.0, nb=40, sim=True, what="the top-layer signal, x its paddle's measured muon peak (L1's hmip)"),
        dict(key="middle", label="middle-layer signal\n(× muon peak)", short="middle", unit="× peak", scale="log",
             lo=0.2, hi=20.0, nb=40, sim=True, what="the middle-layer signal, x its paddle's measured muon peak"),
        dict(key="inv_beta", label="1/β, top to middle", short="1/β", unit="", scale="lin", lo=0.4, hi=2.0, nb=40,
             none=True, sim=True, what="c x time of flight / path from the top to the middle layer; none with a "
             "paddle of poor timing"),
        dict(key="energy", label="LYSO energy (keV)" if kev else "LYSO signal s (ADC × ns)", short="LYSO energy",
             unit="keV" if kev else "ADC × ns", scale="log", lo=10.0 if kev else 5e3, hi=2e4 if kev else 1e7,
             nb=66, none=True, sim=kev, lyso=True, what="the prompt LYSO event, " + (
                 "E = k x s (without four clean corners k x the corners with a charge: too low)" if kev else
                 "s = P + Q + R + S as measured (no keV scale)") + "; none without a charge"),
        dict(key="dt", label="LYSO time −\ntrack time (ns)", short="dt", unit="ns", scale="lin", lo=dt0, hi=dt1,
             nb=max(int(round((dt1 - dt0) / 0.5)), 1), sim=False, lyso=True,
             what="the prompt LYSO event's time - the middle layer's time (L2's prompt window)"),
        dict(key="bottom", label="bottom-layer hits", short="bottom hits", unit="", scale="int", lo=0, hi=3,
             plus=True, sim=True, what="hits in the bottom layer, two-end and one-end (3: 3 or more)"),
        dict(key="delayed", label="delayed LYSO event\n(µs after the track)", short="delayed", unit="µs",
             scale="lin", lo=0.0, hi=dly, nb=int(round(dly / 0.25)), none=True, sim=False, lyso=True,
             what="the first later LYSO event, up to 10 us after the track (L2's delayed window); none without"),
        dict(key="corners", label="four clean corners", short="corners", unit="", scale="int", lo=0, hi=1,
             sim=False, lyso=True, what="1: the prompt LYSO event has four clean corners, 0: not"),
    ]


def block_of(info):
    """The Al block's centre (x, y) and its half widths from the setup file ([[objects]] of kind 'target')."""
    setup = mc.load_setup(os.path.join(mc.SETUPS, f"{info.get('setup')}.toml"))
    targets = [o for o in setup.objects if o["kind"] == "target"]
    if len(targets) != 1:
        sys.exit(f"ERROR: setup {info.get('setup')} needs exactly one [[objects]] of kind \"target\" (the Al block)")
    c, size = np.asarray(targets[0]["centre"], float), np.asarray(targets[0]["size"], float)
    return float(c[0]), float(c[1]), 0.5 * float(size[0]), 0.5 * float(size[1])


def data_variables(T, info, E, block):
    """Every variable's values (NaN: none) for every row of T, and the sample (indices into T)."""
    top, mid, _ = mx.layer_names(info)
    cx, cy, _, _ = block
    sample = (T["accepted"] == 1) & (T["edge_block_cm"] <= AREA_MARGIN_CM) & (T["lyso_n"] > 0)
    with np.errstate(invalid="ignore", divide="ignore"):
        inv_beta = mc.C_CM_PER_NS * T["tof_tm_ns"] / T["s_tm_cm"]
    inv_beta = np.where(T["poor_time"] == 1, np.nan, inv_beta)
    q = T["lyso_q"].astype(float)
    q = np.where(np.isfinite(q) & (q > 0), q, np.nan)
    V = {"track": np.maximum(np.abs(T["x_block"] - cx), np.abs(T["y_block"] - cy)),
         "zenith": T["theta_tm_deg"], "top": T[f"hmip_{top}"], "middle": T[f"hmip_{mid}"], "inv_beta": inv_beta,
         "energy": q * (E.k if E.ok else 1.0), "dt": T["lyso_dt_ns"], "bottom": T["bottom_hits"],
         "delayed": T["lyso_delayed_dt_ns"] / 1000.0,
         "corners": ((T["lyso_complete"] == 1) & np.isfinite(T["lyso_q"])).astype(float)}
    return {k: np.asarray(v, dtype=float) for k, v in V.items()}, np.where(sample)[0]


def chance_base(path, T, info, E, block, V_all):
    """The variables of every accepted track within the block's area + AREA_MARGIN_CM, LYSO event or not: the base of
    the chance events (the sample: those of them with a prompt LYSO event). L2's 'tracks' keeps the tracks into the
    block and those with a LYSO event, its tree 'area_rest' (muonic_select 0.4.8) the others. None for an older file."""
    f = mc.ROOT.TFile.Open(path)
    has = bool(f) and bool(f.GetListOfKeys().FindObject("area_rest"))
    if f:
        f.Close()
    if not has:
        return None
    X = mc.read_tree(path, "area_rest")
    keep = info.get("run_keep")                     # muonic_xray.py --runs (0.1.4): the selected runs only
    if keep is not None:
        if "run" not in X:
            print("  chance LYSO events unknown for --runs: this L2 'area_rest' has no run column (muonic_select "
                  "before 0.5.0)")
            return None
        X = {k: v[np.isin(X["run"].astype(int), keep)] for k, v in X.items()}
    n = len(X["into"])
    X.update({k: np.full(n, v) for k, v in (("lyso_n", 0), ("lyso_q", np.nan), ("lyso_dt_ns", np.nan),
                                             ("lyso_delayed_dt_ns", np.nan), ("lyso_complete", 0))})
    V_rest = data_variables(X, info, E, block)[0]
    t = (T["accepted"] == 1) & (T["edge_block_cm"] <= AREA_MARGIN_CM)
    r = (X["accepted"] == 1) & (X["edge_block_cm"] <= AREA_MARGIN_CM)
    return {k: np.concatenate([V_all[k][t], V_rest[k][r]]) for k in V_all}


def read_sim(path, kev):
    """The simulation's signal events, one per event: (variables, notes) or (None, why)."""
    if not path:
        return None, "left out (--sim none)"
    if not os.path.isfile(path):
        return None, f"no {path}"
    R = mc.ROOT
    w0, w1 = SIM_WINDOW_NS
    b0, b1 = SIM_BOTTOM_NS
    bottom = f"(botM >= 0 && botM - tMidM > {b0} && botM - tMidM < {b1})"
    df = R.RDataFrame("cand", path)
    trig = df.Filter("trig != 0 && tMidM >= 0")
    sig = trig.Filter(f"(src & 1) != 0 && t - tMidM >= {w0} && t - tMidM <= {w1}").Define(
        "bottom", f"{bottom} ? 1 : 0")
    S = sig.AsNumpy(["proc", "event", "e", "eOther", "eTopM", "eMidM", "beta", "xTgt", "yTgt", "slopeX", "slopeY",
                     "bottom"])
    B = trig.Filter(bottom).AsNumpy(["proc", "event", "eTopM", "eMidM"])
    if len(S["event"]) == 0:
        return None, f"no signal events in {path}"
    live_s = float(R.RDataFrame("info", path).Sum("live_time").GetValue())

    def first(D):                       # one row per event (proc, event): its first entry
        key = D["proc"].astype(np.int64) * 100000000 + D["event"].astype(np.int64)
        _, i = np.unique(key, return_index=True)
        return {k: np.asarray(v)[i] for k, v in D.items()}

    S, B = first(S), first(B)
    peaks = {layer: sim_peak(np.asarray(B[col], float)) for layer, col in (("top", "eTopM"), ("middle", "eMidM"))}
    with np.errstate(invalid="ignore", divide="ignore"):
        V = {"track": np.maximum(np.abs(S["xTgt"]), np.abs(S["yTgt"])).astype(float),
             "zenith": np.degrees(np.arctan(np.hypot(S["slopeX"], S["slopeY"]))).astype(float),
             "top": S["eTopM"] / peaks["top"][0], "middle": S["eMidM"] / peaks["middle"][0],
             "inv_beta": np.where(S["beta"] > 0, 1.0 / S["beta"], np.nan).astype(float),
             "energy": (S["e"] + S["eOther"]).astype(float) if kev else np.full(len(S["e"]), np.nan),
             "bottom": S["bottom"].astype(float)}
    notes = {"path": path, "events": len(S["event"]), "peaks": peaks, "through": len(B["event"]),
             "days": live_s / 86400.0}
    return V, notes


def sim_peak(v):
    """The most probable value (MeV) of a layer's energies in the simulation: the highest bin of the running mean of
    a histogram in log bins between SIM_PEAK_MEV, a parabola through it and its neighbours; (peak, events used)."""
    lo, hi = SIM_PEAK_MEV
    v = v[np.isfinite(v) & (v > lo) & (v < hi)]
    lg = np.linspace(math.log10(lo), math.log10(hi), int(round(math.log10(hi / lo) * SIM_PEAK_PER_DECADE)) + 1)
    h = np.convolve(np.histogram(np.log10(v), lg)[0], np.ones(SIM_PEAK_SMOOTH) / SIM_PEAK_SMOOTH, "same")
    k = int(np.clip(np.argmax(h), 1, len(h) - 2))
    y0, y1, y2 = h[k - 1], h[k], h[k + 1]
    d = 0.5 * (y0 - y2) / (y0 - 2.0 * y1 + y2) if (y0 - 2.0 * y1 + y2) != 0 else 0.0
    return 10.0 ** (0.5 * (lg[k] + lg[k + 1]) + d * (lg[1] - lg[0])), len(v)


# ---- can the Al lines show? ----

def exposure_s(T):
    """The TOF data's duration (s): every run's first to last kept track (0 without any, 0.1.1: a short test run)."""
    if not len(T["run"]):
        return 0.0
    order = np.lexsort((T["t_ns"], T["run"]))
    r, t = T["run"][order], T["t_ns"][order]
    first = np.r_[True, r[1:] != r[:-1]]
    last = np.r_[r[1:] != r[:-1], True]
    return float(np.sum(t[last] - t[first]) / 1e9)


def outlook(T, info, S_notes, have_sim):
    """The numbers behind 'can the Al lines show?': exposure, the LYSO's live share, the chance per track, the Al
    X-ray events expected in the sample."""
    cnt = info.get("counts") or {}
    core, core_live = cnt.get("core"), cnt.get("core_live")
    live = core_live / core if core else float("nan")
    if info.get("lyso_live_geo"):          # L2 0.5.1: for muons that really cross the panel (no lines that miss it)
        live = float(info["lyso_live_geo"])
    off = info.get("lyso_offset") or {}
    win, walk = off.get("window"), off.get("walk") or {}
    rate = info.get("lyso_rate_hz")
    width = (win[1] - win[0]) if win else float("nan")
    if walk.get("hi_ns") and not walk.get("off"):   # L2 0.5.0: wider for small pulses (time walk), its mean width
        width = float(walk.get("mean_width_ns", width))
    per_track = info.get("lyso_chance_per_track")   # L2 0.5.0: each run's LYSO rate x its window, averaged
    if per_track is None:
        per_track = float(rate) * width * 1e-9 if (np.isfinite(width) and rate is not None) else float("nan")
    F = {"expo_s": exposure_s(T), "live": live, "core": core, "core_live": core_live,
         "rate": float(rate) if rate is not None else float("nan"),
         "window_ns": width, "per_track": float(per_track),
         "per_day": float("nan"), "expected": float("nan")}
    if have_sim:
        F["per_day"] = S_notes["events"] / S_notes["days"]
        F["expected"] = F["per_day"] * F["expo_s"] / 86400.0 * live
    return F


def num(x, upper=False):
    """A small expected number as text: 3.8, 0.42, 0.018; '≤' before an upper limit; '?' without."""
    if x is None or not np.isfinite(x):
        return "?"
    return ("≤ " if upper else "") + (f"{x:,.0f}" if x >= 100 else f"{x:.1f}" if x >= 10 else
                                      f"{x:#.2g}".rstrip("."))


def outlook_line(F, steps):
    """One sentence for the corner plot and the summary: the numbers expected in the sample and after the cuts."""
    first, last = steps[0], steps[-1]
    s = (f"Expected (rough, a factor 2): {num(first['sig'])} Al X-ray events in the sample (the simulation's "
         f"{num(F['per_day'])} a day with its LYSO always recording, × {F['expo_s'] / 3600:.1f} h of TOF data × the "
         f"LYSO's live share for muons, {100 * F['live']:.1f} %) and {num(first['chance'])} chance LYSO events "
         "(Lu-176 or noise in the prompt window of any accepted track in the area)")
    if len(steps) > 1:
        s += (f"; after the cuts {num(last['sig'], last['sig_upper'])} and {num(last['chance'], last['chance_upper'])}")
    return s + "."


# ---- the axes: plot coordinates, bins, the 'none' bin, ticks ----

def tf(var, v):
    """Values to the plot's coordinate: as they are, log10 on a log axis (NaN below 0), integers 0 .. hi."""
    v = np.asarray(v, dtype=float)
    with np.errstate(invalid="ignore", divide="ignore"):
        if var["scale"] == "log":
            return np.log10(np.where(v > 0, v, np.nan))
        if var["scale"] == "int":
            return np.clip(np.round(v), var["lo"], var["hi"])
    return v


def make_axis(var):
    """The bins in the plot coordinate, the view (lo, hi) with the 'none' bin, that bin, the ticks."""
    if var["scale"] == "int":
        edges = np.arange(var["lo"] - 0.5, var["hi"] + 1.0, 1.0)
    else:
        edges = np.linspace(*tf(var, [var["lo"], var["hi"]]), var["nb"] + 1)
    A = {"edges": edges, "lo": edges[0], "hi": edges[-1], "none": None, "none_edges": None}
    if var.get("none"):
        nw = max(edges[1] - edges[0], (edges[-1] - edges[0]) / 12.0)    # 'none': a twelfth of the axis at least
        A["none_edges"] = (edges[0] - 2.0 * nw, edges[0] - nw)          # its width apart from the axis
        A["none"] = edges[0] - 1.5 * nw
        A["lo"] = A["none_edges"][0]
    A["ticks"], A["labels"] = ticks_of(var, A)
    return A


def ticks_of(var, A):
    e0, e1 = A["edges"][0], A["edges"][-1]
    if var["scale"] == "int":
        ticks = list(range(int(var["lo"]), int(var["hi"]) + 1))
        labels = [str(t) for t in ticks]
        if var.get("plus"):
            labels[-1] = f"≥{ticks[-1]}"
    elif var["scale"] == "log":
        lo, hi = var["lo"], var["hi"]
        mult = (1, 3) if math.log10(hi / lo) >= 2 else (1, 2, 5)
        vals = [m * 10.0 ** n for n in range(-3, 8) for m in mult if lo <= m * 10.0 ** n <= hi * 1.0001]
        ticks = [math.log10(v) for v in vals]
        labels = [(f"$10^{{{round(math.log10(v))}}}$" if v >= 1e4 and abs(math.log10(v) - round(math.log10(v))) < 1e-9
                   else f"{v:g}") for v in vals]
    else:
        ticks = [t for t in MaxNLocator(5).tick_values(e0, e1) if e0 - 1e-9 <= t <= e1 + 1e-9]
        labels = [f"{t:g}" for t in ticks]
    if A["none"] is not None:
        ticks, labels = [A["none"]] + ticks, ["none"] + labels
    return ticks, labels


def coords(var, A, v):
    """Plot coordinates for drawing: values beyond the axis at its ends, none in the 'none' bin (NaN without one)."""
    u = tf(var, v)
    e0, e1 = A["edges"][0], A["edges"][-1]
    eps = 1e-6 * (e1 - e0)
    u = np.clip(u, e0 + eps, e1 - eps)
    if A["none"] is not None:
        u = np.where(np.isfinite(u), u, A["none"])
    return u


def spread(var, A, u, rng):
    """Points of integers and of the 'none' bin spread across their bin, so that they do not hide each other."""
    u = u.copy()
    if var["scale"] == "int":
        u = u + rng.uniform(-JITTER, JITTER, len(u))
    if A["none"] is not None:
        w = A["none_edges"][1] - A["none_edges"][0]
        m = u == A["none"]
        u[m] += rng.uniform(-JITTER * w, JITTER * w, int(m.sum()))
    return u


# ---- the cuts ----

def cuts_path(info, given=None):
    return os.path.realpath(given) if given else os.path.join(mc.SETUPS, f"{info.get('setup')}{CUTS_SUFFIX}")


def write_template(path, setup, specs):
    lines = [f"# Cuts of L3/muonic_xray/corner_select.py for setup {setup}: the muonic X-ray selection, chosen by hand",
             "# from plots/corner (L3/muonic_xray/corner). One line per variable: name lo hi; '-' is an open side.",
             "# A cut keeps lo <= value <= hi; a track without a value (none) fails a cut on that variable. The cut",
             "# flow takes the cuts in this file's order (reorder the lines to change it).",
             f"# Written with every cut open (no cut) on {datetime.date.today():%Y-%m-%d}. The variables:"]
    for v in specs:
        unit = f" ({v['unit']})" if v["unit"] else ""
        lines.append(f"#   {v['key']:9s} {v['what']}{unit}")
    lines += ["# For comparison, the simulation's profile lyso_60d (its units: MeV, kinetic energy; not this setup):",
              "#   track < 9 cm, zenith < 45 deg, top-TOF 1.5-3 MeV, middle-TOF > 1.6 MeV, kinetic energy 20-80 MeV,",
              "#   entry < 600 keV (plus other pixels < 0.5 MeV and at most 4 pixels, which this panel cannot measure);",
              "#   its muon peak is about 1.06 MeV in both stations, so top 1.4-2.8 and middle > 1.5 x the muon peak",
              "# variable   lo      hi"]
    lines += [f"{v['key']:12s} -       -" for v in specs]
    tmp = f"{path}.{os.getpid()}.tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    os.replace(tmp, path)


def read_cuts(path, setup, specs):
    """{key: (lo, hi)} of the variables with a closed side, in the file's order; whether the file was written now."""
    made = False
    if not os.path.isfile(path):
        write_template(path, setup, specs)
        made = True
    keys = [v["key"] for v in specs]
    cuts, seen = {}, set()
    with open(path, encoding="utf-8") as f:
        for n, line in enumerate(f, 1):
            s = line.split("#", 1)[0].strip()
            if not s:
                continue
            parts = s.split()
            if len(parts) != 3:
                sys.exit(f"ERROR: {path} line {n}: '{line.strip()}': give 'name lo hi' ('-' for an open side)")
            key, a, b = parts
            if key not in keys:
                sys.exit(f"ERROR: {path} line {n}: no variable '{key}' (the variables: {', '.join(keys)})")
            if key in seen:
                sys.exit(f"ERROR: {path} line {n}: '{key}' twice")
            seen.add(key)
            try:
                lo, hi = (None if a == "-" else float(a)), (None if b == "-" else float(b))
            except ValueError:
                sys.exit(f"ERROR: {path} line {n}: '{line.strip()}': lo and hi are numbers or '-'")
            if lo is not None and hi is not None and lo > hi:
                sys.exit(f"ERROR: {path} line {n}: lo {lo:g} above hi {hi:g}")
            if lo is not None or hi is not None:
                cuts[key] = (lo, hi)
    return cuts, made


def keep(v, cut):
    """lo <= v <= hi; none (NaN) fails."""
    lo, hi = cut
    m = np.isfinite(v)
    if lo is not None:
        m &= v >= lo
    if hi is not None:
        m &= v <= hi
    return m


def cut_text(var, cut, ascii_only=False):
    lo, hi = cut
    unit = f" {var['unit']}" if var["unit"] and var["scale"] != "int" else ""
    le, ge, dash = ("<=", ">=", "-") if ascii_only else ("≤", "≥", "–")
    if var["scale"] == "int" and lo is not None and hi is not None and lo == hi:
        return f"{var['short']} = {lo:g}"
    if lo is None:
        return f"{var['short']} {le} {hi:g}{unit}"
    if hi is None:
        return f"{var['short']} {ge} {lo:g}{unit}"
    return f"{var['short']} {lo:g}{dash}{hi:g}{unit}"


def rejected(var, A, cut):
    """The ranges (plot coordinates) a cut rejects, the 'none' bin included."""
    lo, hi = cut
    half = 0.5 if var["scale"] == "int" else 0.0
    out = []
    if lo is not None:
        a = tf(var, [lo])[0] - half if not (var["scale"] == "log" and lo <= 0) else None
        if a is not None and np.isfinite(a) and a > A["edges"][0]:
            out.append((A["edges"][0], min(a, A["edges"][-1])))
    if hi is not None:
        b = tf(var, [hi])[0] + half if not (var["scale"] == "log" and hi <= 0) else A["edges"][0]
        if np.isfinite(b) and b < A["edges"][-1]:
            out.append((max(b, A["edges"][0]), A["edges"][-1]))
    if A["none_edges"] is not None:
        out.append(A["none_edges"])
    return out


def cut_lines(var, cut):
    lo, hi = cut
    half = 0.5 if var["scale"] == "int" else 0.0
    xs = []
    if lo is not None and not (var["scale"] == "log" and lo <= 0):
        xs.append(tf(var, [lo])[0] - half)
    if hi is not None and not (var["scale"] == "log" and hi <= 0):
        xs.append(tf(var, [hi])[0] + half)
    return [x for x in xs if np.isfinite(x)]


# ---- plots (one per file) ----

def contour_levels(H, shares):
    """Density levels whose regions above them hold these shares of H (ascending, for contour)."""
    flat = np.sort(H.ravel())[::-1]
    if flat.sum() <= 0:
        return []
    cum = np.cumsum(flat) / flat.sum()
    levels = sorted({float(flat[min(np.searchsorted(cum, s), len(flat) - 1)]) for s in shares})
    return [lv for lv in levels if lv > 0]


def plot_corner(ctx, specs, axes, U, P, sim_u, sim_n, cuts, alone, n_pass, sim_alone, text):
    """The corner plot: variables in pairs below the diagonal (points), alone on it (histograms)."""
    from scipy.ndimage import gaussian_filter
    N = len(specs)
    size = PANEL_IN * N + 1.4
    fig = plt.figure(figsize=(size, size))
    gs = fig.add_gridspec(N, N, left=0.06, right=0.99, bottom=0.055, top=0.975, wspace=0.07, hspace=0.07)
    rng = np.random.default_rng(SEED)
    D = {v["key"]: spread(v, axes[v["key"]], U[v["key"]], rng) for v in specs}
    any_cut = bool(cuts)
    for i, vy in enumerate(specs):
        for j, vx in enumerate(specs[:i + 1]):
            ax = fig.add_subplot(gs[i, j])
            Ax, Ay = axes[vx["key"]], axes[vy["key"]]
            ax.set_xlim(Ax["lo"], Ax["hi"])
            for x0, x1 in (rejected(vx, Ax, cuts[vx["key"]]) if vx["key"] in cuts else []):
                ax.axvspan(x0, x1, color=SHADE_COLOR, alpha=SHADE_ALPHA, lw=0, zorder=0)
            for x in (cut_lines(vx, cuts[vx["key"]]) if vx["key"] in cuts else []):
                ax.axvline(x, color=INK2, lw=0.7, ls=(0, (3, 2)), zorder=3)
            if Ax["none"] is not None:
                ax.axvline(Ax["edges"][0], color=MUTED, lw=0.4, zorder=1)
            if i == j:                                      # the diagonal: the variable alone
                diagonal(ax, vx, Ax, U[vx["key"]], P, sim_u.get(vx["key"]) if sim_u else None, any_cut)
                if vx["key"] in cuts:                       # above it, where the triangle leaves room
                    t = f"cut keeps {alone[vx['key']]:,} of {len(P):,} ({100 * alone[vx['key']] / max(len(P), 1):.0f} %)"
                    if sim_alone.get(vx["key"]) is not None:
                        t += f"; simulation {100 * sim_alone[vx['key']]:.0f} %"
                    ax.set_title(t, fontsize=6.2, color=INK, pad=2.5, loc="left")
                ax.set_yticks([])
            else:                                           # below it: a pair, one point per track
                ax.set_ylim(Ay["lo"], Ay["hi"])
                for y0, y1 in (rejected(vy, Ay, cuts[vy["key"]]) if vy["key"] in cuts else []):
                    ax.axhspan(y0, y1, color=SHADE_COLOR, alpha=SHADE_ALPHA, lw=0, zorder=0)
                for y in (cut_lines(vy, cuts[vy["key"]]) if vy["key"] in cuts else []):
                    ax.axhline(y, color=INK2, lw=0.7, ls=(0, (3, 2)), zorder=3)
                if Ay["none"] is not None:
                    ax.axhline(Ay["edges"][0], color=MUTED, lw=0.4, zorder=1)
                x, y = D[vx["key"]], D[vy["key"]]
                ok = np.isfinite(x) & np.isfinite(y)
                if any_cut:
                    ax.scatter(x[ok & ~P], y[ok & ~P], s=2.0, color=FAIL_COLOR, lw=0, zorder=2, rasterized=True)
                ax.scatter(x[ok & P], y[ok & P], s=2.6, color=PASS_COLOR, lw=0, zorder=4, rasterized=True)
                if (sim_u and vx["key"] in sim_u and vy["key"] in sim_u and vx["scale"] != "int"
                        and vy["scale"] != "int"):
                    sx, sy = sim_u[vx["key"]], sim_u[vy["key"]]
                    m = np.isfinite(sx) & np.isfinite(sy)
                    H, xe, ye = np.histogram2d(sx[m], sy[m], bins=[Ax["edges"], Ay["edges"]])
                    Hs = gaussian_filter(H, CONTOUR_SMOOTH)
                    levels = contour_levels(Hs, CONTOUR_SHARES)
                    if len(levels) == 2:
                        ax.contour(0.5 * (xe[1:] + xe[:-1]), 0.5 * (ye[1:] + ye[:-1]), Hs.T, levels=levels,
                                   colors=SIM_COLOR, linewidths=(0.8, 1.2), linestyles=("--", "-"), zorder=5)
            ax.tick_params(labelsize=6.5, length=2.5, pad=1.5)
            ax.set_xticks(Ax["ticks"])
            if i == N - 1:
                ax.set_xticklabels(Ax["labels"], rotation=90 if vx["scale"] != "int" else 0)
                ax.set_xlabel(vx["label"], fontsize=8.5)
            else:
                ax.tick_params(labelbottom=False)
            if i != j:
                ax.set_yticks(Ay["ticks"])
                if j == 0:
                    ax.set_yticklabels(Ay["labels"])
                    ax.set_ylabel(vy["label"], fontsize=8.5)
                else:
                    ax.tick_params(labelleft=False)
    # the text: the upper right, where the triangle leaves room
    tax = fig.add_subplot(gs[0:4, 4:])
    tax.axis("off")
    corner_text(fig, tax, text, n_pass, len(P), sim_n, any_cut)
    ctx.save(fig, "corner")


def diagonal(ax, var, A, u, P, su, any_cut):
    """One variable alone: every track (grey, when a cut is set) and those passing every cut (ink); the
    simulation's signal (orange) scaled to the same number of tracks with a value; tracks without a value in the
    'none' bin, cut at the panel's top when taller than the rest (its count written in it)."""
    edges = A["edges"]
    has_none = A["none"] is not None
    fin = (u != A["none"]) if has_none else np.isfinite(u)
    sets = [(np.ones(len(u), bool), FAIL_COLOR if any_cut else PASS_COLOR, 1.0)]
    if any_cut:
        sets.append((P, PASS_COLOR, 1.2))
    hists, nones, top = [], [], 0.0
    for m, color, lw in sets:
        c, _ = np.histogram(u[m & fin], edges)
        hists.append((c, color, lw))
        top = max(top, float(c.max()) if len(c) else 0.0)
        if has_none:
            nones.append((int((m & ~fin).sum()), color, lw))
    sim = None
    if su is not None:
        c, _ = np.histogram(su[np.isfinite(su)], edges)
        n_data = int(fin.sum())
        if c.sum() > 0 and n_data > 0:
            sim = c * (n_data / c.sum())
            top = max(top, float(sim.max()))
    if top <= 0:                                    # every track in the 'none' bin
        top = float(max([nn for nn, _, _ in nones] + [1]))
    ymax = 1.18 * top
    for c, color, lw in hists:
        ax.stairs(c, edges, color=color, lw=lw, zorder=4 if color == PASS_COLOR else 3)
    for nn, color, lw in nones:
        ax.stairs([min(nn, ymax)], A["none_edges"], color=color, lw=lw, zorder=4 if color == PASS_COLOR else 3)
    if nones and nones[0][0] > ymax:
        ax.text(A["none"], 0.96 * ymax, f"{nones[0][0]:,}", rotation=90, ha="center", va="top", fontsize=5.5,
                color=INK2, zorder=6)
    if sim is not None:
        ax.stairs(sim, edges, color=SIM_COLOR, lw=1.1, zorder=5)
    ax.set_ylim(0, ymax)


def corner_text(fig, ax, text, n_pass, n, sim_n, any_cut):
    """The title, the legend and the notes in the empty upper right."""
    bb = ax.get_position()
    w_in, h_in = bb.width * fig.get_figwidth(), bb.height * fig.get_figheight()
    y = 1.0

    def line(s, fs, color=INK, weight="normal", gap=1.42):
        nonlocal y
        width = int(w_in * 72 / (fs * (0.58 if weight == "bold" else 0.53)))
        for part in textwrap.wrap(s, width, subsequent_indent="   ") or [""]:
            ax.text(0.0, y, part, transform=ax.transAxes, fontsize=fs, color=color, weight=weight, va="top",
                    ha="left")
            y -= fs * gap / 72 / h_in

    line(text["title"], 14, weight="bold")
    line(text["sub"], 10.5, color=INK2)
    y -= 0.012
    handles = [Line2D([], [], marker="o", ls="", color=PASS_COLOR, ms=4.5)]
    labels = [f"tracks that pass every cut: {n_pass:,} of {n:,}" if any_cut else f"tracks (no cut set): {n:,}"]
    if any_cut:
        handles.append(Line2D([], [], marker="o", ls="", color=FAIL_COLOR, ms=4.5))
        labels.append(f"tracks that fail a cut: {n - n_pass:,}")
    if sim_n:
        handles.append(Line2D([], [], color=SIM_COLOR, lw=1.4))
        labels.append(f"simulation: {sim_n:,} events with a muonic X-ray of the Al target (scaled to the "
                      "tracks; contours: 50 % solid, 90 % dashed)")
    handles.append(Patch(fc=SHADE_COLOR, alpha=0.4, ec="none"))
    labels.append("rejected by a cut (dashed: the cuts)" if any_cut else "rejected by a cut (none set yet)")
    leg = ax.legend(handles, labels, loc="upper left", bbox_to_anchor=(0.0, y), frameon=False, fontsize=9.5,
                    handlelength=1.6, borderaxespad=0.0, labelspacing=0.45)
    lb = leg.get_window_extent(fig.canvas.get_renderer()).transformed(ax.transAxes.inverted())
    y = lb.y0 - 0.02
    for s in text["lines"]:
        line(s, 9.0, weight="bold" if s.startswith("Expected") else "normal")


def plot_cutflow(ctx, steps, cap):
    """Tracks of the sample left after each cut in turn; on the same axis the Al X-ray events and the chance LYSO
    events expected (hollow: upper limits)."""
    fig, ax = mc.figure(7.6, 4.8)
    x = np.arange(len(steps))
    y = np.array([s["n"] for s in steps], dtype=float)
    pos = y > 0                                 # none left: a hollow triangle at the axis' foot (no log of 0)
    ax.plot(x[pos], y[pos], "-o", color=INK, ms=5, lw=1.4, mec="white", mew=0.8, zorder=4,
            label="tracks of the sample left")
    for xi, yi in zip(x[pos], y[pos]):          # below left of the point: the falling line leaves it free
        ax.annotate(f"{int(yi):,}", (xi, yi), xytext=(-5, -3), textcoords="offset points", ha="right", va="top",
                    fontsize=7, color=INK)
    values = [y[pos]]
    for key, color, ls, label in (("sig", SIM_COLOR, "-", "Al X-ray events expected (simulation)"),
                                  ("chance", MUTED, ":", "chance LYSO events expected (Lu-176 or noise)")):
        xs = [i for i, s in enumerate(steps) if s.get(key) is not None and np.isfinite(s[key]) and s[key] > 0]
        if not xs:
            continue
        ys = np.array([steps[i][key] for i in xs])
        ax.plot(xs, ys, ls=ls, color=color, lw=1.3, zorder=3, label=label)
        for i, v in zip(xs, ys):
            up = steps[i][f"{key}_upper"]
            ax.plot(i, v, "o", ms=5, color=color, mfc="white" if up else color, mec=color, mew=1.0, zorder=4)
        ax.annotate(num(ys[-1], steps[xs[-1]][f"{key}_upper"]), (xs[-1], ys[-1]), xytext=(7, 0),
                    textcoords="offset points", va="center", fontsize=7, color=INK2)
        values.append(ys)
    v = np.concatenate(values)
    ax.set_yscale("log")
    floor = max(1e-4, 0.3 * float(v.min())) if len(v) else 0.5
    ax.set_ylim(floor, 4.0 * max(float(v.max()) if len(v) else 1, 1.0))
    for xi in x[~pos]:
        ax.plot(xi, 1.6 * floor, "v", ms=6, color=INK, mfc="white", mew=1.0, zorder=4, clip_on=False)
        ax.annotate("0", (xi, 1.6 * floor), xytext=(-5, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=7, color=INK)
    ax.set_xlim(-0.6, len(steps) - 0.4)
    ax.set_xticks(x)
    ax.set_xticklabels([s["label"] for s in steps], rotation=90, fontsize=7)
    ax.set_ylabel("tracks or events left")
    ax.legend(loc="lower left", fontsize=7, frameon=False)
    mc.title(ax, "Cut flow of the hand-chosen cuts",
             "tracks left after each cut in turn, and the Al X-ray and chance events expected among them")
    mc.caption(ax, cap)
    ctx.save(fig, "cutflow")


# ---- the report ----

def describe(x):
    fin = x[np.isfinite(x)]
    if not len(fin):
        return "no values"
    p5, p50, p95 = np.percentile(fin, [5, 50, 95])
    return f"median {p50:.4g}, 5-95 % {p5:.4g} .. {p95:.4g}"


def outside(var, x):
    """How many values lie below and above the axis (drawn at its ends) and how many have none."""
    fin = np.isfinite(x)
    if var["scale"] == "int":
        return 0, int((fin & (x > var["hi"])).sum()), int((~fin).sum())
    below = int((fin & (x < var["lo"])).sum())
    return below, int((fin & (x > var["hi"])).sum()), int((~fin).sum())


def run(path, out, T=None, info=None, E=None, cuts_file=None, sim=SIM_DEFAULT):
    """Everything for the L2 muonic file path, into out. T, info: its tracks and info, E: the keV scale, when the
    caller has them already (muonic_xray); else read here. Returns a few numbers for the caller."""
    if T is None:
        T, info = mx.load(path)
    if E is None:
        l3 = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.realpath(path)))), "L3")
        E = mx.energy_scale(T, info, mx.read_lu176(os.path.join(l3, "muonic_xray"), info), "lu176")
    out = os.path.realpath(out)
    os.makedirs(out, exist_ok=True)
    setup = str(info.get("setup"))
    specs = variable_specs(info, E)
    by_key = {v["key"]: v for v in specs}
    block = block_of(info)
    V_all, idx = data_variables(T, info, E, block)
    V = {k: v[idx] for k, v in V_all.items()}
    n = len(idx)
    cpath = cuts_path(info, cuts_file)
    cuts, made = read_cuts(cpath, setup, specs)
    print(f"Corner selection: {n:,} tracks (accepted, within the block's area + {AREA_MARGIN_CM:g} cm, with a prompt "
          f"LYSO event); cuts {cpath}" + (" (written now, every cut open)" if made else "") +
          (f": {', '.join(cut_text(by_key[k], c, True) for k, c in cuts.items())}" if cuts else ": none set"))
    S_v, S_notes = read_sim(sim, bool(E.ok))
    if S_v is None:
        print(f"  simulation: {S_notes}")
    else:
        print(f"  simulation: {S_notes['events']:,} signal events in {S_notes['days']:.2f} days of "
              f"{S_notes['path']}; its muon peaks: top {S_notes['peaks']['top'][0]:.3f} MeV, middle "
              f"{S_notes['peaks']['middle'][0]:.3f} MeV")
    F = outlook(T, info, S_notes, S_v is not None)
    axes = {v["key"]: make_axis(v) for v in specs}
    U = {v["key"]: coords(v, axes[v["key"]], V[v["key"]]) for v in specs}
    sim_u = ({k: coords(by_key[k], axes[k], S_v[k]) for k in S_v if by_key[k]["sim"]} if S_v is not None else None)
    # the cuts: each alone (diagonal), in turn (cut flow, with the numbers expected), all
    C_v = chance_base(path, T, info, E, block, V_all)  # every accepted track of the area (0.1.2: those into it)
    F["n_base"] = len(C_v["track"]) if C_v is not None else float("nan")
    C_pass = np.ones(len(C_v["track"]), bool) if C_v is not None else None
    if C_v is None:
        print("  chance LYSO events unknown: this L2 muonic file has no tree 'area_rest' (muonic_select before 0.4.8): "
              "make it again")
    P = np.ones(n, bool)
    S_pass = np.ones(S_notes["events"], bool) if S_v is not None else None
    alone, sim_alone, passes = {}, {}, {}
    steps = [{"label": "the sample", "n": n, "sig": F["expected"], "sig_upper": False,
              "chance": F["n_base"] * F["per_track"], "chance_upper": False}]
    sig_upper = chance_upper = False
    for k, c in cuts.items():
        var = by_key[k]
        m = keep(V[k], c)
        passes[k] = m
        alone[k] = int(m.sum())
        P &= m
        if S_v is not None and var["sim"]:
            sm = keep(S_v[k], c)
            sim_alone[k] = float(sm.mean())
            S_pass &= sm
        else:
            sig_upper = True                # a cut the simulation cannot take: what follows is an upper limit
        if var.get("lyso"):
            chance_upper = True             # a cut on the LYSO event: the chance events left are at most these
        elif C_pass is not None:
            C_pass &= keep(C_v[k], c)
        steps.append({"label": f"+ {cut_text(var, c)}", "n": int(P.sum()),
                      "sig": F["expected"] * float(S_pass.mean()) if S_v is not None else float("nan"),
                      "sig_upper": sig_upper,
                      "chance": (int(C_pass.sum()) if C_pass is not None else float("nan")) * F["per_track"],
                      "chance_upper": chance_upper})
    n_pass = int(P.sum())
    label = mc.combined_name(info.get("runs") or [])
    foot = f"{label}  ·  {setup}  ·  L3 corner_select.py {VERSION}  ·  {datetime.date.today():%Y-%m-%d}"
    ctx = mc.PlotContext(out, foot)
    runs = info.get("runs") or []
    names = {int(v): k for k, v in (info.get("run_index") or {}).items()}
    hx, hy = block[2], block[3]
    n_into = int((T["into"][idx] == 1).sum())
    sample_text = (f"{n:,} tracks of runs {mc.run_ranges([os.path.basename(r) for r in runs])}: accepted top + "
                   f"middle tracks whose line meets the block's top face within its area + {AREA_MARGIN_CM:g} cm "
                   f"({n_into:,} of them into the block), with a prompt LYSO event (L2 muonic's set 2)")
    cut_list = (", ".join(cut_text(by_key[k], c) for k, c in cuts.items()) if cuts else "none set yet, every cut open")
    where = (f"setups/{os.path.basename(cpath)}" if os.path.dirname(cpath) == os.path.realpath(mc.SETUPS)
             else cpath)                       # the cuts file as the notes name it
    lines = [sample_text + ".",
             f"Cuts: {cut_list} ({where}).",
             outlook_line(F, steps),
             "Variables: track = max(|x|, |y|) where the line meets the block's top face (block edge at "
             f"{max(hx, hy):g} cm); top, middle = the layer's signal × its paddle's measured muon peak (L1); 1/β = "
             "c × time of flight / path from the top to the middle layer (none: a paddle of poor timing); LYSO "
             "energy = " + ("k × s on muonic_xray's scale (without four clean corners too low)" if E.ok else
                            "s as measured") + "; dt = LYSO time − middle-layer time; bottom-layer hits two-end + "
             "one-end; delayed = the first later LYSO event up to 10 µs after the track; corners: 1 = four clean "
             "corners.",
             "Values beyond an axis are drawn at its end; 'none' bins hold the tracks without a value (they fail "
             "a cut on that variable); integers and 'none' are spread across their bin to be seen."]
    if S_v is not None:
        pk = S_notes["peaks"]
        lines.append(f"Simulation (orange): {S_notes['events']:,} events in {S_notes['days']:.1f} days of the "
                     f"{os.path.basename(os.path.dirname(S_notes['path']))} skim (the Al target over the LYSO panel, "
                     "cosmic muons) with a muonic X-ray of the target "
                     "within −5..+30 ns of the middle TOF; its top and middle energies / its own muon peaks "
                     f"({pk['top'][0]:.3f} and {pk['middle'][0]:.3f} MeV), its energy = all its pixels summed, track "
                     "at the target's centre plane, bottom hit 0 or 1. Another detector (pixels read out alone, "
                     "LYSO always recording, TOF bars on a 4 cm pitch): a guide only.")
    else:
        lines.append(f"Simulation: {S_notes}.")
    text = {"title": "The muon candidates over the Al block: the muonic X-ray selection",
            "sub": "one point per track; below the diagonal two variables, on it one alone", "lines": lines}
    plot_corner(ctx, specs, axes, U, P, sim_u, S_notes["events"] if S_v is not None else 0, cuts, alone, n_pass,
                sim_alone, text)
    flow_cap = (sample_text + ". " + (f"Each step applies one more cut of {where} (in the file's order); tracks "
                                      "without a value fail a cut on that variable. "
                                      if cuts else f"No cut set yet: edit {where}. ") +
                "Orange: the Al X-ray events expected, the simulation's signal events a day "
                f"({num(F['per_day'])}, its LYSO always recording) × {F['expo_s'] / 3600:.1f} h of TOF data × the "
                f"LYSO's live share for muons ({100 * F['live']:.1f} %: of {F['core'] or 0:,} tracks crossing the panel "
                f"2 cm inside its edges {F['core_live'] or 0:,} have a prompt LYSO event) × the share of its signal "
                "the cuts keep. Grey: the chance LYSO events expected (Lu-176 or noise), the area's accepted tracks "
                f"(LYSO event or not) left by the cuts on track variables × {F['rate']:,.0f} LYSO events a second × the "
                f"{F['window_ns']:.1f} ns prompt window (on average; wider for small pulses since L2 muonic_select 0.5.0). Hollow: upper limits (after a cut the simulation cannot "
                "take, or for the chance events after a cut on the LYSO event). Both rough, a factor 2.")
    plot_cutflow(ctx, steps, flow_cap)
    # the spectra before and after the cuts (as muonic_xray's stop_spectrum_xray)
    q = T["lyso_q"][idx].astype(float)
    has_q = np.isfinite(q) & (q > 0)
    four = V["corners"] == 1
    f = E.k if E.ok else 1.0
    lo, hi, width = mx.XRAY_VIEW
    edges, step = (np.arange(lo, hi + 0.5 * width, width), width) if E.ok else mx.bins_for(q[has_q], E)
    for name, sel, word in (("spectrum_before", np.ones(n, bool), "the whole sample"),
                            ("spectrum_after", P, "after every cut" if cuts else "no cut set: the whole sample")):
        a, a4 = q[sel & has_q], q[sel & has_q & four]
        n_in = int(((a * f >= edges[0]) & (a * f <= edges[-1])).sum())
        n4_in = int(((a4 * f >= edges[0]) & (a4 * f <= edges[-1])).sum())
        cap = (f"{sample_text}; {word}: {int(sel.sum()):,} tracks, {len(a):,} of them with a LYSO charge, "
               f"{n_in:,} in this view" + (f" ({int((a * f < lo).sum())} below, {int((a * f > hi).sum())} above)"
                                          if E.ok else "") + ". Black: every prompt event with a charge; blue: "
               "those with four clean corners (the others' sum is too low)." + (
                   " Dotted: the measured energies of muonic Al, Lα 66.1, Lβ 89.2, Kα 346.8 and Kβ 412.9 keV."
                   if E.ok else "") + " " + mx.scale_text(E))
        mx.spectrum(ctx, a, edges, step, E, name,
                    f"LYSO {'energy' if E.ok else 'signal'} of the candidates, {word}",
                    f"cuts: {cut_list}" if (cuts and sel is P) else
                    "prompt LYSO events, set 2 of L2 muonic (block area + 10 cm)",
                    f"prompt events with a charge: {n_in:,}", cap, part=(a4, f"of them four corners: {n4_in:,}"),
                    line=True, marks=("muonic Al lines", mx.AL_LINES) if E.ok else None,
                    legend={"loc": "upper left", "bbox_to_anchor": ((mx.AL_LINES[1][1] - lo) / (hi - lo) + 0.06, 1.0)}
                    if E.ok else None)
    write_csv(out, T, idx, V, specs, cuts, passes, P, names)
    write_summary(out, path, info, specs, V, cuts, cpath, made, steps, alone, sim_alone, S_v, S_notes, E, n,
                  n_pass, n_into, block, F, ctx)
    print(f"  {n_pass:,} of {n:,} tracks pass every cut; expected Al X-ray events {num(steps[-1]['sig'])}, chance "
          f"LYSO events {num(steps[-1]['chance'])}; plots: {len(ctx.made)} in {ctx.plots}")
    return {"tracks": n, "pass": n_pass, "cuts": len(cuts), "out": out}


def write_csv(out, T, idx, V, specs, cuts, passes, P, names):
    tmp = os.path.join(out, f"corner_events.csv.{os.getpid()}.tmp")
    with open(tmp, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["run", "event", "t_s"] + [v["key"] for v in specs] + [f"pass_{k}" for k in cuts] + ["passes_all"])
        for r, i in enumerate(idx):
            row = [names.get(int(T["run"][i]), str(int(T["run"][i]))), int(T["event"][i]), f"{T['t_ns'][i] / 1e9:.6f}"]
            for v in specs:
                x = V[v["key"]][r]
                row.append("" if not np.isfinite(x) else (f"{int(x)}" if v["scale"] == "int" else f"{x:.6g}"))
            row += [int(passes[k][r]) for k in cuts] + [int(P[r])]
            w.writerow(row)
    os.replace(tmp, os.path.join(out, "corner_events.csv"))


def write_summary(out, path, info, specs, V, cuts, cpath, made, steps, alone, sim_alone, S_v, S_notes, E, n,
                  n_pass, n_into, block, F, ctx):
    runs = info.get("runs") or []
    cx, cy, hx, hy = block
    plain = str.maketrans({"≤": "<=", "≥": ">=", "–": "-", "×": "x", "β": "beta", "µ": "u"})
    L = [f"corner_select.py {VERSION} (L3), {datetime.datetime.now():%Y-%m-%d %H:%M:%S}",
         f"L2 muonic file: {path} ({info.get('script', '?')}, {info.get('created', '?')})",
         f"Runs: {mc.run_ranges([os.path.basename(r) for r in runs], None)} ({len(runs)}); setup {info.get('setup')}",
         "",
         "1. The sample (L2 muonic's set 2 of candidates_top_view)",
         f"  accepted top + middle tracks whose line meets the block's top face within its area + {AREA_MARGIN_CM:g} "
         f"cm (block centre {cx:g}, {cy:g} cm, half widths {hx:g} x {hy:g} cm), with a prompt LYSO event: {n:,}",
         f"  of them into the block (the line crosses it): {n_into:,}; beside it: {n - n_into:,}",
         "",
         "2. The variables (values beyond an axis are drawn at its end; none: no value)"]
    for v in specs:
        below, above, none = outside(v, V[v["key"]])
        extra = [t for t in (f"{below} below the axis" if below else "", f"{above} above it" if above else "",
                             f"{none} none" if none else "") if t]
        L.append(f"  {v['key']:9s} {v['what']}" + (f" ({v['unit'].translate(plain)})" if v["unit"] else ""))
        L.append(f"            {describe(V[v['key']])}" + (f"; {', '.join(extra)}" if extra else "") +
                 ("" if v["sim"] and S_v is not None else "; not in the simulation"))
    L += ["", f"3. The keV scale: {mx.scale_text(E)}", ""]
    L.append(f"4. The cuts: {cpath}" + (" (written now with every cut open: edit it, then run this again)"
                                         if made else ""))
    if not cuts:
        L.append("  none set: every track passes")
    else:
        by_key = {v["key"]: v for v in specs}
        L.append(f"  {'cut':34s} {'alone keeps':>18s} {'simulation alone':>17s}")
        for k, c in cuts.items():
            sa = sim_alone.get(k)
            L.append(f"  {cut_text(by_key[k], c, True).translate(plain):34s} {alone[k]:>8,} "
                     f"({100 * alone[k] / max(n, 1):5.1f} %) "
                     f"{('%15.1f %%' % (100 * sa)) if sa is not None else '%17s' % '-'}")
        L.append(f"  pass every cut: {n_pass:,} of {n:,} tracks")
    L += ["", "5. Can the Al lines show? Rough numbers (a factor 2: the simulation's detector is not this one)",
          f"  TOF data: {F['expo_s'] / 3600:.1f} h ({F['expo_s'] / 86400:.2f} days; every run's first to last kept "
          "track)",
          f"  the LYSO's live share for muons: {100 * F['live']:.2f} % (L2: of {F['core'] or 0:,} tracks crossing the "
          f"panel 2 cm inside its edges, {F['core_live'] or 0:,} have a prompt LYSO event; a muon always gives one "
          "when the LYSO records)"]
    if S_v is not None:
        L.append(f"  Al X-ray events expected in the sample: the simulation's {S_notes['events']:,} in "
                 f"{S_notes['days']:.2f} days ({F['per_day']:.1f} a day, its LYSO always recording) x "
                 f"{F['expo_s'] / 86400:.2f} days x {100 * F['live']:.2f} % = {F['expected']:.2f}")
    else:
        L.append("  Al X-ray events expected: no simulation")
    L.append(f"  chance LYSO events (Lu-176 or noise) in the prompt window: {F['rate']:,.0f} LYSO events a second "
             f"recorded x {F['window_ns']:.1f} ns (the prompt window, on average) = {F['per_track']:.2e} per track; x " +
             (f"{F['n_base']:,} accepted tracks in the area (LYSO event or not) = {steps[0]['chance']:.2f}"
              if np.isfinite(F["n_base"]) else "the area's accepted tracks: unknown (this L2 muonic file has no "
              "tree 'area_rest', muonic_select before 0.4.8: make it again)"))
    L += ["", f"  {'step':40s} {'tracks':>8s} {'Al X-rays expected':>19s} {'chance expected':>16s}"]
    for s in steps:
        L.append(f"  {s['label'].translate(plain):40s} {s['n']:>8,} {num(s['sig'], s['sig_upper']).translate(plain):>19s} "
                 f"{num(s['chance'], s['chance_upper']).translate(plain):>16s}")
    L.append("  (<=: an upper limit, after a cut the simulation cannot take, or for the chance events after a cut on "
             "the LYSO event)")
    L.append("")
    if S_v is not None:
        pk = S_notes["peaks"]
        L += ["6. The simulation (the orange lines): " + S_notes["path"],
              f"  {S_notes['events']:,} events in {S_notes['days']:.2f} days with a muonic X-ray of the target (src "
              f"bit 1) in a pixel within {SIM_WINDOW_NS[0]:g}..+{SIM_WINDOW_NS[1]:g} ns of the middle TOF, with the "
              "TOF trigger; one per event",
              f"  its muon peaks (most probable energy of its {S_notes['through']:,} triggered events with a bottom "
              f"hit): top {pk['top'][0]:.3f} MeV, middle {pk['middle'][0]:.3f} MeV; its top and middle energies are "
              "divided by them",
              "  its energy: the entry + the other pixels' energy (the four corners add up every crystal); track: "
              "max(|x|, |y|) at the target's centre plane; bottom hit: 0 or 1 (within -5..+50 ns)",
              "  another detector (each pixel read out alone, its LYSO always recording, TOF bars on a 4 cm pitch "
              "with 300 ps FWHM): a guide, not a prediction of these data"]
    else:
        L.append(f"6. The simulation: {S_notes}")
    L += ["", "Files: corner_events.csv (every track of the sample: its variables, pass_<cut>, passes_all), plots/"
          + ", plots/".join(os.path.splitext(os.path.basename(p))[0] for p in ctx.made)]
    tmp = os.path.join(out, f"corner_select_summary.txt.{os.getpid()}.tmp")
    with open(tmp, "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    os.replace(tmp, os.path.join(out, "corner_select_summary.txt"))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("source", nargs="?", default=None,
                    help="A run folder, or an L2 muonic folder (or its muonic.root)")
    ap.add_argument("--multi", nargs="*", default=None, metavar="RUN", help=mc.MULTI_HELP)
    ap.add_argument("--out", default=None, help="Output folder (default: L3/muonic_xray/corner beside the L2 results)")
    ap.add_argument("--cuts", default=None, help="The cuts file (default: setups/<setup>_muonic.cuts)")
    ap.add_argument("--sim", default=SIM_DEFAULT, help="The simulation's skim for the overlay, or 'none' "
                    f"(default: {SIM_DEFAULT})")
    args = ap.parse_args()
    given_out, args.out = args.out, None
    path, mx_out = mx.locate(args)            # the L2 file and muonic_xray's folder
    out = os.path.realpath(given_out) if given_out else os.path.join(mx_out, OUT_DIR)
    T, info = mx.load(path)
    E = mx.energy_scale(T, info, mx.read_lu176(mx_out, info), "lu176")
    run(path, out, T, info, E, cuts_file=args.cuts, sim=None if args.sim.lower() == "none" else args.sim)
    print(f"Results in {out}")


if __name__ == "__main__":
    main()
