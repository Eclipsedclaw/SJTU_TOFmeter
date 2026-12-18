#!/usr/bin/env python3
"""
lyso_energy.py  -  L3: the LYSO panel's energy scale in keV from its own Lu-176, applied to the stop candidates

LYSO contains lutetium, and 2.6 % of natural lutetium is the radioactive Lu-176: every crystal of the panel decays by
itself, thousands of times a second in the whole panel. A decay sends out an electron (beta, 0 to 593 keV) and then
gammas of 307, 202 and 88 keV; the 3 mm panel sees the electron and the part of the gammas that stays in it. The sum
s = P + Q + R + S of an event is therefore a broad hump whose shape the simulation gives (TOFmeter, the panel as built,
Lu-176 decays). Fitting that shape to the measured hump gives the panel's keV per ADC x ns: E = k x s (linear,
through zero).

Steps
  0 per run      (0.3.0) each run's four-corner events are counted once into histograms, kept with the run's results
                 (runNNNNN/L3/lyso_energy/partial_hist.npz): s per crystal in bins of 1000 ADC x ns (0 to 1.5e6, and
                 one bin above), and per crystal s / threshold against the weakest corner's share (height / s; log
                 bins). Made again only when the run's lyso_events.root, its threshold or PARTIAL_VERSION change, and
                 never for a reduced run (reduction.json in its run folder, ../../scripts/reduce_run.py): its
                 lyso_events.root keeps only the LYSO events near TOF events, so its histograms must come from the
                 full data. The runs' histograms are added up one run at a time: the memory no longer grows with the
                 runs (0.2.1 held every event, 16 GiB for 99 runs). --partials-only makes them and stops.
  1 spectrum     every LYSO event with all four corners (pqrs_area.py's complete events), no other selection
  2 turn-on      an event has four corners only when its weakest corner passes that channel's threshold. For each
                 crystal, the median share of s in its weakest corner (height / s, from its events far above the
                 threshold) gives the s where that happens: turn-on = threshold / share. From --margin x the turn-on
                 up (default 2) no event is lost; only the events from there up to the upper end of --e-range (the
                 crystal's "window") enter the fits. In the outermost crystals the turn-on lies on or above the hump.
  3 crystals     each crystal's own scale k_c: the simulated spectrum of its ring of the panel, smeared with the
                 resolution, fitted to the crystal's events in its window. Each ring has its own simulated spectrum
                 because the edge crystals lose more gammas (median 501 keV in the outermost ring, 547 keV in the inner
                 12 x 12); rings do not depend on how the flood map is turned against the simulation's pixels.
                 Factor f = k_c / the median k_c of the panel. Crystals with fewer than --min-events events in their
                 window take the median factor of their ring (or of the next ring inward when fewer than 10 crystals of
                 their ring are fitted).
  4 one scale    k and the resolution sigma(E) = a x sqrt(662 keV x E): the same fit on all crystals' events at once,
                 with s x f. E (keV) = k x f x s. Systematic: how much k moves when the margin (1.5, 3), the fit's upper
                 end (100 keV lower, higher), the template (one spectrum for the whole panel) or the resolution's form
                 (sigma / E constant) change, added in quadrature. Each run alone gives the run-to-run check (a fixed).
  5 stop candidates  L2 muonic's stop candidates with a prompt LYSO event, selected as in L3 muonic_xray (imported from
                 ../muonic_xray): four-corner events E = k x f x s; events with a corner missing: k x (the sum of the
                 corners present), a lower limit (no crystal, f = 1).
                 Numbers only (summary, stop_candidates_kev.csv): their spectra are L3 muonic_xray's stop_spectrum*
                 plots, which the combine keeps up to date.
Fits (0.3.0): binned likelihood. In each window (one per crystal and threshold) the events per s bin against the
smeared simulated spectrum integrated over the bin, normalised in the window; a window starts and ends at the bin
edges nearest to its turn-on and upper end (at most half a bin, ~1 keV, from 0.2.1's event-by-event windows). The
systematic refits use all the events (0.2.1: a random part of 400,000, for speed). The smeared spectrum's CDF is a
cubic spline through its 2-keV points, so -ln L is smooth in k and its curvature (the errors) is the same for any
step: with straight lines between the points it jumped with the step, and 0.2.1's run-by-run errors came out ~1.8
times too small (0.20 % instead of 0.35 % for a 30-min run at 100 ADC; checked 2026-12-17 against a parabola over
+-2 %). 99 runs (102-207): k within 0.03 % of 0.2.1's, in 1:00 and 1.2 GiB instead of ~25 min and 16 GiB.

Usage (ROOT's environment, /usr/bin/python3):
    python3 lyso_energy.py --multi 109-114
    python3 lyso_energy.py /data/data/jiancheng/DAQ_yy_data/raw/run00113
    python3 lyso_energy.py --multi 109-114 --partials-only      # step 0 only: the runs' histograms
Options: --out DIR, --muonic DIR|FILE (L2 muonic results; default: those of the same runs), --sim FILE (Lu-176 decays,
default the TOFmeter lyso20_concept run), --margin 2, --e-range 150 1000 (keV), --min-events 200, --remake (the runs'
histograms made again; never for a reduced run).
Needs each run's LYSO/pqrs/lyso_events.root (../../scripts/pqrs_area.py 1.1.0 or later) and its .conf (thresholds),
or its histograms; for step 5 the L2 muonic results of the same runs (../../L2/muonic/muonic_select.py; without them
steps 1-4 only).
Output (several runs: <data>/combined/runAAAAA-BBBBB/L3/lyso_energy; one run: runNNNNN/L3/lyso_energy; or --out):
    lyso_energy_summary.txt   the steps and the numbers
    lyso_calibration.json     k, its errors, the resolution and the 400 crystal factors: E = k x f[crystal - 1] x s
    crystals.csv              per crystal: ring, events, weakest-corner share, window, k_c, factor
    stop_candidates_kev.csv   the stop candidates' prompt LYSO events in keV
    plots/ (one plot per file):
        crystal_window                     where each crystal's window starts (keV)
        crystal_factors                    the crystal factors f
        lu176_fit                          the events in the windows against the fitted simulation, and their ratio;
                                           Lu-176's onsets 290, 395, 597 keV dotted, with a 307 keV bracket
    0.2.1 (the user, 2026-12-16): lyso_spectrum_raw, lyso_spectrum_kev and stop_spectrum_kev / _missing_corners_kev /
    _all_kev are no longer made (old files deleted): the same spectra are LYSO/pqrs/sum_spectrum_full and
    sum_spectrum (s), L3 muonic_xray's lyso_sum_spectrum and stop_spectrum, stop_spectrum_xray, stop_spectrum_logx
    (keV).
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import csv
import datetime
import glob
import json
import math
import sys
import time
import zipfile
import zlib

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize, minimize_scalar
from scipy.special import ndtr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, os.pardir, os.pardir, "common")))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, os.pardir, "muonic_xray")))
import muon_common as mc  # noqa: E402
import daqyy_common as dc  # noqa: E402
import muonic_xray as mx  # noqa: E402  (the stop candidates exactly as L3 muonic_xray selects them)
from muon_common import INK, MUTED, CATEGORICAL, SURFACE, SEQUENTIAL  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

VERSION = "0.3.1"
PARTIAL = "partial_hist.npz"    # a run's histograms (step 0), in its L3/lyso_energy folder
PARTIAL_VERSION = 1             # raise when what the histograms hold changes: every run's are made again
REDUCTION = "reduction.json"    # in a run folder whose raw data ../../scripts/reduce_run.py reduced
NPIX = 20                       # crystals per side of the LYSO panel
NCRYS = NPIX * NPIX
LYSO_EVENTS = os.path.join("pqrs", "lyso_events.root")      # in the run's LYSO folder (pqrs_area.py)
L2_FILE = "muonic.root"
SIM_DEFAULT = "/data/data/jiancheng/SJTU_TOFmeter-work/output/lyso20_concept/decay/decay_1.root"
RINGS = ("outermost ring", "2nd ring", "3rd ring", "4th ring", "inner 12 x 12")
MARGIN = 2.0                    # window start = MARGIN x the turn-on
E_RANGE = (150.0, 1000.0)       # keV: the windows' lowest start and their upper end
MIN_EVENTS = 200                # events in a crystal's window for its own factor
MIN_RING = 10                   # crystals fitted in a ring for its median factor
MIN_SHARE_EVENTS = 30           # events for a crystal's weakest-corner share
ITERATIONS = 3                  # crystal fits -> one scale, repeated (windows and resolution from the round before)
A_START = 0.08                  # sigma / E at 662 keV to start with
REF_KEV = 662.0
S_BIN = 1000.0                  # ADC x ns: the s histograms' bins (~1.9 keV), from 0 ...
S_NBIN = 1500                   # ... to 1.5e6 ADC x ns, and one bin above
S_EDGES = np.arange(S_NBIN + 1) * S_BIN
U_EDGES = 10.0 ** np.linspace(2.0, 6.0, 65)      # s / threshold, 16 log bins a decade; one bin below, one above
R_EDGES = 10.0 ** np.linspace(-5.0, -2.0, 121)   # weakest corner's height / s, 40 log bins a decade; below, above
TRUE_EDGES = np.arange(0.0, 1402.0, 2.0)        # simulated energy (keV)
TRUE_MID = 0.5 * (TRUE_EDGES[1:] + TRUE_EDGES[:-1])
OBS_EDGES = np.arange(0.0, 3002.0, 2.0)         # smeared energy (keV)
OBS_MID = 0.5 * (OBS_EDGES[1:] + OBS_EDGES[:-1])
FIT_BIN_KEV = 10.0
AL_LINES = ((r"Al K$\alpha$", 346.8), (r"Al K$\beta$", 412.9))   # muonic Al (keV, measured)
RETIRED_PLOTS = ("lyso_spectrum_raw", "lyso_spectrum_kev", "stop_spectrum_kev", "stop_spectrum_missing_corners_kev",
                 "stop_spectrum_all_kev")    # 0.2.1: the same as pqrs_area's / L3 muonic_xray's; old files deleted


def ring_of(c0):
    """Ring of 0-based crystal (or simulated pixel) numbers: 0 the outermost ring .. 4 the inner 12 x 12."""
    c0 = np.asarray(c0)
    row, col = c0 // NPIX, c0 % NPIX
    return np.minimum(np.minimum(np.minimum(row, col), np.minimum(NPIX - 1 - row, NPIX - 1 - col)), 4)


CRYSTAL_RING = np.concatenate([[-1], ring_of(np.arange(NCRYS))])     # by 1-based crystal number (0: none)


# ---- input ----

def has_data(run):
    """A ROOT file, or a .dat file that is not empty (the rule of scripts/combine_run_analysis.sh)."""
    return bool(glob.glob(os.path.join(run, "root", "*.root"))) or \
        any(os.path.getsize(d) > 0 for d in glob.glob(os.path.join(run, "dat", "*.dat")))


def default_combined(runs):
    """<data>/combined/runAAAAA-BBBBB[_<n>runs] of these runs by the rule of muon_common.combined_out, without
    creating anything (the L2 muonic results are looked for there); $DAQYY_COMBINED when set (as combined_out)."""
    if os.environ.get(mc.COMBINED_ENV):
        return os.path.realpath(os.environ[mc.COMBINED_ENV])
    nums = [mc.run_number(r) for r in runs]
    first, last = min(nums), max(nums)
    name = f"run{first:05d}-{last:05d}" + ("" if len(set(nums)) == last - first + 1 else f"_{len(nums)}runs")
    p = os.path.realpath(runs[0])
    root = os.path.dirname(p) if os.path.isdir(p) else os.path.dirname(os.path.dirname(p))
    if os.path.basename(root) == "raw":
        root = os.path.dirname(root)
    return os.path.join(root, mc.COMBINED_DIR, name)


def locate(args):
    """The runs, the output folder and the L2 muonic file."""
    if args.multi is not None:
        runs = mc.select_runs(([args.source] if args.source else []) + args.multi)
        left = [r for r in runs if not has_data(r)]
        for r in left:
            print(f"  left out {os.path.basename(os.path.normpath(r))}: no data (no ROOT file, only empty .dat files)")
        runs = [r for r in runs if r not in left]
        if not runs:
            sys.exit("ERROR: no run with data")
        if left:
            print(f"  {len(runs)} run{'s' if len(runs) > 1 else ''} with data")
    elif args.source:
        p = os.path.realpath(os.path.expanduser(args.source))
        run = mc.run_folder_of(p) if os.path.isdir(p) else None
        if not run:
            sys.exit(f"ERROR: {args.source} is not a run folder (several runs: --multi)")
        runs = [run]
    else:
        sys.exit("ERROR: give a run folder, or several runs with --multi")
    if args.partials_only:
        return runs, None, None
    if len(runs) > 1:
        out = mc.combined_out(runs, "L3/lyso_energy", args.out)
        l2 = os.path.join(default_combined(runs), "L2", "muonic", L2_FILE)
    else:
        out = os.path.realpath(args.out) if args.out else os.path.join(mc.level_of(runs[0], "L3"), "lyso_energy")
        l2 = os.path.join(mc.level_of(runs[0], "L2"), "muonic", L2_FILE)
    if args.muonic:
        p = os.path.realpath(os.path.expanduser(args.muonic))
        l2 = os.path.join(p, L2_FILE) if os.path.isdir(p) else p
    mc.make_output_folder(out)
    return runs, out, l2


def thresholds(run, info, hmin):
    """The run's LYSO threshold (ADC; the highest of the four channels) from its .conf, else estimated."""
    ch = info.get("channels") or {}
    conf = None
    files = info.get("files") or []
    if files and os.path.isfile(files[0]):
        conf = mc.read_conf(files[0])
    if conf is None:
        try:
            conf = mc.read_conf(mc.run_files(run).first)
        except SystemExit:
            conf = None
    if conf is not None and all(r in ch for r in "PQRS"):
        th = [conf.threshold(int(ch[r])) for r in "PQRS"]
        if all(t is not None for t in th):
            text = f"{th[0]} ADC" if len(set(th)) == 1 else "/".join(str(t) for t in th) + " ADC"
            return float(max(th)), text, ".conf"
    if len(hmin):
        t = float(np.percentile(hmin, 0.1))
        return t, f"~{t:.0f} ADC (estimated)", "estimated"
    return float("nan"), "unknown", "none"


# ---- step 0: each run's histograms ----

def run_name(run):
    return os.path.basename(os.path.normpath(run))


def reduced(run):
    """True for a run whose raw data ../../scripts/reduce_run.py reduced (its lyso_events.root is shrunk too)."""
    return os.path.isfile(os.path.join(run, REDUCTION))


def lyso_path(run):
    return os.path.join(mc.level_dir(run, "LYSO"), LYSO_EVENTS)


def partial_path(run):
    return os.path.join(mc.level_of(run, "L3"), "lyso_energy", PARTIAL)


def file_id(path):
    st = os.stat(path)
    return [os.path.realpath(path), int(st.st_size), int(st.st_mtime_ns)]


def partial_key(run, info):
    """What a run's histograms are made from: its lyso_events.root, the threshold from its .conf (an estimated
    threshold needs the events: 'estimated'), the binning and PARTIAL_VERSION."""
    T, _, T_from = thresholds(run, info, np.zeros(0))
    return {"partial_version": PARTIAL_VERSION, "lyso": file_id(lyso_path(run)),
            "threshold": T if T_from == ".conf" else "estimated", "bins": bins_key()}


def bins_key():
    return [S_BIN, S_NBIN, float(U_EDGES[0]), float(U_EDGES[-1]), len(U_EDGES), float(R_EDGES[0]),
            float(R_EDGES[-1]), len(R_EDGES)]


def kept_partial_ok(name, old):
    """A reduced run's histograms (of its full data, never made again) must have this version's form to be added."""
    k = old["key"]
    if k.get("partial_version") != PARTIAL_VERSION or k.get("bins") != bins_key():
        sys.exit(f"ERROR: {name} is reduced and its {PARTIAL} (made from the full data) has another form: partial "
                 f"version {k.get('partial_version')} (now {PARTIAL_VERSION}), bins {k.get('bins')} (now {bins_key()}); "
                 "it cannot be made again: keep the binning it was made with, or leave the run out")


def read_partial(path, arrays=()):
    """{'key', 'meta', and the arrays asked for} of a run's histograms; None when missing or unreadable."""
    if not os.path.isfile(path):
        return None
    try:
        with np.load(path, allow_pickle=False) as z:
            d = {"key": json.loads(str(z["key"])), "meta": json.loads(str(z["meta"]))}
            for a in arrays:
                d[a] = z[a]
        return d
    except (OSError, ValueError, KeyError, EOFError, zipfile.BadZipFile, zlib.error):
        return None


def make_partial(run, path, key, info):
    """Step 0 for one run: its four-corner events (complete, s > 0) counted into hs (crystal x s bin) and hr
    (crystal x s / threshold x weakest share); written under another name first."""
    src = lyso_path(run)
    df = mc.ROOT.RDataFrame("events", src)
    n_all = int(df.Count().GetValue())
    d = df.Filter("complete == 1 && s > 0").AsNumpy(["s", "crystal", "hP", "hQ", "hR", "hS"])
    s = np.asarray(d["s"], np.float64)
    hmin = np.min(np.stack([np.asarray(d.pop(f"h{r}"), np.float64) for r in "PQRS"], axis=1), axis=1) if len(s) \
        else np.zeros(0)
    c = np.asarray(d.pop("crystal"), np.int64)
    del d
    c = np.where((c >= 1) & (c <= NCRYS), c, 0)
    T, T_text, T_from = thresholds(run, info, hmin)
    nu, nr = len(U_EDGES) + 1, len(R_EDGES) + 1
    ib = np.minimum((s / S_BIN).astype(np.int64), S_NBIN)
    hs = np.bincount(c * (S_NBIN + 1) + ib, minlength=(NCRYS + 1) * (S_NBIN + 1)).reshape(NCRYS + 1, S_NBIN + 1)
    del ib
    iu = np.searchsorted(U_EDGES, s / T, side="right") if np.isfinite(T) and T > 0 else np.zeros(len(s), np.int64)
    ir = np.searchsorted(R_EDGES, hmin / s, side="right")
    hr = np.bincount((c * nu + iu) * nr + ir, minlength=(NCRYS + 1) * nu * nr).reshape(NCRYS + 1, nu, nr)
    busy = info.get("busy_fraction") or {}
    meta = {"script": f"lyso_energy.py {VERSION}", "created": mc.now_text(), "run": run, "lyso": src,
            "lyso_script": info.get("script", "?"), "crystal_map": info.get("crystal_map", "?"),
            "n_all": n_all, "n_four": int(len(s)), "T": T, "T_text": T_text, "T_from": T_from,
            "span_s": float(info.get("span_s", float("nan"))),
            "busy": float(np.mean(list(busy.values()))) if busy else float("nan")}
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = f"{path[:-len('.npz')]}.{os.getpid()}.tmp.npz"
    np.savez_compressed(tmp, key=np.array(json.dumps(key)), meta=np.array(json.dumps(meta)),
                        hs=hs.astype(np.int32), hr=hr.astype(np.int32))
    os.replace(tmp, path)
    return meta


def partials(runs, remake=False):
    """Step 0: every run's histograms, made where missing or out of date (never for a reduced run). Returns the
    paths, and how many were made."""
    paths, made, notes = [], 0, []
    bar = mc.Progress("Run histograms", len(runs))
    for run in runs:
        name, p = run_name(run), partial_path(run)
        old = read_partial(p)
        if reduced(run):
            if old is None:
                sys.exit(f"ERROR: {name} is reduced ({REDUCTION}: its lyso_events.root holds only the LYSO events near "
                         f"TOF events) and has no {PARTIAL}: its histograms can only come from the full data")
            kept_partial_ok(name, old)
            if remake:
                notes.append(f"{name}: reduced, its histograms of the full data kept (not made again)")
        else:
            src = lyso_path(run)
            if not os.path.isfile(src):
                sys.exit(f"ERROR: no {src}: run ../../scripts/pqrs_area.py on {name} first")
            info = mc.read_info(src)
            if info.get("reduction"):       # shrunk by reduce_run.py, whatever the run folder says
                if old is None:
                    sys.exit(f"ERROR: {src} is shrunk (only the LYSO events near TOF events) and {name} has no "
                             f"{PARTIAL}: its histograms can only come from the full data")
                kept_partial_ok(name, old)
                paths.append(p)
                bar.update(note=name)
                continue
            key = partial_key(run, info)
            if remake or old is None or old["key"] != key:
                make_partial(run, p, key, info)
                made += 1
        paths.append(p)
        bar.update(note=name)
    bar.close()
    for n in notes:
        print(f"  {n}")
    return paths, made


def combine(runs, paths):
    """Steps 1-2 input: the runs' histograms added up one run at a time. G: [(threshold, s histograms)] (one per
    threshold of the runs; runs without a threshold are left out of the fits), HR: the (u, share) histograms of all,
    R: per run its numbers."""
    G, HR, R = {}, None, []
    bar = mc.Progress("Adding up runs", len(paths))
    for i, (run, p) in enumerate(zip(runs, paths)):
        z = read_partial(p, ("hs", "hr"))
        if z is None:
            sys.exit(f"ERROR: {p} cannot be read: make it again (--remake{'' if not reduced(run) else '; reduced run: impossible'})")
        m = z["meta"]
        T = float(m["T"]) if m["T"] is not None else float("nan")
        if np.isfinite(T):
            G[T] = G[T] + z["hs"] if T in G else z["hs"].astype(np.int64)
        HR = z["hr"].astype(np.int64) if HR is None else HR + z["hr"]
        R.append(argparse.Namespace(index=i, folder=run, name=run_name(run), path=p, n_all=int(m["n_all"]),
                                    n_four=int(m["n_four"]), T=T, T_text=m["T_text"], T_from=m["T_from"],
                                    span=float(m["span_s"]) if m["span_s"] is not None else float("nan"),
                                    busy=float(m["busy"]) if m["busy"] is not None else float("nan"),
                                    script=m.get("lyso_script", "?"), crystal_map=m.get("crystal_map", "?"),
                                    reduced=reduced(run)))
        bar.update(note=R[-1].name)
    bar.close()
    return sorted(G.items()), HR, R


def read_sim(path):
    """The simulated Lu-176 decays: per decay the energy in all crystals (keV) and the ring of its brightest crystal;
    the spectra per ring and for the whole panel (TRUE_EDGES, normalised)."""
    if not os.path.isfile(path):
        sys.exit(f"ERROR: no {path}: give the Lu-176 decays with --sim")
    df = mc.ROOT.RDataFrame("events", path) \
        .Define("etot", "1000.0 * ROOT::VecOps::Sum(czt_e)") \
        .Define("best", "czt_e.size() > 0 ? int(czt_pix[ROOT::VecOps::ArgMax(czt_e)]) : -1")
    n = df.Count()
    d = df.Filter("best >= 0 && etot > 0").AsNumpy(["etot", "best"])
    e = np.asarray(d["etot"], np.float64)
    ring = ring_of(np.asarray(d["best"], np.int64))
    P = np.array([np.histogram(e[ring == q], bins=TRUE_EDGES)[0] for q in range(len(RINGS))], np.float64)
    if (P.sum(axis=1) == 0).any():
        sys.exit(f"ERROR: {path} has a ring of the panel without decays: not the 20 x 20 panel's simulation")
    one = np.histogram(e, bins=TRUE_EDGES)[0].astype(np.float64)
    return argparse.Namespace(path=path, n=int(n.GetValue()), e=e, ring=ring,
                              P=P / P.sum(axis=1, keepdims=True),
                              P_one=np.repeat((one / one.sum())[None, :], len(RINGS), axis=0),
                              median=[float(np.median(e[ring == q])) for q in range(len(RINGS))])


# ---- histogram helpers ----

def log_median(w, edges):
    """Median of counts w in log bins: w[0] below edges[0], w[j] from edges[j - 1] to edges[j], w[-1] above
    edges[-1] (those two count at the ends); linear in log inside a bin."""
    tot = float(w.sum())
    if tot <= 0:
        return float("nan")
    cum = np.cumsum(w)
    i = int(np.searchsorted(cum, 0.5 * tot))
    if i == 0:
        return float(edges[0])
    if i >= len(w) - 1:
        return float(edges[-1])
    lo, hi = math.log(edges[i - 1]), math.log(edges[i])
    frac = (0.5 * tot - cum[i - 1]) / w[i] if w[i] > 0 else 0.5
    return math.exp(lo + frac * (hi - lo))


def u_above(x):
    """Weights of the s / threshold columns for s / threshold > x (log-uniform inside a bin; the bin below the first
    edge never, the bin above the last always)."""
    w = np.zeros(len(U_EDGES) + 1)
    lo, hi = U_EDGES[:-1], U_EDGES[1:]
    with np.errstate(divide="ignore", invalid="ignore"):
        part = np.clip((np.log(hi) - math.log(max(x, 1e-300))) / (np.log(hi) - np.log(lo)), 0.0, 1.0)
    w[1:-1] = part
    w[-1] = 1.0
    return w


def s_above(cut):
    """Weights of the s bins (and the one above) for s >= cut, per crystal: cut is an array (NCRYS + 1)."""
    with np.errstate(invalid="ignore"):
        w = np.clip((S_EDGES[None, 1:] - cut[:, None]) / S_BIN, 0.0, 1.0)
        w = np.where(np.isfinite(cut[:, None]), w, 0.0)
        over = np.where(np.isfinite(cut) & (cut <= S_EDGES[-1]), 1.0, 0.0)
    return np.concatenate([w, over[:, None]], axis=1)


def lin_median(w):
    """Median of counts in the s bins (the bin above 1.5e6 counts at its edge)."""
    tot = float(w.sum())
    if tot <= 0:
        return float("nan")
    cum = np.cumsum(w)
    i = int(np.searchsorted(cum, 0.5 * tot))
    if i >= S_NBIN:
        return float(S_EDGES[-1])
    prev = cum[i - 1] if i > 0 else 0.0
    return float(S_EDGES[i] + S_BIN * ((0.5 * tot - prev) / w[i] if w[i] > 0 else 0.5))


def weighted_median(values, weights):
    m = np.isfinite(values) & (weights > 0)
    if not m.any():
        return float("nan")
    v, w = values[m], weights[m]
    o = np.argsort(v)
    cum = np.cumsum(w[o])
    return float(v[o][np.searchsorted(cum, 0.5 * cum[-1])])


def snap(lo_s, hi_s):
    """A window lo_s .. hi_s (ADC x ns) as bin indices a .. b (bins a to b - 1) on the nearest bin edges."""
    a = int(np.clip(np.rint(lo_s / S_BIN), 0, S_NBIN)) if np.isfinite(lo_s) else S_NBIN
    b = int(np.clip(np.rint(hi_s / S_BIN), 0, S_NBIN)) if np.isfinite(hi_s) else 0
    return a, b


# ---- the model: the simulated spectra smeared with the resolution ----

class CDF:
    """A smeared spectrum's CDF as a cubic spline through its values at OBS_EDGES (clamped at the ends): smooth in
    k, so that the curvature of -ln L (the errors) does not see the kinks of straight lines between the points."""

    def __init__(self, y):
        self.spline = CubicSpline(OBS_EDGES, y)

    def __call__(self, x):
        return self.spline(np.clip(x, OBS_EDGES[0], OBS_EDGES[-1]))


def smear(P, a, const=False):
    """CDF (one CDF per ring) and density (per keV, at OBS_MID) of the spectra P (one per ring) smeared with
    sigma(E) = a sqrt(662 keV x E), or sigma = a x E (const)."""
    sig = a * (TRUE_MID if const else np.sqrt(REF_KEV * TRUE_MID))
    cdf = P @ ndtr((OBS_EDGES[None, :] - TRUE_MID[:, None]) / np.maximum(sig, 1e-6)[:, None])
    return [CDF(c) for c in cdf], np.diff(cdf, axis=1) / np.diff(OBS_EDGES)


def nll_cells(k, cdf, lo, hi, n, a, b, N):
    """-ln L of binned events: counts n in bins lo .. hi, windows a .. b with N events each (all in the units of s
    x f), for E = k x (s x f), each window's events normalised in it."""
    p = cdf(k * hi) - cdf(k * lo)
    z = cdf(k * b) - cdf(k * a)
    return -(n * np.log(np.maximum(p, 1e-300))).sum() + (N * np.log(np.maximum(z, 1e-300))).sum()


class Joint:
    """Events of many crystals in their windows, binned, by ring: the bins (edges x f, counts) and the windows
    (edges x f, events), one window per crystal and threshold."""

    def __init__(self, cells):
        self.parts = []
        self.n = 0
        for q in range(len(RINGS)):
            c = cells.get(q)
            if c and c["n"]:
                arr = {k: np.concatenate(v) for k, v in c.items()}
                self.parts.append((q, arr["lo"], arr["hi"], arr["n"], arr["a"], arr["b"], arr["N"]))
                self.n += int(arr["N"].sum())

    def nll(self, lnk, cdf, pdf=None):
        k = math.exp(lnk)
        return sum(nll_cells(k, cdf[q], lo, hi, n, a, b, N) for q, lo, hi, n, a, b, N in self.parts)

    def binned(self, k, cdf, edges):
        """Events and expectation per bin of E = k x s x f (keV); a bin of s x f split between two E bins by its
        overlap (uniform inside it)."""
        data = np.zeros(len(edges) - 1)
        model = np.zeros(len(edges) - 1)
        for q, lo, hi, n, a, b, N in self.parts:
            elo, ehi = k * lo, k * hi
            i0 = np.searchsorted(edges, elo, side="right") - 1
            i1 = np.searchsorted(edges, ehi, side="right") - 1
            same = (i0 == i1) & (i0 >= 0) & (i0 < len(data))
            np.add.at(data, i0[same], n[same])
            two = (i1 == i0 + 1)
            if two.any():
                cut = edges[np.clip(i1[two], 0, len(edges) - 1)]
                f_lo = (cut - elo[two]) / np.maximum(ehi[two] - elo[two], 1e-12)
                ok0 = (i0[two] >= 0) & (i0[two] < len(data))
                ok1 = (i1[two] >= 0) & (i1[two] < len(data))
                np.add.at(data, i0[two][ok0], (n[two] * f_lo)[ok0])
                np.add.at(data, i1[two][ok1], (n[two] * (1 - f_lo))[ok1])
            F = cdf[q]
            lo_e, hi_e = k * a[:, None], k * b[:, None]
            x0 = np.maximum(edges[None, :-1], lo_e)
            x1 = np.minimum(edges[None, 1:], hi_e)
            p = np.where(x1 > x0, F(x1) - F(x0), 0.0) / np.maximum(F(hi_e) - F(lo_e), 1e-300)
            model += (N[:, None] * p).sum(axis=0)
        return data, model


def hessian_errors(f, x, steps):
    """Errors from the numerical second derivatives of -ln L at its minimum x."""
    x = np.asarray(x, np.float64)
    n = len(x)
    H = np.zeros((n, n))
    f0 = f(x)
    for i in range(n):
        for j in range(i, n):
            ei = np.eye(n)[i] * steps[i]
            ej = np.eye(n)[j] * steps[j]
            if i == j:
                H[i, i] = (f(x + ei) - 2 * f0 + f(x - ei)) / steps[i] ** 2
            else:
                H[i, j] = H[j, i] = (f(x + ei + ej) - f(x + ei - ej) - f(x - ei + ej) + f(x - ei - ej)) \
                    / (4 * steps[i] * steps[j])
    try:
        cov = np.linalg.inv(H)
        return np.sqrt(np.where(np.diag(cov) > 0, np.diag(cov), np.nan))
    except np.linalg.LinAlgError:
        return np.full(n, np.nan)


def fit_joint(J, P, lnk0, a0, const=False, errors=True):
    """k and a of the events J: returns ln k, a, their errors, -ln L at the minimum."""
    def f(p):
        if not (0.005 < p[1] < 1.0):
            return 1e300
        return J.nll(p[0], smear(P, p[1], const)[0])
    r = minimize(f, [lnk0, a0], method="Nelder-Mead",
                 options={"xatol": 1e-6, "fatol": 0.01, "maxiter": 600, "initial_simplex":
                          [[lnk0, a0], [lnk0 + 0.03, a0], [lnk0, a0 * 1.3]]})
    err = hessian_errors(f, r.x, (2e-4, 2e-3 * max(r.x[1], 0.01))) if errors else (np.nan, np.nan)
    return float(r.x[0]), float(r.x[1]), float(err[0]), float(err[1]), float(r.fun)


def fit_scale(cells, cdf, lnk0, span=0.5):
    """ln k of one crystal's binned events (its ring's spectrum, the other parameters fixed): (ln k, its error, at a
    limit)."""
    f = lambda x: nll_cells(math.exp(x), cdf, *cells)     # noqa: E731
    r = minimize_scalar(f, bounds=(lnk0 - span, lnk0 + span), method="bounded", options={"xatol": 1e-6})
    h = 2e-3
    d2 = (f(r.x + h) - 2 * r.fun + f(r.x - h)) / h ** 2
    return float(r.x), (1 / math.sqrt(d2) if d2 > 0 else float("nan")), abs(abs(r.x - lnk0) - span) < 1e-3


# ---- steps 2-4 ----

def shares(HR):
    """Per crystal: the median height of the weakest corner / s of its events far above their turn-on (3 x), the
    four-corner events, the events far above the turn-on."""
    share = np.full(NCRYS + 1, np.nan)
    n_four = HR.sum(axis=(1, 2)).astype(np.int64)
    n_far = np.zeros(NCRYS + 1, np.int64)
    for c in range(1, NCRYS + 1):
        if n_four[c] < MIN_SHARE_EVENTS:
            continue
        H = HR[c].astype(np.float64)
        r0, used = log_median(H.sum(axis=0), R_EDGES), 0
        for _ in range(3):
            rr = u_above(3.0 / r0) @ H
            if rr.sum() < MIN_SHARE_EVENTS:
                break
            r0, used = log_median(rr, R_EDGES), int(round(float(rr.sum())))
        share[c], n_far[c] = r0, used
    return share, n_four, n_far


def start_scale(G, share, margin, sim):
    """A first k: the median s of the most even crystals' events above their window start against the simulated
    inner crystals' median above the same energy."""
    even = np.zeros(NCRYS + 1, bool)
    good = np.isfinite(share)
    good[0] = False
    even[good] = share[good] >= np.nanpercentile(share[good], 80)

    def pick(mask):
        hist, cuts, weights = np.zeros(S_NBIN + 1), [], []
        for T, hs in G:
            with np.errstate(divide="ignore", invalid="ignore"):
                cut = np.where(mask & good, margin * T / share, np.inf)
            W = s_above(cut) * hs
            hist += W.sum(axis=0)
            cuts.append(cut)
            weights.append(W.sum(axis=1))
        return hist, np.concatenate(cuts), np.concatenate(weights)

    hist, cuts, weights = pick(even)
    if hist.sum() < 1000:
        hist, cuts, weights = pick(good)
    if hist.sum() < 100:
        sys.exit("ERROR: fewer than 100 four-corner events above their crystals' turn-on: not enough Lu-176 "
                 "for a keV scale (use more runs, --multi)")
    inner = sim.e[sim.ring == len(RINGS) - 1]
    sm, cut = lin_median(hist), weighted_median(cuts, weights)
    k = float(np.median(inner)) / sm
    for _ in range(6):
        k = float(np.median(inner[inner > k * cut])) / sm
    return k


def crystal_factors(kc, kerr, fitted):
    """f = k_c / k_ref, k_ref = the median k_c of the inner 12 x 12 crystals fitted (of all fitted, when fewer than
    MIN_RING of them are), so that f = 1 is a typical inner crystal whatever the data set; crystals without a fit:
    the median factor of their ring (or of the next ring inward)."""
    inner = fitted & (CRYSTAL_RING == len(RINGS) - 1)
    kmed = float(np.median(kc[inner] if inner.sum() >= MIN_RING else kc[fitted]))
    f = np.where(fitted, kc / kmed, np.nan)
    ferr = np.where(fitted, kerr / kmed, np.nan)
    how = np.array(["own" if fitted[c] else "" for c in range(NCRYS + 1)], dtype=object)
    med, spread = {}, {}
    for q in range(len(RINGS)):
        m = fitted & (CRYSTAL_RING == q)
        if m.sum() >= MIN_RING:
            med[q] = float(np.median(f[m]))
            spread[q] = float(1.4826 * np.median(np.abs(f[m] - med[q])))
    for c in range(1, NCRYS + 1):
        if fitted[c]:
            continue
        q = int(CRYSTAL_RING[c])
        while q < len(RINGS) - 1 and q not in med:
            q += 1
        if q in med:
            f[c], ferr[c], how[c] = med[q], spread[q], f"ring {q + 1}"
        else:
            f[c], ferr[c], how[c] = 1.0, float("nan"), "none"
    f[0], ferr[0], how[0] = 1.0, float("nan"), "no crystal"
    return f, ferr, how, kmed


def window_cells(G, f, share, margin, k_cur, e_range, T_floor=None):
    """The joint fit's events: per crystal and threshold its bins in its window of s x f, from max(margin x the
    turn-on, e_range[0] / k_cur) to e_range[1] / k_cur (each on the nearest bin edge of s). T_floor: every threshold
    at least this (the run-by-run check). Returns the Joint, the events in the windows per crystal and the windows'
    lower ends (s x f) with their events."""
    cells = {}
    nwin = np.zeros(NCRYS + 1, np.int64)
    lows, cnts = [], []
    for T, hs in G:
        Tw = max(T, T_floor) if T_floor is not None else T
        for c in range(1, NCRYS + 1):
            fc = f[c]
            if not (np.isfinite(share[c]) and np.isfinite(fc) and fc > 0):
                continue
            lo = max(margin * Tw / share[c] * fc, e_range[0] / k_cur)
            hi = e_range[1] / k_cur
            a, b = snap(lo / fc, hi / fc)
            if b <= a:
                continue
            h = hs[c, a:b]
            N = int(h.sum())
            if N <= 0:
                continue
            nz = np.nonzero(h)[0]
            q = int(CRYSTAL_RING[c])
            d = cells.setdefault(q, {"lo": [], "hi": [], "n": [], "a": [], "b": [], "N": []})
            d["lo"].append(S_EDGES[a + nz] * fc)
            d["hi"].append(S_EDGES[a + nz + 1] * fc)
            d["n"].append(h[nz].astype(np.float64))
            d["a"].append(np.array([S_EDGES[a] * fc]))
            d["b"].append(np.array([S_EDGES[b] * fc]))
            d["N"].append(np.array([float(N)]))
            nwin[c] += N
            lows.append(S_EDGES[a] * fc)
            cnts.append(N)
    return Joint(cells), nwin, np.array(lows), np.array(cnts, np.float64)


def calibrate(G, HR, sim, args):
    t0 = time.time()
    share, n_four, n_far = shares(HR)
    k = start_scale(G, share, args.margin, sim)
    print(f"  weakest-corner shares of {int(np.isfinite(share[1:]).sum())} crystals; first scale "
          f"{k:.4e} keV per ADC x ns ({mc.clock(time.time() - t0)})")
    a, k_prev, rounds = A_START, np.full(NCRYS + 1, k), []
    for it in range(ITERATIONS):
        cdf, pdf = smear(sim.P, a)
        kc = np.full(NCRYS + 1, np.nan)
        kerr = np.full(NCRYS + 1, np.nan)
        nwin = np.zeros(NCRYS + 1, np.int64)
        at_limit = np.zeros(NCRYS + 1, bool)
        bar = mc.Progress(f"Crystals, round {it + 1}", NCRYS)
        for c in range(1, NCRYS + 1):
            bar.update()
            if not np.isfinite(share[c]):
                continue
            parts = []
            for T, hs in G:
                lo = max(args.margin * T / share[c], args.e_range[0] / k_prev[c])
                ia, ib = snap(lo, args.e_range[1] / k_prev[c])
                if ib <= ia:
                    continue
                h = hs[c, ia:ib].astype(np.float64)
                if h.sum() <= 0:
                    continue
                nz = np.nonzero(h)[0]
                parts.append((S_EDGES[ia + nz], S_EDGES[ia + nz + 1], h[nz], S_EDGES[ia], S_EDGES[ib], h.sum()))
            nwin[c] = int(sum(p[5] for p in parts))
            if nwin[c] < args.min_events:
                continue
            cells = (np.concatenate([p[0] for p in parts]), np.concatenate([p[1] for p in parts]),
                     np.concatenate([p[2] for p in parts]), np.array([p[3] for p in parts]),
                     np.array([p[4] for p in parts]), np.array([p[5] for p in parts]))
            q = int(CRYSTAL_RING[c])
            lnk, err, limit = fit_scale(cells, cdf[q], math.log(k_prev[c]))
            if limit:
                at_limit[c] = True
                continue
            kc[c], kerr[c] = math.exp(lnk), math.exp(lnk) * err
        bar.close()
        fitted = np.isfinite(kc)
        fitted[0] = False
        if fitted.sum() < MIN_RING:
            sys.exit(f"ERROR: only {int(fitted.sum())} crystals have {args.min_events} events in their window: not "
                     "enough Lu-176 for a keV scale (use more runs, --multi, or a lower --min-events)")
        f, ferr, how, kmed = crystal_factors(kc, kerr, fitted)
        J = window_cells(G, f, share, args.margin, kmed, args.e_range)[0]
        lnk, a, elnk, ea, fmin = fit_joint(J, sim.P, math.log(kmed), a)
        k = math.exp(lnk)
        k_prev = np.where(np.arange(NCRYS + 1) > 0, f * k, k)
        rounds.append((it + 1, int(fitted.sum()), kmed, k, a, J.n))
        print(f"  round {it + 1}: {int(fitted.sum())} crystals fitted, reference k_c {kmed:.5e}; one scale k "
              f"{k:.5e} keV per ADC x ns, sigma/E at 662 keV {100 * a:.2f} %, {J.n:,} events "
              f"({mc.clock(time.time() - t0)})")
    k_win = k                       # the windows once more with the final scale, and the fit on them: the plot,
    J, nwin_final, lows, cnts = window_cells(G, f, share, args.margin, k_win, args.e_range)   # summary, systematics
    lnk, a, elnk, ea, fmin = fit_joint(J, sim.P, math.log(k), a)
    k = math.exp(lnk)
    cdf, pdf = smear(sim.P, a)
    edges = np.arange(args.e_range[0], args.e_range[1] + 0.5 * FIT_BIN_KEV, FIT_BIN_KEV)
    data, model = J.binned(k, cdf, edges)
    use = model > 5
    chi2 = float((((data - model) ** 2) / np.maximum(model, 1e-9))[use].sum())
    mode = float(OBS_MID[np.argmax(np.where(OBS_MID > 300, pdf[len(RINGS) - 1], 0))])
    order = np.argsort(k * lows)
    cum = np.cumsum(cnts[order])
    fit_from = float((k * lows)[order][np.searchsorted(cum, 0.05 * cum[-1])])
    return argparse.Namespace(share=share, n_four=n_four, n_far=n_far, kc=kc, kerr=kerr, nwin=nwin,
                              at_limit=at_limit, fitted=fitted, f=f, ferr=ferr, how=how, kmed=kmed, k=k, a=a,
                              k_win=k_win, k_stat=k * elnk, a_err=ea, rounds=rounds, n_fit=J.n, J=J, edges=edges,
                              data=data, model=model, chi2=chi2, ndf=int(use.sum()) - 2, cdf=cdf, pdf=pdf,
                              fit_from=fit_from, mode=mode)


def systematics(G, sim, cal, args):
    """k refitted (with a) on all the events in the windows for each change of the method; shifts against the
    default fit."""
    lo_e, hi_e = args.e_range
    cases = [("default", "", dict()),
             ("margin 1.5 x the turn-on", "margin", dict(margin=1.5)),
             ("margin 3 x the turn-on", "margin", dict(margin=3.0)),
             (f"upper end {hi_e - 100:.0f} keV", "upper end", dict(e_range=(lo_e, hi_e - 100))),
             (f"upper end {hi_e + 100:.0f} keV", "upper end", dict(e_range=(lo_e, hi_e + 100))),
             ("one simulated spectrum for all crystals", "template", dict(one=True)),
             ("sigma / E constant", "resolution form", dict(const=True))]
    out = []
    bar = mc.Progress("Systematic check", len(cases))
    for name, group, kw in cases:
        J = window_cells(G, cal.f, cal.share, kw.get("margin", args.margin), cal.k_win,
                         kw.get("e_range", args.e_range))[0]
        lnk, a, _, _, _ = fit_joint(J, sim.P_one if kw.get("one") else sim.P, math.log(cal.k), cal.a,
                                    const=kw.get("const", False), errors=False)
        out.append((name, group, math.exp(lnk), a, J.n))
        bar.update()
    bar.close()
    base = out[0][2]
    shifts = {}
    for name, group, k, a, n in out[1:]:
        shifts[group] = max(shifts.get(group, 0.0), abs(k / base - 1))
    return out, base, float(math.sqrt(sum(v ** 2 for v in shifts.values()))), shifts


def per_run(R, sim, cal, args):
    """The scale of each run against the others: k of each run alone (crystal factors and resolution of all the runs),
    every run with the windows of the highest threshold among the runs with 1000 events in their own windows (so all
    are fitted on the same part of the spectrum: a window starting above the hump shifts k by itself), relative to
    their weighted mean; the runs' histograms read again one at a time. Returns [(k_run / mean - 1, its error, events
    in the run's own windows)], that threshold."""
    nan = float("nan")
    own, fits = [], []
    bar = mc.Progress("Run by run", 2 * len(R))
    for r in R:                             # 1: each run's events in its own windows (and which runs have 1000)
        z = read_partial(r.path, ("hs",))
        if z is None or not np.isfinite(r.T):
            own.append(0)
        else:
            own.append(window_cells([(r.T, z["hs"])], cal.f, cal.share, args.margin, cal.k, args.e_range)[0].n)
        bar.update(note=r.name)
    enough = [i for i, n in enumerate(own) if n >= 1000]
    if len(R) < 2 or not enough:
        bar.close()
        return [(nan, nan, own[i]) for i in range(len(R))], nan
    T_common = max(R[i].T for i in enough)
    for i, r in enumerate(R):                # 2: each run alone in the common windows
        z = read_partial(r.path, ("hs",))
        J = window_cells([(r.T, z["hs"])], cal.f, cal.share, args.margin, cal.k, args.e_range,
                         T_floor=T_common)[0] if z is not None and np.isfinite(r.T) else None
        bar.update(note=r.name)
        if J is None or J.n < 1000:
            fits.append((nan, nan))
            continue
        f = lambda x: J.nll(x, cal.cdf)     # noqa: E731
        lk0 = math.log(cal.k)
        res = minimize_scalar(f, bounds=(lk0 - 0.3, lk0 + 0.3), method="bounded", options={"xatol": 1e-6})
        h = 1e-3
        d2 = (f(res.x + h) - 2 * res.fun + f(res.x - h)) / h ** 2
        k = math.exp(res.x)
        fits.append((k, k / math.sqrt(d2) if d2 > 0 else nan))
    bar.close()
    ok = [(k, e) for k, e in fits if np.isfinite(k) and np.isfinite(e) and e > 0]
    if not ok:
        return [(nan, nan, own[i]) for i in range(len(R))], T_common
    w = np.array([1 / e ** 2 for k, e in ok])
    ref = float((w * np.array([k for k, e in ok])).sum() / w.sum())
    return [(k / ref - 1, e / ref, own[i]) for i, (k, e) in enumerate(fits)], T_common


def in_window(G, cal, lo, hi):
    """Four-corner events with E = k x f x s from lo to hi keV (each s bin by its overlap)."""
    n = 0.0
    for T, hs in G:
        sc_lo = lo / (cal.k * cal.f)                        # per crystal: the window in s
        sc_hi = hi / (cal.k * cal.f)
        w = np.clip((np.minimum(S_EDGES[None, 1:], sc_hi[:, None]) - np.maximum(S_EDGES[None, :-1], sc_lo[:, None]))
                    / S_BIN, 0.0, 1.0)
        n += float((w * hs[:, :-1]).sum())
    return n


# ---- step 5: the stop candidates ----

def stop_candidates(l2, cal, runs):
    """L2 muonic's stop candidates with a prompt LYSO event, in keV; None without L2 muonic results."""
    if not l2 or not os.path.isfile(l2):
        return None
    T, info = mx.load(l2)
    S = mx.numbers(T, info)
    names = {int(v): k for k, v in (info.get("run_index") or {}).items()}
    mine = {os.path.basename(os.path.normpath(r)) for r in runs}
    S.other_runs = sorted(set(names.values()) - mine)
    S.T, S.info, S.names, S.path = T, info, names, l2
    crystal = np.where(S.four, T["lyso_crystal"], 0).astype(np.int64)
    crystal = np.where((crystal >= 1) & (crystal <= NCRYS), crystal, 0)
    S.crystal = crystal
    S.f = np.where(S.four, cal.f[crystal], 1.0)
    S.ferr = np.where(S.four & (crystal > 0), cal.ferr[crystal], np.nan)
    S.how = np.where(S.four, cal.how[crystal], "corner missing")
    S.E = cal.k * S.f * T["lyso_q"]
    rel_k = math.hypot(cal.k_stat, cal.k_syst) / cal.k
    S.Eerr = S.E * np.sqrt(rel_k ** 2 + np.nan_to_num(S.ferr / S.f) ** 2)
    S.through_kev = cal.k * S.through_median if np.isfinite(S.through_median) else float("nan")
    return S


# ---- plots (one per file) ----

def crystal_map(ctx, name, values, title, sub, label, fmt, cap, cmap, vmin, vmax, marked=None):
    fig, ax = plt.subplots(figsize=(6.6, 6.2))
    v = np.asarray(values, np.float64).reshape(NPIX, NPIX)
    mark = np.zeros((NPIX, NPIX), bool) if marked is None else np.asarray(marked, bool).reshape(NPIX, NPIX)
    im = ax.imshow(np.ma.masked_invalid(np.where(mark, np.nan, v)), cmap=cmap, origin="upper",
                   extent=(0.5, NPIX + 0.5, NPIX + 0.5, 0.5), vmin=vmin, vmax=vmax, interpolation="nearest")
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cb.set_label(label)
    for i in range(NPIX):
        for j in range(NPIX):
            if np.isfinite(v[i, j]):
                if mark[i, j]:                       # not measured: blank cell, value in parentheses
                    ax.text(j + 1, i + 1, f"({fmt(v[i, j])})", ha="center", va="center", fontsize=3.6, color=MUTED)
                    continue
                norm = im.norm(v[i, j])
                dark = norm > 0.62 if cmap is SEQUENTIAL else abs(norm - 0.5) > 0.36
                ax.text(j + 1, i + 1, fmt(v[i, j]), ha="center", va="center", fontsize=3.6,
                        color=SURFACE if dark else INK)
    ticks = [1, 5, 10, 15, 20]
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.set_xlabel("crystal column (along yy)")
    ax.set_ylabel("crystal row (along xx)")
    ax.grid(False)
    mc.title(ax, title, sub)
    mc.caption(ax, cap)
    ctx.save(fig, name)


def plot_window(ctx, R, cal, args):
    counts = {}
    for r in R:
        counts[r.T] = counts.get(r.T, 0) + r.n_four
    T_main = cal.T_main
    share = cal.share[1:]
    with np.errstate(divide="ignore", invalid="ignore"):
        start = np.maximum(cal.k * cal.f[1:] * args.margin * T_main / share, args.e_range[0])
    others = sorted(t for t in counts if t != T_main and np.isfinite(t))
    crystal_map(ctx, "crystal_window", start, "Where each crystal's window starts",
                f"{args.margin:g} × the turn-on of its weakest corner, threshold {T_main:.0f} ADC",
                "window start (keV)", lambda x: f"{x:.0f}",
                f"An event keeps all four corners only when its weakest corner passes its threshold. The weakest "
                f"corner's median share of s in each crystal gives the turn-on; from {args.margin:g} × the turn-on "
                f"up (never below {args.e_range[0]:.0f} keV) no event is lost, and the fits use each crystal's events "
                f"from there to {args.e_range[1]:.0f} keV (its window). Values for the runs at {T_main:.0f} ADC "
                f"({100 * counts[T_main] / max(sum(counts.values()), 1):.0f} % of the four-corner events)"
                + (f"; at {', '.join(f'{t:.0f}' for t in others)} ADC the windows start "
                   f"{', '.join(f'{t / T_main:.2g}' for t in others)} times as high" if others else "")
                + f". The Lu-176 hump peaks near {cal.mode:.0f} keV: where the window starts above it, the crystal "
                "has too few events for its own factor. Empty: fewer than "
                f"{MIN_SHARE_EVENTS} four-corner events.", SEQUENTIAL, float(np.nanmin(start)),
                float(np.nanmax(start)))


def plot_factors(ctx, cal, args):
    f = cal.f[1:]
    span = max(0.05, float(np.nanmax(np.abs(f - 1))))
    own = cal.fitted[1:]
    rings = {}
    for c in range(1, NCRYS + 1):
        if not cal.fitted[c]:
            rings[cal.how[c]] = rings.get(cal.how[c], 0) + 1
    crystal_map(ctx, "crystal_factors", f, "Crystal factors f",
                f"E = k × f × s, k = {cal.k:.4e} keV per ADC × ns", "f = k_c / k_ref",
                lambda x: f"{x:.2f}",
                f"Each crystal's own scale k_c from a fit of the simulated Lu-176 spectrum of its ring to its "
                f"events in its window; f = k_c / k_ref, k_ref the median k_c of the inner 12 × 12 crystals "
                f"(f > 1: less signal per keV than a typical inner crystal). {int(own.sum())} crystals fitted "
                f"(median {int(np.median(cal.nwin[1:][own]))} events in "
                f"the window, median error of f {100 * float(np.nanmedian(cal.ferr[1:][own])):.1f} %). "
                f"Blank, in parentheses: {int((~own).sum())} crystals with fewer than {args.min_events} events in "
                "their window (not measured), given the median factor of a ring (" +
                ", ".join(f"{v} from {k}" for k, v in sorted(rings.items())) +
                "; ring 1 is the outermost). Spread of the fitted factors (10-90 %): "
                f"{np.nanpercentile(f[own], 10):.3f} .. {np.nanpercentile(f[own], 90):.3f}.",
                dc.DIVERGING, 1 - span, 1 + span, marked=~own)


def plot_fit(ctx, cal, sim, syst):
    edges, data, model = cal.edges, cal.data, cal.model
    mid = 0.5 * (edges[1:] + edges[:-1])
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(6.4, 5.4), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
    m = data > 0
    ax.errorbar(mid[m], data[m], yerr=np.sqrt(data[m]), fmt="o", ms=3, color=INK, mec=SURFACE, mew=0.6,
                elinewidth=0.8, capsize=0, label=f"events in the windows: {int(round(data.sum())):,}", zorder=4)
    ax.plot(mid, model, color=CATEGORICAL[0], lw=1.4, label="simulated Lu-176, fitted", zorder=3)
    ax.set_ylabel(f"events per {FIT_BIN_KEV:.0f} keV")
    ax.set_ylim(0, 1.45 * max(float(data.max()), float(model.max())))
    r = np.where(model > 5, data / np.maximum(model, 1e-9), np.nan)
    ax2.axhline(1.0, color=MUTED, lw=0.8)
    ax2.errorbar(mid, r, yerr=np.where(model > 5, np.sqrt(np.maximum(data, 1)) / np.maximum(model, 1e-9), np.nan),
                 fmt="o", ms=2.5, color=INK, elinewidth=0.7, capsize=0)
    lim = max(0.1, min(0.5, 1.2 * float(np.nanmax(np.abs(r - 1))) if np.isfinite(r).any() else 0.1))
    ax2.set_ylim(1 - lim, 1 + lim)
    ax2.set_ylabel("data / fit")
    ax2.set_xlabel("E = k × f × s (keV)")
    ax2.set_xlim(edges[0], edges[-1])
    inb = (mid >= mx.LU_ONSETS[0][0]) & (mid <= mx.LU_ONSETS[-1][0])
    top = max(float(data[inb].max()), float(model[inb].max())) if inb.any() else 0.0
    mx.mark_lu176(ax, 1.0, min(0.8, max(0.3, 1.1 * top / ax.get_ylim()[1])), label="Lu-176 onsets")
    for e, _ in mx.LU_ONSETS:
        if edges[0] <= e <= edges[-1]:
            ax2.axvline(e, color=CATEGORICAL[1], lw=1.0, ls=":")
    ax.legend(loc="upper right", fontsize=7, frameon=False)
    mc.title(ax, "Lu-176 in the panel: the keV scale",
             f"k = {cal.k:.4e} ± {cal.k_stat:.1e} (stat) ± {cal.k_syst:.1e} (syst) keV per ADC × ns")
    mc.caption(ax2, f"Each crystal's events from where its four corners are complete (its window) up to "
                    f"{edges[-1]:.0f} keV, with its factor f; the line: the simulated Lu-176 spectrum of each "
                    f"crystal's ring (TOFmeter, {sim.n:,} decays in the panel's 20 × 20 crystals of "
                    "6.25 × 6.25 × 3 mm),"
                    f" smeared with sigma(E) = a √(662 keV × E), each crystal's part normalised in its window "
                    f"(binned fit: s in bins of {S_BIN:.0f} ADC × ns). "
                    f"Fitted: k and a = {100 * cal.a:.2f} ± {100 * cal.a_err:.2f} % (sigma / E at 662 keV); "
                    f"chi2 / ndf = {cal.chi2:,.0f} / {cal.ndf}. The statistical error is tiny; the systematic one "
                    f"({100 * syst:.2f} %) is how much k moves with the margin, the fit's upper end, one spectrum for "
                    "all rings or sigma / E constant. Dotted orange: where a decay's sum starts, its electron (0–596 "
                    "keV) adding on top: 290 keV (the 307 keV γ escaped, 88 + 202 keV kept), 395 keV (the 202 keV γ "
                    "escaped, 88 + 307 kept) and 597 keV (all three kept: the peak above 600 keV); each is a step up, "
                    "not a peak, and no γ shows as a peak of its own, as the four corners add up every crystal. "
                    "Bracket: 597 − 290 = 307 keV, the 307 keV γ.")
    ctx.save(fig, "lu176_fit")


# ---- summary, tables ----

def al_window(cal):
    """Al K-alpha +- 2 sigma (keV)."""
    e = AL_LINES[0][1]
    sig = cal.a * math.sqrt(REF_KEV * e)
    return e - 2 * sig, e + 2 * sig, sig


def report(out, R, G, sim, cal, syst_rows, syst_base, runs_k, S, args, made, n_made):
    lines = []
    say = lines.append
    n_all = sum(r.n_all for r in R)
    n_four_all = sum(r.n_four for r in R)
    say(f"lyso_energy.py {VERSION}  ·  {mc.now_text()}")
    say(f"Runs     : {', '.join(r.name for r in R)} ({len(R)} run{'s' if len(R) != 1 else ''})")
    say(f"LYSO     : each run's {LYSO_EVENTS} in its LYSO folder ({R[0].script}), counted into the run's histograms "
        f"(L3/lyso_energy/{PARTIAL}; {n_made} made now, {len(R) - n_made} kept)")
    n_red = sum(r.reduced for r in R)
    if n_red:
        say(f"           {n_red} reduced run{'s' if n_red != 1 else ''} ({REDUCTION}): histograms of the full data, "
            "made before the reduction")
    say(f"Lu-176   : {sim.path} ({sim.n:,} decays; simulated median per ring, outermost to inner: "
        + ", ".join(f"{m:.0f}" for m in sim.median) + " keV)")
    say("")
    say("1. Spectrum, no selection: the events with all four corners")
    say(f"  {'run':9s} {'threshold':>16s} {'from':>9s} {'span s':>8s} {'busy':>6s} {'events':>11s} {'4 corners':>10s} "
        f"{'%':>5s} {'in windows':>10s} {'k vs mean':>15s}")
    n_win = 0
    for i, r in enumerate(R):
        g, eg, nw = runs_k[i]
        n_win += nw
        dev = f"{100 * g:+.2f} ± {100 * eg:.2f} %" if np.isfinite(g) else "-"
        say(f"  {r.name:9s} {r.T_text:>16s} {r.T_from:>9s} {r.span:8.1f} {100 * r.busy:5.1f}% {r.n_all:11,d} "
            f"{r.n_four:10,d} {100 * r.n_four / max(r.n_all, 1):5.1f} {nw:10,d} {dev:>15s}")
    say(f"  all      {'':>16s} {'':>9s} {'':>8s} {'':>6s} {n_all:11,d} {n_four_all:10,d} "
        f"{100 * n_four_all / max(n_all, 1):5.1f} {n_win:10,d}")
    if np.isfinite(cal.T_common):
        say("  (busy: the LYSO channels' dead share of the run; k vs mean: k of the run alone (crystal factors and "
            f"resolution of all) against the runs' weighted mean (lower: more signal per keV), every run fitted in "
            f"the windows of "
            f"{cal.T_common:.0f} ADC (the same part of the spectrum for all: a window starting above the hump shifts "
            "k by itself); '-': fewer than 1000 events there)")
    else:
        say("  (busy: the LYSO channels' dead share of the run; k vs mean: only with several runs)")
    say("")
    say("2. Turn-on of the four corners")
    own = np.isfinite(cal.share[1:])
    say(f"  weakest-corner share (height / s, ADC per ADC x ns) of {int(own.sum())} crystals: median "
        f"{np.nanmedian(cal.share[1:]):.2e}, 10-90 % {np.nanpercentile(cal.share[1:], 10):.2e} .. "
        f"{np.nanpercentile(cal.share[1:], 90):.2e} (centre high, corners low)")
    say(f"  window: from {args.margin:g} x the turn-on (threshold / share) and at least {args.e_range[0]:.0f} keV, "
        "up to "
        f"{args.e_range[1]:.0f} keV")
    for q in range(len(RINGS)):
        m = CRYSTAL_RING[1:] == q
        with np.errstate(divide="ignore", invalid="ignore"):
            start = np.maximum(cal.k * cal.f[1:][m] * args.margin * cal.T_main / cal.share[1:][m], args.e_range[0])
        say(f"    {RINGS[q]:15s}: median window start at {cal.T_main:.0f} ADC, keV: {np.nanmedian(start):6.0f}"
            f"   events in windows per crystal: median {int(np.median(cal.nwin[1:][m]))}")
    say("")
    say("3. Crystal factors f = k_c / k_ref (E = k x f x s)")
    fitted = cal.fitted[1:]
    say(f"  fitted from their own events: {int(fitted.sum())} of {NCRYS} (at least {args.min_events} events in the "
        f"window; {int(cal.at_limit.sum())} fits ran to their limit); k_ref = median k_c of the inner 12 x 12 "
        f"crystals: {cal.kmed:.5e} (f = 1: a typical inner crystal)")
    for q in range(len(RINGS)):
        m = (CRYSTAL_RING[1:] == q)
        fm = fitted & m
        txt = (f"median f {np.median(cal.f[1:][fm]):.3f}, 10-90 % {np.percentile(cal.f[1:][fm], 10):.3f} .. "
               f"{np.percentile(cal.f[1:][fm], 90):.3f}") if fm.any() else "none fitted"
        fb = sorted({cal.how[c] for c in range(1, NCRYS + 1) if m[c - 1] and not cal.fitted[c]})
        say(f"    {RINGS[q]:15s}: {int(fm.sum()):3d} of {int(m.sum()):3d} fitted, {txt}"
            + (f"; the others: {', '.join(fb)}" if fb else ""))
    say("")
    say("4. One keV scale")
    rel = 100 * math.hypot(cal.k_stat, cal.k_syst) / cal.k
    say(f"  k = {cal.k:.5e} ± {cal.k_stat:.1e} (stat) ± {cal.k_syst:.1e} (syst) keV per ADC x ns  "
        f"(± {rel:.2f} % in all)")
    say(f"  1 keV = {1 / cal.k:.1f} ADC x ns;  1000 ADC x ns = {1000 * cal.k:.3f} keV")
    lo, hi, sig = al_window(cal)
    say(f"  resolution: sigma / E = {100 * cal.a:.2f} ± {100 * cal.a_err:.2f} % at 662 keV (sigma ~ sqrt(E)); at Al "
        f"K-alpha {AL_LINES[0][1]} keV: sigma {sig:.1f} keV ({100 * sig / AL_LINES[0][1]:.1f} %), s = "
        f"{AL_LINES[0][1] / cal.k:,.0f} ADC x ns for f = 1")
    mode = cal.mode
    say(f"  the Lu-176 hump (inner crystals, simulated and smeared): peak {mode:.0f} keV = {mode / cal.k:,.0f} "
        "ADC x ns of s x f")
    say(f"  fit: {cal.n_fit:,} events, binned (s in {S_BIN:.0f} ADC x ns bins), chi2 / ndf = {cal.chi2:,.0f} / "
        f"{cal.ndf} in {FIT_BIN_KEV:.0f} keV bins (the simulated shape agrees with the data to a few % per bin; chi2 "
        "counts that against very many events)")
    say("  rounds (crystal fits -> one scale): " + "; ".join(
        f"{i}: {n} crystals, k {k:.5e}, a {100 * a:.2f} %" for i, n, km, k, a, nn in cal.rounds))
    say(f"  systematic check (all {syst_rows[0][4]:,} events in the windows): default k {syst_base:.5e}")
    for name, group, k, a, n in syst_rows[1:]:
        say(f"    {name:42s} k {k:.5e} ({100 * (k / syst_base - 1):+.2f} %), a {100 * a:.2f} %, {n:,} events")
    say(f"    systematic error: the largest shift of each kind, in quadrature: {100 * cal.k_syst / cal.k:.2f} %")
    say("")
    say("5. Stop candidates (L2 muonic, selected as in L3 muonic_xray)")
    if S is None:
        say("  no L2 muonic results of these runs: run ../../L2/muonic/muonic_select.py (and then this again)")
    else:
        say(f"  input: {S.path} ({S.info.get('script', '?')})")
        if S.other_runs:
            say(f"  NOTE: L2 muonic holds runs outside this calibration: {', '.join(S.other_runs)}")
        n_stop, n_prompt, n_four, n_part = (int(x.sum()) for x in (S.stop, S.prompt, S.four, S.part))
        say(f"  stop candidates {n_stop}, with a prompt LYSO event {n_prompt}: {n_four} with four corners, {n_part} "
            "with a corner missing or bad")
        E4 = S.E[S.four]
        n_al = int(((E4 >= lo) & (E4 <= hi)).sum())
        n_al_v = int(((S.E >= lo) & (S.E <= hi) & S.four & S.no_bottom).sum())
        frac = None
        if np.isfinite(S.chance):
            frac = in_window(G, cal, lo, hi) / max(n_all, 1)
        say(f"  four-corner events within 2 sigma of Al K-alpha ({lo:.0f} .. {hi:.0f} keV): {n_al}"
            + (f"; expected by chance from Lu-176: {S.chance * frac:.4f} (L2's {S.chance:.3f} chance events x the "
               f"{100 * frac:.2f} % of all LYSO events that are four-corner events in this window)" if frac is not
               None else ""))
        say(f"    of them without a bottom-layer hit (the bottom TOF veto of L3 muonic_xray's spectra): {n_al_v}"
            + (f"; expected by chance: {S.chance_veto * frac:.4f}" if frac is not None and
               np.isfinite(getattr(S, "chance_veto", float("nan"))) else ""))
        if np.isfinite(S.through_kev):
            say(f"  muons that went through the panel: median {S.through_kev:,.0f} keV ({S.n_through} events; "
                "far above the Lu-176 range, so it leans on the panel staying linear)")
        sel = np.where(S.prompt)[0]
        sel = sel[np.lexsort((S.T["event"][sel], S.T["run"][sel], ~S.four[sel]))]
        say(f"  {'run':9s} {'event':>7s} {'corners':>7s} {'crystal':>7s} {'ring':>4s} {'s (ADC ns)':>11s} "
            f"{'f':>6s} {'f from':>8s} {'E (keV)':>9s} {'+-':>6s}  note")
        for r in sel:
            four = bool(S.four[r])
            c = int(S.crystal[r])
            q = S.T["lyso_q"][r]
            charge = np.isfinite(q) and q > 0
            say(f"  {S.names.get(int(S.T['run'][r]), '?'):9s} {int(S.T['event'][r]):7d} "
                f"{mx.corners(S.T['lyso_mask'][r]):>7s} {c if four else 0:7d} "
                f"{int(CRYSTAL_RING[c]) + 1 if four and c else 0:4d} "
                + (f"{q:11,.0f} {S.f[r]:6.3f} {S.how[r] if four else '-':>8s} {S.E[r]:9.1f} {S.Eerr[r]:6.1f}  "
                   if charge else f"{'-':>11s} {'-':>6s} {'-':>8s} {'-':>9s} {'-':>6s}  ")
                + ("four corners" if four else mx.why_partial(S.T, r)
                   + (": a lower limit" if charge else ", no charge (not in the plot)")))
        say("  (ring 1 = outermost; f from: own fit, or a ring's median; +-: the scale's error k and f, not the "
            "resolution)")
    say("")
    say("Files: lyso_energy_summary.txt, lyso_calibration.json, crystals.csv"
        + (", stop_candidates_kev.csv" if S is not None else "") + ", plots/" + ", plots/".join(
            os.path.basename(p) for p in made))
    text = "\n".join(lines) + "\n"
    with open(os.path.join(out, "lyso_energy_summary.txt"), "w", encoding="utf-8") as f:
        f.write(text)
    print(text)


def num(x):
    """A number for the JSON file: null instead of NaN (strict JSON)."""
    return float(x) if x is not None and np.isfinite(x) else None


def write_tables(out, R, sim, cal, runs_k, S, args):
    created = mc.now_text()
    mc.write_json(os.path.join(out, "lyso_calibration.json"), {
        "script": f"lyso_energy.py {VERSION}", "created": created,
        "formula": "E_keV = k_kev_per_adc_ns * crystal_factor[crystal - 1] * s  (s = P + Q + R + S, ADC x ns; "
                   "crystal 1..400 from pqrs_area.py's flood map; no crystal: factor 1)",
        "k_kev_per_adc_ns": cal.k, "k_stat": num(cal.k_stat), "k_syst": num(cal.k_syst),
        "sigma_over_e_at_662_kev": cal.a, "sigma_over_e_err": num(cal.a_err),
        "resolution_model": "sigma(E) = a * sqrt(662 keV * E)",
        "margin": args.margin, "e_range_kev": list(args.e_range), "min_events": args.min_events,
        "fit": f"binned likelihood, s in bins of {S_BIN:.0f} ADC x ns (from each run's {PARTIAL})",
        "runs": [r.folder for r in R], "thresholds_adc": {r.name: num(r.T) for r in R},
        "k_vs_mean_by_run": {r.name: num(runs_k[i][0]) for i, r in enumerate(R)},
        "k_vs_mean_windows_threshold_adc": num(cal.T_common),
        "lu176_simulation": sim.path, "events_in_fit": cal.n_fit, "chi2": cal.chi2, "ndf": cal.ndf,
        "crystal_map": sorted({r.crystal_map for r in R}),
        "crystal_factor": [float(x) for x in cal.f[1:]],
        "crystal_factor_err": [num(x) for x in cal.ferr[1:]],
        "crystal_factor_from": [str(x) for x in cal.how[1:]]})
    T_med = cal.T_main
    with open(os.path.join(out, "crystals.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["crystal", "row", "col", "ring", "four_corner_events", "weakest_share", "events_far_above",
                    f"window_start_kev_at_{T_med:.0f}adc", "window_events", "k_c", "k_c_err", "factor",
                    "factor_err", "factor_from"])
        for c in range(1, NCRYS + 1):
            sh = cal.share[c]
            start = max(cal.k * cal.f[c] * args.margin * T_med / sh, args.e_range[0]) if np.isfinite(sh) else np.nan
            w.writerow([c, (c - 1) // NPIX + 1, (c - 1) % NPIX + 1, int(CRYSTAL_RING[c]) + 1, int(cal.n_four[c]),
                        f"{sh:.4e}" if np.isfinite(sh) else "", int(cal.n_far[c]),
                        f"{start:.1f}" if np.isfinite(start) else "", int(cal.nwin[c]),
                        f"{cal.kc[c]:.5e}" if np.isfinite(cal.kc[c]) else "",
                        f"{cal.kerr[c]:.2e}" if np.isfinite(cal.kerr[c]) else "", f"{cal.f[c]:.4f}",
                        f"{cal.ferr[c]:.4f}" if np.isfinite(cal.ferr[c]) else "", cal.how[c]])
    if S is None:
        return
    sel = np.where(S.prompt)[0]
    sel = sel[np.lexsort((S.T["event"][sel], S.T["run"][sel], ~S.four[sel]))]
    with open(os.path.join(out, "stop_candidates_kev.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["run", "event", "four_corners", "corners", "crystal", "row", "col", "ring", "s_adc_ns", "factor",
                    "factor_from", "E_keV", "E_scale_err_keV", "note"])
        for r in sel:
            four = bool(S.four[r])
            c = int(S.crystal[r]) if four else 0
            w.writerow([S.names.get(int(S.T["run"][r]), ""), int(S.T["event"][r]), int(four),
                        mx.corners(S.T["lyso_mask"][r]), c, (c - 1) // NPIX + 1 if c else 0,
                        (c - 1) % NPIX + 1 if c else 0, int(CRYSTAL_RING[c]) + 1 if c else 0,
                        f"{S.T['lyso_q'][r]:.0f}" if np.isfinite(S.T["lyso_q"][r]) else "",
                        f"{S.f[r]:.4f}", S.how[r] if four else "", f"{S.E[r]:.1f}" if np.isfinite(S.E[r]) else "",
                        f"{S.Eerr[r]:.1f}" if np.isfinite(S.Eerr[r]) else "",
                        "four corners" if four else mx.why_partial(S.T, r)
                        + (": a lower limit" if np.isfinite(S.T["lyso_q"][r]) and S.T["lyso_q"][r] > 0
                           else ", no charge")])


# ---- main ----

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("source", nargs="?", default=None, help="A run folder")
    ap.add_argument("--multi", nargs="*", default=None, metavar="RUN", help=mc.MULTI_HELP)
    ap.add_argument("--out", default=None, help="Output folder (default: L3/lyso_energy of the run or the runs)")
    ap.add_argument("--muonic", default=None, help="L2 muonic folder or its muonic.root (default: of the same runs)")
    ap.add_argument("--sim", default=SIM_DEFAULT, help="Simulated Lu-176 decays in the panel (TOFmeter ROOT file)")
    ap.add_argument("--margin", type=float, default=MARGIN, help="window start = margin x the turn-on (default 2)")
    ap.add_argument("--e-range", type=float, nargs=2, default=E_RANGE, metavar=("LO", "HI"),
                    help="keV: the windows' lowest start and their upper end (default 150 1000)")
    ap.add_argument("--min-events", type=int, default=MIN_EVENTS,
                    help="events in a crystal's window for its own factor (default 200)")
    ap.add_argument("--partials-only", action="store_true",
                    help="only step 0: make the runs' histograms where missing or out of date, then stop")
    ap.add_argument("--remake", action="store_true",
                    help="make the runs' histograms again (never a reduced run's: those come from the full data)")
    args = ap.parse_args()
    args.e_range = tuple(float(x) for x in args.e_range)
    if not (args.margin >= 1.0 and 0 <= args.e_range[0] < args.e_range[1] <= OBS_EDGES[-1] - 500):
        sys.exit("ERROR: --margin must be at least 1 and --e-range LO < HI, HI at most "
                 f"{OBS_EDGES[-1] - 500:.0f} keV")
    t0 = time.time()
    runs, out, l2 = locate(args)
    print(f"0/5 each run's histograms ({len(runs)} run{'s' if len(runs) > 1 else ''})")
    paths, n_made = partials(runs, args.remake)
    print(f"  {n_made} made, {len(runs) - n_made} kept")
    if args.partials_only:
        print(f"Histograms of {len(runs)} run{'s' if len(runs) > 1 else ''} ready ({mc.clock(time.time() - t0)})")
        return
    out = os.path.realpath(out)
    print("1/5 adding up the runs' four-corner events")
    G, HR, R = combine(runs, paths)
    maps = sorted({r.crystal_map for r in R})
    if len(maps) > 1:
        print("WARNING: the runs' crystal numbers come from different maps (" + "; ".join(maps) + "): crystal N may "
              "not be the same crystal in every run, so its factor mixes them (rerun pqrs_area.py on the odd runs)")
    if not G or not sum(int(hs.sum()) for T, hs in G):
        sys.exit("ERROR: no four-corner LYSO events with a known threshold in these runs")
    print(f"  {sum(r.n_four for r in R):,} four-corner events of {sum(r.n_all for r in R):,} LYSO events; "
          f"thresholds {', '.join(f'{T:g}' for T, _ in G)} ADC")
    print(f"2/5 reading the simulated Lu-176 decays: {args.sim}")
    sim = read_sim(args.sim)
    print(f"3/5 crystal factors and one keV scale ({ITERATIONS} rounds)")
    cal = calibrate(G, HR, sim, args)
    counts = {}
    for r in R:
        counts[r.T] = counts.get(r.T, 0) + r.n_four
    cal.T_main = max((t for t in counts if np.isfinite(t)), key=counts.get)     # the threshold of most events
    print("4/5 systematic check and run by run")
    syst_rows, syst_base, cal.k_syst_rel, _ = systematics(G, sim, cal, args)
    cal.k_syst = cal.k * cal.k_syst_rel
    runs_k, cal.T_common = per_run(R, sim, cal, args)
    print("5/5 stop candidates, plots, summary")
    S = stop_candidates(l2, cal, runs)
    label = mc.combined_name([r.folder for r in R])
    ctx = mc.PlotContext(out, f"{label}  ·  L3 lyso_energy.py {VERSION}  ·  {datetime.date.today():%Y-%m-%d}")
    for name in RETIRED_PLOTS:          # duplicates dropped in 0.2.1 (the user, 2026-12-16): no stale copies left
        old = os.path.join(ctx.plots, f"{name}.png")
        if os.path.isfile(old):
            os.remove(old)
    plot_window(ctx, R, cal, args)
    plot_factors(ctx, cal, args)
    plot_fit(ctx, cal, sim, cal.k_syst_rel)
    write_tables(out, R, sim, cal, runs_k, S, args)
    report(out, R, G, sim, cal, syst_rows, syst_base, runs_k, S, args, ctx.made, n_made)
    print(f"Plots: {len(ctx.made)} in {ctx.plots}")
    print(f"Results in {out}  ({mc.clock(time.time() - t0)})")


if __name__ == "__main__":
    main()
