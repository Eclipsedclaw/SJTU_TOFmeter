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

Usage (ROOT's environment, /usr/bin/python3):
    python3 lyso_energy.py --multi 109-114
    python3 lyso_energy.py /data/data/jiancheng/DAQ_yy_data/raw/run00113
Options: --out DIR, --muonic DIR|FILE (L2 muonic results; default: those of the same runs), --sim FILE (Lu-176 decays,
default the TOFmeter lyso20_concept run), --margin 2, --e-range 150 1000 (keV), --min-events 200.
Needs each run's LYSO/pqrs/lyso_events.root (../../scripts/pqrs_area.py 1.1.0 or later) and its .conf (thresholds);
for step 5 the L2 muonic results of the same runs (../../L2/muonic/muonic_select.py; without them steps 1-4 only).
Output (several runs: <data>/combined/runAAAAA-BBBBB/L3/lyso_energy; one run: runNNNNN/L3/lyso_energy; or --out):
    lyso_energy_summary.txt   the steps and the numbers
    lyso_calibration.json     k, its errors, the resolution and the 400 crystal factors: E = k x f[crystal - 1] x s
    crystals.csv              per crystal: ring, events, weakest-corner share, window, k_c, factor
    stop_candidates_kev.csv   the stop candidates' prompt LYSO events in keV
    plots/ (one plot per file):
        lyso_spectrum_raw                  s of every four-corner LYSO event as measured (no selection)
        crystal_window                     where each crystal's window starts (keV)
        crystal_factors                    the crystal factors f
        lu176_fit                          the events in the windows against the fitted simulation, and their ratio;
                                           Lu-176's onsets 290, 395, 597 keV dotted, with a 307 keV bracket
        lyso_spectrum_kev                  every four-corner LYSO event in keV
        stop_spectrum_kev                  the stop candidates' four-corner prompt LYSO events in keV
        stop_spectrum_missing_corners_kev  their other prompt LYSO events (sum of the corners present: lower limits)
        stop_spectrum_all_kev              every prompt LYSO event of the stop candidates, four corners or not
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import csv
import datetime
import glob
import math
import sys
import time

import numpy as np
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
from matplotlib.ticker import MaxNLocator  # noqa: E402

VERSION = "0.2.0"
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
SYST_EVENTS = 400_000           # events (a random part, fixed seed) for the refits of the systematic check
SEED = 20261211
TRUE_EDGES = np.arange(0.0, 1402.0, 2.0)        # simulated energy (keV)
TRUE_MID = 0.5 * (TRUE_EDGES[1:] + TRUE_EDGES[:-1])
OBS_EDGES = np.arange(0.0, 3002.0, 2.0)         # smeared energy (keV)
OBS_MID = 0.5 * (OBS_EDGES[1:] + OBS_EDGES[:-1])
FIT_BIN_KEV = 10.0
AL_LINES = ((r"Al K$\alpha$", 346.8), (r"Al K$\beta$", 412.9))   # muonic Al (keV, measured)
STEPS_KEV = (10, 20, 25, 50, 100, 200, 250, 500)                  # stop spectra: bin widths, <= MAX_BINS bins
MAX_BINS = 80
FINE_KEV = 20.0                                                    # stop spectra: the narrowest bin width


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


def read_run(run):
    """The four-corner events of one run's LYSO events: s, crystal, the weakest corner's height."""
    path = os.path.join(mc.level_dir(run, "LYSO"), LYSO_EVENTS)
    if not os.path.isfile(path):
        sys.exit(f"ERROR: no {path}: run ../../scripts/pqrs_area.py on {os.path.basename(run)} first")
    info = mc.read_info(path)
    df = mc.ROOT.RDataFrame("events", path)
    n_all = df.Count()
    d = df.Filter("complete == 1 && s > 0").AsNumpy(["s", "crystal", "hP", "hQ", "hR", "hS"])
    s = np.asarray(d["s"], np.float64)
    hmin = np.min(np.stack([np.asarray(d[f"h{r}"], np.float64) for r in "PQRS"], axis=1), axis=1) if len(s) \
        else np.zeros(0)
    T, T_text, T_from = thresholds(run, info, hmin)
    busy = info.get("busy_fraction") or {}
    return argparse.Namespace(folder=run, name=os.path.basename(os.path.normpath(run)), path=path,
                              n_all=int(n_all.GetValue()), s=s, crystal=np.asarray(d["crystal"], np.int64),
                              hmin=hmin, T=T, T_text=T_text, T_from=T_from,
                              span=float(info.get("span_s", float("nan"))),
                              busy=float(np.mean(list(busy.values()))) if busy else float("nan"),
                              script=info.get("script", "?"), crystal_map=info.get("crystal_map", "?"))


def assemble(R):
    D = argparse.Namespace()
    D.s = np.concatenate([r.s for r in R])
    D.crystal = np.concatenate([r.crystal for r in R])
    D.hmin = np.concatenate([r.hmin for r in R])
    D.run = np.concatenate([np.full(len(r.s), i, np.int64) for i, r in enumerate(R)])
    D.T = np.concatenate([np.full(len(r.s), r.T) for r in R])
    D.crystal = np.where((D.crystal >= 1) & (D.crystal <= NCRYS), D.crystal, 0)
    D.ring = CRYSTAL_RING[D.crystal]
    D.order = np.argsort(D.crystal, kind="stable")
    D.bounds = np.searchsorted(D.crystal[D.order], np.arange(NCRYS + 2))
    return D


def of_crystal(D, c):
    return D.order[D.bounds[c]:D.bounds[c + 1]]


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


# ---- the model: the simulated spectra smeared with the resolution ----

def smear(P, a, const=False):
    """CDF (at OBS_EDGES) and density (per keV, at OBS_MID) of the spectra P (one per ring) smeared with
    sigma(E) = a sqrt(662 keV x E), or sigma = a x E (const)."""
    sig = a * (TRUE_MID if const else np.sqrt(REF_KEV * TRUE_MID))
    cdf = P @ ndtr((OBS_EDGES[None, :] - TRUE_MID[:, None]) / np.maximum(sig, 1e-6)[:, None])
    return cdf, np.diff(cdf, axis=1) / np.diff(OBS_EDGES)


def nll_one(lnk, s, lo, hi, cdf, pdf):
    """-ln L of the events s (one ring) for E = e^lnk x s, each normalised to its window lo..hi (same units as s)."""
    k = math.exp(lnk)
    dens = np.interp(k * s, OBS_MID, pdf)
    norm = np.interp(k * hi, OBS_EDGES, cdf) - np.interp(k * lo, OBS_EDGES, cdf)
    return -(np.log(np.maximum(dens, 1e-300)).sum() + len(s) * lnk - np.log(np.maximum(norm, 1e-300)).sum())


class Joint:
    """Events of many crystals in their windows (s x f), by ring; the windows' lower ends grouped (one per crystal
    and run), the upper end the same for all."""

    def __init__(self, sc, lo, hi, ring):
        self.n, self.hi, self.parts = len(sc), hi, []
        for q in range(len(RINGS)):
            m = ring == q
            if m.any():
                ulo, cnt = np.unique(lo[m], return_counts=True)
                self.parts.append((q, sc[m], ulo, cnt))

    def nll(self, lnk, cdf, pdf):
        k, total = math.exp(lnk), 0.0
        for q, sv, ulo, cnt in self.parts:
            dens = np.interp(k * sv, OBS_MID, pdf[q])
            norm = np.interp(k * self.hi, OBS_EDGES, cdf[q]) - np.interp(k * ulo, OBS_EDGES, cdf[q])
            total -= np.log(np.maximum(dens, 1e-300)).sum() + len(sv) * lnk \
                - (cnt * np.log(np.maximum(norm, 1e-300))).sum()
        return total

    def binned(self, k, cdf, edges):
        """Events and expectation per bin of E = k x s x f (keV)."""
        data = np.zeros(len(edges) - 1)
        model = np.zeros(len(edges) - 1)
        for q, sv, ulo, cnt in self.parts:
            data += np.histogram(k * sv, bins=edges)[0]
            lo_e, hi_e = k * ulo[:, None], k * self.hi
            F = lambda x: np.interp(x, OBS_EDGES, cdf[q])     # noqa: E731
            a = np.maximum(edges[None, :-1], lo_e)
            b = np.minimum(edges[None, 1:], hi_e)
            p = np.where(b > a, F(b) - F(a), 0.0) / np.maximum(F(hi_e) - F(lo_e), 1e-300)
            model += (cnt[:, None] * p).sum(axis=0)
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
        return J.nll(p[0], *smear(P, p[1], const))
    r = minimize(f, [lnk0, a0], method="Nelder-Mead",
                 options={"xatol": 1e-6, "fatol": 0.01, "maxiter": 600, "initial_simplex":
                          [[lnk0, a0], [lnk0 + 0.03, a0], [lnk0, a0 * 1.3]]})
    err = hessian_errors(f, r.x, (2e-4, 2e-3 * max(r.x[1], 0.01))) if errors else (np.nan, np.nan)
    return float(r.x[0]), float(r.x[1]), float(err[0]), float(err[1]), float(r.fun)


def fit_scale(s, lo, hi, cdf, pdf, lnk0, span=0.5):
    """ln k of one group of events (one ring), the other parameters fixed: (ln k, its error, at a limit)."""
    f = lambda x: nll_one(x, s, lo, hi, cdf, pdf)     # noqa: E731
    r = minimize_scalar(f, bounds=(lnk0 - span, lnk0 + span), method="bounded", options={"xatol": 1e-6})
    h = 2e-3
    d2 = (f(r.x + h) - 2 * r.fun + f(r.x - h)) / h ** 2
    return float(r.x), (1 / math.sqrt(d2) if d2 > 0 else float("nan")), abs(abs(r.x - lnk0) - span) < 1e-3


# ---- steps 2-4 ----

def shares(D):
    """Per crystal: the median height of the weakest corner / s of its events far above their turn-on (3 x), the
    four-corner events, the events far above the turn-on."""
    ratio = D.hmin / D.s
    share = np.full(NCRYS + 1, np.nan)
    n_four = np.zeros(NCRYS + 1, np.int64)
    n_far = np.zeros(NCRYS + 1, np.int64)
    for c in range(1, NCRYS + 1):
        idx = of_crystal(D, c)
        n_four[c] = len(idx)
        if len(idx) < MIN_SHARE_EVENTS:
            continue
        r0, used = float(np.median(ratio[idx])), 0
        for _ in range(3):
            far = idx[D.s[idx] > 3.0 * D.T[idx] / r0]
            if len(far) < MIN_SHARE_EVENTS:
                break
            r0, used = float(np.median(ratio[far])), len(far)
        share[c], n_far[c] = r0, used
    return share, n_four, n_far


def start_scale(D, share, s_safe, sim):
    """A first k: the median s of the most even crystals' events above their window start against the simulated
    inner crystals' median above the same energy."""
    even = np.zeros(NCRYS + 1, bool)
    good = np.isfinite(share)
    even[good] = share[good] >= np.nanpercentile(share[good], 80)
    m = even[D.crystal] & (D.s >= s_safe)
    if m.sum() < 1000:
        m = np.isfinite(s_safe) & (D.s >= s_safe)
    if m.sum() < 100:
        sys.exit("ERROR: fewer than 100 four-corner events above their crystals' turn-on: not enough Lu-176 "
                 "for a keV scale (use more runs, --multi)")
    inner = sim.e[sim.ring == len(RINGS) - 1]
    sm, cut = float(np.median(D.s[m])), float(np.median(s_safe[m]))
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


def windows(D, f, share, margin, k_cur, e_range):
    """Events in their windows (s x f), for the joint fit: mask, s x f, lower ends, upper end."""
    with np.errstate(divide="ignore", invalid="ignore"):
        start = margin * D.T / share[D.crystal]
    sc = D.s * f[D.crystal]
    lo = np.maximum(start * f[D.crystal], e_range[0] / k_cur)
    hi = e_range[1] / k_cur
    m = (D.crystal > 0) & np.isfinite(lo) & (sc >= lo) & (sc <= hi)
    return m, sc, lo, hi


def calibrate(D, sim, args):
    t0 = time.time()
    share, n_four, n_far = shares(D)
    with np.errstate(divide="ignore", invalid="ignore"):
        s_safe = np.where(np.isfinite(share[D.crystal]) & (D.crystal > 0), args.margin * D.T / share[D.crystal],
                          np.inf)
    k = start_scale(D, share, s_safe, sim)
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
            idx = of_crystal(D, c)
            if not len(idx) or not np.isfinite(share[c]):
                continue
            lo = np.maximum(args.margin * D.T[idx] / share[c], args.e_range[0] / k_prev[c])
            hi = args.e_range[1] / k_prev[c]
            sel = (D.s[idx] >= lo) & (D.s[idx] <= hi)
            nwin[c] = int(sel.sum())
            if nwin[c] < args.min_events:
                continue
            q = int(CRYSTAL_RING[c])
            lnk, err, limit = fit_scale(D.s[idx][sel], lo[sel], hi, cdf[q], pdf[q], math.log(k_prev[c]))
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
        m, sc, lo, hi = windows(D, f, share, args.margin, kmed, args.e_range)
        J = Joint(sc[m], lo[m], hi, D.ring[m])
        lnk, a, elnk, ea, fmin = fit_joint(J, sim.P, math.log(kmed), a)
        k = math.exp(lnk)
        k_prev = np.where(np.arange(NCRYS + 1) > 0, f * k, k)
        rounds.append((it + 1, int(fitted.sum()), kmed, k, a, J.n))
        print(f"  round {it + 1}: {int(fitted.sum())} crystals fitted, reference k_c {kmed:.5e}; one scale k "
              f"{k:.5e} keV per ADC x ns, sigma/E at 662 keV {100 * a:.2f} %, {J.n:,} events "
              f"({mc.clock(time.time() - t0)})")
    k_win = k                       # the windows once more with the final scale, and the fit on them: the plot,
    m, sc, lo, hi = windows(D, f, share, args.margin, k_win, args.e_range)   # summary and systematics use this set
    J = Joint(sc[m], lo[m], hi, D.ring[m])
    lnk, a, elnk, ea, fmin = fit_joint(J, sim.P, math.log(k), a)
    k = math.exp(lnk)
    cdf, pdf = smear(sim.P, a)
    edges = np.arange(args.e_range[0], args.e_range[1] + 0.5 * FIT_BIN_KEV, FIT_BIN_KEV)
    data, model = J.binned(k, cdf, edges)
    use = model > 5
    chi2 = float((((data - model) ** 2) / np.maximum(model, 1e-9))[use].sum())
    mode = float(OBS_MID[np.argmax(np.where(OBS_MID > 300, pdf[len(RINGS) - 1], 0))])
    lows = np.concatenate([k * ulo for q, sv, ulo, cnt in J.parts])
    order = np.argsort(lows)
    cum = np.cumsum(np.concatenate([cnt for q, sv, ulo, cnt in J.parts])[order])
    fit_from = float(lows[order][np.searchsorted(cum, 0.05 * cum[-1])])
    return argparse.Namespace(share=share, n_four=n_four, n_far=n_far, kc=kc, kerr=kerr, nwin=nwin,
                              at_limit=at_limit, fitted=fitted, f=f, ferr=ferr, how=how, kmed=kmed, k=k, a=a,
                              k_win=k_win,
                              k_stat=k * elnk, a_err=ea, rounds=rounds, n_fit=J.n, J=J, mask=m, edges=edges,
                              data=data, model=model, chi2=chi2, ndf=int(use.sum()) - 2, cdf=cdf, pdf=pdf,
                              fit_from=fit_from, mode=mode)


def systematics(D, sim, cal, args):
    """k refitted (with a) on one random part of the events for each change of the method; shifts against the same
    part fitted the default way."""
    rng = np.random.default_rng(SEED)
    m0 = windows(D, cal.f, cal.share, args.margin, cal.k_win, args.e_range)[0]
    keep = rng.random(len(D.s)) < min(1.0, SYST_EVENTS / max(int(m0.sum()), 1))
    lo_e, hi_e = args.e_range
    cases = [("default", "", dict()),
             (f"margin 1.5 x the turn-on", "margin", dict(margin=1.5)),
             (f"margin 3 x the turn-on", "margin", dict(margin=3.0)),
             (f"upper end {hi_e - 100:.0f} keV", "upper end", dict(e_range=(lo_e, hi_e - 100))),
             (f"upper end {hi_e + 100:.0f} keV", "upper end", dict(e_range=(lo_e, hi_e + 100))),
             ("one simulated spectrum for all crystals", "template", dict(one=True)),
             ("sigma / E constant", "resolution form", dict(const=True))]
    out = []
    bar = mc.Progress("Systematic check", len(cases))
    for name, group, kw in cases:
        m, sc, lo, hi = windows(D, cal.f, cal.share, kw.get("margin", args.margin), cal.k_win,
                                kw.get("e_range", args.e_range))
        m &= keep
        J = Joint(sc[m], lo[m], hi, D.ring[m])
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


def per_run(D, R, sim, cal, args):
    """The scale of each run against the others: k of each run alone (crystal factors and resolution of all the runs),
    every run with the windows of the highest threshold among the runs with 1000 events in their own windows (so all
    are fitted on the same part of the spectrum: a window starting above the hump shifts k by itself), relative to
    their weighted mean. Returns [(k_run / mean - 1, its error, events)], that threshold."""
    nan = float("nan")
    m_own = windows(D, cal.f, cal.share, args.margin, cal.k, args.e_range)[0]
    enough = [i for i in range(len(R)) if int((m_own & (D.run == i)).sum()) >= 1000]
    if len(R) < 2 or not enough:
        return [(nan, nan, int((m_own & (D.run == i)).sum())) for i in range(len(R))], nan
    T_common = max(R[i].T for i in enough)
    Dc = argparse.Namespace(**vars(D))
    Dc.T = np.maximum(D.T, T_common)
    m, sc, lo, hi = windows(Dc, cal.f, cal.share, args.margin, cal.k, args.e_range)
    out = []
    for i, r in enumerate(R):
        mr = m & (D.run == i)
        if mr.sum() < 1000:
            out.append((nan, nan, int(mr.sum())))
            continue
        J = Joint(sc[mr], lo[mr], hi, D.ring[mr])
        f = lambda x: J.nll(x, cal.cdf, cal.pdf)     # noqa: E731
        lk0 = math.log(cal.k)
        res = minimize_scalar(f, bounds=(lk0 - 0.3, lk0 + 0.3), method="bounded", options={"xatol": 1e-6})
        h = 1e-3
        d2 = (f(res.x + h) - 2 * res.fun + f(res.x - h)) / h ** 2
        k = math.exp(res.x)
        out.append((k, k / math.sqrt(d2) if d2 > 0 else nan, int(mr.sum())))
    ok = [(k, e) for k, e, n in out if np.isfinite(k) and np.isfinite(e) and e > 0]
    if not ok:
        return [(nan, nan, n) for _, _, n in out], T_common
    w = np.array([1 / e ** 2 for k, e in ok])
    ref = float((w * np.array([k for k, e in ok])).sum() / w.sum())
    return [(k / ref - 1, e / ref, n) for k, e, n in out], T_common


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

def nice_top(v, steps=(1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10)):
    e = 10 ** math.floor(math.log10(v))
    return next(s * e for s in steps if s * e >= v)


def plot_raw(ctx, R, D, runs_text):
    n_all = sum(r.n_all for r in R)
    top = nice_top(max(1.0e6, min(1.02 * float(D.s.max()), 10 * float(np.percentile(D.s, 99.9))))) / 1000
    step = 10.0 if top <= 3000 else 20.0
    bins = np.arange(0.0, top + 0.5 * step, step)
    fig, ax = mc.figure(6.4, 4.2)
    mc.stairs(ax, np.minimum(D.s / 1000, top - 1e-9), bins, CATEGORICAL[0],
              label=f"four-corner LYSO events: {len(D.s):,}")
    ax.set_yscale("log")
    ax.set_xlim(0, top)
    ax.set_xlabel("LYSO signal s = P + Q + R + S (1000 ADC × ns)")
    ax.set_ylabel(f"events per {step * 1000:,.0f} ADC × ns")
    ax.legend(loc="upper right", fontsize=7, frameon=False)
    mc.title(ax, "LYSO spectrum, no selection", f"every event with all four corners, {runs_text}")
    over = int((D.s / 1000 >= top).sum())
    th = [txt for _, txt in sorted({(r.T, r.T_text) for r in R})]
    mc.caption(ax, f"Every LYSO event with each corner once and clean (pqrs_area.py's complete events), nothing else "
                   f"selected: {len(D.s):,} of {n_all:,} LYSO events ({100 * len(D.s) / max(n_all, 1):.1f} %). "
                   "s as measured: no crystal factor, no keV. The hump is Lu-176 in the crystals; its low side is cut "
                   "by the four-corner requirement (an event is lost when its weakest corner stays under its "
                   f"threshold: {', '.join(th)}), most in the outer crystals. The tail above ~1,000,000 ADC × ns is "
                   "cosmic muons crossing the panel." + (f" {over} events above the plot's range are in its last bin."
                                                          if over else ""))
    ctx.save(fig, "lyso_spectrum_raw")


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


def plot_window(ctx, R, D, cal, args):
    counts = {}
    for r in R:
        counts[r.T] = counts.get(r.T, 0) + len(r.s)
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
                elinewidth=0.8, capsize=0, label=f"events in the windows: {int(data.sum()):,}", zorder=4)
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
                    f" smeared with sigma(E) = a √(662 keV × E), each crystal's part normalised in its window. "
                    f"Fitted: k and a = {100 * cal.a:.2f} ± {100 * cal.a_err:.2f} % (sigma / E at 662 keV); "
                    f"chi2 / ndf = {cal.chi2:,.0f} / {cal.ndf}. The statistical error is tiny; the systematic one "
                    f"({100 * syst:.2f} %) is how much k moves with the margin, the fit's upper end, one spectrum for "
                    "all rings or sigma / E constant. Dotted orange: where a decay's sum starts, its electron (0–596 "
                    "keV) adding on top: 290 keV (the 307 keV γ escaped, 88 + 202 keV kept), 395 keV (the 202 keV γ "
                    "escaped, 88 + 307 kept) and 597 keV (all three kept: the peak above 600 keV); each is a step up, "
                    "not a peak, and no γ shows as a peak of its own, as the four corners add up every crystal. "
                    "Bracket: 597 − 290 = 307 keV, the 307 keV γ.")
    ctx.save(fig, "lu176_fit")


def plot_kev(ctx, D, cal, runs_text):
    E = cal.k * cal.f[D.crystal] * D.s
    top = nice_top(max(2000.0, min(1.02 * float(E.max()), 10 * float(np.percentile(E, 99.9)))))
    step = 10.0 if top <= 3000 else 20.0
    bins = np.arange(0.0, top + 0.5 * step, step)
    fig, ax = mc.figure(6.4, 4.2)
    mc.stairs(ax, np.minimum(E, top - 1e-9), bins, CATEGORICAL[0], label=f"four-corner LYSO events: {len(E):,}")
    ax.set_yscale("log")
    ax.set_xlim(0, top)
    ax.set_xlabel("E = k × f × s (keV)")
    ax.set_ylabel(f"events per {step:.0f} keV")
    ax.legend(loc="upper right", fontsize=7, frameon=False)
    mc.title(ax, "LYSO spectrum in keV, no selection", f"every event with all four corners, {runs_text}")
    nocr = int((D.crystal == 0).sum())
    mc.caption(ax, f"The events of lyso_spectrum_raw with the energy scale: k = {cal.k:.4e} keV per ADC × ns and "
                   "each crystal's factor f." + (f" {nocr} events without a crystal: f = 1." if nocr else "")
                   + " Below each crystal's window the four-corner requirement loses events, so the low side is not "
                   "the Lu-176 spectrum; the scale is checked from about "
                   f"{cal.fit_from:.0f} to {cal.edges[-1]:.0f} keV (lu176_fit, 95 % of its events above "
                   f"{cal.fit_from:.0f} keV). Above, E assumes the panel stays linear.")
    ctx.save(fig, "lyso_spectrum_kev")


def bins_kev(values, ref):
    """Bins of one round width (at least FINE_KEV, at most MAX_BINS bins) from 0 to above every value and the
    reference; returns (edges, that width)."""
    top = max([1000.0] + [1.15 * v for v in values if np.isfinite(v)] + ([1.6 * ref] if np.isfinite(ref) else []))
    step = float(next((s for s in STEPS_KEV if s >= FINE_KEV and top / s <= MAX_BINS), STEPS_KEV[-1]))
    return np.arange(0.0, (np.floor(top / step) + 1) * step + 0.5 * step, step), step


def plot_stop(ctx, values, bins, step, S, cal, name, title, sub, label, cap, part=None):
    fig, ax = mc.figure(6.4, 4.2)
    counts, _ = np.histogram(values, bins)
    down, up = mc.poisson_band(counts)
    g = counts > 0
    cen, half = 0.5 * (bins[1:] + bins[:-1]), 0.5 * np.diff(bins)
    ax.errorbar(cen[g], counts[g], xerr=half[g], yerr=[down[g], up[g]], fmt="o", ms=4, color=INK, mec="white",
                mew=0.8, elinewidth=0.9, capsize=0, label=label, zorder=4)
    if part is not None:
        mc.stairs(ax, part[0], bins, CATEGORICAL[0], label=part[1])
    for i, (text, e) in enumerate(AL_LINES):
        ax.axvline(e, color=MUTED, lw=0.8, ls="--", label="muonic " + " and ".join(
            f"{t} {v:.1f} keV" for t, v in AL_LINES) if i == 0 else None)
    if np.isfinite(S.through_kev):
        ax.axvline(S.through_kev, color=MUTED, lw=0.9, ls=":",
                   label=f"muons that went through the panel: median of {S.n_through} (measured)")
    ax.set_xlim(bins[0], bins[-1])
    ax.set_ylim(0, max(3.0, 1.45 * (counts.max() + up[counts.argmax()] if len(counts) else 0)))
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_xlabel("E (keV)")
    ax.set_ylabel(f"events per {step:g} keV")
    ax.legend(loc="upper left", fontsize=7, frameon=False)
    mc.title(ax, title, sub)
    mc.caption(ax, cap)
    ctx.save(fig, name)


# ---- summary, tables ----

def al_window(cal):
    """Al K-alpha +- 2 sigma (keV)."""
    e = AL_LINES[0][1]
    sig = cal.a * math.sqrt(REF_KEV * e)
    return e - 2 * sig, e + 2 * sig, sig


def report(out, R, D, sim, cal, syst_rows, syst_base, runs_k, S, args, made):
    lines = []
    say = lines.append
    n_all = sum(r.n_all for r in R)
    say(f"lyso_energy.py {VERSION}  ·  {mc.now_text()}")
    say(f"Runs     : {', '.join(r.name for r in R)} ({len(R)} run{'s' if len(R) != 1 else ''})")
    say(f"LYSO     : each run's {LYSO_EVENTS} in its LYSO folder ({R[0].script})")
    say(f"Lu-176   : {sim.path} ({sim.n:,} decays; simulated median per ring, outermost to inner: "
        + ", ".join(f"{m:.0f}" for m in sim.median) + " keV)")
    say("")
    say("1. Spectrum, no selection: the events with all four corners")
    say(f"  {'run':9s} {'threshold':>16s} {'from':>9s} {'span s':>8s} {'busy':>6s} {'events':>11s} {'4 corners':>10s} "
        f"{'%':>5s} {'in windows':>10s} {'k vs mean':>15s}")
    win = windows(D, cal.f, cal.share, args.margin, cal.k, args.e_range)[0]
    for i, r in enumerate(R):
        g, eg, nw = runs_k[i]
        dev = f"{100 * g:+.2f} ± {100 * eg:.2f} %" if np.isfinite(g) else "-"
        say(f"  {r.name:9s} {r.T_text:>16s} {r.T_from:>9s} {r.span:8.1f} {100 * r.busy:5.1f}% {r.n_all:11,d} "
            f"{len(r.s):10,d} {100 * len(r.s) / max(r.n_all, 1):5.1f} {int((win & (D.run == i)).sum()):10,d} "
            f"{dev:>15s}")
    say(f"  all      {'':>16s} {'':>9s} {'':>8s} {'':>6s} {n_all:11,d} {len(D.s):10,d} "
        f"{100 * len(D.s) / max(n_all, 1):5.1f} {int(win.sum()):10,d}")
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
    say(f"  fit: {cal.n_fit:,} events, chi2 / ndf = {cal.chi2:,.0f} / {cal.ndf} in {FIT_BIN_KEV:.0f} keV bins (the "
        "simulated shape agrees with the data to a few % per bin; chi2 counts that against very many events)")
    say("  rounds (crystal fits -> one scale): " + "; ".join(
        f"{i}: {n} crystals, k {k:.5e}, a {100 * a:.2f} %" for i, n, km, k, a, nn in cal.rounds))
    say(f"  systematic check ({syst_rows[0][4]:,} events, one random part, fixed seed): default k {syst_base:.5e}")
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
        frac = None
        if np.isfinite(S.chance):
            E_all = cal.k * cal.f[D.crystal] * D.s
            frac = float(((E_all >= lo) & (E_all <= hi)).sum()) / max(n_all, 1)
        say(f"  four-corner events within 2 sigma of Al K-alpha ({lo:.0f} .. {hi:.0f} keV): {n_al}"
            + (f"; expected by chance from Lu-176: {S.chance * frac:.4f} (L2's {S.chance:.3f} chance events x the "
               f"{100 * frac:.2f} % of all LYSO events that are four-corner events in this window)" if frac is not
               None else ""))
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


def write_tables(out, R, D, sim, cal, runs_k, S, args):
    created = mc.now_text()
    mc.write_json(os.path.join(out, "lyso_calibration.json"), {
        "script": f"lyso_energy.py {VERSION}", "created": created,
        "formula": "E_keV = k_kev_per_adc_ns * crystal_factor[crystal - 1] * s  (s = P + Q + R + S, ADC x ns; "
                   "crystal 1..400 from pqrs_area.py's flood map; no crystal: factor 1)",
        "k_kev_per_adc_ns": cal.k, "k_stat": num(cal.k_stat), "k_syst": num(cal.k_syst),
        "sigma_over_e_at_662_kev": cal.a, "sigma_over_e_err": num(cal.a_err),
        "resolution_model": "sigma(E) = a * sqrt(662 keV * E)",
        "margin": args.margin, "e_range_kev": list(args.e_range), "min_events": args.min_events,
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
    args = ap.parse_args()
    args.e_range = tuple(float(x) for x in args.e_range)
    if not (args.margin >= 1.0 and 0 <= args.e_range[0] < args.e_range[1] <= OBS_EDGES[-1] - 500):
        sys.exit("ERROR: --margin must be at least 1 and --e-range LO < HI, HI at most "
                 f"{OBS_EDGES[-1] - 500:.0f} keV")
    t0 = time.time()
    runs, out, l2 = locate(args)
    out = os.path.realpath(out)
    print(f"1/5 reading the LYSO events of {len(runs)} run{'s' if len(runs) > 1 else ''}")
    R = []
    bar = mc.Progress("Reading LYSO", len(runs))
    for run in runs:
        R.append(read_run(run))
        bar.update(note=R[-1].name)
    bar.close()
    maps = sorted({r.crystal_map for r in R})
    if len(maps) > 1:
        print("WARNING: the runs' crystal numbers come from different maps (" + "; ".join(maps) + "): crystal N may "
              "not be the same crystal in every run, so its factor mixes them (rerun pqrs_area.py on the odd runs)")
    D = assemble(R)
    if not len(D.s):
        sys.exit("ERROR: no four-corner LYSO events in these runs")
    print(f"  {len(D.s):,} four-corner events of {sum(r.n_all for r in R):,} LYSO events")
    print(f"2/5 reading the simulated Lu-176 decays: {args.sim}")
    sim = read_sim(args.sim)
    print(f"3/5 crystal factors and one keV scale ({ITERATIONS} rounds)")
    cal = calibrate(D, sim, args)
    counts = {}
    for r in R:
        counts[r.T] = counts.get(r.T, 0) + len(r.s)
    cal.T_main = max(counts, key=counts.get)              # the threshold of most four-corner events
    print("4/5 systematic check and run by run")
    syst_rows, syst_base, cal.k_syst_rel, _ = systematics(D, sim, cal, args)
    cal.k_syst = cal.k * cal.k_syst_rel
    runs_k, cal.T_common = per_run(D, R, sim, cal, args)
    print("5/5 stop candidates, plots, summary")
    S = stop_candidates(l2, cal, runs)
    label = mc.combined_name([r.folder for r in R])
    ctx = mc.PlotContext(out, f"{label}  ·  L3 lyso_energy.py {VERSION}  ·  {datetime.date.today():%Y-%m-%d}")
    runs_text = label
    plot_raw(ctx, R, D, runs_text)
    plot_window(ctx, R, D, cal, args)
    plot_factors(ctx, cal, args)
    plot_fit(ctx, cal, sim, cal.k_syst_rel)
    plot_kev(ctx, D, cal, runs_text)
    if S is not None:
        E4, Ep = S.E[S.four], S.E[S.part_q]
        bins, step = bins_kev(np.concatenate([E4, Ep]), S.through_kev)
        live = f"{100 * S.live:.1f} %" if np.isfinite(S.live) else "?"
        lo, hi, sig = al_window(cal)
        base = (f"{int(S.stop.sum())} stop candidates (L2 muonic, as in L3 muonic_xray), {int(S.prompt.sum())} with a "
                f"prompt LYSO event (board 8 live for {live} of the muons crossing the panel). E = k × f × s with "
                f"k = {cal.k:.4e} keV per ADC × ns (± {100 * math.hypot(cal.k_stat, cal.k_syst) / cal.k:.1f} %) "
                "from the panel's own Lu-176 (lu176_fit).")
        plot_stop(ctx, E4, bins, step, S, cal, "stop_spectrum_kev",
                  "LYSO energy of the stop candidates (muons that may stop in the Al block)",
                  "prompt LYSO events with all four corners, E = k × f × s",
                  f"four-corner events: {len(E4)}",
                  base + f" Each event's crystal factor f from crystal_factors. An Al K-alpha line would be a peak "
                  f"of sigma ≈ {sig:.0f} keV at 346.8 keV (the resolution of lu176_fit).")
        kinds = {}
        for r in np.where(S.part)[0]:
            w = mx.why_partial(S.T, r)
            kinds[w] = kinds.get(w, 0) + 1
        plot_stop(ctx, Ep, bins, step, S, cal, "stop_spectrum_missing_corners_kev",
                  "LYSO energy of the stop candidates, events without four clean corners",
                  "prompt events, a corner missing or bad: k × (sum of the corners with a charge)",
                  f"events: {len(Ep)}",
                  base + f" {int(S.part.sum())} prompt event{' lacks' if int(S.part.sum()) == 1 else 's lack'} "
                  "a clean four-corner set ("
                  + "; ".join(f"{v} {k}" for k, v in sorted(kinds.items())) + "): no crystal, so f = 1, and the "
                  "energy is a lower limit when a corner is missing.")
        plot_stop(ctx, np.concatenate([E4, Ep]), bins, step, S, cal, "stop_spectrum_all_kev",
                  "LYSO energy of the stop candidates, every prompt event",
                  "four corners (E = k × f × s) or not (k × the sum of the corners with a charge)",
                  f"all prompt events with a charge: {len(E4) + len(Ep)}",
                  base + f" Points: all {len(E4) + len(Ep)}; line: the {len(E4)} with all four corners "
                  f"(stop_spectrum_kev). The other {len(Ep)} have no crystal (f = 1) and their energy is a lower "
                  "limit when a corner is missing (stop_spectrum_missing_corners_kev).",
                  part=(E4, f"of them four corners: {len(E4)}"))
    write_tables(out, R, D, sim, cal, runs_k, S, args)
    report(out, R, D, sim, cal, syst_rows, syst_base, runs_k, S, args, ctx.made)
    print(f"Plots: {len(ctx.made)} in {ctx.plots}")
    print(f"Results in {out}  ({mc.clock(time.time() - t0)})")


if __name__ == "__main__":
    main()
