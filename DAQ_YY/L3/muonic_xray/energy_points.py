#!/usr/bin/env python3
"""
energy_points.py  -  L3 muonic_xray: the LYSO panel's energy calibration points and the straight line through them

Imported by muonic_xray.py (not run by itself); its plots energy_calibration and lu176_humps are drawn here.
A calibration point is a measured LYSO signal s = P + Q + R + S (ADC x ns, as measured: no crystal gains) and the
energy E (keV) it stands for, each with its error:

  muon peak     s: the most probable signal of the straight through-going muons (muonic_xray.py's Landau x Gauss fit,
                plot lyso_mip_fit); E: their most probable energy (muonic_xray.muon_reference, the user's choice
                2026-12-15): the user's 6 mm LYSO block's measured 4862.4 keV (straight through) x 3/6 x Geant4's
                path factor of the same muons (setups/simulation/<setup>_lyso_mip.toml, lyso_mip_sim.py 0.2.0).
                Errors: s the fit's; E the paper's sigma (the width of its peak) scaled the same way.
  Lu-176 humps  the shoulder and the peak of the crystals' own Lu-176 spectrum (plot lu176_humps), both from the two
                Gaussians of fit_humps:
                s  fitted to the measured spectrum of the central 8 x 8 crystals (their four corners turn on below
                   ~290 keV at 100 ADC, under the humps; farther out the turn-on lies on the shoulder): pqrs_area.py's
                   per-crystal spectra in each run's LYSO/pqrs/partial_events.npz, of the runs of L3 lyso_energy's
                   calibration at its usual threshold
                E  fitted to Geant4's Lu-176 decays in the inner 12 x 12 crystals (lyso_energy's simulation) made to
                   look like the data: each decay, used COPIES times, gets the resolution sigma(E) = a sqrt(662 keV E)
                   (a from lyso_energy), a random central crystal and that crystal's factor f (E / f: its gain against
                   a typical inner crystal, lyso_energy), and is kept only above the crystal's four-corner turn-on,
                   threshold / weakest-corner share in s (lyso_energy's crystals.csv). Geant4 is fitted in the
                   measured fit windows carried over to keV through the straight line between the two hump points
                   themselves (repeated until the points stop moving): the same part of the spectrum in both, and the
                   muon peak plays no part.
                Errors: s the measured fit's (statistical); E Geant4's statistics (the spread of BOOTSTRAP copies of
                the decays) and, added in quadrature, the largest shift of E at the same s when the fit windows change
                (fit_humps' variations, in both), the turn-on x 0.8 and x 1.25, the resolution x 0.9 and x 1.1, and the
                central 6 x 6 crystals instead of the 8 x 8.
  sources       the lines of setups/<setup>_lyso_sources.csv when that file exists (its format: SOURCES_FORMAT).
The line E = a + b x s through all points, with the errors of both axes (effective variance: each point weighs
1 / (sigma_E^2 + b^2 sigma_s^2), repeated until b stops moving): a, b, their errors, chi2/ndf and R^2 (weighted:
1 - chi2 / the points' weighted spread around their weighted mean).
"""

import argparse
import csv
import json
import math
import os

import numpy as np
from scipy.optimize import curve_fit
from scipy.signal import savgol_filter

import muon_common as mc
from muon_common import INK, INK2, MUTED, CATEGORICAL, SURFACE

NPIX = 20                       # crystals per side of the panel
REF_KEV = 662.0                 # the resolution's reference energy (lyso_energy: sigma(E) = a sqrt(662 keV x E))
PARTIAL_EVENTS = os.path.join("pqrs", "partial_events.npz")   # in runNNNNN/LYSO: the run's spectra (pqrs_area.py)
CRYSTALS_FILE = "crystals.csv"  # beside lyso_energy's lyso_calibration.json: per crystal its share and factor
DATA_RING = 6                   # measured humps: crystals 6 or more rings in from the edge, the central 8 x 8
ALT_RING = 7                    # systematic: the central 6 x 6 instead
SIM_RING = 4                    # Geant4's decays: in the inner 12 x 12 (the central 8 x 8 alone: the same within 4 keV)
REBIN = 5                       # the per-crystal spectra's en_bin bins taken 5 at a time (as the sum spectrum's)
COPIES = 50                     # each simulated decay used this many times (crystal and resolution drawn anew)
BOOTSTRAP = 20                  # Geant4's statistical error: the spread of this many resamples of the decays ...
BOOT_COPIES = 20                # ... each decay used this many times in them
BOOT_MIN = 10                   # ... of which at least this many must give a fit
SEED = 20261215
STEP_VARIATIONS = (0.8, 1.25)   # the four-corner turn-on moved by these factors
RES_VARIATIONS = (0.9, 1.1)     # the resolution a scaled by these factors
LU_SEEDS = (430.0, 640.0)       # keV on the Lu-176 scale: where the central crystals' shoulder and peak lie (the
                                # fit's start; it finds the centres): fixed, as the shoulder may be lower or higher
                                # than the peak (measured: higher; Geant4: lower) and the search of hump_seeds then
                                # finds different features
LU_VARIATIONS = ((0.0, 0.6), (-25.0, 0.6), (25.0, 0.6), (0.0, 0.4), (0.0, 0.8))   # the points' fit windows: (shift
                                # of both seeds keV, range r: from shoulder - r d to peak + r d), nominal first
MAX_ITER = 30                   # carrying the windows over: at most this many rounds, until both points move by
SETTLE_KEV = 1.0                # less than this (a sixth of a bin: the windows' edges jump from bin to bin)
S_UNIT = 1e6                    # the line fit works in s / S_UNIT (better-conditioned sums)
HUMP_VARIATIONS = ((100.0, 0.6), (70.0, 0.6), (140.0, 0.6), (100.0, 0.4), (100.0, 0.8))   # the hump fit: (smoothing
HUMP_MIN_EVENTS = 2000          # keV, range r), nominal first, the others for syst; at least this many events
SOURCES_SUFFIX = "_lyso_sources.csv"    # setups/<setup>_lyso_sources.csv: measured source lines (by hand)
SOURCES_FORMAT = """\
# LYSO calibration lines of setup <setup>, read by L3/muonic_xray/energy_points.py: one line per measured peak
#   source        a name (Am-241, Na-22 1275, ...)
#   line_kev      the energy deposited at the peak, keV; line_err_kev its error (0 for a known gamma line)
#   s, s_err      the peak's centre in s = P + Q + R + S (ADC x ns, as measured: every crystal together, no crystal
#                 factors, as the muon peak) and its error
#   runs, note    the source runs; anything else (how the peak was fitted, which crystals)
source,line_kev,line_err_kev,s,s_err,runs,note
"""
KINDS = {"muon": ("o", INK, 6.0, "muon peak, E from the 6 mm measurement"),   # marker, colour, size, legend
         "lu176": ("D", CATEGORICAL[1], 5.5, "Lu-176 shoulder and peak, E from Geant4"),
         "source": ("^", CATEGORICAL[2], 6.5, "source lines")}


# ---- the two humps: two Gaussians (also muonic_xray.py's lyso_sum_spectrum) ----

def two_gauss(x, a1, m1, s1, a2, m2, s2):
    return a1 * np.exp(-0.5 * ((x - m1) / s1) ** 2) + a2 * np.exp(-0.5 * ((x - m2) / s2) ** 2)


def hump_seeds(x, y, smooth):
    """Where the two Lu-176 humps are: the top of the spectrum smoothed over `smooth` keV (Savitzky-Golay, cubic)
    and the place where it bends down most (its second derivative's deepest dip, where the spectrum is above 30 % of
    the top) that is parted from the top by a stretch bending up (a shoulder, or a second hump).
    ((lower, upper) keV, "") or (None, why)."""
    n = max(5, int(round(smooth / (x[1] - x[0]))) | 1)
    if len(y) < n + 4:
        return None, f"{len(y)} bins: too few to smooth over {smooth:.0f} keV"
    ys, d2 = savgol_filter(y, n, 3), savgol_filter(y, n, 3, deriv=2)
    top = int(np.argmax(ys))
    lo, hi = top, top
    while lo > 0 and ys[lo - 1] >= 0.3 * ys[top]:
        lo -= 1
    while hi < len(y) - 1 and ys[hi + 1] >= 0.3 * ys[top]:
        hi += 1
    if lo == 0 or hi == len(y) - 1:
        return None, (f"the spectrum stays above 30 % of its top up to the {'lower' if lo == 0 else 'upper'} end of "
                      "the range: no humps to fit")
    dips = [i for i in range(1, len(y) - 1) if ys[i] >= 0.3 * ys[top] and d2[i] < 0 and d2[i] <= d2[i - 1]
            and d2[i] <= d2[i + 1] and d2[min(i, top):max(i, top) + 1].max() > 0]
    if not dips:
        return None, f"one hump only: the spectrum (smoothed over {smooth:.0f} keV) shows no shoulder"
    return tuple(sorted((float(x[top]), float(x[min(dips, key=lambda i: d2[i])])))), ""


def hump_windows(x, y):
    """The fit windows of HUMP_VARIATIONS, each ((lower, upper) hump, (from, to)) in keV: the humps found after
    the variation's smoothing, from lower - r d to upper + r d (d: their distance). A variation that finds no humps,
    or humps more than a quarter of the nominal distance away from the nominal ones (another feature), is None.
    (list, "") or (None, why the nominal finds none)."""
    out = []
    for k, (smooth, r) in enumerate(HUMP_VARIATIONS):
        seeds, why = hump_seeds(x, y, smooth)
        if seeds is None and k == 0:
            return None, why
        if seeds is not None and k and \
                max(abs(seeds[j] - out[0][0][j]) for j in (0, 1)) > 0.25 * (out[0][0][1] - out[0][0][0]):
            seeds = None
        d = seeds[1] - seeds[0] if seeds is not None else 0.0
        out.append(None if seeds is None else (seeds, (seeds[0] - r * d, seeds[1] + r * d)))
    return out, ""


def fit_window(edges, y, window):
    """The two Gaussians fitted together in one window ((lower, upper) hump, (from, to)), each centre kept within
    half the humps' distance of its hump so that the two cannot swap roles: ((parameters, errors, chi2, ndf,
    (from, to) on the bin edges), "") or (None, why)."""
    x, w = 0.5 * (edges[1:] + edges[:-1]), float(edges[1] - edges[0])
    (x1, x2), (lo, hi) = window
    d = x2 - x1
    a, b = int(np.searchsorted(x, lo)), int(np.searchsorted(x, hi, side="right"))
    xr, yr = x[a:b], y[a:b]
    if len(xr) < 8 or yr.sum() < HUMP_MIN_EVENTS or not d > 0:
        return None, f"{len(xr)} bins, {int(yr.sum()):,} events around the humps: too few for the hump fit"
    lower = [0.0, x1 - d / 2, w, 0.0, x2 - d / 2, w]
    upper = [np.inf, x1 + d / 2, xr[-1] - xr[0], np.inf, x2 + d / 2, xr[-1] - xr[0]]
    h1, h2 = np.interp([x1, x2], x, savgol_filter(y, 11, 3) if len(y) > 11 else y)
    p0 = np.clip([0.5 * h1, x1, d / 3, h2, x2, d / 2], np.add(lower, 1e-9), np.subtract(upper, 1e-9))
    try:
        p, cov = curve_fit(two_gauss, xr, yr, p0=p0, sigma=np.sqrt(np.maximum(yr, 1.0)), absolute_sigma=True,
                           bounds=(lower, upper), maxfev=20000)
    except (RuntimeError, ValueError) as err:
        return None, f"the hump fit did not converge ({err})"
    if min(min(p[j] - lower[j], upper[j] - p[j]) for j in (1, 4)) < 0.02 * d:
        return None, (f"a Gaussian's centre ran to its limit, half-way from its hump ({x1:,.0f} and {x2:,.0f} keV): "
                      "no two humps there")
    chi2 = float(np.sum((yr - two_gauss(xr, *p)) ** 2 / np.maximum(yr, 1.0)))
    return (p, np.sqrt(np.clip(np.diag(cov), 0.0, None)), chi2, len(xr) - 6, (float(edges[a]), float(edges[b]))), ""


def fit_humps(edges, counts, windows=None):
    """The spectrum's two Lu-176 humps (the shoulder and the peak), each a Gaussian, fitted together in the windows
    of HUMP_VARIATIONS (hump_windows: found in this spectrum; or given, e.g. carried over from another spectrum): the
    nominal one for the centres, the others for syst (the largest shift; a variation without a fit is left out).
    edges: bin edges (keV), counts per bin. (dict, "") or (None, why); its 'each' holds every variation's centres
    (None: left out) and 'windows' the windows."""
    edges, y = np.asarray(edges, float), np.asarray(counts, float)
    x = 0.5 * (edges[1:] + edges[:-1])
    if len(y) < 12 or y.sum() < HUMP_MIN_EVENTS:
        return None, f"{int(y.sum()):,} events in {len(y)} bins: too few for the hump fit"
    if windows is None:
        windows, why = hump_windows(x, y)
        if windows is None:
            return None, why
    fits = []
    for k, win in enumerate(windows):
        f, why = fit_window(edges, y, win) if win is not None else (None, "")
        if f is None and k == 0:
            return None, why
        fits.append(f)
    p, err, chi2, ndf, span = fits[0]
    if p[0] < 0.05 * p[3] or p[3] < 0.05 * p[0]:
        return None, (f"the fit found one hump, not two (Gaussians at {p[1]:.0f} and {p[4]:.0f} keV, heights "
                      f"{p[0]:,.0f} and {p[3]:,.0f} per bin)")
    others = [f for f in fits[1:] if f is not None]
    syst = [max([abs(f[0][j] - p[j]) for f in others] or [0.0]) for j in (1, 4)]
    return {"mu": (float(p[1]), float(p[4])), "mu_stat": (float(err[1]), float(err[4])),
            "mu_syst": (float(syst[0]), float(syst[1])), "sigma": (float(p[2]), float(p[5])), "p": p,
            "chi2": chi2, "ndf": ndf, "range": span, "seeds": tuple(windows[0][0]),
            "left_out": len(fits) - 1 - len(others), "windows": windows,
            "each": [None if f is None else (float(f[0][1]), float(f[0][4])) for f in fits]}, ""


# ---- the Lu-176 hump points ----

def crystal_ring(row, col):
    """How many rings in from the panel's edge (0: the outermost ring .. 9: the central 2 x 2), rows and columns
    1-based."""
    row, col = np.asarray(row), np.asarray(col)
    return np.minimum(np.minimum(row - 1, col - 1), np.minimum(NPIX - row, NPIX - col))


def short(path):
    """A path below DAQ_YY as setups/..., others as they are."""
    rel = os.path.relpath(path, os.path.dirname(mc.SETUPS))
    return path if rel.startswith(os.pardir) else rel


def read_crystals(path):
    """lyso_energy's crystals.csv: per crystal (1-based, as the per-crystal spectra's rows + 1) its ring, weakest-
    corner share (NaN: too few events) and factor f. (Namespace, "") or (None, why)."""
    if not os.path.isfile(path):
        return None, f"no {path} (made by lyso_energy.py)"
    try:
        with open(path, encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        c = np.array([int(r["crystal"]) for r in rows])
        row, col = np.array([int(r["row"]) for r in rows]), np.array([int(r["col"]) for r in rows])
        share = np.array([float(r["weakest_share"]) if r["weakest_share"] else np.nan for r in rows])
        fac = np.array([float(r["factor"]) for r in rows])
    except (OSError, KeyError, TypeError, ValueError) as err:
        return None, f"{path} cannot be read ({err})"
    if len(c) != NPIX * NPIX or sorted(c) != list(range(1, NPIX * NPIX + 1)):
        return None, f"{path}: not the {NPIX * NPIX} crystals 1..{NPIX * NPIX}"
    order = np.argsort(c)
    return argparse.Namespace(ring=crystal_ring(row, col)[order], share=share[order], f=fac[order], path=path), ""


def read_decays(path):
    """Geant4's Lu-176 decays in the panel (lyso_energy's simulation): per decay the energy in all crystals (keV) and
    how many rings in from the edge its brightest crystal lies. (Namespace, "") or (None, why)."""
    if not path or not os.path.isfile(path):
        return None, f"no Lu-176 simulation {path} (lyso_energy's lu176_simulation)"
    df = mc.ROOT.RDataFrame("events", path) \
        .Define("etot", "1000.0 * ROOT::VecOps::Sum(czt_e)") \
        .Define("best", "czt_e.size() > 0 ? int(czt_pix[ROOT::VecOps::ArgMax(czt_e)]) : -1")
    n = df.Count()
    d = df.Filter("best >= 0 && etot > 0").AsNumpy(["etot", "best"])
    best = np.asarray(d["best"], np.int64)
    return argparse.Namespace(path=path, n=int(n.GetValue()), e=np.asarray(d["etot"], np.float64),
                              ring=crystal_ring(best // NPIX + 1, best % NPIX + 1)), ""


def prepare_lu176(lu):
    """What the Lu-176 hump points need, read once: lyso_energy's calibration (a, its runs and thresholds, its
    simulation) and crystals.csv, the measured spectra of the crystal sets DATA_RING and ALT_RING (the runs at the
    calibration's usual threshold) and Geant4's decays in the inner crystals. (Namespace, "") or (None, why)."""
    if lu is None:
        return None, "no Lu-176 scale (L3 lyso_energy) for these runs"
    d, path = lu.get("json"), lu.get("path")
    if d is None or path is None:
        return None, (f"the Lu-176 scale is the mean of {lu['files']} runs' own lyso_energy results: the hump points "
                      "need lyso_energy run on these runs together")
    try:
        a_res, sim_path, runs = float(d["sigma_over_e_at_662_kev"]), str(d["lu176_simulation"]), list(d["runs"])
        th = {str(n): float(v) for n, v in (d.get("thresholds_adc") or {}).items() if v is not None}
    except (KeyError, TypeError, ValueError) as err:
        return None, f"{path} has no {err} (lyso_energy.py 0.2.0 or later)"
    if not th:
        return None, f"{path} has no thresholds_adc (lyso_energy.py 0.2.0 or later)"
    cr, why = read_crystals(os.path.join(os.path.dirname(path), CRYSTALS_FILE))
    if cr is None:
        return None, why
    values, counts = np.unique(list(th.values()), return_counts=True)
    T = float(values[np.argmax(counts)])                       # the usual threshold (ADC)
    sets = {r: np.where((cr.ring >= r) & np.isfinite(cr.share) & (cr.share > 0) & (cr.f > 0))[0]
            for r in (DATA_RING, ALT_RING)}
    if not len(sets[DATA_RING]) or not len(sets[ALT_RING]):
        return None, f"no central crystal with a weakest-corner share in {cr.path}"
    H = argparse.Namespace(T=T, a=a_res, cr=cr, sets=sets, runs=[], other=[], missing=[], differ=[], en=None,
                           counts={r: None for r in sets}, lu_path=path)
    for run in runs:
        name = os.path.basename(os.path.normpath(run))
        if th.get(name) != T:
            H.other.append(f"{name} ({th.get(name, float('nan')):.0f} ADC)")
            continue
        p = os.path.join(mc.level_dir(mc.current_path(run), "LYSO"), PARTIAL_EVENTS)
        try:
            with np.load(p, allow_pickle=False) as z:
                en = tuple(float(v) for v in json.loads(str(z["key"]))["en"])
                full = z["spec"]
            spec = {r: full[idx].sum(axis=0) for r, idx in sets.items()}
        except (OSError, KeyError, ValueError, TypeError, IndexError):
            H.missing.append(name)
            continue
        if H.en is None:
            H.en = en
        if en != H.en or H.counts[DATA_RING] is not None and len(spec[DATA_RING]) != len(H.counts[DATA_RING]):
            H.differ.append(name)
            continue
        for r in sets:
            H.counts[r] = spec[r].astype(np.float64) if H.counts[r] is None else H.counts[r] + spec[r]
        H.runs.append(name)
    if not H.runs:
        return None, (f"no run of lyso_energy's calibration at {T:.0f} ADC has LYSO/pqrs/partial_events.npz with "
                      "per-crystal spectra (pqrs_area.py, step 5)")
    nb = len(H.counts[DATA_RING]) // REBIN * REBIN
    fine = (np.arange(nb + 1) + 0.5) * H.en[2]       # pqrs_area.py: bin j holds round(s / en_bin) = j + 1
    H.edges = fine[::REBIN]
    H.counts = {r: c[:nb].reshape(-1, REBIN).sum(axis=1) for r, c in H.counts.items()}
    dec, why = read_decays(sim_path)
    if dec is None:
        return None, why
    H.dec, H.e = dec, dec.e[dec.ring >= SIM_RING]
    return H, ""


def simulate(H, e, idx, line, edges, step=1.0, res=1.0, copies=COPIES, seed=SEED):
    """Geant4's decays e (keV) made to look like the data and histogrammed in edges (keV): each used `copies` times,
    each copy with the resolution res x a, a random crystal of idx divided by its factor f, and kept above the
    crystal's four-corner turn-on step x threshold / share in s, put into keV with line (a, b). Counts per bin in
    decays (/ copies)."""
    rng = np.random.default_rng(seed)
    E = np.repeat(e, copies)
    c = idx[rng.integers(0, len(idx), len(E))]
    obs = (E + rng.standard_normal(len(E)) * (res * H.a) * np.sqrt(REF_KEV * np.maximum(E, 0.0))) / H.cr.f[c]
    keep = obs >= line[0] + line[1] * step * H.T / H.cr.share[c]
    return np.histogram(obs[keep], edges)[0] / copies


def carry(windows, line, k):
    """Fit windows on the measured axis (keV = k x s) carried over to keV through line (a, b): E = a + b x / k."""
    f = lambda v: line[0] + line[1] * v / k          # noqa: E731
    return [None if w is None else ((f(w[0][0]), f(w[0][1])), (f(w[1][0]), f(w[1][1]))) for w in windows]


def seed_windows():
    """The Lu-176 points' fit windows on the measured axis (keV = k x s), one per LU_VARIATIONS."""
    out = []
    for shift, r in LU_VARIATIONS:
        x1, x2 = LU_SEEDS[0] + shift, LU_SEEDS[1] + shift
        out.append(((x1, x2), (x1 - r * (x2 - x1), x2 + r * (x2 - x1))))
    return out


def set_humps(H, ring, k, trace=None):
    """The two hump points of one crystal set: the measured fit (axis keV = k x s, windows from LU_SEEDS), then
    Geant4 fitted in the measured windows carried over through the line between the two points, repeated until they
    settle. (Namespace, "") or (None, why)."""
    xk, idx = H.edges * k, H.sets[ring]
    mfit, why = fit_humps(xk, H.counts[ring], seed_windows())
    if mfit is None:
        return None, f"measured spectrum: {why}"
    s = np.array(mfit["mu"]) / k
    line, rounds, last = (0.0, k), 0, None
    for rounds in range(1, MAX_ITER + 1):
        sim = simulate(H, H.e, idx, line, xk)
        gfit, why = fit_humps(xk, sim, carry(mfit["windows"], line, k))
        if gfit is None:
            return None, f"Geant4's spectrum: {why}"
        E = np.array(gfit["mu"])
        b = (E[1] - E[0]) / (s[1] - s[0])
        if not b > 0:
            return None, "Geant4's humps lie the other way round: no line through them"
        new = (float(E[0] - b * s[0]), float(b))
        settled = last is not None and float(np.max(np.abs(E - last))) < SETTLE_KEV
        last = E
        if trace is not None:
            trace.append((rounds, tuple(E), new))
        line = new
        if settled:
            break
    else:
        return None, f"the hump points did not settle in {MAX_ITER} rounds"
    return argparse.Namespace(ring=ring, mfit=mfit, gfit=gfit, sim=sim, s=s, E=E, line=line, rounds=rounds,
                              n_crystals=len(idx), events=float(H.counts[ring].sum())), ""


def lu176_points(H, k):
    """The Lu-176 hump points (shoulder, peak) of the central 8 x 8 crystals with their errors (module docstring).
    (Namespace with .points, "") or (None, why)."""
    R, why = set_humps(H, DATA_RING, k)
    if R is None:
        return None, why
    xk, idx, s0, E0 = H.edges * k, H.sets[DATA_RING], R.s, R.E
    shifts = {"fit window": np.zeros(2), "turn-on": np.zeros(2), "resolution": np.zeros(2), "crystals": np.zeros(2)}
    r0 = E0 / s0                                          # each point's E / s: shifts compared at the same s
    for m, g in zip(R.mfit["each"][1:], R.gfit["each"][1:]):
        if m is not None and g is not None:
            shifts["fit window"] = np.maximum(shifts["fit window"], np.abs(np.array(g) / (np.array(m) / k) - r0) * s0)
    nominal = carry(R.mfit["windows"][:1], R.line, k)
    for group, kw in [("turn-on", {"step": f}) for f in STEP_VARIATIONS] + \
            [("resolution", {"res": f}) for f in RES_VARIATIONS]:
        g, _ = fit_humps(xk, simulate(H, H.e, idx, R.line, xk, **kw), nominal)
        if g is not None:
            shifts[group] = np.maximum(shifts[group], np.abs(np.array(g["mu"]) - E0))
    alt, why_alt = set_humps(H, ALT_RING, k)
    if alt is not None:
        shifts["crystals"] = np.abs(alt.E / alt.s - r0) * s0
    rng, boot = np.random.default_rng(SEED + 1), []
    for j in range(BOOTSTRAP):
        e = H.e[rng.integers(0, len(H.e), len(H.e))]
        g, _ = fit_humps(xk, simulate(H, e, idx, R.line, xk, copies=BOOT_COPIES, seed=SEED + 2 + j), nominal)
        if g is not None:
            boot.append(g["mu"])
    if len(boot) < BOOT_MIN:
        return None, f"only {len(boot)} of {BOOTSTRAP} resamples of Geant4's decays give a hump fit"
    stat = np.std(np.array(boot), axis=0, ddof=1)
    syst = np.sqrt(sum(v ** 2 for v in shifts.values()))
    R.points = [{"name": f"Lu-176 {nm}", "kind": "lu176", "s": float(s0[i]), "s_err": R.mfit["mu_stat"][i] / k,
                 "e": float(E0[i]), "e_err": float(math.hypot(stat[i], syst[i])), "e_stat": float(stat[i]),
                 "shifts": {g: float(v[i]) for g, v in shifts.items()}} for i, nm in enumerate(("shoulder", "peak"))]
    R.k, R.H, R.alt, R.why_alt, R.n_boot = k, H, alt, why_alt, len(boot)
    return R, ""


# ---- the sources and the line ----

def read_sources(setup):
    """setups/<setup>_lyso_sources.csv: (points, path, note); no file: no points."""
    path = os.path.join(mc.SETUPS, f"{setup}{SOURCES_SUFFIX}") if setup else None
    if not path or not os.path.isfile(path):
        return [], path, "none yet" + (f" (no {short(path)}; its format: energy_points.SOURCES_FORMAT)" if path else "")
    pts, bad = [], []
    try:
        with open(path, encoding="utf-8") as f:
            rows = list(csv.DictReader(ln for ln in f if ln.strip() and not ln.lstrip().startswith("#")))
    except OSError as err:
        return [], path, f"{short(path)} cannot be read ({err})"
    for i, r in enumerate(rows, 1):
        try:
            p = {"name": (r.get("source") or f"source {i}").strip(), "kind": "source",
                 "e": float(r["line_kev"]), "e_err": float(r.get("line_err_kev") or 0.0),
                 "s": float(r["s"]), "s_err": float(r.get("s_err") or 0.0),
                 "runs": (r.get("runs") or "").strip(), "note": (r.get("note") or "").strip()}
        except (KeyError, TypeError, ValueError):
            bad.append(i)
            continue
        good = all(np.isfinite(p[c]) for c in ("e", "e_err", "s", "s_err"))
        if not good or p["s"] <= 0 or p["e"] <= 0 or p["s_err"] < 0 or p["e_err"] < 0 or p["s_err"] + p["e_err"] == 0:
            bad.append(i)
            continue
        pts.append(p)
    note = f"{len(pts)} from {short(path)}" + (f"; rows {', '.join(map(str, bad))} left out (need line_kev, s > 0 "
                                                "and an error)" if bad else "")
    return pts, path, note


def fit_line(points):
    """E = a + b x s through the points (dicts with s, s_err, e, e_err), the errors of both axes taken into account
    (effective variance, repeated until b stops moving): Namespace (a, b, their errors and covariance, chi2, ndf,
    R^2, the residuals and each point's sigma), or None with fewer than two points."""
    if len(points) < 2:
        return None
    s, ss = (np.array([p[c] for p in points], float) for c in ("s", "s_err"))
    e, se = (np.array([p[c] for p in points], float) for c in ("e", "e_err"))
    u = s / S_UNIT
    b = float(np.polyfit(s, e, 1)[0])
    for _ in range(100):
        var = np.maximum(se ** 2 + (b * ss) ** 2, 1e-12)
        w = 1.0 / var
        X = np.stack([np.ones_like(u), u], axis=1)
        cov = np.linalg.inv(X.T @ (w[:, None] * X))
        a, bu = cov @ (X.T @ (w * e))
        new = float(bu) / S_UNIT
        done = abs(new - b) <= 1e-10 * abs(new)
        b = new
        if done:
            break
    var = np.maximum(se ** 2 + (b * ss) ** 2, 1e-12)
    w = 1.0 / var
    res = e - a - b * s
    chi2 = float((w * res ** 2).sum())
    mean = float((w * e).sum() / w.sum())
    spread = float((w * (e - mean) ** 2).sum())
    return argparse.Namespace(a=float(a), b=float(b), a_err=float(math.sqrt(cov[0, 0])),
                              b_err=float(math.sqrt(cov[1, 1])) / S_UNIT, cov_ab=float(cov[0, 1]) / S_UNIT,
                              chi2=chi2, ndf=len(points) - 2, r2=1.0 - chi2 / spread if spread > 0 else float("nan"),
                              res=res, sig=np.sqrt(var), n=len(points))


def line_at(L, s):
    """The line's energy at s and its +-1 sigma (from a and b's errors and covariance)."""
    s = np.asarray(s, float)
    return L.a + L.b * s, np.sqrt(np.maximum(L.a_err ** 2 + (s * L.b_err) ** 2 + 2 * s * L.cov_ab, 0.0))


def calibrate(E, lu, setup):
    """All points (the muon peak, the Lu-176 humps, the sources) and the line through them: Namespace."""
    C = argparse.Namespace(points=[], line=None, humps=None, why_humps="", why_mip="")
    if E.fit is not None and E.ref is not None and np.isfinite(E.ref["mpv_err"]):
        C.points.append({"name": "muon peak", "kind": "muon", "s": float(E.fit["mpv"]),
                         "s_err": float(E.fit["mpv_err"]), "e": 1000.0 * E.ref["mpv"],
                         "e_err": 1000.0 * E.ref["mpv_err"]})
    else:
        C.why_mip = E.why_mip or "no muon peak energy error"
    H, why = prepare_lu176(lu)
    R, why = lu176_points(H, lu["k"]) if H is not None else (None, why)
    if R is not None:
        C.humps = R
        C.points += R.points
    else:
        C.why_humps = why
    src, C.sources_path, C.sources_note = read_sources(setup)
    C.points += src
    C.line = fit_line(C.points)
    return C


# ---- text ----

def kev(v, err):
    return f"{v:,.1f} +- {err:,.1f}" if np.isfinite(err) else f"{v:,.1f}"


def report_lines(C, E, lu):
    """The summary's lines on the points and the line (plain text)."""
    out = ["Calibration points (plot energy_calibration): s = P + Q + R + S (ADC x ns), E (keV)"]
    out.append(f"  {'point':16s} {'s (ADC x ns)':>22s} {'E (keV)':>18s}  from")
    for p in C.points:
        if p["kind"] == "muon":
            r = E.ref
            src = (f"most probable s of {E.fit['n_all']} straight through-going muons (lyso_mip_fit); E: the "
                   f"{r['paper']['mm']:g} mm LYSO measurement {1000 * r['paper']['mev']:,.1f} keV x "
                   f"{r['panel_mm']:g}/{r['paper']['mm']:g} x {r['path_factor']:.4f} (path factor, Geant4: "
                   f"{short(r['path'])}); error: its sigma scaled; Geant4 itself: {1000 * r['sim']['mpv']:,.1f}")
        elif p["kind"] == "lu176":
            sh = ", ".join(f"{g} {v:.1f}" for g, v in p["shifts"].items())
            src = (f"measured hump (central 8 x 8 crystals); E: Geant4 (stat {p['e_stat']:.1f}; shifts: {sh} keV; "
                   "plot lu176_humps)")
        else:
            src = f"source runs {p['runs'] or '?'}" + (f"; {p['note']}" if p["note"] else "")
        out.append(f"  {p['name']:16s} {p['s']:>12,.0f} +- {p['s_err']:>7,.0f} {kev(p['e'], p['e_err']):>18s}  {src}")
    if C.why_mip:
        out.append(f"  muon peak: none ({C.why_mip})")
    if C.humps is None:
        out.append(f"  Lu-176 humps: none ({C.why_humps})")
    else:
        R, H = C.humps, C.humps.H
        out.append(f"  Lu-176 humps: {R.n_crystals} central crystals (8 x 8), {int(R.events):,} events of "
                   f"{len(H.runs)} runs at {H.T:.0f} ADC ({os.path.dirname(H.lu_path)})"
                   + (f"; other thresholds left out: {', '.join(H.other)}" if H.other else "")
                   + (f"; no per-crystal spectra: {', '.join(H.missing)}" if H.missing else "")
                   + (f"; other energy bins: {', '.join(H.differ)}" if H.differ else ""))
        out.append(f"    Geant4: {len(H.e):,} decays in the inner 12 x 12 of {H.dec.n:,} ({H.dec.path}), each used "
                   f"{COPIES} times; resolution a = {100 * H.a:.2f} % at 662 keV; windows carried over through "
                   f"E = {R.line[0]:,.1f} + {R.line[1]:.4e} x s ({R.rounds} rounds); statistics from {R.n_boot} "
                   "resamples"
                   + ("" if R.alt is not None else f"; central 6 x 6 check: none ({R.why_alt})"))
    out.append(f"  sources: {C.sources_note}")
    L = C.line
    if L is None:
        out.append(f"  line: none ({len(C.points)} point{'s' if len(C.points) != 1 else ''}: two or more needed)")
    else:
        out.append(f"  line E = a + b x s (errors of both axes): a = {L.a:,.1f} +- {L.a_err:,.1f} keV, b = {L.b:.4e} "
                   f"+- {L.b_err:.1e} keV per ADC x ns, chi2/ndf = {L.chi2:.2f}/{L.ndf}, R^2 = {L.r2:.5f}"
                   + (" (two points: the line goes through both)" if L.ndf == 0 else "")
                   + (f"; it reaches 0 keV at s = {-L.a / L.b:,.0f} ADC x ns" if L.a < 0 else ""))
        for p, r, sg in zip(C.points, L.res, L.sig):
            out.append(f"    {p['name']:16s} point - line {r:+8.1f} keV ({r / sg:+.1f} sigma)")
    if lu is not None and L is not None:
        out.append(f"  for comparison, the scales through 0: Lu-176 k = {lu['k']:.4e}"
                   + (f", muon peak k = {E.k_mip:.4e}" if E.mip_ok else "") + " keV per ADC x ns")
    return out


# ---- plots (one per file) ----

def kilo(ax):
    """s axes in ADC x ns: the x tick labels in thousands, x 10^3 at the axis' end."""
    ax.ticklabel_format(axis="x", style="sci", scilimits=(3, 3), useMathText=True)
    ax.xaxis.get_offset_text().set_color(INK2)


def plot_calibration(ctx, C, E, lu, lines=()):
    """energy_calibration: the points (E against s) with their error bars, the line through them with its +-1 sigma
    band, the Lu-176 and the muon-peak scales through 0 for comparison; below, each point minus the line. lines:
    (name, keV) of X-ray lines, named in the caption when they lie below the lowest point (the line extrapolated)."""
    if not C.points:
        return False
    import matplotlib.pyplot as plt
    import matplotlib.patheffects as patheffects
    P, L = C.points, C.line
    smax = max(p["s"] + p["s_err"] for p in P)
    x = np.linspace(0.0, 1.12 * smax, 400)
    if L is not None:                                   # below: each point minus the line
        fig, (ax, ax2) = plt.subplots(2, 1, figsize=(6.4, 5.8), sharex=True,
                                      gridspec_kw={"height_ratios": [3, 1.25]})
    else:
        fig, ax = mc.figure(6.4, 4.4)
    bottom = ax2 if L is not None else ax
    if L is not None:
        y, sy = line_at(L, x)
        ax.fill_between(x, y - sy, y + sy, color=CATEGORICAL[0], alpha=0.18, lw=0)
        ax.plot(x, y, color=CATEGORICAL[0], lw=1.6, label="fitted line E = a + b × s, ± 1 σ")
        band = (x >= 0.5 * min(p["s"] for p in P)) & (y > 0)      # in % only where the line is well above 0
        ax2.fill_between(x[band], -100 * sy[band] / y[band], 100 * sy[band] / y[band], color=CATEGORICAL[0],
                         alpha=0.18, lw=0)
    used = ", used for the spectra"
    if lu is not None:
        ax.plot(x, lu["k"] * x, color=CATEGORICAL[1], lw=1.1, ls="--",
                label="Lu-176 scale through 0 (L3 lyso_energy)" + (used if E.kind == "lu176" else ""))
    if E.mip_ok:
        ax.plot(x, E.k_mip * x, color=MUTED, lw=1.1, ls=":",
                label="muon-peak scale through 0" + (used if E.kind == "muon" else ""))
    if L is not None:
        ax2.axhline(0.0, color=CATEGORICAL[0], lw=1.0)
    stroke = [patheffects.withStroke(linewidth=2.5, foreground=SURFACE)]
    for kind, (marker, color, ms, text) in KINDS.items():
        pts = [p for p in P if p["kind"] == kind]
        if not pts:
            continue
        s, e = np.array([p["s"] for p in pts]), np.array([p["e"] for p in pts])
        ss, se = np.array([p["s_err"] for p in pts]), np.array([p["e_err"] for p in pts])
        ax.errorbar(s, e, xerr=ss, yerr=se, fmt=marker, ms=ms, color=color, mec=SURFACE, mew=0.8, elinewidth=1.0,
                    capsize=2, zorder=5, label=text)
        for p in pts:
            ax.annotate(p["name"], (p["s"], p["e"]), xytext=(7, -3), textcoords="offset points", ha="left",
                        va="top", fontsize=7, color=INK, zorder=6, path_effects=stroke)
        if L is not None:
            at = L.a + L.b * s
            at = np.where(at > 0, at, np.nan)
            ax2.errorbar(s, 100 * (e - at) / at, yerr=100 * np.sqrt(se ** 2 + (L.b * ss) ** 2) / at, fmt=marker,
                         ms=ms - 1, color=color, mec=SURFACE, mew=0.8, elinewidth=1.0, capsize=2, zorder=5)
    tops = [p["e"] + p["e_err"] for p in P]
    lo = min(0.0, (L.a - 2 * L.a_err) * 1.1) if L is not None else 0.0
    ax.set_ylim(lo, 1.12 * max(tops + [float(lu["k"] * x[-1]) if lu is not None else 0.0]))
    ax.set_xlim(0.0, x[-1])
    ax.set_ylabel("energy E (keV)")
    ax.legend(loc="upper left", fontsize=7, frameon=False)
    if L is not None:
        at = np.array([L.a + L.b * p["s"] for p in P])
        pct = 100 * (np.abs(L.res) + L.sig) / np.where(at > 0, at, np.nan)
        span = np.nanmax(np.append(pct, 100 * sy[band] / y[band] if band.any() else 0.0))
        if np.isfinite(span) and span > 0:
            ax2.set_ylim(-1.5 * span, 1.5 * span)
        ax2.set_ylabel("point − line\n(% of the line)")
    bottom.set_xlabel("LYSO signal s = P + Q + R + S (ADC × ns)")
    kilo(bottom)
    sub = (f"a = {L.a:,.0f} ± {L.a_err:,.0f} keV, b = ({1000 * L.b:.3f} ± {1000 * L.b_err:.3f}) × 10⁻³ keV per "
           f"ADC × ns\nχ²/ndf = {L.chi2:.1f}/{L.ndf}, R² = {L.r2:.4f} (weighted)" if L is not None else
           "fewer than two points: no line fitted")
    mc.title(ax, "LYSO energy calibration: the points and a straight line E = a + b × s", sub.replace("-", "−"))
    names = {"muon": [], "lu176": [], "source": []}
    for p in P:
        names[p["kind"]].append(p)
    cap = "Points (± 1 σ): "
    parts = []
    if names["muon"]:
        p = names["muon"][0]
        r = E.ref
        parts.append(f"muon peak: the most probable s of the {E.fit['n_all']} straight through-going muons (plot "
                     f"lyso_mip_fit) against their most probable energy, {p['e']:,.0f} ± {p['e_err']:,.0f} keV: the "
                     f"{r['paper']['mm']:g} mm LYSO block's measured {1000 * r['paper']['mev']:,.1f} keV (straight "
                     f"through) × {r['panel_mm']:g}/{r['paper']['mm']:g} × {r['path_factor']:.3f} for the muons' "
                     f"slanted paths (Geant4: {1000 * r['sim']['mpv']:,.0f} keV); its error, the paper's σ (the "
                     "width of its peak) scaled the same way, is generous and also covers the thickness conversion "
                     "(the most probable loss grows a little faster than the thickness: about 0.48 instead of 1/2)")
    if names["lu176"]:
        R = C.humps
        parts.append(f"Lu-176 shoulder and peak: the two humps of the central 8 × 8 crystals' own Lu-176 spectrum "
                     f"({len(R.H.runs)} runs at {R.H.T:.0f} ADC), s measured, E where Geant4's Lu-176 decays, made to "
                     "look like the data, have the same humps (plot lu176_humps; E's error: Geant4's statistics, the "
                     "fit window, the turn-on of the four corners, the resolution and the crystals used)")
    if names["source"]:
        parts.append(f"sources from {short(C.sources_path)}")
    cap += "; ".join(parts) + "."
    if not names["lu176"]:
        cap += f" No Lu-176 humps: {C.why_humps}."
    if not names["source"]:
        cap += (f" No source lines yet ({short(C.sources_path)} does not exist)." if C.sources_path else "")
    if L is not None:
        cap += (" Blue: the straight line fitted to all points with the errors of both axes, each point weighted "
                "with 1/(σ_E² + b² σ_s²); band ± 1 σ. R² (weighted) is the part of the points' spread in E that the "
                "line explains: with points from a few hundred keV to 2.6 MeV nearly any line gives R² close to 1, so "
                "χ²/ndf and the lower panel tell more. Lower panel: each point minus the line in % of the line's "
                "energy there, error bar √(σ_E² + b² σ_s²) likewise (the error in s carried into keV by the slope "
                "b); band: the line's ± 1 σ.")
        if L.ndf == 0:
            cap += " With two points the line goes through both: χ²/ndf and R² cannot test it yet."
        a_txt = f"a = {L.a:,.0f} ± {L.a_err:,.0f} keV".replace("-", "−")
        if abs(L.a) < 2 * L.a_err:
            cap += (f" At s = 0 the line gives {a_txt}, within 2 σ of 0: the points agree "
                    "with a scale through 0.")
        else:
            cap += (f" At s = 0 the line gives {a_txt}, {abs(L.a) / L.a_err:.1f} σ "
                    f"{'below' if L.a < 0 else 'above'} 0: if the points are right, the signal grows "
                    f"{'less' if L.a < 0 else 'more'} than in proportion to the energy and a straight line holds only "
                    "between the points; if not, a point's E is off (for example the muon peak's energy "
                    f"{'too high' if L.a < 0 else 'too low'}).")
        low = min(p["e"] for p in P)
        below = [(n, v) for n, v in lines if v < low]
        if below:
            cap += (f" Below the lowest point ({low:,.0f} keV) the line is an extrapolation; the muonic Al lines "
                    f"{', '.join(n for n, _ in below)} ({below[0][1]:g}–{below[-1][1]:g} keV) lie there.")
    scales = []
    if lu is not None:
        lo_e, hi_e = lu["e_range"]
        scales.append(f"dashed orange: the Lu-176 scale of L3 lyso_energy, k = {1000 * lu['k']:.3f} × 10⁻³ keV per "
                      f"ADC × ns through 0 (the whole Lu-176 spectrum from {lo_e:.0f} to {hi_e:.0f} keV)"
                      + (", which the spectra use" if E.kind == "lu176" else ""))
    if E.mip_ok:
        scales.append(f"dotted: the muon-peak scale, k = {1000 * E.k_mip:.3f} × 10⁻³, through 0 and the muon peak"
                      + (", which the spectra use" if E.kind == "muon" else ""))
    if scales:
        text = "; ".join(scales)
        cap += " " + text[0].upper() + text[1:] + "."
    mc.caption(bottom, cap)
    ctx.save(fig, "energy_calibration")
    return True


def plot_humps(ctx, C):
    """lu176_humps: the central crystals' measured Lu-176 spectrum (on the Lu-176 scale, keV = k x s) against
    Geant4's decays made to look like the data (keV), each with its two Gaussians and their centres."""
    R = C.humps
    if R is None:
        return False
    H, k = R.H, R.k
    xk = H.edges * k
    data, sim = H.counts[DATA_RING], R.sim
    mlo, mhi = R.mfit["range"]
    glo, ghi = R.gfit["range"]
    x = 0.5 * (xk[1:] + xk[:-1])
    scale = data[(x >= mlo) & (x <= mhi)].sum() / max(sim[(x >= glo) & (x <= ghi)].sum(), 1e-9)
    fig, ax = mc.figure(6.4, 4.4)
    ax.stairs(data, xk, color=INK, lw=1.3, label=f"measured: {int(data.sum()):,} events, at k × s")
    ax.stairs(sim * scale, xk, color=CATEGORICAL[0], lw=1.3,
              label=f"Geant4 Lu-176, made to look like the data ({len(H.e):,} decays)")
    for fit, colour, sc, who in ((R.mfit, INK, 1.0, "measured"), (R.gfit, CATEGORICAL[0], scale, "Geant4")):
        xs = np.linspace(*fit["range"], 300)
        ax.plot(xs, sc * two_gauss(xs, *fit["p"]), color=colour, lw=0.9, ls="--",
                label="two Gaussians fitted (dashed), ▼ their centres" if who == "measured" else None)
        for m in fit["mu"]:
            ax.plot([m], [sc * two_gauss(m, *fit["p"])], "v", ms=6, color=colour, mec=SURFACE, mew=0.7, zorder=6)
    ax.set_xlim(max(0.0, 0.5 * mlo), min(xk[-1], mhi + 0.6 * (mhi - mlo)))
    mc.headroom(ax, 1.45)
    ax.set_xlabel("LYSO energy (keV): measured at k × s (the Lu-176 scale), Geant4 as simulated")
    ax.set_ylabel(f"events per {xk[1] - xk[0]:.1f} keV")
    ax.legend(loc="upper right", fontsize=7, frameon=False)
    (s1, s2), (e1, e2) = R.s, R.E
    p1, p2 = R.points
    mc.title(ax, "Lu-176 humps of the central 8 × 8 crystals: measured and Geant4",
             f"shoulder: s = {s1:,.0f} ↔ {e1:,.0f} ± {p1['e_err']:,.0f} keV; peak: s = {s2:,.0f} ↔ {e2:,.0f} ± "
             f"{p2['e_err']:,.0f} keV")
    on = float(np.max(k * H.T / H.cr.share[H.sets[DATA_RING]]))     # the latest four-corner turn-on, keV = k x s
    cap = (f"Black: every four-corner event of the central 8 × 8 crystals (6 or more rings in from the edge, "
           f"{R.n_crystals} crystals: their four corners turn on at {on:,.0f} keV or below"
           + (", under the humps" if on < mlo else "") + ") in "
           f"{len(H.runs)} runs "
           f"at {H.T:.0f} ADC, from pqrs_area.py's per-crystal spectra, drawn at k × s with the Lu-176 scale "
           f"k = {1000 * k:.4f} × 10⁻³ keV per ADC × ns. Blue: Geant4's Lu-176 decays in the inner 12 × 12 crystals, "
           f"each used {COPIES} times with the resolution σ(E) = a √(662 keV × E), a = {100 * H.a:.2f} % (L3 "
           "lyso_energy), in a random central crystal (divided by its factor f, its gain against a typical inner "
           "crystal) and kept above that crystal's four-corner turn-on (threshold / weakest-corner share in s); "
           "scaled to the measured events in the fit range. The same two Gaussians are fitted to both (dashed), "
           "Geant4's in the measured windows carried over through the straight line between the two hump points "
           f"(E = {R.line[0]:,.0f} + {1000 * R.line[1]:.3f} × 10⁻³ × s, found in {R.rounds} rounds), so both are "
           "fitted on the same part of the spectrum. Each point: the measured centre's s and Geant4's centre's E "
           "(plot energy_calibration). E's error: Geant4's statistics ("
           f"{p1['e_stat']:.0f} and {p2['e_stat']:.0f} keV, {R.n_boot} resamples of the decays) and the largest "
           "shift at the same s with another fit window ("
           f"{p1['shifts']['fit window']:.0f} and {p2['shifts']['fit window']:.0f} keV), the turn-on × 0.8 or × 1.25 "
           f"({p1['shifts']['turn-on']:.0f}, {p2['shifts']['turn-on']:.0f}), the resolution × 0.9 or × 1.1 "
           f"({p1['shifts']['resolution']:.0f}, {p2['shifts']['resolution']:.0f}) and the central 6 × 6 crystals "
           f"instead ({p1['shifts']['crystals']:.0f}, {p2['shifts']['crystals']:.0f}). The humps are not "
           "Gaussians, so the centres are only markers of the same place in both spectra; where the two shapes "
           "differ, the markers move with the window.")
    mc.caption(ax, cap)
    ctx.save(fig, "lu176_humps")
    return True
