#!/usr/bin/env python3
"""
leadscan_compare.py  -  L2 muons: the measured energy spectrum against the lead scan simulation

Compares the muon energy spectrum of an L2 muons folder (the kinetic energy each track at 0 < beta < 1 has as a
muon, from its measured beta) with the Geant4 lead scan of the TOFmeter simulation (SJTU_TOFmeter/simulation,
analysis/lead_after_spectrum.C) at one roof thickness: its mono-energetic runs leadscan_t<cm>_E<GeV>.root, each
event weighted by 1 / live time of its run (the EXPACS sea-level muons of the run's energy band), as
lead_after_spectrum.C weights them. muon_plots.py draws this comparison as muon_energy.png (step 2, with analyse()
and plot() of this file); run by hand, this script adds the numbers: rates, beta classes, the threshold check,
the scan's check run and a CSV of the spectra.

Simulated events are built and selected like the data: bars of the setup's layers (simulation stations 0 top,
1 middle, 2 bottom) above a threshold (the data's thresholds over their paddles' muon peaks, median, times the
simulated muon peak); the event = the bars within the setup's event window ([events] window_ns, 30 ns) of its
first one, as L0 groups hits; per layer the bar with the most energy (time: its first deposit; position:
energy-weighted); bars in two layers or more make a track, its flight time and path between the highest and the
lowest of them, as the data's. Three layers: between the middle and bottom layers the lab has a 20 x 20 x 4 cm Al
block (and from 2026-12-10 the LYSO panel under it), the simulation a 1 cm Al target and a Si/YSO stack; the
simulation's bottom bars run along x, the lab's along y (the plot says so).

The plot: E dJ/dE = dJ/d(ln E) in cm^-2 s^-1 (the flux per log-energy bin) against the kinetic energy in GeV:
  data                    tracks / (run time x A_eff x ln(E_high / E_low)) per bin, as measured: no time
                          offsets, no efficiencies, nothing else corrected; A_eff = area x acceptance of the
                          tracks from the toy of tracks.py (muon_plots.effective_area: cos^2 angles, 100 %
                          efficient paddles)
  measured like the data  the simulated tracks' flight times with the data's Gaussian timing error sigma(tof),
                          beta = s / (c x tof), T = m_mu (gamma - 1) at 0 < beta < 1: each event spread over the
                          bins with the probabilities of that error (no random draws)
  input (dashed)          what the simulation starts from, to show its setup: the EXPACS muon flux through its
                          source plane above the lead roof (zenith < 75 deg) at the primary energy, each energy
                          point's flux (its run tree) spread evenly over its band; what the lead roof and the setup
                          do to these muons shows in the measured line
Both simulation lines are absolute: the measured line is simulated tracks per second divided by the same A_eff, so
data / simulation is the measured over the simulated track rate; the input line is a flux through a horizontal
plane itself (cm^-2 s^-1). The notes are printed under the plot. A second picture (_dJdE)
shows the same spectra as dJ/dE in cm^-2 s^-1 GeV^-1: per bin over (E_high - E_low) in GeV instead of
ln(E_high / E_low) (there the sea-level muons peak near 0.4 GeV, in E dJ/dE near 3 GeV).

Usage:
    python3 leadscan_compare.py /data/data/jiancheng/DAQ_yy_data/combined/run00073-00090_16runs/L2/muons
    python3 leadscan_compare.py <L2 muons folder> --scan /data/data/jiancheng/JC_local_data/leadscan_thick --lead 10

Writes <L2 muons folder>/leadscan_compare/:
    plots/muon_energy_leadscan.png   the data against the two simulation lines (as muon_energy.png)
    plots/muon_energy_leadscan_dJdE.png   the same as dJ/dE (as muon_energy_dJdE.png)
    muon_energy_leadscan.csv         the three spectra per energy bin (tracks, tracks per second, E dJ/dE, dJ/dE)
    leadscan_compare_summary.txt     settings and numbers (rates, beta classes, threshold check, check run)
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse  # noqa: E402
import glob  # noqa: E402
import math  # noqa: E402
import sys  # noqa: E402
import types  # noqa: E402

import numpy as np  # noqa: E402
from scipy.special import ndtr  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, os.pardir, "common"))
import muon_common as mc  # noqa: E402
from muon_common import SURFACE, CATEGORICAL, figure  # noqa: E402
import muon_plots as mp  # noqa: E402
import tracks as tk  # noqa: E402
import track_sums as ts  # noqa: E402

DEFAULT_SCAN = "/data/data/jiancheng/JC_local_data/leadscan_thick"
DEFAULT_LEAD = 10.0        # cm: the lab's roof
OUT_DIR = "leadscan_compare"
SPREAD_MIN = 50.0          # MeV: below it an event of an energy point stays at its energy (kSpreadMin)
PEAK_THR = 0.1             # MeV: bars counted when the simulated muon peak is found
MIN_DRAWN = 0.05           # a simulation bin is drawn when it expects at least this many tracks in the data's time
CHUNK = 100_000            # events per block when spreading them over the bins
SIM_COLOR, INPUT_COLOR = mc.EXPECTED_COLOR, CATEGORICAL[1]
EDJDE_LABEL = "E·dJ/dE (cm⁻² s⁻¹)"
DJDE_LABEL = "dJ/dE (cm⁻² s⁻¹ GeV⁻¹)"

READER = r"""
#include <TFile.h>
#include <TTree.h>
#include <cmath>
#include <vector>
#include <limits>
#include <algorithm>
struct LscEvents { std::vector<double> e_up, e_down, tof, s, top; std::vector<int> layers; };
// built like the data's events: hits = bars of the stations 0 .. nst-1 (0 top, 1 middle, 2 bottom) with more than
// thr MeV; the event = the hits within window ns of its first hit; per layer the hit with the most energy. Events
// with hits in two layers or more: the energies in the highest and the lowest of them, the flight time between
// their first deposits, the path between their energy-weighted positions, the layers hit (bits), and the muon's
// kinetic energy entering the top TOF (top_ke)
LscEvents lsc_read(const char* path, double thr, double window, int nst)
{
  LscEvents o;
  TFile f(path);
  auto t = dynamic_cast<TTree*>(f.Get("events"));
  if (!t) return o;
  std::vector<int>* st = nullptr;
  std::vector<double> *e = nullptr, *bt = nullptr, *bx = nullptr, *by = nullptr, *bz = nullptr;
  double top = -1.;
  t->SetBranchStatus("*", false);
  for (const char* b : {"bar_st", "bar_e", "bar_t", "bar_x", "bar_y", "bar_z", "top_ke"}) t->SetBranchStatus(b, true);
  t->SetBranchAddress("bar_st", &st);
  t->SetBranchAddress("bar_e", &e);
  t->SetBranchAddress("bar_t", &bt);
  t->SetBranchAddress("bar_x", &bx);
  t->SetBranchAddress("bar_y", &by);
  t->SetBranchAddress("bar_z", &bz);
  t->SetBranchAddress("top_ke", &top);
  std::vector<int> best(nst);
  std::vector<double> most(nst);
  for (Long64_t i = 0, n = t->GetEntries(); i < n; ++i) {
    t->GetEntry(i);
    double first = std::numeric_limits<double>::infinity();
    for (std::size_t k = 0; k < st->size(); ++k)
      if ((*st)[k] >= 0 && (*st)[k] < nst && (*e)[k] > thr && (*bt)[k] < first) first = (*bt)[k];
    std::fill(best.begin(), best.end(), -1);
    std::fill(most.begin(), most.end(), thr);
    for (std::size_t k = 0; k < st->size(); ++k) {
      const int L = (*st)[k];
      if (L < 0 || L >= nst || (*bt)[k] > first + window) continue;
      if ((*e)[k] > most[L]) { most[L] = (*e)[k]; best[L] = int(k); }
    }
    int hi = -1, lo = -1, mask = 0;
    for (int L = 0; L < nst; ++L)
      if (best[L] >= 0) { if (hi < 0) hi = L; lo = L; mask |= 1 << L; }
    if (hi < 0 || lo == hi) continue;
    const int ku = best[hi], kd = best[lo];
    const double dx = (*bx)[kd] - (*bx)[ku], dy = (*by)[kd] - (*by)[ku], dz = (*bz)[kd] - (*bz)[ku];
    o.e_up.push_back(most[hi]);
    o.e_down.push_back(most[lo]);
    o.tof.push_back((*bt)[kd] - (*bt)[ku]);
    o.s.push_back(std::sqrt(dx * dx + dy * dy + dz * dz));
    o.top.push_back(top);
    o.layers.push_back(mask);
  }
  t->ResetBranchAddresses();
  delete st; delete e; delete bt; delete bx; delete by; delete bz;
  return o;
}
"""


# ---- the lead scan ----

def scan_files(scan, lead):
    """The energy points (mono-energetic runs) of one roof thickness, and its check run (or None)."""
    tag = f"{lead:g}"
    points = sorted(glob.glob(os.path.join(scan, f"leadscan_t{tag}_E*.root")))
    check = os.path.join(scan, f"leadspec_t{tag}.root")
    return points, (check if os.path.isfile(check) else None)


def run_info(path):
    import ROOT
    f = ROOT.TFile.Open(path)
    r = f.Get("run") if f and not f.IsZombie() else None
    if not r or r.GetEntries() != 1:
        return None
    r.GetEntry(0)
    out = {k: float(getattr(r, k)) for k in ("lead_cm", "e_mono", "e_min", "e_max", "live_time")}
    for k in ("flux", "theta_max"):          # the band's flux through the source plane (cm^-2 s^-1), zenith limit (deg)
        out[k] = float(getattr(r, k, float("nan")))
    f.Close()
    return out


def as_array(v, dtype=np.float64):
    n = int(v.size())
    try:
        return np.array(np.frombuffer(v.data(), dtype=dtype, count=n)) if n else np.zeros(0, dtype=dtype)
    except (TypeError, ValueError):
        return np.fromiter(v, dtype=dtype, count=n)


def read_sim(paths, lead, label, thr, window, nst, progress=True):
    """The events of scan files built with bars above thr (MeV), the event window (ns) and nst layers, see
    lsc_read, with their weight 1 / live time (per second) and their run's energy band (e_mono, e_min, e_max in
    MeV)."""
    import ROOT
    if not hasattr(ROOT, "lsc_read"):
        ROOT.gInterpreter.Declare(READER)
    parts = []
    bar = mc.Progress(label, len(paths)) if progress else None
    for p in paths:
        info = run_info(p)
        if info is None or abs(info["lead_cm"] - lead) > 1e-6 or info["live_time"] <= 0:
            sys.exit(f"ERROR: {p} is not a run of the {lead:g} cm scan (run tree: {info})")
        o = ROOT.lsc_read(p, float(thr), float(window), int(nst))
        part = {k: as_array(getattr(o, k)) for k in ("e_up", "e_down", "tof", "s", "top")}
        part["layers"] = as_array(o.layers, np.int32)
        n = len(part["tof"])
        part["w"] = np.full(n, 1.0 / info["live_time"])
        for k in ("e_mono", "e_min", "e_max"):
            part[k] = np.full(n, info[k])
        parts.append(part)
        if bar:
            bar.update(1, os.path.basename(p))
    if bar:
        bar.close()
    return {k: np.concatenate([q[k] for q in parts]) for k in parts[0]}


def poor_paddles(calib, setup):
    """The paddles with poor timing (L1, in any run): the data leave the tracks through them out of beta."""
    return [p.name for p in setup.paddles if ((calib or {}).get("paddles", {}).get(p.name) or {}).get("timing_poor")]


def sim_peak(sim):
    """Most probable energy (MeV) of the layers' most energetic bars (events read with bars above PEAK_THR): the
    highest bin of a 5-bin running mean, 0.02 MeV bins."""
    e = np.concatenate([sim["e_up"], sim["e_down"]])
    w = np.concatenate([sim["w"], sim["w"]])
    bins = np.arange(0.0, 4.0 + 1e-9, 0.02)
    k, _ = np.histogram(e, bins=bins, weights=w)
    j = int(np.argmax(np.convolve(k, np.ones(5) / 5, mode="same")))
    return 0.5 * (bins[j] + bins[j + 1])


# ---- the data ----

def threshold_ratios(info, calib, setup):
    """Per run and paddle: the mean of the paddle's two thresholds (ADC, from the run's .conf) over its muon peak
    (mip_adc of the calibration). Empty if no .conf is found."""
    ratios = []
    for l0 in (mc.current_path(p) for p in info.get("l0_folders", [])):
        run = mc.run_folder_of(l0)
        confs = (sorted(glob.glob(os.path.join(run, "dat", "*.conf")))
                 or sorted(glob.glob(os.path.join(run, "*.conf")))) if run else []
        if not confs:
            continue
        conf = mc.RunConf(confs[0])
        for p in setup.paddles:
            mip = calib["paddles"].get(p.name, {}).get("mip_adc")
            thr = [abs(t) for t in (conf.threshold(ch) for ch in p.channels.values()) if t is not None]
            if mip and thr:
                ratios.append(float(np.mean(thr)) / mip)
    return np.array(ratios)


# ---- spectra ----

def beta_of(t):
    g = 1.0 + np.asarray(t, dtype=np.float64) / mp.MUON_MASS
    return np.sqrt(1.0 - 1.0 / (g * g))


def fold(tof, s, w, edges, sigma):
    """The events measured like the data: per energy bin the sums of w x P(measured T in the bin) and of its
    square, P from the Gaussian timing error sigma (ns) on the flight time: T in [T1, T2] means a measured
    flight time between s / (c beta(T2)) and s / (c beta(T1))."""
    tm_per_s = 1.0 / (mc.C_CM_PER_NS * beta_of(edges))         # measured flight time per cm at each edge
    h, h2 = np.zeros(len(edges) - 1), np.zeros(len(edges) - 1)
    for i0 in range(0, len(tof), CHUNK):
        t0, s0, w0 = tof[i0:i0 + CHUNK, None], s[i0:i0 + CHUNK, None], w[i0:i0 + CHUNK, None]
        cdf = ndtr((s0 * tm_per_s[None, :] - t0) / sigma)       # P(measured flight time below the edge's)
        c = w0 * (cdf[:, :-1] - cdf[:, 1:])
        h += c.sum(axis=0)
        h2 += (c * c).sum(axis=0)
    return h, h2


def classes(tof, s, w, sigma, beta_low):
    """Expected sums of w over the measured classes: beta >= 1 (0 < tof <= s / c), beta <= 0 (tof <= 0), and
    0 < beta < b for every b of beta_low (tof > s / (c b))."""
    back = ndtr(-tof / sigma)
    fast = ndtr((s / mc.C_CM_PER_NS - tof) / sigma) - back
    low = [1.0 - ndtr((s / (mc.C_CM_PER_NS * b) - tof) / sigma) for b in beta_low]
    return float((w * fast).sum()), float((w * back).sum()), [float((w * x).sum()) for x in low]


def matching_shift(tof, s, w, sigma, share):
    """The shift (ns) of the simulated flight times that gives the measured share of tracks at beta >= 1: a
    diagnostic of a time offset in the data, applied to nothing (NaN if none within 1 ns)."""
    from scipy.optimize import brentq
    try:
        return brentq(lambda d: classes(tof + d, s, w, sigma, ())[0] / w.sum() - share, -1.0, 1.0)
    except ValueError:
        return float("nan")


def spread_rows(edges, a, b, w):
    """Sums of w spread evenly over [a, b] (MeV) into the bins, and of the squares."""
    h, h2 = np.zeros(len(edges) - 1), np.zeros(len(edges) - 1)
    for i0 in range(0, len(a), CHUNK):
        a0, b0, w0 = a[i0:i0 + CHUNK, None], b[i0:i0 + CHUNK, None], w[i0:i0 + CHUNK, None]
        c = w0 * np.diff(np.clip((edges[None, :] - a0) / (b0 - a0), 0.0, 1.0), axis=1)
        h += c.sum(axis=0)
        h2 += (c * c).sum(axis=0)
    return h, h2


def true_spectrum(sim, edges):
    """The muons' kinetic energy entering the top TOF (top_ke >= 0) per bin: an event at x above SPREAD_MIN is
    spread evenly over its run's band shifted to x, [x - (E - E_low), x + (E_high - E)], the part below
    SPREAD_MIN folded back above it; below SPREAD_MIN it stays at x (lead_after_spectrum.C's FillBandShift).
    Returns the sums of w and of w^2 per bin and the total w of the events with a muon in the top TOF."""
    has = sim["top"] >= 0
    x, w = sim["top"][has], sim["w"][has]
    a, b = x - (sim["e_mono"] - sim["e_min"])[has], x + (sim["e_max"] - sim["e_mono"])[has]
    point = (x < SPREAD_MIN) | (b <= a)
    h, _ = np.histogram(x[point], bins=edges, weights=w[point])
    h2, _ = np.histogram(x[point], bins=edges, weights=w[point] ** 2)
    whole, cut = ~point & (a >= SPREAD_MIN), ~point & (a < SPREAD_MIN)
    width = (b - a)[cut]
    lo = np.full(int(cut.sum()), SPREAD_MIN)
    for pa, pb, pw in ((a[whole], b[whole], w[whole]),
                       (lo, b[cut], w[cut] * (b[cut] - SPREAD_MIN) / width),
                       (lo, 2 * SPREAD_MIN - a[cut], w[cut] * (SPREAD_MIN - a[cut]) / width)):
        if len(pa):
            dh, dh2 = spread_rows(edges, pa, pb, pw)
            h, h2 = h + dh, h2 + dh2
    return h, h2, float(w.sum())


def primary_flux(points, edges):
    """The simulation's input per bin (cm^-2 s^-1): the EXPACS muon flux through its source plane above the lead
    roof at the primary energy, each energy point's flux (its run tree) spread evenly over its band, 0 in the bins
    the bands cover only in part; its total over all bands, the zenith limit (deg) and the bands' range (MeV).
    (None, nan, nan, None) if a run tree has no flux."""
    h, total, theta, lo, hi = np.zeros(len(edges) - 1), 0.0, float("nan"), math.inf, 0.0
    for p in points:
        info = run_info(p)
        if info is None or not np.isfinite(info["flux"]):
            return None, float("nan"), float("nan"), None
        h += info["flux"] * np.diff(np.clip((edges - info["e_min"]) / (info["e_max"] - info["e_min"]), 0.0, 1.0))
        total, theta = total + info["flux"], info["theta_max"]
        lo, hi = min(lo, info["e_min"]), max(hi, info["e_max"])
    h[(edges[:-1] < lo * (1 - 1e-9)) | (edges[1:] > hi * (1 + 1e-9))] = 0.0
    return h, total, theta, (lo, hi)


def weighted_quantile(x, w, q):
    o = np.argsort(x)
    c = np.cumsum(w[o])
    return float(x[o][min(len(x) - 1, int(np.searchsorted(c, q * c[-1])))])


# ---- the comparison ----

def analyse(folder, setup, info, calib, beta, s_cm, scan=DEFAULT_SCAN, lead=DEFAULT_LEAD, extras=False, data=None):
    """The data's energy spectrum and the lead scan's two lines for one L2 muons folder (see the header), as a
    namespace for plot(), write_csv() and write_summary(); None without a track at 0 < beta < 1. Without the
    scan (or without mean-time resolutions) .sim is None and only the data are drawn. extras (the script on its
    own): also the threshold check, the check run and the time-shift diagnostic, with progress bars. data: the
    data side already summed (track_sums.lead_data, several runs) instead of beta and s_cm (then None); the median
    path and the energy histogram come from fine histograms in both cases."""
    d = data if data is not None else ts.lead_data_from_arrays(beta, s_cm)
    if not d.n_slow:
        return None
    r = types.SimpleNamespace(folder=folder, scan=scan, lead=lead, info=info, setup=setup, n_data=d.n,
                              span=info["span_ns"] * 1e-9, slow=int(d.n_slow), s_med=float(d.s_med),
                              nst=len(setup.layers), sim=None, ratios=np.zeros(0), shifted=None, variants=[],
                              check_line=None)
    r.sigma = mp.resolution_tof(types.SimpleNamespace(calib=calib, setup=setup))
    r.poor = poor_paddles(calib, setup)                   # named in the notes; the data lack their tracks (no beta)
    r.area = mp.effective_area(folder, setup)              # ideal detector: every paddle (the user, 2026-12-12)
    r.points, r.check = scan_files(scan, lead) if os.path.isdir(scan) else ([], None)
    top_hi = d.t_max
    if r.points and np.isfinite(r.sigma):
        r.ratios = threshold_ratios(info, calib, setup)
        r.ratio = float(np.median(r.ratios)) if len(r.ratios) else 0.5
        r.window = float(setup.events["window_ns"])
        r.peak = sim_peak(read_sim(r.points, lead, f"Lead scan {lead:g} cm, muon peak", PEAK_THR, r.window, r.nst,
                                   extras))
        r.thr = r.ratio * r.peak
        r.sim = read_sim(r.points, lead, f"Lead scan {lead:g} cm, bars > {r.thr:.3f} MeV", r.thr, r.window, r.nst,
                         extras)                                # every paddle: the ideal detector
        r.rate = float(r.sim["w"].sum())                        # simulated tracks per second
        has = r.sim["top"] >= 0
        if has.any():
            top_hi = max(top_hi, weighted_quantile(r.sim["top"][has], r.sim["w"][has], 0.999))
    lo, hi = math.floor(math.log10(d.t_min)), math.ceil(math.log10(top_hi))
    r.edges = np.logspace(lo, hi, 10 * (hi - lo) + 1)          # MeV, 10 bins per decade
    r.k_data = d.slow_t.rebin(r.edges).astype(np.int64)        # 100 fine bins per bin (1000 per decade)

    # classes of beta: the data, and the simulation measured like it (scaled to the data's tracks)
    b2 = 1.0 / (1.0 + 2 * r.sigma * mc.C_CM_PER_NS / r.s_med)    # flight s / c + 2 sigma at the median path
    r.t2 = float(mp.kinetic_energy(b2)) if np.isfinite(b2) else float("nan")
    b10 = float(beta_of(10.0))
    r.data_cls = {"fast": int(d.n_ge1), "back": int(d.n_le0),
                  "low": int(d.beta.count(lambda x: (x > 0) & (x < b2))) if np.isfinite(b2) else 0,
                  "low10": int(d.n_low10)}
    if r.sim is None:
        return r
    tof, ss, w = r.sim["tof"], r.sim["s"], r.sim["w"]
    r.scale = r.n_data / r.rate                                   # simulation -> the data's number of tracks
    r.meas = fold(tof, ss, w, r.edges, r.sigma)
    r.w_top = float(w[r.sim["top"] >= 0].sum())                  # tracks whose muon itself entered the top layer
    r.input_flux, r.input_total, r.theta_max, r.input_range = primary_flux(r.points, r.edges)   # the dashed line
    r.input = (None if r.input_flux is None or not np.isfinite(r.area)
               else (r.input_flux * r.area, np.zeros_like(r.input_flux)))   # in the plot's units: per s on A_eff
    fast, back, (low, low10) = classes(tof, ss, w, r.sigma, (b2, b10))
    r.sim_cls = {"fast": fast * r.scale, "back": back * r.scale, "low": low * r.scale, "low10": low10 * r.scale}
    r.true_low = float(w[(r.sim["top"] >= 0) & (r.sim["top"] < r.t2)].sum()) * r.scale
    if not extras:
        return r
    shift = matching_shift(tof, ss, w, r.sigma, r.data_cls["fast"] / r.n_data)
    if np.isfinite(shift):
        f_, b_, (l_, l10_) = classes(tof + shift, ss, w, r.sigma, (b2, b10))
        r.shifted = {"shift": shift, "fast": f_ * r.scale, "back": b_ * r.scale, "low": l_ * r.scale,
                     "low10": l10_ * r.scale}
    for q in ((float(r.ratios.min()), float(r.ratios.max())) if len(r.ratios) else ()):   # threshold check
        sv = read_sim(r.points, lead, f"Threshold check, bars > {q * r.peak:.3f} MeV", q * r.peak, r.window, r.nst)
        wv = sv["w"]
        f_, b_, (l_, l10_) = classes(sv["tof"], sv["s"], wv, r.sigma, (b2, b10))
        k = r.n_data / wv.sum()
        r.variants.append((q, wv.sum() * 3600, f_ * k, b_ * k, l_ * k, l10_ * k))
    if r.check:                                                   # check run (continuous spectrum)
        cs = read_sim([r.check], lead, "Check run", r.thr, r.window, r.nst)
        f_, b_, (l_, l10_) = classes(cs["tof"], cs["s"], cs["w"], r.sigma, (b2, b10))
        k = r.n_data / cs["w"].sum()
        r.check_line = (len(cs["w"]), cs["w"].sum() * 3600, f_ * k, b_ * k, l_ * k, l10_ * k)
    return r


def per_bin(r, per_gev=False):
    """cm^2 x ln(E_high / E_low) per bin: tracks per second over it = E dJ/dE (cm^-2 s^-1); per_gev: cm^2 x
    (E_high - E_low) in GeV, tracks per second over it = dJ/dE (cm^-2 s^-1 GeV^-1)."""
    width = np.diff(r.edges) / 1e3 if per_gev else np.log(r.edges[1:] / r.edges[:-1])
    return (r.area if np.isfinite(r.area) else 1.0) * width


def caption_text(r, per_gev=False):
    """The plot's notes (printed under it)."""
    if np.isfinite(r.area):
        lines = [("dJ/dE = tracks / (run time × A_eff × (E_high − E_low)) per bin (E in GeV)" if per_gev else
                  "E·dJ/dE = tracks / (run time × A_eff × ln(E_high / E_low)) per bin") + ", E = the muon's kinetic "
                 f"energy T: a flux through a horizontal surface; A_eff = {r.area:.0f} cm² = area × acceptance of the "
                 "tracks from the toy of tracks.py (cos²θ, 100 % efficient paddles)"]
    else:
        lines = [f"tracks / (run time × {'(E_high − E_low)' if per_gev else 'ln(E_high / E_low)'}) per bin: no toy "
                 "in tracks.root, so no effective area"]
    lines.append(f"data: {r.n_data} tracks in {r.span:.0f} s ({r.n_data / r.span * 3600:.0f} /h) as measured, no "
                 "efficiencies, no time offsets; T = m_μ (1 / √(1 − β²) − 1) for the tracks at 0 < β < 1"
                 + (f"; tracks through {', '.join(r.poor)} (poor timing, L1) have no β, so the data lack them; the "
                    "simulation and A_eff keep every paddle (an ideal detector), so data / simulation is lower by "
                    "them" if r.poor else ""))
    if r.sim is None:
        lines.append(f"no simulation: no leadscan_t{r.lead:g}_E*.root in {r.scan}, or no mean-time resolutions in "
                     "the calibration")
        return "\n".join(lines)
    lines += [f"simulation, absolute: Geant4 lead scan, {r.lead:g} cm lead roof + walls, EXPACS sea-level muons, no "
              f"building: {r.rate * 3600:.0f} tracks/h; data / simulation = {r.n_data / r.span / r.rate:.2f}; "
              "dotted: its statistical ±1σ",
              f"tracks built like the data's: bars > {r.thr:.2f} MeV ({r.ratio:.2f} × the simulated muon peak, as "
              f"the data's thresholds over their muon peaks), within {r.window:g} ns",
              f"no energy (β ≥ 1 / β ≤ 0): data {r.data_cls['fast'] / r.n_data:.1%} / "
              f"{r.data_cls['back'] / r.n_data:.2%}, simulation measured like the data "
              f"{r.sim_cls['fast'] / r.n_data:.1%} / {r.sim_cls['back'] / r.n_data:.2%} of the tracks"]
    if r.input is not None:
        lines.append(f"dashed: the simulation's input, EXPACS sea-level μ⁺ + μ⁻ crossing its source plane above the "
                     f"lead roof (zenith < {r.theta_max:.0f}°), {r.input_total:.4f} cm⁻² s⁻¹ from "
                     f"{r.input_range[0]:.1f} MeV to {r.input_range[1] / 1e3:.0f} GeV, at the "
                     f"primary energy (each of the {len(r.points)} energy points spread over its band); what the lead "
                     "roof and the setup do to these muons shows in the solid line")
    if r.nst > 2:
        lines.append("three layers: between the middle and bottom layers the lab has a 20 x 20 x 4 cm Al block (and from 2026-12-10 the LYSO panel under it), the simulation a 1 cm Al target and a Si/YSO stack; the simulation's bottom bars run along x, the lab's along y (same area)")
    return "\n".join(lines)


def plot(ctx, r, name, title, sub, per_gev=False):
    """E dJ/dE (per_gev: dJ/dE) of the data and the two simulation lines (absolute), the notes under the plot."""
    fig, ax = figure(7.4, 4.4)
    ax.set_xscale("log")
    ax.set_yscale("log")
    gev = r.edges / 1e3
    centres = np.sqrt(gev[1:] * gev[:-1])
    norm = per_bin(r, per_gev)
    per = 1.0 / (r.span * norm)
    down, up = mc.poisson_band(r.k_data)
    m = r.k_data > 0
    handles = [ax.errorbar(centres[m], (r.k_data * per)[m], yerr=[(down * per)[m], (up * per)[m]], fmt="o",
                           ms=3.6, color=mp.DATA_COLOR, mec=SURFACE, mew=0.8, elinewidth=0.8, capsize=0, zorder=4,
                           label=f"data: {r.slow} tracks at 0 < β < 1 (measured)")]
    if r.sim is not None:
        lines = [(r.meas, SIM_COLOR, "-", f"simulation measured like the data (σ(tof) = {mc.to_ps(r.sigma):.0f} ps)")]
        if r.input is not None:
            lines.append((r.input, INPUT_COLOR, "--", "simulation input: EXPACS sea-level muons, primary energy"))
        for (h, h2), color, style, label in lines:
            drawn = h * r.span >= MIN_DRAWN
            if h2.any():              # statistical +-1 sigma as thin dotted steps (no shaded areas on spectra)
                err = np.sqrt(h2)
                for edge in (h + err, np.maximum(h - err, 0.05 * h)):
                    ax.stairs(np.where(drawn, edge / norm, np.nan), gev, baseline=None, color=color, lw=0.6, ls=":")
            handles.append(ax.stairs(np.where(drawn, h / norm, np.nan), gev, baseline=None, color=color, lw=1.3,
                                     ls=style, label=label))
    ax.set_xlim(gev[0], gev[-1])
    mc.headroom(ax, 1.9, log=True)
    ax.set_xlabel("kinetic energy T (GeV); data: the track's energy as a muon, from its measured β; 10 bins per "
                  "decade")
    if np.isfinite(r.area):
        ax.set_ylabel(DJDE_LABEL if per_gev else EDJDE_LABEL)
    else:
        ax.set_ylabel("tracks per second per GeV" if per_gev else "tracks per second per unit of ln E")
    ax.legend(handles=handles, loc="upper right" if per_gev else "upper left")
    mc.title(ax, title, sub)
    mc.caption(ax, caption_text(r, per_gev))
    ctx.save(fig, name)


def write_csv(path, r):
    down, up = mc.poisson_band(r.k_data)
    norm, norm_gev = per_bin(r), per_bin(r, per_gev=True)
    with open(path, "w", encoding="utf-8") as f:
        f.write("E_low_MeV,E_high_MeV,data_tracks,data_EdJdE_cm2_s,data_err_low,data_err_high,"
                "sim_measured_per_s,sim_measured_EdJdE_cm2_s,sim_measured_err,"
                "sim_input_flux_cm2_s,sim_input_EdJdE_cm2_s,"
                "data_dJdE_cm2_s_GeV,sim_measured_dJdE_cm2_s_GeV,sim_input_dJdE_cm2_s_GeV\n")
        flux = r.input_flux if r.input_flux is not None else np.full(len(r.edges) - 1, np.nan)
        for i in range(len(r.edges) - 1):
            per = 1.0 / (r.span * norm[i])
            h, h2 = r.meas[0][i], r.meas[1][i]
            row = [r.edges[i], r.edges[i + 1], r.k_data[i], r.k_data[i] * per, down[i] * per, up[i] * per,
                   h, h / norm[i], math.sqrt(h2) / norm[i],
                   flux[i], flux[i] / math.log(r.edges[i + 1] / r.edges[i]),
                   r.k_data[i] / (r.span * norm_gev[i]), h / norm_gev[i], flux[i] * 1e3 / (r.edges[i + 1] - r.edges[i])]
            f.write(",".join(f"{v:.6g}" for v in row) + "\n")


def write_summary(path, r):
    ratio_rate = r.n_data / r.span / r.rate
    lines = [f"Measured energy spectrum against the lead scan, {r.lead:g} cm roof: {r.info['run']}", "=" * 72, "",
             f"Data       : {r.folder}", f"             {r.n_data} tracks with a measured beta in {r.span:.1f} s = "
             f"{r.n_data / r.span * 3600:.0f} /h; median path {r.s_med:.1f} cm; sigma(tof) {mc.to_ps(r.sigma):.0f} ps "
             f"(sqrt 2 x the paddles' median mean-time sigma); {r.nst} layers",
             f"             A_eff {r.area:.0f} cm^2 (area x acceptance of the toy) for E dJ/dE",
             f"Lead scan  : {r.scan}, {len(r.points)} energy points leadscan_t{r.lead:g}_E*.root, "
             f"events built like the data's: bars within {r.window:g} ns of the first bar above the threshold",
             f"Threshold  : data thresholds / muon peak median {r.ratio:.3f}"
             + (f" (paddles and runs {r.ratios.min():.2f}-{r.ratios.max():.2f})" if len(r.ratios) else " (assumed)")
             + f"; simulated muon peak {r.peak:.3f} MeV -> bars > {r.thr:.3f} MeV",
             f"Simulation : {len(r.sim['w'])} tracks above it = {r.rate * 3600:.0f} /h (EXPACS, no building); median "
             f"path {float(np.median(r.sim['s'])):.1f} cm; data / simulation rate = {ratio_rate:.3f} (the plot is "
             "absolute; the table below scales the simulation to the data's tracks)",
             f"             {r.w_top / r.rate:.2%} of the simulated tracks have the muon itself in the top TOF; the "
             "rest are hits of secondaries",
             "Input      : " + (f"EXPACS mu+ mu- through the source plane above the lead roof, zenith < "
                               f"{r.theta_max:.0f} deg, {r.input_range[0]:.2f}-{r.input_range[1]:.0f} MeV: "
                               f"{r.input_total:.5f} /cm2/s (dashed line, primary energy)"
                               if r.input_flux is not None else "no flux in the scan's run trees")]
    if r.nst > 2:
        lines.append("             three layers: between the middle and bottom layers the lab has a 20 x 20 x 4 cm Al block (and from 2026-12-10 the LYSO panel under it), the simulation a 1 cm Al target and a Si/YSO stack; the simulation's bottom bars run along x, the lab's along y (same area)")
    lines += ["", f"{'class (tracks)':34s} {'data':>9s} {'simulation':>11s}" + (f" {'sim. shifted':>13s}"
                                                                                  if r.shifted else "")]
    sh = r.shifted or {}

    def val(c, key):
        return r.n_data if key is None else (r.n_data - c["fast"] - c["back"] if key == "mid" else c[key])

    for name, key in (("all", None), ("beta >= 1 (no energy)", "fast"), ("beta <= 0 (no energy)", "back"),
                      ("0 < beta < 1", "mid"), (f"measured below {r.t2:.0f} MeV (2 sigma)", "low"),
                      ("measured below 10 MeV", "low10")):
        lines.append(f"{name:34s} {int(round(val(r.data_cls, key))):9d} {val(r.sim_cls, key):11.0f}"
                     + (f" {val(sh, key):13.0f}" if sh else ""))
    lines.append(f"{f'true energy at the top below {r.t2:.0f} MeV':34s} {'-':>9s} {r.true_low:11.0f}")
    if sh:
        lines += [f"sim. shifted = the simulated flight times shifted by {mc.to_ps(sh['shift']):+.0f} ps, the shift that "
                  "gives the data's share at beta >= 1", "(a diagnostic of a time offset in the data: applied to "
                  "nothing, not in the plot)"]
    lines += ["", "Threshold check (simulation scaled to the data's tracks):",
              f"  {'bars > x muon peak':20s} {'rate /h':>8s} {'beta>=1':>8s} {'beta<=0':>8s} {f'<{r.t2:.0f} MeV':>8s} "
              f"{'<10 MeV':>8s}"]
    for v in [(r.ratio, r.rate * 3600, r.sim_cls["fast"], r.sim_cls["back"], r.sim_cls["low"],
               r.sim_cls["low10"])] + r.variants:
        lines.append(f"  {v[0]:20.2f} {v[1]:8.0f} {v[2]:8.0f} {v[3]:8.0f} {v[4]:8.0f} {v[5]:8.0f}")
    if r.check_line:
        c = r.check_line
        lines += ["", f"Check run (continuous spectrum, {os.path.basename(r.check)}, same selection): {c[0]} tracks = "
                      f"{c[1]:.0f} /h; scaled: beta>=1 {c[2]:.0f}, beta<=0 {c[3]:.0f}, <{r.t2:.0f} MeV {c[4]:.0f}, "
                      f"<10 MeV {c[5]:.0f}"]
    lines += ["", "Simulation measured like the data: each track's simulated flight time with a Gaussian timing error "
                  f"of {mc.to_ps(r.sigma):.0f} ps", "(bin probabilities, no random draws); no time offset, no "
                  "non-Gaussian tails, no position errors on the path."]
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines[5:22]))


def run(folder, scan, lead):
    """The comparison for one L2 muons folder; returns the plot's path."""
    setup = mc.setup_of(folder)
    sp = os.path.join(folder, ts.SUMS_FILE)
    if os.path.isfile(sp):                 # the tracks added up (several runs: no tracks.root)
        S, info = ts.Sums.load(sp, setup)
        beta = s_cm = None
        data = S.lead_data()
    else:
        tp = mc.need_file(folder, mc.TRACKS_FILE, "tracks.py")
        info = mc.read_info(tp)
        tr = mc.read_tree(tp, "tracks", ["beta", "s_cm"])
        beta, s_cm, data = tr["beta"], tr["s_cm"], None
    cal = os.path.join(folder, tk.MEAN_CALIB)
    calib = mc.read_json(cal if os.path.isfile(cal) else mc.current_path(info["calibrations"][0]))
    r = analyse(folder, setup, info, calib, beta, s_cm, scan, lead, extras=True, data=data)
    if r is None:
        sys.exit(f"ERROR: no track at 0 < beta < 1 in {folder}")
    if r.sim is None:
        sys.exit(f"ERROR: no leadscan_t{lead:g}_E*.root in {scan}, or no mean-time resolutions in the calibration")
    print(f"Data      : {r.n_data} tracks, {r.span:.0f} s, sigma(tof) {mc.to_ps(r.sigma):.0f} ps, thresholds / muon "
          f"peak {r.ratio:.3f}" + ("" if len(r.ratios) else " (no .conf found: 0.5 assumed)"))
    print(f"Simulation: {len(r.points)} energy points, {len(r.sim['w'])} tracks ({r.nst} layers) with bars above "
          f"{r.thr:.3f} MeV within {r.window:g} ns: {r.rate * 3600:.0f} /h")
    out = os.path.join(folder, OUT_DIR)
    ctx = mc.PlotContext(out, f"{info['run']}  ·  setup {setup.name}  ·  {r.span:.1f} s  ·  L2 muons against the "
                              f"lead scan, {lead:g} cm roof ({len(r.points)} energy points, {len(r.sim['w'])} "
                              "simulated tracks)")
    for per_gev, tag in ((False, ""), (True, "_dJdE")):
        plot(ctx, r, "muon_energy_leadscan" + tag,
             f"Muon energy spectrum against the lead scan ({lead:g} cm roof): {mc.short_run(info['run'])}",
             "data as measured (energy from β); the simulation measured the same way, and its input (absolute)",
             per_gev)
    write_csv(os.path.join(out, "muon_energy_leadscan.csv"), r)
    write_summary(os.path.join(out, "leadscan_compare_summary.txt"), r)
    print(f"Saved {', '.join(ctx.made)}, muon_energy_leadscan.csv and leadscan_compare_summary.txt in {out}")
    return ctx.made[0]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", help="L2 muons folder with track_sums.npz (or tracks.root)")
    ap.add_argument("--scan", default=DEFAULT_SCAN, help=f"lead scan folder (default {DEFAULT_SCAN})")
    ap.add_argument("--lead", type=float, default=DEFAULT_LEAD,
                    help=f"roof thickness of the scan, cm (default {DEFAULT_LEAD:g}: the lab's)")
    args = ap.parse_args()
    run(os.path.realpath(args.folder), os.path.realpath(args.scan), args.lead)


if __name__ == "__main__":
    main()
