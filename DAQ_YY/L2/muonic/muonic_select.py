#!/usr/bin/env python3
"""
muonic_select.py  -  muons that stop in the Al block: tracks into the block, the bottom-layer veto, slow muons,
and the LYSO panel at the same time

A negative muon that stops in the Al block under the middle layer is caught by an Al atom and falls to the atom's
ground state within ~1e-13 s, sending out muonic X-rays (Al: K-alpha 347 keV, K-beta 413 keV, L lines ~66 keV);
then it decays (Al: 864 ns) or is captured; a stopped positive muon decays (2.2 us). In this setup such a muon
leaves: hits in the top and middle layers, a straight line through them that enters the block, NO hit in the
bottom layer although the line points into it, a late arrival and a big signal in the middle layer (slow muons
lose more energy), and maybe an X-ray in the LYSO panel 2 cm under the block at the same time.

Method (per run; the runs of --multi taken together):
    tracks    L1's physical hits, each layer's point and the track fit as L2 muons makes them
              (../../common/tracking.py); kept: one particle in the top and in the middle layer (one two-end hit,
              or side-by-side hits merged), neither point beyond its paddle's end (L1's 'outside', > 3 sigma)
    line      the straight line through the top and middle points only (tracks with and without a bottom hit are
              treated alike), with its errors from the points' errors; where it meets the block's top face, its
              path in the block, the LYSO panel and the bottom layer
    accepted  the line meets the bottom layer inside the layer's outer edges (--bottom-sigma 0; more: that many of
              its own errors inside): a muon that kept going would cross the bottom layer
    into      the line has a path in the block; 'outside' (the control sample): no path in the block, and it meets
              the block's top face more than --outside-cm (2 cm) beyond the block's edge
    veto      no hit at all (either end, any paddle) in the bottom layer in the event (L0's 30 ns window): the flag
              'vetoed' (1 = no bottom hit; bottom_hits, n_ab_bottom, n_one_bottom: the hits it counts)
    candidates every accepted track into the block, WITH OR WITHOUT a bottom hit (since 0.4.0, the user's choice
              2026-12-15: a loose selection first, the bottom-layer cut in L3; until 0.3.3 only the vetoed ones).
              The stop test below still compares the tracks with and without a bottom hit
    expected  most vetoed tracks are not stops: each paddle layer misses ~10 % of the muons that cross it (gaps
              between paddles; measured here on the middle layer with top + bottom tracks), and lines near the
              bottom layer's edge often miss it. So the slow tracks (heavy or late) of a sample are compared with
              ALL tracks of the same sample at the same distance to the bottom layer's edge (bins in sigma):
              expected vetoed = sum over the bins of slow tracks x the vetoed share of all tracks there. Stops in
              the block give an excess into the block; the control shows the excess slow-looking tracks have
              anyway (mismeasured or two-particle tracks). Per threshold group (same bottom-layer efficiency).
    late      dt = (t_middle - t_top) - s x <1/beta> / c, relative to the median of its (top paddle, middle paddle)
              pair over all kept tracks with the same calibration (fast muons dominate; pairs with fewer than 20
              tracks: the median of all), later than --late-sigma (2) x the early side's width
              (median - 16th percentile: the timing resolution, mirrored from the fast muons)
    heavy     the middle layer's signal >= --heavy-mip (1.6) x its paddle's muon peak (L1's hmip)
    delayed   hits in each layer from 100 ns to --delayed-us (10 us) after the track, from L0's list of every hit
              (work/events.root, kept by ../../L0/run_l0.py --keep-work; l0.root keeps only the events with two
              layers): a stopped muon decays (mu+ 2.2 us, mu- in Al 0.86 us with 39 %, else captured) and its
              electron often crosses the middle layer right above the block. Two-end hits count (a particle
              crossed the paddle); one-end hits are mostly noise and afterpulses (shown apart). Tracks that went
              through have chance hits (the layer's hit rate x the window, printed) and the decays of muons that
              stopped below the bottom layer
    LYSO      the LYSO events of ../../scripts/pqrs_area.py (the run's LYSO/pqrs/lyso_events.root) on L0's time
              axis (their absolute time minus L0's ttt_origin; an event's time is the earliest trigger stamp of its
              corners, pqrs_area.py 1.5.0, one peak against the paddles); the board-8 time offset is measured with all kept
              tracks (the coincidences come from the tracks through the panel): the peak of t_LYSO - t_middle
              (Gaussian on a flat background); prompt = from the peak - --window-ns (default: 3 sigma, at least
              10 ns) to an end that depends on the event's charge q (0.5.0, the user 2026-12-19): the peak +
              --window-ns for the muons' big pulses, later for small pulses, which cross their corners' trigger
              threshold later (time walk: 20-100 keV arrive ~30-60 ns after a muon's pulse). The end per charge
              bin (5 a decade, 1e4-1e7 ADC x ns) is measured on all runs together with the LYSO events near the
              kept tracks that cross the panel or enter the block: t50 + 3 (t84 - t50) of the bin's events above
              its chance level (its events 0.5-5 us before the tracks; t50, t84: the times by which 50 and 84 % of
              them have arrived), never before the end of a bin of higher charge, at most the
              peak + 150 ns (plot lyso_time_walk; --no-walk: one window for all, as until 0.4.8); delayed = the
              later LYSO events, up to --delayed-us. Chance LYSO events in the prompt window: each run's LYSO rate x
              the window's mean width for chance events (its charge bins weighted by the chance events' charges).
              Only where the LYSO was live: board 8 was busy 85-99 % of the runs until 198 (multi-thread reading
              since run 199), so most stops of those runs cannot have a LYSO event at all. The prompt event keeps
              its signal (lyso_q: the sum of the corners present), each corner's charge (lyso_qP .. lyso_qS: NaN
              for a corner without a pulse or without a charge), corners (lyso_mask, lyso_complete, the OR of
              their flags lyso_flags) and its crystal on the flood map (lyso_crystal, lyso_row, lyso_col, its
              centre in the panel's own frame lyso_xp_cm, lyso_yp_cm, the map it came from lyso_map), for
              ../../L3/muonic_xray.
    in turn   the runs are taken one at a time, so the memory does not grow with every run's LYSO events and hits.
              Each run is read once into a partial file, runNNNNN/L2/muonic/partial.npz: its kept tracks with all
              the numbers above that need no setting, its delayed hits, and only the LYSO events near a track
              (-5.6 .. +15.2 us around it; ~0.02 per track instead of ~1.3 million per run). A partial is made
              again when the run's L0, L1 or LYSO results, its calibration or setup file, the track code
              (../../common/tracking.py), --delayed-us or the partial format change, or with --remake. The runs
              are then read from their partials twice: first for what is measured on all runs at once (each paddle
              pair's median dt per calibration, the early width, the board-8 offset), then for the flags of the
              settings, the LYSO matches, the counts and the fixed-bin histograms. Only the candidates and the
              tracks with a prompt LYSO event are kept to the end (~1.2 MB per 25-min run; ~0.3 MB until 0.3.3,
              which kept only the vetoed ones). The numbers are the same as when every run is held in memory.
No MIP energy or muon energy is put into the data: times, signals and LYSO charges stay as measured (ns, muon
peaks, ADC x ns). The one expectation used is <1/beta> in dt's path term (longer paths of inclined tracks): not
beta = 1 but the median 1/beta of EXPACS sea-level muons through the lab's lead, from the Geant4 lead scan of
../muons/leadscan_compare.py (simulated tracks with hits in the top and middle layers, true flight time / path;
10 cm roof: 1.0012), read at each start (~15 s); --inv-beta sets it by hand.

Usage:
    python3 muonic_select.py --multi 102-107
    python3 muonic_select.py /data/data/jiancheng/DAQ_yy_data/raw/run00105
    python3 muonic_select.py --multi 105-107 --heavy-mip 2 --window-ns 20
Needs each run's L1 (../../L1/run_l1.py) and, for the LYSO part, its PQRS events (../../scripts/pqrs_area.py).
Output (one run: runNNNNN/L2/muonic, or runNNNNN_analysis/L2/muonic; several runs:
<data>/combined/runAAAAA-BBBBB/L2/muonic):
    muonic_summary.txt   the runs, the selection step by step, the middle layer's own inefficiency, slow
                         against all tracks (into the block and the control, per threshold group), the LYSO offset
                         and live share (0.5.1: also for the muons that really cross the panel, each through-going
                         core track counted by its line's chance to cross it; info 'lyso_live_geo'), the delayed
                         hits, the candidates
    candidates.csv       every candidate (accepted track into the block, with or without a bottom hit: column
                         vetoed) with its numbers and LYSO events
    muonic.root          tree 'tracks': the candidates and every track with a prompt LYSO event (--all-rows:
                         every kept track; the memory then grows with the runs again), with the numbers above;
                         tree 'area_rest': the other accepted tracks within the block's area + 10 cm (beside
                         it, no prompt LYSO event; the columns of L3's non-LYSO cuts and, since 0.5.0, the run
                         index 'run'): L3's chance base; 'info' with the counts of all kept tracks, the prompt
                         window (lyso_offset, its 'walk': the end per charge bin and the mean width), the chance
                         LYSO events per kept track and, since 0.5.0, 'run_counts': per run its kept, accepted,
                         into, stop (into without a bottom hit), core, core_live tracks, LYSO events, LYSO time
                         and chance LYSO events per track (read by ../../L3/muonic_xray, also for a subset of runs)
    plots/ (one plot per file):
        no_bottom_fraction    share of tracks without a bottom hit against the distance to the bottom layer's
                              edge: into the block / control, all / heavy or late
        middle_signal         middle-layer signal: into the block with and without a bottom hit, control
        time_of_flight        dt of the same three samples
        candidates_top_view   where the tracks meet the block's top face: every accepted track in the block's
                              area + 10 cm, those with a LYSO event, those without a bottom hit, those with both
        delayed_hits          when the first later hit in the middle or bottom layer came: tracks into the block
                              without a bottom hit, tracks that went through, chance
        lyso_time_offset      t_LYSO - t_middle of the kept tracks, with the fitted peak
        lyso_time_walk        t_LYSO - t_middle against the LYSO event's charge (tracks that cross the panel or
                              enter the block), with the prompt window: its start and its end per charge bin
    (lyso_muon_signal was dropped in 0.4.4, the user 2026-12-16: the muons' LYSO signal is L3 muonic_xray's
    lyso_mip_fit; the old file is deleted)
    and in each run's L2/muonic: partial.npz (see 'in turn'; used again by the next combination of runs)
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import csv
import datetime
import hashlib
import json
import math
import sys
import time
import zipfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, os.pardir, os.pardir, "common")))
import muon_common as mc  # noqa: E402
from muon_common import INK, INK2, MUTED, CATEGORICAL  # noqa: E402
import tracking  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

VERSION = "0.5.1"
LYSO_EVENTS = os.path.join("pqrs", "lyso_events.root")     # in the run's LYSO folder (../../scripts/pqrs_area.py)
PAIR_MIN = 20              # tracks of a (top, middle) paddle pair for its own median of dt
SEARCH_US = 5.0            # board-8 offset: LYSO events within +-5 us of the crossing tracks ...
COARSE_NS = 20.0           # ... in 20 ns bins; the highest bin, then
FINE_HALF_NS = 150.0       # +-150 ns around it in
FINE_NS = 2.0              # 2 ns bins (the sampling), fitted with a Gaussian on a flat background
MIN_WINDOW_NS = 10.0       # prompt window: at least +-10 ns
WALK_MAX_NS = 150.0        # time walk (0.5.0): a small pulse's prompt window ends at most the peak + 150 ns; its end
WALK_PER_DECADE = 5        # is measured in bins of the LYSO event's charge q, 5 a decade ...
WALK_Q_RANGE = (1e4, 1e7)  # ... from 1e4 to 1e7 ADC x ns (a charge outside: the nearest bin) ...
WALK_DT_NS = 2.0           # ... with t_LYSO - t_middle in 2 ns bins ...
WALK_K = 3.0               # ... the end: t50 + 3 (t84 - t50) of the bin's LYSO events above the chance level ...
WALK_MIN_EXCESS = 30       # ... when it has at least 30 of them (else the end of the next higher bin)
CHANCE_NS = (-SEARCH_US * 1e3, -500.0)   # the chance level: LYSO events this long before the track (nothing physical)
LYSO_CORE_CM = 2.0         # the LYSO's live share: tracks whose line crosses the panel 2 cm inside its edges
TOP_VIEW_MARGIN_CM = 10.0  # plot candidates_top_view: the block's area + 10 cm on each side (the user, 2026-12-15)
REST_COLUMNS = ("run", "accepted", "into", "edge_block_cm", "x_block", "y_block", "theta_tm_deg", "tof_tm_ns",
                "s_tm_cm", "poor_time", "bottom_hits")   # tree 'area_rest' (with the top and middle hmip_ columns)
DELAY_MIN_NS = 100.0       # delayed hits: from 100 ns after the track (L0 events last 30 ns) ...
SIGMA_BINS = [-np.inf, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, np.inf]   # distance to the bottom layer's edge (sigma)
SAMPLE_COLORS = {"through": CATEGORICAL[0], "stop": INK, "control": CATEGORICAL[1]}
PARTIAL = "partial.npz"    # each run's partial, in its own L2/muonic folder
PARTIAL_VERSION = 3        # raise when what a partial holds changes: the older partials are then made again
INV_BETA_CACHE = "inv_beta_cache.json"     # in the output folder: <1/beta> from the lead scan, and what it came from
NEAR_COLS = ("t", "q", "complete", "mask", "X", "Y", "crystal", "row", "col", "xp_cm", "yp_cm", "crystal_map",
             "flags", "n_records", "qP", "qQ", "qR", "qS")   # what a partial keeps of the LYSO events near its tracks
LYSO_COLS = ("lyso_n", "lyso_dt_ns", "lyso_q", "lyso_qP", "lyso_qQ", "lyso_qR", "lyso_qS", "lyso_complete",
             "lyso_mask", "lyso_X", "lyso_Y", "lyso_crystal",
             "lyso_row", "lyso_col", "lyso_xp_cm", "lyso_yp_cm", "lyso_map", "lyso_flags", "lyso_n_records",
             "lyso_delayed_n", "lyso_delayed_dt_ns", "lyso_delayed_q", "lyso_live")   # set by match_lyso
VETO_BINS = np.array([0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.5])   # plot no_bottom_fraction (sigma)
MIDDLE_BINS = np.arange(0, 6.01, 0.2)                       # plot middle_signal (muon peaks)
DT_BINS = np.arange(-4.0, 4.01, 0.2)                        # plot time_of_flight (ns)
DELAYED_KEYS = ("stop", "stop_heavy", "stop_late", "through", "control")   # the rows of the delayed-hit table


# ---- geometry ----

def find_objects(setup):
    """The target block (kind "target") and the LYSO panel (kind "detector", named LYSO) of the setup."""
    targets = [o for o in setup.objects if o["kind"] == "target"]
    if len(targets) != 1:
        sys.exit(f"ERROR: setup {setup.name} needs exactly one [[objects]] of kind \"target\" (the Al block); it "
                 f"has {len(targets)}")
    lyso = [o for o in setup.objects if o["kind"] == "detector" and "lyso" in o["name"].lower()]
    return targets[0], (lyso[0] if lyso else None)


def box(obj):
    c, s = np.asarray(obj["centre"], float), np.asarray(obj["size"], float)
    return c - 0.5 * s, c + 0.5 * s


def layer_box(layer):
    """The outer edges (x0, x1, y0, y1) of a layer's paddles."""
    return (min(p.x - 0.5 * p.size_x for p in layer.paddles), max(p.x + 0.5 * p.size_x for p in layer.paddles),
            min(p.y - 0.5 * p.size_y for p in layer.paddles), max(p.y + 0.5 * p.size_y for p in layer.paddles))


class Line:
    """x = xm + bx (z - zm), y = ym + by (z - zm) through the top point (t) and the middle point (m), with the
    errors of a point at any z from the two points' errors."""

    def __init__(self, T, top, mid):
        self.xt, self.yt, self.zt = T[f"x_{top}"], T[f"y_{top}"], T[f"z_{top}"]
        self.xm, self.ym, self.zm = T[f"x_{mid}"], T[f"y_{mid}"], T[f"z_{mid}"]
        self.sxt, self.syt = T[f"sx_{top}"], T[f"sy_{top}"]
        self.sxm, self.sym = T[f"sx_{mid}"], T[f"sy_{mid}"]
        with np.errstate(invalid="ignore", divide="ignore"):
            dz = self.zt - self.zm
            self.bx, self.by = (self.xt - self.xm) / dz, (self.yt - self.ym) / dz
        self.stretch = np.sqrt(1.0 + self.bx ** 2 + self.by ** 2)       # path per cm of height

    def at(self, z):
        """x, y, sigma_x, sigma_y at height z."""
        with np.errstate(invalid="ignore", divide="ignore"):
            w = (z - self.zm) / (self.zt - self.zm)
        x = self.xm + self.bx * (z - self.zm)
        y = self.ym + self.by * (z - self.zm)
        sx = np.sqrt((1 - w) ** 2 * self.sxm ** 2 + w ** 2 * self.sxt ** 2)
        sy = np.sqrt((1 - w) ** 2 * self.sym ** 2 + w ** 2 * self.syt ** 2)
        return x, y, sx, sy

    def path_in(self, lo, hi):
        """Path length (cm) of the line inside the box lo .. hi (corners (x, y, z))."""
        zlo = np.full(len(self.xm), lo[2], dtype=float)
        zhi = np.full(len(self.xm), hi[2], dtype=float)
        for a, b, k in ((self.xm, self.bx, 0), (self.ym, self.by, 1)):
            with np.errstate(invalid="ignore", divide="ignore"):
                z1 = self.zm + (lo[k] - a) / b
                z2 = self.zm + (hi[k] - a) / b
            flat = b == 0
            inside = (a >= lo[k]) & (a <= hi[k])
            zlo = np.maximum(zlo, np.where(flat, np.where(inside, -np.inf, np.inf), np.fmin(z1, z2)))
            zhi = np.minimum(zhi, np.where(flat, np.where(inside, np.inf, -np.inf), np.fmax(z1, z2)))
        with np.errstate(invalid="ignore"):
            return np.where(zhi > zlo, (zhi - zlo) * self.stretch, 0.0)


def edge_distance(x, y, lo, hi):
    """Distance (cm) of (x, y) beyond the edge of the rectangle lo .. hi: negative inside (minus the distance
    to the nearest edge), positive outside (the larger of the x and y overshoots)."""
    cx, cy = 0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])
    return np.maximum(np.abs(x - cx) - 0.5 * (hi[0] - lo[0]), np.abs(y - cy) - 0.5 * (hi[1] - lo[1]))


# ---- reading one run ----

def find_run(path):
    """The run folder of a path (the run folder, one of its level folders, or a file of the run) with its L1."""
    p = os.path.realpath(os.path.expanduser(path))
    run = (mc.run_folder_of(p) if os.path.isdir(p) else None) or (p if os.path.isdir(p) else mc.run_files(p).folder)
    if not mc.done(run, "L1"):
        sys.exit(f"ERROR: no L1 results in {mc.l1_of(run)}: run ../../L1/run_l1.py first")
    return run


def thresholds(info0, setup):
    """The trigger thresholds (ADC) of each layer's channels in the run's .conf, as 'a' or 'a-b'."""
    boards = (info0.get("conf") or {}).get("boards") or {}
    out = {}
    for layer in setup.layers:
        vals = set()
        for p in layer.paddles:
            for chid in p.channels.values():
                th = (boards.get(str(mc.channel_board(chid))) or {}).get("thresholds")
                k = mc.channel_number(chid)
                v = th.get(str(k)) if isinstance(th, dict) else (th[k] if isinstance(th, list) and k < len(th)
                                                                  else None)
                if v is not None:
                    vals.add(int(v))
        out[layer.name] = "?" if not vals else (f"{min(vals)}" if len(vals) == 1 else f"{min(vals)}-{max(vals)}")
    return out


_PICK = False


def read_entries(path, cols, entries):
    """{column: array} of the tree 'events' at the given entry numbers (sorted), read in one pass (RDataFrame)."""
    global _PICK
    if mc.ROOT.IsImplicitMTEnabled():      # rdfentry_ is the tree's entry number only in a one-thread event loop
        sys.exit("ERROR: read_entries needs ROOT's implicit multi-threading off (EnableImplicitMT changes rdfentry_)")
    if not _PICK:
        mc.ROOT.gInterpreter.Declare("""
#include <algorithm>
#include <vector>
namespace muonic_pick {
std::vector<ULong64_t> entries;
void set(const void* p, size_t n) { auto q = static_cast<const ULong64_t*>(p); entries.assign(q, q + n); }
bool has(ULong64_t e) { return std::binary_search(entries.begin(), entries.end(), e); }
}""")
        _PICK = True
    e = np.ascontiguousarray(entries, dtype=np.uint64)
    mc.ROOT.muonic_pick.set(e if len(e) else np.zeros(1, np.uint64), len(e))
    d = mc.ROOT.RDataFrame("events", path).Filter("muonic_pick::has(rdfentry_)").AsNumpy(cols)
    mc.ROOT.muonic_pick.set(np.zeros(1, np.uint64), 0)
    return {k: np.asarray(v) for k, v in d.items()}


def read_lyso(run, origin_ns, t0=None, near=None):
    """The run's LYSO events (pqrs_area.py), on L0's time axis and sorted by time; None if there are none. With t0
    (the tracks' middle-layer times, ns) and near (ns from them): only the events near a track, the ones a partial
    keeps (a multi-thread DAQ run has ~20 million LYSO events, ~10 GB in memory all together); out["n_all"] counts
    them all (0.4.5). A file shrunk by ../../scripts/reduce_run.py (only the LYSO events near TOF events; 0.4.7):
    n_all is the full run's count from its info, and `near` must lie inside the window it kept."""
    path = os.path.join(mc.level_dir(run, "LYSO"), LYSO_EVENTS)
    if not os.path.isfile(path):
        return None
    cols = ["time_ns", "spread_ns", "n_records", "mask", "complete", "s", "X", "Y", "crystal"] + \
        [f"q{r}" for r in "PQRS"] + [f"flags{r}" for r in "PQRS"]
    f = mc.ROOT.TFile.Open(path)
    have = {b.GetName() for b in f.Get("events").GetListOfBranches()}
    f.Close()
    newer = [c for c in ("row", "col", "xp_cm", "yp_cm", "crystal_map") if c in have]   # pqrs_area.py since 2026-12-11
    if "time_t50_ns" not in have:            # pqrs_area.py before 1.5.0: time_ns = mean of the corners' t50
        print(f"  {path}: LYSO event time = mean of the corners' t50 (pqrs_area.py before 1.5.0, two peaks): "
              "rerun ../../scripts/pqrs_area.py for the earliest trigger stamp")
    if t0 is None:
        L = mc.read_tree(path, "events", cols + newer)
        n_all = len(L["time_ns"])
    else:                                    # as make_partial's selection, on the times alone first
        t = mc.read_tree(path, "events", ["time_ns"])["time_ns"] - origin_ns
        n_all = len(t)
        order = np.argsort(t, kind="stable")
        ts = t[order]
        del t
        a = np.searchsorted(ts, t0 + near[0], "left")
        b = np.searchsorted(ts, t0 + near[1], "right")
        del ts
        d = np.zeros(n_all + 1, np.int64)
        np.add.at(d, a, 1)
        np.add.at(d, b, -1)
        L = read_entries(path, cols + newer, np.sort(order[np.cumsum(d)[:-1] > 0]))
        del order, d
    t = L["time_ns"] - origin_ns
    order = np.argsort(t, kind="stable")
    out = {k: np.asarray(v)[order] for k, v in L.items()}
    out["t"] = t[order]
    q = np.stack([out[f"q{r}"] for r in "PQRS"], axis=1)
    has = np.isfinite(q).any(axis=1)
    out["q"] = np.where(has, np.nansum(np.where(np.isfinite(q), q, 0.0), axis=1), np.nan)
    out["flags"] = np.bitwise_or.reduce(np.maximum(np.stack([out[f"flags{r}"] for r in "PQRS"], axis=1), 0), axis=1)
    if len(newer) < 5:                       # an older file: rows and columns from the crystal, no positions
        c = out["crystal"].astype(np.int64)
        out.update(row=np.where(c > 0, (c - 1) // 20 + 1, 0), col=np.where(c > 0, (c - 1) % 20 + 1, 0),
                   xp_cm=np.full(len(c), np.nan), yp_cm=np.full(len(c), np.nan), crystal_map=(c > 0).astype(int))
        print(f"  {path}: no crystal positions (made before 2026-12-11): rerun ../../scripts/pqrs_area.py")
    info = mc.read_info(path)
    busy = info.get("busy_fraction") or {}
    out["busy"] = float(np.mean(list(busy.values()))) if busy else float("nan")
    out["span_s"] = float(info.get("span_s", float("nan")))
    out["path"] = path
    red = info.get("reduction") or {}
    if red:                                  # shrunk: the rate needs the full run's count; nothing near a track lost
        w = red.get("window_ns") or [0.0, 0.0]
        if near is not None and (near[0] < w[0] or near[1] > w[1]):
            sys.exit(f"ERROR: {path} keeps only the LYSO events from {w[0] / 1e3:g} to {w[1] / 1e3:g} us around the "
                     f"TOF events (reduced run), but these settings look at {near[0] / 1e3:g} .. {near[1] / 1e3:g} us")
        n_all = int(red["events_full"])
    out["n_all"] = n_all
    return out


def read_work_hits(run):
    """Every hit of the run, one-layer events included (L0's work/events.root, kept by run_l0.py --keep-work),
    sorted by time; None if the work files were removed."""
    path = os.path.join(mc.l0_of(run), mc.WORK_DIR, mc.EVENTS_FILE)
    if not os.path.isfile(path):
        return None
    H = mc.read_tree(path, "hits", ["event", "layer", "paddle", "kind", "t_ns"])
    order = np.argsort(H["t_ns"], kind="stable")
    out = {k: np.asarray(v)[order] for k, v in H.items()}
    out["path"] = path
    return out


def middle_share(T, setup, top, mid, bot, block):
    """The middle layer's own hit share: tracks with one particle in the top and in the bottom layer whose line
    crosses the middle layer inside the block's footprint (what a layer like the bottom one misses: gaps between
    paddles, thresholds). Returns (tracks, with a middle hit)."""
    zm = [layer.z for layer in setup.layers if layer.name == mid][0]
    ok = np.isfinite(T[f"x_{top}"]) & np.isfinite(T[f"x_{bot}"]) & (T[f"n_groups_{top}"] == 1) & \
        (T[f"n_groups_{bot}"] == 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        w = (zm - T[f"z_{bot}"]) / (T[f"z_{top}"] - T[f"z_{bot}"])
        x = T[f"x_{bot}"] + w * (T[f"x_{top}"] - T[f"x_{bot}"])
        y = T[f"y_{bot}"] + w * (T[f"y_{top}"] - T[f"y_{bot}"])
    lo, hi = box(block)
    with np.errstate(invalid="ignore"):
        inside = ok & (edge_distance(x, y, lo, hi) < 0)
    hit = (T[f"n_ab_{mid}"] + T[f"n_one_{mid}"]) > 0
    return int(inside.sum()), int((inside & hit).sum())


def read_run(run, run_index, top, mid, bot, block, near=None):
    """One run's kept tracks with everything the selection needs (one row per event with a top and a middle
    point), its LYSO events (near: only those within near[0] .. near[1] ns of a track's middle-layer time), every
    hit (if L0 kept them) and its numbers."""
    l0, l1 = mc.l0_of(run), mc.l1_of(run)
    info0 = mc.read_info(os.path.join(l0, mc.L0_FILE))
    info1 = mc.read_info(os.path.join(l1, mc.L1_FILE))
    cal_path = mc.calibration_of(l1, info1)
    calib = mc.read_json(cal_path)
    setup = mc.setup_of(l0)
    T, _ = tracking.run_tracks(l1, setup, calib, run_index)
    hp = os.path.join(l1, mc.L1_FILE)
    E = mc.read_tree(hp, "events", ["event"] + [f"{k}_{nm}" for nm in (top, mid, bot)
                                                for k in ("n_ab", "n_one", "n_groups")])
    H = mc.read_tree(hp, "hits", ["hit", "outside", "flagsA", "flagsB"])
    row = {int(e): k for k, e in enumerate(E["event"])}
    er = np.array([row[int(e)] for e in T["event"]], dtype=np.int64)
    for k, v in E.items():
        if k != "event":
            T[k] = v[er]
    hrow = {int(h): k for k, h in enumerate(H["hit"])}
    for nm in (top, mid):
        idx = np.array([hrow.get(int(h), -1) for h in T[f"hit_{nm}"]], dtype=np.int64)
        ok = idx >= 0
        T[f"outside_{nm}"] = np.where(ok, H["outside"][np.maximum(idx, 0)], 0).astype(np.int32)
        fl = np.where(ok, H["flagsA"][np.maximum(idx, 0)] | H["flagsB"][np.maximum(idx, 0)], 0)
        T[f"saturated_{nm}"] = ((fl & mc.FLAG_SATURATED) != 0).astype(np.int32)
    mid_share = middle_share(T, setup, top, mid, bot, block)
    keep = np.isfinite(T[f"x_{top}"]) & np.isfinite(T[f"x_{mid}"]) & np.isfinite(T[f"t_{top}"]) & \
        np.isfinite(T[f"t_{mid}"])
    T = {k: (v[keep] if isinstance(v, np.ndarray) and len(v) == len(keep) else v) for k, v in T.items()}
    origin_ns = float(info0.get("ttt_origin", 0)) * mc.NS_PER_TICK
    return {"run": run, "index": run_index, "name": os.path.basename(run), "setup": setup, "calibration": cal_path,
            "span_s": float(info0.get("span_ns", float("nan"))) * 1e-9, "thresholds": thresholds(info0, setup),
            "note": str((info0.get("conf") or {}).get("note", "")), "tracks": T, "middle_share": mid_share,
            "lyso": read_lyso(run, origin_ns, None if near is None else T[f"t_{mid}"], near),
            "work": read_work_hits(run)}


# ---- one run's partial ----

def file_id(path):
    """[name, size, mtime_ns] of a file; None if it is missing."""
    try:
        st = os.stat(path)
    except OSError:
        return None
    return [os.path.basename(path), int(st.st_size), int(st.st_mtime_ns)]


def tracking_id():
    """sha1 of ../../common/tracking.py: the track fit the partials hold."""
    with open(os.path.splitext(tracking.__file__)[0] + ".py", "rb") as f:
        return hashlib.sha1(f.read()).hexdigest()


def near_range(args):
    """The LYSO events (ns from the track's middle-layer time) a partial keeps: all the merge can ask for with these
    settings. Measured offset: its peak lies within +-(SEARCH_US + FINE_HALF_NS), the window is <= 3 x
    FINE_HALF_NS wide on each side; given offset (--offset-ns): that offset; --window-ns: that window."""
    if args.offset_ns is None:
        off_lo, off_hi = -SEARCH_US * 1e3 - FINE_HALF_NS, SEARCH_US * 1e3 + FINE_HALF_NS
        w = args.window_ns if args.window_ns is not None else 3.0 * FINE_HALF_NS
    else:
        off_lo = off_hi = float(args.offset_ns)
        w = args.window_ns if args.window_ns is not None else MIN_WINDOW_NS
    return (float(min(-SEARCH_US * 1e3, off_lo - w)),
            float(max(SEARCH_US * 1e3, off_hi + w, off_hi + args.delayed_us * 1e3)))


def partial_path(run):
    return os.path.join(mc.level_of(run, "L2"), "muonic", PARTIAL)


def partial_key(run, args):
    """What a partial is made from; it is made again when any of it changes. Also returns the calibration file and
    the run's setup name."""
    l0, l1 = mc.l0_of(run), mc.l1_of(run)
    info1 = mc.read_info(os.path.join(l1, mc.L1_FILE))
    cal = mc.calibration_of(l1, info1)
    setup = mc.setup_of(l0)
    key = {"partial_version": PARTIAL_VERSION, "tracking": tracking_id(),
           "l0": file_id(os.path.join(l0, mc.L0_FILE)),
           "work": file_id(os.path.join(l0, mc.WORK_DIR, mc.EVENTS_FILE)),
           "l1": file_id(os.path.join(l1, mc.L1_FILE)), "calibration": file_id(cal),
           "lyso": file_id(os.path.join(mc.level_dir(run, "LYSO"), LYSO_EVENTS)),
           "setup": file_id(setup.path), "delayed_us": float(args.delayed_us)}
    return key, cal, setup.name


def read_meta(path):
    """The partial's record (JSON), None if there is no readable partial."""
    if not os.path.isfile(path):
        return None
    try:
        with np.load(path) as Z:
            return json.loads(str(Z["meta"]))
    except (OSError, ValueError, KeyError, EOFError, zipfile.BadZipFile):
        return None


def make_partial(run, path, key, top, mid, bot, block, lyso_obj, args, near):
    """Read one run completely (as before), keep what the merge needs, write it to `path`; returns its record."""
    R = read_run(run, 0, top, mid, bot, block, near)
    derive(R, top, mid, bot, block, lyso_obj)
    match_delayed([R], mid, bot, args)
    T = R["tracks"]
    n = len(T["event"])
    cols = [k for k, v in T.items() if isinstance(v, np.ndarray) and len(v) == n and v.dtype.kind in "biuf"]
    arrays = {f"T.{k}": T[k] for k in cols}
    L = R["lyso"]
    lyso = None
    if L is not None:
        t0 = T[f"t_{mid}"]
        a = np.searchsorted(L["t"], t0 + near[0], "left")
        b = np.searchsorted(L["t"], t0 + near[1], "right")
        d = np.zeros(len(L["t"]) + 1, np.int64)
        np.add.at(d, a, 1)
        np.add.at(d, b, -1)
        keep = np.cumsum(d)[:-1] > 0               # every LYSO event near at least one track, still sorted by time
        arrays.update({f"N.{k}": np.asarray(L[k])[keep] for k in NEAR_COLS})
        lyso = {"busy": L["busy"], "span_s": L["span_s"], "n": int(L.get("n_all", len(L["t"]))),
                "near": int(keep.sum()), "path": L["path"]}
    poor = sorted(nm for nm, v in (mc.read_json(R["calibration"]).get("paddles") or {}).items()
                  if (v or {}).get("timing_poor"))
    meta = {"partial_version": PARTIAL_VERSION, "script": f"muonic_select.py {VERSION}", "created": mc.now_text(),
            "key": key, "name": R["name"], "run": run, "setup": R["setup"].name, "calibration": R["calibration"],
            "span_s": R["span_s"], "thresholds": R["thresholds"], "note": R["note"],
            "middle_share": [int(x) for x in R["middle_share"]], "poor": poor, "lyso": lyso,
            "work": {"path": R["work"]["path"]} if R["work"] is not None else None,
            "chance": R["chance"], "chance_ab": R["chance_ab"], "delayed_us": float(args.delayed_us),
            "near_ns": list(near), "n_tracks": int(n), "columns": cols}
    arrays["meta"] = np.array(json.dumps(meta, default=float))
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = f"{path}.{os.getpid()}.writing"          # own name per process: two at once never mix
    with open(tmp, "wb") as f:
        np.savez_compressed(f, **arrays)
    os.replace(tmp, path)
    return meta


def ensure_partial(run, top, mid, bot, block, lyso_obj, args, near, setup_name=None):
    """The run's partial (path, record, made now?, calibration file), made first if missing or out of date; never
    made for a run of another setup than setup_name (it would get that setup's block and panel)."""
    path = partial_path(run)
    key, cal, run_setup = partial_key(run, args)
    meta = read_meta(path)
    fresh = (meta is not None and not args.remake and meta.get("key") == key
             and meta["near_ns"][0] <= near[0] and meta["near_ns"][1] >= near[1])
    if fresh:
        return path, meta, False, cal
    if setup_name is not None and run_setup != setup_name:
        sys.exit(f"ERROR: {os.path.basename(os.path.normpath(run))} has setup {run_setup}, the first run has "
                 f"{setup_name}: take runs of one setup")
    return path, make_partial(run, path, key, top, mid, bot, block, lyso_obj, args, near), True, cal


# ---- the selection ----

def derive(R, top, mid, bot, block, lyso_obj):
    """The line's numbers and the flags that need no setting, for every track of one run (added to R['tracks']);
    the flags of the settings (accepted, control, heavy) are set by setting_flags."""
    T = R["tracks"]
    setup = R["setup"]
    line = Line(T, top, mid)
    lo, hi = box(block)
    xb, yb, sxb, syb = line.at(hi[2])                     # block's top face
    T["x_block"], T["y_block"], T["sx_block"], T["sy_block"] = xb, yb, sxb, syb
    T["edge_block_cm"] = edge_distance(xb, yb, lo, hi)
    T["path_block_cm"] = line.path_in(lo, hi)
    bot_layer = [layer for layer in setup.layers if layer.name == bot][0]
    x0, x1, y0, y1 = layer_box(bot_layer)
    xz, yz, sxz, syz = line.at(bot_layer.z)
    T["x_bottom"], T["y_bottom"] = xz, yz
    with np.errstate(invalid="ignore", divide="ignore"):
        T["bottom_sigma"] = np.minimum(np.minimum((x1 - xz) / sxz, (xz - x0) / sxz),
                                       np.minimum((y1 - yz) / syz, (yz - y0) / syz))
    if lyso_obj is not None:
        llo, lhi = box(lyso_obj)
        xl, yl, _, _ = line.at(0.5 * (llo[2] + lhi[2]))
        T["x_lyso"], T["y_lyso"] = xl, yl
        d = edge_distance(xl, yl, llo, lhi)
        T["crosses_lyso"] = (d < 0).astype(np.int32)
        T["lyso_core"] = (d < -LYSO_CORE_CM).astype(np.int32)
    else:
        T["x_lyso"] = T["y_lyso"] = np.full(len(xb), np.nan)
        T["crosses_lyso"] = np.zeros(len(xb), np.int32)
        T["lyso_core"] = np.zeros(len(xb), np.int32)
    with np.errstate(invalid="ignore"):
        T["theta_tm_deg"] = np.degrees(np.arctan(np.sqrt(line.bx ** 2 + line.by ** 2)))
        s = (line.zt - line.zm) * line.stretch
        T["s_tm_cm"] = s
        T["tof_tm_ns"] = T[f"t_{mid}"] - T[f"t_{top}"]
        T["dt_tm_ns"] = np.full(len(s), np.nan)   # set in the merge: tof - s x <1/beta> / c (expected_inv_beta)
    T["clean"] = ((T[f"n_groups_{top}"] == 1) & (T[f"n_groups_{mid}"] == 1) & (T[f"outside_{top}"] == 0)
                  & (T[f"outside_{mid}"] == 0)).astype(np.int32)
    T["bottom_hits"] = (T[f"n_ab_{bot}"] + T[f"n_one_{bot}"]).astype(np.int32)
    T["vetoed"] = (T["bottom_hits"] == 0).astype(np.int32)
    T["into"] = (T["path_block_cm"] > 0).astype(np.int32)


def file_sha1(path):
    with open(path, "rb") as f:
        return hashlib.sha1(f.read()).hexdigest()


def expected_inv_beta(args, out=None):
    """<1/beta> for dt's path term and how it was found: --inv-beta, else the weighted median of c x tof / s of the
    Geant4 lead scan's tracks with hits in the top and middle layers (EXPACS sea-level muons through --lead cm of
    lead; bars above half the simulated muon peak, the setup's event window). Not beta = 1 (no known muon value
    in the processing); the threshold changes it by < 1e-4 (0.3 .. 0.7 muon peaks: 1.00123 .. 1.00116).
    Reading the scan takes ~13 s: the result is kept in out/INV_BETA_CACHE with what it came from (the scan files'
    sizes and times, --lead, this code and leadscan_compare.py) and taken from there while all of that is the same."""
    if args.inv_beta is not None:
        return float(args.inv_beta), f"{args.inv_beta:g} (--inv-beta)"
    sys.path.insert(0, os.path.normpath(os.path.join(HERE, os.pardir, "muons")))
    import leadscan_compare as lc
    points, _ = lc.scan_files(args.scan, args.lead) if os.path.isdir(args.scan) else ([], None)
    if not points:
        sys.exit(f"ERROR: no lead scan for {args.lead:g} cm in {args.scan} (leadscan_t{args.lead:g}_E*.root): "
                 "give --scan, or --inv-beta by hand")
    key = {"lead": float(args.lead), "scan": os.path.abspath(args.scan),
           "files": [[os.path.basename(q), os.stat(q).st_size, os.stat(q).st_mtime_ns] for q in points],
           "code": [file_sha1(os.path.abspath(__file__)), file_sha1(lc.__file__)]}
    cache = os.path.join(out, INV_BETA_CACHE) if out else None
    try:
        kept = mc.read_json(cache) if cache and os.path.isfile(cache) else None
    except (OSError, ValueError):
        kept = None
    if kept and kept.get("key") == key:
        return float(kept["value"]), kept["text"]
    peak = lc.sim_peak(lc.read_sim(points, args.lead, "Lead scan, muon peak", lc.PEAK_THR, 30.0, 3))
    sim = lc.read_sim(points, args.lead, "Lead scan, expected 1/beta", 0.5 * peak, 30.0, 3)
    tm = ((sim["layers"] & 3) == 3) & (sim["s"] > 0) & np.isfinite(sim["tof"])
    if not tm.any():
        sys.exit(f"ERROR: no simulated track in the top and middle layers in {args.scan}")
    k = lc.weighted_quantile(mc.C_CM_PER_NS * sim["tof"][tm] / sim["s"][tm], sim["w"][tm], 0.5)
    text = (f"{k:.5f}: median 1/beta of EXPACS muons through {args.lead:g} cm lead (Geant4 lead scan "
            f"{args.scan}, {int(tm.sum())} tracks in the top and middle layers)")
    if cache:
        mc.write_json(cache + ".tmp", {"key": key, "value": float(k), "text": text})
        os.replace(cache + ".tmp", cache)
    return k, text


def flight_dt(tof, s, inv_beta):
    """dt = tof - s x <1/beta> / c (ns): the flight time beyond what a typical muon of the expected flux needs."""
    return tof - s * inv_beta / mc.C_CM_PER_NS


def setting_flags(T, mid, args):
    """The flags that follow from the settings: accepted, control, heavy."""
    T["accepted"] = (T["clean"].astype(bool) & (T["bottom_sigma"] >= args.bottom_sigma)).astype(np.int32)
    T["control"] = ((T["path_block_cm"] <= 0) & (T["edge_block_cm"] > args.outside_cm)).astype(np.int32)
    T["heavy"] = (T[f"hmip_{mid}"] >= args.heavy_mip).astype(np.int32)


def by_pair(key, med, glob_med):
    """The median of each track's (top, middle) pair (the group's median where the pair has too few tracks), and
    whether the pair had its own."""
    u, inv = np.unique(key, return_inverse=True)
    ref = np.array([med.get(int(k), glob_med) for k in u], dtype=float)[inv]
    own = np.array([int(k) in med for k in u], dtype=np.int32)[inv]
    return ref, own


def pair_medians(groups):
    """For each calibration group (runs with the same calibration file): the median dt of all its clean tracks and
    of each (top, middle) paddle pair with at least PAIR_MIN of them."""
    out = {}
    for gk, g in groups.items():
        dt = np.concatenate(g["dt"]) if g["dt"] else np.zeros(0)
        pair = np.concatenate(g["pair"]) if g["pair"] else np.zeros(0, np.int64)
        ok = np.isfinite(dt)
        glob_med = float(np.median(dt[ok])) if ok.any() else 0.0
        med = {}
        for p in np.unique(pair[ok]):
            m = ok & (pair == p)
            if m.sum() >= PAIR_MIN:
                med[int(p)] = float(np.median(dt[m]))
        out[gk] = (glob_med, med)
    return out


def early_width(groups, medians, poor_idx):
    """The early side's width of dt_rel (median - 16th percentile) of the clean tracks of all runs, without the
    paddles of poor timing."""
    widths = []
    for gk, g in groups.items():
        glob_med, med = medians[gk]
        for dt, pair in zip(g["dt"], g["pair"]):
            ref, _ = by_pair(pair, med, glob_med)
            poor = np.isin(pair // 1000, poor_idx) | np.isin(pair % 1000, poor_idx)
            widths.append((dt - ref)[~poor])
    allrel = np.concatenate(widths) if widths else np.zeros(0)
    allrel = allrel[np.isfinite(allrel)]
    return float(np.median(allrel) - np.percentile(allrel, 16)) if len(allrel) > 20 else float("nan")


def centre_run(T, top, mid, glob_med, med, poor_idx, sigma, args):
    """dt relative to its paddle pair's median, the poor-timing flag and 'late' for one run's tracks."""
    T["poor_time"] = (np.isin(T[f"paddle_{top}"], poor_idx) | np.isin(T[f"paddle_{mid}"], poor_idx)).astype(np.int32)
    ref, own = by_pair(T[f"paddle_{top}"] * 1000 + T[f"paddle_{mid}"], med, glob_med)
    T["dt_rel_ns"] = T["dt_tm_ns"] - ref
    T["pair_median"] = own
    with np.errstate(invalid="ignore"):
        T["late"] = ((T["dt_rel_ns"] > args.late_sigma * sigma) & (T["poor_time"] == 0)).astype(np.int32)


# ---- the LYSO panel ----

def norm_cdf(z):
    from scipy.stats import norm
    return float(norm.cdf(z))


def gauss_flat(x, a, mu, sig, c):
    return a * np.exp(-0.5 * ((x - mu) / sig) ** 2) + c


def fit_gauss_flat(x, a, b, mu0, sig0):
    """Unbinned (Poisson) likelihood fit of the differences x in [a, b]: a fraction f in a Gaussian (mu, sig),
    the rest flat; few pairs per bin, so no least squares. Returns (mu, sig, f) and their covariance (numerical
    second derivatives of -ln L)."""
    from scipy.optimize import minimize
    from scipy.stats import norm

    def nll(q):
        mu, sig, f = q
        if not (a < mu < b and 0.2 < sig < b - a and 0.0 < f < 1.0):
            return 1e30
        z = norm.cdf((b - mu) / sig) - norm.cdf((a - mu) / sig)
        pdf = f * norm.pdf(x, mu, sig) / z + (1.0 - f) / (b - a)
        return -float(np.sum(np.log(pdf)))
    best = min((minimize(nll, [mu0, sig0 * s, f0], method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-6,
                                                                                  "maxiter": 4000})
                for s in (0.5, 1.0, 2.0) for f0 in (0.3, 0.6)), key=lambda r: r.fun)
    q = best.x
    h = np.array([max(1e-3, 1e-3 * abs(v)) for v in q])
    H = np.zeros((3, 3))
    for i in range(3):
        for j in range(3):
            ei, ej = np.eye(3)[i] * h[i], np.eye(3)[j] * h[j]
            H[i, j] = (nll(q + ei + ej) - nll(q + ei - ej) - nll(q - ei + ej) + nll(q - ei - ej)) / (4 * h[i] * h[j])
    return q, np.linalg.inv(H)


def lyso_offset(d, n_tracks, args):
    """The board-8 offset: from d = t_LYSO - t_middle of all kept tracks (the coincidences come from the tracks
    through the panel; the line's error blurs its edges by 2-4 cm). Returns a dict with the offset, its sigma, the
    window and the differences (coarse and fine)."""
    res = {"tracks": n_tracks, "diffs": d, "found": False}
    if args.offset_ns is not None:
        res.update(found=True, offset=args.offset_ns, sigma=float("nan"), given=True)
    elif len(d) >= 5:
        bins = np.arange(-SEARCH_US * 1e3, SEARCH_US * 1e3 + COARSE_NS, COARSE_NS)
        h, e = np.histogram(d, bins)
        k = int(np.argmax(h))
        if h[k] >= 5 and h[k] >= 5 * max(np.median(h), 1.0 / len(h)):
            peak = 0.5 * (e[k] + e[k + 1])
            fb = np.arange(peak - FINE_HALF_NS, peak + FINE_HALF_NS + FINE_NS, FINE_NS)
            hf, ef = np.histogram(d, fb)
            m = d[np.abs(d - peak) < 50]
            mu0 = float(np.median(m))
            sig0 = max(1.4826 * float(np.median(np.abs(m - mu0))), 1.0)
            try:
                a, b = float(ef[0]), float(ef[-1])
                x = d[(d >= a) & (d < b)]
                (mu, sig, f), cov = fit_gauss_flat(x, a, b, mu0, sig0)
                if not (np.all(np.isfinite(cov)) and cov[0, 0] > 0 and sig < FINE_HALF_NS):
                    raise RuntimeError("fit outside the range")
                z = norm_cdf((b - mu) / sig) - norm_cdf((a - mu) / sig)
                res.update(found=True, offset=float(mu), sigma=float(sig), offset_err=float(np.sqrt(cov[0, 0])),
                           sigma_err=float(np.sqrt(cov[1, 1])) if cov[1, 1] > 0 else float("nan"),
                           amp=len(x) * f * FINE_NS / (z * np.sqrt(2 * np.pi) * sig),
                           flat=len(x) * (1 - f) * FINE_NS / (b - a), n_signal=len(x) * f, fit=True)
            except (RuntimeError, ValueError, np.linalg.LinAlgError):
                res.update(found=True, offset=mu0, sigma=sig0, offset_err=float("nan"), fit=False)
            res.update(fine_counts=hf, fine_edges=ef)
    if res["found"]:
        w = args.window_ns if args.window_ns is not None else \
            max(3.0 * res["sigma"] if np.isfinite(res["sigma"]) else 0.0, MIN_WINDOW_NS)
        res["window"] = (res["offset"] - w, res["offset"] + w)
    return res


def q_bins():
    """The charge bins of the time walk (ADC x ns): WALK_PER_DECADE a decade over WALK_Q_RANGE."""
    n = int(round(WALK_PER_DECADE * math.log10(WALK_Q_RANGE[1] / WALK_Q_RANGE[0])))
    return np.logspace(math.log10(WALK_Q_RANGE[0]), math.log10(WALK_Q_RANGE[1]), n + 1)


def q_bin(q, edges):
    """Each charge's bin of q_bins (a charge outside the range: the nearest bin); -1 for none (NaN or <= 0)."""
    q = np.asarray(q, dtype=float)
    with np.errstate(invalid="ignore"):
        ok = np.isfinite(q) & (q > 0)
    b = np.clip(np.searchsorted(edges, np.where(ok, q, 1.0), "right") - 1, 0, len(edges) - 2)
    return np.where(ok, b, -1)


def cum_time(te, cs, f):
    """The time at which a cumulative share cs (at the bin upper edges te[1:]) first reaches f, linear in the bin."""
    i = int(np.argmax(cs >= f))
    c0 = cs[i - 1] if i else 0.0
    return float(te[i] + (f - c0) / (cs[i] - c0) * (te[i + 1] - te[i])) if cs[i] > c0 else float(te[i + 1])


def walk_window(off, d, q, sample, n_sample, args):
    """The prompt window's end for small LYSO pulses (0.5.0): a small pulse crosses its corners' trigger threshold
    later (time walk: 20-100 keV ~30-60 ns after a muon's pulse), so a window made for the muons' big pulses misses
    them. Measured with the LYSO events within +-SEARCH_US of the kept tracks whose line crosses the panel or enters
    the block (d: t_LYSO - t_middle, q: the event's charge, sample: those tracks' pairs): in each charge bin (q_bins)
    the pairs from the window's start to the peak + WALK_MAX_NS in WALK_DT_NS bins minus the bin's chance level
    (its pairs CHANCE_NS before the tracks); the end is t50 + WALK_K (t84 - t50) of the rest, t50 and t84 the
    times by which 50 and 84 % of it has arrived (bins with at least WALK_MIN_EXCESS of them; a Gaussian's 99.9 %
    point; the 99 % point itself is not measurable: 1 % is a few events, less than the chance level's noise over
    150 ns plus a few real delayed events), never before the big-pulse window's end or before the end of a bin of
    higher charge (which also fills the bins with too few), at most the peak + WALK_MAX_NS. The window's mean width
    for chance LYSO events weighs each bin by its share of all kept tracks' pairs before the tracks (a charge
    without a value: the big-pulse window). Sets off['walk'] (for the info) and the arrays of plot lyso_time_walk."""
    if not off["found"]:
        return
    lo, hi = off["window"]
    if args.no_walk:
        off["walk"] = {"off": True, "mean_width_ns": float(hi - lo)}
        return
    top = off["offset"] + WALK_MAX_NS
    qe = q_bins()
    nb = len(qe) - 1
    b = q_bin(q, qe)
    te = np.arange(lo, top + 0.5 * WALK_DT_NS, WALK_DT_NS)
    neg = (d >= CHANCE_NS[0]) & (d < CHANCE_NS[1])
    span = CHANCE_NS[1] - CHANCE_NS[0]
    edge, measured, excess, t50, t84 = np.full(nb, np.nan), [None] * nb, np.zeros(nb), [None] * nb, [None] * nb
    for k in range(nb):
        m = sample & (b == k)
        counts = np.histogram(d[m], te)[0].astype(float)
        flat = (m & neg).sum() / span * np.diff(te)          # chance pairs expected in each dt bin
        ex = counts - flat
        excess[k] = ex.sum()
        if excess[k] >= WALK_MIN_EXCESS:
            cs = np.cumsum(ex) / excess[k]
            t50[k], t84[k] = cum_time(te, cs, 0.5), cum_time(te, cs, 0.84)
            measured[k] = round(t50[k] + WALK_K * (t84[k] - t50[k]), 1)
    cur = hi                       # from the highest charge down: never earlier than a bin of higher charge
    for k in range(nb - 1, -1, -1):
        if measured[k] is not None:
            cur = max(cur, measured[k])
        edge[k] = min(cur, top)
    share = np.bincount(b[neg] + 1, minlength=nb + 1) / max(int(neg.sum()), 1)   # [no charge, bin 0, bin 1, ...]
    mean_width = float(share[0] * (hi - lo) + np.sum(share[1:] * (edge - lo))) if neg.any() else float(hi - lo)
    off["walk"] = {"q_edges_adcns": [float(x) for x in qe], "hi_ns": [float(x) for x in edge],
                   "measured_ns": measured, "n_excess": [int(round(x)) for x in excess],
                   "t50_ns": [None if x is None else round(x, 1) for x in t50],
                   "t84_ns": [None if x is None else round(x, 1) for x in t84],
                   "k": WALK_K, "max_ns": WALK_MAX_NS, "min_excess": WALK_MIN_EXCESS,
                   "mean_width_ns": mean_width, "tracks": int(n_sample), "pairs": int(sample.sum())}
    fq = np.logspace(math.log10(WALK_Q_RANGE[0]), math.log10(WALK_Q_RANGE[1]), 61)   # plot lyso_time_walk
    ft = np.arange(lo - 20.0, top + 0.5 * WALK_DT_NS, WALK_DT_NS)
    off["walk_h2"] = np.histogram2d(q[sample], d[sample], [fq, ft])[0]
    off["walk_qe"], off["walk_te"] = fq, ft


def walk_edge(off, q):
    """The prompt window's end (ns) for LYSO events of charge q (array): their charge bin's (walk_window); the
    big-pulse window's for a charge without a value and with --no-walk."""
    hi = off["window"][1]
    W = off.get("walk") or {}
    if not W or W.get("off"):
        return np.full(len(q), hi)
    b = q_bin(q, np.asarray(W["q_edges_adcns"]))
    return np.where(b >= 0, np.asarray(W["hi_ns"])[np.maximum(b, 0)], hi)


def live_geo(R, T, top, mid, lyso_obj):
    """The LYSO's live share for muons that really cross it (0.5.1, 2026-12-19): the kept tracks whose line crosses
    the panel LYSO_CORE_CM inside its edges and that went through (a bottom hit), with a prompt LYSO event, against
    the sum of each one's chance that the muon crossed the panel (the line's point at the panel's centre plane, Gaussian
    with the line's errors from the top and middle points). core_live / core also counts the lines that miss the
    panel: their extrapolation error (sigma ~1.8 cm in x, ~4.4 cm in y at the panel) loses ~30 % of them (runs
    200-238: the share with a LYSO event follows that chance from the centre to beyond the edge). Sets R's
    core_thru, core_thru_live and core_thru_pgeo."""
    R["core_thru"] = R["core_thru_live"] = 0
    R["core_thru_pgeo"] = 0.0
    if R["lyso"] is None or lyso_obj is None:
        return
    thru = (T["clean"] == 1) & (T["lyso_core"] == 1) & (T["vetoed"] == 0)
    if not thru.any():
        return
    from scipy.special import ndtr
    sub = {f"{c}_{nm}": T[f"{c}_{nm}"][thru] for nm in (top, mid) for c in ("x", "y", "z", "sx", "sy")}
    llo, lhi = box(lyso_obj)
    x, y, sx, sy = Line(sub, top, mid).at(0.5 * (llo[2] + lhi[2]))
    with np.errstate(invalid="ignore", divide="ignore"):
        p = (ndtr((lhi[0] - x) / sx) - ndtr((llo[0] - x) / sx)) * (ndtr((lhi[1] - y) / sy) - ndtr((llo[1] - y) / sy))
    R["core_thru"], R["core_thru_live"] = int(thru.sum()), int((thru & (T["lyso_n"] > 0)).sum())
    R["core_thru_pgeo"] = float(np.nansum(p))


def match_lyso(T, L, mid, off, args):
    """The prompt and the delayed LYSO events of every kept track of one run (columns added to the tracks): prompt from
    the window's start to each event's own end (walk_edge, 0.5.0), delayed the later ones up to --delayed-us; L: the
    run's LYSO events near its tracks (the partial's), sorted by time, or None."""
    n = len(T["event"])
    cols = {"lyso_n": np.zeros(n, np.int32), "lyso_dt_ns": np.full(n, np.nan), "lyso_q": np.full(n, np.nan),
            "lyso_complete": np.zeros(n, np.int32), "lyso_mask": np.zeros(n, np.int32),
            "lyso_X": np.full(n, np.nan), "lyso_Y": np.full(n, np.nan), "lyso_crystal": np.zeros(n, np.int32),
            "lyso_row": np.zeros(n, np.int32), "lyso_col": np.zeros(n, np.int32),
            "lyso_xp_cm": np.full(n, np.nan), "lyso_yp_cm": np.full(n, np.nan), "lyso_map": np.zeros(n, np.int32),
            "lyso_flags": np.zeros(n, np.int32), "lyso_n_records": np.zeros(n, np.int32),
            "lyso_delayed_n": np.zeros(n, np.int32), "lyso_delayed_dt_ns": np.full(n, np.nan),
            "lyso_delayed_q": np.full(n, np.nan), "lyso_live": np.full(n, -1, np.int32)}
    cols.update({f"lyso_q{c}": np.full(n, np.nan) for c in "PQRS"})
    if L is not None and off["found"]:
        t0 = T[f"t_{mid}"]
        lo, hi = off["window"]
        edge = walk_edge(off, L["q"])          # each LYSO event's own end of the prompt window (0.5.0: time walk)
        a = np.searchsorted(L["t"], t0 + lo, "left")
        d1 = np.searchsorted(L["t"], t0 + off["offset"] + args.delayed_us * 1e3, "right")
        for r in np.where(d1 > a)[0]:          # prompt: start <= dt <= its end; delayed: the later ones
            j = np.arange(a[r], d1[r])
            dt = L["t"][j] - t0[r]
            p = dt <= edge[j]
            late = j[~p]
            cols["lyso_delayed_n"][r] = len(late)
            if len(late):                      # the first later LYSO event (L is sorted by time)
                cols["lyso_delayed_dt_ns"][r] = L["t"][late[0]] - t0[r]
                cols["lyso_delayed_q"][r] = L["q"][late[0]]
            cols["lyso_n"][r] = int(p.sum())
            if not p.any():
                continue
            k = int(j[p][np.argmin(np.abs(dt[p] - off["offset"]))])
            cols["lyso_dt_ns"][r] = L["t"][k] - t0[r]
            cols["lyso_q"][r] = L["q"][k]
            cols["lyso_complete"][r] = L["complete"][k]
            cols["lyso_mask"][r] = L["mask"][k]
            cols["lyso_X"][r], cols["lyso_Y"][r] = L["X"][k], L["Y"][k]
            cols["lyso_crystal"][r] = L["crystal"][k]
            for c, key in (("lyso_row", "row"), ("lyso_col", "col"), ("lyso_xp_cm", "xp_cm"),
                           ("lyso_yp_cm", "yp_cm"), ("lyso_map", "crystal_map"), ("lyso_flags", "flags"),
                           ("lyso_n_records", "n_records"), ("lyso_qP", "qP"), ("lyso_qQ", "qQ"),
                           ("lyso_qR", "qR"), ("lyso_qS", "qS")):
                cols[c][r] = L[key][k]
    T.update(cols)


def match_delayed(runs, mid, bot, args):
    """Hits in each layer from DELAY_MIN_NS to --delayed-us after every kept track (L0's work hits, one-layer
    events included): the decay electron (or the capture's gammas and neutrons) of a muon that stopped. Counted
    apart: two-end hits (dly_ab_<layer>: a particle crossed the paddle) and every hit (dly_<layer>: one-end hits
    are mostly noise and afterpulses); the first two-end hit in the middle or bottom layer; and each run's chance
    of such hits (the layer's hit rate x the window)."""
    window_ns = args.delayed_us * 1e3 - DELAY_MIN_NS
    for R in runs:
        T = R["tracks"]
        n = len(T["event"])
        layers = R["setup"].layers
        cols = {f"dly_{layer.name}": np.full(n, -1, np.int32) for layer in layers}
        cols.update({f"dly_ab_{layer.name}": np.full(n, -1, np.int32) for layer in layers})
        cols.update({"dly_first_ns": np.full(n, np.nan), "dly_first_layer": np.full(n, -1, np.int32),
                     "dly_first_paddle": np.full(n, -1, np.int32), "dly_first_paddles": np.zeros(n, np.int32)})
        W = R["work"]
        R["chance"], R["chance_ab"] = {}, {}
        if W is not None:
            t0 = T[f"t_{mid}"]
            a = np.searchsorted(W["t_ns"], t0 + DELAY_MIN_NS, "left")
            b = np.searchsorted(W["t_ns"], t0 + args.delayed_us * 1e3, "right")
            ab = W["kind"] == mc.HIT_AB
            for layer in layers:
                inl = W["layer"] == layer.index
                c = np.concatenate([[0], np.cumsum(inl)])
                cols[f"dly_{layer.name}"] = (c[b] - c[a]).astype(np.int32)
                R["chance"][layer.name] = (c[-1] / max(R["span_s"], 1e-9)) * window_ns * 1e-9
                c = np.concatenate([[0], np.cumsum(inl & ab)])
                cols[f"dly_ab_{layer.name}"] = (c[b] - c[a]).astype(np.int32)
                R["chance_ab"][layer.name] = (c[-1] / max(R["span_s"], 1e-9)) * window_ns * 1e-9
            idx = {layer.name: layer.index for layer in layers}
            want = ab & np.isin(W["layer"], [idx[mid], idx[bot]])
            for r in np.where((cols[f"dly_ab_{mid}"] > 0) | (cols[f"dly_ab_{bot}"] > 0))[0]:
                js = np.arange(a[r], b[r])[want[a[r]:b[r]]]
                j = js[0]
                cols["dly_first_ns"][r] = W["t_ns"][j] - t0[r]
                cols["dly_first_layer"][r] = W["layer"][j]
                cols["dly_first_paddle"][r] = W["paddle"][j]
                # two-end hits within 10 ns of the first, in the middle or bottom layer: one particle across paddles
                cols["dly_first_paddles"][r] = int(np.sum(np.abs(W["t_ns"][js] - W["t_ns"][j]) < 10.0))
        T.update(cols)


# ---- counting ----

def subsets(args):
    """The slow-track subsets of the stop test: (label, flag function)."""
    return ((f"heavy (>= {args.heavy_mip:g} peaks)", lambda T: T["heavy"] == 1),
            (f"late (> {args.late_sigma:g} sigma)", lambda T: T["late"] == 1),
            ("heavy and late", lambda T: (T["heavy"] == 1) & (T["late"] == 1)),
            ("heavy or late", lambda T: (T["heavy"] == 1) | (T["late"] == 1)),
            ("neither", lambda T: (T["heavy"] == 0) & (T["late"] == 0)))


def self_matched(g, label):
    """Vetoed tracks expected among the subset `label` of a sample if they lost their bottom hit as often as all of
    the sample's tracks at the same distance to the bottom layer's edge (bins of SIGMA_BINS; geometry and the
    bottom layer's inefficiency cancel), from the sample's sums g. Returns (tracks, observed, expected, error of
    expected)."""
    n_bin_sub, n_sub, o_sub = g["sub"][label]
    exp = var = 0.0
    for j in range(len(SIGMA_BINS) - 1):
        n_s = int(n_bin_sub[j])
        if n_s == 0:
            continue
        n_a = int(g["n_bin"][j])
        if n_a < 10:                                   # too few tracks here: the sample's overall share
            n_a, v_a = g["n_tot"], g["v_tot"]
        else:
            v_a = int(g["v_bin"][j])
        f = float(v_a) / n_a
        exp += n_s * f
        var += n_s ** 2 * f * (1 - f) / n_a
    return int(n_sub), int(o_sub), exp, math.sqrt(var)


def threshold_name(R, top, mid, bot):
    th = R["thresholds"]
    return f"{th[top]}/{th[mid]}/{th[bot]}"


def threshold_groups(runs, top, mid, bot):
    """Runs with the same trigger thresholds (their bottom layers are equally efficient), the biggest first."""
    groups = {}
    for R in runs:
        groups.setdefault(threshold_name(R, top, mid, bot), []).append(R)
    return sorted(groups.items(), key=lambda kv: -sum(R["n_rows"] for R in kv[1]))


def subset(T, mask):
    return {k: v[mask] for k, v in T.items() if isinstance(v, np.ndarray) and len(v) == len(mask)}


def poisson_sig(obs, exp, err):
    """Significance of obs above exp (+- err): (obs - exp) / sqrt(exp + err^2)."""
    d = exp + err ** 2
    return (obs - exp) / math.sqrt(d) if d > 0 else float("nan")


class Sums:
    """What the summary and the plots need from ALL kept tracks, added run by run: counts (per run, per threshold
    group and sample for the stop test) and fixed-bin histograms. Rows are kept only for the candidates (into the
    block, with or without a bottom hit) and the tracks with a prompt LYSO event (all rows with --all-rows)."""

    def __init__(self, top, mid, bot, args):
        self.top, self.mid, self.bot, self.args = top, mid, bot, args
        self.groups = {}             # threshold group -> sample ('into', 'cont') -> sums for self_matched
        self.veto = {}               # threshold group -> set -> [tracks per bin, vetoed per bin, tracks]
        self.shape = {}              # (column, sample) -> [counts, values, below the bins, above]
        self.area_x, self.area_y, self.area_set = [], [], []     # plot candidates_top_view
        self.rest = []               # tree 'area_rest': the area's accepted tracks the rows leave out (L3's chance base)
        self.delayed_bins = np.logspace(np.log10(DELAY_MIN_NS), np.log10(args.delayed_us * 1e3), 11)
        self.thr_n, self.thr_hist = 0, np.zeros(len(self.delayed_bins) - 1, np.int64)
        self.dly = {k: {"n": 0, "mid": 0, "bot": 0, "any": 0} for k in DELAYED_KEYS}
        self.core = self.core_live = self.poor_clean = 0
        self.thru, self.thru_live, self.thru_pgeo = 0, 0, 0.0   # live_geo (0.5.1)
        self.rows = []

    def add(self, R, T):
        """One run's tracks (all flags and LYSO matches set): add them up and keep the rows needed later."""
        top, mid, bot, args = self.top, self.mid, self.bot, self.args
        acc = T["accepted"] == 1
        into, ctl, vet = T["into"] == 1, T["control"] == 1, T["vetoed"] == 1
        clean = T["clean"] == 1
        R["counts"] = {"rows": int(len(T["event"])), "clean": int(clean.sum()), "accepted": int(acc.sum()),
                       "into": int((acc & into).sum()), "into_vetoed": int((acc & into & vet).sum()),
                       "control": int((acc & ctl).sum()), "control_vetoed": int((acc & ctl & vet).sum())}
        self.poor_clean += int(((T["poor_time"] == 1) & clean).sum())
        core = clean & (T["lyso_core"] == 1)
        R["core"] = R["core_live"] = 0
        if R["lyso"] is not None:                   # the live share: only runs with LYSO events
            R["core"], R["core_live"] = int(core.sum()), int((core & (T["lyso_n"] > 0)).sum())
            self.core += R["core"]
            self.core_live += R["core_live"]
        self.thru, self.thru_live = self.thru + R.get("core_thru", 0), self.thru_live + R.get("core_thru_live", 0)
        self.thru_pgeo += R.get("core_thru_pgeo", 0.0)
        # the stop test: per threshold group and sample, tracks per bin of distance to the bottom layer's edge
        gname = threshold_name(R, top, mid, bot)
        nb = len(SIGMA_BINS) - 1
        G = self.groups.setdefault(gname, {s: {"n_tot": 0, "v_tot": 0, "n_bin": np.zeros(nb, np.int64),
                                               "v_bin": np.zeros(nb, np.int64), "sub": {}} for s in ("into", "cont")})
        for s, m in (("into", acc & into), ("cont", acc & ctl)):
            g = G[s]
            k, v = T["bottom_sigma"][m], vet[m]
            idx = np.searchsorted(np.asarray(SIGMA_BINS), k, side="right") - 1
            ok = (idx >= 0) & (idx < nb)
            g["n_tot"] += int(m.sum())
            g["v_tot"] += int(v.sum())
            g["n_bin"] += np.bincount(idx[ok], minlength=nb)
            g["v_bin"] += np.bincount(idx[ok & v], minlength=nb)
            for lab, fn in subsets(args):
                sub = fn(T)[m]
                c = g["sub"].setdefault(lab, [np.zeros(nb, np.int64), 0, 0])
                c[0] += np.bincount(idx[ok & sub], minlength=nb)
                c[1] += int(sub.sum())
                c[2] += int((sub & v).sum())
        # plot no_bottom_fraction (each threshold group; the biggest is drawn)
        slow = (T["heavy"] == 1) | (T["late"] == 1)
        V = self.veto.setdefault(gname, {})
        for key, m, dx in (("into_all", acc & into, -0.06), ("into_slow", acc & into & slow, -0.02),
                           ("control_all", acc & ctl, 0.02), ("control_slow", acc & ctl & slow, 0.06)):
            x = T["bottom_sigma"][m] + dx
            c = V.setdefault(key, [np.zeros(len(VETO_BINS) - 1, np.int64), np.zeros(len(VETO_BINS) - 1, np.int64), 0])
            c[0] += np.histogram(x, VETO_BINS + dx)[0]
            c[1] += np.histogram(x[vet[m]], VETO_BINS + dx)[0]
            c[2] += int(m.sum())
        # plots middle_signal and time_of_flight
        masks = sample_masks(T)
        for key, bins in ((f"hmip_{mid}", MIDDLE_BINS), ("dt_rel_ns", DT_BINS)):
            for s in ("through", "control", "stop"):
                v = T[key][masks[s]]
                v = v[np.isfinite(v)]
                c = self.shape.setdefault((key, s), [np.zeros(len(bins) - 1, np.int64), 0, 0, 0])
                c[0] += np.histogram(v, bins)[0]
                c[1] += len(v)
                c[2] += int((v < bins[0]).sum())
                c[3] += int((v >= bins[-1]).sum())
        # plot candidates_top_view: every accepted track in the block's area + TOP_VIEW_MARGIN_CM, with two bits
        # (1: no bottom hit; 2: a prompt LYSO event)
        area = acc & (T["edge_block_cm"] <= TOP_VIEW_MARGIN_CM)
        self.area_x.append(T["x_block"][area].astype(np.float32))
        self.area_y.append(T["y_block"][area].astype(np.float32))
        self.area_set.append((vet.astype(np.int8) | 2 * (T["lyso_n"] > 0).astype(np.int8))[area])
        # delayed hits: plot delayed_hits (tracks that went through) and the table
        have = T[f"dly_{mid}"] >= 0
        thr = masks["through"] & have
        self.thr_n += int(thr.sum())
        self.thr_hist += np.histogram(T["dly_first_ns"][thr & np.isfinite(T["dly_first_ns"])], self.delayed_bins)[0]
        stop = masks["stop"]
        R["dly_n"] = {}
        for key, m in (("stop", stop), ("stop_heavy", stop & (T["heavy"] == 1)), ("stop_late", stop & (T["late"] == 1)),
                       ("through", masks["through"]), ("control", masks["control"])):
            m = m & have
            D = self.dly[key]
            R["dly_n"][key] = int(m.sum())
            D["n"] += int(m.sum())
            D["mid"] += int((T[f"dly_ab_{mid}"][m] > 0).sum())
            D["bot"] += int((T[f"dly_ab_{bot}"][m] > 0).sum())
            D["any"] += int(((T[f"dly_{mid}"][m] > 0) | (T[f"dly_{bot}"][m] > 0)).sum())
        keep = np.ones(len(T["event"]), bool) if args.all_rows else (masks["cand"] | (T["lyso_n"] > 0))
        self.rows.append({k: v[keep] for k, v in T.items()})
        rest = area & ~keep          # (beside the block, no prompt LYSO event): the columns of L3's non-LYSO cuts
        self.rest.append({k: T[k][rest].astype(np.float32 if T[k].dtype.kind == "f" else np.int32)
                          for k in REST_COLUMNS + (f"hmip_{top}", f"hmip_{mid}")})

    def table(self):
        """The kept rows of all runs, joined."""
        keys = self.rows[0].keys()
        return {k: np.concatenate([F[k] for F in self.rows]) for k in keys}


# ---- plots ----

def fraction_points(ax, n, k, bins, color, label, marker="o"):
    """Share k / n of the tracks in each bin (counts n, of them flagged k), with binomial 68 % errors (Wilson)."""
    c = 0.5 * (bins[1:] + bins[:-1])
    m = n > 0
    p = np.where(m, k / np.maximum(n, 1), np.nan)
    z = 1.0
    den = 1 + z * z / np.maximum(n, 1)
    centre = (p + z * z / (2 * np.maximum(n, 1))) / den
    half = z * np.sqrt(p * (1 - p) / np.maximum(n, 1) + z * z / (4 * np.maximum(n, 1) ** 2)) / den
    lo, hi = np.clip(centre - half, 0, 1), np.clip(centre + half, 0, 1)
    ax.errorbar(c[m], p[m], yerr=[np.maximum(p[m] - lo[m], 0), np.maximum(hi[m] - p[m], 0)], fmt=marker, ms=4.5,
                color=color, mec="white", mew=0.8, elinewidth=0.9, capsize=0, label=label, zorder=4)
    return n, k


def plot_veto_share(ctx, sums, runs, top, mid, bot, args):
    """Share of tracks without a bottom hit against the distance to the bottom layer's edge: into the block and
    outside it, all tracks and the slow ones (heavy or late); the biggest threshold group."""
    gname, members = threshold_groups(runs, top, mid, bot)[0]
    V = sums.veto[gname]
    fig, ax = mc.figure(6.4, 4.2)
    for key, lab, color, marker, dx in (
            ("into_all", "into the block: all", INK, "o", -0.06),
            ("into_slow", "into the block: heavy or late", CATEGORICAL[1], "s", -0.02),
            ("control_all", f"control (> {args.outside_cm:g} cm outside): all", CATEGORICAL[0], "o", 0.02),
            ("control_slow", "control: heavy or late", CATEGORICAL[2], "s", 0.06)):
        n, k, cnt = V[key]
        fraction_points(ax, n, k, VETO_BINS + dx, color, f"{lab} ({cnt})", marker=marker)
    n_mid, k_mid = (sum(R["middle_share"][i] for R in runs) for i in (0, 1))
    miss = 1.0 - k_mid / n_mid if n_mid else float("nan")
    if np.isfinite(miss):
        ax.axhline(miss, color=MUTED, lw=0.9, ls="--",
                   label=f"the {mid} layer's measured miss share: {100 * miss:.1f} % ({n_mid - k_mid} of {n_mid})")
    ax.set_xlabel(f"where the line meets the {bot} layer: distance inside its edge (in the line's σ there)")
    ax.set_ylabel(f"share of tracks with no {bot}-layer hit")
    ax.set_ylim(0, None)
    mc.headroom(ax, 1.35)
    ax.legend(loc="upper right", fontsize=7, frameon=False)
    part = f"{len(members)} of {len(runs)} runs" if len(members) < len(runs) else f"{len(members)} runs"
    mc.title(ax, f"Tracks without a hit in the {bot} layer",       # ranges, not every name (the user, 2026-12-16)
             f"runs {mc.run_ranges([R['name'] for R in members])} ({part}; thresholds {gname} ADC)")
    mc.caption(ax, f"Near the edge (left) many lines simply miss the {bot} layer; well inside, the share falls to "
                   f"the layer's own inefficiency (gaps between the paddles, thresholds; dashed: the {mid} layer's, measured with the {top} + {bot} tracks that cross it). Muons that stop in the block "
                   f"would raise the orange squares above the black dots, but not the green squares above the blue "
                   "dots. Error bars 68 %; the sets are shifted a little sideways so they do not overlap.")
    ctx.save(fig, "no_bottom_fraction")


def accept_text(args):
    return "inside its edges" if args.bottom_sigma <= 0 else f"≥ {args.bottom_sigma:g} σ inside its edges"


def sample_masks(A):
    acc = A["accepted"] == 1
    return {"cand": acc & (A["into"] == 1),          # the candidates: with or without a bottom hit (0.4.0)
            "through": acc & (A["into"] == 1) & (A["vetoed"] == 0),
            "stop": acc & (A["into"] == 1) & (A["vetoed"] == 1),
            "control": acc & (A["control"] == 1) & (A["vetoed"] == 1)}


SAMPLE_LABEL = {"through": "into the block, bottom hit (went through)",
                "stop": "into the block, no bottom hit (stopped?)",
                "control": "outside the block, no bottom hit (control)"}


def plot_shapes(ctx, sums, args, key, bins, xlabel, name, ttl, cap, cut=None):
    fig, ax = mc.figure(6.4, 4.2)
    outside = []
    centres = 0.5 * (bins[1:] + bins[:-1])
    for s in ("through", "control"):
        cnt, n, below, above = sums.shape[(key, s)]
        if n:
            mc.stairs(ax, centres, bins, SAMPLE_COLORS[s], label=f"{SAMPLE_LABEL[s]}: {n}", weights=cnt / n)
            outside.append((s, below, above))
    cnt, n, below, above = sums.shape[(key, "stop")]
    if n:
        down, up = mc.poisson_band(cnt)
        m = cnt > 0
        ax.errorbar(centres[m], cnt[m] / n, yerr=[down[m] / n, up[m] / n], fmt="o", ms=4, color=INK,
                    mec="white", mew=0.8, elinewidth=0.9, capsize=0, label=f"{SAMPLE_LABEL['stop']}: {n}",
                    zorder=5)
        outside.append(("stop", below, above))
    if cut is not None:
        ax.axvline(cut[0], color=MUTED, lw=0.9, ls="--", label=cut[1])
    ax.set_xlabel(xlabel)
    ax.set_ylabel("share of the sample's tracks per bin (log scale)")
    ax.set_yscale("log")
    mc.headroom(ax, 1.45, log=True)
    out_txt = "; ".join(f"{SAMPLE_LABEL[s].split(' (')[0]}: {lo} below, {hi} above" for s, lo, hi in outside
                        if lo or hi)
    cap = cap + (f" Outside the plot ({bins[0]:g} … {bins[-1]:g}): {out_txt}." if out_txt else "")
    ax.legend(loc="upper right", fontsize=7, frameon=False)
    mc.title(ax, ttl, f"top + middle tracks whose line crosses the bottom layer {accept_text(args)}")
    mc.caption(ax, cap)
    ctx.save(fig, name)


def plot_top_view(ctx, sums, block, lyso_obj, setup):
    """Where the tracks meet the block's top face (the user's choice, 2026-12-15): 1 every accepted track in the
    block's area + TOP_VIEW_MARGIN_CM on each side (the whole plot), 2 those of 1 with a prompt LYSO event, 3 those
    of 1 without a bottom hit, 4 those of 3 with a prompt LYSO event (= in 2 and 3), drawn from the biggest set to
    the smallest so the smaller ones lie on top; block and LYSO outlines."""
    top = mc.TopView(setup)
    x, y, k = (np.concatenate(v) for v in (sums.area_x, sums.area_y, sums.area_set))
    margin = TOP_VIEW_MARGIN_CM
    fig, ax = mc.figure(6.4, 6.4)
    nb, ly = (k & 1) > 0, (k & 2) > 0                # no bottom hit; a prompt LYSO event
    sets = {1: (k >= 0, dict(ms=1.2, alpha=0.4, color=SAMPLE_COLORS["through"]),
                f"every accepted track in the block's area + {margin:g} cm"),
            2: (ly, dict(ms=3.6, color=CATEGORICAL[4], mec="white", mew=0.5),
                "of 1, with a LYSO event at the same time"),
            3: (nb, dict(ms=1.4, alpha=0.6, color=INK), "of 1, without a bottom hit"),
            4: (nb & ly, dict(ms=5.5, color=CATEGORICAL[2], mec="white", mew=0.7),
                "of 3, with a LYSO event at the same time")}
    handles = {}
    for i in sorted(sets, key=lambda j: -int(sets[j][0].sum())):     # the biggest set first: the smaller ones on top
        sel, kw, text = sets[i]
        ax.plot(*top.page(x[sel], y[sel]), "o", **{"mec": "none", **kw})
        handles[i] = plt.Line2D([], [], ls="none", marker="o", ms=max(kw["ms"], 4.5), color=kw["color"],
                                mec=kw.get("mec", "none"), mew=kw.get("mew", 0), label=f"{i}  {text}: {int(sel.sum())}")
    handles = [handles[i] for i in sorted(handles)]
    lo, hi = box(block)
    outlines = [(lo, hi, dict(ec=mc.OBJECT_COLOR["target"], lw=1.4,
                              label=f"{block['name']} ({hi[0] - lo[0]:g} x {hi[1] - lo[1]:g} cm)"))]
    if lyso_obj is not None:
        llo, lhi = box(lyso_obj)
        outlines.append((llo, lhi, dict(ec=mc.OBJECT_COLOR["detector"], lw=1.2, ls="--",
                                        label=f"LYSO panel, {lo[2] - lhi[2]:.1f} cm below the block")))
    for blo, bhi, kw in outlines:
        (x0, y0), (x1, y1) = top.page(blo[0], blo[1]), top.page(bhi[0], bhi[1])
        handles.append(ax.add_patch(plt.Rectangle((min(x0, x1), min(y0, y1)), abs(x1 - x0), abs(y1 - y0),
                                                  fill=False, **kw)))
    (x0, y0), (x1, y1) = top.page(lo[0] - margin, lo[1] - margin), top.page(hi[0] + margin, hi[1] + margin)
    ax.set_xlim(min(x0, x1), max(x0, x1))
    ax.set_ylim(min(y0, y1), max(y0, y1))
    ax.set_aspect("equal")
    top.label_axes(ax)
    ax.set_xlabel(ax.get_xlabel() + " at the block's top face")
    ax.set_ylabel(ax.get_ylabel() + " at the block's top face")
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.11), fontsize=7.5, frameon=False)
    view = "TOP view (seen from above" + (f", {top.up} up)" if top.turned else ")")
    mc.title(ax, "Where the tracks meet the block's top face", f"accepted top + middle tracks, {view}")
    mc.caption(ax, "Accepted: one particle in the top and in the middle layer, and their line crosses the bottom "
                   "layer inside its edges, so a muon that goes on should fire it. 2 and 3 lie inside 1, and 4 inside "
                   "both; the sets are drawn from the biggest to the smallest, so the smaller ones lie on top.")
    ctx.save(fig, "candidates_top_view")


def plot_delayed(ctx, A, sums, runs, mid, bot, args):
    """When the first later hit in the middle or bottom layer came: the tracks into the block without a bottom hit
    against the tracks that went through (scaled to the same number of tracks) and the chance level."""
    if not any(R["work"] is not None for R in runs):
        return
    masks = sample_masks(A)
    first_mb = np.isfinite(A["dly_first_ns"])          # the first two-end hit in the middle or bottom layer
    have = A[f"dly_{mid}"] >= 0
    bins = sums.delayed_bins
    c = np.sqrt(bins[1:] * bins[:-1])
    n_stop = int((masks["stop"] & have).sum())
    if n_stop == 0:
        return
    fig, ax = mc.figure(6.4, 4.2)
    n_thr = sums.thr_n
    if n_thr:
        h = sums.thr_hist
        ax.stairs(h * n_stop / n_thr, bins, color=SAMPLE_COLORS["through"], lw=1.1,
                  label=f"into the block, bottom hit (went through), scaled to {n_stop} tracks")
    rate = 0.0
    for R in runs:
        n_r = int((masks["stop"] & have & (A["run"] == R["index"])).sum())
        if R["work"] is not None and n_r:
            per_ns = (R["chance_ab"].get(mid, 0.0) + R["chance_ab"].get(bot, 0.0)) / (args.delayed_us * 1e3 -
                                                                                       DELAY_MIN_NS)
            rate += n_r * per_ns
    ax.stairs(rate * np.diff(bins), bins, color=MUTED, lw=1.0, ls="--", label="expected by chance")
    h, _ = np.histogram(A["dly_first_ns"][masks["stop"] & have & first_mb], bins)
    down, up = mc.poisson_band(h)
    m = h > 0
    ax.errorbar(c[m], h[m], yerr=[down[m], up[m]], fmt="o", ms=4.5, color=INK, mec="white", mew=0.8,
                elinewidth=0.9, capsize=0, label=f"into the block, no bottom hit: {int(h.sum())} of {n_stop} tracks",
                zorder=5)
    ax.set_xscale("log")
    ax.set_xlabel(f"time of the first later two-end hit in the {mid} or {bot} layer (ns after the track)")
    ax.set_ylabel("tracks per bin")
    ax.set_ylim(0, None)
    mc.headroom(ax, 1.45)
    ax.legend(loc="upper left", fontsize=7, frameon=False)
    mc.title(ax, "Later hits after the tracks without a bottom hit: decay electrons?",
             "two-end hits (a particle crossed the paddle), one-layer events included")
    mc.caption(ax, f"A stopped muon decays after ~2200 ns (µ+) or 864 ns (µ− in Al, 39 %; the rest are captured); "
                   f"its electron often crosses the {mid} layer just above the block. Tracks that went through can "
                   f"only have chance hits (or a decay of a muon that stopped below the {bot} layer). Bins of equal "
                   "width on the log scale.")
    ctx.save(fig, "delayed_hits")


def plot_offset(ctx, off):
    if not off["found"] or "fine_counts" not in off:
        return
    fig, ax = mc.figure(6.4, 4.2)
    h, e = off["fine_counts"], off["fine_edges"]
    c = 0.5 * (e[1:] + e[:-1])
    down, up = mc.poisson_band(h)
    m = h > 0
    ax.errorbar(c[m], h[m], yerr=[down[m], up[m]], fmt="o", ms=3.5, color=INK, mec="white", mew=0.7,
                elinewidth=0.8, capsize=0, label=f"data: {int(h.sum())} pairs", zorder=4)
    if off.get("fit"):
        xx = np.linspace(e[0], e[-1], 600)
        ax.plot(xx, gauss_flat(xx, off["amp"], off["offset"], off["sigma"], off["flat"]), color=CATEGORICAL[1],
                lw=1.2, label=f"Gaussian + flat, likelihood fit: peak {off['offset']:.1f} ± {off['offset_err']:.1f} "
                              f"ns, σ {off['sigma']:.1f} ± {off['sigma_err']:.1f} ns, {off['n_signal']:.0f} in the peak")
    for x in off["window"]:
        ax.axvline(x, color=MUTED, lw=0.8, ls="--")
    ax.set_xlabel("t(LYSO event) − t(middle layer) (ns)")
    ax.set_ylabel(f"pairs per {FINE_NS:g} ns")
    ax.set_ylim(0, None)
    mc.headroom(ax, 1.35)
    ax.legend(loc="upper right", fontsize=7, frameon=False)
    mc.title(ax, "Time of the LYSO events after the muon crossed the middle layer",
             f"all {off['tracks']} kept top + middle tracks")
    w = 0.5 * (off["window"][1] - off["window"][0])
    mc.caption(ax, f"Every LYSO event within ±{SEARCH_US:g} µs of each track, shown around the peak; dashed: the "
                   f"prompt window (±{w:.0f} ns = 3σ). Fit: unbinned (Poisson) likelihood of every pair in the "
                   "range shown, as few pairs fall in each bin. LYSO event time: the earliest trigger stamp of its "
                   "corners. The peak is the board-8 time offset (cables and the LYSO trigger against the paddles' "
                   "20 % edge time); the flat part is LYSO events by chance (Lu-176).")
    ctx.save(fig, "lyso_time_offset")


def plot_walk(ctx, off):
    """lyso_time_walk (0.5.0): t_LYSO - t_middle against the LYSO event's charge for the time walk's tracks, with
    the prompt window: its start and its end per charge bin."""
    if "walk_h2" not in off:
        return
    from matplotlib.colors import LogNorm
    W, h2, qe, te = off["walk"], off["walk_h2"], off["walk_qe"], off["walk_te"]
    lo, hi = off["window"]
    fig, ax = mc.figure(6.4, 4.6)
    G = np.where(h2 > 0, h2, np.nan).T
    im = ax.pcolormesh(qe, te, G, cmap=mc.SEQUENTIAL, norm=LogNorm(vmin=1, vmax=max(np.nanmax(G), 2)
                                                                     if np.isfinite(G).any() else 2), shading="flat")
    ax.set_xscale("log")
    ax.stairs(W["hi_ns"], W["q_edges_adcns"], color=CATEGORICAL[1], lw=1.6, baseline=None,
              label="end of the prompt window, per charge bin")
    ax.axhline(lo, color=CATEGORICAL[1], lw=1.2, ls="--", label=f"its start, {lo:.1f} ns")
    ax.axhline(hi, color=INK2, lw=0.9, ls=":", label=f"the big-pulse window's end, {hi:.1f} ns (until 0.4.8: all)")
    ax.set_xlim(qe[0], qe[-1])
    ax.set_ylim(te[0], te[-1])
    ax.set_xlabel("LYSO event charge q, the sum of its corners (ADC × ns)")
    ax.set_ylabel("t(LYSO event) − t(middle layer) (ns)")
    ax.grid(False)
    cb = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cb.set_label(f"pairs per bin ({WALK_DT_NS:g} ns × 1/20 decade)", color=INK2, fontsize=8)
    cb.outline.set_visible(False)
    ax.legend(loc="upper right", fontsize=7, frameon=False)
    mc.title(ax, "Time walk: small LYSO pulses come later",
             f"LYSO events near the {W['tracks']:,} kept tracks that cross the panel or enter the block")
    mc.caption(ax, f"Every LYSO event within ±{SEARCH_US:g} µs of these tracks, shown near the peak. A small pulse "
                   "crosses its corners' trigger threshold later than a big one (time walk), so a window made for the "
                   "muons' big pulses (±3σ of the peak) misses most events below ~300 keV. The window's end per "
                   f"charge bin ({WALK_PER_DECADE} a decade): t50 + {W['k']:g} × (t84 − t50) of the bin's LYSO "
                   "events above the chance level (its events before the tracks; t50, t84: when 50 and 84 % of them "
                   "have arrived), never before the end of a bin of higher charge, "
                   f"at most the peak + {W['max_ns']:g} ns; bins with fewer than {W['min_excess']} such events take "
                   "the next higher bin's end. A charge without a value: the big-pulse window. The window's mean width "
                   f"for chance LYSO events: {W['mean_width_ns']:.1f} ns (big-pulse window: {hi - lo:.1f} ns).")
    ctx.save(fig, "lyso_time_walk")


# ---- the summary ----

def fmt(v, spec="{:.2f}"):
    return spec.format(v) if v is not None and np.isfinite(v) else "-"


def totals(runs):
    return {k: sum(R["counts"][k] for R in runs) for k in runs[0]["counts"]}


def report_and_save(out, runs, A, sums, sigma, n_cal, off, block, lyso_obj, setup, top, mid, bot, args):
    lines = []
    say = lines.append
    span = sum(R["span_s"] for R in runs if np.isfinite(R["span_s"]))
    lo, hi = box(block)
    say(f"muonic_select.py {VERSION}  ·  {datetime.datetime.now():%Y-%m-%d %H:%M}")
    say(f"Runs      : {mc.run_ranges([R['name'] for R in runs], None)} ({len(runs)} run{'s' if len(runs) > 1 else ''}, "
        f"{span / 60:.1f} min)")
    say(f"Setup     : {setup.name}; layers {top} / {mid} / {bot}")
    say(f"Block     : {block['name']} {block['size'][0]:g} x {block['size'][1]:g} x {block['size'][2]:g} cm, "
        f"z {lo[2]:g} .. {hi[2]:g} cm" + (f"; LYSO panel {lyso_obj['size'][0]:g} x {lyso_obj['size'][1]:g} cm at "
                                           f"z {box(lyso_obj)[0][2]:g} .. {box(lyso_obj)[1][2]:g} cm"
                                           if lyso_obj else "; no LYSO in the setup"))
    say(f"Settings  : bottom >= {args.bottom_sigma:g} sigma inside; control > {args.outside_cm:g} cm outside the "
        f"block; heavy >= {args.heavy_mip:g} muon peaks; late > {args.late_sigma:g} x the early width "
        f"({fmt(sigma * mc.PS_PER_NS, '{:.0f}')} ps, from {n_cal} calibration file{'s' if n_cal > 1 else ''})")
    say(f"            dt = (t_middle - t_top) - path x <1/beta> / c, <1/beta> = {args.inv_beta_text}")
    poor_names = sorted({n for R in runs for n in R.get("poor_names", [])})
    if poor_names:
        say(f"            tracks through {', '.join(poor_names)} (poor timing, L1) are never 'late' and not in the "
            f"early width: {sums.poor_clean} kept tracks")
    say("")
    say("Runs (thresholds from the .conf, ADC; LYSO busy = board 8's dead share):")
    say(f"  {'run':10s} {'min':>6s} {'thr top/mid/bot':>16s} {'kept':>7s} {'accepted':>9s} {'into':>6s} "
        f"{'vetoed':>7s} {'control':>8s} {'vetoed':>7s} {'LYSO busy':>10s}  calibration")
    for R in runs:
        c = R["counts"]
        th = R["thresholds"]
        L = R["lyso"]
        say(f"  {R['name']:10s} {R['span_s'] / 60:6.1f} {th[top] + '/' + th[mid] + '/' + th[bot]:>16s} "
            f"{c['clean']:7d} {c['accepted']:9d} {c['into']:6d} {c['into_vetoed']:7d} {c['control']:8d} "
            f"{c['control_vetoed']:7d} "
            f"{(fmt(100 * L['busy'], '{:.0f}') + ' %') if L is not None else 'no LYSO':>10s}  "
            f"{os.path.relpath(R['calibration'], mc.DATA_ROOT) if R['calibration'].startswith(mc.DATA_ROOT) else R['calibration']}")
    for R in runs:
        if R["note"]:
            say(f"  note {R['name']}: {R['note']}")
    say("")
    tot = totals(runs)
    say("Selection (all runs):")
    rows = [("events with a two-end hit in the top and the middle layer", tot["rows"]),
            ("  one particle in each, both points inside their paddles (kept)", tot["clean"]),
            (f"    the line crosses the bottom layer {accept_text(args)} (accepted)", tot["accepted"]),
            ("      into the block (path in it > 0): candidates", tot["into"]),
            ("        of them without a bottom hit", tot["into_vetoed"]),
            (f"      control: > {args.outside_cm:g} cm outside the block", tot["control"]),
            ("        no bottom hit", tot["control_vetoed"])]
    for text, n in rows:
        say(f"  {text:66s} {n:7d}")
    n_mid = sum(R["middle_share"][0] for R in runs)
    k_mid = sum(R["middle_share"][1] for R in runs)
    if n_mid:
        say(f"  For comparison, the {mid} layer's own hit share (tracks of one particle in the {top} and {bot} layers "
            f"whose line crosses the {mid} layer over the block): {k_mid} of {n_mid} = {100 * k_mid / n_mid:.1f} %, "
            f"so a layer misses {100 * (1 - k_mid / n_mid):.1f} % of the muons that cross it (gaps between the "
            f"paddles, thresholds): the {bot} layer's veto lets as many through.")
    say("")
    say("Stopped muons? Do slow tracks lose their bottom hit more often than all tracks of the same sample at the "
        "same distance to the bottom layer's edge (geometry and the bottom layer's inefficiency cancel)? Muons that "
        "stop in the block make an excess only INTO the block; the control (outside) shows what slow-looking "
        "tracks do anyway (mismeasured or two-particle tracks, stops in the support plate). Per threshold group "
        "(runs with the same thresholds, so the same bottom-layer efficiency):")
    results = {}
    for gname, members in threshold_groups(runs, top, mid, bot):
        G = sums.groups[gname]
        say(f"  runs {mc.run_ranges([R['name'] for R in members], None)} ({len(members)}; thresholds {top}/{mid}/{bot} "
            f"{gname} ADC):")
        say(f"    {'sample':38s} {'tracks':>7s} {'vetoed':>7s} {'share':>7s} {'expected':>14s} {'excess':>14s} "
            f"{'signif.':>8s}")
        per = {}
        for skey, sname in (("into", "into the block"), ("cont", f"control (> {args.outside_cm:g} cm outside)")):
            g = G[skey]
            n_all, v_all = g["n_tot"], g["v_tot"]
            say(f"    {sname + ': all':38s} {n_all:7d} {v_all:7d} {fmt(100 * v_all / max(n_all, 1), '{:6.1f}')}%")
            for lab, _ in subsets(args):
                n, o, e, err = self_matched(g, lab)
                ex_err = math.sqrt(max(e, 0) + err ** 2)
                per[(sname[:4], lab)] = (n, o, e, err)
                say(f"      {lab:36s} {n:7d} {o:7d} {fmt(100 * o / max(n, 1), '{:6.1f}')}% {e:8.1f} ± {err:4.1f} "
                    f"{o - e:+8.1f} ± {ex_err:4.1f} {fmt(poisson_sig(o, e, err), '{:+.1f}'):>8s}")
        results[gname] = per
        a_ = per.get(("into", "heavy or late"))
        c_ = per.get(("cont", "heavy or late"))
        if a_ and c_ and a_[0] and c_[0]:
            da, dc = (a_[1] - a_[2]) / a_[0], (c_[1] - c_[2]) / c_[0]
            ea = math.sqrt(max(a_[2], 0) + a_[3] ** 2) / a_[0]
            ec = math.sqrt(max(c_[2], 0) + c_[3] ** 2) / c_[0]
            say(f"    heavy or late, excess per track: into the block {100 * da:+.1f} ± {100 * ea:.1f} %, control "
                f"{100 * dc:+.1f} ± {100 * ec:.1f} %; block minus control {100 * (da - dc):+.1f} ± "
                f"{100 * math.hypot(ea, ec):.1f} % (the block's own stops)")
    say("  (expected = sum over the bins of distance to the bottom layer's edge of the subset's tracks x the vetoed "
        "share of all the sample's tracks there; signif. = excess / sqrt(expected + its error^2))")
    say("")
    clean = A["clean"] == 1
    acc = A["accepted"] == 1
    say("LYSO (board 8):")
    if not any(R["lyso"] is not None for R in runs):
        say("  no LYSO events (run ../../scripts/pqrs_area.py first)")
    elif not off["found"]:
        say(f"  no clear peak in t_LYSO - t_middle of the {off['tracks']} kept tracks ({len(off['diffs'])} "
            "pairs within +-5 us): give the offset with --offset-ns")
    else:
        if off.get("given"):
            say(f"  offset given: {off['offset']:.1f} ns")
        else:
            say(f"  offset t_LYSO - t_middle = {off['offset']:.1f} ± {fmt(off.get('offset_err'), '{:.1f}')} ns, "
                f"sigma {off['sigma']:.1f} ns ({'Gaussian + flat, unbinned likelihood fit' if off.get('fit') else 'median and MAD'}; "
                f"{off['tracks']} kept tracks, {len(off['diffs'])} pairs within +-{SEARCH_US:g} us)")
        w0, w1 = off["window"]
        W = off.get("walk") or {}
        if not W or W.get("off"):
            say(f"  prompt window {w0:.1f} .. {w1:.1f} ns for every LYSO event (--no-walk); delayed: after it, up "
                f"to {args.delayed_us:g} us")
        else:
            say(f"  prompt window from {w0:.1f} ns to an end that depends on the LYSO event's charge q (0.5.0): "
                f"{w1:.1f} ns (3 sigma, the muons' big pulses) or later for small pulses, which cross their corners' "
                f"threshold later (time walk); delayed: the later LYSO events, up to {args.delayed_us:g} us")
            say(f"  the end per charge bin, measured with the LYSO events near the {W['tracks']:,} kept tracks that "
                f"cross the panel or enter the block: t50 + {W['k']:g} (t84 - t50) of the bin's events above the "
                f"chance level, t50 and t84 the times by which 50 and 84 % of them have arrived (bins with fewer "
                f"than {W['min_excess']}: the next higher bin's end; never before a higher "
                f"bin's end; at most the peak + {W['max_ns']:g} ns; plot lyso_time_walk):")
            say(f"    {'q (ADC x ns)':>21s} {'events':>7s} {'t50':>6s} {'t84':>6s} {'measured':>9s} {'end (ns)':>9s}")
            qe = W["q_edges_adcns"]
            for k in range(len(W["hi_ns"])):
                m = W["measured_ns"][k]
                a, b = W["t50_ns"][k], W["t84_ns"][k]
                say(f"    {qe[k]:>10,.0f}-{qe[k + 1]:<10,.0f} {W['n_excess'][k]:7d} "
                    f"{(f'{a:.1f}' if a is not None else '-'):>6s} {(f'{b:.1f}' if b is not None else '-'):>6s} "
                    f"{(f'{m:.1f}' if m is not None else '-'):>9s} {W['hi_ns'][k]:9.1f}")
            say(f"    (a charge without a value: {w1:.1f} ns; the window's mean width for chance LYSO events "
                f"{W['mean_width_ns']:.1f} ns, the big-pulse window {w1 - w0:.1f} ns)")
        k = sums.core_live
        say(f"  kept tracks whose line crosses the panel {LYSO_CORE_CM:g} cm inside its edges, with a prompt LYSO "
            f"event: {k} of {sums.core} ({fmt(100 * k / max(sums.core, 1), '{:.1f}')} %: the LYSO's live share "
            "for muons, times its trigger efficiency, times the share of these lines that really cross the panel)")
        if sums.thru_pgeo > 0:
            say(f"  of them through-going (a bottom hit): {sums.thru_live} with a prompt LYSO event of "
                f"{sums.thru_pgeo:.1f} expected to cross the panel ({sums.thru} tracks, each counted by its line's "
                f"chance to cross it): {fmt(100 * sums.thru_live / sums.thru_pgeo, '{:.1f}')} %, the LYSO's live share "
                "for muons that really cross it (0.5.1; the rest of the missing share is the lines' extrapolation error)")
        cr = clean & (A["lyso_core"] == 1)
        q = A["lyso_q"][cr & (A["lyso_n"] > 0) & (A["lyso_complete"] == 1)]
        if len(q):
            say(f"  their LYSO signal (four-corner events, {len(q)}): median {np.median(q):,.0f} ADC x ns, "
                f"16-84 % {np.percentile(q, 16):,.0f} .. {np.percentile(q, 84):,.0f}")
        cx = clean & (A["crosses_lyso"] == 1) & (A["lyso_n"] > 0) & np.isfinite(A["lyso_q"]) & (A["lyso_q"] > 0)
        qa = A["lyso_q"][cx & (A["lyso_complete"] == 1)]
        say(f"  all kept tracks whose line crosses the panel: {int(cx.sum())} with a prompt "
            f"LYSO event and a charge, {len(qa)} of them with all four corners"
            + (f", median {np.median(qa):,.0f} ADC x ns" if len(qa) else ""))
        rate = sum(R["lyso"]["n"] for R in runs if R["lyso"] is not None) / max(
            sum(R["lyso"]["span_s"] for R in runs if R["lyso"] is not None), 1e-9)
        width = W.get("mean_width_ns", w1 - w0)
        say(f"  LYSO events per second (all runs): {rate:,.0f}; by chance in the prompt window: "
            f"{rate * width * 1e-9:.1e} per track (mean width {width:.1f} ns), in the delayed window: "
            f"{rate * (args.delayed_us * 1e3 - w1 + off['offset']) * 1e-9:.3f} per track")
        for text, sel, key in (("candidates", acc & (A["into"] == 1), "into"),
                               ("  of them without a bottom hit", acc & (A["into"] == 1) & (A["vetoed"] == 1),
                                "into_vetoed")):
            n_sel = int(sel.sum())
            n_chance = sum(R["counts"][key] * R.get("chance_per_track", 0.0) for R in runs)
            say(f"  {text}: {int((sel & (A['lyso_n'] > 0)).sum())} of {n_sel} with a prompt LYSO event "
                f"({int((sel & (A['lyso_n'] > 0) & (A['lyso_complete'] == 1)).sum())} with all four corners; by "
                f"chance about {n_chance:.1f}: each run's LYSO rate x the mean width x its tracks); "
                f"with a delayed one: {int((sel & (A['lyso_delayed_n'] > 0)).sum())} (by chance about "
                f"{n_sel * rate * (args.delayed_us * 1e3 - w1 + off['offset']) * 1e-9:.1f})")
    say("")
    say(f"Delayed hits ({DELAY_MIN_NS:g} ns .. {args.delayed_us:g} us after the track, every hit of L0 incl. "
        "one-layer events): a stopped muon decays (mu+: 2.2 us; mu- in Al: 0.86 us, 39 %, else captured) and the "
        f"electron often crosses the {mid} layer just above the block")
    if not any(R["work"] is not None for R in runs):
        say("  L0's work files were removed: rerun ../../L0/run_l0.py with --keep-work to have every hit")
    else:
        no_work = [R["name"] for R in runs if R["work"] is None]
        if no_work:
            say(f"  (no work files for {', '.join(no_work)}: their tracks are left out here)")
        say(f"  {'sample':44s} {'tracks':>7s} {'two-end hit in ' + mid:>20s} {'two-end hit in ' + bot:>20s} "
            f"{'any hit, ' + mid + '/' + bot:>20s}")
        say(f"  {'':44s} {'':>7s} {'seen (chance)':>20s} {'seen (chance)':>20s} {'seen (chance)':>20s}")
        for key, label in (("stop", "into the block, no bottom hit"),
                           ("stop_heavy", f"  heavy (>= {args.heavy_mip:g} peaks)"),
                           ("stop_late", f"  late (> {args.late_sigma:g} sigma)"),
                           ("through", "into the block, bottom hit (went through)"),
                           ("control", "control (outside the block), no bottom hit")):
            D = sums.dly[key]
            cells = []
            for nm, part in ((mid, "mid"), (bot, "bot")):
                ch = sum(R["dly_n"][key] * R["chance_ab"].get(nm, 0.0) for R in runs)
                cells.append(f"{D[part]:12d} ({ch:5.2f})")
            ch = sum(R["dly_n"][key] * (R["chance"].get(mid, 0.0) + R["chance"].get(bot, 0.0)) for R in runs)
            cells.append(f"{D['any']:12d} ({ch:5.2f})")
            say(f"  {label:44s} {D['n']:7d} " + " ".join(f"{c:>20s}" for c in cells))
        say("  (tracks with at least one such hit in the window; chance = the layer's rate of such hits x the window, "
            "summed over the tracks; one-end hits are mostly noise and afterpulses, a particle gives a two-end hit; "
            f"tracks that went through can also have a muon that stopped below the {bot} layer)")
    say("")
    S = subset(A, sample_masks(A)["cand"])
    order = np.lexsort((-np.nan_to_num(S[f"hmip_{mid}"]), -(S["heavy"] + S["late"]),
                        -((S[f"dly_ab_{mid}"] > 0) | (S[f"dly_ab_{bot}"] > 0)).astype(int)))
    say(f"Candidates ({len(order)}: tracks into the block with or without a bottom hit, {int(S['vetoed'].sum())} "
        "without; with a delayed two-end hit first, then heavy and late, then by the middle signal; all in "
        "candidates.csv):")
    hdr = (f"  {'run':9s} {'event':>8s} {'t (s)':>8s} {'top':>5s} {'mid':>5s} {'x blk':>6s} {'y blk':>6s} "
           f"{'path':>5s} {'zen':>4s} {'dt ps':>6s} {'top pk':>6s} {'mid pk':>6s} {'H':>1s} {'L':>1s} "
           f"{'Bh':>2s} {'LYSO q (ADC ns)':>16s} {'Ld':>2s} {'m/b':>4s} {'1st us':>6s}")
    say(hdr)
    names = {R["index"]: R["name"] for R in runs}
    pname = {p.index: p.name for p in setup.paddles}
    for r in order[:args.list]:
        lyq = S["lyso_q"][r]
        say(f"  {names[int(S['run'][r])]:9s} {int(S['event'][r]):8d} {S['t_ns'][r] * 1e-9:8.2f} "
            f"{pname.get(int(S[f'paddle_{top}'][r]), '?'):>5s} {pname.get(int(S[f'paddle_{mid}'][r]), '?'):>5s} "
            f"{S['x_block'][r]:6.1f} {S['y_block'][r]:6.1f} {S['path_block_cm'][r]:5.1f} "
            f"{S['theta_tm_deg'][r]:4.0f} {fmt(S['dt_rel_ns'][r] * mc.PS_PER_NS, '{:6.0f}')} "
            f"{fmt(S[f'hmip_{top}'][r], '{:6.2f}')} {fmt(S[f'hmip_{mid}'][r], '{:6.2f}')}"
            f"{'s' if S[f'saturated_{mid}'][r] else ' '}{'H' if S['heavy'][r] else '.'} "
            f"{'L' if S['late'][r] else '.'} {int(S['bottom_hits'][r]):2d} "
            f"{((f'{lyq:,.0f}' if np.isfinite(lyq) else 'no charge') + ('' if S['lyso_complete'][r] else ' (part)')) if S['lyso_n'][r] else '-':>16s} "
            f"{int(S['lyso_delayed_n'][r]):2d} "
            f"{(str(int(S[f'dly_ab_{mid}'][r])) + '/' + str(int(S[f'dly_ab_{bot}'][r]))) if S[f'dly_{mid}'][r] >= 0 else '-':>4s} "
            f"{fmt(S['dly_first_ns'][r] * 1e-3, '{:6.2f}') if np.isfinite(S['dly_first_ns'][r]) else '-':>6s}")
    if len(order) > args.list:
        say(f"  ... {len(order) - args.list} more in candidates.csv")
    say("  (x/y blk: where the line meets the block's top face, cm; path: in the block, cm; zen: zenith, deg; dt: "
        "late (+) or early (-) against the pair's fast muons; pk: signal in muon peaks, s = saturated (a lower "
        f"limit); H heavy, L late; Bh: hits in the {bot} layer (either end, any paddle; 0 = vetoed); Ld: delayed "
        f"LYSO events; m/b: delayed two-end hits in the {mid} / {bot} layer; 1st us: the first of them)")
    text = "\n".join(lines) + "\n"
    with open(os.path.join(out, "muonic_summary.txt"), "w", encoding="utf-8") as f:
        f.write(text)
    print(text)
    # candidates.csv
    cols = [("run", lambda r: names[int(S["run"][r])]), ("event", lambda r: int(S["event"][r])),
            ("t_s", lambda r: f"{S['t_ns'][r] * 1e-9:.6f}"),
            ("paddle_top", lambda r: pname.get(int(S[f"paddle_{top}"][r]), "")),
            ("paddle_middle", lambda r: pname.get(int(S[f"paddle_{mid}"][r]), ""))]
    for k, spec in (("x_block", "{:.2f}"), ("y_block", "{:.2f}"), ("sx_block", "{:.2f}"), ("sy_block", "{:.2f}"),
                    ("edge_block_cm", "{:.2f}"), ("path_block_cm", "{:.2f}"), ("theta_tm_deg", "{:.1f}"),
                    ("x_bottom", "{:.1f}"), ("y_bottom", "{:.1f}"), ("bottom_sigma", "{:.2f}"),
                    ("vetoed", "{:d}"), ("bottom_hits", "{:d}"), (f"n_ab_{bot}", "{:d}"), (f"n_one_{bot}", "{:d}"),
                    ("tof_tm_ns", "{:.3f}"), ("dt_rel_ns", "{:.3f}"), (f"hmip_{top}", "{:.3f}"),
                    (f"hmip_{mid}", "{:.3f}"), (f"saturated_{mid}", "{:d}"), ("heavy", "{:d}"), ("late", "{:d}"),
                    ("crosses_lyso", "{:d}"), ("lyso_n", "{:d}"), ("lyso_dt_ns", "{:.1f}"), ("lyso_q", "{:.0f}"),
                    ("lyso_complete", "{:d}"), ("lyso_X", "{:.3f}"), ("lyso_Y", "{:.3f}"), ("lyso_crystal", "{:d}"),
                    ("lyso_row", "{:d}"), ("lyso_col", "{:d}"), ("lyso_xp_cm", "{:.2f}"), ("lyso_yp_cm", "{:.2f}"),
                    ("lyso_map", "{:d}"), ("lyso_mask", "{:d}"), ("lyso_flags", "{:d}"), ("lyso_delayed_n", "{:d}"), ("lyso_delayed_dt_ns", "{:.1f}"), ("lyso_delayed_q", "{:.0f}"),
                    (f"dly_{top}", "{:d}"), (f"dly_{mid}", "{:d}"), (f"dly_{bot}", "{:d}"), (f"dly_ab_{top}", "{:d}"),
                    (f"dly_ab_{mid}", "{:d}"), (f"dly_ab_{bot}", "{:d}"), ("dly_first_ns", "{:.1f}"),
                    ("dly_first_layer", "{:d}"), ("dly_first_paddles", "{:d}")):
        cols.append((k, (lambda kk, sp: (lambda r: (sp.format(int(S[kk][r])) if sp == "{:d}" else
                                                    (sp.format(S[kk][r]) if np.isfinite(S[kk][r]) else ""))))(k, spec)))
    cols.append(("dly_first_paddle", lambda r: pname.get(int(S["dly_first_paddle"][r]), "")))
    with open(os.path.join(out, "candidates.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow([c for c, _ in cols])
        for r in order:
            w.writerow([fn(r) for _, fn in cols])
    return results


def write_root(out, A, runs, sums, off, sigma, setup, args):
    keep = {k: v for k, v in A.items() if isinstance(v, np.ndarray) and v.dtype.kind in "iuf"}
    path = os.path.join(out, "muonic.root")
    tmp = f"{path}.{os.getpid()}.writing"           # tree and info first, then the name: never half a file
    mc.write_tree(tmp, "tracks", keep)
    rest = {k: np.concatenate([F[k] for F in sums.rest]) for k in sums.rest[0]}
    mc.write_tree(tmp, "area_rest", rest, update=True)
    tot = totals(runs)
    info = {"step": "L2 muonic", "script": f"muonic_select.py {VERSION}", "created": mc.now_text(),
            "runs": [R["run"] for R in runs], "run_index": {R["name"]: R["index"] for R in runs},
            "setup": setup.name, "layers": [layer.name for layer in setup.layers],
            "calibrations": [R["calibration"] for R in runs],
            "settings": {"bottom_sigma": args.bottom_sigma, "outside_cm": args.outside_cm,
                         "heavy_mip": args.heavy_mip, "late_sigma": args.late_sigma, "delayed_us": args.delayed_us,
                         "early_width_ns": sigma, "inv_beta": args.inv_beta_value,
                         "inv_beta_from": args.inv_beta_text},
            "lyso_offset": {k: v for k, v in off.items() if not isinstance(v, np.ndarray)},
            "rows": "all kept tracks" if args.all_rows else
                    "candidates (accepted, into; with or without a bottom hit) and tracks with a prompt LYSO event",
            "counts": {"tracks": tot["rows"], "kept": tot["clean"], "accepted": tot["accepted"], "into": tot["into"],
                       "stop": tot["into_vetoed"], "core": sums.core, "core_live": sums.core_live}}
    info["area_rest"] = {"rows": int(len(rest["into"])), "margin_cm": TOP_VIEW_MARGIN_CM,
                         "what": "the accepted tracks within the block's area + margin that 'tracks' leaves out "
                                 "(beside the block, no prompt LYSO event), a few columns: with the rows of 'tracks' "
                                 "there, every accepted track of the area (L3 corner_select's chance base); 'run' "
                                 "is the run's index as in 'tracks' (run_index; since 0.5.0)"}
    have = [R["lyso"] for R in runs if R["lyso"] is not None]          # for the chance coincidences of L3
    info["lyso_rate_hz"] = sum(L["n"] for L in have) / sum(L["span_s"] for L in have) if have else None
    kept = sum(R["counts"]["clean"] for R in runs)
    info["lyso_chance_per_track"] = (sum(R["counts"]["clean"] * R.get("chance_per_track", 0.0) for R in runs)
                                     / kept if kept else None)   # by chance in the prompt window, per kept track
    info["run_counts"] = {R["name"]: {                          # per run, for L3's selection of runs (0.5.0)
        "kept": int(R["counts"]["clean"]), "accepted": int(R["counts"]["accepted"]), "into": int(R["counts"]["into"]),
        "stop": int(R["counts"]["into_vetoed"]), "core": int(R.get("core", 0)), "core_live": int(R.get("core_live", 0)),
        "lyso_events": int(R["lyso"]["n"]) if R["lyso"] is not None else 0,
        "lyso_span_s": float(R["lyso"]["span_s"]) if R["lyso"] is not None else 0.0,
        "chance_per_track": float(R.get("chance_per_track", 0.0)),
        "core_thru": int(R.get("core_thru", 0)), "core_thru_live": int(R.get("core_thru_live", 0)),
        "core_thru_pgeo": float(R.get("core_thru_pgeo", 0.0))} for R in runs}
    info["lyso_live_geo"] = (sums.thru_live / sums.thru_pgeo if sums.thru_pgeo > 0 else None)   # live_geo (0.5.1)
    mc.write_info(tmp, info)
    os.replace(tmp, path)


# ---- main ----

def ordered(T, stored):
    """One run's columns in the order of the tree (as muonic_select.py 0.2.0 wrote them)."""
    base = [c for c in stored if not c.startswith("dly_")]
    order = []
    for c in base:
        if c == "into":
            order.append("accepted")
        order.append(c)
        if c == "into":
            order += ["control", "heavy"]
    order += ["poor_time", "dt_rel_ns", "pair_median", "late"] + list(LYSO_COLS) + \
        [c for c in stored if c.startswith("dly_")]
    return {c: T[c] for c in order}


def run(runs_paths, out, args):
    os.makedirs(out, exist_ok=True)
    first = mc.setup_of(mc.l0_of(runs_paths[0]))
    names = [layer.name for layer in first.layers]
    if len(names) != 3:
        sys.exit(f"ERROR: the stop selection needs three layers (top, middle above the block, bottom below it); "
                 f"setup {first.name} has {len(names)}")
    top, mid, bot = names
    block, lyso_obj = find_objects(first)
    near = near_range(args)
    args.inv_beta_value, args.inv_beta_text = expected_inv_beta(args, out)
    print(f"<1/beta> in dt: {args.inv_beta_text}")
    # pass 1: each run's partial (made first where missing or out of date) and what is measured on all runs at once
    print(f"Pass 1 of 2: the runs' partials ({PARTIAL} in each run's L2/muonic) and what all runs measure together")
    runs, groups, diffs, charges, in_walk = [], {}, [], [], []
    n_off_tracks = n_walk_tracks = made = 0
    for i, p in enumerate(runs_paths):
        t_start = time.time()
        path, meta, new, cal = ensure_partial(p, top, mid, bot, block, lyso_obj, args, near, first.name)
        if meta["setup"] != first.name:
            sys.exit(f"ERROR: {meta['name']} has setup {meta['setup']}, {os.path.basename(runs_paths[0])} has "
                     f"{first.name}: take runs of one setup")
        made += new
        notes = []
        if meta["lyso"] is None:
            notes.append(f"no LYSO events ({os.path.join(mc.level_dir(p, 'LYSO'), LYSO_EVENTS)})")
        if meta["work"] is None:
            notes.append("no L0 work files: no delayed hits (rerun ../../L0/run_l0.py with --keep-work)")
        print(f"  {meta['name']}: {meta['n_tracks']} tracks, partial {'made' if new else 'up to date'}"
              + (f" ({time.time() - t_start:.1f} s)" if new else "") + "".join(f"; {x}" for x in notes))
        with np.load(path) as Z:
            clean = Z["T.clean"] == 1
            pair = (Z[f"T.paddle_{top}"] * 1000 + Z[f"T.paddle_{mid}"])[clean]
            g = groups.setdefault(os.path.realpath(cal), {"dt": [], "pair": []})
            g["dt"].append(flight_dt(Z["T.tof_tm_ns"][clean], Z["T.s_tm_cm"][clean], args.inv_beta_value))
            g["pair"].append(pair)
            if meta["lyso"] is not None:     # every (track, LYSO event) pair within +-SEARCH_US, track by track
                t0 = Z[f"T.t_{mid}"][clean]
                walk = ((Z["T.crosses_lyso"] == 1) | (Z["T.into"] == 1))[clean]   # the time walk's tracks
                Lt, Lq = Z["N.t"], Z["N.q"]
                n_off_tracks += len(t0)
                n_walk_tracks += int(walk.sum())
                a = np.searchsorted(Lt, t0 - SEARCH_US * 1e3, "left")
                b = np.searchsorted(Lt, t0 + SEARCH_US * 1e3, "right")
                cnt = b - a
                rep = np.repeat(np.arange(len(t0)), cnt)
                li = a[rep] + (np.arange(int(cnt.sum())) - np.repeat(np.cumsum(cnt) - cnt, cnt))
                diffs.append(Lt[li] - t0[rep])
                charges.append(Lq[li])
                in_walk.append(walk[rep])
        runs.append({"index": i, "run": p, "name": meta["name"], "path": path, "calibration": cal,
                     "group": os.path.realpath(cal), "span_s": float(meta["span_s"]),
                     "thresholds": meta["thresholds"], "note": meta["note"],
                     "middle_share": tuple(meta["middle_share"]), "poor": meta["poor"], "lyso": meta["lyso"],
                     "work": meta["work"], "chance": meta["chance"], "chance_ab": meta["chance_ab"],
                     "n_rows": int(meta["n_tracks"]), "columns": meta["columns"]})
    print(f"  partials: {made} made, {len(runs) - made} up to date")
    poor_any = {n for R in runs for n in R["poor"]}     # poor in any run of the set: poor in all (as L2 muons)
    poor_idx = [q.index for q in first.paddles if q.name in poor_any]
    for R in runs:
        R["poor_names"] = [first.paddles[i].name for i in poor_idx]
    medians = pair_medians(groups)
    sigma = early_width(groups, medians, poor_idx)
    n_cal = len(groups)
    del groups
    d_all = np.concatenate(diffs) if diffs else np.zeros(0)
    off = lyso_offset(d_all, n_off_tracks, args)
    walk_window(off, d_all, np.concatenate(charges) if charges else np.zeros(0),
                np.concatenate(in_walk) if in_walk else np.zeros(0, bool), n_walk_tracks, args)
    del diffs, charges, in_walk, d_all
    width = (off.get("walk") or {}).get("mean_width_ns", float("nan"))
    for R in runs:                      # chance LYSO events per track: the run's LYSO rate x the window's mean width
        L = R["lyso"]
        ok = L is not None and np.isfinite(L["span_s"]) and L["span_s"] > 0 and np.isfinite(width)
        R["chance_per_track"] = float(L["n"] / L["span_s"] * width * 1e-9) if ok else 0.0
    # pass 2: the flags, the LYSO matches, the counts and histograms; the rows kept to the end
    print("Pass 2 of 2: flags, LYSO matches, counts")
    sums = Sums(top, mid, bot, args)
    for R in runs:
        with np.load(R["path"]) as Z:
            T = {c: Z[f"T.{c}"] for c in R["columns"]}
            L = {c: Z[f"N.{c}"] for c in NEAR_COLS} if R["lyso"] is not None else None
        T["run"] = np.full(len(T["run"]), R["index"], dtype=T["run"].dtype)
        T["dt_tm_ns"] = flight_dt(T["tof_tm_ns"], T["s_tm_cm"], args.inv_beta_value)
        setting_flags(T, mid, args)
        glob_med, med = medians[R["group"]]
        centre_run(T, top, mid, glob_med, med, poor_idx, sigma, args)
        match_lyso(T, L, mid, off, args)
        live_geo(R, T, top, mid, lyso_obj)
        sums.add(R, ordered(T, R["columns"]))
    A = sums.table()
    results = report_and_save(out, runs, A, sums, sigma, n_cal, off, block, lyso_obj, first, top, mid, bot, args)
    write_root(out, A, runs, sums, off, sigma, first, args)
    foot = f"{mc.combined_name(runs_paths)}  ·  {first.name}  ·  muonic_select.py {VERSION}  ·  " \
           f"{datetime.date.today():%Y-%m-%d}"
    ctx = mc.PlotContext(out, foot)
    old = os.path.join(ctx.plots, "lyso_muon_signal.png")      # dropped in 0.4.4 (the user, 2026-12-16)
    if os.path.isfile(old):
        os.remove(old)
    plot_veto_share(ctx, sums, runs, top, mid, bot, args)
    plot_shapes(ctx, sums, args, f"hmip_{mid}", MIDDLE_BINS, "middle-layer signal (× the paddle's muon peak)",
                "middle_signal", "Signal in the middle layer: tracks without a bottom hit against those with one",
                f"Each sample scaled to one. Muons that stop in the 4 cm of Al are slow at the middle layer and "
                f"leave a bigger signal there; 'heavy' = ≥ {args.heavy_mip:g} muon peaks. The control (no bottom hit "
                "outside the block) is mostly muons the bottom layer missed. Saturated pulses count at their "
                "(too low) measured height.", cut=(args.heavy_mip, f"'heavy': ≥ {args.heavy_mip:g} muon peaks"))
    plot_shapes(ctx, sums, args, "dt_rel_ns", DT_BINS, "dt: late (+) or early (−) arrival in the middle "
                "layer (ns)", "time_of_flight", "Time of flight from the top to the middle layer",
                f"Each sample scaled to one. dt = (t_middle − t_top) − path × ⟨1/β⟩/c, minus the median of its (top, middle) "
                f"paddle pair, so the fast muons sit at 0 with the timing resolution (early side: "
                f"{sigma * mc.PS_PER_NS:.0f} ps); slow muons can only come late. 'Late' = dt > "
                f"{args.late_sigma:g} × {sigma * mc.PS_PER_NS:.0f} ps. The path term corrects inclined tracks' "
                f"longer path with ⟨1/β⟩ = {args.inv_beta_value:.4f}, the median of EXPACS sea-level muons through "
                f"the lab's lead (Geant4 lead scan), not β = 1.",
                cut=(args.late_sigma * sigma, f"'late': dt > {args.late_sigma:g} σ"))
    plot_top_view(ctx, sums, block, lyso_obj, first)
    plot_delayed(ctx, A, sums, runs, mid, bot, args)
    plot_offset(ctx, off)
    plot_walk(ctx, off)
    print(f"Plots: {len(ctx.made)} in {ctx.plots}")
    print(f"Results in {out}")
    return results


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", nargs="?", default=None, help="The run folder, its L1 folder, or a data file of the run")
    ap.add_argument("--multi", nargs="*", default=None, metavar="RUN", help=mc.MULTI_HELP)
    ap.add_argument("--out", default=None, help="Output folder (default: runNNNNN/L2/muonic, or the combined folder)")
    ap.add_argument("--bottom-sigma", type=float, default=0.0,
                    help="The line must meet the bottom layer this many of its own sigma inside the edges (0: its point inside; the control is matched in the same distance)")
    ap.add_argument("--outside-cm", type=float, default=2.0,
                    help="Control sample: the line meets the block's top face this far beyond its edge (2 cm)")
    ap.add_argument("--heavy-mip", type=float, default=1.6,
                    help="'Heavy': middle-layer signal of at least this many muon peaks (1.6)")
    ap.add_argument("--late-sigma", type=float, default=2.0,
                    help="'Late': dt beyond this many times the early side's width (2)")
    ap.add_argument("--offset-ns", type=float, default=None,
                    help="Board-8 offset t_LYSO - t_middle (ns); default: measured with the crossing tracks")
    ap.add_argument("--window-ns", type=float, default=None,
                    help="Half width of the prompt LYSO window (ns); default 3 sigma of the offset peak, >= 10 ns")
    ap.add_argument("--delayed-us", type=float, default=10.0, help="Delayed LYSO events up to this time (10 us)")
    ap.add_argument("--no-walk", action="store_true",
                    help="One prompt window for every LYSO event (until 0.4.8), not a later end for small pulses")
    ap.add_argument("--list", type=int, default=60, help="Candidates listed in the summary (60)")
    ap.add_argument("--all-rows", action="store_true",
                    help="muonic.root keeps every kept track, not only the candidates and the tracks with a "
                         "prompt LYSO event (the memory then grows with the runs)")
    ap.add_argument("--inv-beta", type=float, default=None,
                    help="<1/beta> of dt's path term; default: the median of EXPACS muons from the lead scan")
    ap.add_argument("--scan", default="/data/data/jiancheng/JC_local_data/leadscan_thick",
                    help="Geant4 lead scan folder (leadscan_t<cm>_E*.root) for <1/beta>")
    ap.add_argument("--lead", type=float, default=10.0, help="Lead roof of the lead scan, cm (10: the lab's)")
    ap.add_argument("--remake", action="store_true", help="Make every run's partial again, even if up to date")
    args = ap.parse_args()
    if args.multi is not None:
        runs = mc.select_runs(([args.run] if args.run else []) + args.multi, need="L1")
        out = mc.combined_out(runs, "L2/muonic", args.out) if len(runs) > 1 else \
            (args.out or os.path.join(mc.level_of(runs[0], "L2"), "muonic"))
    elif args.run:
        runs = [find_run(args.run)]
        out = args.out or os.path.join(mc.level_of(runs[0], "L2"), "muonic")
    else:
        sys.exit("ERROR: give the run (or several with --multi)")
    run(runs, os.path.realpath(out), args)


if __name__ == "__main__":
    main()
