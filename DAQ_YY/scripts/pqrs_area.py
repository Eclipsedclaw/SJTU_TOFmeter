#!/usr/bin/env python3
"""
pqrs_area.py

The LYSO pixel panel (20 x 20 crystals) is read out at its four corners P, Q, R, S (board 8, channels
10080..10083). This script is a Python port of PQRS_area.m (the MATLAB analysis in this folder). It runs on the raw
LYSO waveforms of DAQ_YY runs, to see the crystals in the flood map and the Lu-176 spectrum of every crystal.

Steps (for each run, and for all the given runs together when there are several):
  1. Waveforms. For every record of the four channels:
     baseline = mean of samples 0 .. trigger sample - 31;
     height   = highest sample (trigger -10 .. +80) - baseline;
     t50      = where the rising edge crosses half the height (interpolated);
     charge   = sum of (sample - baseline) x 2 ns (ADC x ns; no energy calibration yet) over the gate:
                --gate return (default): trigger sample - 20 .. 20 samples after the pulse is back at its
                baseline (the first sample after the peak whose 3-sample mean is <= 0); the LYSO pulses come back
                ~150 samples after the trigger, then swing ~18 % of their height below the baseline, so the last
                20 samples take a little off. No return inside the record: CLIPPED; back, but the record ends
                within the 20 samples after: summed to its end (part of the dip missing, about 1 % of the charge
                or less; counted per channel in the summary);
                --gate t50 (before 2026-12-12): t50 - 20 .. t50 + 95 samples;
     time     = ttt x 2 ns + (t50 - trigger sample) x 2 ns.
     The trigger sample is 2 x pulse_pre from the run's .conf; pulses are positive or negative as its pulsePolarity.
     Speed (1.5.1): the loop is compiled with optimisation (#pragma cling optimize(2)) and the four corners are
     read side by side in READ_THREADS threads; the plots are drawn in PLOT_PROCS forked processes. A 30-min run:
     85 s -> 32 s, the same numbers and plots.
     File by file (1.7.0): with the setup's ID map a run's files are read one after the other (the next one is read
     while a file's events are built and written), so the memory no longer grows with the run (a multi-thread DAQ
     run: 18 files, ~66 million LYSO records, ~30 GB; before 1.7.0 all its records were in memory at once and the
     step was killed for want of memory). The events that a record of the next file could still join (those ending
     less than the window before the earliest time that file can bring) wait for it; every number, plot and event
     is the same as when the whole run is read at once. 1.7.1: a corner without records in some files no longer
     holds the other corners' events back; the temporary tree of a killed run is removed at the next run.
     Reduced runs (1.7.2): a run that reduce_run.py reduced (runNNNNN/reduction.json: its raw files keep only the TOF
     events with a two-end hit and the LYSO records near them, its lyso_events.root only the LYSO events near them)
     is never analysed again: its results and partial files stay as made from the full data, the combined analysis
     adds up its partials as they are (an ID map, gate, window or energy range that differs from theirs stops it),
     and --freeze and --build-id-map refuse it.
     From the .dat files (1.8.0): while direct_run.py analyses a run straight from its .dat files
     (runNNNNN/direct_run.json; its root/ then holds only the TOF channels, for L0), the LYSO records are read from
     the .dat files, each file once for its four corners (pqrs::measure_dat), with the same per-record code as from a
     ROOT file (pqrs::measure_one), so every number is the same; lyso_events.root keeps the names of the run's ROOT
     files, its partial_records.npz the .dat files it was made from.
  2. Events. The four channels' records are sorted by time; a gap of more than --window ns starts a new event.
     The event's time (time_ns) is the earliest trigger stamp (ttt x 2 ns) of its corners; the mean of its clean
     corners' times above (time_t50_ns, the event time before 1.5.0) has a second peak 15-20 ns late, from the
     pulses' second bump 60-100 ns after the first.
     An event is complete when each of the four channels is in it exactly once with a clean record. Only complete
     events have a PQRS position.
  3. PQRS_area.m on the complete events, its steps in its order:
     s = P + Q + R + S (the corner charges: the energy);
     the position from the corner pulse heights hP..hS (since 1.6.0; before, from the charges):
       X = (hP + hQ - hR - hS) / h,  Y = (hP + hS - hQ - hR) / h,  h = hP + hQ + hR + hS.
       The heights do not depend on the charge gate, which ends at a different place for every corner and blurs a
       charge map: run 186 had spots 6.5 times denser than the gaps between them with heights, 3.8 with charges,
       and 387 crystals with a spot instead of 232;
     xx = floor((X + 1) x 256), yy = floor((Y + 1) x 256): the 512 x 512 flood map (rows xx, columns yy) of
       the events with s > en_min;
     crystal IDs: from the reference ID map of the run's setup (setups/<setup>_lyso_id_map.csv, made once from
       many runs by --build-id-map below, editable by hand): a map bin belongs to the nearest crystal spot closer
       than 0.75 x that spot's distance to its neighbours, else to no crystal. Crystals without a spot (a few in
       the outer ring) get no events. Without such a file, or with --own-map, the crystals come from this map
       itself (PQRS_area.m):
     crystal spots: the map divided by itself smoothed with sigma 160 bins (a flat field), then smoothed with
       sigma 1 (15 x 15, then 5 x 5). 400 times: take the highest bin, then zero a 17 x 17 box around it;
     order: the spot coordinates are scaled to 1..20 and matched one to one to the 20 x 20 grid, with the least
       total squared distance (MATLAB matchpairs);
     boundaries: midpoints between neighbouring spots, the crossing points of the lines through them, and the map
       edges outside; each map bin belongs to the crystal whose quadrilateral holds its centre (MATLAB poly2mask);
     spectra: each crystal's s in en_min..en_max (MATLAB: 2000..20000 in bins of 20);
       peak = its highest bin; a Gaussian is fitted over +-12 bins around it; resolution = FWHM / peak;
     counts per crystal: all events, and those within +-15 % of the crystal's peak.

Energy range: MATLAB's 2000..20000 are the vendor's units. Here en_max is the 99.5th percentile of s over the
complete events of all the runs given (rounded up to two digits). en_min = en_max / 10 and the bins are
en_max / 1000, the same ratios as in the MATLAB. --en-max, --en-min and --en-bin set them by hand.

Differences from PQRS_area.m (bugs there; the intended behaviour here):
  * One bin convention throughout. The MATLAB's first flood map (used to find the spots) is filled at (xx, yy) as
    1-based indices, but its crystal lookup uses (xx + 1, yy + 1): a one-bin shift (1/25 of a crystal).
  * The Gaussian fits use each crystal's own spectrum (the MATLAB indexes its 3-D spectrum array with two indices
    there), and the +-15 % window uses the crystal's own peak (the MATLAB takes the transposed crystal's peak).
  * Map bins on a boundary or outside every quadrilateral go to the crystal with the nearest spot; the MATLAB would
    stop with an index error. How many there are is in the summary.
  * Where two boundary lines are parallel (MATLAB: an error), their crossing point is replaced by the mean of the
    four midpoints.
  * The MATLAB's crystal plots of the peaks, resolutions, window counts and 16 fits were dropped in 1.6.0 (rough:
    the highest bin jumps between the Lu-176 humps; L3 lyso_energy fits each crystal properly). The peaks and fits
    are still in crystals.csv and the summary.
  * Charge axes in ADC x ns with x 10^3 at the axis' end, no "1000 ADC x ns" unit (1.6.1, the user's rule of 2026-12-14).

The reference crystal ID map (--build-id-map; was lyso_id_map.py until 1.6.0, extended by the run-186 study):
  1. Flood map: the complete events with s > en_min of the given runs (their LYSO/pqrs/lyso_events.root, positions
     from the corner heights hP..hS of the file, whatever pqrs_area.py version made it), summed.
  2. Spots: places at least 1.3 x denser than their surroundings (the map smoothed over 1 bin / the map smoothed
     over 8 bins), the densest within 9 x 9 bins, with at least 25 events within 4 bins; centre = the count-weighted
     mean of those bins. A spot with fewer events than 0.30 x the median of its 4 nearest spots is dropped (faint
     extra spots between two rows in the corners).
  3. Seeds: the crystals of the map being replaced (its 'positions: heights' header line), each moved to the
     nearest spot within 0.35 x its spacing, so every crystal keeps its number; spots placed by hand (source hand)
     stay where they are. Without such a map (or with --own-map): a lattice grown from the spot nearest the map
     centre (each empty site predicted from its neighbours, the best match first), fitted with a smooth polynomial
     (degree 4 in row and col) and matched one to one to the spots; numbered so that the map centre lies between
     rows and columns 10 and 11; only its inner 12 x 12 sites are kept as seeds (further out the squeezed rings
     fool the polynomial; run 186 from scratch: 379 of its 383 crystals numbered as the map below).
  4. Walks, repeated until nothing changes: every row and column with at least 3 crystals is followed outwards
     along its curve (a parabola through its crystals, a straight line with 3): the next spot is the nearest free
     one close to the line (0.35 x the spacing between lines), 0.45 .. 1.5 x the expected step away (the step of
     the parallel lines next to it, else its own last step). The numbers come from the order along the line, so the
     squeezed outer rings and the bent corners are followed.
  5. Checks (in the summary): along every row yy grows with the column, along every column xx with the row; each
     crystal against its neighbours' parallelogram (listed when off by more than 0.45 spacings).
  The file is never replaced without --force (the old one is kept as <name>.<date>.bak). Edit it by hand (move xx,
  yy, add or delete a line, source hand), then rerun pqrs_area.py on the runs: the runs are analysed again with the
  new map, and the combined folder's flood_spots, flood_grid and crystal_counts show it.

Usage (ROOT's environment, /usr/bin/python3):
    python3 pqrs_area.py 107
    python3 pqrs_area.py 102-107                  # each run, then all six together
    python3 pqrs_area.py 102-107 --combined-only
    python3 pqrs_area.py 107 --own-map            # the run's own 400 spots (PQRS_area.m), not the ID map
    python3 pqrs_area.py 186 --build-id-map --force   # the setup's ID map again from run 186 (old file kept)
Runs are given as numbers, ranges (102-107), comma lists or run folders (as --multi of the levels).

Output: one plot per file. For a run it goes to its LYSO/pqrs folder (runNNNNN/LYSO/pqrs, or
runNNNNN_analysis/LYSO/pqrs beside a run folder that cannot be written); for several runs together to
<data>/combined/runAAAAA-BBBBB/LYSO/pqrs (or --out). The crystal plots (flood_spots, flood_grid, crystal_counts)
are made only for the runs together (since 1.6.0; a run's own folder keeps the first four plots).
    summary.txt            the numbers
    lyso_events.root       tree 'events': every event of the run, complete or not (for the muon analysis); per run only.
                           Every complete event in a crystal's cell of the 512 x 512 map has a crystal (also below
                           en_min, where the spots blur): crystal = (row - 1) x 20 + col, 0 = none; crystal_map 3 =
                           the reference ID map, 1 = the run's own map, 2 = the map of all the runs given (a run with
                           too few events for its own); without an ID map only. xp_cm, yp_cm:
                           the crystal's centre in the panel's own frame, (row - 10.5) and (col - 10.5) x the pitch
                           (the setup's LYSO size / 20); +xp towards the P-Q edge (X > 0), +yp towards the P-S edge
                           (Y > 0). How the panel is turned in the setup's x, y is not known.
    crystals.csv           per crystal: counts, peak, fit, resolution
    channel_spectra.png    each channel's charge, all its clean records
    sum_spectrum.png       s of the complete events, en_min..en_max (the MATLAB histogram(en, 1000))
    sum_spectrum_full.png  s of the complete events, whole range (log scale)
    flood_map.png          the flood map
  the runs together only:
    flood_spots.png        the map with the crystal spots (ID map: its lattice, rows and columns numbered)
    flood_grid.png         the map with the crystal boundaries (ID map: each crystal's cell)
    crystal_counts.png     20 x 20 panel: events per crystal
  --build-id-map: setups/<setup>_lyso_id_map.csv (or --id-map), and in <data>/combined/<runs>/LYSO/pqrs (or --out)
    id_map_summary.txt and the three crystal plots above for the new map.
"""

import os

# One thread is plenty; keep numpy's BLAS from starting one per core.
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import datetime
import glob
import hashlib
import json
import math
import sys
import threading
import warnings
import zipfile
import zlib
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, os.pardir, "common")))
import muon_common as mc  # noqa: E402  (ROOT in batch mode, the plot style)
from muon_common import ROOT, Progress, INK, INK2, MUTED, SURFACE, SEQUENTIAL  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.path import Path  # noqa: E402

VERSION = "1.10.2"
READOUTS = ("P", "Q", "R", "S")
NPIX = 20                  # crystals per side (pixel = 20)
MAP = 512                  # flood map bins per side
CHUNK = 200_000            # tree entries per C++ call (one progress step)

def _threads(most=4):      # combine_run_analysis.sh --parallel N: DAQYY_PQRS_THREADS = 10/N - 1 (N runs share the cores)
    try:
        return max(1, min(most, int(os.environ.get("DAQYY_PQRS_THREADS", most))))
    except ValueError:
        return most


READ_THREADS = _threads()  # the four corners' trees are read side by side, one thread each (own TFile)
PLOT_PROCS = _threads()    # the plots are drawn side by side in this many forked processes (make_plots)
# waveforms, in samples (2 ns) from the trigger sample ref = 2 x pulse_pre
BASE_END = -30             # baseline: samples 0 .. ref + BASE_END - 1
PEAK_FROM, PEAK_TO = -10, 80
GATE_FROM, GATE_TO = -20, 95       # --gate t50: charge gate around t50, both ends included
RETURN_FROM, RETURN_AFTER = -20, 20  # --gate return: trigger sample - 20 .. back at the baseline + 20, both included
LONG_RECORD = 1000         # a longer record: the channel stayed over its threshold (a pile-up train)
MEASURE_VERSION = 1        # raise when measure_one changes: direct_run.py's saved measurements are made again
WINDOW_NS = 100.0
# PQRS_area.m
FLAT_SIGMA, FLAT_RADIUS = 160.0, 320   # imgaussfilt(M, 160): 2 ceil(2 sigma) + 1 = 641 taps
SMOOTH_SIGMA = 1.0
SMOOTH1_RADIUS = 7                     # imgaussfilt(M_flat, 1, 'FilterSize', 15)
SMOOTH2_RADIUS = 2                     # imgaussfilt(M_filtered, 1): 5 taps
DD1 = 8                                # half-width of the zeroed box
FIT_HALF = 12                          # tt
ENWIN = 0.15                           # enwin
N_EN_BINS = 1000                       # enmax2 / enbin
EN_PERCENTILE = 99.5
MIN_MAP_EVENTS = 16000                 # fewer complete events in the map: no crystal analysis (40 per crystal)
CLOSE_BINS = 15                        # two spots closer than this (resolved spots lie ~26 bins apart): one spot twice
ID_MAP_SUFFIX = "_lyso_id_map.csv"     # setups/<setup>_lyso_id_map.csv: the reference crystal ID map (--build-id-map)
ID_CELL = 0.75                         # a map bin belongs to its nearest spot closer than this x the spot's spacing
ID_POSITIONS = "positions: heights"    # the ID map's header line: its xx, yy come from the corner heights (1.6.0)
# --build-id-map (lyso_id_map.py 1.0.0 + the run-186 study, 2026-12-16)
SPOT_SMOOTH, SPOT_BACKGROUND, SPOT_BOX, SPOT_CONTRAST = 1.0, 8.0, 9, 1.3   # step 2: smoothed 1 / smoothed 8 > 1.3
SPOT_MIN_EVENTS, SPOT_R = 25, 4        # step 2: at least 25 events within 4 bins (also the centre's bins)
SPOT_WEAK = 0.30                       # step 2: fewer events than this x the median of the 4 nearest spots: dropped
SNAP = 0.35                            # step 3: a seed moves to the nearest spot within this x its spacing
GROW_TOL, GROW_DEGREE, GROW_INNER, GROW_ITER, GROW_SPAN = 0.45, 4, 6, 4, 12   # step 3 without a map (lyso_id_map)
GROW_KEEP = 6                          # step 3 without a map: seeds = the sites within 6 of the centre (rows 5-16;
                                       # run 186: 8, rows 3-18, numbered the squeezed outer columns wrong)
LINE_TOL, STEP_LO, STEP_HI, WALK_PASSES = 0.35, 0.45, 1.5, 10   # step 4
ODD_LIMIT = 0.45                       # step 5: off the neighbours' parallelogram by more than this x the spacing
# several runs one after the other (with an ID map): each run's sums in two small files beside its lyso_events.root
FROZEN_DIR = "frozen"                  # setups/frozen/<setup>.toml: [lyso] en_min, en_max, en_bin of every run (--freeze);
                                       # a subfolder: every *.toml in setups/ itself is taken for a setup file
PARTIAL_RECORDS = "partial_records.npz"   # the run's summary lines and channel charges (needs the raw records)
PARTIAL_EVENTS = "partial_events.npz"     # flood map, crystal spectra, sum spectra (from lyso_events.root, quick)
PARTIAL_VERSION = 3                    # 3: positions from the corner heights (1.6.0); 2: event time = earliest trigger
                                       # stamp (1.5.0); older lyso_events.root made again
RETIRED_PLOTS = ("crystal_counts_window.png", "crystal_peak.png", "crystal_resolution.png", "crystal_fits.png")
CRYSTAL_FILES = ("flood_spots.png", "flood_grid.png", "crystal_counts.png", "crystals.csv")   # removed when not made
Q_BIN = 10.0                           # channel charges of the partials: bins of 10 ADC x ns from 0
FREEZE_LOG_BIN = 1e-4                  # percentile of s over many runs: log bins of 0.01 %
DRIFT_LIMITS_PCT = (0.1, 1.5)          # % of the complete events above a frozen en_max outside this: drifted?

FLAG_SHORT, FLAG_NO_EDGE, FLAG_SATURATED, FLAG_CLIPPED, FLAG_LONG = 1, 2, 4, 8, 16
FLAGS = [
    (FLAG_SHORT, "SHORT", "record too short for the baseline or the peak search"),
    (FLAG_NO_EDGE, "NO_EDGE", "no pulse above the baseline, or no rising edge through half its height"),
    (FLAG_SATURATED, "SATURATED", "a sample at the ADC limits (0 or 16383)"),
    (FLAG_CLIPPED, "CLIPPED", "the charge gate runs past the end of the record (--gate return: the pulse is not "
                              "back at its baseline inside it)"),
    (FLAG_LONG, "LONG", f"record longer than {LONG_RECORD} samples (the channel stayed over its threshold)"),
]

CPP = r"""
#pragma cling optimize(2)
#include "TFile.h"
#include "TTree.h"
#include "TLeaf.h"
#include <string>
#include <vector>
#include <cmath>
#include <algorithm>
#include <cstdio>
namespace pqrs {
// The measured columns of one channel's records.
struct Cols {
  std::vector<ULong64_t> ttt, tbusy;
  std::vector<Int_t> nsamps, gend, flags;
  std::vector<Float_t> base, noise, height, t50;
  std::vector<Double_t> charge;
};
// One record measured (positive pulses for sign +1); buf holds its n samples, ns = its length as recorded (the body
// of both readers below, so a record gives the same numbers from its ROOT file and from its .dat file).
// mode 0: charge gate t50 + g0 .. t50 + g1; mode 1: ref + g0 .. g1 samples after the first sample past the peak whose
// 3-sample mean is <= 0 (the pulse back at its baseline); if those g1 samples run past the record's end, the sum
// stops there (not flagged). gend = the gate's planned last sample, maybe past the end (-1 without a charge).
inline void measure_one(const UShort_t* buf, int n, ULong64_t tt, ULong64_t tb, UInt_t ns, int ref, int nb, int sign,
                        int p0, int p1, int mode, int g0, int g1, int longrec, std::vector<double>& d, Cols& o)
{
    int f = 0, ge = -1;
    float b = NAN, rms = NAN, h = NAN, x = NAN;
    double q = NAN;
    if (n > longrec) f |= 16;
    if (nb < 4 || n <= nb || n < ref + p1 / 2) f |= 1;
    else {
      double s = 0, s2 = 0;
      for (int k = 0; k < nb; ++k) { s += buf[k]; s2 += double(buf[k]) * buf[k]; }
      const double bb = s / nb;
      b = bb;
      const double bb2 = bb * bb;                      // own statement: no fused multiply-add, same bits at -O2
      rms = std::sqrt(std::max(0.0, s2 / nb - bb2));
      d.resize(n);
      for (int k = 0; k < n; ++k) {
        d[k] = sign * (buf[k] - bb);
        if (buf[k] >= 16383 || buf[k] == 0) f |= 4;
      }
      const int a0 = std::max(0, ref + p0), a1 = std::min(n, ref + p1 + 1);
      int kp = a0;
      for (int k = a0; k < a1; ++k) if (d[k] > d[kp]) kp = k;
      h = d[kp];
      if (!(d[kp] > 0)) f |= 2;
      else {
        const double half = 0.5 * d[kp];
        int k = kp;
        while (k > 0 && d[k] >= half) --k;
        if (d[k] >= half) f |= 2;
        else {
          const double xx = k + (half - d[k]) / (d[k + 1] - d[k]);
          x = xx;
          int c0 = int(std::floor(xx)) + g0, c1 = int(std::floor(xx)) + g1;
          if (mode == 1) {
            int z = -1;
            for (int j = kp + 1; j + 1 < n; ++j)
              if (d[j - 1] + d[j] + d[j + 1] <= 0) { z = j; break; }
            c0 = ref + g0;
            if (z < 0) { c1 = n - 1; f |= 8; }         // not back at the baseline inside the record: CLIPPED
            else c1 = z + g1;                          // back: the 20 samples after may run past the end (kept)
            ge = (z < 0) ? -1 : c1;
            if (c1 > n - 1) c1 = n - 1;
          } else {
            ge = c1;
            if (c1 > n - 1) { c1 = n - 1; f |= 8; }
          }
          if (c0 < 0) c0 = 0;
          double sum = 0;
          for (int j = c0; j <= c1; ++j) sum += d[j];
          q = 2.0 * sum;
        }
      }
    }
    o.ttt.push_back(tt); o.tbusy.push_back(tb); o.nsamps.push_back((Int_t)ns);
    o.base.push_back(b); o.noise.push_back(rms); o.height.push_back(h); o.t50.push_back(x);
    o.charge.push_back(q); o.gend.push_back(ge); o.flags.push_back(f);
}
// Measures the waveforms of entries [first, last) of a raw2root_new channel tree.
Long64_t measure(TTree* t, Long64_t first, Long64_t last, int ref, int nb, int sign, int p0, int p1, int mode,
                 int g0, int g1, int longrec, Cols& o)
{
  t->SetBranchStatus("*", 0);
  const char* names[4] = {"ttt", "tbusy", "nsamps", "chdata"};
  for (auto nm : names) t->SetBranchStatus(nm, 1);
  ULong64_t tt = 0, tb = 0; UInt_t ns = 0;
  Int_t maxn = 0;
  if (TLeaf* lc = t->GetLeaf("nsamps")) maxn = lc->GetMaximum();
  if (maxn < 1) maxn = 1 << 16;
  std::vector<UShort_t> buf(maxn + 8);
  std::vector<double> d;
  t->SetBranchAddress("ttt", &tt);
  t->SetBranchAddress("tbusy", &tb);
  t->SetBranchAddress("nsamps", &ns);
  t->SetBranchAddress("chdata", buf.data());
  if (last > t->GetEntries()) last = t->GetEntries();
  for (Long64_t i = first; i < last; ++i) {
    t->GetEntry(i);
    measure_one(buf.data(), std::min((int)ns, maxn), tt, tb, ns, ref, nb, sign, p0, p1, mode, g0, g1, longrec, d, o);
  }
  t->ResetBranchAddresses();
  t->SetBranchStatus("*", 1);
  return last - first;
}
// The records of a testDAQ .dat file (each: a 4-byte word protocol << 24 | length in bytes, the 4-byte channel ID,
// ttt and tbusy (8 bytes each), then the samples, 2 bytes each), read as raw2root_new reads them: up to the first
// bad header, or the end of the last complete record. Calls fn(channel slot, record) for the channels in chans
// (every record is read whole: over the network the file comes whole anyway, and no seek drops the buffer).
struct DatRecord { ULong64_t tt, tb; UInt_t ns; const UShort_t* buf; };
template <typename F>
Long64_t read_dat(const char* path, const std::vector<int>& chans, F fn)
{
  FILE* fp = std::fopen(path, "rb");
  if (!fp) return -1;
  std::vector<char> io(1 << 24);
  std::setvbuf(fp, io.data(), _IOFBF, io.size());
  std::fseek(fp, 0, SEEK_END);
  const long fend = std::ftell(fp);
  if (fend < 0) { std::fclose(fp); return -1; }
  const unsigned long long fsize = fend;
  std::fseek(fp, 0, SEEK_SET);
  std::vector<UShort_t> buf(1 << 23);                 // a record has at most (2^24 - 1 - 24) / 2 samples
  unsigned long long pos = 0;
  Long64_t n = 0;
  bool ioerr = false;                                 // a read that failed (network, disk) is not the file's end
  while (pos + 24 <= fsize) {
    UInt_t hd[2]; ULong64_t tt = 0, tb = 0;
    if (std::fread(hd, 4, 2, fp) != 2 || std::fread(&tt, 8, 1, fp) != 1 || std::fread(&tb, 8, 1, fp) != 1) {
      ioerr = true;
      break;
    }
    const UInt_t proto = hd[0] >> 24, len = hd[0] & 0xFFFFFF;
    if ((proto != 0xB1 && proto != 0xB2) || len < 24 || pos + len > fsize) break;
    pos += len;
    const UInt_t size = len - 24;
    if (std::fread(buf.data(), 1, size, fp) != size) { ioerr = true; break; }
    const int board = (hd[1] - 10000) / 10;            // raw2root_new (and direct_run.py) stop at a bad channel id
    const int chn = (hd[1] - 10000) - (board * 10);
    if (!(chn >= 0 && chn <= 7)) break;
    int j = -1;
    for (size_t k = 0; k < chans.size(); ++k) if ((int)hd[1] == chans[k]) { j = (int)k; break; }
    if (j >= 0 && fn(j, DatRecord{tt, tb, size / 2, buf.data()})) ++n;
  }
  std::fclose(fp);
  return ioerr ? -1 : n;
}
// The LYSO channels chans of a .dat file measured in one reading (out[j]: channel chans[j]); at most maxrec records
// per channel (< 0: all). Returns the records measured, -1 if the file cannot be opened or read.
// path: a std::string made per call (1.10.1): cppyy keeps a Python str argument in a buffer of the function, and
// two threads measuring at once (GIL released) could swap their paths
Long64_t measure_dat(const std::string& path_s, const std::vector<int>& chans, const std::vector<int>& signs,
                     Long64_t maxrec, int ref, int nb, int p0, int p1, int mode, int g0, int g1, int longrec,
                     std::vector<Cols>& out)
{
  const char* path = path_s.c_str();
  out.assign(chans.size(), Cols());
  std::vector<Long64_t> taken(chans.size(), 0);
  std::vector<double> d;
  return read_dat(path, chans, [&](int j, const DatRecord& r) {
    if (maxrec >= 0 && taken[j] >= maxrec) return false;
    ++taken[j];
    measure_one(r.buf, (int)r.ns, r.tt, r.tb, r.ns, ref, nb, signs[j], p0, p1, mode, g0, g1, longrec, d, out[j]);
    return true;
  });
}
// Records and the first ttt of the channels chans in a .dat file.
Long64_t dat_counts(const char* path, const std::vector<int>& chans, std::vector<Long64_t>& n,
                    std::vector<ULong64_t>& first)
{
  n.assign(chans.size(), 0);
  first.assign(chans.size(), 0);
  return read_dat(path, chans, [&](int j, const DatRecord& r) {
    if (n[j]++ == 0) first[j] = r.tt;
    return true;
  });
}
// The ttt of a channel tree's first entry: the channel's earliest record in the file (they come in time order).
ULong64_t first_ttt(TTree* t)
{
  ULong64_t tt = 0;
  if (t->GetEntries() < 1) return 0;
  t->SetBranchStatus("*", 0);
  t->SetBranchStatus("ttt", 1);
  t->SetBranchAddress("ttt", &tt);
  t->GetEntry(0);
  t->ResetBranchAddresses();
  t->SetBranchStatus("*", 1);
  return tt;
}
// lyso_events.root's tree written a slice of events at a time (analyse_run): the branches in the given order,
// types[k] 'D' (Double_t) or 'I' (Int_t); fill() takes a slice as two row-major tables, its D and its I columns.
struct Writer {
  TFile* f = nullptr;
  TTree* t = nullptr;
  std::vector<Double_t> d;
  std::vector<Int_t> iv;
  int nd = 0, ni = 0;
  bool open(const char* path, const char* name, int comp, const std::vector<std::string>& cols, const char* types)
  {
    const std::string ty(types);
    if (ty.size() != cols.size()) return false;
    f = TFile::Open(path, "RECREATE", "", comp);
    if (!f || f->IsZombie()) return false;
    for (char c : ty) { if (c == 'D') ++nd; else ++ni; }
    d.assign(nd, 0.0);                                  // sized before the branches take their addresses
    iv.assign(ni, 0);
    t = new TTree(name, name);
    int jd = 0, ji = 0;
    for (size_t k = 0; k < cols.size(); ++k) {
      const std::string leaf = cols[k] + (ty[k] == 'D' ? "/D" : "/I");
      if (ty[k] == 'D') t->Branch(cols[k].c_str(), &d[jd++], leaf.c_str());
      else t->Branch(cols[k].c_str(), &iv[ji++], leaf.c_str());
    }
    return true;
  }
  void fill(Long64_t n, const Double_t* D, const Int_t* I)
  {
    for (Long64_t r = 0; r < n; ++r) {
      for (int j = 0; j < nd; ++j) d[j] = D[r * nd + j];
      for (int j = 0; j < ni; ++j) iv[j] = I[r * ni + j];
      t->Fill();
    }
  }
  Long64_t close()
  {
    if (!f) return -1;
    f->cd();
    const Long64_t n = t->GetEntries();
    t->Write("", TObject::kOverwrite);
    f->Close();
    delete f;                                           // the tree goes with its file
    f = nullptr;
    t = nullptr;
    return n;
  }
};
}
"""
_declared = False


def declare():
    global _declared
    if not _declared:
        ROOT.EnableThreadSafety()                    # read_run measures the four corners in parallel threads
        if not ROOT.gInterpreter.Declare(CPP):
            sys.exit("ERROR: the C++ waveform reader did not compile")
        ROOT.pqrs.measure.__release_gil__ = True     # the threads run the C++ loop at the same time
        ROOT.pqrs.measure_dat.__release_gil__ = True
        ROOT.pqrs.Writer.fill.__release_gil__ = True  # the reading threads go on while a slice is written
        _declared = True


def as_array(vec, dtype):
    n = int(vec.size())
    return np.array([], dtype=dtype) if n == 0 else np.array(np.asarray(vec), dtype=dtype, copy=True)


def gate_text(gate, short=False):
    """The charge gate in words (short: for an axis label)."""
    if gate == "t50":
        return (f"gate t50 − {-GATE_FROM * 2} ns … t50 + {GATE_TO * 2} ns" if short else
                f"charge gate t50 {GATE_FROM:+d} .. t50 {GATE_TO:+d} samples ({(GATE_TO - GATE_FROM + 1) * 2} ns)")
    return (f"gate trigger − {-RETURN_FROM * 2} ns … back at baseline + {RETURN_AFTER * 2} ns" if short else
            f"charge gate from the trigger sample {RETURN_FROM:+d} to {RETURN_AFTER} samples after the pulse is back "
            f"at its baseline (the first sample after the peak whose 3-sample mean is <= 0; summed to the record's end "
            f"when it ends within those 20 samples)")


def flag_text(bits):
    names = [name for bit, name, _ in FLAGS if bits & bit]
    return "+".join(names) if names else "ok"


# =====================================================================
# 1. waveforms
# =====================================================================

def lyso_channels(args, path):
    """The P, Q, R, S channel IDs: --channels, else the LYSO detector of the run's setup file."""
    if args.channels:
        try:
            chans = [int(c) for c in args.channels.split(",")]
        except ValueError:
            sys.exit(f"ERROR: --channels takes four channel IDs separated by commas, not {args.channels!r}")
        if len(chans) != 4 or len(set(chans)) != 4:
            sys.exit("ERROR: --channels needs four different channel IDs: P, Q, R, S")
        return chans, "--channels"
    setup = mc.choose_setup(args.setup, path)
    det = getattr(setup, "detectors", {}).get("LYSO", {})
    if any(k not in det for k in READOUTS):
        sys.exit(f"ERROR: the setup {setup.path} has no LYSO detector with readouts P, Q, R, S; "
                 "give the channels with --channels")
    return [int(det[k]) for k in READOUTS], os.path.basename(setup.path)


MEASURED = {"ttt": np.uint64, "tbusy": np.uint64, "nsamps": np.int32, "base": np.float32, "noise": np.float32,
            "height": np.float32, "t50": np.float32, "charge": np.float64, "gend": np.int32, "flags": np.int32}


def run_meta(folder, args):
    """What read_run knows of a run before its records: files, entries and first ttt per channel and file, .conf."""
    declare()
    mc.refuse_reduced(folder, "pqrs_area.py's LYSO analysis of the run")
    rf = mc.run_files(folder)
    mc.check_run_files(rf) if hasattr(mc, "check_run_files") else None
    direct = mc.direct_of(rf.folder)               # 1.8.0: the LYSO records from the .dat files (direct_run.py)
    dats = [dat_of(p) for p in rf.files] if direct is not None else None
    if dats is not None:
        gone = [os.path.basename(d) for d in dats if not os.path.isfile(d)]
        if gone:
            sys.exit(f"ERROR: {os.path.basename(rf.folder)}: direct_run.py left only the TOF channels in root/ and "
                     f"{len(gone)} .dat file(s) are gone ({', '.join(gone[:2])}...): the LYSO records cannot be read")
        print(f"LYSO records from the {len(dats)} .dat file(s) ({mc.DIRECT_FILE}: root/ holds the TOF channels only)")
    file_ids = [file_id(p) for p in (dats or rf.files)]  # the key of partial_records: the files as they were read
    conf, ref, nb, chans, chan_source, signs = measure_setup(rf.first, args)
    counts, firsts = [], []
    for fi, path in enumerate(rf.files):
        if dats is not None:
            n, ft = dat_counts(direct, dats[fi], chans, args.max_records)
            counts.append(n)
            firsts.append(ft)
            continue
        f = ROOT.TFile.Open(path)
        if not f or f.IsZombie():
            sys.exit(f"ERROR: cannot open {path}")
        n, ft = {}, {}
        for c in chans:
            t = f.Get(f"ch{c}")
            n[c] = int(t.GetEntries()) if t else 0
            if args.max_records:
                n[c] = min(n[c], args.max_records)
            ft[c] = int(ROOT.pqrs.first_ttt(t)) if n[c] else None
        f.Close()
        counts.append(n)
        firsts.append(ft)
    return argparse.Namespace(name=os.path.basename(os.path.normpath(rf.folder)), folder=rf.folder,
                              files=list(rf.files), counts=counts, first_ttt=firsts, conf=conf, ref=ref, nb=nb,
                              chans=chans, chan_source=chan_source, signs=signs, file_ids=file_ids, dats=dats,
                              dat_lock=[threading.Lock() for _ in rf.files], dat_got={})


def measure_setup(first, args):
    """What the measuring needs for a run (its first raw file): .conf, reference and baseline samples, the four
    channels (and where they come from) and their pulse signs (also direct_run.py's, which measures the .dat files
    while it converts them)."""
    conf = mc.read_conf(first)
    if conf is None or conf.pulse_pre is None:
        sys.exit(f"ERROR: no .conf with pulse_pre for {first}")
    ref = 2 * conf.pulse_pre
    nb = ref + BASE_END
    if nb < 4:
        sys.exit(f"ERROR: pulse_pre {conf.pulse_pre} leaves no baseline before the LYSO pulses")
    chans, chan_source = lyso_channels(args, first)
    signs = [-1 if conf.positive(c) is False else 1 for c in chans]
    return conf, ref, nb, chans, chan_source, signs


def measured_path(dat):
    """direct_run.py's measurement of a .dat file's LYSO channels: <run>/direct_work/<name>.measured.npz."""
    run = os.path.dirname(os.path.dirname(dat))
    return os.path.join(run, mc.DIRECT_WORK, os.path.basename(dat)[:-4] + ".measured.npz")


def measured_key(dat, chans, signs, ref, nb, args):
    """Everything a .dat file's measured LYSO columns depend on (a change: measured again)."""
    return {"version": MEASURE_VERSION, "dat": file_id(dat), "chans": [int(c) for c in chans],
            "signs": [int(x) for x in signs], "ref": int(ref), "nb": int(nb), "max_records": args.max_records,
            "gate": args.gate, "consts": [PEAK_FROM, PEAK_TO, GATE_FROM, GATE_TO, RETURN_FROM, RETURN_AFTER,
                                          LONG_RECORD]}


def measure_file(dat, chans, signs, ref, nb, args):
    """The four channels of a .dat file measured in one reading: {channel: {column: array}} (pqrs::measure_dat)."""
    declare()
    mode, g0, g1 = (1, RETURN_FROM, RETURN_AFTER) if args.gate == "return" else (0, GATE_FROM, GATE_TO)
    out = ROOT.std.vector["pqrs::Cols"]()
    if ROOT.pqrs.measure_dat(ROOT.std.string(dat), ROOT.std.vector["int"]([int(c) for c in chans]),
                             ROOT.std.vector["int"]([int(x) for x in signs]), args.max_records or -1, int(ref),
                             int(nb), PEAK_FROM, PEAK_TO, mode, g0, g1, LONG_RECORD, out) < 0:
        sys.exit(f"ERROR: cannot read {dat}")
    got = {int(ch): {k: as_array(getattr(out[j], k), MEASURED[k]) for k in MEASURED} for j, ch in enumerate(chans)}
    del out
    return got


def save_measured(path, key, got):
    tmp = f"{path[:-4]}.{os.getpid()}.tmp.npz"
    np.savez(tmp, key=np.array(json.dumps(key)), **{f"ch{c}.{k}": v for c, d in got.items() for k, v in d.items()})
    os.replace(tmp, path)


def load_measured(path, key):
    """The saved measurement if it was made with this key, else None. Once loaded, its pages leave the page cache
    (1.10.2): read only this once, a run's ~4.6 GB would push out pages other steps still need (L0's root/ files, the
    other run's measurements)."""
    try:
        with np.load(path, allow_pickle=False) as z:
            if json.loads(str(z["key"])) != key:
                return None
            got = {}
            for name in z.files:
                if name != "key":
                    c, k = name[2:].split(".", 1)
                    got.setdefault(int(c), {})[k] = z[name]
    except (OSError, ValueError, KeyError, EOFError, zipfile.BadZipFile, zlib.error):
        return None
    try:
        fd = os.open(path, os.O_RDONLY)
        try:
            os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_DONTNEED)
        finally:
            os.close(fd)
    except OSError:
        pass
    return got


def dat_of(root_path):
    """The .dat file of a run's ROOT file (runNNNNN/dat/<name>.dat)."""
    stem = os.path.splitext(os.path.basename(root_path))[0]
    return os.path.join(os.path.dirname(os.path.dirname(root_path)), "dat", stem + ".dat")


def dat_counts(direct, dat, chans, max_records):
    """Records and first ttt per LYSO channel of a .dat file: from direct_run.json where it describes this very file,
    else from the file's headers."""
    f = (direct.get("files") or {}).get(os.path.splitext(os.path.basename(dat))[0]) or {}
    if f.get("dat") == file_id(dat) and not f.get("damaged"):
        ch = f.get("channels") or {}
        n = {c: int(ch.get(str(c), [0])[0]) for c in chans}
        ft = {c: (int(ch[str(c)][1]) if n[c] else None) for c in chans}
    else:
        vn, vf = ROOT.std.vector["Long64_t"](), ROOT.std.vector["ULong64_t"]()
        if ROOT.pqrs.dat_counts(dat, ROOT.std.vector["int"](chans), vn, vf) < 0:
            sys.exit(f"ERROR: cannot read {dat}")
        n = {c: int(vn[j]) for j, c in enumerate(chans)}
        ft = {c: (int(vf[j]) if n[c] else None) for j, c in enumerate(chans)}
    if max_records:
        n = {c: min(v, max_records) for c, v in n.items()}
    return n, ft


def dat_job(meta, args, fi, c):
    """Channel c of file fi from its .dat file: the file is read once for its four channels (the first of their jobs
    reads it; the others take their part)."""
    with meta.dat_lock[fi]:
        got = meta.dat_got.get(fi)
        if got is None:                            # 1.9.0: measured by direct_run.py in its one reading, or now
            dat = meta.dats[fi]
            got = load_measured(measured_path(dat), measured_key(dat, meta.chans, meta.signs, meta.ref, meta.nb, args))
            if got is None:
                got = measure_file(dat, meta.chans, meta.signs, meta.ref, meta.nb, args)
            got = {ch: d for ch, d in got.items() if meta.counts[fi][ch]}   # a channel without records: no job
            for ch, d in got.items():
                if len(d["ttt"]) != meta.counts[fi][ch]:
                    sys.exit(f"ERROR: {os.path.basename(dat)}: ch{ch} has {len(d['ttt']):,} records, "
                             f"{meta.counts[fi][ch]:,} expected (the .dat file changed?)")
            meta.dat_got[fi] = got
        res = got.pop(c)
        if not got:
            del meta.dat_got[fi]
    return res


def measure_job(meta, args, job, bar, lock):
    """One channel of one file measured (pqrs::measure), in its own TFile (the threads share no ROOT object).
    job = (file index, path, channel, sign, entries)."""
    fi, path, c, sign, n_c = job
    if meta.dats is not None:                      # 1.8.0: from the .dat file
        out = dat_job(meta, args, fi, c)
        with lock:
            bar.update(n_c, note=f"ch{c} file {fi}")
        return out
    mode, g0, g1 = (1, RETURN_FROM, RETURN_AFTER) if args.gate == "return" else (0, GATE_FROM, GATE_TO)
    f = ROOT.TFile.Open(path)
    t = f.Get(f"ch{c}")
    v = ROOT.pqrs.Cols()
    for start in range(0, n_c, CHUNK):
        stop = min(start + CHUNK, n_c)
        ROOT.pqrs.measure(t, start, stop, meta.ref, meta.nb, sign, PEAK_FROM, PEAK_TO, mode, g0, g1, LONG_RECORD, v)
        with lock:
            bar.update(stop - start, note=f"ch{c} file {fi}")
    out = {k: as_array(getattr(v, k), MEASURED[k]) for k in MEASURED}
    f.Close()
    return out


def record_times(d, ref):
    """time = ttt x 2 ns + (t50 - trigger sample) x 2 ns (the trigger stamp alone where t50 is NaN)."""
    rel = np.where(np.isfinite(d["t50"]), d["t50"] - ref, 0.0)
    return d["ttt"].astype(np.int64).astype(np.float64) * mc.NS_PER_TICK + rel.astype(np.float64) * mc.NS_PER_SAMPLE


def read_run(folder, args):
    """Every record of the four LYSO channels of one run, measured, all in memory (without an ID map: main_in_memory;
    with one, analyse_run reads the run file by file). Returns a namespace (see the end)."""
    meta = run_meta(folder, args)
    chans = meta.chans
    total = sum(sum(n.values()) for n in meta.counts)
    cols = {c: {k: [] for k in tuple(MEASURED) + ("file",)} for c in chans}
    bar = Progress(f"Reading {meta.name}", total)
    lock = threading.Lock()
    jobs = [(fi, path, c, sign, n[c]) for fi, (path, n) in enumerate(zip(meta.files, meta.counts))
            for c, sign in zip(chans, meta.signs) if n[c]]
    with ThreadPoolExecutor(max_workers=READ_THREADS) as pool:
        done = list(pool.map(lambda job: measure_job(meta, args, job, bar, lock), jobs))   # file by file, P Q R S
    for (fi, _, c, _, _), out in zip(jobs, done):
        for k, a in out.items():
            cols[c][k].append(a)
        cols[c]["file"].append(np.full(len(out["ttt"]), fi, np.int16))
    bar.close()
    if not any(len(a) for c in chans for a in cols[c]["ttt"]):
        sys.exit(f"ERROR: {meta.name}: no record in the LYSO channels " + ", ".join(f"ch{c}" for c in chans))
    chan = {}
    for c in chans:
        d = {k: (np.concatenate(a) if a else np.zeros(0, MEASURED.get(k, np.int16))) for k, a in cols[c].items()}
        ttt = d["ttt"].astype(np.int64)
        if len(ttt) and np.any(np.diff(ttt) < 0):
            print(f"WARNING: ch{c}: ttt goes back {int((np.diff(ttt) < 0).sum())} time(s) inside the run "
                  "(a counter reset?): the event building needs time-ordered records")
        d["t"] = record_times(d, meta.ref)
        chan[c] = d
    first = min(int(chan[c]["ttt"].min()) for c in chans if len(chan[c]["ttt"]))
    last = max(int(chan[c]["ttt"].max()) for c in chans if len(chan[c]["ttt"]))
    span_s = (last - first) * mc.NS_PER_TICK * 1e-9
    busy = {}
    for c in chans:
        tb = chan[c]["tbusy"].astype(np.int64)
        busy[c] = float((tb[-1] - tb[0]) * mc.NS_PER_BUSY_TICK * 1e-9 / span_s) if len(tb) > 1 and span_s > 0 else 0.0
    return argparse.Namespace(**vars(meta), chan=chan, span_s=span_s, ttt_first=first, busy=busy)


# =====================================================================
# 2. events
# =====================================================================

def build_events(run, window):
    """The four channels' records grouped in time: a gap of more than `window` ns starts a new event."""
    chans = run.chans
    t = np.concatenate([run.chan[c]["t"] for c in chans])
    k = np.concatenate([np.full(len(run.chan[c]["t"]), j, np.int8) for j, c in enumerate(chans)])
    r = np.concatenate([np.arange(len(run.chan[c]["t"])) for c in chans])
    order = np.lexsort((k, t))
    t, k, r = t[order], k[order], r[order]
    new = np.r_[True, np.diff(t) > window] if len(t) else np.zeros(0, bool)
    eid = np.cumsum(new) - 1
    n_ev = int(eid[-1]) + 1 if len(eid) else 0
    start = np.nonzero(new)[0]
    counts = np.bincount(eid * 4 + k, minlength=4 * n_ev).reshape(n_ev, 4).astype(np.int32)
    key = eid.astype(np.int64) * 4 + k
    uniq, first_idx = np.unique(key, return_index=True)
    rec = np.full(n_ev * 4, -1, np.int64)
    rec[uniq] = r[first_idx]                         # the first record of each channel in the event
    rec = rec.reshape(n_ev, 4)
    ev = {"counts": counts, "rec": rec,
          "t_first": t[start] if n_ev else np.zeros(0),
          "spread": (np.maximum.reduceat(t, start) - t[start]) if n_ev else np.zeros(0)}
    for name in ("charge", "height", "t", "flags"):
        out = np.full((n_ev, 4), np.nan if name != "flags" else -1,
                      dtype=np.float64 if name != "flags" else np.int32)
        for j, c in enumerate(chans):
            has = rec[:, j] >= 0
            out[has, j] = run.chan[c][name][rec[has, j]]
        ev[name] = out
    clean = (ev["flags"] == 0) & np.isfinite(ev["charge"])
    ev["complete"] = (counts == 1).all(axis=1) & clean.all(axis=1)
    # the event's time: the earliest trigger stamp of its corners (since 1.5.0). The mean of the clean corners' t50
    # (before) had two peaks against the paddles: big corners reach half height later, and a second bump 60-100 ns
    # after the first moves a small corner's t50 40-80 ns late. Kept as time_t50 to compare.
    stamp = np.full((n_ev, 4), np.inf)
    for j, c in enumerate(chans):
        has = rec[:, j] >= 0
        stamp[has, j] = run.chan[c]["ttt"][rec[has, j]].astype(np.float64) * mc.NS_PER_TICK
    ev["time"] = stamp.min(axis=1) if n_ev else np.zeros(0)
    with warnings.catch_warnings():                  # events without a clean record: the first record's time
        warnings.simplefilter("ignore", RuntimeWarning)
        ev["time_t50"] = np.where(clean.any(axis=1), np.nanmean(np.where(clean, ev["t"], np.nan), axis=1),
                                  ev["t_first"]) if n_ev else np.zeros(0)
    return ev


def flood_bins(hP, hQ, hR, hS, ok):
    """X, Y (NaN where not ok) and the flood-map bins xx, yy (-1) from the four corner heights (since 1.6.0):
    X = (hP + hQ - hR - hS) / h, Y = (hP + hS - hQ - hR) / h, h = hP + hQ + hR + hS."""
    with np.errstate(invalid="ignore", divide="ignore"):
        h = hP + hQ + hR + hS
        X = np.where(ok, (hP + hQ - hR - hS) / h, np.nan)
        Y = np.where(ok, (hP + hS - hQ - hR) / h, np.nan)
    xx = np.full(len(X), -1, np.int64)
    yy = np.full(len(X), -1, np.int64)
    good = np.isfinite(X) & np.isfinite(Y)
    xx[good] = np.floor((X[good] + 1) * 256).astype(np.int64)
    yy[good] = np.floor((Y[good] + 1) * 256).astype(np.int64)
    return X, Y, xx, yy


def pqrs_position(ev):
    """s (the corner charges), X, Y, xx, yy (the corner heights) of the complete events (NaN / -1 for the others)."""
    c = ev["complete"]
    with np.errstate(invalid="ignore"):
        s = np.where(c, ev["charge"].sum(axis=1), np.nan)
    X, Y, xx, yy = flood_bins(*(ev["height"][:, j].astype(np.float64) for j in range(4)), c)
    return s, X, Y, xx, yy


# =====================================================================
# 3. PQRS_area.m
# =====================================================================

def mround(v):
    """MATLAB round (halves away from zero)."""
    return np.sign(v) * np.floor(np.abs(v) + 0.5)


def imgaussfilt(img, sigma, radius):
    """MATLAB imgaussfilt(img, sigma[, 'FilterSize', 2 radius + 1]): a normalised Gaussian of 2 radius + 1 taps,
    'replicate' padding, applied along rows and columns."""
    x = np.arange(-radius, radius + 1, dtype=np.float64)
    k = np.exp(-x ** 2 / (2.0 * sigma ** 2))
    k /= k.sum()
    pad = np.pad(np.asarray(img, dtype=np.float64), radius, mode="edge")
    rows = np.empty((pad.shape[0], img.shape[1]))
    for i in range(pad.shape[0]):
        rows[i] = np.convolve(pad[i], k, mode="valid")
    out = np.empty(img.shape)
    for j in range(img.shape[1]):
        out[:, j] = np.convolve(rows[:, j], k, mode="valid")
    return out


def find_spots(countmap, n=NPIX * NPIX):
    """The crystal spots of PQRS_area.m: peakX (column) and peakY (row), MATLAB 1-based, in the order found."""
    M = countmap.astype(np.float64)
    M_smooth = imgaussfilt(M, FLAT_SIGMA, FLAT_RADIUS)
    M_flat = M / np.maximum(M_smooth, 1e-6)
    M_filtered = imgaussfilt(M_flat, SMOOTH_SIGMA, SMOOTH1_RADIUS)
    smooth = imgaussfilt(M_filtered, SMOOTH_SIGMA, SMOOTH2_RADIUS)
    temp = np.asfortranarray(smooth.copy())
    flat = temp.ravel(order="F")                      # a view: max(tempMap(:)) runs down the columns
    px, py = np.zeros(n), np.zeros(n)
    found = 0
    for i in range(n):
        lin = int(np.argmax(flat))
        if flat[lin] <= 0:
            break
        row, col = lin % MAP + 1, lin // MAP + 1
        dd = DD1 * 1.01 if (row - 256) ** 2 + (col - 256) ** 2 > 150 * 150 else DD1
        px[i], py[i] = col, row
        r0, r1 = int(mround(max(1, row - dd))), int(mround(min(MAP, row + dd)))
        c0, c1 = int(mround(max(1, col - dd))), int(mround(min(MAP, col + dd)))
        temp[r0 - 1:r1, c0 - 1:c1] = 0
        found += 1
    return px[:found], py[:found], smooth


def assignment(cost):
    """Least-cost one-to-one assignment of a square cost matrix (what MATLAB matchpairs returns when no pair is left
    unmatched): returns col[i], the column of row i. Shortest augmenting paths with potentials (Hungarian method)."""
    n = cost.shape[0]
    C = np.zeros((n + 1, n + 1))
    C[1:, 1:] = cost
    u, v = np.zeros(n + 1), np.zeros(n + 1)
    p = np.zeros(n + 1, dtype=np.int64)              # p[j]: the row matched to column j (0: none)
    way = np.zeros(n + 1, dtype=np.int64)
    for i in range(1, n + 1):
        p[0] = i
        j0 = 0
        minv = np.full(n + 1, np.inf)
        used = np.zeros(n + 1, dtype=bool)
        while True:
            used[j0] = True
            i0 = p[j0]
            cur = C[i0, 1:] - u[i0] - v[1:]
            free = ~used[1:]
            better = free & (cur < minv[1:])
            minv[1:][better] = cur[better]
            way[1:][better] = j0
            cand = np.where(free, minv[1:], np.inf)
            j1 = int(np.argmin(cand)) + 1
            delta = cand[j1 - 1]
            on = np.nonzero(used)[0]
            u[p[on]] += delta
            v[on] -= delta
            minv[1:][free] -= delta
            j0 = j1
            if p[j0] == 0:
                break
        while j0:
            j1 = way[j0]
            p[j0] = p[j1]
            j0 = j1
    col = np.zeros(n, dtype=np.int64)
    col[p[1:] - 1] = np.arange(n)
    return col


def sort_spots(px, py, N=NPIX):
    """BPET_area_sorting_Npixel: indexMatrix (N x N) of 1-based spot numbers, row = Y order, column = X order."""
    sx = (px - px.min()) / (px.max() - px.min()) * (N - 1) + 1
    sy = (py - py.min()) / (py.max() - py.min()) * (N - 1) + 1
    grid_r = np.tile(np.arange(1, N + 1), N)          # allGrid(:, 1) = gridR(:)
    grid_c = np.repeat(np.arange(1, N + 1), N)        # allGrid(:, 2) = gridC(:)
    cost = (sx[:, None] - grid_r[None, :]) ** 2 + (sy[:, None] - grid_c[None, :]) ** 2
    col = assignment(cost)
    final_row, final_col = grid_r[col], grid_c[col]
    index = np.zeros((N, N), dtype=np.int64)
    index[final_col - 1, final_row - 1] = np.arange(1, N * N + 1)
    return index, float(cost[np.arange(N * N), col].sum())


def get_node(A1, B1, A2, B2):
    """get_node of PQRS_area.m: where the line A1-B1 crosses the line A2-B2 (its branches kept, MATLAB's inf/NaN
    arithmetic included). None for parallel lines."""
    a1x, a1y, b1x, b1y = map(np.float64, (A1[0], A1[1], B1[0], B1[1]))
    a2x, a2y, b2x, b2y = map(np.float64, (A2[0], A2[1], B2[0], B2[1]))
    X = Y = None
    with np.errstate(divide="ignore", invalid="ignore"):
        if a1x == b1x:
            X = a1x
            k2 = (b2y - a2y) / (b2x - a2x)
            Y = k2 * X + (a2y - k2 * a2x)
        if a2x == b2x:
            X = a2x
            k1 = (b1y - a1y) / (b1x - a1x)
            Y = k1 * X + (a1y - k1 * a1x)
        if a1x != b1x:
            k1 = (b1y - a1y) / (b1x - a1x)
            k2 = (b2y - a2y) / (b2x - a2x)
            c1, c2 = a1y - k1 * a1x, a2y - k2 * a2x
            if k1 == k2:
                X = Y = None
            else:
                X = (c2 - c1) / (k1 - k2)
                Y = k1 * X + c1
    return X, Y


def boundaries(xc, yc, N=NPIX):
    """xpoint, ypoint ((N+1) x (N+1)): the corners of every crystal's quadrilateral, MATLAB image coordinates
    (x = column, y = row, 1-based, the map edges at 0.5 and 512). Also the number of crossing points replaced."""
    xmid1 = xc[:, :-1] / 2 + xc[:, 1:] / 2
    ymid1 = yc[:, :-1] / 2 + yc[:, 1:] / 2
    xmid2 = xc[:-1, :] / 2 + xc[1:, :] / 2
    ymid2 = yc[:-1, :] / 2 + yc[1:, :] / 2
    xnode, ynode = np.zeros((N - 1, N - 1)), np.zeros((N - 1, N - 1))
    replaced = 0
    for i in range(N - 1):
        for j in range(N - 1):
            X, Y = get_node((xmid1[i, j], ymid1[i, j]), (xmid1[i + 1, j], ymid1[i + 1, j]),
                            (xmid2[i, j], ymid2[i, j]), (xmid2[i, j + 1], ymid2[i, j + 1]))
            if X is None or not (np.isfinite(X) and np.isfinite(Y)):
                X = (xmid1[i, j] + xmid1[i + 1, j] + xmid2[i, j] + xmid2[i, j + 1]) / 4
                Y = (ymid1[i, j] + ymid1[i + 1, j] + ymid2[i, j] + ymid2[i, j + 1]) / 4
                replaced += 1
            xnode[i, j], ynode[i, j] = X, Y
    xpoint, ypoint = np.zeros((N + 1, N + 1)), np.zeros((N + 1, N + 1))
    xpoint[1:N, 1:N], ypoint[1:N, 1:N] = xnode, ynode
    xpoint[0, 1:N] = (xc[0, :-1] + xc[0, 1:]) / 2
    xpoint[N, 1:N] = (xc[N - 1, :-1] + xc[N - 1, 1:]) / 2
    ycc0 = (yc[:-1, 0] + yc[1:, 0]) / 2
    ycc1 = (yc[:-1, N - 1] + yc[1:, N - 1]) / 2
    xpoint[:, 0] = 0.5
    xpoint[:, N] = 512
    ypoint[1:N, 0] = ycc0
    ypoint[1:N, N] = ycc1
    ypoint[0, :] = 0.5
    ypoint[N, :] = 512
    return xpoint, ypoint, replaced


def crystal_lookup(xpoint, ypoint, xc, yc, N=NPIX):
    """The crystal of every map bin: lut[xx, yy] = (i - 1) N + j (1-based row band i, column band j), as the MATLAB's
    poly2mask areas (a later crystal overwrites an earlier one on shared bins). Bins in no quadrilateral go to the
    nearest spot; returns the table and how many bins that was."""
    lut = np.zeros((MAP, MAP), dtype=np.int64)
    for i in range(N):
        for j in range(N):
            xv = np.array([xpoint[i, j], xpoint[i + 1, j], xpoint[i + 1, j + 1], xpoint[i, j + 1]])
            yv = np.array([ypoint[i, j], ypoint[i + 1, j], ypoint[i + 1, j + 1], ypoint[i, j + 1]])
            c0, c1 = max(1, int(math.floor(xv.min()))), min(MAP, int(math.ceil(xv.max())))
            r0, r1 = max(1, int(math.floor(yv.min()))), min(MAP, int(math.ceil(yv.max())))
            if c1 < c0 or r1 < r0:
                continue
            cy, cx = np.mgrid[r0:r1 + 1, c0:c1 + 1]          # bin centres: x = column, y = row (1-based)
            inside = Path(np.column_stack([xv, yv])).contains_points(np.column_stack([cx.ravel(), cy.ravel()]))
            rows, cols = cy.ravel()[inside] - 1, cx.ravel()[inside] - 1
            lut[rows, cols] = i * N + j + 1
    empty = lut == 0
    n_empty = int(empty.sum())
    if n_empty:
        er, ec = np.nonzero(empty)
        sx, sy = xc.ravel() - 1, yc.ravel() - 1                # spot positions in 0-based bins (col, row)
        ids = np.arange(1, N * N + 1)                          # xc[i, j] belongs to crystal i N + j + 1
        for s in range(0, len(er), 20000):
            d2 = (ec[s:s + 20000, None] - sx[None, :]) ** 2 + (er[s:s + 20000, None] - sy[None, :]) ** 2
            lut[er[s:s + 20000], ec[s:s + 20000]] = ids[np.argmin(d2, axis=1)]
    return lut, n_empty


def id_map_path(args, run):
    """The reference crystal ID map of a run: --id-map, else setups/<setup>_lyso_id_map.csv next to the run's setup
    file; None when there is none or --own-map is given."""
    if getattr(args, "own_map", False):
        return None
    if getattr(args, "id_map", None):
        return os.path.abspath(os.path.expanduser(args.id_map))
    setup = mc.choose_setup(args.setup, run.files[0])
    path = os.path.splitext(setup.path)[0] + ID_MAP_SUFFIX
    return path if os.path.exists(path) else None


def id_lookup(row, col, xx, yy):
    """The crystal of every map bin: its nearest spot, if closer than ID_CELL x that spot's spacing (the mean distance
    to the spots of its neighbours at row +-1 and col +-1; the median spacing when it has none); else 0.
    Returns the table (MAP x MAP) and the spacings."""
    from scipy.spatial import cKDTree
    key = {(r, c): k for k, (r, c) in enumerate(zip(row, col))}
    sp = np.full(len(row), np.nan)
    for k, (r, c) in enumerate(zip(row, col)):
        d = [math.hypot(xx[k] - xx[m], yy[k] - yy[m]) for m in
             (key.get((r + a, c + b)) for a, b in ((1, 0), (-1, 0), (0, 1), (0, -1))) if m is not None]
        if d:
            sp[k] = float(np.mean(d))
    sp = np.where(np.isfinite(sp), sp, np.nanmedian(sp) if np.isfinite(sp).any() else 25.0)
    gx, gy = np.meshgrid(np.arange(MAP, dtype=np.float64), np.arange(MAP, dtype=np.float64), indexing="ij")
    dist, near = cKDTree(np.column_stack([xx, yy])).query(np.column_stack([gx.ravel(), gy.ravel()]))
    crystal = (np.asarray(row) - 1) * NPIX + np.asarray(col)
    lut = np.where(dist <= ID_CELL * sp[near], crystal[near], 0).reshape(MAP, MAP).astype(np.int64)
    return lut, sp


def read_id_map(path, heights_only=True):
    """A crystal ID map file (--build-id-map; '#' lines are comments; columns by name: row, col, xx, yy, and
    events, source if there). Returns a namespace: row, col, xx, yy, crystal, source (arrays), built (its 'built'
    comment line), heights (its '# positions: heights' line), path, lut (the crystal of every map bin) and spacing.
    A map without that line has charge positions (made before 1.6.0): an error unless heights_only is False."""
    import csv
    with open(path, "rb") as f:
        raw = f.read()
    lines = raw.decode("utf-8").splitlines()
    head = [ln[1:].strip() for ln in lines if ln.startswith("#")]
    heights = any(h.lower().startswith(ID_POSITIONS) for h in head)
    if heights_only and not heights:
        sys.exit(f"ERROR: {path} has no '# {ID_POSITIONS}' line: its spots are in the flood map of the corner "
                 "charges (made before pqrs_area.py 1.6.0), but the positions now come from the corner heights, so "
                 "its crystals would be wrong. Make the map again: pqrs_area.py <runs> --build-id-map --force (the old "
                 "file is kept as a dated copy)")
    body = [ln for ln in lines if ln.strip() and not ln.startswith("#")]
    rows = list(csv.DictReader(body))
    if not rows or not {"row", "col", "xx", "yy"} <= set(rows[0]):
        sys.exit(f"ERROR: {path}: needs the columns row, col, xx, yy (and a header line naming them)")
    try:
        row = np.array([int(r["row"]) for r in rows])
        col = np.array([int(r["col"]) for r in rows])
        xx = np.array([float(r["xx"]) for r in rows])
        yy = np.array([float(r["yy"]) for r in rows])
    except (TypeError, ValueError) as err:
        sys.exit(f"ERROR: {path}: a row, col, xx or yy that is not a number ({err})")
    bad = (row < 1) | (row > NPIX) | (col < 1) | (col > NPIX) | ~np.isfinite(xx) | ~np.isfinite(yy) | \
          (xx < 0) | (xx >= MAP) | (yy < 0) | (yy >= MAP)
    if bad.any():
        k = int(np.nonzero(bad)[0][0])
        sys.exit(f"ERROR: {path}: line with row {row[k]}, col {col[k]}, xx {xx[k]}, yy {yy[k]}: row and col must be "
                 f"1..{NPIX}, xx and yy 0..{MAP}")
    pairs = list(zip(row.tolist(), col.tolist()))
    if len(set(pairs)) != len(pairs):
        twice = sorted({p for p in pairs if pairs.count(p) > 1})
        sys.exit(f"ERROR: {path}: crystal(s) given twice (row, col): {twice}")
    lut, sp = id_lookup(row, col, xx, yy)
    return argparse.Namespace(path=path, row=row, col=col, xx=xx, yy=yy, crystal=(row - 1) * NPIX + col,
                              source=np.array([(r.get("source") or "auto").strip() for r in rows]),
                              built=next((h for h in head if h.lower().startswith("built")), ""), heights=heights,
                              lut=lut, spacing=sp, sha1=hashlib.sha1(raw).hexdigest())


def gauss1_fit(y):
    """MATLAB fit(x, y, 'gauss1') on x = 1..len(y): a1 exp(-((x - b1) / c1)^2), unweighted least squares (ROOT).
    Returns (a1, b1, c1, rsquare, rmse) or None."""
    n = len(y)
    if n < 3 or not np.any(y):
        return None
    x = np.arange(1, n + 1, dtype=np.float64)
    yy = np.asarray(y, dtype=np.float64)
    g = ROOT.TGraph(n, x, yy)
    f = ROOT.TF1("pqrs_gauss1", "[0]*exp(-((x-[1])/[2])^2)", 0.5, n + 0.5)
    w = yy / yy.sum()
    mean = float((w * x).sum())
    sd = float(np.sqrt(max((w * (x - mean) ** 2).sum(), 0.25)))
    f.SetParameters(float(yy.max()), float(x[int(np.argmax(yy))]), math.sqrt(2.0) * sd)
    res = g.Fit(f, "QN0S")
    if int(res) != 0:
        return None
    a1, b1, c1 = f.GetParameter(0), f.GetParameter(1), abs(f.GetParameter(2))
    if not (np.isfinite(a1) and np.isfinite(b1) and np.isfinite(c1)) or c1 <= 0:
        return None
    model = a1 * np.exp(-((x - b1) / c1) ** 2)
    sse = float(((yy - model) ** 2).sum())
    sst = float(((yy - yy.mean()) ** 2).sum())
    return a1, b1, c1, (1.0 - sse / sst) if sst > 0 else float("nan"), math.sqrt(sse / max(n - 3, 1))


def nice_up(v):
    """v rounded up to two significant digits."""
    if not (v > 0):
        return 1.0
    e = 10 ** (math.floor(math.log10(v)) - 1)
    return math.ceil(v / e) * e


def energy_range(s_all, args):
    s_all = s_all[np.isfinite(s_all) & (s_all > 0)]
    en_max = args.en_max or (nice_up(float(np.percentile(s_all, EN_PERCENTILE))) if len(s_all) else 1.0)
    en_min = args.en_min if args.en_min is not None else en_max / 10
    en_bin = args.en_bin or en_max / N_EN_BINS
    return float(en_min), float(en_max), float(en_bin)


def fit_crystals(res):
    """Each crystal's peak (its highest bin of res.spec, 1-based) and the Gaussian over +-FIT_HALF bins around it."""
    spec = res.spec
    nbins = spec.shape[1]
    res.peak = np.argmax(spec, axis=1) + 1                      # energy_peak (bins, 1-based)
    fits = []
    for c in range(NPIX * NPIX):
        pk = int(res.peak[c])
        s0, e0 = max(1, pk - FIT_HALF), min(nbins, pk + FIT_HALF)
        r = gauss1_fit(spec[c, s0 - 1:e0])
        fits.append((s0, e0, r))
    res.fits = fits
    res.fit_ok = np.array([r is not None for _, _, r in fits])
    res.c1 = np.array([r[2] if r else np.nan for _, _, r in fits])
    res.b1_abs = np.array([(s0 - 1 + r[1]) if r else np.nan for s0, _, r in fits])
    res.en_res = np.array([r[2] * 1.665 / res.peak[c] if r else 0.0 for c, (_, _, r) in enumerate(fits)])


def pqrs_area(s, xx, yy, en, idm=None):
    """PQRS_area.m on the complete events (s, xx, yy). en = (en_min, en_max, en_bin); idm: the reference ID map
    (read_id_map), else the crystals come from this map's own spots. Returns a namespace. (With an ID map the runs
    go through event_sums + res_from_sums instead, which give the same numbers from summable histograms.)"""
    en_min, en_max, en_bin = en
    res = argparse.Namespace(en_min=en_min, en_max=en_max, en_bin=en_bin, crystals=False, why="", idm=idm,
                             has=np.ones((NPIX, NPIX), dtype=bool))
    inmap = np.isfinite(s) & (s > en_min) & (xx >= 0) & (yy >= 0) & (xx < MAP) & (yy < MAP)
    res.n_map = int(inmap.sum())
    res.countmap = np.bincount(xx[inmap] * MAP + yy[inmap], minlength=MAP * MAP).reshape(MAP, MAP)
    res.en = s[np.isfinite(s) & (s > en_min) & (s < en_max)]
    if idm is not None:                             # the reference ID map: its spots and cells, any number of events
        res.px, res.py = idm.yy + 1.0, idm.xx + 1.0     # MATLAB 1-based (column, row), as find_spots
        res.xc, res.yc = np.full((NPIX, NPIX), np.nan), np.full((NPIX, NPIX), np.nan)
        res.xc[idm.row - 1, idm.col - 1], res.yc[idm.row - 1, idm.col - 1] = idm.yy + 1.0, idm.xx + 1.0
        res.has = np.isfinite(res.xc)
        res.lut = idm.lut
        if res.n_map < MIN_MAP_EVENTS:              # too few for spectra; the events still get the map's crystals
            res.why = (f"only {res.n_map} complete events in the flood map (fewer than {MIN_MAP_EVENTS}, "
                       f"{MIN_MAP_EVENTS // (NPIX * NPIX)} per crystal): no per-crystal spectra; the events' crystals "
                       f"come from the ID map {os.path.basename(idm.path)}")
            return res
    else:
        if res.n_map < MIN_MAP_EVENTS:
            res.why = (f"only {res.n_map} complete events in the flood map (fewer than {MIN_MAP_EVENTS}, "
                       f"{MIN_MAP_EVENTS // (NPIX * NPIX)} per crystal): no crystal analysis")
            return res
        px, py, res.smooth = find_spots(res.countmap)
        res.px, res.py = px, py
        if len(px) < NPIX * NPIX:
            res.why = f"only {len(px)} spots found before the smoothed map ran out of positive bins: no crystal analysis"
            return res
        res.index, res.sort_cost = sort_spots(px, py)
        xc, yc = px[res.index - 1], py[res.index - 1]
        res.xc, res.yc = xc, yc
        res.xpoint, res.ypoint, res.nodes_replaced = boundaries(xc, yc)
        res.lut, res.bins_unassigned = crystal_lookup(res.xpoint, res.ypoint, xc, yc)
    # spectra: en1 = round(s / enbin), en_min < s < en_max
    nbins = int(round(en_max / en_bin))
    pix = np.zeros(len(s), dtype=np.int64)
    pix[inmap] = res.lut[xx[inmap], yy[inmap]]
    res.pix = pix
    sel = (pix > 0) & (s > en_min) & (s < en_max)
    en1 = np.clip(mround(s[sel] / en_bin).astype(np.int64), 1, nbins)
    spec = np.zeros((NPIX * NPIX, nbins), dtype=np.int64)
    np.add.at(spec, (pix[sel] - 1, en1 - 1), 1)
    res.spec = spec
    fit_crystals(res)
    # counts per crystal: all (sc1) and within +-15 % of the crystal's own peak (sc2)
    inc = inmap & (pix > 0)                         # events in the map with a crystal (ID map: not all)
    res.n_none = int((inmap & (pix == 0)).sum())
    res.sc1 = np.bincount(pix[inc] - 1, minlength=NPIX * NPIX).reshape(NPIX, NPIX)
    pk_en = res.peak * en_bin
    inwin = inc.copy()
    inwin[inc] = (s[inc] > pk_en[pix[inc] - 1] * (1 - ENWIN)) & (s[inc] < pk_en[pix[inc] - 1] * (1 + ENWIN))
    res.sc2 = np.bincount(pix[inwin] - 1, minlength=NPIX * NPIX).reshape(NPIX, NPIX)
    res.crystals = True
    return res


# =====================================================================
# plots (one per file)
# =====================================================================

def crystal_warning(res):
    """The warning every per-crystal result carries: the flood map resolves fewer spots than the panel has crystals."""
    if res.idm is not None:
        n = int(res.has.sum())
        return (f"Crystal IDs from the reference map {os.path.basename(res.idm.path)}: {n} of the {NPIX * NPIX} "
                "crystals have a spot" + (". The others are not resolved in the flood map (outer ring), so they get "
                                          "no events." if n < NPIX * NPIX else "."))
    d = np.hypot(res.px[:, None] - res.px[None, :], res.py[:, None] - res.py[None, :])
    np.fill_diagonal(d, np.inf)
    close = int((d.min(axis=1) < CLOSE_BINS).sum())
    return (f"Rough: the map's own {len(res.px)} spots (PQRS_area.m always takes {NPIX * NPIX}, also where the map "
            f"resolves fewer; pqrs_area.py --build-id-map makes a reference map of the crystals seen); {close} of them "
            f"have another one closer than {CLOSE_BINS} bins (resolved spots lie about 20-26 bins apart), so crystals "
            "are mixed up, mostly near the edge.")


def finish(fig, ax, path, note, foot):
    if note:
        mc.caption(ax, note.rstrip())
    mc.footer(fig, foot)
    mc.save_figure(fig, path)


def points_counts(ax, counts, edges, label="data"):
    """mc.points for counts already in bins: points with approximate Poisson 68 % error bars, empty bins left out."""
    centres = 0.5 * (edges[1:] + edges[:-1])
    down, up = mc.poisson_band(counts)
    m = counts > 0
    ax.errorbar(centres[m], counts[m], yerr=[down[m], up[m]], fmt="o", ms=4, color=INK, mec=SURFACE,
                mew=1.0, elinewidth=0.9, capsize=0, label=label, zorder=4)


def kilo_x(ax):
    """A charge axis in ADC x ns: tick labels in thousands, x 10^3 at the axis' end (no "1000 ADC x ns" unit)."""
    ax.ticklabel_format(axis="x", style="sci", scilimits=(3, 3), useMathText=True)
    ax.xaxis.get_offset_text().set_color(INK2)          # as the tick labels (it takes the ticks' light colour)


def plot_channel_spectra(qh, chans, path, foot, gate):
    """qh: per channel the clean records' charges in Q_BIN bins from 0 ('hist') and how many lie below 0 ('neg').
    Up to the 99.9th percentile of all of them, in ~300 bins of a whole number of Q_BIN."""
    fig, ax = plt.subplots(figsize=(6.6, 4.2))
    tot, below = np.zeros(0, np.int64), 0
    for h in qh:
        tot, below = add_hist(tot, h["hist"]), below + h["neg"]
    hi = hist_percentile(tot, below, 0.999, Q_BIN) if int(tot.sum()) + below else 1.0
    step = max(1, int(round(hi / 300 / Q_BIN)))
    w = step * Q_BIN
    edges = np.arange(max(1, int(math.ceil(hi / w))) + 1) * w
    for j, (h, c) in enumerate(zip(qh, chans)):
        centres = (np.arange(len(h["hist"])) + 0.5) * Q_BIN
        mc.stairs(ax, centres, edges, mc.CATEGORICAL[j], weights=h["hist"], wash=False,
                  label=f"{READOUTS[j]} = ch{c}  ({int(h['hist'].sum()) + h['neg']:,} records)")
    ax.set_yscale("log")
    ax.set_xlim(0, edges[-1])
    kilo_x(ax)
    ax.set_xlabel(f"charge (ADC × ns), {gate_text(gate, short=True)}")
    ax.set_ylabel(f"records per {w:,.0f} ADC × ns")
    ax.legend(loc="upper right")
    mc.title(ax, "LYSO corner channels: charge of every clean record")
    finish(fig, ax, path, "Each channel triggers on its own threshold, so these spectra include records whose event "
           "the other corners missed. No energy calibration yet.", foot)


def plot_sum_spectrum(res, path, foot, full=False):
    """From the sums of spectra_sums (res.s_plot on res.s_edges, res.s_full in en_bin bins from 0, ...)."""
    fig, ax = plt.subplots(figsize=(6.6, 4.2))
    if not full:
        edges = res.s_edges
        points_counts(ax, res.s_plot, edges)
        ax.set_xlim(res.en_min, edges[-1])
        ax.set_ylabel(f"events per {5 * res.en_bin:,.0f} ADC × ns")
        mc.title(ax, "LYSO: sum of the four corners, complete events",
                 f"s = P + Q + R + S in {res.en_min:,.0f} … {res.en_max:,.0f} ADC × ns  ({res.n_en:,} events)")
        note = ("Bins of en_max / 200 (the crystal analysis uses en_max / 1000). Only events with all four corners "
                "recorded have a sum. No energy calibration here (L3 lyso_energy gives keV).")
    else:
        fine, n_low = res.s_full, res.n_low
        hi = res.s_max if len(fine) else 1.0
        step = max(1, int(round(hi * 1.02 / 200 / res.en_bin)))      # ~200 bins of a whole number of en_bin
        nb = max(int(math.ceil(hi * 1.02 / (step * res.en_bin))), int(math.ceil(len(fine) / step)), 1)
        counts = np.pad(fine, (0, nb * step - len(fine))).reshape(nb, step).sum(axis=1)
        edges = np.arange(nb + 1) * step * res.en_bin
        points_counts(ax, counts, edges)
        ax.set_yscale("log")
        ax.set_xlim(0, edges[-1])
        ax.axvline(res.en_max, color=MUTED, lw=0.8, ls=":")
        ax.set_ylabel(f"events per {edges[1] - edges[0]:,.0f} ADC × ns")
        mc.title(ax, "LYSO: sum of the four corners, complete events, whole range",
                 f"{int(fine.sum()):,} events; dotted line: en_max = {res.en_max:,.0f} ADC × ns")
        note = ("Log scale, to show the tail above the range of the crystal analysis (en_max)."
                + (f" {n_low} complete event(s) with s ≤ 0 (baseline larger than the pulse) are not drawn."
                   if n_low else ""))
    kilo_x(ax)
    ax.set_xlabel("s = P + Q + R + S (ADC × ns)")
    finish(fig, ax, path, note, foot)


def flood_axes(res, title_text, sub, vmax_frac=1.0):
    fig, ax = plt.subplots(figsize=(6.6, 6.4))
    m = res.countmap
    vmax = max(float(m.max()) * vmax_frac, 1.0)
    im = ax.imshow(np.ma.masked_equal(m, 0), cmap=SEQUENTIAL, origin="upper",       # empty bins: background
                   extent=(-0.5, MAP - 0.5, MAP - 0.5, -0.5), vmin=float(m.min()), vmax=vmax, interpolation="nearest")
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cb.set_label("events per bin")
    ax.set_xlabel("yy = (Y + 1) × 256,   Y = (hP + hS − hQ − hR) / h")
    ax.set_ylabel("xx = (X + 1) × 256,   X = (hP + hQ − hR − hS) / h")
    ax.grid(False)
    mc.title(ax, title_text, sub)
    return fig, ax


def plot_flood(res, path, foot):
    fig, ax = flood_axes(res, "LYSO flood map (PQRS)", f"{res.n_map:,} complete events with s > {res.en_min:,.0f} ADC × ns")
    finish(fig, ax, path, "Position from the corner pulse heights hP … hS, h = hP + hQ + hR + hS (since pqrs_area.py "
           "1.6.0; the charges give blurred spots); s from the charges. Rows xx (top down), columns yy, as in "
           "PQRS_area.m. Empty bins are left blank.", foot)


def lattice_lines(ax, idm, color, lw=0.6):
    """The ID map's lattice: a line from every spot to its neighbours at row + 1 and at col + 1."""
    key = {(r, c): k for k, (r, c) in enumerate(zip(idm.row.tolist(), idm.col.tolist()))}
    for (r, c), k in key.items():
        for m in (key.get((r + 1, c)), key.get((r, c + 1))):
            if m is not None:
                ax.plot([idm.yy[k], idm.yy[m]], [idm.xx[k], idm.xx[m]], color=color, lw=lw)


def plot_spots_idmap(res, path, foot, warn):
    idm = res.idm
    fig, ax = flood_axes(res, "LYSO flood map with the crystal spots of the ID map",
                         f"{len(idm.row)} crystals with a spot; lines join neighbouring crystals")
    col = mc.CATEGORICAL[1]
    lattice_lines(ax, idm, col)
    hand = idm.source == "hand"
    ax.plot(idm.yy[~hand], idm.xx[~hand], ls="none", marker="o", ms=2.2, color=col, mec="none")
    if hand.any():
        ax.plot(idm.yy[hand], idm.xx[hand], ls="none", marker="s", ms=4, mfc="none", mec=INK, mew=0.8)
    left, top = idm.yy.min() - 14, idm.xx.min() - 12      # row numbers in a left margin, columns in a top margin
    for r in np.unique(idm.row):
        k = np.nonzero(idm.row == r)[0][np.argmin(idm.col[idm.row == r])]
        ax.text(left, idm.xx[k], str(r), ha="right", va="center", fontsize=5.5, color=INK2)
    for c in np.unique(idm.col):
        k = np.nonzero(idm.col == c)[0][np.argmin(idm.row[idm.col == c])]
        ax.text(idm.yy[k], top, str(c), ha="center", va="bottom", fontsize=5.5, color=INK2)
    ax.set_xlim(-0.5, MAP - 0.5)
    ax.set_ylim(MAP - 0.5, -0.5)
    finish(fig, ax, path, f"Spots from {os.path.basename(idm.path)}" + (f" ({idm.built})" if idm.built else "") +
           ". Numbers: the crystal row (left margin, at the row's first spot) and column (top margin, at the "
           "column's first spot) on the 20 × 20 panel; "
           "crystal = (row − 1) × 20 + col" + (f"; squares: {int(hand.sum())} spots placed by hand" if hand.any()
                                                else "") + f".\n{warn}", foot)


def plot_grid_idmap(res, path, foot, warn):
    from matplotlib.colors import ListedColormap
    fig, ax = flood_axes(res, "LYSO flood map with the crystal cells of the ID map",
                         "colour scale up to half the highest bin, as PQRS_area.m shows it", vmax_frac=0.5)
    lut = res.lut
    edge = np.zeros(lut.shape, dtype=bool)
    edge[:-1, :] |= lut[:-1, :] != lut[1:, :]
    edge[:, :-1] |= lut[:, :-1] != lut[:, 1:]
    ax.imshow(np.ma.masked_where(~edge, np.ones(lut.shape)), cmap=ListedColormap([mc.CATEGORICAL[1]]),
              origin="upper", extent=(-0.5, MAP - 0.5, MAP - 0.5, -0.5), interpolation="nearest")
    ax.set_xlim(-0.5, MAP - 0.5)
    ax.set_ylim(MAP - 0.5, -0.5)
    finish(fig, ax, path, f"A map bin belongs to the nearest crystal spot closer than {ID_CELL:g} × that spot's "
           "distance to its neighbours; farther from every spot: no crystal (outside the outer line). Events in "
           f"the map without a crystal: {res.n_none:,} of {res.n_map:,} ({100 * res.n_none / max(res.n_map, 1):.1f} %)."
           f"\n{warn}", foot)


def plot_spots(res, path, foot, warn=""):
    if res.idm is not None:
        return plot_spots_idmap(res, path, foot, warn)
    fig, ax = flood_axes(res, "LYSO flood map with the spots found",
                         f"{len(res.px)} spots (asterisks), highest first after flat-fielding and smoothing")
    ax.plot(res.px - 1, res.py - 1, ls="none", marker="*", ms=4, color=mc.CATEGORICAL[1], mec="none")
    ax.set_xlim(-0.5, MAP - 0.5)
    ax.set_ylim(MAP - 0.5, -0.5)
    finish(fig, ax, path, f"The 400 highest maxima of the flattened, smoothed map; each one zeroes a "
           f"{2 * DD1 + 1} × {2 * DD1 + 1} bin box around itself (half-width dd1 = {DD1}).\n{warn}", foot)


def plot_grid(res, path, foot, warn=""):
    if res.idm is not None:
        return plot_grid_idmap(res, path, foot, warn)
    fig, ax = flood_axes(res, "LYSO flood map with the crystal boundaries",
                         "colour scale up to half the highest bin, as PQRS_area.m shows it", vmax_frac=0.5)
    xp, yp = res.xpoint - 1, res.ypoint - 1
    col = mc.CATEGORICAL[1]
    for i in range(NPIX + 1):
        ax.plot(xp[i, :], yp[i, :], color=col, lw=0.6)
        ax.plot(xp[:, i], yp[:, i], color=col, lw=0.6)
    ax.set_xlim(-0.5, MAP - 0.5)
    ax.set_ylim(MAP - 0.5, -0.5)
    extra = f"; {res.nodes_replaced} parallel-line corner(s) replaced" if res.nodes_replaced else ""
    finish(fig, ax, path, f"Boundaries through the midpoints between neighbouring spots. {res.bins_unassigned} map "
           f"bins lay on a boundary or outside and went to the nearest spot{extra}.\n{warn}", foot)


def plot_crystal_map(values, path, title_text, sub, label, fmt, note, foot, mask_zero=False):
    fig, ax = plt.subplots(figsize=(9.4, 8.8))
    v = np.array(values, dtype=np.float64)
    if mask_zero:
        v = np.where(v > 0, v, np.nan)
    good = np.isfinite(v)
    vmin = float(np.nanmin(v)) if good.any() else 0.0
    vmax = float(np.nanmax(v)) if good.any() else 1.0
    im = ax.imshow(np.ma.masked_invalid(v), cmap=SEQUENTIAL, origin="upper",
                   extent=(0.5, NPIX + 0.5, NPIX + 0.5, 0.5), vmin=vmin, vmax=max(vmax, vmin + 1e-12),
                   interpolation="nearest")
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cb.set_label(label)
    for i in range(NPIX):
        for j in range(NPIX):
            if np.isfinite(v[i, j]):
                dark = im.norm(v[i, j]) > 0.62
                ax.text(j + 1, i + 1, fmt(v[i, j]), ha="center", va="center", fontsize=6.0,
                        color=SURFACE if dark else INK)
    ticks = [1, 5, 10, 15, 20]
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.set_xlabel("crystal column (along yy)")
    ax.set_ylabel("crystal row (along xx)")
    ax.grid(False)
    mc.title(ax, title_text, sub)
    finish(fig, ax, path, note, foot)


# =====================================================================
# output
# =====================================================================

def event_crystals(lut, s, xx, yy):
    """The crystal of every complete event inside the 512 x 512 map (0: none), from a crystal table; also below
    en_min, where the spots blur but the table still gives the nearest crystal."""
    ok = np.isfinite(s) & (s > 0) & (xx >= 0) & (yy >= 0) & (xx < MAP) & (yy < MAP)
    pix = np.zeros(len(s), np.int64)
    pix[ok] = lut[xx[ok], yy[ok]]
    return pix


def crystal_pitch(args, run):
    """The crystal pitch (cm): the size of the setup's LYSO panel ([[objects]], kind detector) / 20; NaN without."""
    setup = mc.choose_setup(args.setup, run.files[0])
    for o in getattr(setup, "objects", []):
        if o["kind"] == "detector" and "lyso" in o["name"].lower():
            return o["size"][0] / NPIX
    return float("nan")


def lyso_tree(run, ev, s, X, Y, xx, yy, pix, kind, pitch):
    row = np.where(pix > 0, (pix - 1) // NPIX + 1, 0)
    col = np.where(pix > 0, (pix - 1) % NPIX + 1, 0)
    cols = {"time_ns": ev["time"].astype(np.float64), "time_t50_ns": ev["time_t50"].astype(np.float64),
            "t_first_ns": ev["t_first"].astype(np.float64),
            "spread_ns": ev["spread"].astype(np.float64),
            "n_records": ev["counts"].sum(axis=1).astype(np.int32),
            "mask": ((ev["counts"] > 0) * (1 << np.arange(4))).sum(axis=1).astype(np.int32),
            "complete": ev["complete"].astype(np.int32)}
    for j, r in enumerate(READOUTS):
        cols[f"q{r}"] = ev["charge"][:, j].astype(np.float64)
        cols[f"h{r}"] = ev["height"][:, j].astype(np.float64)
        cols[f"flags{r}"] = ev["flags"][:, j].astype(np.int32)
        cols[f"n{r}"] = ev["counts"][:, j].astype(np.int32)
    cols.update({"s": s.astype(np.float64), "X": X.astype(np.float64), "Y": Y.astype(np.float64),
                 "xx": xx.astype(np.int32), "yy": yy.astype(np.int32), "crystal": pix.astype(np.int32),
                 "row": row.astype(np.int32), "col": col.astype(np.int32),
                 "xp_cm": np.where(pix > 0, (row - 0.5 * (NPIX + 1)) * pitch, np.nan),
                 "yp_cm": np.where(pix > 0, (col - 0.5 * (NPIX + 1)) * pitch, np.nan),
                 "crystal_map": np.where(pix > 0, kind, 0).astype(np.int32)})
    return cols


def mult_stats(ev):
    """multiplicity_lines' numbers of some events; summed over a run's files with add_stats."""
    nch = (ev["counts"] > 0).sum(axis=1)
    return {"n_ev": int(len(ev["complete"])), "nch": np.array([int((nch == k).sum()) for k in (1, 2, 3, 4)], np.int64),
            "dup": int((ev["counts"] > 1).any(axis=1).sum()), "complete": int(ev["complete"].sum()),
            "spread": [ev["spread"][ev["complete"]]]}


def add_stats(A, B):
    """A + B of mult_stats or chan_stats (A None: B); lists are joined, dicts of counts added key by key."""
    if A is None:
        return B
    out = {}
    for k, v in A.items():
        if isinstance(v, dict):
            out[k] = dict(v)
            for x, n in B[k].items():
                out[k][x] = out[k].get(x, 0) + n
        else:
            out[k] = v + B[k]
    return out


def multiplicity_lines(m):
    n_ev = m["n_ev"]
    lines = [f"  events               : {n_ev:,}"]
    for k in (1, 2, 3, 4):
        c = int(m["nch"][k - 1])
        lines.append(f"  with {k} channel{'s' if k > 1 else ' '}       : {c:>10,}  ({100 * c / max(n_ev, 1):5.1f} %)")
    dup, c = m["dup"], m["complete"]
    lines.append(f"  a channel twice      : {dup:>10,}  ({100 * dup / max(n_ev, 1):5.1f} %)")
    lines.append(f"  complete (4 x 1, clean): {c:,}  ({100 * c / max(n_ev, 1):.1f} % of the events)")
    sp = np.concatenate(m["spread"]) if m["spread"] else np.zeros(0)
    if len(sp):
        p = np.percentile(sp, [50, 90, 99])
        lines.append(f"  time spread of the complete events (first to last record): median {p[0]:.1f} ns, "
                     f"90 % {p[1]:.1f} ns, 99 % {p[2]:.1f} ns")
    return lines


def crystal_lines(res):
    if not res.crystals:
        return [f"  {res.why}"]
    has = res.has.ravel()
    n_ok = int((res.fit_ok & has).sum())
    pk = (res.peak * res.en_bin)[has]
    good = (res.en_res > 0) & has
    sc1, sc2 = res.sc1.ravel()[has], res.sc2.ravel()[has]
    if res.idm is not None:
        idm = res.idm
        lines = [f"  ID map               : {idm.path}" + (f"\n                         {idm.built}" if idm.built else ""),
                 f"  crystals with a spot : {int(has.sum())} of {NPIX * NPIX} (rows {idm.row.min()}..{idm.row.max()}, "
                 f"cols {idm.col.min()}..{idm.col.max()}; {int((idm.source == 'hand').sum())} placed by hand)",
                 f"  events in the map without a crystal (farther than {ID_CELL:g} x the spacing from every spot): "
                 f"{res.n_none:,} ({100 * res.n_none / max(res.n_map, 1):.1f} %)",
                 f"  NOTE: {crystal_warning(res)}"]
    else:
        lines = [
            f"  spots found          : {len(res.px)} (sorting cost {res.sort_cost:.1f}, in units of the 20 x 20 grid)",
            f"  boundary corners replaced (parallel lines): {res.nodes_replaced}",
            f"  map bins outside every quadrilateral -> nearest spot: {res.bins_unassigned}",
            f"  WARNING: {crystal_warning(res)}"]
    lines += [
        f"  events per crystal   : min {sc1.min()}, median {np.median(sc1):.0f}, max {sc1.max()}"
        + (" (crystals with a spot)" if res.idm is not None else ""),
        f"  within +-15 % of the crystal's peak: median {np.median(sc2):.0f} per crystal",
        f"  peak (highest bin)   : median {np.median(pk):.0f} ADC x ns, 10-90 % {np.percentile(pk, 10):.0f} .. "
        f"{np.percentile(pk, 90):.0f}",
        f"  Gaussian fits        : {n_ok} of {int(has.sum())} converged",
        f"  resolution FWHM/peak : median {np.median(res.en_res[good]) * 100:.1f} % (fits that converged)"
        if good.any() else "  resolution: no fit converged",
    ]
    return lines


def write_crystal_csv(res, path):
    with open(path, "w", encoding="utf-8") as f:
        f.write("crystal,row,col,spot_x,spot_y,events,events_window,peak_bin,peak_adcns,fit_ok,fit_centre_adcns,"
                "fit_c1_bins,fwhm_over_peak,rsquare,rmse\n")
        for c in range(NPIX * NPIX):
            i, j = divmod(c, NPIX)
            s0, e0, r = res.fits[c]
            f.write(",".join(str(v) for v in (
                c + 1, i + 1, j + 1, f"{res.xc[i, j] - 1:.0f}" if res.has[i, j] else "",
                f"{res.yc[i, j] - 1:.0f}" if res.has[i, j] else "", res.sc1[i, j],
                res.sc2[i, j], int(res.peak[c]), f"{res.peak[c] * res.en_bin:.1f}", int(r is not None),
                f"{(s0 - 1 + r[1]) * res.en_bin:.1f}" if r else "", f"{r[2]:.3f}" if r else "",
                f"{res.en_res[c]:.4f}", f"{r[3]:.4f}" if r else "", f"{r[4]:.3f}" if r else "")) + "\n")


def chan_stats(d, ref):
    """run_lines' numbers of one channel's records; summed over a run's files with add_stats."""
    fl = d["flags"]
    sel = (fl == 0) & (d["gend"] >= 0)
    v, k = np.unique(d["gend"][sel].astype(np.int64) - ref, return_counts=True)
    return {"n": int(len(fl)), "bad": np.array([int(((fl & bit) > 0).sum()) for bit, _, _ in FLAGS], np.int64),
            "ge": dict(zip(v.tolist(), k.tolist())), "cut": int((d["gend"][sel] > d["nsamps"][sel] - 1).sum())}


def run_lines(run, cst, mst):
    """The run's block of the summary; cst: chan_stats per channel, mst: mult_stats of its events."""
    conf = run.conf
    lines = [f"Run {run.name}: {len(run.files)} file(s), {run.span_s:.1f} s from the first to the last LYSO record",
             f"  folder     : {run.folder}",
             f"  started    : {conf.started or '?'}   note: {conf.note or '-'}",
             f"  pulse_pre  : {conf.pulse_pre} (trigger sample {run.ref}); baseline samples 0..{run.nb - 1}",
             "  channels   : " + ", ".join(f"{r} = ch{c}" for r, c in zip(READOUTS, run.chans))
             + f"  (from {run.chan_source})"]
    th = [conf.threshold(c) for c in run.chans]
    pol = ["+" if s > 0 else "-" for s in run.signs]
    lines.append("  thresholds : " + ", ".join(f"{r} {t}" for r, t in zip(READOUTS, th))
                 + " ADC; polarity " + "".join(pol))
    lines.append("  per channel: records, rate, busy (dead) fraction of the run, flagged records")
    for r, c in zip(READOUTS, run.chans):
        st = cst[c]
        n = st["n"]
        bad_text = ", ".join(f"{name} {int(v)}" for (_, name, _), v in zip(FLAGS, st["bad"]) if v) or "none"
        lines.append(f"    {r} ch{c}: {n:>9,} records, {n / max(run.span_s, 1e-9):7.1f} /s, busy "
                     f"{100 * run.busy[c]:5.1f} %, flagged: {bad_text}")
        vals = sorted(st["ge"])
        ge = np.repeat(np.array(vals, np.int64), [st["ge"][v] for v in vals])
        if len(ge):
            cut = st["cut"]
            lines.append(f"      charge gate of its clean records ends at trigger sample + "
                         f"{np.median(ge):.0f} (1-99 %: {np.percentile(ge, 1):.0f} .. {np.percentile(ge, 99):.0f})"
                         + (f"; {cut:,} ({100 * cut / len(ge):.1f} %) summed only to the record's end" if cut else ""))
    lines.append("  events (records closer than the window):")
    lines += ["  " + x for x in multiplicity_lines(mst)]
    return lines


def write_summary(path, head, lines):
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(head + [""] + lines) + "\n")

# =====================================================================
# summable results: one run's sums, partial files, the frozen energy range
# =====================================================================

def add_hist(a, b):
    """a + b for counts that start at the same bin but may have different lengths."""
    if len(a) < len(b):
        a, b = b, a
    a = np.array(a, dtype=np.int64, copy=True)
    a[:len(b)] += b
    return a


def hist_percentile(hist, below, frac, width):
    """The value with a share `frac` of the entries below it (numpy's linear rank), from counts in bins of `width`
    from 0 and `below` entries under 0; entries spread evenly inside their bin."""
    n = int(hist.sum()) + below
    r = frac * (n - 1)
    if n == 0 or r < below:
        return 0.0
    cum = np.cumsum(hist)
    j = int(np.searchsorted(cum, r - below, side="right"))
    if j >= len(hist):
        return len(hist) * width
    before = int(cum[j - 1]) if j else 0
    return (j + (r - below - before + 0.5) / hist[j]) * width


def charge_hists(chan_data):
    """Per channel: its clean records' charges in Q_BIN bins from 0 ('hist') and how many are below 0 ('neg')."""
    out = []
    for d in chan_data:
        q = d["charge"][d["flags"] == 0]
        q = q[np.isfinite(q)]
        qp = q[q >= 0]
        out.append({"hist": np.bincount((qp // Q_BIN).astype(np.int64)) if len(qp) else np.zeros(0, np.int64),
                    "neg": int((q < 0).sum())})
    return out


def spectra_sums(s, en):
    """The sum spectra of the complete events (s, NaN for the others) as counts: in-range (en_min < s < en_max,
    the plot's bins of 5 en_bin) and whole range (s > 0, en_bin bins from 0)."""
    en_min, en_max, en_bin = en
    fin = np.isfinite(s)
    edges = np.arange(en_min, en_max + 2.5 * en_bin, 5 * en_bin)
    ein = s[fin & (s > en_min) & (s < en_max)]
    sp = s[fin & (s > 0)]
    return {"s_edges": edges, "s_plot": np.histogram(ein, edges)[0].astype(np.int64), "n_en": int(len(ein)),
            "s_full": np.bincount((sp // en_bin).astype(np.int64)) if len(sp) else np.zeros(0, np.int64),
            "s_max": float(sp.max()) if len(sp) else 0.0, "n_low": int((fin & (s <= 0)).sum())}


def event_sums(s, xx, yy, en, idm):
    """One run's summable PQRS results with the ID map: the flood map (s > en_min), every crystal's spectrum in
    en_min < s < en_max (bin round(s / en_bin), as pqrs_area) and above en_max up to (1 + ENWIN) en_max (only for
    the +-15 % window counts), and the sum spectra."""
    en_min, en_max, en_bin = en
    nbins = int(round(en_max / en_bin))
    if not 10 <= nbins <= 100_000:
        sys.exit(f"ERROR: en_max {en_max:g} in bins of en_bin {en_bin:g} ADC x ns gives {nbins:,} spectrum bins "
                 "(10 .. 100,000 allowed): check --en-max / --en-bin or the setup's frozen file")
    nhi = int(math.ceil(nbins * (1 + ENWIN))) + 1
    inmap = np.isfinite(s) & (s > en_min) & (xx >= 0) & (yy >= 0) & (xx < MAP) & (yy < MAP)
    S = {"countmap": np.bincount(xx[inmap] * MAP + yy[inmap], minlength=MAP * MAP).reshape(MAP, MAP)}
    pix = np.zeros(len(s), np.int64)
    pix[inmap] = idm.lut[xx[inmap], yy[inmap]]
    sel = (pix > 0) & (s < en_max)
    k = np.clip(mround(s[sel] / en_bin).astype(np.int64), 1, nbins)
    S["spec"] = np.bincount((pix[sel] - 1) * nbins + k - 1,
                            minlength=NPIX * NPIX * nbins).reshape(NPIX * NPIX, nbins)
    sel = (pix > 0) & (s >= en_max) & (s < (nhi + 0.5) * en_bin)
    w = nhi - nbins + 1
    k = mround(s[sel] / en_bin).astype(np.int64) - nbins
    S["spec_hi"] = np.bincount((pix[sel] - 1) * w + k, minlength=NPIX * NPIX * w).reshape(NPIX * NPIX, w)
    S.update(spectra_sums(s, en))
    return S


SUM_KEYS = ("countmap", "spec", "spec_hi", "s_plot", "n_en", "n_low")


def add_sums(S, T):
    """S + T (event_sums of two runs or more), in place of S; S None: a copy of T."""
    if S is None:
        return {k: (np.array(v, copy=True) if isinstance(v, np.ndarray) else v) for k, v in T.items()}
    for k in SUM_KEYS:
        S[k] = S[k] + T[k]
    S["s_full"] = add_hist(S["s_full"], T["s_full"])
    S["s_max"] = max(S["s_max"], T["s_max"])
    return S


def window_counts(spec, spec_hi, peak, en_bin):
    """Events of each crystal within +-ENWIN of its peak (peak bin x en_bin) from its spectrum: bin k holds
    round(s / en_bin) = k (spec: k = 1..nbins, s < en_max; spec_hi: k = nbins.., s >= en_max); bins cut by the
    window's edges count pro rata (pqrs_area counts the events themselves)."""
    nb = spec.shape[1]
    tot = np.zeros((spec.shape[0], nb + spec_hi.shape[1] - 1))
    tot[:, :nb] = spec
    tot[:, nb - 1:] += spec_hi
    k = np.arange(1, tot.shape[1] + 1, dtype=np.float64)[None, :]
    lo, hi = peak[:, None] * (1 - ENWIN), peak[:, None] * (1 + ENWIN)
    frac = np.clip(np.minimum(k + 0.5, hi) - np.maximum(k - 0.5, lo), 0.0, 1.0)
    return np.rint((tot * frac).sum(axis=1)).astype(np.int64)


def res_from_sums(S, en, idm):
    """PQRS_area.m's results (as pqrs_area with the ID map) from summed event_sums."""
    en_min, en_max, en_bin = en
    res = argparse.Namespace(en_min=en_min, en_max=en_max, en_bin=en_bin, crystals=False, why="", idm=idm)
    for k in ("s_edges", "s_plot", "n_en", "s_full", "s_max", "n_low"):
        setattr(res, k, S[k])
    res.countmap = S["countmap"]
    res.n_map = int(res.countmap.sum())
    res.px, res.py = idm.yy + 1.0, idm.xx + 1.0
    res.xc, res.yc = np.full((NPIX, NPIX), np.nan), np.full((NPIX, NPIX), np.nan)
    res.xc[idm.row - 1, idm.col - 1], res.yc[idm.row - 1, idm.col - 1] = idm.yy + 1.0, idm.xx + 1.0
    res.has = np.isfinite(res.xc)
    res.lut = idm.lut
    lut, cm = idm.lut.ravel(), res.countmap.ravel()
    res.n_none = int(cm[lut == 0].sum())
    if res.n_map < MIN_MAP_EVENTS:
        res.why = (f"only {res.n_map} complete events in the flood map (fewer than {MIN_MAP_EVENTS}, "
                   f"{MIN_MAP_EVENTS // (NPIX * NPIX)} per crystal): no per-crystal spectra; the events' crystals "
                   f"come from the ID map {os.path.basename(idm.path)}")
        return res
    res.spec = S["spec"]
    fit_crystals(res)
    res.sc1 = np.rint(np.bincount(lut[lut > 0] - 1, weights=cm[lut > 0], minlength=NPIX * NPIX)) \
        .astype(np.int64).reshape(NPIX, NPIX)
    res.sc2 = window_counts(S["spec"], S["spec_hi"], res.peak, en_bin).reshape(NPIX, NPIX)
    res.crystals = True
    return res


def file_id(path):
    """[name, size, mtime] of a file: a partial made from it is out of date when one of them changed."""
    st = os.stat(path)
    return [os.path.basename(path), int(st.st_size), int(st.st_mtime_ns)]


def records_key(folder, chans, args, idm, file_ids=None):
    """file_ids: the raw files as read_run found them (a file converted meanwhile makes the partial out of date).
    The ID map is in the key since 1.6.0: an edited map gives every run's events their new crystals."""
    return {"version": PARTIAL_VERSION, "gate": args.gate, "window": float(args.window), "channels": list(chans),
            "max_records": args.max_records, "id_map": idm.sha1,
            "files": file_ids if file_ids is not None else raw_ids(folder)}


def raw_ids(folder):
    """The files a run's LYSO records come from as they are now: its ROOT files, or their .dat files while
    direct_run.py analyses it (a .dat file gone: [name, -1, -1])."""
    files = mc.run_files(folder).files
    if mc.direct_of(folder) is not None:
        files = [dat_of(p) for p in files]
    return [file_id(p) if os.path.isfile(p) else [os.path.basename(p), -1, -1] for p in files]


def run_pqrs_dir(folder):
    return os.path.join(mc.level_dir(folder, "LYSO"), "pqrs")


def save_partial(path, key, arrays):
    """An npz with the key (JSON) it was made with; written under another name first, so a broken run never
    leaves half a file."""
    tmp = f"{path[:-len('.npz')]}.{os.getpid()}.tmp.npz"     # own name per process: two at once never mix
    np.savez_compressed(tmp, key=np.array(json.dumps(key)), **arrays)
    os.replace(tmp, path)


def load_partial(path):
    if not os.path.isfile(path):
        return None
    try:
        with np.load(path, allow_pickle=False) as z:
            d = {k: z[k] for k in z.files}
        d["key"] = json.loads(str(d["key"]))
        return d
    except (OSError, ValueError, KeyError, EOFError, zipfile.BadZipFile, zlib.error):
        print(f"  {path}: unreadable, made again")
        return None


def records_arrays(lines, n_events, n_complete, qh, events_file):
    arr = {"lines": np.array(json.dumps(lines)), "n_events": np.int64(n_events), "n_complete": np.int64(n_complete),
           "neg": np.array([h["neg"] for h in qh], np.int64),
           "events_file": np.array(json.dumps(file_id(events_file) if events_file else None))}
    for j, h in enumerate(qh):
        arr[f"q{j}"] = h["hist"].astype(np.int64)
    return arr


def events_key(en, idm, events_file):
    return {"version": PARTIAL_VERSION, "en": [float(v) for v in en], "id_map": idm.sha1,
            "events_file": file_id(events_file)}


def complete_events(path, columns):
    """{column: array} of a lyso_events.root's events with a number s (the complete ones; s is NaN for the others):
    a multi-thread run holds ~20 million events, of which event_sums and the energy range need only these."""
    d = ROOT.RDataFrame("events", path).Filter("s == s").AsNumpy(list(columns))
    return {k: np.asarray(v) for k, v in d.items()}


def events_from_file(path, en, idm):
    """event_sums from a run's lyso_events.root (s is NaN and xx, yy -1 for incomplete events, as pqrs_position:
    event_sums takes only the complete ones)."""
    L = complete_events(path, ["s", "xx", "yy"])
    return event_sums(L["s"].astype(np.float64), L["xx"].astype(np.int64), L["yy"].astype(np.int64), en, idm)


def frozen_path(setup):
    return os.path.join(os.path.dirname(setup.path), FROZEN_DIR, os.path.basename(setup.path))


def read_frozen(path):
    """(en_min, en_max, en_bin) of the [lyso] table of a frozen-constants file, or None without the file."""
    if not os.path.isfile(path):
        return None
    import tomllib
    try:
        with open(path, "rb") as f:
            ly = tomllib.load(f).get("lyso") or {}
        en = tuple(float(ly[k]) for k in ("en_min", "en_max", "en_bin"))
    except (OSError, ValueError, KeyError, TypeError) as err:
        sys.exit(f"ERROR: {path}: needs a [lyso] table with en_min, en_max and en_bin in ADC x ns ({err})")
    if not (0 < en[2] and 0 <= en[0] < en[1]):
        sys.exit(f"ERROR: {path}: needs 0 <= en_min < en_max and en_bin > 0")
    return en


def fixed_energy(args, setup):
    """The energy range all the runs share: --en-max (en_min, en_bin derived unless given), else the setup's frozen
    file (--en-min, --en-bin still override); (None, '') when neither: each run its own, the runs together theirs."""
    if args.en_max:
        return (args.en_min if args.en_min is not None else args.en_max / 10, args.en_max,
                args.en_bin or args.en_max / N_EN_BINS), "given"
    path = frozen_path(setup)
    en = read_frozen(path)
    if en is None:
        return None, ""
    en = (args.en_min if args.en_min is not None else en[0], en[1], args.en_bin or en[2])
    return en, f"frozen for the setup: setups/{FROZEN_DIR}/{os.path.basename(path)}"


def energy_of_runs(runs, args):
    """en_max = the EN_PERCENTILE-th percentile of s of the complete events of all the runs (their lyso_events.root,
    one after the other, in log bins of FREEZE_LOG_BIN), rounded up; en_min, en_bin as energy_range."""
    hist, below, n = np.zeros(0, np.int64), 0, 0
    for folder in runs:
        mc.refuse_reduced(folder, "the energy range from its lyso_events.root (only the LYSO events near TOF events)")
        s = complete_events(os.path.join(run_pqrs_dir(folder), "lyso_events.root"), ["s"])["s"]
        s = s[np.isfinite(s) & (s > 0)]
        n += len(s)
        below += int((s < 1).sum())
        s = s[s >= 1]
        hist = add_hist(hist, np.bincount((np.log(s) / FREEZE_LOG_BIN).astype(np.int64)))
    v = math.exp(hist_percentile(hist, below, EN_PERCENTILE / 100.0, 1.0) * FREEZE_LOG_BIN) if n else 1.0
    en_max = args.en_max or nice_up(v)
    return (float(args.en_min if args.en_min is not None else en_max / 10), float(en_max),
            float(args.en_bin or en_max / N_EN_BINS)), n


# =====================================================================
# output
# =====================================================================

def make_plots(jobs):
    """Draw the plots [(weight, function, args, kwargs)] in PLOT_PROCS forked processes, the heaviest first, each
    process its share (every plot is its own file: the same files as one after the other, in a third of the time)."""
    if PLOT_PROCS <= 1 or len(jobs) <= 1:
        for _, fn, a, kw in jobs:
            fn(*a, **kw)
        return
    load, share = [0.0] * PLOT_PROCS, [[] for _ in range(PLOT_PROCS)]
    for job in sorted(jobs, key=lambda j: -j[0]):
        w = load.index(min(load))
        share[w].append(job)
        load[w] += job[0]
    sys.stdout.flush()
    sys.stderr.flush()
    pids = []
    for part in (q for q in share if q):
        pid = os.fork()
        if pid == 0:                                 # the child: its plots, then out without ROOT's exit handlers
            code = 0
            try:
                for _, fn, a, kw in part:
                    fn(*a, **kw)
            except BaseException:                    # noqa: BLE001 - printed; the parent stops
                import traceback
                traceback.print_exc()
                code = 1
            sys.stdout.flush()
            sys.stderr.flush()
            os._exit(code)
        pids.append(pid)
    failed = sum(1 for pid in pids if os.waitpid(pid, 0)[1] != 0)
    if failed:
        sys.exit(f"ERROR: {failed} of the {len(pids)} plot processes failed (see above)")


def plot_counts(res, path, foot, warn):
    """The 20 x 20 panel: events per crystal (the flood-map bins of each crystal's cell, s > en_min)."""
    v = np.where(res.has, np.asarray(res.sc1, dtype=np.float64).reshape(NPIX, NPIX), np.nan)
    idm = res.idm is not None
    plot_crystal_map(v, path, "Events per crystal" + ("" if idm else " (rough)"),
                     f"complete events with s > {res.en_min:,.0f} ADC × ns", "events",
                     lambda x: f"{x / 1000:.1f}k" if x >= 1000 else f"{x:.0f}",
                     "The flood-map bins of each crystal's cell, added up" + ("; blank: no spot in the ID map"
                                                                              if idm else "") + ".\n" + warn, foot)


def outputs(out, label, foot, blocks, res, qh, chans, args, en_how, extra=(), combined=False):
    """Plots, crystals.csv and summary.txt of one run or of several. blocks: per run (summary lines, events,
    complete events); qh: per channel the charge histogram of charge_hists; extra: lines after the energy range;
    combined: the runs together, the only place of the crystal plots (since 1.6.0, the user 2026-12-16)."""
    os.makedirs(out, exist_ok=True)
    made = []

    def p(name):
        made.append(name)
        return os.path.join(out, name)

    jobs = []           # (weight = seconds measured on a 30-min run, plot, args, kwargs): drawn by make_plots

    def plot(weight, fn, *a, **kw):
        jobs.append((weight, fn, a, kw))

    plot(1.8, plot_channel_spectra, qh, chans, p("channel_spectra.png"), foot, args.gate)
    plot(0.9, plot_sum_spectrum, res, p("sum_spectrum.png"), foot)
    plot(0.9, plot_sum_spectrum, res, p("sum_spectrum_full.png"), foot, full=True)
    plot(0.7, plot_flood, res, p("flood_map.png"), foot)
    if res.crystals:
        if combined:
            warn = crystal_warning(res)
            plot(1.7, plot_spots, res, p("flood_spots.png"), foot, warn)
            plot(0.9, plot_grid, res, p("flood_grid.png"), foot, warn)
            plot(1.6, plot_counts, res, p("crystal_counts.png"), foot, warn)
        write_crystal_csv(res, p("crystals.csv"))
    for name in RETIRED_PLOTS + CRYSTAL_FILES:      # dropped plots, and crystal files not made now: no stale copies
        if name not in made and os.path.isfile(os.path.join(out, name)):
            os.remove(os.path.join(out, name))
    make_plots(jobs)
    head = [f"pqrs_area.py {VERSION} (port of PQRS_area.m), {mc.now_text() if hasattr(mc, 'now_text') else ''}",
            f"{label}", ""]
    lines = []
    for run_text, _, _ in blocks:
        lines += list(run_text) + [""]
    if len(blocks) > 1:
        n_ev, n_c = sum(int(b[1]) for b in blocks), sum(int(b[2]) for b in blocks)
        lines.append(f"All {len(blocks)} runs: {n_ev:,} events, {n_c:,} complete ({100 * n_c / max(n_ev, 1):.1f} %)")
        lines.append("")
    lines += [f"Window {args.window:.0f} ns; {gate_text(args.gate)}",
              f"Energy range: en_min {res.en_min:.0f}, en_max {res.en_max:.0f}, bins of {res.en_bin:.1f} ADC x ns"
              f" ({en_how})"] + list(extra) + [
              f"Flood map: {res.n_map:,} complete events with s > en_min inside the 512 x 512 map", "",
              "Crystals (reference ID map):" if res.idm is not None else "Crystals (PQRS_area.m):"] + crystal_lines(res) + ["", "Files: " + ", ".join(made)]
    write_summary(os.path.join(out, "summary.txt"), head, lines)
    return made


def foot_of(name):
    return f"{name}  ·  LYSO PQRS (pqrs_area.py {VERSION}, port of PQRS_area.m)  ·  {datetime.date.today():%Y-%m-%d}"


def events_info(run, args, en, crystal_analysis, kind, map_text, pitch):
    return {"script": f"pqrs_area.py {VERSION}", "run": run.folder, "files": run.files,
            **({"records_from": "the .dat files (direct_run.py)"} if getattr(run, "dats", None) else {}),
            "channels": dict(zip(READOUTS, run.chans)), "pulse_pre": run.conf.pulse_pre,
            "trigger_sample": run.ref, "window_ns": args.window,
            "gate": gate_text(args.gate), "baseline_samples": [0, run.nb - 1],
            "gate_samples": [GATE_FROM, GATE_TO] if args.gate == "t50" else [RETURN_FROM, RETURN_AFTER],
            "time": "time_ns = the earliest trigger stamp (ttt x 2 ns) of the event's corners, absolute "
                    "(subtract L0's ttt_origin x 2 ns for L0 times); time_t50_ns = the mean over its clean corners "
                    "of ttt x 2 ns + (t50 - trigger sample) x 2 ns (the event time before 1.5.0)",
            "positions": "heights: X = (hP + hQ - hR - hS) / h, Y = (hP + hS - hQ - hR) / h, h = hP + hQ + hR + hS; "
                         "s from the charges (pqrs_area.py 1.6.0; before: X, Y from the charges)",
            "span_s": run.span_s, "busy_fraction": {str(c): run.busy[c] for c in run.chans},
            "energy_range": list(en), "crystal_analysis": bool(crystal_analysis),
            "crystal_map": map_text, "crystal_pitch_cm": pitch}


POOL = ("t", "ttt", "charge", "height", "flags")     # what build_events takes of a record
STREAM_MARGIN_NS = 1000.0      # analyse_run: room left below the earliest time the next file's records can have
TREE_SLICE = 250_000           # events per slice handed to the C++ writer of lyso_events.root
EVENTS_COMPRESSION = 501       # lyso_events.root: ZSTD level 1 (1.10.0; zlib level 1 before): the same values, a
                               # file ~6 % smaller, written in 2/3 of the time and read ~2.5 x faster (run 225:
                               # 35 million events, 2.1 GB); reduce_run.py shrinks it with the same setting


class TreeWriter:
    """lyso_events.root's tree 'events' written a slice at a time (pqrs::Writer): lyso_tree's columns in their order,
    the same branches as mc.write_tree (float64 /D, int32 /I)."""

    def __init__(self, path):
        self.path, self.w, self.cols, self.n = path, None, None, 0

    def add(self, cols):
        if self.w is None:
            self.cols = list(cols)
            types = "".join("D" if cols[k].dtype == np.float64 else "I" if cols[k].dtype == np.int32 else "?"
                            for k in self.cols)
            if "?" in types:
                raise TypeError("lyso_tree columns must be float64 or int32")
            self.dcols = [k for k, t in zip(self.cols, types) if t == "D"]
            self.icols = [k for k, t in zip(self.cols, types) if t == "I"]
            names = ROOT.std.vector["std::string"]()
            for k in self.cols:
                names.push_back(k)
            self.w = ROOT.pqrs.Writer()
            if not self.w.open(self.path, "events", EVENTS_COMPRESSION, names, types):
                sys.exit(f"ERROR: cannot write {self.path}")
        n = len(cols[self.cols[0]])
        for a in range(0, n, TREE_SLICE):
            b = min(n, a + TREE_SLICE)
            D = np.empty((b - a, len(self.dcols)), np.float64)
            for j, k in enumerate(self.dcols):
                D[:, j] = cols[k][a:b]
            I = np.empty((b - a, len(self.icols)), np.int32)
            for j, k in enumerate(self.icols):
                I[:, j] = cols[k][a:b]
            self.w.fill(b - a, D.ravel(), I.ravel())
        self.n += n

    def close(self):
        if self.w is None:
            return 0
        n, self.w = int(self.w.close()), None
        return n


def stream_bound(meta, fi, edge):
    """The earliest time (ns) a record of the files after file fi can have: a channel's records come in time order,
    from file to file too (analyse_run checks it), and a record's time is at least its ttt x 2 ns minus the trigger
    sample x 2 ns (t50 >= 0); less STREAM_MARGIN_NS. +inf after the last file. A channel without records in file fi
    counts from its first record in its next file with records (1.7.1), so that it holds nothing back."""
    lo = math.inf
    later = range(fi + 1, len(meta.files))
    for c in meta.chans:
        nxt = [g for g in later if meta.counts[g][c]]
        if not nxt:                                   # no record of this channel any more
            continue
        tt = edge[c]["ttt_last"] if edge[c] is not None and meta.counts[fi][c] else meta.first_ttt[nxt[0]][c]
        lo = min(lo, tt * mc.NS_PER_TICK - meta.ref * mc.NS_PER_SAMPLE)
    return lo - STREAM_MARGIN_NS


def split_final(pool, chans, bound, window):
    """The pool's records of the events that no later record can join (they end more than `window` ns before
    `bound`, the earliest time a later record can have), and the others (carried to the next file); both keep the
    records' order within each channel, so build_events sorts them as it sorts the whole run."""
    sizes = [len(pool[c]["t"]) for c in chans]
    t = np.concatenate([pool[c]["t"] for c in chans])
    k = np.concatenate([np.full(n, j, np.int8) for j, n in enumerate(sizes)])
    order = np.lexsort((k, t))
    ts = t[order]
    cut = int(np.searchsorted(ts, bound - window, "left"))      # records before cut: earlier than bound - window
    if cut < len(ts):                                            # the event holding record cut stays: cut back to
        new = np.r_[True, np.diff(ts[:cut + 1]) > window]        # its first record
        cut = int(np.flatnonzero(new)[-1])
    fin = np.zeros(len(t), bool)
    fin[order[:cut]] = True
    final, carry, o = {}, {}, 0
    for c, n in zip(chans, sizes):
        m = fin[o:o + n]
        final[c] = {key: pool[c][key][m] for key in POOL}
        carry[c] = {key: pool[c][key][~m] for key in POOL}
        o += n
    return final, carry


class Reader(ThreadPoolExecutor):
    """analyse_run's reading threads: on an error or Ctrl-C the queued reads are dropped, not waited for."""
    def __exit__(self, et, ev, tb):
        self.shutdown(wait=et is None, cancel_futures=et is not None)
        return False


def analyse_run(folder, args, en_fixed, en_how, idm):
    """One run with the reference ID map: its plots, summary, lyso_events.root and the two partial files. The files
    are read one after the other (1.7.0): each file's records are measured (the next file is read meanwhile) and
    grouped into events with the records carried over from the file before; the events that no later record can
    join go to lyso_events.root at once, the others wait for the next file. Kept until the end: the summable
    numbers and the complete events' s and map bins (~20 bytes per complete event)."""
    meta = run_meta(folder, args)
    chans, window = meta.chans, args.window
    out = run_pqrs_dir(meta.folder)
    os.makedirs(out, exist_ok=True)
    path = os.path.join(out, "lyso_events.root")
    tmp = f"{path}.{os.getpid()}.writing"          # tree and info first, then the name: never half a file
    for old in glob.glob(glob.escape(path) + ".*.writing"):    # left by a run that was killed (out of memory, ...)
        pid = old[len(path) + 1:-len(".writing")]
        if pid.isdigit() and not os.path.exists(f"/proc/{pid}"):
            os.remove(old)
            print(f"  removed {os.path.basename(old)}, left by an earlier run that was killed")
    pitch = crystal_pitch(args, meta)
    bar = Progress(f"Reading {meta.name}", sum(sum(n.values()) for n in meta.counts))
    lock = threading.Lock()
    cst = {c: None for c in chans}                 # chan_stats per channel, summed
    qh = [{"hist": np.zeros(0, np.int64), "neg": 0} for _ in chans]
    edge = {c: None for c in chans}                # per channel: first / last ttt and tbusy, lowest / highest ttt
    mst = None                                     # mult_stats of the events, summed
    keep = {"s": [], "xx": [], "yy": []}           # the complete events (event_sums, the energy range)
    pool = {c: {key: np.zeros(0, MEASURED.get(key, np.float64)) for key in POOL} for c in chans}
    bound_hi = -math.inf
    writer = TreeWriter(tmp)
    futs = {}
    try:
        with Reader(max_workers=READ_THREADS) as ex:
            def submit(fi):
                if fi < len(meta.files) and fi not in futs:
                    futs[fi] = [(c, ex.submit(measure_job, meta, args, (fi, meta.files[fi], c, sign, meta.counts[fi][c]),
                                              bar, lock)) for c, sign in zip(chans, meta.signs) if meta.counts[fi][c]]
            submit(0)
            for fi in range(len(meta.files)):
                submit(fi + 1)                     # read while this file's events are built and written
                got = {c: fut.result() for c, fut in futs.pop(fi)}
                lo = math.inf
                for j, c in enumerate(chans):
                    d = got.pop(c, None) or {k: np.zeros(0, dt) for k, dt in MEASURED.items()}
                    if not len(d["ttt"]):
                        continue
                    d["t"] = record_times(d, meta.ref)
                    lo = min(lo, float(d["t"].min()))
                    cst[c] = add_stats(cst[c], chan_stats(d, meta.ref))
                    h = charge_hists([d])[0]
                    qh[j]["hist"], qh[j]["neg"] = add_hist(qh[j]["hist"], h["hist"]), qh[j]["neg"] + h["neg"]
                    tt, tb = d["ttt"].astype(np.int64), d["tbusy"].astype(np.int64)
                    e = edge[c]
                    back = int((np.diff(tt) < 0).sum()) + int(e is not None and tt[0] < e["ttt_last"])
                    edge[c] = {"ttt_last": int(tt[-1]), "tb_last": int(tb[-1]), "n": len(tt) + (e["n"] if e else 0),
                               "tb_first": e["tb_first"] if e else int(tb[0]), "back": back + (e["back"] if e else 0),
                               "lo": min(int(tt.min()), e["lo"] if e else int(tt.min())),
                               "hi": max(int(tt.max()), e["hi"] if e else int(tt.max()))}
                    pool[c] = {key: np.concatenate([pool[c][key], d[key]]) for key in POOL}
                del got
                if lo < bound_hi:
                    sys.exit(f"ERROR: {meta.name}: file {fi} has LYSO records {(bound_hi - lo) / 1e3:.1f} us earlier "
                             "than its channels' records in the files before allow (a channel's records out of time "
                             "order from file to file): these runs need the whole run in memory, which this version "
                             "no longer does")
                bound = stream_bound(meta, fi, edge)
                bound_hi = max(bound_hi, bound)
                final, pool = split_final(pool, chans, bound, window)
                ev = build_events(argparse.Namespace(chans=chans, chan=final), window)
                del final
                if not len(ev["complete"]):
                    continue
                s, X, Y, xx, yy = pqrs_position(ev)
                pix = event_crystals(idm.lut, s, xx, yy)
                writer.add(lyso_tree(meta, ev, s, X, Y, xx, yy, pix, 3, pitch))
                mst = add_stats(mst, mult_stats(ev))
                c = ev["complete"]
                keep["s"].append(s[c])
                keep["xx"].append(xx[c].astype(np.int32))
                keep["yy"].append(yy[c].astype(np.int32))
                del ev, s, X, Y, xx, yy, pix
        bar.close()
        if any(len(pool[c]["t"]) for c in chans):
            sys.exit(f"ERROR: {meta.name}: records left over after the last file (a bug of the file-by-file reading)")
        if mst is None:
            sys.exit(f"ERROR: {meta.name}: no record in the LYSO channels " + ", ".join(f"ch{c}" for c in chans))
        writer.close()
        for c in chans:
            if edge[c] is not None and edge[c]["back"]:
                print(f"WARNING: ch{c}: ttt goes back {edge[c]['back']} time(s) inside the run "
                      "(a counter reset?): the event building needs time-ordered records")
        seen = [edge[c] for c in chans if edge[c] is not None]
        meta.span_s = (max(e["hi"] for e in seen) - min(e["lo"] for e in seen)) * mc.NS_PER_TICK * 1e-9
        meta.busy = {c: float((edge[c]["tb_last"] - edge[c]["tb_first"]) * mc.NS_PER_BUSY_TICK * 1e-9 / meta.span_s)
                     if edge[c] is not None and edge[c]["n"] > 1 and meta.span_s > 0 else 0.0 for c in chans}
        cst = {c: cst[c] or chan_stats({k: np.zeros(0, dt) for k, dt in MEASURED.items()}, meta.ref) for c in chans}
        s_c = np.concatenate(keep["s"])
        xx_c, yy_c = (np.concatenate(keep[k]).astype(np.int64) for k in ("xx", "yy"))
        del keep
        print(f"{meta.name}: {mst['n_ev']:,} events, {mst['complete']:,} complete; "
              f"busy " + ", ".join(f"{100 * meta.busy[c]:.0f} %" for c in chans))
        if en_fixed is None:
            en, en_how = energy_range(s_c, args), \
                ("given" if args.en_max else f"en_max = {EN_PERCENTILE} percentile of s, rounded up")
        else:
            en = en_fixed
        print(f"{meta.name}: PQRS analysis -> {out}")
        S = event_sums(s_c, xx_c, yy_c, en, idm)
        del s_c, xx_c, yy_c
        res = res_from_sums(S, en, idm)
        if not res.crystals:
            print(f"  {res.why}")
        block = (run_lines(meta, cst, mst), mst["n_ev"], mst["complete"])
        outputs(out, f"Run {meta.name}", foot_of(meta.name), [block], res, qh, chans, args, en_how)
        mc.write_info(tmp, events_info(meta, args, en, res.crystals, 3, f"reference ID map {idm.path}", pitch))
        os.replace(tmp, path)
    except BaseException:
        for fl in futs.values():
            for _, fut in fl:
                fut.cancel()
        writer.close()
        if os.path.exists(tmp):
            os.remove(tmp)
        raise
    save_partial(os.path.join(out, PARTIAL_RECORDS), records_key(meta.folder, chans, args, idm, meta.file_ids),
                 records_arrays(block[0], block[1], block[2], qh, path))
    save_partial(os.path.join(out, PARTIAL_EVENTS), events_key(en, idm, path), S)


def records_state(folder, args, chans, idm):
    """The run's partial_records if it fits the raw files and the settings, and its lyso_events.root is the one
    written with it; else None."""
    out = run_pqrs_dir(folder)
    R = load_partial(os.path.join(out, PARTIAL_RECORDS))
    ev_path = os.path.join(out, "lyso_events.root")
    if mc.reduction_of(folder) is not None:          # 1.7.2: made from the full data, never again
        old = R["key"] if R is not None else None
        new = records_key(folder, chans, args, idm, file_ids=old.get("files") if old else None)
        if old != new:
            diff = ", ".join(k for k in new if old is None or old.get(k) != new[k]) if old else "missing"
            sys.exit(f"ERROR: {os.path.basename(folder)} is reduced ({mc.REDUCTION_FILE}) and its "
                     f"{PARTIAL_RECORDS} does not fit these settings ({diff}): it cannot be made again from the "
                     "reduced raw data; analyse the reduced runs with the settings they were made with")
        return R
    if R is None or R["key"] != records_key(folder, chans, args, idm) or not os.path.isfile(ev_path):
        return None
    if json.loads(str(R["events_file"])) != file_id(ev_path):
        return None
    return R


def ensure_runs(runs, args, en_fixed, en_how, idm, chans):
    """Pass 1: every run gets its per-run analysis (analyse_run) where its partial_records is missing or out of
    date (made by an older pqrs_area.py, other raw files, gate, window or ID map). Returns the runs redone."""
    redo = [f for f in runs if records_state(f, args, chans, idm) is None]
    for i, folder in enumerate(redo):
        print(f"---- {os.path.basename(folder)}: per-run LYSO analysis first ({i + 1} of {len(redo)}; "
              "no partial_records.npz for these settings) ----")
        analyse_run(folder, args, en_fixed, en_how, idm)
    return redo


def freeze(runs, args, setup, idm, chans):
    """--freeze: the energy range of all the runs -> setups/frozen/<setup>.toml."""
    path = frozen_path(setup)
    if os.path.exists(path) and not args.force:
        sys.exit(f"ERROR: {path} exists (en {read_frozen(path)}); --force replaces it (a dated copy is kept)")
    ensure_runs(runs, args, None, "", idm, chans)
    en, n = energy_of_runs(runs, args)
    if os.path.exists(path):
        bak = f"{path}.{datetime.datetime.now():%Y%m%d_%H%M%S}.bak"
        os.replace(path, bak)
        print(f"Old file kept as {bak}")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    name = mc.combined_name(runs)
    text = (f"# Frozen constants of setup {setup.name}: every run of the setup uses them, so the runs can be summed\n"
            f"# one after the other (pqrs_area.py --combined-only, combine_run_analysis.sh step 5).\n"
            f"# Made {datetime.datetime.now():%Y-%m-%d %H:%M} by pqrs_area.py {VERSION} --freeze from {name}: "
            f"{n:,} complete LYSO events.\n"
            f"# May be edited by hand; the runs' partial_events.npz are then made again by themselves.\n\n"
            f"[lyso]\n"
            f"en_min = {en[0]:.1f}    # ADC x ns: bottom of the crystal spectra and the flood-map cut (en_max / 10)\n"
            f"en_max = {en[1]:.1f}   # ADC x ns: top of the crystal spectra ({EN_PERCENTILE} % of s below it, "
            f"rounded up)\n"
            f"en_bin = {en[2]:.1f}      # ADC x ns: spectrum bin (en_max / {N_EN_BINS})\n")
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    print(f"Frozen energy range of {setup.name}: en_min {en[0]:.0f}, en_max {en[1]:.0f}, bins of {en[2]:.1f} "
          f"ADC x ns (from {n:,} complete events of {name}) -> {path}")


def combined_sequential(runs, args, setup, idm, chans):
    """All the runs together, one run after the other: each run's partial files (made where missing or out of
    date) are added up; memory = one run + the sums."""
    en, en_how = fixed_energy(args, setup)
    ensure_runs(runs, args, en, en_how, idm, chans)
    if en is None:
        en, _ = energy_of_runs(runs, args)
        en_how = f"en_max = {EN_PERCENTILE} percentile of s of all the runs (log bins of 0.01 %), rounded up"
    print(f"Energy range: {en[0]:.0f} .. {en[1]:.0f} ADC x ns in bins of {en[2]:.1f} ({en_how})")
    name = mc.combined_name(runs)
    S, qh, blocks, remade = None, [{"hist": np.zeros(0, np.int64), "neg": 0} for _ in chans], [], 0
    bar = Progress(f"Summing {len(runs)} runs", len(runs))
    for folder in runs:
        R = records_state(folder, args, chans, idm)
        if R is None:                                    # changed since pass 1 (another analysis?)
            sys.exit(f"ERROR: {folder}: its LYSO results changed while the runs were summed; start again")
        blocks.append((json.loads(str(R["lines"])), int(R["n_events"]), int(R["n_complete"])))
        for j in range(len(chans)):
            qh[j]["hist"] = add_hist(qh[j]["hist"], R[f"q{j}"])
            qh[j]["neg"] += int(R["neg"][j])
        out = run_pqrs_dir(folder)
        ev_path = os.path.join(out, "lyso_events.root")
        E = load_partial(os.path.join(out, PARTIAL_EVENTS))
        if mc.reduction_of(folder) is not None and (E is None or {k: v for k, v in E["key"].items() if k != "events_file"}
                                                     != {k: v for k, v in events_key(en, idm, ev_path).items()
                                                         if k != "events_file"}):
            sys.exit(f"ERROR: {os.path.basename(folder)} is reduced ({mc.REDUCTION_FILE}) and its {PARTIAL_EVENTS} "
                     f"{'is missing' if E is None else 'has another energy range or ID map'}: it cannot be made again "
                     "from the shrunk lyso_events.root (the setup's frozen energy range and ID map must stay those "
                     "of the reduced runs)")
        if E is None or (mc.reduction_of(folder) is None and E["key"] != events_key(en, idm, ev_path)):
            E = events_from_file(ev_path, en, idm)
            save_partial(os.path.join(out, PARTIAL_EVENTS), events_key(en, idm, ev_path), E)
            remade += 1
        E = {k: (v.item() if isinstance(v, np.ndarray) and v.ndim == 0 else v) for k, v in E.items() if k != "key"}
        S = add_sums(S, E)
        bar.update(1, os.path.basename(folder))
    bar.close()
    if remade:
        print(f"  partial_events.npz made again for {remade} run(s) (energy range or ID map changed)")
    res = res_from_sums(S, en, idm)
    if not res.crystals:
        print(f"  {res.why}")
    n_pos = int(S["s_full"].sum())
    above = int(S["s_full"][int(math.ceil(en[1] / en[2] - 1e-9)):].sum())     # en_max = 1000 en_bin: exact
    pct = 100.0 * above / max(n_pos, 1)
    extra = [f"Complete events above en_max: {above:,} of {n_pos:,} ({pct:.2f} %; the "
             f"{EN_PERCENTILE} percentile rule leaves 0.5 % or less)"]
    if en_how.startswith("frozen") and n_pos and not (DRIFT_LIMITS_PCT[0] <= pct <= DRIFT_LIMITS_PCT[1]):
        extra.append(f"WARNING: {pct:.2f} % above the frozen en_max (expected {DRIFT_LIMITS_PCT[0]}-"
                     f"{DRIFT_LIMITS_PCT[1]} %): the LYSO's energy scale may have changed since the frozen range was "
                     f"made; check, and make it again with pqrs_area.py <runs> --freeze --force")
        print(extra[-1])
    out = mc.combined_out(runs, "LYSO/pqrs", args.out)
    print(f"{name}: outputs -> {out}")
    outputs(out, f"Runs {name}", foot_of(name), blocks, res, qh, chans, args, en_how, extra, combined=True)


# =====================================================================
# --build-id-map: the setup's reference crystal ID map (was lyso_id_map.py 1.0.0, + the run-186 study)
# =====================================================================

def height_flood(runs, en_min):
    """Step 1: the flood map (MAP x MAP) of the runs' complete events with s > en_min, positions from the corner
    heights hP..hS of each lyso_events.root (whatever pqrs_area.py version made it). Also the number of complete
    events and of those in the map."""
    M = np.zeros((MAP, MAP), np.int64)
    n_complete = n_map = 0
    bar = Progress(f"Flood map of {len(runs)} run(s)", len(runs))
    for folder in runs:
        mc.refuse_reduced(folder, "a flood map from its lyso_events.root (only the LYSO events near TOF events)")
        path = os.path.join(run_pqrs_dir(folder), "lyso_events.root")
        if not os.path.isfile(path):
            sys.exit(f"ERROR: no {path}: run pqrs_area.py on {os.path.basename(os.path.normpath(folder))} first")
        L = {k: np.asarray(v) for k, v in ROOT.RDataFrame("events", path).Filter("complete == 1")
             .AsNumpy(["complete", "s"] + [f"h{r}" for r in READOUTS]).items()}     # complete events only
        c = L["complete"] == 1
        s = L["s"][c].astype(np.float64)
        _, _, xx, yy = flood_bins(*(L[f"h{r}"][c].astype(np.float64) for r in READOUTS), np.ones(len(s), bool))
        ok = np.isfinite(s) & (s > en_min) & (xx >= 0) & (yy >= 0) & (xx < MAP) & (yy < MAP)
        M += np.bincount(xx[ok] * MAP + yy[ok], minlength=MAP * MAP).reshape(MAP, MAP)
        n_complete += int(c.sum())
        n_map += int(ok.sum())
        bar.update(1, os.path.basename(folder))
    bar.close()
    return M, n_complete, n_map


def disk_events(M, a, b, r=SPOT_R):
    """The events of M within r bins of (a, b) and their count-weighted centre."""
    a, b = int(round(a)), int(round(b))
    a0, a1, b0, b1 = max(a - r, 0), min(a + r + 1, MAP), max(b - r, 0), min(b + r + 1, MAP)
    dy, dx = np.mgrid[a0 - a:a1 - a, b0 - b:b1 - b]
    w = M[a0:a1, b0:b1].astype(np.float64) * (dx ** 2 + dy ** 2 <= r * r)
    if w.sum() <= 0:
        return 0.0, float(a), float(b)
    ra, cb = np.mgrid[a0:a1, b0:b1]
    return float(w.sum()), float((w * ra).sum() / w.sum()), float((w * cb).sum() / w.sum())


def contrast_spots(M):
    """Step 2: the spots of M, (xx, yy, events within SPOT_R bins) each, and how many weak ones were dropped."""
    from scipy import ndimage as ndi
    from scipy.spatial import cKDTree
    Mf = M.astype(np.float64)
    g = ndi.gaussian_filter(Mf, SPOT_SMOOTH, mode="nearest")
    c = g / np.maximum(ndi.gaussian_filter(Mf, SPOT_BACKGROUND, mode="nearest"), 1e-6)
    peak = (c == ndi.maximum_filter(c, size=SPOT_BOX, mode="nearest")) & (c > SPOT_CONTRAST)
    out = []
    for a, b in zip(*np.nonzero(peak)):
        n, ca, cb = disk_events(M, a, b)
        if n >= SPOT_MIN_EVENTS:
            out.append((ca, cb, n))
    spots = np.array(out).reshape(-1, 3)
    if len(spots) <= 5:
        return spots, 0
    _, near = cKDTree(spots[:, :2]).query(spots[:, :2], k=5)
    weak = spots[:, 2] / np.median(spots[near[:, 1:], 2], axis=1) < SPOT_WEAK
    return spots[~weak], int(weak.sum())


def nb_spacing(site, P):
    """The median distance from a site to its lattice neighbours (row +-1, col +-1) in P {site: (xx, yy)}."""
    r, c = site
    d = [math.hypot(*(P[site] - P[n])) for n in ((r + 1, c), (r - 1, c), (r, c + 1), (r, c - 1)) if n in P]
    return float(np.median(d)) if d else 25.0


def seeds_from_map(ref, spots, M):
    """Step 3 with a map (heights): its crystals, each on the nearest free spot within SNAP x its spacing; those
    placed by hand stay where they are (added to the spots). Returns {(row, col): spot}, the spot positions and
    events, the hand-placed sites and the summary lines."""
    seed = {(int(r), int(c)): np.array([a, b], np.float64) for r, c, a, b in zip(ref.row, ref.col, ref.xx, ref.yy)}
    hand = sorted((int(r), int(c)) for r, c, s in zip(ref.row, ref.col, ref.source) if s == "hand")
    pos, events = list(spots[:, :2]), list(spots[:, 2])
    node = {}
    for st in hand:
        node[st] = len(pos)
        pos.append(seed[st])
        events.append(disk_events(M, *seed[st])[0])
    pos, events = np.array(pos).reshape(-1, 2), np.array(events)
    free = np.ones(len(pos), dtype=bool)
    free[list(node.values())] = False
    lost = []
    for st, p in seed.items():
        if st in node:
            continue
        d = np.hypot(pos[:, 0] - p[0], pos[:, 1] - p[1])
        d[~free] = np.inf
        k = int(np.argmin(d))
        if d[k] < SNAP * nb_spacing(st, seed):
            node[st] = k
            free[k] = False
        else:
            lost.append(st)
    lines = [f"3. Seeds: the {len(seed)} crystals of {os.path.basename(ref.path)}" + (f" ({ref.built})" if ref.built else "")
             + f"; {len(node) - len(hand)} on a spot within {SNAP:g} x their spacing, {len(hand)} placed by hand (kept)"]
    if lost:
        lines.append(f"   {len(lost)} without a spot near them (left to the walks): " + " ".join(f"{r},{c}" for r, c in lost))
    return node, pos, events, set(hand), lines


def grow_lattice(pos):
    """Lattice sites (i, j) relative to the spot nearest the map centre -> spot index, the best match first: each
    empty site predicted from its neighbours (row neighbour + column neighbour - their diagonal; else straight on)."""
    seed = int(np.argmin(np.hypot(pos[:, 0] - MAP / 2 + 0.5, pos[:, 1] - MAP / 2 + 0.5)))
    d = pos - pos[seed]
    dist = np.hypot(d[:, 0], d[:, 1])
    dist[seed] = np.inf
    near = np.argsort(dist)[:8]
    er = d[near][np.argmax(np.abs(d[near, 0]) - np.abs(d[near, 1]))]
    er = er if er[0] > 0 else -er                                   # +row: +xx
    ec = d[near][np.argmax(np.abs(d[near, 1]) - np.abs(d[near, 0]))]
    ec = ec if ec[1] > 0 else -ec                                   # +col: +yy
    node = {(0, 0): seed}
    free = np.ones(len(pos), dtype=bool)
    free[seed] = False
    dirs = ((1, 0), (-1, 0), (0, 1), (0, -1))

    def step(n, di, dj):
        back = (n[0] - di, n[1] - dj)
        if back in node:
            return pos[node[n]] - pos[node[back]]
        acc = [pos[node[(a + di, c + dj)]] - pos[k] for (a, c), k in node.items()
               if (a + di, c + dj) in node and abs(a - n[0]) + abs(c - n[1]) <= 2]
        if acc:
            return np.mean(acc, axis=0)
        base = er if di else ec
        return base if di + dj > 0 else -base

    while True:
        best = None
        for t in {(a + di, c + dj) for (a, c) in node for di, dj in dirs} - set(node):
            preds, scales = [], []
            for di in (1, -1):
                for dj in (1, -1):
                    n1, n2, dg = (t[0] - di, t[1]), (t[0], t[1] - dj), (t[0] - di, t[1] - dj)
                    if n1 in node and n2 in node and dg in node:
                        preds.append(pos[node[n1]] + pos[node[n2]] - pos[node[dg]])
                        scales.append(0.5 * (np.hypot(*(pos[node[n1]] - pos[node[dg]])) +
                                             np.hypot(*(pos[node[n2]] - pos[node[dg]]))))
            quality = 1.0
            if not preds:
                for di, dj in dirs:
                    n = (t[0] - di, t[1] - dj)
                    if n in node:
                        st = step(n, di, dj)
                        preds.append(pos[node[n]] + st)
                        scales.append(float(np.hypot(*st)))
                quality = 1.3 if len(preds) >= 2 else 1.6
            pr, sc = np.mean(preds, axis=0), float(np.mean(scales))
            dd = np.hypot(pos[:, 0] - pr[0], pos[:, 1] - pr[1])
            dd[~free] = np.inf
            k = int(np.argmin(dd))
            if dd[k] / sc < GROW_TOL and (best is None or dd[k] / sc * quality < best[0]):
                best = (dd[k] / sc * quality, t, k)
        if best is None:
            return node
        node[best[1]] = best[2]
        free[best[2]] = False


def lattice_design(i, j):
    u, v = np.asarray(i, np.float64) / 10.0, np.asarray(j, np.float64) / 10.0
    return np.column_stack([u ** a * v ** b for a in range(GROW_DEGREE + 1) for b in range(GROW_DEGREE + 1 - a)])


def fit_lattice(node, pos):
    ij = np.array(list(node.keys()))
    k = np.array(list(node.values()))
    A = lattice_design(ij[:, 0], ij[:, 1])
    cx = np.linalg.lstsq(A, pos[k, 0], rcond=None)[0]
    cy = np.linalg.lstsq(A, pos[k, 1], rcond=None)[0]
    return cx, cy, np.hypot(A @ cx - pos[k, 0], A @ cy - pos[k, 1])


def match_lattice(node, pos):
    """The smooth polynomial of the inner sites, predicted for every site (-GROW_SPAN .. GROW_SPAN - 1 around the
    first spot) and matched one to one to the spots (least total squared distance, none farther than GROW_TOL
    spacings); fit and match repeated with all the matched sites. Returns the sites, the last fit and log lines."""
    from scipy.optimize import linear_sum_assignment
    n_side = 2 * GROW_SPAN
    I, J = np.meshgrid(np.arange(-GROW_SPAN, GROW_SPAN), np.arange(-GROW_SPAN, GROW_SPAN), indexing="ij")
    I, J = I.ravel(), J.ravel()
    cur = {k: v for k, v in node.items() if max(abs(k[0] + 0.5), abs(k[1] + 0.5)) <= GROW_INNER}
    log = []
    for it in range(GROW_ITER):
        cx, cy, res = fit_lattice(cur, pos)
        A = lattice_design(I, J)
        G = np.stack([A @ cx, A @ cy], axis=1).reshape(n_side, n_side, 2)
        sp = np.full((n_side, n_side), np.nan)
        for a in range(n_side):
            for b in range(n_side):
                nb = [G[a + da, b + db] for da, db in ((1, 0), (-1, 0), (0, 1), (0, -1))
                      if 0 <= a + da < n_side and 0 <= b + db < n_side]
                sp[a, b] = np.mean([np.hypot(*(G[a, b] - q)) for q in nb])
        cut = (GROW_TOL * sp.ravel()) ** 2
        px, py = G[..., 0].ravel(), G[..., 1].ravel()
        d2 = (px[:, None] - pos[None, :, 0]) ** 2 + (py[:, None] - pos[None, :, 1]) ** 2
        big = 1e12
        C = np.where(d2 < cut[:, None], d2, big)
        dummy = np.full((len(I), len(I)), big)
        np.fill_diagonal(dummy, cut)
        r, c = linear_sum_assignment(np.hstack([C, dummy]))
        cur = {(int(I[a]), int(J[a])): int(b) for a, b in zip(r, c) if b < len(pos) and C[a, b] < big}
        log.append(f"   fit and match {it + 1}: fit residual median {np.median(res):.1f}, max {res.max():.1f} bins; "
                   f"{len(cur)} sites matched")
    cx, cy, res = fit_lattice(cur, pos)
    return cur, (cx, cy), log


def centre_on_lattice(coef):
    """The lattice coordinates (i, j) of the map centre: Newton on the fitted polynomial."""
    cx, cy = coef
    target = np.array([MAP / 2 - 0.5, MAP / 2 - 0.5])
    ij = np.zeros(2)
    for _ in range(30):
        A = lattice_design([ij[0]], [ij[1]])
        f = np.array([(A @ cx)[0], (A @ cy)[0]]) - target
        h = 1e-4
        Ai, Aj = lattice_design([ij[0] + h], [ij[1]]), lattice_design([ij[0]], [ij[1] + h])
        Jm = np.array([[((Ai @ cx)[0] - (A @ cx)[0]) / h, ((Aj @ cx)[0] - (A @ cx)[0]) / h],
                       [((Ai @ cy)[0] - (A @ cy)[0]) / h, ((Aj @ cy)[0] - (A @ cy)[0]) / h]])
        stepv = np.linalg.solve(Jm, f)
        ij -= stepv
        if np.abs(stepv).max() < 1e-6:
            break
    return ij


def seeds_grown(spots):
    """Step 3 without a map: the lattice grown from the centre, fitted and matched, numbered so that the map centre
    lies between rows and columns 10 and 11; its sites within GROW_KEEP of the centre are the seeds."""
    pos = spots[:, :2]
    grown = grow_lattice(pos)
    sites, coef, log = match_lattice(grown, pos)
    ci, cj = centre_on_lattice(coef)
    oi, oj = int(round(10.5 - ci)), int(round(10.5 - cj))
    off = (10.5 - ci - oi, 10.5 - cj - oj)
    node = {(i + oi, j + oj): k for (i, j), k in sites.items()
            if abs(i + oi - 10.5) < GROW_KEEP and abs(j + oj - 10.5) < GROW_KEEP}
    lines = [f"3. Seeds (no ID map with height positions to start from): a lattice grown from the spot nearest the "
             f"map centre, {len(grown)} sites"] + log + [
             f"   numbering: the map centre at row {ci + oi:.2f}, col {cj + oj:.2f} (10.5 = between crystals 10 and 11; "
             f"off by {off[0]:+.2f}, {off[1]:+.2f} spacings); seeds = the {len(node)} sites in rows and columns "
             f"{11 - GROW_KEEP}-{10 + GROW_KEEP}"]
    if max(abs(off[0]), abs(off[1])) > 0.3:
        lines.append("   WARNING: the map centre is not between four crystals: the numbering may be one off; "
                     "check flood_spots.png and edit the file")
    return node, pos, spots[:, 2], set(), lines


def walk(node, pos, free, axis):
    """Step 4 once along every line: axis 0 along the columns (the row number changes; the line is yy(xx)), axis 1
    along the rows. Adds sites to node; returns how many."""
    added = 0
    other = 1 - axis
    for line in range(1, NPIX + 1):
        sites = sorted((st for st in node if st[other] == line), key=lambda st: st[axis])
        if len(sites) < 3:
            continue
        p = np.array([pos[node[st]] for st in sites])
        coef = np.polyfit(p[:, axis], p[:, other], 2 if len(sites) >= 4 else 1)
        across = []                                   # the spacing to the neighbouring lines, for the tolerance
        for st in sites:
            for dl in (-1, 1):
                n = (st[0] + dl, st[1]) if other == 0 else (st[0], st[1] + dl)
                if n in node:
                    across.append(abs(pos[node[n]][other] - pos[node[st]][other]))
        tol = LINE_TOL * (np.median(across) if across else 20.0)
        for direction in (-1, 1):
            cur, prev = (sites[0], sites[1]) if direction < 0 else (sites[-1], sites[-2])
            while True:
                idx = cur[axis] + direction
                if not 1 <= idx <= NPIX:
                    break
                nxt = (idx, cur[1]) if axis == 0 else (cur[0], idx)
                if nxt in node:
                    prev, cur = cur, nxt
                    continue
                pc, pp = pos[node[cur]], pos[node[prev]]
                last = abs(pc[axis] - pp[axis]) / max(abs(cur[axis] - prev[axis]), 1)
                par = []                              # the same step on the parallel lines next to it, if known
                for side in (-1, 1):
                    a_ = (cur[0], cur[1] + side) if axis == 0 else (cur[0] + side, cur[1])
                    b_ = (nxt[0], nxt[1] + side) if axis == 0 else (nxt[0] + side, nxt[1])
                    if a_ in node and b_ in node:
                        par.append(abs(pos[node[b_]][axis] - pos[node[a_]][axis]))
                if par:
                    last = float(np.mean(par))
                gap = (pos[:, axis] - pc[axis]) * direction
                off = np.abs(pos[:, other] - np.polyval(coef, pos[:, axis]))
                ok = free & (gap > STEP_LO * last) & (gap < STEP_HI * last) & (off < tol)
                if not ok.any():
                    break
                k = int(np.argmin(np.where(ok, gap, np.inf)))
                node[nxt] = k
                free[k] = False
                added += 1
                prev, cur = cur, nxt
    return added


def lattice_checks(node, pos):
    """Step 5: order violations along the rows and columns, and the crystals off their neighbours' parallelogram."""
    P = {st: pos[k] for st, k in node.items()}
    bad = []
    for r in range(1, NPIX + 1):
        cs = sorted(c for (rr, c) in P if rr == r)
        bad += [f"row {r}: col {a} / {b}" for a, b in zip(cs, cs[1:]) if not P[(r, b)][1] > P[(r, a)][1]]
    for c in range(1, NPIX + 1):
        rs = sorted(r for (r, cc) in P if cc == c)
        bad += [f"col {c}: row {a} / {b}" for a, b in zip(rs, rs[1:]) if not P[(b, c)][0] > P[(a, c)][0]]
    odd = []
    for (r, c), p in P.items():
        preds = [P[(r + dr, c)] + P[(r, c + dc)] - P[(r + dr, c + dc)]
                 for dr in (1, -1) for dc in (1, -1) if (r + dr, c) in P and (r, c + dc) in P and (r + dr, c + dc) in P]
        if len(preds) >= 2:
            e = math.hypot(*(p - np.median(preds, axis=0))) / nb_spacing((r, c), P)
            if e > ODD_LIMIT:
                odd.append(f"{r},{c} ({e:.2f})")
    return bad, odd


def write_id_map(path, rows, head):
    """rows: (row, col, xx, yy, events, source); written under another name first, then renamed."""
    tmp = f"{path}.{os.getpid()}.writing"
    with open(tmp, "w", encoding="utf-8") as f:
        for h in head:
            f.write(f"# {h}\n")
        f.write("crystal,row,col,xx,yy,events,source\n")
        for r in sorted(rows, key=lambda t: (t[0], t[1])):
            f.write(f"{(r[0] - 1) * NPIX + r[1]},{r[0]},{r[1]},{r[2]:.2f},{r[3]:.2f},{r[4]:.0f},{r[5]}\n")
    os.replace(tmp, path)


def build_id_map(runs, args, setup):
    """--build-id-map: steps 1-5 of the docstring -> the setup's ID map file (or --id-map), and in the runs'
    combined LYSO/pqrs folder (or --out) id_map_summary.txt with flood_spots, flood_grid and crystal_counts."""
    import shutil
    path = os.path.abspath(os.path.expanduser(args.id_map)) if args.id_map else \
        os.path.splitext(setup.path)[0] + ID_MAP_SUFFIX
    if os.path.exists(path) and not args.force:
        sys.exit(f"ERROR: {path} exists (maybe edited by hand); --force builds it again (the old file is kept as a "
                 "dated copy)")
    name = mc.combined_name(runs)
    ranges = mc.run_ranges(runs, None)
    en, en_how = fixed_energy(args, setup)
    if en is None:
        en, _ = energy_of_runs(runs, args)
        en_how = f"en_max = {EN_PERCENTILE} percentile of s of these runs, rounded up"
    en_min = en[0]
    print(f"ID map from {name}: complete events with s > {en_min:.0f} ADC x ns ({en_how})")
    M, n_complete, n_map = height_flood(runs, en_min)
    spots, n_weak = contrast_spots(M)
    lines = [f"pqrs_area.py {VERSION} --build-id-map, {datetime.datetime.now():%Y-%m-%d %H:%M:%S}",
             f"Setup {os.path.basename(setup.path)}; ID map {path}", "",
             f"1. Flood map: runs {ranges} ({len(runs)}), {n_complete:,} complete events, {n_map:,} with s > "
             f"{en_min:.0f} ADC x ns ({en_how}); positions from the corner heights",
             f"2. Spots: {len(spots) + n_weak} (smoothed over {SPOT_SMOOTH:g} bin / over {SPOT_BACKGROUND:g} bins > "
             f"{SPOT_CONTRAST:g}, at least {SPOT_MIN_EVENTS} events within {SPOT_R} bins); {n_weak} weak ones dropped "
             f"(fewer than {SPOT_WEAK:g} x the events of their 4 nearest): {len(spots)} left"]
    if len(spots) < 9:
        sys.exit(f"ERROR: only {len(spots)} spots in the flood map of {name} ({n_map:,} events): too few for a map")
    ref = None
    if os.path.exists(path) and not args.own_map:
        ref = read_id_map(path, heights_only=False)
        if not ref.heights:
            lines.append(f"   {os.path.basename(path)} has charge positions (no '# {ID_POSITIONS}' line): its crystals "
                         "cannot seed the new map")
            ref = None
    if ref is not None:
        node, pos, events, hand, more = seeds_from_map(ref, spots, M)
    else:
        node, pos, events, hand, more = seeds_grown(spots)
    lines += more
    free = np.ones(len(pos), dtype=bool)
    free[list(node.values())] = False
    lines.append("4. Walks along the rows and columns:")
    for it in range(WALK_PASSES):
        a0, a1 = walk(node, pos, free, 0), walk(node, pos, free, 1)
        lines.append(f"   pass {it + 1}: +{a0} along the columns, +{a1} along the rows -> {len(node)} crystals")
        if a0 + a1 == 0:
            break
    bad, odd = lattice_checks(node, pos)
    missing = sorted({(r, c) for r in range(1, NPIX + 1) for c in range(1, NPIX + 1)} - set(node))
    lines += [f"5. Checks: {len(bad)} order violation(s)" + (": " + "; ".join(bad) if bad else ""),
              f"   off their neighbours' parallelogram by more than {ODD_LIMIT:g} spacings: {len(odd)}"
              + (": " + " ".join(odd) if odd else ""),
              f"   spots not used: {int(free.sum())}",
              f"   crystals without a spot ({len(missing)}): " + (" ".join(f"{r},{c}" for r, c in missing) or "none")]
    if bad:
        lines.append("   WARNING: crystals out of order: check flood_spots.png and edit the file")
    if os.path.exists(path):
        keep = f"{path}.{datetime.datetime.now():%Y%m%d_%H%M%S}.bak"
        shutil.copy2(path, keep)
        lines.append(f"Old file kept as {keep}")
    head = [f"LYSO crystal ID map of setup {os.path.basename(setup.path)} (pqrs_area.py reads it for every run of "
            "this setup)",
            f"{ID_POSITIONS} (pqrs_area.py 1.6.0): X = (hP + hQ - hR - hS) / h, Y = (hP + hS - hQ - hR) / h, "
            "h = hP + hQ + hR + hS (the corner pulse heights); xx = floor((X + 1) x 256), yy = floor((Y + 1) x 256)",
            f"built {datetime.date.today():%Y-%m-%d} by pqrs_area.py {VERSION} --build-id-map from runs {ranges}: "
            f"{n_map:,} complete events with s > {en_min:.0f} ADC x ns",
            "xx, yy: the spot's centre in the 512 x 512 flood map (bins, 0-based; xx down the rows, yy across)",
            "row, col: the crystal on the 20 x 20 panel, crystal = (row - 1) x 20 + col",
            f"events: complete events within {SPOT_R} bins of the spot; source: auto (found) or hand (placed by hand: "
            "--build-id-map keeps it)",
            "Crystals without a line have no spot (not resolved in the flood map) and get no events.",
            "To edit: move (xx, yy), add or delete a line, set source to hand; then rerun pqrs_area.py on the runs "
            "(their events get the new crystals; the combined folder's flood_spots.png shows the map)"]
    write_id_map(path, [(r, c, pos[k][0], pos[k][1], events[k], "hand" if (r, c) in hand else "auto")
                        for (r, c), k in node.items()], head)
    idm = read_id_map(path)
    counts = np.bincount(idm.lut.ravel(), weights=M.ravel(), minlength=NPIX * NPIX + 1)
    res = argparse.Namespace(countmap=M, idm=idm, lut=idm.lut, n_map=n_map, n_none=int(counts[0]), en_min=en_min,
                             has=np.zeros((NPIX, NPIX), dtype=bool), sc1=np.rint(counts[1:]).astype(np.int64))
    res.has[idm.row - 1, idm.col - 1] = True
    per = counts[idm.crystal]
    lines += ["", f"ID map: {len(idm.row)} crystals with a spot ({len(hand)} by hand) -> {path}",
              f"  events per crystal (cells, as the runs get them): min {per.min():,.0f}, median {np.median(per):,.0f}, "
              f"max {per.max():,.0f}",
              f"  events in the map without a crystal: {counts[0]:,.0f} ({100 * counts[0] / max(n_map, 1):.1f} %)",
              "  crystals per row: " + ", ".join(f"{r}: {int((idm.row == r).sum())}" for r in range(1, NPIX + 1)),
              "", "Next: rerun pqrs_area.py on the runs of this setup (each run's events get the new crystals), then "
              "the LYSO steps after it."]
    out = mc.combined_out(runs, "LYSO/pqrs", args.out)
    foot, warn = foot_of(name), crystal_warning(res)
    make_plots([(1.7, plot_spots, (res, os.path.join(out, "flood_spots.png"), foot, warn), {}),
                (0.9, plot_grid, (res, os.path.join(out, "flood_grid.png"), foot, warn), {}),
                (1.6, plot_counts, (res, os.path.join(out, "crystal_counts.png"), foot, warn), {})])
    with open(os.path.join(out, "id_map_summary.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"Summary and plots (flood_spots, flood_grid, crystal_counts): {out}")


# =====================================================================
# main
# =====================================================================

def main_in_memory(runs, args):
    """Without a reference ID map (or with --own-map): every run's records in memory, as before 1.4.0."""
    data, evs = [], []
    for folder in runs:
        run = read_run(folder, args)
        ev = build_events(run, args.window)
        data.append(run)
        evs.append(ev)
        print(f"{run.name}: {len(ev['complete']):,} events, {int(ev['complete'].sum()):,} complete; "
              f"busy " + ", ".join(f"{100 * run.busy[c]:.0f} %" for c in run.chans))
    if len({tuple(r.chans) for r in data}) > 1:
        sys.exit("ERROR: the runs read different LYSO channels; analyse them separately")
    pos = [pqrs_position(ev) for ev in evs]
    s_all = np.concatenate([p[0][np.isfinite(p[0])] for p in pos])
    en = energy_range(s_all, args)
    en_how = "given" if args.en_max else f"en_max = {EN_PERCENTILE} percentile of s, rounded up"
    print(f"Energy range: {en[0]:.0f} .. {en[1]:.0f} ADC x ns in bins of {en[2]:.1f}")
    chans = data[0].chans
    several = len(data) > 1 or args.combined_only
    name = mc.combined_name(runs)
    id_maps = {}

    def idm_of(run):                                # the run's reference ID map (read once per file), or None
        path = id_map_path(args, run)
        if path is not None and path not in id_maps:
            id_maps[path] = read_id_map(path)
            print(f"Crystal IDs from {path}: {len(id_maps[path].row)} crystals with a spot")
        return id_maps.get(path)
    if all(idm_of(r) is None for r in data):
        print("No crystal ID map (setups/<setup>" + ID_MAP_SUFFIX + "): crystals from each map's own spots")
    res_all = None
    if several:              # the map of all the runs first: the crystals of the runs too short for their own
        print(f"{name}: PQRS analysis of all the runs together")
        s_cat = np.concatenate([p[0] for p in pos])
        res_all = pqrs_area(s_cat, *(np.concatenate([p[k] for p in pos]) for k in (3, 4)), en, idm_of(data[0]))
        res_all.__dict__.update(spectra_sums(s_cat, en))
        if not res_all.crystals:
            print(f"  {res_all.why}")
    if not args.combined_only:
        for run, ev, (s, X, Y, xx, yy) in zip(data, evs, pos):
            out = run_pqrs_dir(run.folder)
            print(f"{run.name}: PQRS analysis -> {out}")
            res = pqrs_area(s, xx, yy, en, idm_of(run))
            res.__dict__.update(spectra_sums(s, en))
            if not res.crystals:
                print(f"  {res.why}")
            outputs(out, f"Run {run.name}", foot_of(run.name),
                    [(run_lines(run, {c: chan_stats(run.chan[c], run.ref) for c in chans}, mult_stats(ev)),
                      len(ev["complete"]), int(ev["complete"].sum()))], res,
                    charge_hists([run.chan[c] for c in chans]), chans, args, en_how)
            pix, kind = np.zeros(len(s), np.int64), 0
            if res.crystals or res.idm is not None:     # the ID map gives crystals at any number of events
                pix, kind = event_crystals(res.lut, s, xx, yy), (3 if res.idm is not None else 1)
            elif res_all is not None and res_all.crystals:
                pix, kind = event_crystals(res_all.lut, s, xx, yy), 2
                print(f"  its events' crystals: from the map of all {len(data)} runs together")
            pitch = crystal_pitch(args, run)
            path = os.path.join(out, "lyso_events.root")
            mc.write_tree(path, "events", lyso_tree(run, ev, s, X, Y, xx, yy, pix, kind, pitch))
            mc.write_info(path, events_info(run, args, en, res.crystals, kind,
                                            ["none", "the run's own", f"all the runs given: {name}",
                                             f"reference ID map {res.idm.path if res.idm else ''}"][kind], pitch))
    if several:
        out = mc.combined_out(runs, "LYSO/pqrs", args.out)
        print(f"{name}: outputs -> {out}")
        chan_data = [{"charge": np.concatenate([r.chan[c]["charge"] for r in data]),
                      "flags": np.concatenate([r.chan[c]["flags"] for r in data])} for c in chans]
        outputs(out, f"Runs {name}", foot_of(name),
                [(run_lines(r, {c: chan_stats(r.chan[c], r.ref) for c in chans}, mult_stats(e)), len(e["complete"]),
                  int(e["complete"].sum())) for r, e in zip(data, evs)],
                res_all, charge_hists(chan_data), chans, args, en_how, combined=True)


def arg_parser():
    """The options (also direct_run.py's: the key its LYSO results get with the defaults)."""
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[1], formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("runs", nargs="+", help="runs: numbers, ranges (102-107), comma lists or run folders")
    ap.add_argument("--channels", help="P,Q,R,S channel IDs (default: the LYSO detector of the run's setup)")
    ap.add_argument("--setup", help="setup file (default: the one valid for the run's date)")
    ap.add_argument("--window", type=float, default=WINDOW_NS, help=f"event window, ns (default {WINDOW_NS:.0f})")
    ap.add_argument("--en-max", type=float, help="top of the energy range, ADC x ns (default: the setup's frozen "
                                                 "range, else from the data)")
    ap.add_argument("--en-min", type=float, help="bottom of the energy range and the flood-map cut (default en_max/10)")
    ap.add_argument("--en-bin", type=float, help="spectrum bin, ADC x ns (default en_max/1000)")
    ap.add_argument("--combined-only", action="store_true", help="only the analysis of all the runs together")
    ap.add_argument("--freeze", action="store_true",
                    help="write the energy range of the given runs as the setup's frozen range\n"
                         "(setups/frozen/<setup>.toml) and stop")
    ap.add_argument("--build-id-map", action="store_true",
                    help="build the setup's crystal ID map (setups/<setup>_lyso_id_map.csv, or --id-map) from the\n"
                         "given runs' lyso_events.root and stop; seeds: the map it replaces (--own-map: grown anew)")
    ap.add_argument("--force", action="store_true",
                    help="with --freeze or --build-id-map: replace the file (a dated copy is kept)")
    ap.add_argument("--out", help="output folder of the combined analysis (default <data>/combined/<runs>/LYSO/pqrs)")
    ap.add_argument("--max-records", type=int, help="read at most this many records per channel and file (tests)")
    ap.add_argument("--id-map", help="crystal ID map file (default: setups/<setup>_lyso_id_map.csv of the run's setup)")
    ap.add_argument("--own-map", action="store_true",
                    help="find the crystals in each run's own map (PQRS_area.m), even when an ID map exists;\n"
                         "with --build-id-map: grow the lattice anew instead of starting from the old map")
    ap.add_argument("--gate", choices=("return", "t50"), default="return",
                    help="charge gate: return = trigger - 20 .. back at the baseline + 20 samples (default);\n"
                         "t50 = t50 - 20 .. t50 + 95 samples (before 2026-12-12)")
    return ap


def main():
    args = arg_parser().parse_args()

    try:
        runs = mc.parse_runs(args.runs)
    except ValueError as err:
        sys.exit(f"ERROR: {err}")
    firsts = [mc.run_files(f).first for f in runs]
    setups = [mc.choose_setup(args.setup, p) for p in firsts]
    setup = setups[0]
    if args.build_id_map:
        if len({s.path for s in setups}) > 1:
            sys.exit("ERROR: the runs belong to different setups (" + ", ".join(sorted({s.name for s in setups})) +
                     "): one ID map per setup")
        build_id_map(runs, args, setup)
        print("done")
        return
    path = id_map_path(args, argparse.Namespace(files=[firsts[0]]))
    if path is None:
        if args.freeze:
            sys.exit(f"ERROR: --freeze needs the setup's crystal ID map (setups/{setup.name}{ID_MAP_SUFFIX}); "
                     "make it first with pqrs_area.py <runs> --build-id-map")
        if len(runs) > 1 or args.combined_only:
            print(f"No crystal ID map for {setup.name} (or --own-map): every run's records are kept in memory "
                  "together (~0.25 GiB per million)")
        main_in_memory(runs, args)
        print("done")
        return
    if len({s.path for s in setups}) > 1:
        sys.exit("ERROR: the runs belong to different setups (" + ", ".join(sorted({s.name for s in setups})) +
                 "): take the runs of one setup")
    idm = read_id_map(path)
    print(f"Crystal IDs from {path}: {len(idm.row)} crystals with a spot")
    chans, _ = lyso_channels(args, firsts[0])
    if args.freeze:
        freeze(runs, args, setup, idm, chans)
        print("done")
        return
    if not args.combined_only:
        en, en_how = fixed_energy(args, setup)
        for folder in runs:
            if mc.reduction_of(folder) is not None:     # 1.7.2: never from the reduced raw data
                print(f"{os.path.basename(folder)}: reduced ({mc.REDUCTION_FILE}): its LYSO results of the full data "
                      "are kept")
                continue
            analyse_run(folder, args, en, en_how, idm)
    if len(runs) > 1 or args.combined_only:
        combined_sequential(runs, args, setup, idm, chans)
    print("done")


if __name__ == "__main__":
    main()
