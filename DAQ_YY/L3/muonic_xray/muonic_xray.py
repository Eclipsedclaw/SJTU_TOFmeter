#!/usr/bin/env python3
"""
muonic_xray.py  -  L3: the LYSO spectrum of the muons that stop in the Al block (muonic X-rays)

A negative muon that stops in the Al block is caught by an Al atom and falls to the atom's ground state within
~1e-13 s, sending out muonic X-rays at once (Al: K-alpha 347 keV, K-beta 413 keV, L lines ~66 keV). The LYSO panel
2 cm under the block can see them at the time of the muon, in L2 muonic's prompt window.

This step reads only L2 muonic's results (../../L2/muonic/muonic_select.py: muonic.root, its tree 'tracks' and its
'info'). The tracks, the stop selection, the board-8 time offset and the matched LYSO events with their crystals
(found on the flood map by ../../scripts/pqrs_area.py) all come from there; no detector constant is applied here.

Selection, with L2 muonic's flags:
    candidates        one particle in the top and in the middle layer (one two-end hit, or neighbouring hits merged),
                      both points inside their paddles ('clean'); the straight line through the two points meets
                      the bottom layer inside its outer edges ('accepted': a muon that went on would cross it) and
                      has a path in the Al block ('into'); with or without a hit in the bottom layer (0.8.0, the
                      user's choice: loosen first, cut later; L2's 'vetoed' and 'bottom_hits' are kept for the cuts)
    prompt LYSO       the LYSO event of the candidate in L2's prompt window (board-8 offset +- the window)
      four corners    P, Q, R and S each once with a clean pulse: its signal s = P + Q + R + S (ADC x ns as
                      measured: no crystal gain, no keV) and its crystal on the flood map (row, column; the crystal's
                      centre in the panel's own frame)
      missing corners the other prompt events: the sum of the corners that have a charge (too low when a corner is
                      missing; no crystal); shown apart
    crystal           the four-corner events' crystal (L2 muonic: the setup's ID map on pqrs_area.py's flood map,
                      positions from the corner heights since pqrs_area.py 1.6.0), counted per crystal
Expected by chance: L2's LYSO event rate x the prompt window x the candidates (Lu-176 in the crystals).
Bottom TOF veto (0.12.0, the user 2026-12-17): the final LYSO spectra (stop_spectrum, stop_spectrum_xray,
stop_spectrum_logx) show only the candidates without any hit in the bottom layer (L2's 'vetoed' = 1: a muon that
stops in the block does not reach it; in the al_60d simulation 0.4 % of the Al X-ray events have a bottom hit), and
their chance expectation counts those candidates only. The summary, stop_crystals and stop_lyso_events.csv keep all.
Simulation (0.13.0, the user 2026-12-18; --sim DIR, '--sim none' leaves it out): stop_spectrum_xray also shows, in
orange, what the TOFmeter simulation of the lab setup expects (default SIM_DEFAULT, al_lab: condor --lab, the block
and the panel where they are, the paddles on a 4.2 cm pitch with the bottom ones along y; not drawn until that folder
holds its skims): its skims (xray_skim_slow.root, xray_skim_fast.root) through the same selection, one row per event:
the TOF trigger, one group of neighbouring bars in the top and in the middle layer (one particle), the line through
their points into the block and onto the bottom layer inside its outer edges, no bottom hit, the LYSO energy within
half the prompt window of the middle TOF (its LYSO time has no error) with every pixel added (as the four corners),
smeared on to the data's resolution (L3 lyso_energy's sigma/E), its own Lu-176 alone left out (the chance expectation
stands for it); each band scaled to the TOF data's duration (corner_select.exposure_s) x the LYSO's live share.

Energy (since 0.9.0, the user's choice 2026-12-15): the spectra use the Lu-176 scale of L3 lyso_energy, E = k x s
through 0 with k from the panel's own Lu-176 spectrum fitted with Geant4's Lu-176 decays at 150-1000 keV, nearest the
X-ray range (../lyso_energy/lyso_energy.py: its lyso_calibration.json of these runs together, in the L3 folder beside
this one, else the mean of the runs' own); the same k for every crystal (no crystal gains). --scale muon, or without
a Lu-176 scale: the muon-peak scale (0.4.0-0.8.1), E = k x s through 0 and the muon peak, the most probable s of the
straight through-going muons (Landau x Gauss fit, muon_common.langaus_fit, 0.5 to 2 x the most frequent s) set to the
muon peak's energy. That energy is measured (since 0.9.0, the user's choice 2026-12-15; 0.4.0-0.8.1: Geant4's): half
the muon peak of the user's 6 mm LYSO block, 4862.4 keV (MIP_PAPER: cosmic muons on their own slanted paths, like
these; the paper's track correction moved it by +1.2 % only), for the panel's 3 mm crystals (0.9.1; 0.9.0 also
multiplied it by a Geant4 path factor, 1.057); its error: half the paper's sigma 262.4 keV (the width of its peak,
not the error of its position). Geant4's value for the same muons (setups/simulation/<setup>_lyso_mip.toml, made by
lyso_mip_sim.py from ../../../simulation/scripts/lyso_mip_sim.sh) is shown for comparison. Without either scale the
spectra stay in ADC x ns.
    straight through-going   kept tracks ('clean') whose line crosses the LYSO panel, with a prompt LYSO event of
                             four clean corners, one particle in the bottom layer, and its point on the line through
                             the top and middle points: within 3 sigma in x and in y (the point's error and the
                             line's there added; across a paddle its width / sqrt 12)
Calibration points (energy_points.py; plots energy_calibration, lu176_humps): the muon peak (measured s, the energy
above), the shoulder and the peak of the central crystals' Lu-176 spectrum (measured s, the energy where Geant4's
Lu-176 decays made to look like the data have the same humps) and the source lines of setups/<setup>_lyso_sources.csv
(when it exists), each with its errors; a straight line E = a + b x s fitted through them with the errors of both
axes, reported with chi2/ndf and R^2 (shown and reported; the spectra keep the Lu-176 scale).
The panel's own spectrum (every complete LYSO event, mostly Lu-176) is added up run after run from each run's
LYSO/pqrs/partial_events.npz (pqrs_area.py; only its sum spectra read) and drawn in keV.

Usage (ROOT's environment, /usr/bin/python3):
    python3 muonic_xray.py --multi 102-107
    python3 muonic_xray.py /data/data/jiancheng/DAQ_yy_data/raw/run00105
    python3 muonic_xray.py /data/data/jiancheng/DAQ_yy_data/combined/run00102-00107/L2/muonic
    --scale lu176 (default) | muon: the spectra's keV scale
    --sim DIR | none: the simulation's skims for stop_spectrum_xray and corner/ (default: SIM_DEFAULT when it holds
                      them; corner/ then falls back to al_60d)
Needs L2 muonic's results of the same runs, made by muonic_select.py 0.3.2 or later on LYSO events of
pqrs_area.py 1.1.0 or later.
Output (several runs: <data>/combined/runAAAAA-BBBBB/L3/muonic_xray; one run: runNNNNN/L3/muonic_xray; an L2 muonic
folder given: the L3/muonic_xray beside its L2; or --out):
    muonic_xray_summary.txt   the selection step by step, the LYSO's live share, the chance expectation, the keV
                              scales, the calibration points and the line, the events
    stop_lyso_events.csv      every candidate with a prompt LYSO event (with its energy_kev on the spectra's scale,
                              energy_kev_line on the fitted line, and its bottom hits)
    plots/ (one plot per file; the spectra in keV, or in ADC x ns without a keV scale):
        lyso_mip_fit                     s of the straight through-going muons with the Landau x Gauss fit: the
                                         muon peak (a calibration point; the muon-peak scale)
        energy_calibration               the calibration points, E against s with their error bars, the straight
                                         line fitted through them (+-1 sigma band), the Lu-176 and the muon-peak
                                         scales for comparison; below, each point minus the line
        lu176_humps                      the central crystals' measured Lu-176 spectrum and Geant4's made to look
                                         like it, each with its two hump Gaussians: the Lu-176 points
        lyso_sum_spectrum                the panel's sum spectrum of every complete event in keV, en_min .. en_max
                                         (pqrs_area.py's LYSO/pqrs/sum_spectrum, there in ADC x ns); two Gaussians
                                         fitted to its Lu-176 humps (shoulder and peak), and Lu-176's onsets 290,
                                         395, 597 keV (307 keV gamma escaped, 202 keV escaped, all three kept)
                                         placed with the Lu-176 scale, with a 307 keV bracket
        stop_spectrum                    the four-corner prompt LYSO events of the candidates (this and the next
                                         two: only candidates without a bottom hit, the bottom TOF veto, 0.12.0)
        stop_spectrum_xray               every prompt LYSO event of the candidates with a charge, four corners or
                                         not, as a line (the four-corner ones also on their own), at 20-500 keV in
                                         5 keV bins (the simulation's spectra's range), the muonic Al lines marked
                                         (only with the keV scale); the simulation's expectation in orange (dashed:
                                         its events with a muonic X-ray of the block)
        stop_spectrum_logx               the same on a log energy axis from 10 keV (bins of equal width in log E):
                                         the X-ray range and the muon peak in one view
        stop_crystals                    the 20 x 20 panel: the candidates' four-corner prompt LYSO events per
                                         crystal (blank: no spot in setups/<setup>_lyso_id_map.csv)
    corner/                   (since 0.11.0) corner_select.py, run at the end on the same tracks: the muonic X-ray
                              selection chosen by hand from a corner plot, with the cuts of setups/<setup>_muonic.cuts,
                              the cut flow with the Al X-ray and chance LYSO events expected, the spectra before and
                              after the cuts, corner_events.csv (see corner_select.py)
    Dropped in 0.10.0 (the user, 2026-12-16; old files deleted): lyso_sum_spectrum_full (= pqrs_area.py's
    sum_spectrum_full in keV), stop_spectrum_missing_corners and stop_spectrum_all (both are the black line of
    stop_spectrum_xray and stop_spectrum_logx; why events lack corners is in the summary).
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import csv
import datetime
import json
import math
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, os.pardir, os.pardir, "common")))
import muon_common as mc  # noqa: E402
from muon_common import INK, INK2, MUTED, CATEGORICAL  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.patheffects as patheffects  # noqa: E402
from matplotlib.ticker import MaxNLocator  # noqa: E402

sys.path.insert(0, HERE)
import energy_points as ep  # noqa: E402  (the calibration points and the line; the hump fit)
from energy_points import fit_humps, two_gauss, HUMP_VARIATIONS  # noqa: E402,F401  (here until 0.8.1)

VERSION = "0.13.0"
L2_FILE = "muonic.root"
ID_MAP_SUFFIX = "_lyso_id_map.csv"   # setups/<setup>_lyso_id_map.csv: the crystal spots (pqrs_area.py --build-id-map)
NPIX = 20                       # crystals per side of the LYSO panel
RETIRED_PLOTS = ("lyso_sum_spectrum_full", "stop_spectrum_missing_corners", "stop_spectrum_all")   # dropped in 0.10.0
MIP_DIR = "simulation"          # setups/simulation/<setup>_lyso_mip.toml: the simulated muon peak, MeV (by
MIP_SUFFIX = "_lyso_mip.toml"   # lyso_mip_sim.py; a subfolder: every *.toml in setups/ itself is a setup file)
MIP_PAPER = {"mev": 4.8624, "sigma_mev": 0.2624, "mm": 6.0,          # the muon peak of the user's 6 mm LYSO block,
             "what": "Sun 2026, JINST 21 P11038, table 2, CH0"}       # after its track correction; sigma: width
PANEL_MM = 3.0                  # the panel's crystals (the user, 2026-12-15)
STEPS_ADC = (10e3, 20e3, 25e3, 50e3, 100e3, 200e3, 250e3, 500e3)   # bin widths to choose from (ADC x ns)
STEPS_KEV = (5, 10, 20, 25, 50, 100, 200, 250, 500, 1000)   # the same in keV
MAX_BINS = 80
LOGX_PER_DECADE = 20            # stop_spectrum_logx: bins of equal width in log E, this many a decade
LOGX_FROM = (10.0, 5e3)         # its lower end: 10 keV, or 5,000 ADC x ns without the keV scale
MIP_BINS = 80                   # lyso_mip_fit: at most this many bins up to the axis' end
STRAIGHT_SIGMA = 3.0            # straight through-going: the bottom point within this many sigma of the line
PARTIAL_EVENTS = os.path.join("pqrs", "partial_events.npz")   # in runNNNNN/LYSO: the run's spectra (pqrs_area.py)
SUM_KEYS = ("s_edges", "s_plot", "n_en", "s_full", "s_max", "n_low")   # its sum spectra: the only arrays read
LU_FILE = os.path.join("lyso_energy", "lyso_calibration.json")   # in an L3 folder: the Lu-176 scale (lyso_energy.py)
XRAY_VIEW = (20.0, 500.0, 5.0)    # stop_spectrum_xray: keV from, to, bin width (20-500 keV as the simulation's
                                  # spectra; 5 keV bins: the user, 2026-12-15; 0.8.1-0.9.1: 2 keV)
AL_LINES = ((r"L$_\alpha$", 66.1), (r"L$_\beta$", 89.2),     # the muonic Al lines, keV (measured energies)
            (r"K$_\alpha$", 346.8), (r"K$_\beta$", 412.9))
AL_MODEL = "65.7, 88.7, 354.9 and 420.6 keV"   # the same lines in Geant4's cascade model (the TOFmeter simulation)
SIM_ROOT = "/data/data/jiancheng/SJTU_TOFmeter-work/output/lyso/analysis"   # the TOFmeter LYSO runs' skims
SIM_DEFAULT = os.path.join(SIM_ROOT, "al_lab")   # stop_spectrum_xray's simulation (--sim): the lab setup (2026-12-18)
SIM_Z_MIDDLE = 40.1             # cm: the simulation's z of the middle layer (this frame's z = 0)
SIM_BOTTOM_NS = (-5.0, 50.0)    # its bottom hit: this long around its middle TOF (as corner_select)
SIM_SEED = 20261218             # its extra smearing (the same plot every time)
SIM_BANDS = {"slow": "muons below 1 GeV", "fast": "muons above 1 GeV"}   # its two runs (condor/..._czt_submit.sh)
LU_ONSETS = ((290.0, "the 307 keV γ escaped: 88 + 202 keV kept"),    # keV: where a Lu-176 decay's panel sum starts
             (395.0, "the 202 keV γ escaped: 88 + 307 keV kept"),    # (its electron, 0-596 keV, adds on top)
             (597.0, "all three γ kept: 88 + 202 + 307 keV"))
LU_GAMMA = 307.0                # keV: the gamma between the first and the last onset (597 - 290)
SCALES = ("lu176", "muon")      # --scale: the spectra's keV scale (the user, 2026-12-15: the Lu-176 one)
NEEDED = ("run", "event", "t_ns", "clean", "accepted", "into", "vetoed", "heavy", "late", "x_block", "y_block",
          "path_block_cm", "theta_tm_deg", "x_lyso", "y_lyso", "crosses_lyso", "lyso_core", "lyso_n",
          "lyso_dt_ns", "lyso_q", "lyso_complete", "lyso_mask", "lyso_flags", "lyso_n_records", "lyso_crystal",
          "lyso_row", "lyso_col", "lyso_xp_cm", "lyso_yp_cm", "lyso_map", "lyso_qP", "lyso_qQ", "lyso_qR", "lyso_qS")
MAP_TEXT = {0: "-", 1: "own", 2: "all runs", 3: "ID map"}
FLAG_WORDS = ((1, "short"), (2, "no-edge"), (4, "saturated"), (8, "clipped"), (16, "long"))   # pqrs_area.py's pulse flags


# ---- input and output ----

def locate(args):
    """The L2 muonic file and the output folder."""
    if args.multi is not None:
        runs = mc.select_runs(([args.source] if args.source else []) + args.multi)
        if len(runs) > 1:
            return (os.path.join(mc.combined_out(runs, "L2/muonic"), L2_FILE),
                    mc.combined_out(runs, "L3/muonic_xray", args.out))
        return (os.path.join(mc.level_of(runs[0], "L2"), "muonic", L2_FILE),
                args.out or os.path.join(mc.level_of(runs[0], "L3"), "muonic_xray"))
    if not args.source:
        sys.exit("ERROR: give a run folder, an L2 muonic folder (or its muonic.root), or several runs with --multi")
    p = os.path.realpath(os.path.expanduser(args.source))
    if os.path.isdir(p) and os.path.isfile(os.path.join(p, L2_FILE)):
        p = os.path.join(p, L2_FILE)
    if os.path.isfile(p) and os.path.basename(p) == L2_FILE:          # an L2 muonic folder or file
        l2 = os.path.dirname(p)
        if args.out:
            return p, os.path.realpath(args.out)
        if os.path.basename(l2) == "muonic" and os.path.basename(os.path.dirname(l2)) == "L2":
            return p, os.path.join(os.path.dirname(os.path.dirname(l2)), "L3", "muonic_xray")
        sys.exit(f"ERROR: {l2} is not an L2/muonic folder: give the output folder with --out")
    run = mc.run_folder_of(p) if os.path.isdir(p) else None
    if not run:
        sys.exit(f"ERROR: {args.source} is neither a run folder nor an L2 muonic folder")
    return (os.path.join(mc.level_of(run, "L2"), "muonic", L2_FILE),
            args.out or os.path.join(mc.level_of(run, "L3"), "muonic_xray"))


def load(path):
    if not os.path.isfile(path):
        sys.exit(f"ERROR: no {path}: run ../../L2/muonic/muonic_select.py for these runs first")
    T = mc.read_tree(path, "tracks")
    info = mc.read_info(path)
    top, mid, bot = layer_names(info)        # the straight through-going muons: the points of the three layers
    line = tuple(f"{k}_{nm}" for nm in (top, mid) for k in ("x", "y", "z", "sx", "sy")) + \
        tuple(f"{k}_{bot}" for k in ("paddle", "n_groups", "u", "sx", "sy"))
    missing = [c for c in NEEDED + line if c not in T]
    if missing:
        sys.exit(f"ERROR: {path} has no {', '.join(missing)} (made by {info.get('script', '?')}): rerun "
                 "../../scripts/pqrs_area.py (1.1.0 or later), then ../../L2/muonic/muonic_select.py (0.3.2 or later)")
    return T, info


def layer_names(info):
    return tuple((info.get("layers") or ["top", "middle", "bottom"])[:3])


def mip_path(setup):
    """setups/simulation/<setup>_lyso_mip.toml: the setup's simulated muon peak (lyso_mip_sim.py writes it)."""
    return os.path.join(mc.SETUPS, MIP_DIR, f"{setup}{MIP_SUFFIX}")


def short(path):
    """A path below DAQ_YY as setups/..."""
    return os.path.relpath(path, os.path.dirname(mc.SETUPS))


def read_reference(info):
    """The simulated muon peak of the setup (setups/simulation/<setup>_lyso_mip.toml, lyso_mip_sim.py): (dict, "")
    or (None, why)."""
    path = mip_path(info.get("setup"))
    name = short(path)
    if not info.get("setup") or not os.path.isfile(path):
        return None, f"no simulated muon peak for this setup ({name}: run lyso_mip_sim.py)"
    if mc.tomllib is None:
        return None, f"reading {name} needs Python 3.11 or newer (or tomli)"
    try:
        with open(path, "rb") as f:
            d = mc.tomllib.load(f)["lyso_mip"]
        ref = {"mpv": float(d["mpv_mev"]), "mpv_err": float(d.get("mpv_err_mev", "nan")),
               "events": int(d.get("events", 0)), "live_h": float(d.get("live_time_h", "nan")),
               "geant4": str(d.get("geant4", "?")), "script": str(d.get("script", "?")), "path": path}
    except (OSError, KeyError, TypeError, ValueError, mc.tomllib.TOMLDecodeError) as err:
        return None, f"{name} cannot be read ({err})"
    if not ref["mpv"] > 0:
        return None, f"{name}: mpv_mev must be above 0"
    return ref, ""


def muon_reference(info):
    """The muon peak's energy (MeV) for the data's straight through-going muons: MIP_PAPER x PANEL_MM / its
    thickness (the user's choice: the paper's cosmic muons cross at their own angles, like these); error: the paper's
    sigma (its peak's width) scaled the same way. (dict, ""); dict["sim"]: Geant4's value for the same muons (None
    without one), for comparison."""
    f = PANEL_MM / MIP_PAPER["mm"]
    sim = read_reference(info)[0]
    return {"mpv": MIP_PAPER["mev"] * f, "mpv_err": MIP_PAPER["sigma_mev"] * f, "paper": MIP_PAPER,
            "panel_mm": PANEL_MM, "sim": sim, "path": sim["path"] if sim is not None else None}, ""


def ref_text(r):
    """How the muon peak's energy is made, for the plots' notes."""
    p = r["paper"]
    return (f"the {p['mm']:g} mm LYSO block's measured {1000 * p['mev']:,.1f} keV (cosmic muons on their own paths, "
            f"like these) × {r['panel_mm']:g}/{p['mm']:g}")


def read_spots(info):
    """The crystals with a spot in the setup's ID map (setups/<setup>_lyso_id_map.csv: row, col, and the spot's
    centre xx, yy in flood-map bins); None without one."""
    path = os.path.join(mc.SETUPS, f"{info['setup']}{ID_MAP_SUFFIX}") if info.get("setup") else None
    if not path or not os.path.isfile(path):
        return None
    with open(path, encoding="utf-8") as f:
        rows = list(csv.DictReader(ln for ln in f if ln.strip() and not ln.startswith("#")))
    try:
        v = {k: np.array([float(r[k]) for r in rows]) for k in ("row", "col", "xx", "yy")}
    except (KeyError, TypeError, ValueError):
        print(f"  {path}: no columns row, col, xx, yy: stop_crystals has no crystal spots")
        return None
    return {"row": v["row"].astype(int), "col": v["col"].astype(int), "path": path}


def runs_text(runs):
    """Runs for a label: run 113, runs 113 and 118, runs 102, 105 and 107, or 16 runs 102-118."""
    found = (re.match(r"run(\d+)", os.path.basename(os.path.normpath(str(r)))) for r in runs)
    nums = sorted({int(m.group(1)) for m in found if m})
    if not nums:
        return f"{len(runs)} run{'s' if len(runs) != 1 else ''}"
    if len(nums) > 3:
        return f"{len(nums)} runs {nums[0]}-{nums[-1]}"
    words = [str(n) for n in nums]
    return ("run " if len(words) == 1 else "runs ") + (", ".join(words[:-1]) + " and " if len(words) > 1 else "") \
        + words[-1]


def read_sums(info):
    """The panel's sum spectra (s = P + Q + R + S of every complete event) of the runs, added run after run from
    each run's LYSO/pqrs/partial_events.npz (pqrs_area.py; only the sum spectra read: flat memory): (Namespace, "")
    or (None, why). Runs without the file are left out (L.missing); a file older than its run's lyso_events.root is
    used but named (L.stale: step 5 makes it again), except in a reduced run (../../scripts/reduce_run.py: its
    lyso_events.root is shrunk, its partial stays the one of the full data)."""
    L, missing, stale = None, [], []
    for run in info.get("runs") or []:
        folder = mc.current_path(run)
        name = os.path.basename(os.path.normpath(folder))
        path = os.path.join(mc.level_dir(folder, "LYSO"), PARTIAL_EVENTS)
        if not os.path.isfile(path):
            missing.append(name)
            continue
        try:
            with np.load(path, allow_pickle=False) as z:
                key, d = json.loads(str(z["key"])), {k: z[k] for k in SUM_KEYS}
            en = tuple(float(v) for v in key["en"])
        except (OSError, ValueError, KeyError, TypeError) as err:
            return None, f"{path} cannot be read ({err})"
        events = os.path.join(os.path.dirname(path), "lyso_events.root")
        if os.path.isfile(events) and mc.reduction_of(folder) is None:   # reduced run: shrunk file, partial of the full
            st = os.stat(events)
            if key.get("events_file") != [os.path.basename(events), int(st.st_size), int(st.st_mtime_ns)]:
                stale.append(name)
        full = d["s_full"].astype(np.int64)
        if L is None:
            L = argparse.Namespace(en=en, s_edges=d["s_edges"], s_plot=d["s_plot"].astype(np.int64),
                                   n_en=int(d["n_en"]), s_full=full, s_max=float(d["s_max"]), n_low=int(d["n_low"]),
                                   runs=[name])
            continue
        if en != L.en:
            return None, (f"the runs' LYSO energy bins differ ({L.runs[0]}: {L.en}, {name}: {en}, as en_min, en_max, "
                          "en_bin in ADC x ns): make the partials again with the setup's frozen constants (step 5)")
        n = max(len(L.s_full), len(full))
        L.s_full = np.pad(L.s_full, (0, n - len(L.s_full))) + np.pad(full, (0, n - len(full)))
        L.s_plot, L.n_en = L.s_plot + d["s_plot"], L.n_en + int(d["n_en"])
        L.s_max, L.n_low = max(L.s_max, float(d["s_max"])), L.n_low + int(d["n_low"])
        L.runs.append(name)
    if L is None:
        return None, "no run has LYSO/pqrs/partial_events.npz (made by pqrs_area.py, step 5)"
    if len(L.en) != 3 or not L.en[2] > 0:
        return None, f"{L.runs[0]}: its LYSO partial has no energy bins"
    L.en_min, L.en_max, L.en_bin = L.en
    L.missing, L.stale = missing, stale
    return L, ""


def read_lu176(out, info):
    """The Lu-176 scale of L3 lyso_energy (lyso_calibration.json): of these runs together (in the L3 folder beside
    this step's), else the mean of the runs' own (k, and its error: statistical and systematic, the latter shared, so
    the mean of theirs); with one file also its path and contents (the Lu-176 calibration points need them).
    (dict, "") or (None, why)."""
    own = os.path.join(os.path.dirname(out), LU_FILE)
    paths = [own] if os.path.isfile(own) else [
        p for p in (os.path.join(mc.level_dir(mc.current_path(r), "L3"), LU_FILE) for r in info.get("runs") or [])
        if os.path.isfile(p)]
    got = []
    for p in paths:
        try:
            with open(p, encoding="utf-8") as f:
                d = json.load(f)
            k = float(d["k_kev_per_adc_ns"])
            err = math.hypot(float(d.get("k_stat") or 0.0), float(d.get("k_syst") or 0.0))
            e_range = tuple(float(v) for v in d.get("e_range_kev") or (float("nan"), float("nan")))[:2]
        except (OSError, ValueError, KeyError, TypeError) as e:
            print(f"  {p}: cannot be read ({e}), left out")
            continue
        if k > 0 and math.isfinite(k):
            got.append((k, err, e_range, d, p))
    if not got:
        return None, (f"no L3/{LU_FILE.replace(os.sep, '/')} of these runs or of one of them (made by "
                      "../lyso_energy/lyso_energy.py)" if not paths else f"none usable in {', '.join(paths)}")
    return {"k": float(np.mean([g[0] for g in got])), "err": float(np.mean([g[1] for g in got])),
            "e_range": got[0][2], "files": len(got), "script": str(got[0][3].get("script", "lyso_energy.py")),
            "runs": runs_text([r for g in got for r in g[3].get("runs") or []]),
            "created": max(str(g[3].get("created", "?"))[:10] for g in got),
            "path": got[0][4] if len(got) == 1 else None, "json": got[0][3] if len(got) == 1 else None}, ""


def gap(E, lu):
    """The muon-peak scale against the Lu-176 one: (ratio, how many sigma apart, Lu-176's energy at the muon
    peak's s in keV)."""
    return (E.k_mip / lu["k"], (E.k_mip - lu["k"]) / math.hypot(E.k_mip_err, lu["err"]),
            lu["k"] * E.fit["mpv"])


# ---- the numbers ----

def corners(mask):
    return "".join(r if int(mask) & (1 << j) else "-" for j, r in enumerate("PQRS"))


def why_partial(T, r):
    """Why a prompt LYSO event has no clean four-corner set."""
    m = int(T["lyso_mask"][r])
    if m != 15:
        return "missing " + ", ".join(c for j, c in enumerate("PQRS") if not m & (1 << j))
    if T["lyso_n_records"][r] > 4:
        return "pile-up"
    bits = [w for b, w in FLAG_WORDS if int(T["lyso_flags"][r]) & b]
    return " and ".join(bits) + " corner" if bits else "?"


def corner_position(T):
    """X, Y of every row from its corners' charges, pqrs_area.py's formula X = (P + Q - R - S) / s,
    Y = (P + S - Q - R) / s, with a corner without a charge counted as 0; NaN without any charge."""
    q = np.stack([T[f"lyso_q{c}"] for c in "PQRS"], axis=1)
    P, Q, R, S = np.where(np.isfinite(q), q, 0.0).T
    s = P + Q + R + S
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(s > 0, (P + Q - R - S) / s, np.nan), np.where(s > 0, (P + S - Q - R) / s, np.nan)


def numbers(T, info):
    """The samples (boolean masks) and the reference numbers."""
    S = argparse.Namespace()
    S.clean = T["clean"] == 1
    S.accepted = T["accepted"] == 1
    S.into = S.accepted & (T["into"] == 1)
    S.stop = S.into                         # the candidates: with or without a bottom hit (0.8.0, the user's choice)
    S.no_bottom = S.into & (T["vetoed"] == 1)       # of them no hit at all in the bottom layer (the cut until 0.7.1)
    S.prompt = S.stop & (T["lyso_n"] > 0)
    S.four = S.prompt & (T["lyso_complete"] == 1) & np.isfinite(T["lyso_q"])
    S.part = S.prompt & ~S.four
    S.part_q = S.part & np.isfinite(T["lyso_q"]) & (T["lyso_q"] > 0)
    S.X, S.Y = corner_position(T)
    n_corners = sum((T["lyso_mask"].astype(int) >> j) & 1 for j in range(4))
    S.kind = np.full(len(n_corners), "", dtype=object)       # stop_lyso_events.csv: the kind of each prompt event
    with_pos = S.prompt & np.isfinite(S.X) & np.isfinite(S.Y)
    for key, sel in (("crystal", S.four & (T["lyso_row"] > 0)), ("edge", S.four & (T["lyso_row"] <= 0)),
                     ("bad", S.part & (n_corners == 4)), ("three", S.part & (n_corners == 3)),
                     ("two", S.part & (n_corners == 2)), ("one", S.part & (n_corners == 1))):
        S.kind[with_pos & sel] = key
    core = S.clean & (T["lyso_core"] == 1)
    S.n_core, S.n_core_live = int(core.sum()), int((core & (T["lyso_n"] > 0)).sum())
    S.n_clean, S.n_accepted, S.n_into = int(S.clean.sum()), int(S.accepted.sum()), int(S.into.sum())
    cnt = info.get("counts")
    if cnt:     # L2 muonic 0.3.0 keeps only the stop candidates and the tracks with a prompt LYSO event as rows
        S.n_core, S.n_core_live = int(cnt["core"]), int(cnt["core_live"])
        S.n_clean, S.n_accepted, S.n_into = int(cnt["kept"]), int(cnt["accepted"]), int(cnt["into"])
    S.live = S.n_core_live / S.n_core if S.n_core else float("nan")
    through = S.clean & (T["crosses_lyso"] == 1) & (T["vetoed"] == 0) & (T["lyso_n"] > 0) & \
        (T["lyso_complete"] == 1) & np.isfinite(T["lyso_q"])        # for L3 lyso_energy's stop candidates
    S.n_through = int(through.sum())
    S.through_median = float(np.median(T["lyso_q"][through])) if S.n_through else float("nan")
    off = info.get("lyso_offset") or {}
    S.window = off.get("window")
    rate = info.get("lyso_rate_hz")
    S.rate = float(rate) if rate is not None else float("nan")
    width = (S.window[1] - S.window[0]) if S.window else float("nan")
    S.chance = int(S.stop.sum()) * S.rate * width * 1e-9
    S.veto = S.stop & S.no_bottom               # the final spectra's candidates: the bottom TOF veto (0.12.0)
    S.chance_veto = int(S.veto.sum()) * S.rate * width * 1e-9
    return S


def straight_sample(T, info):
    """The straight through-going muons (the muon peak's sample): kept tracks ('clean') whose line crosses the LYSO
    panel, with a prompt LYSO event of four clean corners, one particle in the bottom layer (one two-end hit, or
    neighbouring hits merged) and its point on the line through the top and middle points: within STRAIGHT_SIGMA in
    x and in y, the point's error and the line's there added (L2 muonic's Line.at). L2 muonic keeps the line's
    prediction in x_, y_ of the bottom layer, so the point is rebuilt from its paddle: u along it, its centre line
    across (merged neighbours: the first one's, their spread in the error). Returns (mask, [(step, count)]), or
    (None, why) without the setup file."""
    top, mid, bot = layer_names(info)
    path = os.path.join(mc.SETUPS, f"{info.get('setup')}.toml")
    if not info.get("setup") or not os.path.isfile(path):
        return None, f"no setup file setups/{os.path.basename(path)} for the bottom paddles"
    setup = mc.load_setup(path)
    pad = T[f"paddle_{bot}"].astype(np.int64)
    point = {c: np.full(len(pad), np.nan) for c in "xyz"}
    for p in setup.paddles:
        sel = pad == p.index
        if p.layer.name == bot and sel.any():
            point["x"][sel], point["y"][sel], point["z"][sel] = p.point(T[f"u_{bot}"][sel])
    with np.errstate(invalid="ignore", divide="ignore"):
        w = (point["z"] - T[f"z_{mid}"]) / (T[f"z_{top}"] - T[f"z_{mid}"])
        on = np.ones(len(pad), dtype=bool)
        for c in "xy":
            line = T[f"{c}_{mid}"] + w * (T[f"{c}_{top}"] - T[f"{c}_{mid}"])
            var = (1 - w) ** 2 * T[f"s{c}_{mid}"] ** 2 + w ** 2 * T[f"s{c}_{top}"] ** 2 + T[f"s{c}_{bot}"] ** 2
            on &= np.abs(point[c] - line) < STRAIGHT_SIGMA * np.sqrt(var)
        prompt = (T["clean"] == 1) & (T["crosses_lyso"] == 1) & (T["lyso_n"] > 0)
        four = prompt & (T["lyso_complete"] == 1) & np.isfinite(T["lyso_q"]) & (T["lyso_q"] > 0)
    one = four & (T[f"n_groups_{bot}"] == 1) & (pad >= 0)
    steps = [("kept tracks whose line crosses the LYSO panel, with a prompt LYSO event", prompt),
             ("  all four corners clean (s = P + Q + R + S)", four),
             (f"    one particle in the {bot} layer", one),
             (f"      on the line (within {STRAIGHT_SIGMA:g} sigma in x and y): straight through-going", one & on)]
    return one & on, [(text, int(m.sum())) for text, m in steps]


def energy_scale(T, info, lus, choice="lu176"):
    """The keV scales. The muon-peak scale E = k_mip x s through 0 and the muon peak, k_mip = the muon peak's energy
    (muon_reference) / its measured s (E.mip_ok; E.why_mip says why not: no straight through-going sample, too few of
    them for the fit). The spectra's scale E.k: the Lu-176 scale of L3 lyso_energy (lus = read_lu176's (dict,
    why)) through 0, or with choice 'muon' (or without the Lu-176 scale) the muon-peak one; E.kind 'lu176' or 'muon',
    E.ok: the spectra are in keV (else E.why)."""
    nan = float("nan")
    E = argparse.Namespace(k=nan, k_err=nan, k_mip=nan, k_mip_err=nan, fit=None, ref=None, why="", why_mip="",
                           steps=[], kind=None, lu=lus[0], note="")
    E.straight, E.steps = straight_sample(T, info)
    if E.straight is None:
        E.why_mip, E.steps, E.straight = E.steps, [], np.zeros(len(T["run"]), dtype=bool)
    else:
        s = T["lyso_q"][E.straight]
        E.fit = mc.langaus_fit(s)
        E.ref = muon_reference(info)[0]
        if E.fit is None:
            E.why_mip = (f"{len(s)} straight through-going muon{'s' if len(s) != 1 else ''}: too few for the muon "
                         "peak's fit (20 or more, 15 of them near the peak)")
        else:
            E.k_mip = 1000.0 * E.ref["mpv"] / E.fit["mpv"]
            E.k_mip_err = E.k_mip * math.hypot(E.fit["mpv_err"] / E.fit["mpv"], E.ref["mpv_err"] / E.ref["mpv"])
    E.mip_ok = bool(np.isfinite(E.k_mip))
    lu, why_lu = lus
    if choice == "lu176" and lu is not None:
        E.k, E.k_err, E.kind = lu["k"], lu["err"], "lu176"
    elif E.mip_ok:
        E.k, E.k_err, E.kind = E.k_mip, E.k_mip_err, "muon"
        if choice == "lu176":
            E.note = f"no Lu-176 scale ({why_lu}): the muon peak's instead"
    else:
        E.why = (f"no Lu-176 scale ({why_lu}) and no muon-peak scale ({E.why_mip})" if choice == "lu176" or
                 lu is None else f"no muon-peak scale ({E.why_mip})")
    E.ok = bool(np.isfinite(E.k))
    return E


def unit(E):
    """The spectra's unit: (factor from s to it, bin widths to choose from, axis label)."""
    if E.ok:
        return E.k, STEPS_KEV, "LYSO energy (keV)"
    return 1.0, STEPS_ADC, "LYSO signal (ADC × ns)"


def kilo(ax):
    """s axes in ADC x ns: the x tick labels in thousands, × 10³ at the axis' end (no '1000 ADC x ns' unit)."""
    ax.ticklabel_format(axis="x", style="sci", scilimits=(3, 3), useMathText=True)
    ax.xaxis.get_offset_text().set_color(INK2)          # as the tick labels (it takes the ticks' light colour)


def ktext(k, err=None):
    """k as (1.925 ± 0.032) × 10⁻³ keV per ADC × ns."""
    if err is None or not np.isfinite(err):
        return f"{1000 * k:.3f} × 10⁻³ keV per ADC × ns"
    return f"({1000 * k:.3f} ± {1000 * err:.3f}) × 10⁻³ keV per ADC × ns"


def muon_peak(E):
    """Where the muon peak lies in the spectra's unit (on the muon-peak scale: at its reference energy); NaN without
    its fit."""
    return E.fit["mpv"] * unit(E)[0] if E.fit is not None else float("nan")


def peak_label(E):
    """The muon peak's legend entry."""
    peak = muon_peak(E)
    if not E.ok:
        return f"muon peak: most probable s of {E.fit['n_all']} straight through-going muons"
    if E.kind == "muon":
        return f"muon peak, set to {peak:,.0f} keV (half the 6 mm measurement)"
    return (f"muon peak: {peak:,.0f} keV on this scale"
            + (f" (half the 6 mm measurement: {1000 * E.ref['mpv']:,.0f})" if E.ref is not None else ""))


def bins_for(values, E):
    """Bins (in the spectra's unit) from 0 to above every value (s) and the muon peak, of a round width."""
    f, steps = unit(E)[:2]
    ref = muon_peak(E)
    top = max([1e6 * f] + [1.15 * v * f for v in values] + ([1.6 * ref] if np.isfinite(ref) else []))
    step = next((s for s in steps if top / s <= MAX_BINS), steps[-1])
    return np.arange(0.0, (np.floor(top / step) + 1) * step + 0.5 * step, step), step


def scale_text(E):
    """The keV scale for the plots' notes."""
    if not E.ok:
        return f"s as measured (ADC × ns), no keV: {E.why}."
    if E.kind == "lu176":
        lu = E.lu
        return (f"Energy E = k × s with the Lu-176 scale of L3 lyso_energy ({lu['runs']}): the panel's own Lu-176 "
                f"fitted with Geant4's Lu-176 decays at {lu['e_range'][0]:.0f}–{lu['e_range'][1]:.0f} keV, k = "
                f"{ktext(E.k, E.k_err)} through 0, the same for every crystal (no crystal gains); preliminary, "
                "the calibration points in plot energy_calibration.")
    return (f"Energy E = k × s, preliminary: a line through 0 and the muon peak, the most probable s of the "
            f"{E.fit['n_all']} straight through-going muons ({E.fit['mpv']:,.0f} ADC × ns, plot lyso_mip_fit) set to "
            f"{1000 * E.ref['mpv']:,.0f} keV ({ref_text(E.ref)}): k = "
            f"{ktext(E.k, E.k_err)}, the same for every crystal (no crystal gains)"
            + (f"; {E.note}." if E.note else "."))


# ---- the simulation (0.13.0) ----

def sim_spectrum(folder, T, info, S, lu, edges):
    """The simulation's stop_spectrum_xray (orange): the skims in folder through the data's selection (see the top),
    counts per bin of edges (keV), all and with a muonic X-ray of the target (src bit 1). (Namespace, "") or
    (None, why)."""
    if not folder:
        return None, "left out (--sim none)"
    bands = [b for b in SIM_BANDS if os.path.isfile(os.path.join(folder, f"xray_skim_{b}.root"))]
    if not bands:
        return None, f"no xray_skim_slow.root or xray_skim_fast.root in {folder} (yet)"
    path = os.path.join(mc.SETUPS, f"{info.get('setup')}.toml")
    if not info.get("setup") or not os.path.isfile(path):
        return None, f"no setup file setups/{os.path.basename(path)} for the block and the bottom layer"
    if not S.window or not np.isfinite(S.live):
        return None, "no prompt window or LYSO live share in L2 muonic's results"
    setup = mc.load_setup(path)
    blocks = [o for o in setup.objects if o.get("kind") == "target"]
    if not blocks:
        return None, f"no target (the Al block) among the objects of {short(path)}"
    bc, bs = (np.asarray(blocks[0][k], float) for k in ("centre", "size"))
    low = min(setup.layers, key=lambda lay: lay.z)         # the bottom layer: its outer edges, its z in the simulation
    x0, x1 = min(p.x - 0.5 * p.size_x for p in low.paddles), max(p.x + 0.5 * p.size_x for p in low.paddles)
    y0, y1 = min(p.y - 0.5 * p.size_y for p in low.paddles), max(p.y + 0.5 * p.size_y for p in low.paddles)
    zb = low.z + SIM_Z_MIDDLE
    a = float(((lu or {}).get("json") or {}).get("sigma_over_e_at_662_kev") or "nan")
    import corner_select                                  # its exposure: every run's first to last kept track
    M = argparse.Namespace(folder=folder, counts=np.zeros(len(edges) - 1), counts_al=np.zeros(len(edges) - 1),
                           days={}, events={}, weight={}, groups=True, a=a, live=S.live,
                           half=0.5 * (S.window[1] - S.window[0]), expo_s=corner_select.exposure_s(T))
    rng = np.random.default_rng(SIM_SEED)
    R = mc.ROOT
    for band in bands:
        p = os.path.join(folder, f"xray_skim_{band}.root")
        f = R.TFile.Open(p)
        zt, s1 = f.Get("targetZ").GetVal(), f.Get("sigma1MeV").GetVal()
        f.Close()
        live_s = float(R.RDataFrame("info", p).Sum("live_time").GetValue())
        df = R.RDataFrame("cand", p)
        groups = "nGrpTop" in [str(c) for c in df.GetColumnNames()]
        df = df.Filter(f"trig != 0 && tMidM >= 0 && abs(t - tMidM) <= {M.half}")
        if groups:
            df = df.Filter("nGrpTop == 1 && nGrpMid == 1")
        D = df.AsNumpy(["proc", "event", "e", "eOther", "src", "botM", "tMidM", "xTgt", "yTgt", "slopeX", "slopeY"])
        key = D["proc"].astype(np.int64) * 100000000 + D["event"].astype(np.int64)
        order = np.argsort(key, kind="stable")
        key, D = key[order], {k: np.asarray(v)[order] for k, v in D.items()}
        first = np.flatnonzero(np.r_[True, key[1:] != key[:-1]]) if len(key) else np.zeros(0, dtype=np.int64)
        M.days[band], M.weight[band], M.groups = live_s / 86400.0, M.expo_s / live_s * S.live, M.groups and groups
        M.events[band] = 0
        if not len(first):
            continue
        src = np.bitwise_or.reduceat(D["src"].astype(np.int64), first)            # the event's entries together
        esum = np.maximum.reduceat((D["e"] + D["eOther"]).astype(float), first)   # its pixels added (keV)
        V = {k: v[first].astype(float) for k, v in D.items() if k not in ("proc", "event", "src")}
        zlo, zhi = np.full(len(first), zt - 0.5 * bs[2]), np.full(len(first), zt + 0.5 * bs[2])
        for at, slope, c, size in ((V["xTgt"], V["slopeX"], bc[0], bs[0]), (V["yTgt"], V["slopeY"], bc[1], bs[1])):
            with np.errstate(invalid="ignore", divide="ignore"):     # the line: x(z) = xTgt + slopeX (z - targetZ)
                z1, z2 = zt + (c - 0.5 * size - at) / slope, zt + (c + 0.5 * size - at) / slope
            inside = np.abs(at - c) <= 0.5 * size
            zlo = np.maximum(zlo, np.where(slope == 0, np.where(inside, -np.inf, np.inf), np.fmin(z1, z2)))
            zhi = np.minimum(zhi, np.where(slope == 0, np.where(inside, np.inf, -np.inf), np.fmax(z1, z2)))
        xb, yb = V["xTgt"] + V["slopeX"] * (zb - zt), V["yTgt"] + V["slopeY"] * (zb - zt)
        d_bot = V["botM"] - V["tMidM"]
        hit_bot = (V["botM"] >= 0) & (d_bot > SIM_BOTTOM_NS[0]) & (d_bot < SIM_BOTTOM_NS[1])
        sel = (zhi > zlo) & (xb >= x0) & (xb <= x1) & (yb >= y0) & (yb <= y1) & ~hit_bot & (src != 16)
        extra = np.sqrt(np.maximum(a * a * 662.0 * esum - s1 * s1 * esum / 1000.0, 0.0)) if np.isfinite(a) else 0.0
        e = esum + rng.normal(0.0, 1.0, len(esum)) * extra
        M.events[band] = int(sel.sum())
        M.counts += np.histogram(e[sel], edges)[0] * M.weight[band]
        M.counts_al += np.histogram(e[sel & ((src & 1) != 0)], edges)[0] * M.weight[band]
    return M, ""


def sim_text(M, n_in):
    """stop_spectrum_xray's caption on the simulation."""
    lo, hi, _ = XRAY_VIEW
    days = " and ".join(f"{M.days[b]:.3g} days of {SIM_BANDS.get(b, b)}" for b in M.days)
    return (f" Orange: the simulation {os.path.basename(os.path.normpath(M.folder))} (TOFmeter, {days}) through the "
            "same selection (one particle in the top and the middle layer, the line into the block and onto the "
            f"bottom layer, no bottom hit), scaled to these runs ({M.expo_s / 86400:.2f} days of TOF data x the live "
            f"share {100 * M.live:.1f} %): {M.counts.sum():.1f} events expected at {lo:.0f}–{hi:.0f} keV, "
            f"{n_in} measured; dashed: the {M.counts_al.sum():.1f} with a muonic X-ray of the Al block. Its panel is "
            "ideal: every pixel added (like four clean corners, so compare its shape with the blue line) and every "
            "event recorded (the real panel needs a corner above its trigger threshold, so it misses low energies)"
            + (f", smeared to the data's σ/E of {100 * M.a:.2f} % at 662 keV" if np.isfinite(M.a) else "")
            + "; its own Lu-176 is left out (the chance expectation above stands for it)."
            + ("" if M.groups else " This skim has no bar groups (made before 2026-12-18): no one-particle cut, so "
               "showers through the top and middle layers count too."))


# ---- plots (one per file) ----

def mark_lines(ax, legend, lines):
    """Lines ((name, x), ...) drawn dotted, each named at the top just right of it; one legend entry for them."""
    for j, (text, e) in enumerate(lines):
        ax.axvline(e, color=INK2, lw=0.9, ls=":", label=legend if j == 0 else None)
        ax.annotate(f"Al {text}", (e, 0.97), xycoords=ax.get_xaxis_transform(), xytext=(2, 0),
                    textcoords="offset points", rotation=90, ha="left", va="top", fontsize=7, color=INK2)


def mark_lu176(ax, factor=1.0, y=0.6, label="Lu-176 onsets: the electron + the gammas kept"):
    """Lu-176's onsets dotted at factor x 290, 395 and 597 keV, where a decay's panel sum starts (its electron, 0 to
    596 keV, adds on top) when the 307 keV gamma escapes, when the 202 keV one escapes and when all three stay, each
    named at the top; a bracket at height y (axes fraction) between the first and the last: 597 - 290 = 307 keV, the
    307 keV gamma. factor: where 1 keV of the Lu-176 scale lies on this axis (1 on that scale itself; k_muon /
    k_Lu-176 on the muon-peak scale). Call after the x limits are set: onsets outside them are left out."""
    lo, hi = sorted(ax.get_xlim())
    tr = ax.get_xaxis_transform()
    inside = [e for e, _ in LU_ONSETS if lo <= factor * e <= hi]
    for j, e in enumerate(inside):
        ax.axvline(factor * e, color=CATEGORICAL[1], lw=1.0, ls=":", label=label if j == 0 else None)
        ax.annotate(f"{e:.0f} keV", (factor * e, 0.97), xycoords=tr, xytext=(2, 0), textcoords="offset points",
                    rotation=90, ha="left", va="top", fontsize=7, color=INK2)
    x0, x1 = factor * LU_ONSETS[0][0], factor * LU_ONSETS[-1][0]
    if lo <= x0 and x1 <= hi:
        ax.annotate("", xy=(x1, y), xytext=(x0, y), xycoords=tr, textcoords=tr,
                    arrowprops={"arrowstyle": "<->", "color": INK2, "lw": 0.8, "shrinkA": 0, "shrinkB": 0})
        ax.annotate(f"{LU_GAMMA:.0f} keV", (0.5 * (x0 + x1), y), xycoords=tr, xytext=(0, 2),
                    textcoords="offset points", ha="center", va="bottom", fontsize=7, color=INK2)


def spectrum(ctx, values, bins, step, E, name, title, sub, label, cap, part=None, line=False, marks=None,
             legend=None, sim=()):
    """values (s, ADC x ns) as points with error bars, or (line) as a histogram line in ink; part = (values, label):
    a subset as a blue line on top; marks = (legend, ((name, keV), ...)): lines drawn dotted and named at the top;
    legend: where the legend goes (matplotlib's keywords; default upper left); sim: ((counts per bin, label,
    linestyle), ...), the simulation's lines in orange. In keV with the keV scale, else in ADC x ns (ticks x 10^3);
    the muon peak marked when inside the bins."""
    f, _, xlabel = unit(E)
    fig, ax = mc.figure(6.4, 4.2)
    if line:
        counts, _ = mc.stairs(ax, values * f, bins, INK, label=label, lw=1.6)
        top = counts.max() if len(counts) else 0
    else:
        counts, _ = np.histogram(values * f, bins)
        down, up = mc.poisson_band(counts)
        m = counts > 0
        ax.errorbar((0.5 * (bins[1:] + bins[:-1]))[m], counts[m], yerr=[down[m], up[m]], fmt="o", ms=4, color=INK,
                    mec="white", mew=0.8, elinewidth=0.9, capsize=0, label=label, zorder=4)
        top = counts.max() + up[counts.argmax()] if len(counts) else 0
    if part is not None:
        mc.stairs(ax, part[0] * f, bins, CATEGORICAL[0], label=part[1])
    for counts, text, ls in sim:
        ax.stairs(counts, bins, color=CATEGORICAL[1], lw=1.4, ls=ls, label=text, zorder=3)
        top = max(top, float(np.max(counts)) if len(counts) else 0.0)
    peak = muon_peak(E)
    if np.isfinite(peak) and bins[0] <= peak <= bins[-1]:
        ax.axvline(peak, color=MUTED, lw=0.9, ls=":", label=peak_label(E))
    if marks:
        mark_lines(ax, *marks)
    ax.set_xlim(bins[0], bins[-1])
    ax.set_ylim(0, max(3.0, 1.45 * top))
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_xlabel(xlabel)
    ax.set_ylabel(f"events per {step:g} keV" if E.ok else f"events per {step:,.0f} ADC × ns")
    if not E.ok:
        kilo(ax)
    ax.legend(fontsize=7, frameon=False, **(legend or {"loc": "upper left"}))
    mc.title(ax, title, sub)
    mc.caption(ax, cap)
    ctx.save(fig, name)


def adc(v, err):
    """A value in ADC x ns with its error, as 1,234,567 ± 8,901."""
    return f"{v:,.0f} ± {err:,.0f}" if np.isfinite(err) else f"{v:,.0f}"


def limit_note(fit):
    """The fit's parameters that ended at a limit, as text ("" without)."""
    words = {"xi lower": "ξ at its lower limit (the Gaussian takes the width)", "sigma lower": "σ at 0",
             "sigma upper": "σ at its upper limit"}
    return "".join(f"; {words.get(k, k)}" for k in fit.get("limits", []))


def plot_mip(ctx, T, E, info):
    """lyso_mip_fit: s of the straight through-going muons with the Landau x Gauss fit (the keV scale's muon peak);
    as measured, in ADC x ns (ticks x 10^3)."""
    if E.fit is None:
        return False
    fit, s = E.fit, T["lyso_q"][E.straight]
    top = max(2.6 * fit["mpv"], 1.1 * float(np.percentile(s, 98)))
    step = next((st for st in STEPS_ADC if top / st <= MIP_BINS), STEPS_ADC[-1])
    bins = np.arange(0.0, (np.floor(top / step) + 1) * step + 0.5 * step, step)
    fig, ax = mc.figure(6.4, 4.2)
    mc.stairs(ax, s, bins, CATEGORICAL[0], label=f"straight through-going muons: {len(s)}")
    lo, hi = fit["range"]
    u, f = mc.langaus_density(lo, hi, fit["mpv"], fit["xi"], fit["sigma"])
    keep = (u >= lo) & (u <= hi)
    ax.plot(u[keep], f[keep] * fit["n"] * step, color=INK, lw=1.2,
            label=f"Landau × Gauss fit, {lo:,.0f}–{hi:,.0f} ADC × ns")
    ax.axvline(fit["mpv"], color=MUTED, lw=0.9, ls="--",
               label=f"most probable s: {adc(fit['mpv'], fit['mpv_err'])} ADC × ns")
    ax.set_xlim(0, bins[-1])
    mc.headroom(ax, 1.3)
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_xlabel("LYSO signal s = P + Q + R + S (ADC × ns)")
    kilo(ax)
    ax.set_ylabel(f"muons per {step:,.0f} ADC × ns")
    ax.legend(loc="upper right", fontsize=7, frameon=False)
    top_l, mid_l, bot_l = layer_names(info)
    mc.title(ax, "LYSO signal of straight through-going muons, measured",
             f"the keV scale's muon peak: {top_l}, {mid_l} and {bot_l} hits on one line through the panel")
    beyond = int((s > bins[-1]).sum())
    cap = (f"Muons that went straight through the panel: one particle in the {top_l} and the {mid_l} layer, both "
           f"points inside (L2 muonic's 'clean'), the line through them crossing the panel, one particle in the "
           f"{bot_l} layer within {STRAIGHT_SIGMA:g} σ of that line in x and y, and a prompt LYSO event with four "
           "clean corners: s = P + Q + R + S as measured, every crystal together (no crystal gains)"
           + (f"; {beyond} above {bins[-1]:,.0f} not drawn" if beyond else "") + ". Fit: unbinned likelihood of "
           f"a Landau (most probable value, width ξ = {adc(fit['xi'], fit['xi_err'])} ADC × ns) convolved with a "
           f"Gaussian (σ = {adc(fit['sigma'], fit['sigma_err'])}: the resolution and the spread of the paths), "
           "between 0.5 and 2 times the most frequent s (above, saturated corners thin the tail: those events lose "
           "their four clean corners)" + limit_note(fit) + ". Dashed: the Landau's most probable value, before the "
           f"Gaussian (the curve's own top lies at {fit['peak']:,.0f}); the reference energy is a most probable "
           "value too (the paper's Landau fit, Geant4's the same fit as here). ")
    if E.mip_ok:
        g = E.ref["sim"]
        cap += (f"Muon-peak keV scale E = k × s: this most probable s set to the muons' most probable energy, "
                f"{E.ref['mpv']:.3f} ± {E.ref['mpv_err']:.3f} MeV: {ref_text(E.ref)}"
                + (f" (Geant4 for the same muons: {g['mpv']:.3f} MeV)" if g is not None else "")
                + f"; the error is the paper's σ ({MIP_PAPER['sigma_mev']:.3f} MeV, the width of its peak) scaled "
                f"the same way; with 0 at 0: k = {ktext(E.k_mip, E.k_mip_err)}")
        if E.lu is not None:
            ratio, nsig, e_lu = gap(E, E.lu)
            cap += (f", {100 * (ratio - 1):+.1f} % from the Lu-176 scale ({abs(nsig):.1f} σ apart: at this s the "
                    f"Lu-176 scale gives {e_lu:,.0f} keV)")
        cap += (". The spectra use the Lu-176 scale; this peak is a point of plot energy_calibration."
                if E.kind == "lu176" else ". The spectra use this scale.")
    else:
        cap += f"No muon-peak keV scale: {E.why_mip}."
    mc.caption(ax, cap)
    ctx.save(fig, "lyso_mip_fit")
    return True


def plot_sum(ctx, L, E, lu, humps=(None, "")):
    """lyso_sum_spectrum: the panel's sum spectrum of the runs in keV, en_min .. en_max in pqrs_area.py's bins of
    5 en_bin, with the hump fit (fit_humps) and, with a Lu-176 scale, Lu-176's onsets. (The whole range on a log
    scale, lyso_sum_spectrum_full until 0.9.3, is pqrs_area.py's sum_spectrum_full.)"""
    fig, ax = mc.figure(6.4, 4.2)
    edges, counts, width = L.s_edges * E.k, L.s_plot, 5 * L.en_bin
    runs = f"{len(L.runs)} run{'s' if len(L.runs) != 1 else ''}"
    ax.stairs(counts, edges, color=INK, lw=1.1, label=f"complete LYSO events: {int(counts.sum()):,}")
    ax.set_xlim(edges[0], edges[-1])
    mc.headroom(ax, 1.6)
    hf, why_h = humps
    if hf is not None:
        xs, p = np.linspace(*hf["range"], 400), hf["p"]
        ax.plot(xs, two_gauss(xs, *p), color=CATEGORICAL[0], lw=1.3, label="two Gaussians, fitted")
        for j, m in enumerate(hf["mu"]):
            a, sg = p[3 * j], p[3 * j + 2]
            ax.plot(xs, a * np.exp(-0.5 * ((xs - m) / sg) ** 2), color=CATEGORICAL[0], lw=0.9, ls="--",
                    label="each Gaussian, ▼ its centre" if j == 0 else None)
            ax.plot([m], [a], "v", ms=5, color=CATEGORICAL[0], mec=mc.SURFACE, mew=0.6, zorder=5)
            ax.annotate(f"{m:,.0f} keV", (m, a), xytext=(0, 6), textcoords="offset points", ha="center",
                        va="bottom", fontsize=7, color=INK, zorder=6,
                        path_effects=[patheffects.withStroke(linewidth=2.5, foreground=mc.SURFACE)])
    r = E.k / lu["k"] if lu is not None else float("nan")
    if np.isfinite(r):
        inb = (edges[:-1] >= r * LU_ONSETS[0][0]) & (edges[1:] <= r * LU_ONSETS[-1][0])
        yb = 1.12 * float(counts[inb].max()) / ax.get_ylim()[1] if inb.any() else 0.6
        mark_lu176(ax, r, min(0.8, max(0.3, yb)), label="Lu-176 onsets, Lu-176 scale")
    mc.title(ax, "LYSO panel spectrum in keV: every complete event",
             f"E = k × (P + Q + R + S), {L.en_min * E.k:,.0f}–{L.en_max * E.k:,.0f} keV: {L.n_en:,} events, "
             f"{runs}")
    cap = ("Every LYSO event with all four corners recorded (mostly the crystals' own Lu-176), all crystals "
           "together: pqrs_area.py's sum spectrum (LYSO/pqrs/sum_spectrum.png, in ADC × ns), here in keV. "
           "With one k for every crystal (no crystal gains) each crystal's Lu-176 hump lands at its own place, "
           "so the panel's hump is broader than a crystal's.")
    if hf is not None:
        (m1, m2), (a1, a2), (b1, b2) = hf["mu"], hf["mu_stat"], hf["mu_syst"]
        cap += (" Blue: two Gaussians fitted together (solid: their sum, dashed: each) from "
                f"{hf['range'][0]:,.0f} to {hf['range'][1]:,.0f} keV; centres (▼): the shoulder at "
                f"{m1:,.0f} ± {math.hypot(a1, b1):.0f} keV and the peak at {m2:,.0f} ± {math.hypot(a2, b2):.0f} "
                "keV on this axis"
                + (f", {m1 / r:,.0f} and {m2 / r:,.0f} keV on the Lu-176 scale" if np.isfinite(r) and
                   E.kind != "lu176" else "")
                + ". Each Gaussian starts where the smoothed spectrum bends down most (the top, and the shoulder) "
                "and its centre stays within half their distance of that place, so the two cannot swap roles; "
                "± statistical and how far the centres move when the fit range or the smoothing changes. "
                f"χ²/ndf = {hf['chi2']:,.0f}/{hf['ndf']}: the humps are not Gaussians, so their centres are "
                "approximate. "
                "They overlap, so the shoulder you see lies between the two centres.")
    else:
        cap += f" No hump fit: {why_h}."
    if np.isfinite(r):
        cap += (" Dotted orange: where a Lu-176 decay's sum starts"
                + (f", placed with the Lu-176 scale ({lu['runs']}: a Lu-176 energy E shows at {r:.2f} E here)"
                   if E.kind != "lu176" else "") + ": 290 keV (the 307 keV γ escaped, 88 + 202 keV kept), "
                "395 keV (the 202 keV γ escaped, 88 + 307 kept) and 597 keV (all three kept). The decay's "
                "electron (0–596 keV) adds on top, so each is a step up, not a peak, and no γ shows as a peak "
                "of its own: the four corners add up every crystal. Bracket: 597 − 290 = 307 keV, the 307 keV "
                "γ.")
    ax.set_xlabel("LYSO energy E = k × s (keV)")
    ax.set_ylabel(f"events per {width * E.k:.3g} keV ({width:,.0f} ADC × ns)")
    ax.legend(loc="upper right", fontsize=7, frameon=False)
    if E.kind == "lu176":
        cap += (f" Scale: the Lu-176 one of L3 lyso_energy ({lu['runs']}), k = {ktext(E.k, E.k_err)} through 0"
                + (f"; with the muon peak's (k = {1000 * E.k_mip:.3f} × 10⁻³) every energy would be "
                   f"{100 * (E.k_mip / E.k - 1):.0f} % higher (plot energy_calibration)." if E.mip_ok else "."))
    else:
        cap += (f" Preliminary scale from the muon peak: k = {ktext(E.k, E.k_err)} (plot lyso_mip_fit)"
                + (f"; with the Lu-176 scale ({lu['runs']}, k = {1000 * lu['k']:.3f} × 10⁻³) every energy would be "
                   f"{100 * (1 - lu['k'] / E.k):.0f} % lower." if lu is not None else "."))
    cap += ((f" Added up from the {runs}' LYSO/pqrs/partial_events.npz." if len(L.runs) > 1 else
             " From the run's LYSO/pqrs/partial_events.npz.")
            + (f" Left out, without that file: {len(L.missing)} run(s) ({', '.join(L.missing[:6])}"
               f"{', ...' if len(L.missing) > 6 else ''})." if L.missing else "")
            + (f" Older than their lyso_events.root (rerun step 5): {', '.join(L.stale[:6])}"
               f"{', ...' if len(L.stale) > 6 else ''}." if L.stale else ""))
    mc.caption(ax, cap)
    ctx.save(fig, "lyso_sum_spectrum")
    return True


def plot_logx(ctx, q_all, q4, E, cap):
    """stop_spectrum_logx: every prompt event with a charge (black line) and the four-corner ones (blue) on a log
    energy axis (bins of equal width in log E, LOGX_PER_DECADE a decade, from LOGX_FROM): the muonic X-ray range and
    the muon peak in one view; the Al lines (with the keV scale) and the muon peak marked."""
    f, _, xlabel = unit(E)
    lo, vals, peak = LOGX_FROM[0] if E.ok else LOGX_FROM[1], q_all * f, muon_peak(E)
    top = max([10.0 * lo] + ([1.15 * float(np.max(vals))] if len(vals) else []) + ([1.6 * peak] if np.isfinite(peak)
                                                                                    else []))
    bins = lo * 10.0 ** (np.arange(int(math.ceil(LOGX_PER_DECADE * math.log10(top / lo))) + 1) / LOGX_PER_DECADE)
    fig, ax = mc.figure(6.4, 4.2)
    counts, _ = mc.stairs(ax, vals, bins, INK, label=f"prompt events: {len(q_all)}", lw=1.6)
    mc.stairs(ax, q4 * f, bins, CATEGORICAL[0], label=f"four corners: {len(q4)}")
    if np.isfinite(peak):
        ax.axvline(peak, color=MUTED, lw=0.9, ls="--", label=f"muon peak{f': {peak:,.0f} keV' if E.ok else ''}")
    if E.ok:
        mark_lines(ax, None, AL_LINES)          # named at the top: no legend entry
    ax.set_xscale("log")
    ax.set_xlim(bins[0], bins[-1])
    ax.set_ylim(0, max(3.0, 1.45 * float(counts.max()) if len(counts) else 3.0))
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_xlabel(xlabel + ", log scale")
    ax.set_ylabel(f"events per bin ({LOGX_PER_DECADE} bins per decade)")
    ax.legend(loc="upper right", fontsize=7, frameon=True, facecolor=mc.SURFACE, edgecolor="none", framealpha=1.0)
    mc.title(ax, f"LYSO {'energy' if E.ok else 'signal'} of the candidates, log scale: X-ray range and muon peak",
             "prompt events with a charge (black), with four corners (blue), no bottom hit"
             + ("; dotted: muonic Al lines" if E.ok else ""))
    n_low = int((vals < lo).sum())
    width = 10.0 ** (1.0 / LOGX_PER_DECADE) - 1.0
    mc.caption(ax, cap + f" Log axis: bins of equal width in log {'E' if E.ok else 's'}, {LOGX_PER_DECADE} a decade "
               f"(each {100 * width:.0f} % of its value wide"
               + (f": 12 keV at 100 keV, 240 keV at 2 MeV" if E.ok else "") + "), so the X-ray range"
               + (" (the Al lines dotted)" if E.ok else "") + " and the muon peak (dashed) show together"
               + (f"; {n_low} event{'s' if n_low != 1 else ''} below {lo:,.0f} {'keV' if E.ok else 'ADC × ns'} "
                  "not shown." if n_low else "."))
    ctx.save(fig, "stop_spectrum_logx")
    return True


def plot_crystals(ctx, T, S, spots):
    """stop_crystals: the candidates' four-corner prompt LYSO events per crystal on the 20 x 20 panel (rows down,
    columns across, as pqrs_area.py's crystal_counts); blank: no spot in the ID map (0.10.0: counts; before, every
    prompt event at X, Y of its corners' charges)."""
    inc = S.four & (T["lyso_row"] > 0) & (T["lyso_col"] > 0)
    if not inc.any():
        return False
    counts = np.zeros((NPIX, NPIX))
    np.add.at(counts, (T["lyso_row"][inc].astype(int) - 1, T["lyso_col"][inc].astype(int) - 1), 1)
    has = np.ones((NPIX, NPIX), dtype=bool)
    if spots is not None:
        has[:] = False
        has[spots["row"] - 1, spots["col"] - 1] = True
        has |= counts > 0
    fig, ax = mc.figure(6.6, 6.0)
    im = ax.imshow(np.ma.masked_where(~has, counts), cmap=mc.SEQUENTIAL, origin="upper",
                   extent=(0.5, NPIX + 0.5, NPIX + 0.5, 0.5), vmin=0, vmax=max(1.0, float(counts.max())),
                   interpolation="nearest")
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cb.set_label("events")
    cb.ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    for i, j in zip(*np.nonzero(counts > 0)):
        ax.text(j + 1, i + 1, f"{counts[i, j]:.0f}", ha="center", va="center", fontsize=6.5,
                color=mc.SURFACE if im.norm(counts[i, j]) > 0.62 else INK)
    ticks = [1, 5, 10, 15, 20]
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.set_xlabel("crystal column (along yy)")
    ax.set_ylabel("crystal row (along xx)")
    ax.grid(False)
    n_in, n_edge, n_part = int(inc.sum()), int((S.four & ~inc).sum()), int(S.part.sum())
    mc.title(ax, "Where the candidates' LYSO events hit the panel",
             f"prompt events with four clean corners: {n_in} in {int((counts > 0).sum())} crystals")
    mc.caption(ax, "Each crystal's count of the candidates' prompt LYSO events with all four corners clean (the "
                   "crystal from L2 muonic: the setup's ID map on pqrs_area.py's flood map, positions from the corner "
                   f"heights). Not counted: {n_edge} with four clean corners outside every crystal cell, and {n_part} "
                   "without four clean corners (a corner missing or bad: no position). "
                   + (f"Blank: no spot in {os.path.basename(spots['path'])} ({int((~has).sum())} crystals). "
                      if spots is not None else "No crystal ID map for this setup: every crystal drawn. ")
                   + "Rows down and columns across as on the flood map; how the panel is turned in the setup's x, y "
                   "is not known. Each event's run, event, s and crystal: the summary and stop_lyso_events.csv.")
    ctx.save(fig, "stop_crystals")
    return True


# ---- summary and table ----

def report(out, path, T, info, S, E, names, made, sums, lus, humps=(None, ""), C=None, sim=(None, "")):
    lines = []
    say = lines.append
    top, mid, bot = (info.get("layers") or ["top", "middle", "bottom"])[:3]
    say(f"muonic_xray.py {VERSION}  ·  {mc.now_text()}")
    say(f"Input    : {path} ({info.get('script', '?')}, {info.get('created', '?')})")
    say(f"Runs     : {', '.join(names[i] for i in sorted(names))} ({len(names)} run{'s' if len(names) != 1 else ''})"
        + (f"; setup {info['setup']}" if info.get("setup") else ""))
    st = info.get("settings") or {}
    say(f"L2 cuts  : bottom >= {st.get('bottom_sigma', '?')} sigma inside its edges; heavy >= "
        f"{st.get('heavy_mip', '?')} muon peaks; late > {st.get('late_sigma', '?')} x the early width")
    say("")
    say("Selection (L2 muonic's flags):")
    flow = [(f"kept tracks: one particle in the {top} and the {mid} layer, both points inside", S.n_clean),
            (f"  the line meets the {bot} layer inside its edges (accepted)", S.n_accepted),
            ("    the line has a path in the Al block (into): candidates", S.n_into),
            (f"      of them no hit at all in the {bot} layer (not a cut since 0.8.0)", int(S.no_bottom.sum())),
            ("      with a prompt LYSO event", int(S.prompt.sum())),
            (f"        of them no hit at all in the {bot} layer (the spectra's bottom TOF veto)",
             int((S.prompt & S.no_bottom).sum())),
            ("          all four corners: plot stop_spectrum", int((S.four & S.no_bottom).sum())),
            ("          corners missing or bad (the black lines of stop_spectrum_xray, _logx)",
             int((S.part & S.no_bottom).sum())),
            ("        all four corners, with or without a bottom hit", int(S.four.sum())),
            ("        corners missing or bad, with or without a bottom hit", int(S.part.sum()))]
    for text, n in flow:
        say(f"  {text:78s} {n:7d}")
    kinds = {}
    for r in np.where(S.part)[0]:
        kinds[why_partial(T, r)] = kinds.get(why_partial(T, r), 0) + 1
    if kinds:
        say("          why: " + "; ".join(f"{v} {k}" for k, v in sorted(kinds.items(), key=lambda kv: -kv[1])))
    n_noq = int((S.part & ~S.part_q).sum())
    if n_noq:
        say(f"  {'          of them without any charge (not in the plots)':78s} {n_noq:7d}")
    n_in, n_edge = int((S.four & (T["lyso_row"] > 0)).sum()), int((S.four & (T["lyso_row"] <= 0)).sum())
    say(f"  plot stop_crystals, the four-corner prompt events per crystal: {n_in} in a crystal (not counted: {n_edge} "
        f"outside every crystal cell, {int(S.part.sum())} without four clean corners)")
    say("")
    say("LYSO (from L2 muonic):")
    if S.window:
        say(f"  prompt window t_LYSO - t_{mid} = {S.window[0]:.1f} .. {S.window[1]:.1f} ns")
    else:
        say("  L2 found no board-8 time offset: no prompt LYSO events (give it to muonic_select.py with --offset-ns)")
    say(f"  live share for muons: kept tracks whose line crosses the panel 2 cm inside its edges with a prompt LYSO "
        f"event: {S.n_core_live} of {S.n_core}" + (f" ({100 * S.live:.1f} %)" if np.isfinite(S.live) else ""))
    if np.isfinite(S.chance):
        say(f"  expected by chance (Lu-176): {S.rate:,.0f} LYSO events/s x {S.window[1] - S.window[0]:.1f} ns x "
            f"{int(S.stop.sum())} candidates = {S.chance:.3f} events; among the {int(S.veto.sum())} without a bottom "
            f"hit (the spectra): {S.chance_veto:.3f}")
    say("")
    M, why_sim = sim
    if M is None:
        say(f"Simulation (stop_spectrum_xray): none, {why_sim}")
    else:
        lo, hi, _ = XRAY_VIEW
        say(f"Simulation (stop_spectrum_xray, orange): {M.folder}")
        for b in M.days:
            say(f"  {b} band ({SIM_BANDS.get(b, b)}): {M.days[b]:.3g} days simulated, {M.events[b]:,} events selected, "
                f"each counts {M.weight[b]:.3e} (= {M.expo_s / 86400:.3f} days of TOF data x {100 * M.live:.1f} % "
                "live / the days simulated)")
        say(f"  expected at {lo:.0f}-{hi:.0f} keV: {M.counts.sum():.1f} events, {M.counts_al.sum():.1f} of them with a "
            f"muonic X-ray of the Al block; measured: {M.measured[0]} prompt events with a charge, {M.measured[1]} of "
            "them with four corners")
        one = "one particle (bar group)" if M.groups else "NO one-particle cut (no bar groups in this skim)"
        say(f"  its selection: the TOF trigger, {one} in the {top} and the {mid} layer, the line into the block "
            f"and onto the {bot} layer, no {bot} hit within {SIM_BOTTOM_NS[0]:g}..+"
            f"{SIM_BOTTOM_NS[1]:g} ns; LYSO within +-{M.half:.1f} ns of the {mid} TOF, all pixels added, smeared to "
            + (f"sigma/E {100 * M.a:.2f} % at 662 keV" if np.isfinite(M.a) else "nothing more (no data resolution)")
            + "; its own Lu-176 left out")
    say("")
    (L, why_sums), (lu, why_lu) = sums, lus
    say("Energy scale of the spectra: " + {"lu176": "the Lu-176 scale of L3 lyso_energy, E = k x s through 0",
                                           "muon": "the muon-peak scale, E = k x s through 0 and the muon peak"}.get(
        E.kind, "none, the spectra stay in ADC x ns") + (f" (--scale {E.kind})" if E.kind and not E.note else ""))
    if lu is not None:
        say(f"  Lu-176 scale (L3 lyso_energy, {lu['runs']}; {lu['script']}, {lu['created']}): k = {lu['k']:.5g} +- "
            f"{lu['err']:.2g} keV per ADC x ns (statistical and systematic), from the Lu-176 spectrum at "
            f"{lu['e_range'][0]:.0f}-{lu['e_range'][1]:.0f} keV")
    else:
        say(f"  Lu-176 scale: none ({why_lu})")
    say("  Muon peak (a calibration point, and the muon-peak scale):")
    for text, n in E.steps:
        say(f"  {text:78s} {n:7d}")
    if E.fit is not None:
        fit = E.fit
        say(f"  Landau x Gauss fit of their s ({fit['range'][0]:,.0f} .. {fit['range'][1]:,.0f} ADC x ns, {fit['n']} "
            f"muons; plot lyso_mip_fit): most probable s {adc(fit['mpv'], fit['mpv_err'])}, xi "
            f"{adc(fit['xi'], fit['xi_err'])}, sigma {adc(fit['sigma'], fit['sigma_err'])} ADC x ns"
            f"{limit_note(fit)}".replace("±", "+-").replace("ξ", "xi").replace("σ", "sigma"))
    if E.ref is not None:
        r, g, p = E.ref, E.ref["sim"], MIP_PAPER
        say(f"  muon peak energy: {r['mpv']:.4f} +- {r['mpv_err']:.4f} MeV = the {p['mm']:g} mm LYSO block's measured "
            f"{p['mev']:.4f} MeV ({p['what']}, after its track correction) x {PANEL_MM:g}/{p['mm']:g}; error: its "
            f"sigma {p['sigma_mev']:.4f} MeV (the width of its peak) x {PANEL_MM:g}/{p['mm']:g}")
        if g is not None:
            say(f"  Geant4 for comparison: {g['mpv']:.4f} +- {g['mpv_err']:.4f} MeV for the same muons "
                f"({short(g['path'])}, {g['events']} muons, {g['live_h']:.2f} h of cosmic muons, Geant4 {g['geant4']}, "
                f"{g['script']})")
    if E.mip_ok:
        say(f"  muon-peak scale: k = {E.k_mip:.4e} +- {E.k_mip_err:.1e} keV per ADC x ns (mostly the energy's error)"
            + ("; muon peak / Lu-176 = {:.3f} ({:.1f} sigma apart)".format(*gap(E, lu)[:2]) if lu is not None else ""))
    else:
        say(f"  muon-peak scale: none ({E.why_mip})")
    if E.note:
        say(f"  {E.note}")
    if not E.ok:
        say(f"  no keV scale: {E.why}")
    if L is not None:
        say(f"  LYSO panel spectrum (plot lyso_sum_spectrum"
            f"{'' if E.ok else ', not drawn without the keV scale'}): {int(L.s_full.sum()):,} complete events with "
            f"s > 0 of {len(L.runs)} runs, from their LYSO/pqrs/partial_events.npz"
            + (f"; without that file: {', '.join(L.missing)}" if L.missing else "")
            + (f"; older than their lyso_events.root (rerun step 5): {', '.join(L.stale)}" if L.stale else ""))
        hf, why_h = humps
        if hf is not None:
            (m1, m2), (a1, a2), (b1, b2) = hf["mu"], hf["mu_stat"], hf["mu_syst"]
            say(f"  Lu-176 humps of the whole panel (lyso_sum_spectrum: two Gaussians fitted together, "
                f"{hf['range'][0]:,.0f}-"
                f"{hf['range'][1]:,.0f} keV, started where the spectrum bends down most, {hf['seeds'][0]:,.0f} and "
                f"{hf['seeds'][1]:,.0f} keV): shoulder {m1:,.1f} +- {a1:.1f} (stat) +- {b1:.1f} (range, smoothing) "
                f"keV, peak "
                f"{m2:,.1f} +- {a2:.1f} +- {b2:.1f} keV on the {'Lu-176' if E.kind == 'lu176' else 'muon-peak'} scale"
                + (f"; {m1 * lu['k'] / E.k:,.0f} and {m2 * lu['k'] / E.k:,.0f} keV on the Lu-176 scale (onsets "
                   "290, 395, 597 keV)" if lu is not None and E.kind == "muon" else "")
                + f"; chi2/ndf = {hf['chi2']:,.0f}/{hf['ndf']} (the humps are not Gaussians)"
                + (f"; {hf['left_out']} of {len(HUMP_VARIATIONS) - 1} variations left out (no fit, or a centre at "
                   "its limit)" if hf["left_out"] else ""))
        elif E.ok:
            say(f"  Lu-176 humps of the whole panel: no fit ({why_h})")
    else:
        say(f"  LYSO panel spectrum: none ({why_sums})")
    say("")
    if C is not None:
        for line in ep.report_lines(C, E, lu):
            say(line)
        say("")
    sel = np.where(S.prompt)[0]
    sel = sel[np.lexsort((T["event"][sel], T["run"][sel], ~S.four[sel]))]
    say(f"Candidates with a prompt LYSO event ({len(sel)}; four-corner events first):")
    say(f"  {'run':9s} {'event':>7s} {'t (s)':>8s} {'x blk':>6s} {'y blk':>6s} {'path':>5s} {'mid pk':>6s} "
        f"{'H':>1s} {'L':>1s} {'Bh':>2s} {'x lyso':>6s} {'y lyso':>6s} {'cross':>5s} {'dt ns':>6s} {'corners':>7s} "
        f"{'s (ADC ns)':>11s} {'E keV':>7s} {'X':>6s} {'Y':>6s} {'crystal':>7s} {'row':>3s} {'col':>3s} {'xp cm':>6s} "
        f"{'yp cm':>6s} "
        f"{'map':>8s}  note")
    hm = f"hmip_{mid}"
    bh = T["bottom_hits"] if "bottom_hits" in T else np.full(len(T["event"]), -1)
    for r in sel:
        four = bool(S.four[r])
        q, xp, yp = T["lyso_q"][r], T["lyso_xp_cm"][r], T["lyso_yp_cm"][r]
        mip = T[hm][r] if hm in T else float("nan")
        cell = {"s": f"{q:,.0f}" if np.isfinite(q) else "-",
                "E": f"{E.k * q:,.0f}" if E.ok and np.isfinite(q) else "-",
                "xp": f"{xp:.2f}" if four and np.isfinite(xp) else "-",
                "yp": f"{yp:.2f}" if four and np.isfinite(yp) else "-",
                "map": MAP_TEXT.get(int(T["lyso_map"][r]), "?") if four else "-",
                "note": "four corners" if four else why_partial(T, r),
                "X": f"{S.X[r]:+.3f}" if np.isfinite(S.X[r]) else "-",
                "Y": f"{S.Y[r]:+.3f}" if np.isfinite(S.Y[r]) else "-"}
        crystal = [int(T[k][r]) if four else 0 for k in ("lyso_crystal", "lyso_row", "lyso_col")]
        say(f"  {names.get(int(T['run'][r]), '?'):9s} {int(T['event'][r]):7d} {T['t_ns'][r] * 1e-9:8.2f} "
            f"{T['x_block'][r]:6.1f} {T['y_block'][r]:6.1f} {T['path_block_cm'][r]:5.1f} {mip:6.2f} "
            f"{'H' if T['heavy'][r] else '.'} {'L' if T['late'][r] else '.'} {int(bh[r]):2d} {T['x_lyso'][r]:6.1f} "
            f"{T['y_lyso'][r]:6.1f} {'yes' if T['crosses_lyso'][r] else 'no':>5s} {T['lyso_dt_ns'][r]:6.1f} "
            f"{corners(T['lyso_mask'][r]):>7s} {cell['s']:>11s} {cell['E']:>7s} {cell['X']:>6s} {cell['Y']:>6s} "
            f"{crystal[0]:7d} "
            f"{crystal[1]:3d} {crystal[2]:3d} "
            f"{cell['xp']:>6s} {cell['yp']:>6s} {cell['map']:>8s}  {cell['note']}")
    say(f"  (x/y blk: where the line meets the block's top face, cm; path: in the block, cm; mid pk: {mid}-layer "
        f"signal in muon peaks; H heavy, L late (L2); Bh: hits in the {bot} layer in the same event; x/y lyso: "
        "where the line crosses the panel's middle, cm, setup "
        "frame; cross: inside the panel; dt: t_LYSO - t_middle; corners: the corners with a pulse; s: the sum of "
        "their charges; E: k x s, keV (preliminary; too low, like s, without four clean corners); X/Y: the "
        "position from the corners' charges (pqrs_area.py's formula, a corner without a "
        "charge counted as 0: rough without four clean corners; the crystal comes from the corner heights); xp/yp: "
        "the crystal's centre in "
        "the panel's own frame; map: where the crystal comes from "
        "(pqrs_area.py): the setup's ID map, the run's own crystal map or that of all the runs; flags: OR of the corners' pulse flags, pqrs_area.py's bits 1 short, "
        "2 no edge, 4 saturated, 8 clipped, 16 long record)")
    say("")
    say("Files: muonic_xray_summary.txt, stop_lyso_events.csv, " + ", ".join(f"plots/{m}.png" for m in made)
        + ("" if "stop_crystals" in made else " (no four-corner prompt event in a crystal: no stop_crystals.png)")
        + ("" if "lyso_mip_fit" in made else " (no muon peak fit, see the energy scale above: no lyso_mip_fit.png)")
        + ("" if "energy_calibration" in made else " (no calibration point: no energy_calibration.png)")
        + ("" if "lu176_humps" in made else " (no Lu-176 hump points, see above: no lu176_humps.png)")
        + ("" if E.ok else " (no keV scale: no lyso_sum_spectrum.png, stop_spectrum_xray.png)")
        + ("" if not E.ok or "lyso_sum_spectrum" in made else " (no LYSO panel spectrum, see above)"))
    text = "\n".join(lines) + "\n"
    with open(os.path.join(out, "muonic_xray_summary.txt"), "w", encoding="utf-8") as f:
        f.write(text)
    print(text)
    cols = [("run", lambda r: names.get(int(T["run"][r]), "")), ("event", lambda r: int(T["event"][r])),
            ("t_s", lambda r: f"{T['t_ns'][r] * 1e-9:.6f}"),
            ("four_corners", lambda r: int(S.four[r])), ("corners", lambda r: corners(T["lyso_mask"][r])),
            ("note", lambda r: "" if S.four[r] else why_partial(T, r)), ("kind", lambda r: S.kind[r]),
            ("X_corners", lambda r: f"{S.X[r]:.4f}" if np.isfinite(S.X[r]) else ""),
            ("Y_corners", lambda r: f"{S.Y[r]:.4f}" if np.isfinite(S.Y[r]) else ""),
            ("energy_kev", lambda r: f"{E.k * T['lyso_q'][r]:.1f}" if E.ok and np.isfinite(T["lyso_q"][r]) else ""),
            ("energy_kev_line", lambda r: f"{C.line.a + C.line.b * T['lyso_q'][r]:.1f}"
             if C is not None and C.line is not None and np.isfinite(T["lyso_q"][r]) else "")]
    for k, spec in (("vetoed", "{:d}"), ("bottom_hits", "{:d}"), (f"n_ab_{bot}", "{:d}"), (f"n_one_{bot}", "{:d}"),
                    ("x_block", "{:.2f}"), ("y_block", "{:.2f}"), ("path_block_cm", "{:.2f}"),
                    ("theta_tm_deg", "{:.1f}"), (hm, "{:.3f}"), ("heavy", "{:d}"), ("late", "{:d}"),
                    ("x_lyso", "{:.2f}"), ("y_lyso", "{:.2f}"), ("crosses_lyso", "{:d}"), ("lyso_n", "{:d}"),
                    ("lyso_dt_ns", "{:.1f}"), ("lyso_q", "{:.0f}"), ("lyso_qP", "{:.0f}"), ("lyso_qQ", "{:.0f}"),
                    ("lyso_qR", "{:.0f}"), ("lyso_qS", "{:.0f}"), ("lyso_complete", "{:d}"), ("lyso_mask", "{:d}"),
                    ("lyso_flags", "{:d}"), ("lyso_n_records", "{:d}"), ("lyso_crystal", "{:d}"),
                    ("lyso_row", "{:d}"), ("lyso_col", "{:d}"), ("lyso_xp_cm", "{:.2f}"), ("lyso_yp_cm", "{:.2f}"),
                    ("lyso_map", "{:d}")):
        if k in T:
            cols.append((k, (lambda kk, sp: (lambda r: sp.format(int(T[kk][r])) if sp == "{:d}" else
                                             (sp.format(T[kk][r]) if np.isfinite(T[kk][r]) else "")))(k, spec)))
    with open(os.path.join(out, "stop_lyso_events.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow([c for c, _ in cols])
        for r in sel:
            w.writerow([fn(r) for _, fn in cols])


def xray_shift_text(E, lu, C):
    """Where Al K-alpha (346.8 keV) would show on the spectra's axis with the other scales."""
    ka, out = AL_LINES[2][1], []
    if E.kind == "lu176" and C.line is not None and C.line.b > 0:
        out.append(f"with the line fitted through the calibration points (E = a + b × s, plot energy_calibration) at "
                   f"{E.k * (ka - C.line.a) / C.line.b:.0f} keV")
    if E.kind == "lu176" and E.mip_ok:
        out.append(f"with the muon-peak scale at {ka * E.k / E.k_mip:.0f} keV")
    if E.kind == "muon" and lu is not None:
        out.append(f"with the Lu-176 scale of {lu['runs']} at {ka * E.k / lu['k']:.0f} keV")
    return (f" Were another scale right at these energies, Kα ({ka:.1f} keV) would show on this axis "
            + " and ".join(out) + ".") if out else ""


# ---- main ----

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("source", nargs="?", default=None,
                    help="A run folder, or an L2 muonic folder (or its muonic.root)")
    ap.add_argument("--multi", nargs="*", default=None, metavar="RUN", help=mc.MULTI_HELP)
    ap.add_argument("--out", default=None, help="Output folder (default: the L3/muonic_xray beside the L2 results)")
    ap.add_argument("--scale", choices=SCALES, default=SCALES[0],
                    help="The spectra's keV scale: lu176 (default), L3 lyso_energy's Lu-176 scale through 0; muon, "
                         "the line through 0 and the muon peak (0.4.0-0.8.1)")
    ap.add_argument("--sim", default=None, help="The simulation's skim folder for stop_spectrum_xray and corner/, or "
                    f"'none' (default: {SIM_DEFAULT} when it holds the skims)")
    args = ap.parse_args()
    sim_dir = SIM_DEFAULT if args.sim is None else None if args.sim.lower() == "none" else os.path.realpath(args.sim)
    path, out = locate(args)
    out = os.path.realpath(out)
    os.makedirs(out, exist_ok=True)
    T, info = load(path)
    names = {int(v): k for k, v in (info.get("run_index") or {}).items()}
    S = numbers(T, info)
    sums, lus = read_sums(info), read_lu176(out, info)
    E = energy_scale(T, info, lus, args.scale)
    label = mc.combined_name(info.get("runs") or [])
    foot = f"{label}  ·  L3 muonic_xray.py {VERSION}  ·  {datetime.date.today():%Y-%m-%d}"
    ctx = mc.PlotContext(out, foot)
    for name in RETIRED_PLOTS:          # dropped in 0.10.0 (the user, 2026-12-16): no stale copies left
        old = os.path.join(ctx.plots, f"{name}.png")
        if os.path.isfile(old):
            os.remove(old)
    plot_mip(ctx, T, E, info)
    print("Calibration points: the muon peak, the Lu-176 humps (Geant4 made to look like the data), the sources")
    C = ep.calibrate(E, lus[0], info.get("setup"))
    print(f"  {len(C.points)} point{'s' if len(C.points) != 1 else ''}"
          + (f"; line E = {C.line.a:,.1f} + {C.line.b:.4e} x s, chi2/ndf {C.line.chi2:.2f}/{C.line.ndf}"
             if C.line is not None else "; no line") + (f"; no Lu-176 humps: {C.why_humps}" if C.humps is None else ""))
    ep.plot_calibration(ctx, C, E, lus[0], [(n.replace(r"$_\alpha$", "α").replace(r"$_\beta$", "β"), v)
                                           for n, v in AL_LINES])
    ep.plot_humps(ctx, C)
    humps = (fit_humps(sums[0].s_edges * E.k, sums[0].s_plot) if E.ok and sums[0] is not None else
             (None, "no keV scale or no LYSO panel spectrum"))
    if E.ok and sums[0] is not None:
        plot_sum(ctx, sums[0], E, lus[0], humps)
    n_stop, n_prompt = int(S.stop.sum()), int(S.prompt.sum())
    n_veto, n_prompt_veto = int(S.veto.sum()), int((S.prompt & S.no_bottom).sum())
    q4, qp = T["lyso_q"][S.four & S.no_bottom], T["lyso_q"][S.part_q & S.no_bottom]     # the bottom TOF veto
    bins, step = bins_for(np.concatenate([q4, qp]), E)
    live = f"{100 * S.live:.1f} %" if np.isfinite(S.live) else "?"
    chance = f"{S.chance_veto:.3f}" if np.isfinite(S.chance_veto) else "?"
    base = (f"Bottom TOF veto: only candidates without any hit in the bottom layer (a muon that stops in the block "
            f"does not reach it). {n_stop} candidates (L2 muonic: one particle in the top and the middle layer, the "
            f"line through them into the Al block and onto the bottom layer), {n_veto} of them without a bottom hit; "
            f"{n_prompt} with a prompt LYSO event, {n_prompt_veto} of them without a bottom hit: these are shown "
            f"(board 8 was live for {live} of the muons crossing the panel). Expected by chance (Lu-176) among the "
            f"{n_veto} candidates without a bottom hit: {chance} events.")
    scale = " " + scale_text(E)
    word, times = ("energy", "k × ") if E.ok else ("signal", "")
    spectrum(ctx, q4, bins, step, E, "stop_spectrum", "LYSO spectrum of the candidates (tracks into the Al block)",
             f"prompt LYSO events with all four corners, no bottom hit: "
             f"{'E = k × (P + Q + R + S)' if E.ok else 's = P + Q + R + S'}",
             f"four-corner events: {len(q4)}", base + scale)
    if E.ok:                                    # the muonic X-ray range, as the simulation's spectra
        lo, hi, width = XRAY_VIEW
        e4, e_all = q4 * E.k, np.concatenate([q4, qp]) * E.k
        n_in, n4_in = int(((e_all >= lo) & (e_all <= hi)).sum()), int(((e4 >= lo) & (e4 <= hi)).sum())
        lu = lus[0]
        sim = sim_spectrum(sim_dir, T, info, S, lu, np.arange(lo, hi + 0.5 * width, width))
        M = sim[0]
        print("Simulation: " + (f"{M.counts.sum():.1f} events expected at {lo:.0f}-{hi:.0f} keV ({M.folder})"
                                if M is not None else sim[1]))
        if M is not None:
            M.measured = (n_in, n4_in)
            name_sim = os.path.basename(os.path.normpath(M.folder))
            sim_lines = ((M.counts, f"simulation {name_sim}: {M.counts.sum():.1f} expected", "-"),
                         (M.counts_al, f"of them with a muonic X-ray of the block: {M.counts_al.sum():.1f}", "--"))
        spectrum(ctx, np.concatenate([q4, qp]), np.arange(lo, hi + 0.5 * width, width), width, E, "stop_spectrum_xray",
                 f"LYSO energy of the candidates, {lo:.0f}–{hi:.0f} keV: the muonic X-ray range",
                 "prompt events with a charge (black), with four corners (blue), no bottom hit; dotted: muonic Al "
                 "lines",
                 f"prompt events with a charge: {n_in}",
                 base + f" This view: {lo:.0f}–{hi:.0f} keV in bins of {width:g} keV, the range of the simulation's "
                 f"spectra: {n_in} prompt events, {n4_in} of them with four corners; {int((e_all < lo).sum())} below "
                 f"and {int((e_all > hi).sum())} above are outside it (stop_spectrum_logx shows them). Without four "
                 "clean corners "
                 "the sum is too low, so those events' true energy is higher. Dotted: the measured energies of muonic "
                 f"Al, Lα 66.1, Lβ 89.2, Kα 346.8 and Kβ 412.9 keV (Geant4's cascade model in the simulation: "
                 f"{AL_MODEL})."
                 + xray_shift_text(E, lu, C) + (sim_text(M, n_in) if M is not None else "") + scale,
                 part=(q4, f"of them four corners: {n4_in}"), line=True, marks=("muonic Al lines", AL_LINES),
                 sim=sim_lines if M is not None else (),
                 legend={"loc": "upper left",          # right of the L lines' names, left of the K lines
                         "bbox_to_anchor": ((AL_LINES[1][1] - lo) / (hi - lo) + 0.06, 1.0)})
    plot_logx(ctx, np.concatenate([q4, qp]), q4, E,
              base + f" Black line: all {len(q4) + len(qp)} prompt events with a charge; blue line: the {len(q4)} "
              f"with all four corners. The other {len(qp)} lack a corner or have a bad one, so their sum is too low "
              "(why, event by event: the summary)." + scale)
    plot_crystals(ctx, T, S, read_spots(info))
    made = [os.path.splitext(os.path.basename(p))[0] for p in ctx.made]
    report(out, path, T, info, S, E, names, made, sums, lus, humps, C,
           sim if E.ok else (None, "no keV scale, no stop_spectrum_xray"))
    print(f"Plots: {len(ctx.made)} in {ctx.plots}")
    import corner_select        # the hand-chosen selection of the same tracks (0.11.0); after the summary, so that
    kw = {} if args.sim is None else {"sim": os.path.join(sim_dir, "xray_skim_slow.root") if sim_dir else None}
    corner_select.run(path, os.path.join(out, corner_select.OUT_DIR), T, info, E, **kw)   # its files are the newer ones
    print(f"Results in {out}")


if __name__ == "__main__":
    main()
