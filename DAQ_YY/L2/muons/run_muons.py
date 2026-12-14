#!/usr/bin/env python3
"""
run_muons.py  -  L2 muons: muon reconstruction of one run, or of several runs as one data set

Runs the steps one after the other on runs that have their L1 (../../L1/run_l1.py):
    1 tracks.py          a straight track for every track event with two-end hits in two layers or more
                         (L1's hits, each run with its own calibration): points, angles, path, time of
                         flight, 1/beta as measured; the toy expectation of rates and angles; the
                         channel-map check -> track_sums.npz, tracks_summary.txt; one run also tracks.root,
                         several runs toy.root and no joined tracks.root: each run's tracks go into its own
                         runNNNNN/L2/muons/partial_tracks.npz and are added up one run at a time (track_sums.py)
    2 muon_plots.py      zenith and azimuth against the toy, time of flight, beta, energy deposit, tracks
                         per paddle pair, tracks in 3D -> plots/, muons_summary.txt
    3 event_display.py   pictures of the first 10 tracks and 5 with several paddles of one layer (of the
                         first run): TOP view, two side views and 3D view -> event_displays/ (--waveforms:
                         also each one's waveforms and hit table, event_<n>_waveforms.png)
    4 run_correction.py  the detector's effects taken out, without forcing any track: ECP and ESC (each
                         paddle's edges) and the Bayesian fit of the measurement (resolutions, true densities,
                         cable constants, the unfolded 1/beta spectrum), tested on Geant4 tracks with truth
                         -> correction/ (corrected.root, track_correction_summary.txt, plots/); the long step
                         (a 2-hour run ~1 h, 16 runs ~5 h with 6 processes)
Output: runNNNNN/L2/muons for one run (runNNNNN_analysis/L2/muons beside a run folder that cannot be written),
<data>/combined/runAAAAA-BBBBB/L2/muons for several (runs.txt beside: column run = a run's line, from 0).

Usage:
    python3 run_muons.py /path/run00073
    python3 run_muons.py --multi 73-76 78-90 --jobs 6          # 16 runs as one data set, 6 processes in step 4
    python3 run_muons.py --multi 73-90 --to 3                  # without the correction
    python3 run_muons.py RUN --from 4 --no-sim                 # only the correction, without the simulation test
    python3 run_muons.py RUN --from 3 --events 30              # pictures of the first 30 tracks
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, os.pardir, os.pardir, "common"))
sys.path.insert(0, HERE)
import muon_common as mc  # noqa: E402
import tracks  # noqa: E402
import muon_plots  # noqa: E402
import event_display  # noqa: E402
import correction_data as cd  # noqa: E402
import run_correction  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", nargs="?", default=None, help="The run: its folder or its L1 folder")
    ap.add_argument("--multi", nargs="*", default=None, metavar="RUN", help=mc.MULTI_HELP)
    ap.add_argument("--out", default=None, help="Output folder (default: runNNNNN/L2/muons or "
                                                "<data>/combined/runAAAAA-BBBBB/L2/muons)")
    ap.add_argument("--setup", default=None, help="Setup file (default: the one L0 used)")
    ap.add_argument("--from", dest="start", type=int, default=1, choices=range(1, 5),
                    help="First step (default 1); the earlier steps' files must be in the folder")
    ap.add_argument("--to", dest="stop", type=int, default=4, choices=range(1, 5),
                    help="Last step (default 4; 3: without the correction)")
    ap.add_argument("--toy-muons", type=int, default=None, help="Toy muons per layer (default: setup [flux])")
    ap.add_argument("--events", type=int, default=10, help="Event pages of the first N tracks (default 10, 0: none)")
    ap.add_argument("--all-events", action="store_true", help="Event pages of every track (a 2-hour run: ~35 000)")
    ap.add_argument("--waveforms", action="store_true",
                    help="Step 3: also a waveform page per event page (event_<n>_waveforms.png; needs the raw files)")
    ap.add_argument("--jobs", type=int, default=4, help="Step 4: parallel processes, one thread each (default 4, "
                                                        "at most 90 %% of the cores)")
    ap.add_argument("--sim", default=cd.DEFAULT_SIM, help="Step 4: Geant4 slow_muon_tof folder for the test with truth")
    ap.add_argument("--no-sim", action="store_true", help="Step 4: only the data, no test on the simulation")
    ap.add_argument("--seed", type=int, default=run_correction.DEFAULT_SEED, help="Step 4: seed of the blurring")
    ap.add_argument("--first", type=int, default=0, metavar="N",
                    help="Step 4, a quick test: only the first N clean tracks and N simulated tracks")
    args = ap.parse_args()
    runs, out = tracks.l2_runs_and_out(args, tracks.KIND)
    mc.make_output_folder(out)
    start = time.monotonic()
    if args.start <= 1 <= args.stop:
        mc.run_step(1, "muon tracks (tracks.py)", tracks.run, out, runs, args.setup, args.toy_muons)
    if args.start <= 2 <= args.stop:
        mc.run_step(2, "muon plots and summary (muon_plots.py)", muon_plots.run, out, args.setup)
    if args.start <= 3 <= args.stop and (args.events > 0 or args.all_events):
        mc.run_step(3, "event pages (event_display.py)" + (", every track" if args.all_events else ""),
                    event_display.run, out, first=None if args.all_events else args.events, setup_path=args.setup,
                    several=0 if args.all_events else 5, waveforms=args.waveforms)
    step4 = args.start <= 4 <= args.stop
    if step4 and not os.path.isfile(os.path.join(out, mc.TRACKS_FILE)):
        print(f"\n==== step 4 skipped: the correction needs the tracks in one {mc.TRACKS_FILE}; several runs are "
              "added up run by run without it (track_sums.py): run step 4 on each run")
        step4 = False
    if step4:
        n_layers = len(mc.setup_of(out, args.setup).layers)
        if n_layers != 2:                    # the correction is built for two layers (correction_data.layer_names)
            print(f"\n==== step 4 skipped: the correction needs exactly two layers; this setup has {n_layers}")
            step4 = False
    if step4:
        mc.run_step(4, "the correction: ECP, ESC, Bayesian fit (run_correction.py)", run_correction.run, out,
                    sim=args.sim, no_sim=args.no_sim, jobs=args.jobs, seed=args.seed, first=args.first)
    print(f"\nDone in {mc.clock(time.monotonic() - start)}. Results in {out}")
    print(f"Start with {os.path.join(out, 'muons_summary.txt')}"
          + (f" and {os.path.join(out, cd.KIND, run_correction.SUMMARY_FILE)}" if step4 else ""))


if __name__ == "__main__":
    main()
