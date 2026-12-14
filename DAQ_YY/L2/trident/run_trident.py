#!/usr/bin/env python3
"""
run_trident.py  -  the trident candidate selection (L2) of one run, or of several runs as one data set

Needs the run's L1 results (../../L1/run_l1.py: runNNNNN/L1; L0's run information and pulses) and runs, one
after the other:
    1 trident_select.py   every track event into one class -> trident.root, selection_summary.txt
    2 trident_plots.py    plots/ to look for patterns
    3 trident_pages.py    event_displays/: pages of the kept events by class and pattern, a few rejected ones,
                          and examples/: one example per line of the cut flow
Results in runNNNNN/L2/trident. The L0 and L1 files are only read; run L0 and L1 first (and again after
changing them), then this.

Usage:
    python3 run_trident.py /data/data/jiancheng/DAQ_yy_data/raw/run00073          # the run folder
    python3 run_trident.py /data/data/jiancheng/DAQ_yy_data/raw/run00073/L1       # the same: its L1 folder
    python3 run_trident.py RUN --set edge_max_mip=1.8      # change a setting (repeatable; list: --help)
    python3 run_trident.py RUN --from 2                    # plots and pages again
    python3 run_trident.py RUN --pages 50 --waveforms      # 50 pages per group, each with its waveform page
    python3 run_trident.py RUN --pages 0                   # no group pages (the ten examples still)
    python3 run_trident.py --multi 73-76                   # several runs as one data set (their L1 results)
With --multi each run is read and classified on its own, then joined (trident.root: column run = the run's line in
../../runs.txt, from 0); pages are drawn run by run (names start with the run), the examples come from the first run;
output in <data>/combined/runAAAAA-BBBBB/L2/trident.
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import sys
import time

import trident_common as tc
from trident_common import mc
import trident_select
import trident_plots
import trident_pages


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", nargs="?", default=None, help="The run folder, its L1 folder, or a data file of the run")
    ap.add_argument("--multi", nargs="*", default=None, metavar="RUN", help=mc.MULTI_HELP)
    ap.add_argument("--out", default=None, help="Output folder (default: runNNNNN/L2/trident; with --multi "
                                                "<data>/combined/runAAAAA-BBBBB/L2/trident)")
    ap.add_argument("--set", action="append", default=[], metavar="NAME=VALUE",
                    help="Change a setting of step 1 (repeatable): "
                         + ", ".join(f"{k} ({v:g})" for k, v in tc.SETTINGS.items()))
    ap.add_argument("--from", dest="start", type=int, default=1, choices=(1, 2, 3),
                    help="Start at this step (2: plots and pages from the existing trident.root)")
    ap.add_argument("--pages", type=int, default=None,
                    help="Event pages per kept group (default 20; 0: none, only the ten examples)")
    ap.add_argument("--all-pages", action="store_true", help="A page for every kept event (can be thousands)")
    ap.add_argument("--waveforms", action="store_true",
                    help="Also a waveform page per event page (event_<n>_waveforms.png; needs the raw ROOT files)")
    ap.add_argument("--no-waveforms", action="store_true", help=argparse.SUPPRESS)   # the default since 2026-12-11
    args = ap.parse_args()
    if args.multi is not None:
        runs = mc.select_runs(([args.run] if args.run else []) + args.multi, need="L1")
        out = mc.combined_out(runs, f"L2/{tc.KIND}", args.out) if len(runs) > 1 else \
            (os.path.realpath(os.path.expanduser(args.out)) if args.out else tc.default_out(runs[0]))
    elif args.run and os.path.isfile(os.path.join(os.path.realpath(os.path.expanduser(args.run)), tc.SELECT_FILE)):
        folder = os.path.realpath(os.path.expanduser(args.run))       # a trident folder: redo it, with its runs, there
        runs = [mc.current_path(r) for r in mc.read_info(os.path.join(folder, tc.SELECT_FILE)).get("runs", [])] \
            or [tc.find_run(folder)]
        out = os.path.realpath(os.path.expanduser(args.out)) if args.out else folder
    elif args.run:
        runs = [tc.find_run(args.run)]
        out = os.path.realpath(os.path.expanduser(args.out)) if args.out else tc.default_out(runs[0])
    else:
        sys.exit("ERROR: give the run (or several with --multi)")
    start = time.monotonic()

    def step(n, text):
        print(f"\n==== step {n}: {text} " + "=" * max(0, 60 - len(text)))

    print("Runs      : " + ", ".join(runs) + f"\nOutput    : {out}")
    if args.start <= 1:
        step(1, "classes (trident_select.py)")
        trident_select.run(runs, out, tc.settings_with(args.set))
    elif args.set:
        print("Note: --set changes step 1 only; it is not run with --from 2 or 3")
    if args.start <= 2:
        step(2, "plots (trident_plots.py)")
        trident_plots.run(out)
    if args.start <= 3:
        step(3, "event pages and examples (trident_pages.py)")
        trident_pages.run(out, args.pages, args.waveforms, args.all_pages)
    print(f"\nDone in {mc.clock(time.monotonic() - start)}. Results in {out}")
    print(f"Start with {os.path.join(out, tc.SUMMARY_FILE)}")


if __name__ == "__main__":
    main()
