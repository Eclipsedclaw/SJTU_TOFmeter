#!/usr/bin/env python3
"""
run_trident.py  -  the trident candidate selection (L1) of one run

Needs the run's L0 results (../analysis/run_analysis.py: runNNNNN/muon) and runs, one after the other:
    1 trident_select.py   every track event into one class -> trident.root, selection_summary.txt
    2 trident_plots.py    plots/ to look for patterns
    3 trident_pages.py    event_displays/: pages of the kept events by class and pattern, a few rejected ones,
                          and examples/: one example per line of the cut flow
Results in runNNNNN/trident, next to runNNNNN/muon (old flat layout: <run>_trident next to <run>_muon). The
L0 files are only read; run L0 first (and again after changing it), then this.

Usage:
    python3 run_trident.py /data/data/jiancheng/DAQ_yy_data/run00073          # the run folder
    python3 run_trident.py /data/data/jiancheng/DAQ_yy_data/run00073/muon     # the same: its L0 folder
    python3 run_trident.py RUN --set edge_max_mip=1.8      # change a setting (repeatable; list: --help)
    python3 run_trident.py RUN --from 2                    # plots and pages again
    python3 run_trident.py RUN --pages 50 --no-waveforms   # 50 pages per group, faster pages
    python3 run_trident.py RUN --pages 0                   # no group pages (the ten examples still)
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import time

import trident_common as tc
from trident_common import mc
import trident_select
import trident_plots
import trident_pages


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", help="The run folder, its L0 folder (muon/), or a data file of the run")
    ap.add_argument("--out", default=None, help="Output folder (default: runNNNNN/trident next to the L0 folder)")
    ap.add_argument("--set", action="append", default=[], metavar="NAME=VALUE",
                    help="Change a setting of step 1 (repeatable): "
                         + ", ".join(f"{k} ({v:g})" for k, v in tc.SETTINGS.items()))
    ap.add_argument("--from", dest="start", type=int, default=1, choices=(1, 2, 3),
                    help="Start at this step (2: plots and pages from the existing trident.root)")
    ap.add_argument("--pages", type=int, default=None,
                    help="Event pages per kept group (default 20; 0: none, only the ten examples)")
    ap.add_argument("--all-pages", action="store_true", help="A page for every kept event (can be thousands)")
    ap.add_argument("--no-waveforms", action="store_true", help="Pages without the waveforms (faster)")
    args = ap.parse_args()
    l0 = tc.find_l0(args.run)
    out = os.path.realpath(os.path.expanduser(args.out)) if args.out else tc.default_out(l0)
    start = time.monotonic()

    def step(n, text):
        print(f"\n==== step {n}: {text} " + "=" * max(0, 60 - len(text)))

    print(f"L0 results: {l0}\nOutput    : {out}")
    if args.start <= 1:
        step(1, "classes (trident_select.py)")
        trident_select.run(l0, out, tc.settings_with(args.set))
    elif args.set:
        print("Note: --set changes step 1 only; it is not run with --from 2 or 3")
    if args.start <= 2:
        step(2, "plots (trident_plots.py)")
        trident_plots.run(out)
    if args.start <= 3:
        step(3, "event pages and examples (trident_pages.py)")
        trident_pages.run(out, args.pages, not args.no_waveforms, args.all_pages)
    print(f"\nDone in {mc.clock(time.monotonic() - start)}. Results in {out}")
    print(f"Start with {os.path.join(out, tc.SUMMARY_FILE)}")


if __name__ == "__main__":
    main()
