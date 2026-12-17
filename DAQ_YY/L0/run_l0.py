#!/usr/bin/env python3
"""
run_l0.py  -  L0 of the paddle muon analysis: from the raw waveforms to the track events

Runs the L0 steps one after the other on one DAQ_YY run:
    1 extract_pulses.py   every waveform: baseline, pulse height, rising-edge fit (time), trigger
                          time tag, flags -> work/pulses.root, pulses_summary.txt
    2 build_events.py     event matching: the two ends of a paddle paired into hits, hits within
                          30 ns grouped into events, coincidences expected by chance -> work/events.root,
                          events_summary.txt
    3 l0_file.py          the L0 data file l0.root: only the track events (hits in two layers or more;
                          also side-by-side two-end hits of one layer, for the board check), their hits
                          and pulses, the tA - tB edge table of every two-end hit, and the run's
                          information (triggers, records, rates, noise, dead time, thresholds)
    4 l0_plots.py         quality plots (plots/) and l0_summary.txt
work/ (the full intermediate files, ~250 MB for a 2-hour run) is removed at the end, unless --keep-work.
L0 uses no calibration: the next level (../L1/run_l1.py) calibrates the paddles and reconstructs the hits.

A run is every ROOT file of it (one per .dat file of 2 GiB), read in file order as one run:
give its folder (runNNNNN/ with dat/ and root/; output in runNNNNN/L0, or
runNNNNN_analysis/L0 beside a run folder that cannot be written, e.g. a DAQ run in raw/) or any of its files.

Usage:
    python3 run_l0.py                          # asks for the run and the output folder
    python3 run_l0.py /path/run00075           # a run folder: all its ROOT files, output run00075/L0
    python3 run_l0.py run.root --files 0       # only file 0 of the run (a quick look; also 0-2, 0,3)
    python3 run_l0.py run.root --out /path/to/folder
    python3 run_l0.py run.root --timing cfd    # pulse times from the 20 % crossing, not the edge fit
    python3 run_l0.py run.root --keep-work --from 3   # redo steps 3-4 from the kept work/ files
    python3 run_l0.py --multi 74-76            # several runs, one after the other, each in its own L0 folder
    python3 run_l0.py --multi 73,75 /path/run00078   # numbers, comma lists, ranges or paths
    python3 run_l0.py --multi                  # lists the runs in /data/data/jiancheng/DAQ_yy_data and asks
    python3 run_l0.py --multi 78-90 --jobs 4   # 4 runs at a time; each run's messages in its L0.log

With --multi every run gets its own L0, as if run alone, each in a fresh process so that memory is freed
between runs; a run that fails is reported and the next one goes on. Every option is also explained by
--help of the step it belongs to.
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import shutil
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "common"))
import muon_common as mc  # noqa: E402
import extract_pulses  # noqa: E402
import build_events  # noqa: E402
import l0_file  # noqa: E402
import l0_plots  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", nargs="?", default=None,
                    help="The run: its folder or any of its ROOT files (asked for if left out)")
    ap.add_argument("--multi", nargs="*", default=None, metavar="RUN",
                    help=mc.MULTI_HELP.replace("as one dataset", "one after the other, each in its own L0 folder"))
    ap.add_argument("--jobs", type=int, default=1,
                    help="With --multi: runs analysed at the same time (one core each; default 1; at most 90 %% of "
                         "the cores); with more than one, each run's messages go to its L0.log")
    ap.add_argument("--files", default=None,
                    help="Only these files of the run, by file number, e.g. 0 or 0-2 (default: all)")
    ap.add_argument("--out", default=None,
                    help="L0 folder (default: runNNNNN/L0, or runNNNNN_analysis/L0 beside a run folder that cannot be written)")
    ap.add_argument("--setup", default=None, help="Setup file (default: the one in ../setups valid for the run's date)")
    ap.add_argument("--from", dest="start", type=int, default=1, choices=range(1, 5),
                    help="First step to run (default 1); steps 2-4 need the work/ files of the earlier steps "
                         "(kept with --keep-work)")
    ap.add_argument("--keep-work", action="store_true",
                    help="Keep work/ (every waveform's pulse, every hit and event: ~250 MB for a 2-hour run)")
    ap.add_argument("--max-waveforms", type=int, default=None,
                    help="Step 1 measures only the first N waveforms of every channel (quick tests)")
    ap.add_argument("--pulse-pre", type=int, default=None, help="pulse_pre if the run has no .conf")
    ap.add_argument("--polarity", choices=("positive", "negative"), default=None,
                    help="Pulse polarity of every channel (default: from the .conf)")
    ap.add_argument("--lowpass", type=float, default=None,
                    help="Low-pass filter (MHz, -3 dB) before measuring; 0 = off (default: setup [pulse])")
    ap.add_argument("--lowpass-kind", choices=("gauss", "butter"), default=None, help="Filter shape")
    ap.add_argument("--raw-timing", action="store_true", help="Pulse time from the raw samples even with the filter")
    ap.add_argument("--timing", choices=("fit", "cfd"), default=None,
                    help="Pulse time: fit = template fit of the rising edge, cfd = crossing between two samples "
                         "(default: setup [pulse] timing, normally fit)")
    args = ap.parse_args()

    if args.multi is not None:
        if args.file or args.out or args.files:
            sys.exit("ERROR: with --multi give every run after --multi; --out and --files are per run and not "
                     "allowed (each run gets its own runNNNNN/L0)")
        jobs = max(1, min(args.jobs, mc.max_parallel()))
        mc.run_multi(__file__, mc.select_runs(args.multi),
                     mc.without_options(sys.argv[1:], ("--multi", "--jobs"), with_value=("--jobs",)), jobs, "L0")
        return

    asked = args.file is None
    rf = mc.run_files(mc.ask_data_file(args.file), mc.number_list(args.files) if args.files else None)
    if args.start <= 1:
        mc.refuse_reduced(rf.first, "L0 step 1 (every waveform of the run; steps 2-4 from the kept work/ files are "
                                    "allowed: --keep-work --from 2)")
        mc.check_run_files(rf)
    out = mc.ask_out_folder(args.out, rf.out) if asked else mc.ask_out_folder(args.out or rf.out, None)
    start = time.monotonic()
    if args.start <= 1:
        mc.run_step(1, "pulses (extract_pulses.py)", extract_pulses.run, rf.first, out, args.setup, args.pulse_pre,
                    args.polarity, args.max_waveforms, args.lowpass, args.lowpass_kind, args.raw_timing,
                    args.timing, files=rf.files)
    if args.start <= 2:
        mc.run_step(2, "event matching (build_events.py)", build_events.run, out, args.setup)
    if args.start <= 3:
        mc.run_step(3, "the L0 file: track events, edge table, run information (l0_file.py)", l0_file.run, out,
                    args.setup)
    if args.start <= 4:
        mc.run_step(4, "quality plots and summary (l0_plots.py)", l0_plots.run, out, args.setup)
    work = os.path.join(out, mc.WORK_DIR)
    if not args.keep_work and os.path.isdir(work):
        size = sum(os.path.getsize(os.path.join(work, f)) for f in os.listdir(work)) / 2 ** 20
        shutil.rmtree(work)
        print(f"\nRemoved {work} ({size:.0f} MiB; --keep-work keeps it)")
    print(f"\nDone in {mc.clock(time.monotonic() - start)}. Results in {out}")
    print(f"Start with {os.path.join(out, 'l0_summary.txt')}; next: ../L1/run_l1.py {mc.run_folder_of(out) or out}")


if __name__ == "__main__":
    main()
