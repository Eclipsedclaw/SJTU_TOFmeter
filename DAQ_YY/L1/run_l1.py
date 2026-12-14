#!/usr/bin/env python3
"""
run_l1.py  -  L1 of the paddle muon analysis: the paddles' calibration and the physical hits

Runs the L1 steps one after the other on one run that has its L0 (../L0/run_l0.py):
    1 calibrate.py   the paddles' constants from the run's own muons: signal speed, tA - tB offset and
                     time resolution (box fit of the edges of every two-end hit), attenuation, gain ratio,
                     muon peak of every paddle and channel, thresholds in muon peaks, layer times (only
                     quoted), neighbouring paddles' delays -> calibration.json, calibration_summary.txt
    2 hits.py        every hit of the track events as a physical hit, as measured (position along the
                     paddle and in the setup, crossing time, signal in ADC and in muon peaks, with their
                     errors) and every track event tagged (single, adjacent, multi, partial, one_layer)
                     -> l1.root, hits_summary.txt
    3 l1_plots.py    paddle plots (time resolution, muon peak), light sharing of all paddles, resolutions,
                     neighbour check, event tags, heat maps -> plots/, l1_summary.txt
Output in the run's L1 folder: runNNNNN/L1 (runNNNNN_analysis/L1 beside a run folder that cannot be written).
L1 corrects nothing: what to do with hits beyond a paddle's end or times faster than light is L2's
(../L2/muons). Every run is calibrated by its own muons, so drifts between runs show.

Usage:
    python3 run_l1.py                          # asks for the run
    python3 run_l1.py /path/run00073           # run00073/L0 -> run00073/L1
    python3 run_l1.py 76 --calibration /data/data/jiancheng/DAQ_yy_data/raw/run00075/L1/calibration.json
                                               # a short run with a long run's constants (skips step 1)
    python3 run_l1.py --multi 73-76 78-90 --jobs 4
          # every run on its own (4 at a time, each run's messages in its L1.log), then a table of every
          # paddle's constants run by run: <data>/combined/run00073-00090_16runs/L1/constants_by_run.txt
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "common"))
import muon_common as mc  # noqa: E402
import calibrate  # noqa: E402
import hits  # noqa: E402
import l1_plots  # noqa: E402

TABLE = [   # (column title, calibration.json key in paddles, key of its error or None, scale, format)
    ("v cm/ns", "v_eff_cm_per_ns", "v_eff_err_cm_per_ns", 1.0, "{:.2f}"),
    ("offset ns", "tdiff_offset_ns", "tdiff_offset_err_ns", 1.0, "{:+.3f}"),
    ("sigma ps", "tdiff_sigma_ns", "tdiff_sigma_err_ns", mc.PS_PER_NS, "{:.0f}"),
    ("pos cm", "position_sigma_cm", None, 1.0, "{:.2f}"),
    ("lambda cm", "attenuation_cm", "attenuation_err_cm", 1.0, "{:.0f}"),
    ("gA/gB", "gain_ratio_A_over_B", None, 1.0, "{:.3f}"),
    ("MIP ADC", "mip_adc", "mip_err_adc", 1.0, "{:.0f}"),
]


def constants_table(runs, out):
    """Every paddle's constants run by run (each run's own calibration.json): one block per constant, a row per
    paddle, a column per run, then the spread over the runs (rms of the runs' values; for sigma and offset also
    against the fits' own errors)."""
    calibs = []
    for r in runs:
        path = os.path.join(mc.l1_of(r), mc.CALIB_FILE)
        calibs.append(mc.read_json(path) if os.path.isfile(path) else None)
    names = [f"run{mc.run_number(r):05d}" if mc.run_number(r) is not None else os.path.basename(r) for r in runs]
    setup = mc.setup_of(mc.l0_of(runs[0]))
    lines = [f"L1 constants run by run: {mc.combined_name(runs)}", ""]
    for r, cal in zip(runs, calibs):
        if cal is None:
            lines.append(f"  {r}: no calibration.json (L1 not done)")
    for title, key, err_key, scale, fmt in TABLE:
        lines.append(f"{title} (calibration.json paddles.{key})")
        head = f"  {'paddle':<8}" + "".join(f"{n[-5:]:>9}" for n in names) + f"{'mean':>10}{'rms':>9}{'rms/err':>9}"
        lines.append(head)
        lines.append("  " + "-" * (len(head) - 2))

        def get(c, k, p):
            v = c["paddles"].get(p.name, {}).get(k) if c and k else None
            return float(v) * scale if v is not None else np.nan

        for p in setup.paddles:
            vals = np.array([get(c, key, p) for c in calibs])
            errs = np.array([get(c, err_key, p) for c in calibs])
            ok = np.isfinite(vals)
            mean = float(np.mean(vals[ok])) if ok.any() else np.nan
            rms = float(np.std(vals[ok], ddof=1)) if ok.sum() > 1 else np.nan
            typical = float(np.sqrt(np.nanmean(errs[ok] ** 2))) if ok.sum() > 1 and np.isfinite(errs[ok]).any() \
                else np.nan
            ratio = rms / typical if np.isfinite(rms) and np.isfinite(typical) and typical > 0 else np.nan
            cells = "".join(f"{fmt.format(v) if np.isfinite(v) else '-':>9}" for v in vals)
            mean_t = fmt.format(mean) if np.isfinite(mean) else "-"
            rms_t = fmt.format(rms).lstrip("+") if np.isfinite(rms) else "-"
            ratio_t = f"{ratio:.2f}" if np.isfinite(ratio) else "-"
            lines.append(f"  {p.name:<8}{cells}{mean_t:>10}{rms_t:>9}{ratio_t:>9}")
        lines.append("")
    lines.append("rms = spread of the runs' values; rms/err = that spread over the fits' typical error: about 1 if the")
    lines.append("constant stayed the same and only the statistics vary, well above 1 if it changed between runs.")
    mc.make_output_folder(out)
    path = os.path.join(out, "constants_by_run.txt")
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"Saved {path}")
    return path


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", nargs="?", default=None,
                    help="The run: its folder, a file of it or its L0 folder (asked for if left out)")
    ap.add_argument("--multi", nargs="*", default=None, metavar="RUN",
                    help=mc.MULTI_HELP.replace("as one dataset", "each on its own, then a run-by-run table"))
    ap.add_argument("--jobs", type=int, default=1,
                    help="With --multi: runs at the same time (one core each; default 1; at most 90 %% of the "
                         "cores); with more than one, each run's messages go to its L1.log")
    ap.add_argument("--out", default=None,
                    help="L1 folder (default: the run's, runNNNNN/L1); with --multi: the folder of the table")
    ap.add_argument("--setup", default=None, help="Setup file (default: the one L0 used)")
    ap.add_argument("--calibration", default=None,
                    help="Use this calibration.json (e.g. from a longer run) instead of calibrating this run")
    ap.add_argument("--from", dest="start", type=int, default=1, choices=range(1, 4),
                    help="First step to run (default 1); the earlier steps' files must be in the L1 folder")
    args = ap.parse_args()

    if args.multi is not None:
        if args.run:
            sys.exit("ERROR: with --multi give every run after --multi")
        runs = mc.select_runs(args.multi, need="L0")
        jobs = max(1, min(args.jobs, mc.max_parallel()))
        try:
            mc.run_multi(__file__, runs, mc.without_options(sys.argv[1:], ("--multi", "--jobs", "--out"),
                                                            with_value=("--jobs", "--out")), jobs, "L1")
        finally:
            done = [r for r in runs if mc.done(r, "L1")]
            if len(done) > 1:
                constants_table(done, mc.combined_out(done, "L1", args.out))
        return

    l0 = mc.ask_analysis_folder(mc.l0_of(args.run) if args.run else None, mc.L0_FILE, "../L0/run_l0.py")
    out = os.path.realpath(os.path.expanduser(args.out)) if args.out else mc.level_of(l0, "L1")
    mc.make_output_folder(out)
    start = time.monotonic()
    if args.start <= 1:
        if args.calibration:
            print(f"\n==== step 1: calibration skipped: using {args.calibration}")
        else:
            mc.run_step(1, "the paddles' calibration (calibrate.py)", calibrate.run, out, l0, args.setup)
    if args.start <= 2:
        mc.run_step(2, "physical hits and event tags (hits.py)", hits.run, out, l0, args.setup, args.calibration)
    if args.start <= 3:
        mc.run_step(3, "paddle plots and summary (l1_plots.py)", l1_plots.run, out, l0, args.setup)
    print(f"\nDone in {mc.clock(time.monotonic() - start)}. Results in {out}")
    print(f"Start with {os.path.join(out, 'l1_summary.txt')}; next: ../L2/muons/run_muons.py "
          f"{mc.run_folder_of(out) or out}")


if __name__ == "__main__":
    main()
