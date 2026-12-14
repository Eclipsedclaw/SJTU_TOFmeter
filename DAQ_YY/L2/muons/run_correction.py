#!/usr/bin/env python3
"""
run_correction.py  -  L2 muons, step 4: physical correction of the tracks: points beyond the paddle ends and speeds
faster than light, without forcing any track

A point beyond a paddle's end and a muon faster than light are both measurement errors: the timing at the two ends
of a paddle. This step writes down how the measurement works (correction_model.py), fits that model to the runs,
and gives each track the best estimate of its true points, path, zenith and 1/beta under two physical facts: the
muon crossed inside both paddles, and nothing is faster than light. No track is clipped or set by hand. It reads an
L2 muons folder (tracks.py: the tracks of one run or several; each run's L1 hits and calibration and its L0 edge
table, only read) and runs, in parallel:

  1 for each way of sharing a paddle's time error between its ends ("equal" / by pulse "height"), the fit of the
    measurement: each paddle's position resolution and true density, the cable constants (one per paddle, for the
    whole data set), the timing core and tail, and the distribution of 1/beta (correction_fit.run_split); then
    every clean track corrected four ways: priors unfolded from the data, the distribution-preserving map, and two
    fixed rules per paddle: ECP (edge cell projection: the 8 cm around each paddle end mapped onto the last 4 cm
    inside) and ESC (edge square correction: each end's +- 3 sigma window ranked into a square edge, the map built
    from all the paddle's two-end hits, L0's edge table); ECP and ESC take 1/beta over the moved points' path
  2 the same on Geant4 tracks with known truth (SJTU_TOFmeter slow_muon_tof, EXPACS, no concrete), blurred like
    the run with each split of the error and random cable constants: what each algorithm gets right and wrong
  3 corrected.root (every clean track, every algorithm), track_correction_summary.txt and plots/ (one per file)

Usage (normally step 4 of run_muons.py):
    python3 run_correction.py /data/data/jiancheng/DAQ_yy_data/raw/run00073/L2/muons
    python3 run_correction.py /data/data/jiancheng/DAQ_yy_data/raw/run00073      # the run's L2/muons
    python3 run_correction.py FOLDER --sim /data/data/jiancheng/SJTU_TOFmeter-work/output/slow_muon_tof/expacs_c60
    python3 run_correction.py FOLDER --no-sim                 # the data only
    python3 run_correction.py FOLDER --jobs 4                 # parallel processes (default 4, at most 90 % of the cores)
    python3 run_correction.py --multi 73-76                   # the combined L2 muons folder of these runs
Output: <L2 muons folder>/correction (see README.md); corrected.root's columns run (the run's line in runs.txt,
from 0) and row (the track's row in tracks.root) point back to the tracks.
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse  # noqa: E402
import concurrent.futures as cf_pool  # noqa: E402
import multiprocessing  # noqa: E402
import pickle  # noqa: E402
import subprocess  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

import correction_data as cd  # noqa: E402
import correction_fit as cf  # noqa: E402
import correction_model as cm  # noqa: E402
import correction_plots as cp  # noqa: E402
from correction_data import mc  # noqa: E402

CORRECTED_FILE = "corrected.root"
FITS_FILE = "fits.pkl"                     # everything fitted, for --replot (Python pickle of this code's objects)
SUMMARY_FILE = "track_correction_summary.txt"
DEFAULT_SEED = 20261130


def max_jobs():
    """90 % of the physical cores (CLAUDE.md rule 4), at least 1."""
    try:
        out = subprocess.run(["lscpu", "-p=Core,Socket"], capture_output=True, text=True, check=True).stdout
        cores = len({line for line in out.splitlines() if line and not line.startswith("#")})
    except (OSError, subprocess.CalledProcessError):
        cores = os.cpu_count() or 1
    return max(1, cores * 9 // 10)


def _stamp(t0, tag):
    def log(text):
        print(f"{time.monotonic() - t0:7.1f} s  {tag}{text}", flush=True)
    return log


def _data_job(ts, pads, split, t0):
    return cf.run_split(ts, pads, split, log=_stamp(t0, "run "))


def upgrade(ts, pads, r):
    """A result loaded from fits.pkl (--replot): the fixed-rule corrections ECP and ESC made again with this code
    (no fit needed), and the removed MPB (flat priors) dropped."""
    for gone in ("flat", "mpb"):
        r.est.pop(gone, None)
    r.est["ecp"] = cf.ecp_estimates(ts, pads.geom, r.fit)
    r.est["esc"] = cf.esc_estimates(ts, pads.geom, r.fit, cf.esc_maps(ts, pads))


def _sim_job(raw, pads, scales, truth, split, seed, t0):
    sts, spads = cd.blur_sim(raw, pads, scales, truth, seed)
    log = _stamp(t0, f"sim (truth {truth}) ")
    r = cf.run_split(sts, spads, split, log=log, profile=False)
    return sts, spads, r, cf.metrics(sts, r)


# =====================================================================
# outputs
# =====================================================================

def write_corrected(path, ts, pads, results, preferred):
    cols = {"run": getattr(ts, "run", np.zeros(len(ts), dtype=np.int64)), "row": ts.row, "event": ts.event,
            "paddle_top": ts.pid_t, "paddle_middle": ts.pid_m,
            "u_meas_top": ts.um_t, "u_meas_middle": ts.um_m, "tof_ns": ts.tof}
    any_r = results[preferred]
    m = any_r.est["measured"]
    cols.update({"s_meas": m["s"], "theta_meas": m["theta"], "inv_beta_meas_zero": m["kappa_zero"]})
    for split, r in results.items():
        cols[f"inv_beta_meas_{split}"] = r.est["measured"]["kappa"]
        for a in ("ecp", "esc", "unfolded", "map"):
            e = r.est[a]
            tag = f"{a}_{split}"
            cols.update({f"u_top_{tag}": e["u_top"], f"u_middle_{tag}": e["u_middle"], f"s_{tag}": e["s"],
                         f"theta_{tag}": e["theta"], f"inv_beta_{tag}": e["kappa"], f"beta_{tag}": e["beta"]})
            if a == "unfolded":
                cols.update({f"u_top_err_{tag}": e["u_top_sd"], f"u_middle_err_{tag}": e["u_middle_sd"],
                             f"s_err_{tag}": e["s_sd"], f"theta_err_{tag}": e["theta_sd"],
                             f"inv_beta_err_{tag}": e["kappa_sd"], f"p_slow_{tag}": e["p_slow"],
                             f"p_up_{tag}": e["p_up"]})
        z = r.est["unfolded_zero"]
        cols.update({f"inv_beta_unfolded_zero_{split}": z["kappa"], f"beta_unfolded_zero_{split}": z["beta"]})
    cols = {k: np.asarray(v, dtype=np.float64 if np.asarray(v).dtype.kind == "f" else np.int64) for k, v in cols.items()}
    mc.write_tree(path, "tracks", cols)
    pc = {"paddle": np.arange(len(pads), dtype=np.int64), "layer": pads.geom.layer.astype(np.int64),
          "sigma_u_l0": pads.sigma_l0, "offset_l0_quoted": pads.l0_offsets}
    for split, r in results.items():
        nan = np.full(len(pads), np.nan)
        b, c1, c2 = nan.copy(), nan.copy(), nan.copy()
        for p, pp in r.priors.items():
            b[p], c1[p], c2[p] = pp.b, pp.c[0], pp.c[1]
        pc.update({f"scale_{split}": r.scales, f"sigma_u_{split}": r.sigma_u_median, f"background_{split}": b,
                   f"density_tilt_{split}": c1, f"density_bump_{split}": c2, f"offset_{split}": r.fit.o,
                   f"offset_err_{split}": r.fit.o_err, f"offset_zero_{split}": r.fit0.o})
    mc.write_tree(path, "paddles", {k: np.asarray(v) for k, v in pc.items()}, update=True)
    sc = {}
    for split, r in results.items():
        sc.update({f"inv_beta_{split}": r.fit.grid, f"share_{split}": r.fit.g,
                   f"inv_beta_zero_{split}": r.fit0.grid, f"share_zero_{split}": r.fit0.g})
    mc.write_tree(path, "speed", sc, update=True)


def fit_info(r):
    f, f0 = r.fit, r.fit0
    return {"split": r.split, "loglik_positions": r.loglik_positions, "loglik_tof": f.loglik,
            "loglik_total": r.loglik_total, "time_zero_ns": f.common, "time_zero_interval_ns": list(f.common_err),
            "profile": f.profile, "starts": getattr(f, "starts", None), "timing_core_scale": f.lam.tolist(), "timing_core_scale_median": f.lam_median,
            "timing_tail_share": f.eps, "timing_tail_width": f.w, "kappa_bulk": f.kappa_bulk,
            "share_bulk": f.share(1.0, cm.BULK_MAX - 1e-9), "share_slow": f.share(cm.KAPPA_SLOW),
            "share_up": f.share(hi=0),
            "zero_offsets": {"loglik_tof": f0.loglik, "timing_core_scale_median": f0.lam_median, "timing_tail_share": f0.eps,
                             "kappa_bulk": f0.kappa_bulk, "share_bulk": f0.share(1.0, cm.BULK_MAX - 1e-9),
                             "share_up": f0.share(hi=0)}}


def fmt(x, nd=2, pct=False):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "-"
    return f"{100 * x:.{nd}f} %" if pct else f"{x:.{nd}f}"


def paddle_lines(paddle_res):
    """The per-paddle table of ECP and ESC on all the paddles' two-end hits (L0's edge table)."""
    L = ["== Per paddle: ECP and ESC on all its two-end hits (plots tdiff_ecp_<paddle>, tdiff_esc_<paddle>) ==",
         f"  {'paddle':7s} {'hits':>6s} {'L1 sigma':>9s} | beyond the box: {'measured':>8s} {'ECP':>7s} {'ESC':>7s} | "
         f"out of place near the ends: {'measured':>8s} {'ECP':>7s} {'ESC':>7s}"]
    for p in sorted({k[0] for k in paddle_res}):
        e, _, n0 = paddle_res[(p, "ecp")]
        beyond = [n0["beyond0"]] + [paddle_res[(p, a)][2]["beyond1"] for a in cp.PADDLE_ALGOS]
        square = [n0["square0"]] + [paddle_res[(p, a)][2]["square1"] for a in cp.PADDLE_ALGOS]
        L.append(f"  {e['name']:7s} {len(e['tdiff']):6d} {1000 * e['sigma']:6.0f} ps | {'':15s}" +
                 "".join(f"{100 * c:7.2f} %" for c in beyond) + f" | {'':27s}" +
                 "".join(f"{100 * c:7.1f} %" for c in square))
    L.append("  beyond the box: share of the hits outside L1's fitted box (lo..hi); out of place: the share of the hits")
    L.append(f"  near the ends ({cm.ESC_SIGMAS:g} sigma inside the end and outwards) that would have to move to give a "
             "square edge (~13 % for a Gaussian blur)")
    return L + [""]


def summary_text(run_name, l0, out, ts, pads, results, preferred, sims, sim_info, elapsed, paddle_res=None):
    L = []
    w = L.append
    w(f"Track correction (L2 muons) of {run_name}")
    w(f"Tracks     : {l0} (only read)")
    w(f"Output     : {out}")
    w(f"Made       : {mc.now_text()} in {mc.clock(elapsed)}")
    w("")
    w(f"Clean tracks corrected: {len(ts)} of {ts.n_all} tracks (one paddle per layer, both ends, no point more "
      f"than 3 sigma beyond an end)")
    w("Physics used: both crossing points inside their paddles; |1/beta| >= 1 (nothing faster than light; negative =")
    w("going up). Everything else is fitted from this run: resolutions, true densities, cable constants, timing.")
    w("")
    w("== The measurement model fitted to the run ==")
    for split, r in results.items():
        f = r.fit
        lo, hi = f.common_err
        w(f"-- time error {cm.SPLIT_TEXT[split]} ({split}) --")
        w(f"  log-likelihood: positions {r.loglik_positions:.1f} + time of flight {f.loglik:.1f} = {r.loglik_total:.1f}")
        w(f"  time zero (cable level middle - top): {1000 * f.common:+.1f} ps, 1-sigma interval "
          f"{'-' if lo is None else f'{1000 * lo:+.1f}'} .. {'-' if hi is None else f'{1000 * hi:+.1f}'} ps")
        if getattr(f, "starts", None):
            w("  starts of the free fit (start bulk 1/beta -> log-likelihood, time zero, fitted bulk): " +
              "; ".join(f"{s['bulk']:g} -> {s['loglik']:.1f}, {1000 * s['common_ns']:+.0f} ps, {s['kappa_bulk']:.3f}"
                        for s in f.starts))
        w(f"  timing: core {f.lam_median:.3f} x the hits' predicted time error (median of the paddles; "
          f"{f.lam.min():.2f}-{f.lam.max():.2f}), tail {100 * f.eps:.2f} % at {f.w:.1f} x the core")
        w(f"  speeds unfolded: bulk {100 * f.share(1.0, cm.BULK_MAX - 1e-9):.2f} % at 1/beta {f.kappa_bulk:.4f}, "
          f"{100 * f.share(cm.KAPPA_SLOW):.2f} % {cm.SLOW_TEXT}, {100 * f.share(hi=0):.2f} % going up")
        f0 = r.fit0
        w(f"  no cable constants: log-likelihood {f0.loglik - f.loglik:+.1f}, timing core {f0.lam_median:.3f}, tail "
          f"{100 * f0.eps:.2f} %, bulk {100 * f0.share(1.0, cm.BULK_MAX - 1e-9):.2f} % at 1/beta {f0.kappa_bulk:.4f}, "
          f"{100 * f0.share(hi=0):.2f} % up")
    w(f"The data prefer: {cm.SPLIT_TEXT[preferred]} (log-likelihood difference "
      f"{results[preferred].loglik_total - min(r.loglik_total for r in results.values()):.1f}; same number of "
      f"parameters)")
    w("")
    w("Per paddle (sigma_u = median position resolution, cm; b = share of points without position; o = cable constant, ps):")
    hdr = f"  {'paddle':8s} {'L1 sigma':>8s}"
    for split in results:
        hdr += f" | {split:>6s}: {'sigma_u':>7s} {'b %':>5s} {'o':>7s} {'+-':>4s}"
    hdr += " | L1 quoted o (beta = 1)"
    w(hdr)
    q = pads.l0_offsets - np.nanmean(pads.l0_offsets[pads.top])
    for p in range(len(pads)):
        line = f"  {pads.names[p]:8s} {pads.sigma_l0[p]:8.2f}"
        for split, r in results.items():
            pp = r.priors.get(p)
            line += (f" | {'':>6s}  {r.sigma_u_median[p]:7.2f} {100 * pp.b if pp else float('nan'):5.2f} "
                     f"{1000 * r.fit.o[p]:+7.1f} {1000 * r.fit.o_err[p]:4.1f}")
        line += f" | {1000 * q[p]:+7.1f}"
        w(line)
    w("")
    w("== The algorithms on the run ==")
    w(f"  ECP = edge cell projection: the points from {cm.ECP_BAND:g} cm inside to {cm.ECP_BAND:g} cm beyond each "
      f"paddle end mapped linearly onto the last {cm.ECP_BAND:g} cm inside (further out: to the end);")
    w(f"  ESC = edge square correction: at each end the points from {cm.ESC_SIGMAS:g} sigma (L1's edge width) inside "
      f"the end outwards keep their order")
    w(f"  and are spread evenly over the last {cm.ESC_SIGMAS:g} sigma inside (a square edge; the map from all the "
      "paddle's two-end hits, L0's edge table);")
    w("  both: 1/beta = time of flight over the moved points' path (the times are not touched)")
    w(f"  {'algorithm':32s} {'split':7s} {'beyond end':>10s} {'faster':>8s} {'going up':>8s} {'zenith':>7s} "
      f"{'path':>6s} {'1/beta':>7s}  (medians)")
    for split, r in results.items():
        met = cf.metrics(ts, r)
        for a in cf.ALGORITHMS:
            m = met[a]
            w(f"  {cf.ALGO_TEXT[a]:32s} {split:7s} {fmt(m['beyond'], 2, True):>10s} {fmt(m['faster'], 2, True):>8s} "
              f"{fmt(m['up'], 2, True):>8s} {m['theta_median']:7.2f} {m['s_median']:6.2f} {m['kappa_median']:7.3f}")
    w("  (as measured: 1/beta with that split's fitted cable constants; no constants: "
      f"{fmt(np.mean(np.abs(results[preferred].est['measured']['kappa_zero']) < 1), 1, True)} faster than light)")
    w("")
    if paddle_res:
        L.extend(paddle_lines(paddle_res))
    w("== Data tests ==")
    for layer in (0, 1):
        rows = cp.data_test(ts, results, layer)
        w(f"  tof - cable constants - path/c (ps) by the measured {pads.layer_names[layer]} point (cm):")
        edges = cp.TEST_EDGES
        w("    " + f"{'':22s}" + "".join(f"{f'{edges[i]:g}..{edges[i + 1]:g}':>10s}" for i in range(len(edges) - 1)) +
          "   chi2/ndf vs flat")
        for k, p in rows.items():
            chi2, ndf = cp.flatness(p)
            w("    " + f"{k:22s}" + "".join(f"{'-' if not np.isfinite(v) else f'{1000 * v:+.0f}':>10s}" for v in p[:, 0]) +
              (f"   {chi2:.0f}/{ndf}" if k != "shift_height" else "   (the model's shift)"))
    slopes = [("measured points", results[preferred].est["measured"]["s"] / cm.C_CM_PER_NS)]
    for split, r in results.items():
        slopes.append((f"corrected, {split}", r.tm_m_mean))
    w("  time of flight against path/c inside each paddle pair (slope = c/v; 1 for muons at c, never below for v <= c):")
    for name, x in slopes:
        s, e, *_ = cp.pair_slope(ts, x, ts.tof)
        w(f"    {name:22s} slope {s:.3f} +- {e:.3f}")
    w("")
    if sims:
        w("== Simulation: the algorithms against the truth ==")
        w(f"  Geant4 tracks: {sim_info['folder']} ({sim_info['files']} files, {sim_info['n_raw']} two-layer tracks of the "
          f"primary muon); blurred like the run (each paddle's fitted resolution, attenuation, gains, muon peak),")
        w(f"  random cable constants (sigma 80 ps, time zero -50 ps), seed {sim_info['seed']}; clean selection as the run.")
        for (truth, split), (sts, spads, r, met) in sims.items():
            f = r.fit
            w(f"-- truth: {cm.SPLIT_TEXT[truth]}; corrected with {cm.SPLIT_TEXT[split]} ({len(sts)} tracks) --")
            w(f"  cable constants: rms error {1000 * met['offsets_rms']:.1f} ps; time zero fitted {1000 * f.common:+.1f} "
              f"vs true {1000 * met['common_true']:+.1f} ps; timing core {f.lam_median:.3f}, tail {100 * f.eps:.2f} % at "
              f"{f.w:.2f} x the core (true: core 1, no tail)")
            w(f"  {'algorithm':32s} {'u rms':>6s} {'ends':>6s} {'out-bias':>8s} {'u EMD':>6s} {'cover':>6s} {'zen rms':>7s} "
              f"{'zen bias':>8s} {'zen EMD':>7s} {'s bias':>6s} {'1/b rms':>7s} {'1/b bias':>8s} {'1/b EMD':>7s} "
              f"{'cover':>6s} {'slow':>6s}")
            for a in cf.ALGORITHMS:
                m = met[a]
                w(f"  {cf.ALGO_TEXT[a]:32s} {m['u_rms']:6.2f} {m['u_rms_ends']:6.2f} {m['u_bias_ends']:+8.2f} "
                  f"{m['u_emd']:6.2f} {fmt(m.get('u_cover'), 0, True):>6s} {m['theta_rms']:7.2f} {m['theta_bias']:+8.2f} "
                  f"{m['theta_emd']:7.2f} {m['s_bias']:+6.2f} {m['kappa_rms']:7.3f} {m['kappa_bias']:+8.3f} "
                  f"{m['kappa_emd']:7.3f} {fmt(m.get('kappa_cover'), 0, True):>6s} {fmt(m['slow_share'], 2, True):>6s}")
            w(f"  {'truth':32s} {'':6s} {'':6s} {'':8s} {'':6s} {'':6s} {'':7s} {'':8s} {'':7s} {'':6s} {'':7s} {'':8s} "
              f"{'':7s} {'':6s} {fmt(met['measured']['slow_share_true'], 2, True):>6s}")
            for a in ("unfolded",):
                m = met[a]
                w(f"  slow muons ({cm.SLOW_TEXT}), {cf.ALGO_TEXT[a]}: {m['slow_true']} true, "
                  f"{m['slow_tagged']} tagged (posterior > 0.5), {m['slow_right']} of them right; sum of posteriors "
                  f"{m['slow_expected']:.1f}")
        w("  u rms / ends: rms of (estimate - truth) along the paddle, all and within 4 cm of an end (cm); out-bias: mean")
        w("  error near the ends, + = outwards; EMD: earth mover's distance of the corrected distribution to the truth's")
        w("  (cm, deg, 1/beta: how far the values must move on average to give the true distribution); cover: share of")
        w("  tracks whose truth lies within the posterior's +-1 sd (68 % for Gaussian errors); slow: share of the")
        w(f"  estimates at 1/beta >= {cm.TAIL_GRID[0]:g} (the slow tail), against the truth's share above 1/beta = "
          f"{cm.KAPPA_SLOW_TRUE:g}.")
    return "\n".join(L) + "\n"


def run_fits(ts, pads, args, jobs, t0, log):
    """The run's two splits in parallel, then the simulation's four cases (truth split x fitted split)."""
    results, sims, sim_info = {}, {}, {}
    ctx = multiprocessing.get_context("fork")
    with cf_pool.ProcessPoolExecutor(max_workers=jobs, mp_context=ctx) as pool:
        futs = {pool.submit(_data_job, ts, pads, split, t0): split for split in cm.SPLITS}
        raw = None
        if not args.no_sim:
            raw = cd.read_geant4(args.sim)
            if args.first > 0:
                raw = {k: (v[:args.first] if isinstance(v, np.ndarray) else v) for k, v in raw.items()}
            sim_info = {"folder": args.sim, "files": raw["files"], "n_raw": len(raw["ke"]), "seed": args.seed}
            log(f"Geant4: {len(raw['ke'])} two-layer tracks from {raw['files']} files")
        for fut in cf_pool.as_completed(futs):
            results[futs[fut]] = fut.result()
        if raw is not None:
            sfuts = {}
            for truth in cm.SPLITS:
                for split in cm.SPLITS:
                    sfuts[pool.submit(_sim_job, raw, pads, results[truth].scales, truth, split, args.seed, t0)] = \
                        (truth, split)
            for fut in cf_pool.as_completed(sfuts):
                sims[sfuts[fut]] = fut.result()
    return {s: results[s] for s in cm.SPLITS}, {k: sims[k] for k in sorted(sims)}, sim_info


# =====================================================================
# main
# =====================================================================

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", nargs="?", default=None,
                    help="The L2 muons folder (with tracks.root), or a run (its runNNNNN/L2/muons)")
    ap.add_argument("--multi", nargs="*", default=None, metavar="RUN",
                    help=mc.MULTI_HELP + " (their combined L2 muons folder)")
    ap.add_argument("--out", default=None, help="Output folder (default: <L2 muons folder>/correction)")
    ap.add_argument("--sim", default=cd.DEFAULT_SIM, help="Geant4 slow_muon_tof folder for the test with truth")
    ap.add_argument("--no-sim", action="store_true", help="Only the data, no test on the simulation")
    ap.add_argument("--jobs", type=int, default=4, help="Parallel processes (each one thread)")
    ap.add_argument("--seed", type=int, default=DEFAULT_SEED, help="Seed of the simulation's blurring")
    ap.add_argument("--first", type=int, default=0, metavar="N",
                    help="A quick test: only the first N clean tracks and N simulated tracks")
    ap.add_argument("--replot", action="store_true",
                    help=f"No fits: remake corrected.root, the summary and the plots from the folder's {FITS_FILE}")
    args = ap.parse_args()
    if args.multi is not None:
        runs = mc.select_runs(([args.folder] if args.folder else []) + args.multi, need="L1")
        folder = cd.muons_folder(mc.combined_out(runs, "L2/muons") if len(runs) > 1 else runs[0])
    elif args.folder:
        folder = cd.muons_folder(args.folder)
    else:
        sys.exit("ERROR: give the L2 muons folder (or the runs with --multi)")
    run(folder, args.out, args.sim, args.no_sim, args.jobs, args.seed, args.first, args.replot)


def run(folder, out=None, sim=cd.DEFAULT_SIM, no_sim=False, jobs=4, seed=DEFAULT_SEED, first=0, replot=False):
    """Step 4 of L2 muons for one L2 muons folder; returns the path of corrected.root."""
    import types
    args = types.SimpleNamespace(sim=sim, no_sim=no_sim, jobs=jobs, seed=seed, first=first, replot=replot)
    jobs = max(1, min(jobs, max_jobs()))
    tinfo = mc.read_info(os.path.join(folder, mc.TRACKS_FILE))
    run_name = tinfo.get("run", os.path.basename(folder))
    l0s = [mc.current_path(p) for p in tinfo["l0_folders"]]
    out = os.path.realpath(os.path.expanduser(out)) if out else os.path.join(folder, cd.KIND)
    cd.layer_names(mc.setup_of(folder))      # stops here for a setup without exactly two layers (no empty folders)
    os.makedirs(os.path.join(out, "plots"), exist_ok=True)
    t0 = time.monotonic()
    log = _stamp(t0, "")
    log(f"Tracks    : {folder}\n          Output    : {out}\n          Processes : {jobs}")
    ts, pads, setup, calib = cd.read_runs(folder)
    if args.first > 0:
        ts = ts.subset(np.arange(len(ts)) < args.first)
    log(f"{len(ts)} clean tracks of {ts.n_all}" + (" (quick test: --first)" if args.first > 0 else ""))
    fits_path = os.path.join(out, FITS_FILE)
    if args.replot:
        with open(fits_path, "rb") as f:
            saved = pickle.load(f)
        ts, results, sims, sim_info = saved["tracks"], saved["results"], saved["sims"], saved["sim_info"]
        log(f"Replot from {fits_path} (fitted {saved['made']})")
        for r in results.values():
            upgrade(ts, pads, r)
        for key, (sts, spads, sr, _) in sims.items():
            if not getattr(spads, "esc_maps", None):            # saved before ESC: its maps as blur_sim makes them
                spads.esc_maps = cd.sim_esc_maps(sts, spads, results[key[0]].scales, key[0],
                                                 sim_info.get("seed", args.seed))
            upgrade(sts, spads, sr)
            sims[key] = (sts, spads, sr, cf.metrics(sts, sr))
    else:
        results, sims, sim_info = run_fits(ts, pads, args, jobs, t0, log)
        with open(fits_path, "wb") as f:
            pickle.dump({"tracks": ts, "results": results, "sims": sims, "sim_info": sim_info, "made": mc.now_text()}, f,
                        protocol=pickle.HIGHEST_PROTOCOL)
    preferred = max(results, key=lambda s: results[s].loglik_total)
    log(f"fits done; the data prefer {cm.SPLIT_TEXT[preferred]}")
    path = os.path.join(out, CORRECTED_FILE)
    write_corrected(path, ts, pads, results, preferred)
    info = {"run": run_name, "tracks_folder": folder, "l0_folder": l0s[0] if len(l0s) == 1 else l0s,
            "setup": {"name": setup.name, "path": setup.path},
            "n_tracks": len(ts), "n_l0_tracks": ts.n_all, "preferred_split": preferred,
            "kappa_slow": cm.KAPPA_SLOW, "fits": {s: fit_info(r) for s, r in results.items()},
            "sim": sim_info, "sim_metrics": {f"{t}_{s}": v[3] for (t, s), v in sims.items()},
            "made": mc.now_text()}
    mc.write_info(path, info)
    foot = f"{run_name}  ·  setup {setup.name}  ·  track correction (L2 muons)"
    r = results[preferred]
    for layer in (0, 1):
        cp.plot_positions(out, foot, ts, pads, r, layer)
        cp.plot_position_fits(out, foot, ts, pads, r, layer)
        cp.plot_tof_vs_position(out, foot, ts, pads, results, layer)
    cp.plot_speed(out, foot, ts, r)
    cp.plot_speed_unfolded(out, foot, results)
    cp.plot_simple(out, foot, r, "theta", np.arange(0, 70.01, 1.0), "zenith (deg)",
                   "Zenith of the clean tracks: as measured and corrected", "zenith", unit="°")
    cp.plot_simple(out, foot, r, "s", np.arange(29.5, 50.01, 0.25), "path between the two crossing points (cm)",
                   "Path between the layers: as measured and corrected", "path", unit=" cm")
    cp.plot_tof_vs_path(out, foot, ts, results)
    cp.plot_time_offsets(out, foot, pads, results)
    cp.plot_time_zero_profile(out, foot, results)
    cp.plot_resolution(out, foot, ts, pads, results)
    if sims:
        sts, spads, sr, _ = sims[(preferred, preferred)]
        sfoot = f"Geant4 {os.path.basename(args.sim.rstrip('/'))} blurred like {run_name}  ·  track correction (L2 muons)"
        cp.plot_sim_position(out, sfoot, sts, sr, "error")
        cp.plot_sim_position(out, sfoot, sts, sr, "bias")
        cp.plot_sim_positions(out, sfoot, sts, sr)
        cp.plot_simple(out, sfoot, sr, "theta", np.arange(0, 70.01, 1.0), "zenith (deg)",
                       "Simulation: zenith as measured and corrected, against the truth", "sim_zenith",
                       truth=sts.truth["theta"], unit="°")
        cp.plot_speed(out, sfoot, sts, sr, name="sim_speed", truth=sts.truth["kappa"])
        cp.plot_sim_offsets(out, sfoot, pads, {k: (v[0], v[2]) for k, v in sims.items()})
    paddle_res = {}                             # each paddle's edge hits (L0's edge table) through ECP and ESC
    for p in sorted(pads.l0_edges or {}):
        for algo in cp.PADDLE_ALGOS:
            paddle_res[(p, algo)] = cp.paddle_correction(pads, p, algo)
            cp.plot_paddle_correction(out, foot, pads, p, algo, mc.short_run(run_name) if len(l0s) == 1 else run_name,
                                      res=paddle_res[(p, algo)])
    log(f"per-paddle plots: {len(paddle_res)}")
    text = summary_text(run_name, folder, out, ts, pads, results, preferred, sims, sim_info, time.monotonic() - t0,
                        paddle_res)
    with open(os.path.join(out, SUMMARY_FILE), "w", encoding="utf-8") as f:
        f.write(text)
    print(text)
    log(f"Saved {path}, {SUMMARY_FILE} and {len(os.listdir(os.path.join(out, 'plots')))} plots")
    return path


if __name__ == "__main__":
    main()
