#!/usr/bin/env python3
"""
tracks.py  -  L2 muons, step 1: the muon tracks

Reconstructs a straight muon track for every track event with two-end hits in two
layers or more, from L1's physical hits (each run with its own calibration): the
point in each layer, the track's zenith and azimuth angles, its path length, time
of flight and speed. Also predicts, with a toy cosmic-muon simulation of the
setup's geometry, the rates and angle distributions expected for fully efficient
paddles. One run or several (--multi in run_muons.py): several runs are added up
one run at a time (track_sums.py), so the memory does not grow with the runs.

Usage (normally through run_muons.py):
    python3 tracks.py /path/run00073                 # output run00073/L2/muons
    python3 tracks.py --multi 73-76 --out FOLDER

Method (cm, ns, degrees; u = position along a paddle from its centre, positive
towards its A end):
    hit point    L1's measured position u_meas (setup [tracks] points = "measured", the
                 default: the resolution as its error) or the best estimate inside the
                 paddle ("inside": the mean of the measurement's Gaussian cut to the
                 paddle, the muon did cross inside; that cut Gaussian's spread as its
                 error); both are kept: u_meas and u_inside; u is the one used. Across
                 the paddle the point is its centre line (width / sqrt 12), in height its
                 centre plane.
    crossing     L1's crossing time t = (tA + tB) / 2 - L / (2 v)
    one layer    several two-end hits in neighbouring paddles (within 5 ns) are merged
                 into one point weighted by sqrt(hA hB) (flag ADJACENT); hits in paddles
                 that are not neighbours: the biggest group is used (flag AMBIGUOUS)
    track        straight lines x(z) and y(z) through the points, weighted by 1 / sigma^2
                 (two layers: the line through both points)
    angles       zenith theta from the vertical; azimuth phi of the direction the muon came
                 from, counted from +x towards +y
    speed        time of flight between the highest and the lowest layer, path s = height
                 difference x sqrt(1 + slope_x^2 + slope_y^2), beta = s / (c x tof), as
                 measured: no layer time offsets are applied (the paddles' cable delays are
                 unknown; setting them from beta = 1 would force the result). With a 30 cm
                 lever arm the time resolution makes many tracks look faster than light;
                 the correction step (run_correction.py) unfolds that.
    expected     toy muons, I(theta) = I0 cos^n(theta) (setup [flux]), through the paddles;
                 rates for 100 % efficient paddles, and their angles reconstructed like the
                 data (see muon_common.toy_cosmics); several runs: the runs' calibrations
                 averaged (weighted by their hits) for the toy's resolutions

Outputs (in the L2 muons folder):
    track_sums.npz       the tracks added up (track_sums.py): fine histograms, counters, 2000 random
                         tracks for the 3D plot, and the info record; muon_plots.py reads it
    tracks.root          one run only: tree 'tracks' (one entry per reconstructed muon), tree 'points'
                         (every two-end hit of the tracks' layers, each at its own paddle; used = 1 if
                         it went into the track's point), tree 'toy' (the toy muons that cross two
                         layers, with weights in Hz), and 'info'
    toy.root             several runs: the tree 'toy'. Several runs have no joined tracks.root (its
                         size grew with every run): each run's tracks are in its own
                         runNNNNN/L2/muons/partial_tracks.npz (made when missing or out of date, also
                         by a one-run analysis) and are added up one run at a time
    mean_calibration.json   the calibration the toy and the plots use for reference values
    tracks_summary.txt   tracks, angles, speed, measured against expected rates
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import math
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, os.pardir, "common"))
import muon_common as mc  # noqa: E402
import tracking  # noqa: E402
import track_sums as ts  # noqa: E402

KIND = "muons"
MEAN_CALIB = "mean_calibration.json"
AVERAGED = ("v_eff_cm_per_ns", "tdiff_offset_ns", "tdiff_sigma_ns", "position_sigma_cm", "mean_time_sigma_ns",
            "mip_adc", "mip_width_adc", "attenuation_cm", "log_ratio_offset", "gain_ratio_A_over_B")


def share_poor(calibs):
    """Several runs: a paddle with poor timing (L1) in any of them is poor in all of them, so the data leave out the
    same paddles as the toy, A_eff and the simulation (mean calibration); a short run may not measure it at all."""
    poor = {}
    for c in calibs:
        for n, p in c["paddles"].items():
            if (p or {}).get("timing_poor"):
                poor.setdefault(n, p.get("timing_note", ""))
    for c in calibs:
        for n, note in poor.items():
            p = c["paddles"].setdefault(n, {})
            if not p.get("timing_poor"):
                p.update(timing_poor=True, timing_note=note)


def mean_calibration(calibs):
    """One calibration for several runs: every paddle's constants averaged over the runs, weighted by the run's
    two-end hits of that paddle (one run: its own calibration)."""
    if len(calibs) == 1:
        return calibs[0]
    out = {"info": {"runs": [c.get("info", {}).get("run") for c in calibs],
                    "what": "every paddle's constants averaged over the runs, weighted by their two-end hits"},
           "paddles": {}, "channels": {}}
    names = list(calibs[0]["paddles"])
    for name in names:
        rows = [c["paddles"].get(name, {}) for c in calibs]
        w = np.array([float(r.get("n_hits", 0) or 0) for r in rows])
        merged = dict(rows[0])
        for key in AVERAGED:
            vals = np.array([float(r[key]) if r.get(key) is not None else np.nan for r in rows])
            ok = np.isfinite(vals) & (w > 0)
            merged[key] = float(np.average(vals[ok], weights=w[ok])) if ok.any() else rows[0].get(key)
        merged["n_hits"] = int(w.sum())
        merged["timing_poor"] = any(r.get("timing_poor") for r in rows)           # poor in any run: poor
        merged["timing_note"] = next((r.get("timing_note") for r in rows if r.get("timing_poor")), "")
        out["paddles"][name] = merged
    for chid in calibs[0].get("channels", {}):
        rows = [c.get("channels", {}).get(chid, {}) for c in calibs]
        vals = np.array([float(r["mip_adc"]) if r.get("mip_adc") else np.nan for r in rows])
        merged = dict(rows[0])
        if np.isfinite(vals).any():
            merged["mip_adc"] = float(np.nanmean(vals))
        out["channels"][chid] = merged
    return out


def weighted_mean(v, w=None):
    """Mean and its error (weights = toy weights; None = data, plain mean)."""
    v = np.asarray(v, dtype=np.float64)
    if w is None:
        return (float(v.mean()), float(v.std(ddof=1) / math.sqrt(len(v)))) if len(v) > 1 else (float("nan"),) * 2
    m = float(np.average(v, weights=w))
    return m, 0.0


def map_check(S, toy, setup):
    """Is the channel map (which paddle is where, which end is A) consistent with the tracks?

    Where a muon crosses a layer along its paddles depends on the paddle it crosses
    in another layer (it came down at an angle, from near above that paddle). For
    each layer L and each other layer M with two paddles or more, the mean position
    along L's paddles is taken for the tracks through each paddle of M, in the data
    and in the toy, and the data means are fitted as a + b x the toy means. With a
    right map b is about +1; b about -1 says that the direction along L's paddles
    (their A ends) or the order of M's paddles is the other way round. The position
    along L's paddles is taken from the timing and, independently, from the light
    sharing ln(hA / hB). a is the shift of the whole layer against the toy."""
    rows = []
    if toy is None:
        return rows
    for L in setup.layers:
        axes = {p.axis for p in L.paddles}
        if len(axes) != 1:
            continue
        axis = axes.pop()
        coord = f"{axis}_{L.name}"
        for M in setup.layers:
            if M is L or len(M.paddles) < 2 or {q.axis for q in M.paddles} == {axis}:   # parallel: M's order is not along L
                continue
            for method in ("timing", "light"):   # light: position from ln(hA / hB), centre + a_sign x u_amp
                d_m, d_e, t_m, names = [], [], [], []
                for q in M.paddles:
                    k, m, e = S.map_rows(L.name, M.name, method, q.name)    # tracks without ADJACENT
                    tsel = (toy[f"paddle_{M.name}"] == q.index) & (toy[f"paddle_{L.name}"] >= 0)   # toy muons that cross L
                    if k < 5 or not tsel.any():
                        continue
                    tm, _ = weighted_mean(toy[coord][tsel], toy["weight_hz"][tsel])
                    d_m.append(m), d_e.append(e), t_m.append(tm), names.append((q.name, int(k)))
                if len(d_m) < 2:
                    continue
                d_m, d_e, t_m = np.array(d_m), np.array(d_e), np.array(t_m)
                w = 1.0 / np.maximum(d_e, 1e-6) ** 2
                tbar = np.sum(w * t_m) / w.sum()
                dbar = np.sum(w * d_m) / w.sum()
                sxx = np.sum(w * (t_m - tbar) ** 2)
                if sxx <= 0:
                    continue
                b = float(np.sum(w * (t_m - tbar) * (d_m - dbar)) / sxx)
                b_err = float(1.0 / math.sqrt(sxx))
                shift = float(dbar - tbar)
                shift_err = float(1.0 / math.sqrt(w.sum()))
                plus, zero, minus = (abs(b - s) > 2 * b_err for s in (1.0, 0.0, -1.0))   # excluded at 2 sigma
                check = (f"check the A/B cables of the {L.name} paddles, the order of the {M.name} paddles and "
                         f"their positions in the setup file")
                if not plus:
                    verdict = "as expected" if minus else "not decided yet (more tracks needed)"
                elif not minus and zero:
                    verdict = f"REVERSED (slope -1; +1 excluded at {abs(b - 1) / b_err:.1f} sigma): {check}"
                elif not zero:
                    verdict = (f"+1 excluded at {abs(b - 1) / b_err:.1f} sigma, slope near 0"
                               f"{' or -1' if not minus else ''}: the {L.name} positions do not follow the "
                               f"{M.name} paddles; {check}")
                else:
                    verdict = f"neither +1 nor -1 (slope {b:.2f}): check the geometry in the setup file"
                rows.append({"layer": L.name, "axis": axis, "by_layer": M.name, "method": method,
                             "paddles": [{"name": n, "tracks": k, "data_cm": float(dm), "data_err_cm": float(de),
                                          "toy_cm": float(tm)} for (n, k), dm, de, tm in zip(names, d_m, d_e, t_m)],
                             "slope": b, "slope_err": b_err, "shift_cm": shift, "shift_err_cm": shift_err,
                             "verdict": verdict})
    return rows


def run(out, runs, setup_path=None, toy_muons=None, calib_paths=None, remake=False):
    """Step 1 of L2 muons for the runs (their run folders, or L1 folders); returns the path of track_sums.npz.
    One run: also its tracks.root (tracks, points, toy) as before. Several runs: no joined tracks.root; each run's
    tracks go into its partial (track_sums.py) and are added up one run at a time (toy in toy.root)."""
    l1s = [mc.l1_of(r) for r in runs]
    l0s = [mc.l0_of(r) for r in runs]
    setup = mc.setup_of(l0s[0], setup_path)
    nl = len(setup.layers)
    names = [layer.name for layer in setup.layers]
    label = mc.combined_name(runs) if len(runs) > 1 else os.path.basename(mc.run_folder_of(runs[0]) or runs[0])
    single = len(runs) == 1
    mc.make_output_folder(out)

    lines = []

    def report(text=""):
        print(text)
        lines.append(text)

    # the calibrations first (small files): poor timing in any run = poor in all, and the mean calibration
    if calib_paths is None:
        calib_paths = []
        for l1 in l1s:
            calib_paths.append(mc.calibration_of(l1, mc.read_info(mc.need_file(l1, mc.L1_FILE,
                                                                               "../../L1/run_l1.py"))))
    mean = ts.MeanCalibration(AVERAGED)
    for p in calib_paths:
        mean.add(mc.read_json(p))
    poor_names = mean.poor_names()
    calib = mean.result()
    mc.write_json(os.path.join(out, MEAN_CALIB), calib)

    S = ts.Sums(setup, poor_names)
    metas = []
    tracks_path = os.path.join(out, mc.TRACKS_FILE)
    if single:      # one run: tracks.root as before, and its partial for later combinations
        info0 = mc.read_info(mc.need_file(l0s[0], mc.L0_FILE, "../../L0/run_l0.py"))
        if info0.get("setup", {}).get("name") != setup.name and setup_path is None:
            sys.exit(f"ERROR: {l0s[0]} was analysed with setup {info0.get('setup', {}).get('name')}")
        own = mc.read_json(calib_paths[0])
        cols, pts = tracking.run_tracks(l1s[0], setup, own, 0)
        mc.write_tree(tracks_path, "tracks", cols)
        mc.write_tree(tracks_path, "points", pts, update=True)
        key, cal = ts.partial_key(runs[0], setup)
        if os.path.realpath(cal) == os.path.realpath(calib_paths[0]) and setup_path is None:
            _, meta = ts.save_partial(runs[0], setup, cols, pts, info0, cal, key)
        else:          # another calibration or setup than the run's own: no partial (it would not match its key)
            meta = {"run": os.path.realpath(runs[0]), "name": label, "number": mc.run_number(runs[0]),
                    "span_s": float(info0["span_ns"]) * 1e-9, "calibration": calib_paths[0],
                    "n_tracks": int(len(cols["event"])),
                    "ab": {p.name: int(info0.get("paddles", {}).get(p.name, {}).get("AB", 0)) for p in setup.paddles}}
        cols["hilo"] = ts.hilo_mask(cols, pts, setup)
        S.add(cols, meta["number"])
        metas.append(meta)
        del cols, pts
    else:           # several runs: one at a time from their partials
        if setup_path is not None:
            sys.exit("ERROR: --setup with several runs: the partials are made with each run's own setup file")
        bar = mc.Progress("Runs (partials, sums)", len(runs))
        made = 0
        for r, cp in zip(runs, calib_paths):
            path, meta, new, cal = ts.ensure_partial(r, setup, remake)
            if meta.get("setup") != setup.name:
                sys.exit(f"ERROR: {r} was analysed with setup {meta.get('setup')}, the first run with {setup.name}: "
                         "give runs of one setup")
            if os.path.realpath(cal) != os.path.realpath(cp):
                sys.exit(f"ERROR: {r}: calibration {cp} given, its partial uses {cal}")
            made += new
            S.add(ts.load_partial(path, setup), meta["number"])
            metas.append(meta)
            bar.update(1, meta["name"] + (" (partial made)" if new else ""))
        bar.close()
        print(f"Partials ({ts.PARTIAL} in each run's L2/muons): {made} made, {len(runs) - made} up to date")
    spans = [m["span_s"] for m in metas]
    span_s = float(sum(spans))
    n = S.n

    report(f"L2 muons folder : {out}")
    report(f"Runs            : {label}, {span_s:.3f} s")
    for r, l1, cp, sp in zip(runs, l1s, calib_paths, spans):
        report(f"  {os.path.basename(mc.run_folder_of(r) or r):<26}{sp:>10.1f} s   L1 {l1}"
               + ("" if os.path.dirname(cp) == l1 else f"  (calibration {cp})"))
    report(f"Setup           : {setup.name}")
    report(f"Track points    : {setup.tracks['points']} (setup [tracks] points: \"measured\" = from tA - tB as it is, "
           f"\"inside\" = the best estimate inside the paddle)")
    if not single:
        report(f"Several runs    : added up one run at a time ({ts.PARTIAL} per run); medians and percentiles from "
               f"fine histograms (to within a bin: 0.01 deg, 1 ps, 0.01 cm, 1e-4 in 1/beta)")

    # ---- toy expectation ----
    print("Toy cosmic muons for the expectation ...")
    toy = mc.toy_cosmics(setup, calib, toy_muons)
    tcols = {}
    if toy is not None:
        tcols = {"weight_hz": toy["weight"], "theta_deg": toy["theta"], "phi_deg": toy["phi"],
                 "theta_true_deg": toy["theta_true"], "phi_true_deg": toy["phi_true"], "s_cm": toy["s"],
                 "tof_true_ns": toy["tof_true"], "multi": toy["multi"].astype(np.int32)}
        for layer in setup.layers:
            tcols[f"paddle_{layer.name}"] = toy["paddles"][:, layer.index].astype(np.int32)
            tcols[f"x_{layer.name}"] = toy["x"][:, layer.index]
            tcols[f"y_{layer.name}"] = toy["y"][:, layer.index]
            tcols[f"u_true_{layer.name}"] = toy["u_true"][:, layer.index]   # true position along its paddle
        if single:
            mc.write_tree(tracks_path, "toy", tcols, update=True)
        else:
            mc.write_tree(os.path.join(out, ts.TOY_FILE), "toy", tcols)

    # ---- summary ----
    th, sig, tof, s, ib, dt = (S.h[k] for k in ("theta", "sig_theta", "tof", "s", "inv_beta", "dt"))
    report()
    report(f"{n} tracks (events with two-end hits in {'two' if nl == 2 else 'two or more'} layers), "
           f"{n / span_s:.4f} +- {math.sqrt(n) / span_s:.4f} Hz")
    for bit, name, text in mc.TRACK_FLAGS:
        k = S.flag_counts.get(bit, 0)
        if k:
            report(f"  {name:<10}{k:>6}  {text}")
    report("  by L1 tag: " + ", ".join(f"{name} {S.tag_counts[code]}" for code, name, _ in mc.EVENT_TAGS
                                       if S.tag_counts.get(code)))
    if th.total:
        report(f"Zenith angle    : mean {S.theta_sum / th.total:.1f} deg, median {th.median():.1f} deg, "
               f"typical error {sig.median():.1f} deg")
        if ib.total:
            report(f"Time of flight  : median {tof.median():.3f} ns over a median path of "
                   f"{s.median():.1f} cm (s/c = {s.median() / mc.C_CM_PER_NS:.3f} ns)")
            report(f"1/beta          : median {ib.median():.3f}, spread (robust sigma) "
                   f"{1.4826 * ib.mad():.3f}; tof - s/c robust sigma "
                   f"{mc.to_ps(1.4826 * dt.mad()):.0f} ps")

    expected = {}
    if toy is not None:
        w = toy["weight"]
        report()
        report(f"Expected for 100 % efficient paddles (toy: I0 = {setup.flux['vertical_intensity']:g} /(m^2 s sr), "
               f"cos^{setup.flux['cos_power']:g}(theta), {len(w)} toy muons crossing two layers):")
        head = f"  {'paddles':<22}{'measured':>9}{'expected':>10}{'ratio':>8}   (counts in {span_s:.1f} s)"
        report(head)
        crossing = {}
        for i, pi in enumerate(setup.paddles):
            for pj in setup.paddles[i + 1:]:
                if pi.layer is pj.layer:
                    continue
                a, b = (pi, pj) if pi.layer.index < pj.layer.index else (pj, pi)
                sel = (toy["paddles"][:, a.layer.index] == a.index) & (toy["paddles"][:, b.layer.index] == b.index)
                rate = float(w[sel].sum())
                meas = pair_count(S, a, b)
                crossing[f"{a.name}+{b.name}"] = {"expected_hz": rate, "measured": meas,
                                                  "expected_count": rate * span_s}
                ratio = meas / (rate * span_s) if rate > 0 else float("nan")
                report(f"  {a.name + ' + ' + b.name:<22}{meas:>9}{rate * span_s:>10.2f}{ratio:>8.2f}")
        total_rate = float(w.sum())
        ratio = n / (total_rate * span_s) if total_rate > 0 else float("nan")
        err = math.sqrt(max(n, 1)) / (total_rate * span_s) if total_rate > 0 else float("nan")
        report(f"  {'all':<22}{n:>9}{total_rate * span_s:>10.2f}{ratio:>8.2f} +- {err:.2f}")
        flux = setup.flux["vertical_intensity"] * ratio
        report(f"  -> measured / expected = {ratio:.2f} +- {err:.2f}: the product of the paddles' efficiencies and "
               f"the true flux over the assumed one")
        report(f"     (vertical intensity {flux:.0f} +- {setup.flux['vertical_intensity'] * err:.0f} /(m^2 s sr) "
               f"if the paddles were fully efficient)")
        thy = toy["theta"]
        report(f"  toy zenith angle (reconstructed like the data): mean {np.average(thy, weights=w):.1f} deg; "
               f"true mean {np.average(toy['theta_true'], weights=w):.1f} deg")
        report()
        report("Single paddles: two-end hit rate against muons expected through the paddle (any direction)")
        singles = {}
        for p in setup.paddles:
            exp_r = mc.singles_rate(p, setup)
            n_ab = sum(m["ab"].get(p.name, 0) for m in metas)
            meas = n_ab / span_s if span_s > 0 else float("nan")
            singles[p.name] = {"expected_hz": exp_r, "measured_hz": meas}
            report(f"  {p.name:<10}{meas:>8.3f} Hz measured, {exp_r:.3f} Hz muons expected, ratio {meas / exp_r:.2f}")
        report("  (a ratio above 1: other particles (electrons, gammas, radioactivity) or noise also give two-end hits)")
        expected = {"pairs": crossing, "total_hz": total_rate, "ratio": ratio, "ratio_err": err,
                    "flux_if_efficient": flux, "singles": singles,
                    "toy_mean_theta_deg": float(np.average(thy, weights=w)),
                    "toy_true_mean_theta_deg": float(np.average(toy["theta_true"], weights=w))}

    checks = map_check(S, tcols if toy is not None else None, setup)
    if checks:
        report()
        report("Channel-map check: the mean position along a layer's paddles for the tracks through each paddle of")
        report("another layer, data against the toy; fitted as data = shift + slope x toy (slope +1 = map as the")
        report("setup file says, -1 = one direction or order the other way round):")
        for r in checks:
            parts_ = ", ".join(f"{q['name']} {q['data_cm']:+.1f} ± {q['data_err_cm']:.1f} (toy {q['toy_cm']:+.1f})"
                               for q in r["paddles"])
            report(f"  {r['layer']} layer, {r['axis']} from {r['method']:<6} by {r['by_layer']} paddle: {parts_} cm")
            report(f"      slope {r['slope']:+.2f} ± {r['slope_err']:.2f}, shift {r['shift_cm']:+.1f} ± "
                   f"{r['shift_err_cm']:.1f} cm -> {r['verdict']}")

    info = mc.stamp("L2 muons: tracks")
    info.update({"run": label, "runs": [os.path.realpath(r) for r in runs], "l0_folders": l0s, "l1_folders": l1s,
                 "span_ns": span_s * 1e9, "spans_s": spans, "setup": {"name": setup.name, "path": setup.path},
                 "calibrations": calib_paths, "calibration": os.path.join(out, MEAN_CALIB), "n_tracks": int(n),
                 "expected": expected, "flux": setup.flux, "layers": names, "map_check": checks,
                 "poor_timing": poor_names, "tracks_file": mc.TRACKS_FILE if single else None})
    if single:
        mc.write_info(tracks_path, info)
    sums_path = os.path.join(out, ts.SUMS_FILE)
    S.save(sums_path, info)
    with open(os.path.join(out, "tracks_summary.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved {sums_path}" + (f", {tracks_path}" if single else f", {ts.TOY_FILE}") + " and tracks_summary.txt")
    return sums_path


def pair_count(S, a, b):
    """Tracks through paddle a (higher layer index first as in the old table) and paddle b."""
    M = S.pairs.get((a.layer.name, b.layer.name))
    if M is not None:
        return int(M[a.index, b.index])
    return int(S.pairs[(b.layer.name, a.layer.name)][b.index, a.index])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", nargs="?", default=None, help="The run (its folder, a file of it or its L1 folder)")
    ap.add_argument("--multi", nargs="*", default=None, metavar="RUN", help=mc.MULTI_HELP)
    ap.add_argument("--out", default=None, help="Output folder (default: runNNNNN/L2/muons or "
                                                "combined/runAAAAA-BBBBB/L2/muons)")
    ap.add_argument("--setup", default=None, help="Setup file (default: the one L0 used)")
    ap.add_argument("--toy-muons", type=int, default=None,
                    help="Toy muons per layer for the expectation (default: the setup's [flux] toy_muons)")
    ap.add_argument("--remake", action="store_true", help="Several runs: make every run's partial again")
    args = ap.parse_args()
    runs, out = l2_runs_and_out(args, KIND)
    run(out, runs, args.setup, args.toy_muons, remake=args.remake)


def l2_runs_and_out(args, kind):
    """The runs of an L2 analysis (one run or --multi) and its output folder (runNNNNN/L2/<kind>, or
    combined/runAAAAA-BBBBB/L2/<kind> for several runs; --out wins)."""
    if args.multi is not None:
        runs = mc.select_runs(([args.run] if args.run else []) + args.multi, need="L1")
        if len(runs) > 1:
            return runs, mc.combined_out(runs, f"L2/{kind}", args.out)
    else:
        if not args.run:
            enable = mc.enable_path_completion
            enable()
            args.run = mc.ask("The run: its folder or its L1 folder", convert=lambda t: t)
        runs = [mc.run_folder_of(args.run) or os.path.realpath(os.path.expanduser(args.run))]
        if not mc.done(runs[0], "L1"):
            sys.exit(f"ERROR: no L1 results for {runs[0]} ({mc.l1_of(runs[0])}): run ../../L1/run_l1.py first")
    out = os.path.realpath(os.path.expanduser(args.out)) if args.out else \
        os.path.join(mc.level_of(runs[0], "L2"), kind)
    return runs, out


if __name__ == "__main__":
    main()
