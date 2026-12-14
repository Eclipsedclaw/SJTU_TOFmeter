#!/usr/bin/env python3
"""
tracks.py  -  L2 muons, step 1: the muon tracks

Reconstructs a straight muon track for every track event with two-end hits in two
layers or more, from L1's physical hits (each run with its own calibration): the
point in each layer, the track's zenith and azimuth angles, its path length, time
of flight and speed. Also predicts, with a toy cosmic-muon simulation of the
setup's geometry, the rates and angle distributions expected for fully efficient
paddles. One run or several (--multi in run_muons.py): the tracks of all runs in
one file, with the run's line in runs.txt in the column 'run'.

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
    tracks.root          tree 'tracks' (one entry per reconstructed muon; 'run' = its run's line
                         in runs.txt, from 0), tree 'points' (every two-end hit of the tracks'
                         layers, each at its own paddle; used = 1 if it went into the track's
                         point), tree 'toy' (the toy muons that cross two layers, with weights in
                         Hz), and 'info'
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


def map_check(cols, toy, setup, calib):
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
    ok = (cols["flags"] & mc.TRACK_ADJACENT) == 0
    for L in setup.layers:
        axes = {p.axis for p in L.paddles}
        if len(axes) != 1:
            continue
        axis = axes.pop()
        coord = f"{axis}_{L.name}"
        for M in setup.layers:
            if M is L or len(M.paddles) < 2 or {q.axis for q in M.paddles} == {axis}:   # parallel: M's order is not along L
                continue
            for method in ("timing", "light"):
                if method == "timing":
                    data = cols[coord]
                else:   # position from ln(hA / hB): centre + a_sign x u_amp along the axis
                    data = np.full(len(cols[coord]), np.nan)
                    for p in L.paddles:
                        sel = cols[f"paddle_{L.name}"] == p.index
                        centre = p.x if axis == "x" else p.y
                        data[sel] = centre + p.a_sign * cols[f"uamp_{L.name}"][sel]
                d_m, d_e, t_m, names = [], [], [], []
                for q in M.paddles:
                    sel = ok & (cols[f"paddle_{M.name}"] == q.index) & np.isfinite(data)
                    tsel = (toy[f"paddle_{M.name}"] == q.index) & (toy[f"paddle_{L.name}"] >= 0)   # toy muons that cross L
                    if sel.sum() < 5 or not tsel.any():
                        continue
                    m, e = weighted_mean(data[sel])
                    tm, _ = weighted_mean(toy[coord][tsel], toy["weight_hz"][tsel])
                    d_m.append(m), d_e.append(e), t_m.append(tm), names.append((q.name, int(sel.sum())))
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


def run(out, runs, setup_path=None, toy_muons=None, calib_paths=None):
    """Step 1 of L2 muons for the runs (their run folders, or L1 folders); returns the path of tracks.root."""
    l1s = [mc.l1_of(r) for r in runs]
    l0s = [mc.l0_of(r) for r in runs]
    setup = mc.setup_of(l0s[0], setup_path)
    infos0 = [mc.read_info(mc.need_file(l0, mc.L0_FILE, "../../L0/run_l0.py")) for l0 in l0s]
    infos1 = [mc.read_info(mc.need_file(l1, mc.L1_FILE, "../../L1/run_l1.py")) for l1 in l1s]
    for l0, info in zip(l0s[1:], infos0[1:]):
        if info.get("setup", {}).get("name") != setup.name:
            sys.exit(f"ERROR: {l0} was analysed with setup {info.get('setup', {}).get('name')}, the first run with "
                     f"{setup.name}: give runs of one setup")
    calib_paths = calib_paths or [mc.calibration_of(l1, i1) for i1, l1 in zip(infos1, l1s)]
    calibs = [mc.read_json(p) for p in calib_paths]
    if len(calibs) > 1:
        share_poor(calibs)
    spans = [i["span_ns"] * 1e-9 for i in infos0]
    span_s = float(sum(spans))
    nl = len(setup.layers)
    names = [layer.name for layer in setup.layers]
    label = mc.combined_name(runs) if len(runs) > 1 else infos0[0]["run"]

    lines = []

    def report(text=""):
        print(text)
        lines.append(text)

    report(f"L2 muons folder : {out}")
    report(f"Runs            : {label}, {span_s:.3f} s")
    for r, l1, cp, sp in zip(runs, l1s, calib_paths, spans):
        report(f"  {os.path.basename(mc.run_folder_of(r) or r):<26}{sp:>10.1f} s   L1 {l1}"
               + ("" if os.path.dirname(cp) == l1 else f"  (calibration {cp})"))
    report(f"Setup           : {setup.name}")
    report(f"Track points    : {setup.tracks['points']} (setup [tracks] points: \"measured\" = from tA - tB as it is, "
           f"\"inside\" = the best estimate inside the paddle)")

    parts = [tracking.run_tracks(l1, setup, cal, k) for k, (l1, cal) in enumerate(zip(l1s, calibs))]
    cols = {k: np.concatenate([p[0][k] for p in parts]) for k in parts[0][0]}
    pts = {k: np.concatenate([p[1][k] for p in parts]) for k in parts[0][1]}
    offsets = np.cumsum([0] + [len(p[0]["event"]) for p in parts])[:-1]
    pts["track"] = pts["track"] + np.repeat(offsets, [len(p[1]["track"]) for p in parts]).astype(np.int64)
    del parts
    n = len(cols["event"])
    theta, sig_theta, tof, s, inv_beta = (cols[k] for k in ("theta_deg", "sigma_theta_deg", "tof_ns", "s_cm",
                                                             "inv_beta"))
    mc.make_output_folder(out)
    calib = mean_calibration(calibs)
    mc.write_json(os.path.join(out, MEAN_CALIB), calib)
    tracks_path = os.path.join(out, mc.TRACKS_FILE)
    mc.write_tree(tracks_path, "tracks", cols)
    mc.write_tree(tracks_path, "points", pts, update=True)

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
        mc.write_tree(tracks_path, "toy", tcols, update=True)

    # ---- summary ----
    ok = np.isfinite(theta)
    report()
    report(f"{n} tracks (events with two-end hits in {'two' if nl == 2 else 'two or more'} layers), "
           f"{n / span_s:.4f} +- {math.sqrt(n) / span_s:.4f} Hz")
    for bit, name, text in mc.TRACK_FLAGS:
        k = int(((cols["flags"] & bit) != 0).sum())
        if k:
            report(f"  {name:<10}{k:>6}  {text}")
    report("  by L1 tag: " + ", ".join(f"{name} {int((cols['tag'] == code).sum())}" for code, name, _ in mc.EVENT_TAGS
                                       if (cols["tag"] == code).any()))
    if ok.any():
        report(f"Zenith angle    : mean {theta[ok].mean():.1f} deg, median {np.median(theta[ok]):.1f} deg, "
               f"typical error {np.median(sig_theta[ok]):.1f} deg")
        good_tof = np.isfinite(inv_beta)
        if good_tof.any():
            report(f"Time of flight  : median {np.median(tof[good_tof]):.3f} ns over a median path of "
                   f"{np.median(s[good_tof]):.1f} cm (s/c = {np.median(s[good_tof]) / mc.C_CM_PER_NS:.3f} ns)")
            ib = inv_beta[good_tof]
            dt = (tof - s / mc.C_CM_PER_NS)[good_tof]
            report(f"1/beta          : median {np.median(ib):.3f}, spread (robust sigma) "
                   f"{1.4826 * np.median(np.abs(ib - np.median(ib))):.3f}; tof - s/c robust sigma "
                   f"{mc.to_ps(1.4826 * np.median(np.abs(dt - np.median(dt)))):.0f} ps")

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
                meas = int(((cols[f"paddle_{a.layer.name}"] == a.index) &
                            (cols[f"paddle_{b.layer.name}"] == b.index)).sum())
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
        th = toy["theta"]
        report(f"  toy zenith angle (reconstructed like the data): mean {np.average(th, weights=w):.1f} deg; "
               f"true mean {np.average(toy['theta_true'], weights=w):.1f} deg")
        report()
        report("Single paddles: two-end hit rate against muons expected through the paddle (any direction)")
        singles = {}
        for p in setup.paddles:
            exp_r = mc.singles_rate(p, setup)
            n_ab = sum(i0.get("paddles", {}).get(p.name, {}).get("AB", 0) for i0 in infos0)
            meas = n_ab / span_s if span_s > 0 else float("nan")
            singles[p.name] = {"expected_hz": exp_r, "measured_hz": meas}
            report(f"  {p.name:<10}{meas:>8.3f} Hz measured, {exp_r:.3f} Hz muons expected, ratio {meas / exp_r:.2f}")
        report("  (a ratio above 1: other particles (electrons, gammas, radioactivity) or noise also give two-end hits)")
        expected = {"pairs": crossing, "total_hz": total_rate, "ratio": ratio, "ratio_err": err,
                    "flux_if_efficient": flux, "singles": singles,
                    "toy_mean_theta_deg": float(np.average(th, weights=w)),
                    "toy_true_mean_theta_deg": float(np.average(toy["theta_true"], weights=w))}

    checks = map_check(cols, tcols if toy is not None else None, setup, calib)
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
                 "expected": expected, "flux": setup.flux, "layers": names, "map_check": checks})
    mc.write_info(tracks_path, info)
    with open(os.path.join(out, "tracks_summary.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved {tracks_path} and tracks_summary.txt")
    return tracks_path


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", nargs="?", default=None, help="The run (its folder, a file of it or its L1 folder)")
    ap.add_argument("--multi", nargs="*", default=None, metavar="RUN", help=mc.MULTI_HELP)
    ap.add_argument("--out", default=None, help="Output folder (default: runNNNNN/L2/muons or "
                                                "combined/runAAAAA-BBBBB/L2/muons)")
    ap.add_argument("--setup", default=None, help="Setup file (default: the one L0 used)")
    ap.add_argument("--toy-muons", type=int, default=None,
                    help="Toy muons per layer for the expectation (default: the setup's [flux] toy_muons)")
    args = ap.parse_args()
    runs, out = l2_runs_and_out(args, KIND)
    run(out, runs, args.setup, args.toy_muons)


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
