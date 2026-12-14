#!/usr/bin/env python3
"""
trident_select.py  -  step 1 of the trident candidate selection (L2): every track event into one class

Reads the L1 results of a run (../../L1/run_l1.py: l1.root's physical hits and event tags, calibration.json;
L0's run information) and writes trident.root and selection_summary.txt into the trident folder (default
runNNNNN/L2/trident). The L0 and L1 files are only read.

Usage:
    python3 trident_select.py /data/data/jiancheng/DAQ_yy_data/raw/run00073          # the run folder
    python3 trident_select.py /data/data/jiancheng/DAQ_yy_data/raw/run00073/L1       # or its L1 folder
    python3 trident_select.py RUN --set edge_max_mip=1.8 --out /some/folder

The events: the track events with a two-end hit in two layers or more. Each two-end hit is taken as the track
fit takes it (../../common/tracking.py track_points): L1's crossing time (tA + tB)/2 - L/(2v), its position along
the paddle from tA - tB, across it the paddle's centre line, its signal sqrt(hA hB) in units of the paddle's
muon peak ("MIP": 1 = a typical muon of this run). The classes, in this order (trident_common.CLASSES):
    late_hit   the event's two-end hits, sorted by crossing time, have a gap > pileup_gap_ns (5): two or
               more time groups; far more than chance, so mostly slow particles or a paddle with poor
               timing (L1), seldom particles at unrelated times (rejected)
    single     one two-end hit in every layer with a hit (rejected), unless
    dense      ... its signal is >= dense_min_mip (2.5) in every layer: several particles in one paddle
               per layer, e.g. a trident whose three muons stay together (kept)
    edge       two neighbouring two-end hits in one layer, one hit in each other layer, and one muon could
               have made them: their positions along agree (edge_du_nsigma, 3 sigma), their summed signal is
               at most edge_max_mip (2.0; one muon's path, shared) and the track's slope across them
               reaches gap / thickness, needed to pass from one paddle into the other (within
               edge_slope_nsigma, 2, times its error) (rejected)
    candidate  every other event with several two-end hits in a layer (kept, to check further)
One-end hits are counted per layer (n_one_<layer>) but do not enter the classes.

Outputs:
    trident.root           tree 'events' (one row per track event: class, hits per layer, signals, spreads,
                           the edge test's numbers, the track's angles), tree 'hits' (its two-end hits as
                           measured), 'info' (settings, the cut flow, the runs' L0 and L1 folders)
    selection_summary.txt  the cut flow and the kept events by pattern
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import math

import numpy as np

import trident_common as tc
from trident_common import mc
import tracking


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", help="The run folder, its L1 folder, or a data file of the run")
    ap.add_argument("--out", default=None, help="Output folder (default: runNNNNN/L2/trident)")
    ap.add_argument("--set", action="append", default=[], metavar="NAME=VALUE",
                    help="Change a setting (repeatable): " + ", ".join(f"{k} ({v:g})" for k, v in tc.SETTINGS.items()))
    args = ap.parse_args()
    run(tc.find_run(args.run), args.out, tc.settings_with(args.set))


def layer_extent(values, ev, layer, n_ev, n_layers, fill):
    """max - min of `values` per (event, layer); NaN where the layer has no hit."""
    hi = np.full((n_ev, n_layers), -np.inf)
    lo = np.full((n_ev, n_layers), np.inf)
    np.maximum.at(hi, (ev, layer), values)
    np.minimum.at(lo, (ev, layer), values)
    out = hi - lo
    out[~np.isfinite(out)] = fill
    return out


def side_by_side_groups(paddles, setup):
    """Number of groups of side-by-side paddles among `paddles` (indices of one layer's parallel paddles)."""
    ps = sorted({int(k) for k in paddles}, key=lambda k: setup.paddles[k].y if setup.paddles[k].axis == "x"
                else setup.paddles[k].x)
    return 1 + sum(not setup.paddles[a].neighbours(setup.paddles[b]) for a, b in zip(ps, ps[1:]))


def edge_test(i, j, others, X, setup, st):
    """The edge-double test of the two-end hits i, j (one layer) with the hits `others` of the other layers:
    (flags, |da| / sigma, summed signal, slope across, its error, slope needed)."""
    p, q = setup.paddles[int(X["paddle"][i])], setup.paddles[int(X["paddle"][j])]
    flags = tc.EDGE_NEIGHBOURS if p.neighbours(q) else 0
    da = abs(X["a"][i] - X["a"][j])
    sa = math.hypot(X["sa"][i], X["sa"][j])
    du_sig = da / sa if sa > 0 else float("inf")
    if du_sig <= st["edge_du_nsigma"]:
        flags |= tc.EDGE_SAME_U
    signal = float(X["hmip"][i] + X["hmip"][j])
    if signal <= st["edge_max_mip"]:
        flags |= tc.EDGE_SIGNAL
    # slope across the two paddles, from the other layer's hit farthest away in height
    across = "y" if p.axis == "x" else "x"
    b0 = 0.5 * (getattr(p, across) + getattr(q, across))
    o = max(others, key=lambda k: abs(X["z"][k] - X["z"][i]))
    dz = X["z"][i] - X["z"][o]
    slope = (b0 - X[across][o]) / dz if dz else float("nan")
    slope_err = X["s" + across][o] / abs(dz) if dz else float("nan")
    gap = abs(getattr(p, across) - getattr(q, across)) - 0.5 * (p.width + q.width)
    need = max(gap, 0.0) / min(p.thickness, q.thickness)
    if np.isfinite(slope) and abs(slope) + st["edge_slope_nsigma"] * slope_err >= need:
        flags |= tc.EDGE_SLOPE
    return flags, du_sig, signal, slope, slope_err, need


def select_run(run, st, setup_path=None):
    """The classes of one run's track events (its L1 results). Returns a dict: the events and hits tables as
    trident.root holds them, and what the summary needs (classes, hits per layer, signals, edge test, counts, live
    time)."""
    l0, l1 = mc.l0_of(run), mc.l1_of(run)
    setup = mc.setup_of(l0, setup_path)
    lp = mc.need_file(l0, mc.L0_FILE, "../../L0/run_l0.py")
    hp = mc.need_file(l1, mc.L1_FILE, "../../L1/run_l1.py")
    pinfo, info1 = mc.read_info(lp), mc.read_info(hp)
    cal_path = mc.calibration_of(l1, info1)
    calib = mc.read_json(cal_path)
    span_s = pinfo["span_ns"] * 1e-9
    layers = setup.layers
    names = [L.name for L in layers]
    nl = len(layers)

    E = mc.read_tree(hp, "events", ["event", "t_ns", "n_layers_ab"] + [f"n_one_{nm}" for nm in names])
    n_events = int(pinfo["n_events"])                              # every event of the run (L0)
    H = mc.read_tree(hp, "hits", ["paddle", "layer", "kind", "t_ns", "tdiff_ns", "hA", "hB", "event", "hit", "x", "y",
                                  "z", "u_meas", "t_cross_ns", "sx", "sy", "uamp", "hgeo", "hmip", "outside"])
    track = E["n_layers_ab"] >= 2
    ab = H["kind"] == mc.HIT_AB
    ab_hits = {L.index: int(sum(pinfo["paddles"].get(p.name, {}).get("AB", 0) for p in L.paddles))
               for L in layers}                                    # every two-end hit of the run (L0)
    m = ab & track[np.searchsorted(E["event"], H["event"])]
    X = {k: v[m] for k, v in H.items()}
    del H
    X.update(tracking.track_points(X, setup, calib))
    pads = setup.paddles
    axis_x = np.array([p.axis == "x" for p in pads])[X["paddle"]]
    X["a"] = np.where(axis_x, X["x"], X["y"])                     # along the paddle, in the setup frame
    X["sa"] = np.where(axis_x, X["sx"], X["sy"])
    X["b"] = np.where(axis_x, X["y"], X["x"])                     # across: the paddle's centre line
    # events: the track events, renumbered 0..n-1 here (column 'event' keeps the run's event number)
    ev_l0 = E["event"][track]
    n_ev = len(ev_l0)
    ev = np.searchsorted(ev_l0, X["event"])
    order = np.lexsort((X["t"], ev))                               # by event, then by crossing time
    X = {k: v[order] for k, v in X.items()}
    ev, lay = ev[order], X["layer"].astype(np.int64)
    # time groups: a gap > pileup_gap_ns between successive crossing times starts a new one
    first = np.r_[True, ev[1:] != ev[:-1]]
    gap = np.r_[False, np.diff(X["t"]) > st["pileup_gap_ns"]] & ~first
    new_group = first | gap
    gid = np.cumsum(new_group) - 1
    X["group"] = (gid - gid[np.flatnonzero(first)][np.cumsum(first) - 1]).astype(np.int32)
    n_groups = np.bincount(ev[new_group], minlength=n_ev)
    # per layer: hits, signal, spreads, mean time
    n_ab = np.zeros((n_ev, nl), dtype=np.int64)
    np.add.at(n_ab, (ev, lay), 1)
    sig_sum = np.zeros((n_ev, nl))
    np.add.at(sig_sum, (ev, lay), np.nan_to_num(X["hmip"]))
    sig_max = np.zeros((n_ev, nl))
    np.maximum.at(sig_max, (ev, lay), np.nan_to_num(X["hmip"]))
    spread = layer_extent(X["b"], ev, lay, n_ev, nl, np.nan)
    dt = layer_extent(X["t"], ev, lay, n_ev, nl, np.nan)
    t_sum = np.zeros((n_ev, nl))
    np.add.at(t_sum, (ev, lay), X["t"])
    with np.errstate(invalid="ignore", divide="ignore"):
        t_layer = t_sum / n_ab
    # the classes
    cls = np.full(n_ev, -1, dtype=np.int32)
    pileup = n_groups >= 2
    single = ~pileup & (n_ab.max(axis=1) <= 1)
    dense = single & np.all((n_ab == 0) | (sig_sum >= st["dense_min_mip"]), axis=1)
    multi = ~pileup & ~single
    cls[pileup] = tc.CODE["late_hit"]
    cls[single & ~dense] = tc.CODE["single"]
    cls[dense] = tc.CODE["dense"]
    start = np.searchsorted(ev, np.arange(n_ev), "left")
    stop = np.searchsorted(ev, np.arange(n_ev), "right")
    clusters = (n_ab > 0).astype(np.int32)
    edge_layer = np.full(n_ev, -1, dtype=np.int32)
    edge_flags = np.zeros(n_ev, dtype=np.int32)
    edge_vals = {k: np.full(n_ev, np.nan) for k in ("du_sig", "sum_mip", "slope", "slope_err", "need")}
    bar = mc.Progress("Several hits", int(multi.sum()))
    for r in np.flatnonzero(multi):
        idx = np.arange(start[r], stop[r])
        for L in range(nl):
            inL = idx[lay[idx] == L]
            if len(inL) > 1:
                clusters[r, L] = side_by_side_groups(X["paddle"][inL], setup)
        two = [L for L in range(nl) if n_ab[r, L] == 2]
        if len(two) == 1 and all(n_ab[r, L] <= 1 for L in range(nl) if L != two[0]):
            L = two[0]
            i, j = idx[lay[idx] == L]
            others = idx[lay[idx] != L]
            res = edge_test(i, j, others, X, setup, st)
            edge_layer[r], edge_flags[r] = L, res[0]
            for k, v in zip(("du_sig", "sum_mip", "slope", "slope_err", "need"), res[1:]):
                edge_vals[k][r] = v
            cls[r] = tc.CODE["edge"] if res[0] == tc.EDGE_ALL else tc.CODE["candidate"]
        else:
            cls[r] = tc.CODE["candidate"]
        bar.update(1)
    bar.close()
    # the track of each event (angles, beta), as L2 muons fits it
    Tr = tracking.run_tracks(l1, setup, calib, 0)[0]
    trk = {k: np.full(n_ev, np.nan) for k in ("theta_deg", "phi_deg", "beta")}
    trk_flags = np.full(n_ev, -1, dtype=np.int32)
    have = np.isin(Tr["event"], ev_l0)
    rows = np.searchsorted(ev_l0, Tr["event"][have])
    for k in trk:
        trk[k][rows] = Tr[k][have]
    trk_flags[rows] = Tr["flags"][have]

    # ---- write ----
    cols = {"event": ev_l0.astype(np.int64), "t_s": E["t_ns"][track] * 1e-9, "cls": cls,
            "n_groups": n_groups.astype(np.int32)}
    for L, nm in enumerate(names):
        cols[f"n_ab_{nm}"] = n_ab[:, L].astype(np.int32)
        cols[f"n_one_{nm}"] = E[f"n_one_{nm}"][track].astype(np.int32)
        cols[f"sum_mip_{nm}"] = sig_sum[:, L]
        cols[f"max_mip_{nm}"] = sig_max[:, L]
        cols[f"spread_cm_{nm}"] = spread[:, L]
        cols[f"dt_ns_{nm}"] = dt[:, L]
        cols[f"t_ns_{nm}"] = t_layer[:, L]
        cols[f"clusters_{nm}"] = clusters[:, L]
    cols.update({"theta_deg": trk["theta_deg"], "phi_deg": trk["phi_deg"], "beta": trk["beta"],
                 "track_flags": trk_flags, "edge_layer": edge_layer, "edge_flags": edge_flags})
    for k, v in edge_vals.items():
        cols[f"edge_{k}"] = v
    hits = {"event": X["event"].astype(np.int64), "row": ev.astype(np.int64), "layer": lay.astype(np.int32),
            "paddle": X["paddle"].astype(np.int32), "hit": X["hit"].astype(np.int64), "t_ns": X["t"],
            "x": X["x"], "y": X["y"], "z": X["z"], "a_cm": X["a"], "sigma_a_cm": X["sa"], "b_cm": X["b"],
            "hmip": X["hmip"], "group": X["group"]}
    return {"cols": cols, "hits": hits, "cls": cls, "n_ab": n_ab, "sig_sum": sig_sum, "single": single, "multi": multi,
            "edge_layer": edge_layer, "edge_flags": edge_flags, "clusters": clusters, "n_events": n_events,
            "ab_hits": ab_hits, "span_s": span_s, "run": pinfo["run"], "cal_path": cal_path, "setup": setup,
            "l0": l0, "l1": l1}


def run(runs, out=None, settings=None, setup_path=None):
    """Step 1 for one run, or several (--multi: read and classified one run at a time, then joined: column run = the
    run's line in runs.txt, hits' row = the event's row in the joined table); returns the path of trident.root."""
    runs = [runs] if isinstance(runs, str) else list(runs)
    st = dict(tc.SETTINGS if settings is None else settings)
    out = os.path.realpath(out or tc.default_out(runs[0]))
    os.makedirs(out, exist_ok=True)
    parts = []
    for k, r in enumerate(runs):
        if len(runs) > 1:
            print(f"run {k + 1} of {len(runs)}: {r}", flush=True)
        part = select_run(r, st, setup_path)
        if parts and part["setup"].path != parts[0]["setup"].path:
            raise SystemExit(f"ERROR: {r} was analysed with the setup {part['setup'].name}, the first run with "
                             f"{parts[0]['setup'].name}: runs of one dataset must share the setup")
        parts.append(part)
    l0s = [p["l0"] for p in parts]
    l1s = [p["l1"] for p in parts]
    several = len(parts) > 1
    setup = parts[0]["setup"]
    layers = setup.layers
    names = [L.name for L in layers]
    nl = len(layers)
    rows = np.cumsum([0] + [len(p["cls"]) for p in parts[:-1]])
    starts = np.cumsum([0.0] + [p["span_s"] for p in parts[:-1]])      # t_s: the runs one after the other
    cols = {k: np.concatenate([p["cols"][k] + (t0 if k == "t_s" else 0) for p, t0 in zip(parts, starts)])
            for k in parts[0]["cols"]}
    hits = {k: np.concatenate([p["hits"][k] + (r0 if k == "row" else 0) for p, r0 in zip(parts, rows)])
            for k in parts[0]["hits"]}
    if several:
        cols = {"run": np.concatenate([np.full(len(p["cls"]), k, dtype=np.int32) for k, p in enumerate(parts)]),
                **cols}
        hits = {"run": np.concatenate([np.full(len(p["hits"]["row"]), k, dtype=np.int32)
                                       for k, p in enumerate(parts)]), **hits}

    def joined(key):
        return np.concatenate([p[key] for p in parts])

    cls, n_ab, sig_sum, single, multi = (joined(k) for k in ("cls", "n_ab", "sig_sum", "single", "multi"))
    edge_layer, edge_flags, clusters = (joined(k) for k in ("edge_layer", "edge_flags", "clusters"))
    n_events = sum(p["n_events"] for p in parts)
    span_s = sum(p["span_s"] for p in parts)
    rate_ab = {L.index: sum(p["ab_hits"][L.index] for p in parts) / span_s for L in layers}
    run_name = mc.combined_name(runs) if several else parts[0]["run"]
    cal_path = [p["cal_path"] for p in parts] if several else parts[0]["cal_path"]
    del parts
    path = os.path.join(out, tc.SELECT_FILE)
    mc.write_tree(path, "events", cols)
    mc.write_tree(path, "hits", hits, update=True)
    lines = []

    def report(text=""):
        lines.append(text)
        print(text)

    # ---- summary ----
    n_track = len(cls)
    count = {name: int((cls == code).sum()) for code, name, _, _ in tc.CLASSES}
    window = float(setup.events["window_ns"])
    exp_pileup = n_track * sum(rate_ab.values()) * 2 * window * 1e-9
    single_all = cls == tc.CODE["single"]
    with_hit = [single_all & (n_ab[:, L] > 0) for L in range(nl)]   # single muons with a hit in the layer (3 layers: not all)
    ref = {nm: [float(x) for x in np.percentile(sig_sum[with_hit[L], L], [50, 84, 95, 97.5])] if with_hit[L].any()
           else [] for L, nm in enumerate(names)}
    below = {nm: float(np.mean(sig_sum[with_hit[L], L] <= st["edge_max_mip"])) if with_hit[L].any() else float("nan")
             for L, nm in enumerate(names)}
    per_h = 3600.0 / span_s
    report(f"Trident candidate selection (L2) of {run_name}")
    report("=" * 62)
    report()
    report(f"L1 results : {', '.join(l1s)} (only read)")
    report(f"Setup      : {setup.name} ({len(setup.paddles)} paddles, {nl} layers: {', '.join(names)})")
    report(f"Run        : {span_s:.1f} s of data; event window {window:g} ns")
    report()
    report("Selection (each step inside the one above; KEPT classes go on to the next level):")

    def row(label, n, note="", indent=0):
        report(f"  {'  ' * indent + label:<56}{n:>9}  {100 * n / max(n_track, 1):8.3f} %  {n * per_h:9.1f} /h  {note}")

    report(f"  {'all events of the run' + ('s' if several else ''):<56}{n_events:>9}")
    row("track events (a two-end hit in two layers or more)", n_track)
    row(f"late hit: separate time groups (gap > {st['pileup_gap_ns']:g} ns)", count["late_hit"],
        f"rejected (chance: {exp_pileup:.2g})", 1)
    row("one two-end hit per layer", int(single.sum()), "", 1)
    row("single muon", count["single"], "rejected", 2)
    row(f"dense: >= {st['dense_min_mip']:g} MIP in every layer", count["dense"], "KEPT", 2)
    row("several two-end hits in a layer (one time group)", int(multi.sum()), "", 1)
    topo = edge_layer >= 0
    row("two neighbours in one layer, one hit elsewhere", int((topo & ((edge_flags & tc.EDGE_NEIGHBOURS) > 0)).sum()),
        "", 2)
    row("edge double: one muon through both", count["edge"], "rejected", 3)
    row("candidates: all the others", count["candidate"], "KEPT", 2)
    report()
    report(f"Kept for the next level: {count['dense'] + count['candidate']} events ({count['dense']} dense, "
           f"{count['candidate']} candidates) = {(count['dense'] + count['candidate']) * per_h:.1f} per hour")
    report()
    report(f"Late hits: measured {count['late_hit']}, expected by chance (unrelated particles) {exp_pileup:.2g} "
           "(two-end hit rates "
           + ", ".join(f"{nm} {rate_ab[L.index]:.1f} Hz" for L, nm in zip(layers, names))
           + f", x 2 x {window:g} ns per track event)")
    if topo.any():
        f = edge_flags[topo & ((edge_flags & tc.EDGE_NEIGHBOURS) > 0)]
        if len(f):
            report(f"Edge test on the {len(f)} events with two neighbours in one layer: same position along "
                   f"{np.mean((f & tc.EDGE_SAME_U) > 0):.0%}, signal <= {st['edge_max_mip']:g} MIP "
                   f"{np.mean((f & tc.EDGE_SIGNAL) > 0):.0%}, slope can cross {np.mean((f & tc.EDGE_SLOPE) > 0):.0%};"
                   f" all three: {np.mean(f == tc.EDGE_ALL):.0%}")
    report("Reference, single muons' signal per layer (MIP; 50/84/95/97.5 %): " + "; ".join(
        f"{nm} " + "/".join(f"{x:.2f}" for x in ref[nm]) for nm in names if ref[nm]))
    report(f"  at or below edge_max_mip = {st['edge_max_mip']:g}: "
           + ", ".join(f"{100 * below[nm]:.0f} % of the single muons in {nm}" for nm in names))
    report()
    kept = np.isin(cls, list(tc.KEPT))
    pats = {}
    for r in np.flatnonzero(kept):
        key = (int(cls[r]), tc.pattern_text(n_ab[r]))
        pats.setdefault(key, [0, 0])
        pats[key][0] += 1
        if np.all(clusters[r] <= 1):
            pats[key][1] += 1
    report("Kept events by pattern (two-end hits per layer, " + " + ".join(names) + "):")
    report(f"  {'class':<11}{'pattern':<10}{'events':>8}{'per hour':>10}  {'every layer side by side':>26}")
    for code in sorted({c for c, _ in pats}):
        mine = sorted(((pat, v) for (c, pat), v in pats.items() if c == code), key=lambda kv: -kv[1][0])
        for pat, (n, adj) in mine[:15]:
            report(f"  {tc.NAME[code]:<11}{pat:<10}{n:>8}{n * per_h:>10.2f}  {adj:>20} ({100 * adj / n:3.0f} %)")
        rest = mine[15:]
        if rest:
            n_rest = sum(v[0] for _, v in rest)
            report(f"  {tc.NAME[code]:<11}{'others':<10}{n_rest:>8}{n_rest * per_h:>10.2f}  "
                   f"({len(rest)} more patterns, each rarer; all in trident.root)")
    report()
    report("Settings: " + ", ".join(f"{k} = {v:g}" for k, v in st.items() if not k.startswith("pages")))
    report("MIP = sqrt(hA hB) / the paddle's muon peak (L1 calibration); hits = two-end hits (one-end hits counted")
    report("in trident.root, not used); side by side = the layer's hit paddles form one group of neighbours.")
    report("Expected: " + tc.SIM_NOTE + ".")
    info = {**mc.stamp("trident_select"), "trident_version": tc.VERSION, "run": run_name, "l0_folder": l0s[0],
            "l0_folders": l0s, "l1_folders": l1s, "runs": [os.path.realpath(r) for r in runs],
            "calibration": cal_path, "setup": {"name": setup.name, "path": setup.path},
            "span_s": span_s,
            "settings": st, "layers": names, "counts": count, "n_track_events": n_track, "n_events": n_events,
            "expected_pileup": exp_pileup, "rate_ab_hz": {nm: rate_ab[L.index] for L, nm in zip(layers, names)},
            "single_signal_percentiles": ref, "window_ns": window,
            "classes": [{"code": c, "name": n, "kept": k, "text": t} for c, n, k, t in tc.CLASSES]}
    mc.write_info(path, info)
    with open(os.path.join(out, tc.SUMMARY_FILE), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved {path} and {tc.SUMMARY_FILE}")
    return path


if __name__ == "__main__":
    main()
