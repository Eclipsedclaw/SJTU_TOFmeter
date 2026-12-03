#!/usr/bin/env python3
"""
hits.py  -  L1 step 2 of the paddle muon analysis: the physical hits and the event tags

Turns every hit of L0's track events into a physical hit with the run's own
calibration (step 1, calibration.json), as measured: no correction is made here
(L2 decides what to do with hits beyond a paddle's end, with times faster than
light, ...). Reads l0.root (L0) and calibration.json; writes l1.root and
hits_summary.txt into the L1 folder.

Usage:
    python3 hits.py                            # asks for the run
    python3 hits.py /path/to/run00073          # its L0 and L1 folders: run00073/L0, run00073/L1
    python3 hits.py RUN --calibration /other/run00075/L1/calibration.json

Method (cm, ns; u = position along a paddle from its centre, positive towards its A end):
    two-end hit  u_meas = -(v / 2) x (tA - tB - offset) with the paddle's v and offset: where tA - tB
                 puts the hit, even beyond the paddle's end (about 8 % of the hits lie beyond, as the
                 time resolution predicts); its error sigma_u = (v / 2) x sigma(tA - tB). The point
                 (x, y, z) at u_meas on the paddle's centre line; across the paddle its width / sqrt 12
                 (sx, sy), in height its centre plane. outside = 1 if u_meas lies more than 3 sigma_u
                 beyond the end. Crossing time t_cross_ns = (tA + tB) / 2 - L / (2 v) (when the particle
                 crossed; no cable delays taken out), error sigma(tA - tB) / 2. Signal hgeo =
                 sqrt(hA x hB) (ADC; it does not depend on where the paddle was crossed) and hmip = hgeo
                 / the paddle's muon peak (as measured). uamp = (lambda / 2) x (ln(hA / hB) - ln(gA / gB)):
                 the position from the light sharing, independent of the timing.
    one-end hit  only its time (t_ns = the pulse time; where it crossed is unknown) and its height.
    groups       the two-end hits of one layer of one event are grouped: side-by-side paddles fired
                 within 5 ns are one particle (group); hits in the order of falling signal.
    event tag    single     one two-end hit in every layer
                 adjacent   every layer one group, and a group of side-by-side paddles in one layer
                 multi      two groups or more in a layer: not side by side or not at the same time
                 partial    a layer without a two-end hit (it fired at one end only): the efficiency
                 one_layer  L0 kept the event only for its side-by-side two-end hits in one layer

Outputs (in the L1 folder):
    l1.root            tree 'hits' (one entry per hit of a track event: L0's columns and the physical
                       ones above), tree 'events' (one entry per track event: its tag, two-end and
                       one-end hits and groups per layer), and 'info'
    hits_summary.txt   events by tag, hits beyond the paddles' ends
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import math
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "common"))
import muon_common as mc  # noqa: E402

PHYSICAL = ("x", "y", "z", "u_meas", "sigma_u", "sx", "sy", "t_cross_ns", "sigma_t_ns", "hgeo", "hmip", "uamp")


def physical_hits(H, setup, calib):
    """The physical columns of every hit (PHYSICAL, outside, group) with this calibration."""
    n = len(H["t_ns"])
    out = {k: np.full(n, np.nan) for k in PHYSICAL}
    out["outside"] = np.zeros(n, dtype=np.int32)
    out["group"] = np.full(n, -1, dtype=np.int32)
    cal = calib["paddles"]
    mips = calib.get("channels", {})
    for p in setup.paddles:
        on = H["paddle"] == p.index
        c = cal.get(p.name, {})
        v = c.get("v_eff_cm_per_ns", setup.calibration["v_eff_cm_per_ns"])
        sig_t = c.get("tdiff_sigma_ns", setup.calibration["tdiff_sigma_ns"])
        sel = on & (H["kind"] == mc.HIT_AB)
        if sel.any():
            sig_u = mc.position_sigma(calib, p, setup)
            u = -0.5 * v * (H["tdiff_ns"][sel] - c.get("tdiff_offset_ns", 0.0))
            out["u_meas"][sel], out["sigma_u"][sel] = u, sig_u
            out["x"][sel], out["y"][sel], out["z"][sel] = p.point(u)
            along_x = p.axis == "x"
            out["sx"][sel] = sig_u if along_x else p.width / math.sqrt(12)
            out["sy"][sel] = p.width / math.sqrt(12) if along_x else sig_u
            out["outside"][sel] = (np.abs(u) > 0.5 * p.length + 3 * sig_u).astype(np.int32)
            out["t_cross_ns"][sel] = H["t_ns"][sel] - 0.5 * p.length / v - c.get("time_offset_ns", 0.0)
            out["sigma_t_ns"][sel] = 0.5 * sig_t
            hgeo = np.sqrt(H["hA"][sel] * H["hB"][sel])
            out["hgeo"][sel] = hgeo
            if c.get("mip_adc"):
                out["hmip"][sel] = hgeo / c["mip_adc"]
            if c.get("attenuation_cm"):
                ratio = np.log(H["hA"][sel] / H["hB"][sel]) - c.get("log_ratio_offset", 0.0)
                out["uamp"][sel] = 0.5 * c["attenuation_cm"] * ratio
        for kind, end in ((mc.HIT_A_ONLY, "A"), (mc.HIT_B_ONLY, "B")):
            one = on & (H["kind"] == kind)
            if not one.any():
                continue
            h = H[f"h{end}"][one]
            out["hgeo"][one] = h
            out["t_cross_ns"][one] = H["t_ns"][one]                 # the pulse time: position unknown
            out["sigma_t_ns"][one] = sig_t / math.sqrt(2)
            mip = mips.get(str(p.channels.get(end)), {}).get("mip_adc")
            if mip:
                out["hmip"][one] = h / mip
    return out


def tag_events(H, T, E, setup):
    """Groups of side-by-side hits (T['group']) and the tag of every event; returns the events table."""
    names = [layer.name for layer in setup.layers]
    n_ev = len(E["event"])
    row = {int(e): k for k, e in enumerate(E["event"])}
    ev_row = np.array([row[int(e)] for e in H["event"]], dtype=np.int64)
    ab = H["kind"] == mc.HIT_AB
    cols = {"event": E["event"].astype(np.int64), "t_ns": E["t_ns"].astype(np.float64),
            "duration_ns": E["duration_ns"].astype(np.float64), "n_hits": E["n_hits"].astype(np.int32),
            "keep": E["keep"].astype(np.int32), "n_layers_ab": E["n_layers_ab"].astype(np.int32)}
    n_groups = np.zeros((n_ev, len(names)), dtype=np.int32)
    for li, layer in enumerate(setup.layers):
        cols[f"n_ab_{layer.name}"] = E[f"n_ab_{layer.name}"].astype(np.int32)
        cols[f"n_one_{layer.name}"] = E[f"n_one_{layer.name}"].astype(np.int32)
        sel = np.where(ab & (H["layer"] == layer.index))[0]
        counts = np.bincount(ev_row[sel], minlength=n_ev)
        one = sel[counts[ev_row[sel]] == 1]
        T["group"][one] = 0
        n_groups[counts == 1, li] = 1
        several = sel[counts[ev_row[sel]] >= 2]
        order = np.argsort(ev_row[several], kind="stable")
        several = several[order]
        starts = np.r_[0, np.flatnonzero(np.diff(ev_row[several])) + 1] if len(several) else np.zeros(0, int)
        ends = np.r_[starts[1:], len(several)] if len(several) else np.zeros(0, int)
        for a, b in zip(starts, ends):
            idx = several[a:b].tolist()
            groups = mc.neighbour_groups(idx, H["paddle"], T["t_cross_ns"], T["hgeo"], setup)
            for g, members in enumerate(groups):
                T["group"][members] = g
            n_groups[ev_row[several[a]], li] = len(groups)
        cols[f"n_groups_{layer.name}"] = n_groups[:, li]
    n_ab = np.stack([cols[f"n_ab_{nm}"] for nm in names], axis=1)
    tag = np.full(n_ev, mc.TAG_SINGLE, dtype=np.int32)
    tag[(n_ab >= 2).any(axis=1) & (n_groups <= 1).all(axis=1)] = mc.TAG_ADJACENT
    tag[(n_ab == 0).any(axis=1)] = mc.TAG_PARTIAL
    tag[(n_groups >= 2).any(axis=1)] = mc.TAG_MULTI
    tag[cols["keep"] == mc.KEEP_NEIGHBOURS] = mc.TAG_ONE_LAYER
    cols["tag"] = tag
    cols["n_outside"] = np.bincount(ev_row, weights=T["outside"], minlength=n_ev).astype(np.int32)
    return cols


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", nargs="?", default=None,
                    help="The run: its folder, a file of it or its L0 / L1 folder (asked for if left out)")
    ap.add_argument("--out", default=None, help="L1 folder (default: the run's L1 folder, runNNNNN/L1)")
    ap.add_argument("--setup", default=None, help="Setup file (default: the one L0 used)")
    ap.add_argument("--calibration", default=None,
                    help="calibration.json to use (default: the one in the L1 folder)")
    args = ap.parse_args()
    l0 = mc.ask_analysis_folder(mc.l0_of(args.run) if args.run else None, mc.L0_FILE, "../L0/run_l0.py")
    out = os.path.realpath(os.path.expanduser(args.out)) if args.out else mc.level_of(l0, "L1")
    run(out, l0, args.setup, args.calibration)


def run(folder, l0, setup_path=None, calib_path=None):
    """Step 2 of L1 for one run (l0 = its L0 folder, folder = the L1 folder); returns the path of l1.root."""
    l0_path = mc.need_file(l0, mc.L0_FILE, "../L0/run_l0.py")
    info0 = mc.read_info(l0_path)
    setup = mc.setup_of(l0, setup_path)
    calib_path = os.path.abspath(calib_path) if calib_path else mc.need_file(folder, mc.CALIB_FILE, "calibrate.py")
    if not os.path.isfile(calib_path):
        sys.exit(f"ERROR: no such calibration file: {calib_path}")
    calib = mc.read_json(calib_path)
    H = mc.read_tree(l0_path, "hits")
    E = mc.read_tree(l0_path, "events")
    span_s = info0["span_ns"] * 1e-9

    lines = []

    def report(text=""):
        print(text)
        lines.append(text)

    report(f"L1 folder       : {folder}")
    report(f"L0 folder       : {l0}")
    report(f"Run             : {info0['run']} ({span_s:.3f} s)")
    report(f"Setup           : {setup.name}")
    report(f"Calibration     : {calib_path}" + ("" if os.path.dirname(calib_path) == os.path.abspath(folder)
                                                 else f" (from run {calib.get('info', {}).get('run', '?')})"))
    bar = mc.Progress("Hits", 3)
    T = physical_hits(H, setup, calib)
    bar.update(1, "physical hits")
    Ev = tag_events(H, T, E, setup)
    bar.update(1, "tags")
    hits = {**H, **T}
    hits = {k: (np.asarray(v, dtype=np.float64) if np.asarray(v).dtype.kind == "f" and k in PHYSICAL else
                np.asarray(v)) for k, v in hits.items()}
    path = os.path.join(folder, mc.L1_FILE)
    mc.write_tree(path, "hits", hits)
    mc.write_tree(path, "events", Ev, update=True)
    bar.update(1, "written")
    bar.close()

    n = len(Ev["event"])
    report()
    report(f"{n} track events (L0 kept them: hits in two layers or more, or side-by-side two-end hits in one layer), "
           f"{len(H['t_ns'])} hits ({int((H['kind'] == mc.HIT_AB).sum())} two-end, "
           f"{int((H['kind'] != mc.HIT_AB).sum())} one-end)")
    report("Events by tag:")
    counts = {}
    for code, name, text in mc.EVENT_TAGS:
        k = int((Ev["tag"] == code).sum())
        counts[name] = k
        report(f"  {name:<10}{k:>8}  {100 * k / max(n, 1):6.2f} %  {k / span_s:9.4f} Hz   {text}")
    trackable = int((Ev["n_layers_ab"] >= 2).sum())
    report(f"  with two-end hits in {'both layers' if len(setup.layers) == 2 else 'two layers or more'} "
           f"(the muon candidates of L2): {trackable}")
    report()
    report("Two-end hits of the track events beyond their paddle's end (as measured, from tA - tB):")
    ab = H["kind"] == mc.HIT_AB
    for p in setup.paddles:
        sel = ab & (H["paddle"] == p.index)
        if not sel.any():
            continue
        u = T["u_meas"][sel]
        beyond = int((np.abs(u) > 0.5 * p.length).sum())
        far = int(T["outside"][sel].sum())
        report(f"  {p.name:<8}{int(sel.sum()):>7} hits, {beyond:>6} beyond an end ({100 * beyond / sel.sum():5.1f} %), "
               f"{far:>5} more than 3 sigma beyond ({100 * far / sel.sum():5.2f} %); sigma_u {T['sigma_u'][sel][0]:.2f} cm")
    report()
    report("Nothing is corrected in L1: positions beyond the ends and the times are kept as measured (L2 uses them).")

    info = mc.stamp("L1")
    info.update({"run": info0["run"], "span_ns": info0["span_ns"], "setup": {"name": setup.name, "path": setup.path},
                 "l0_folder": l0, "calibration": calib_path, "n_events": n, "n_hits": int(len(H["t_ns"])),
                 "tags": counts, "trackable": trackable, "layers": [layer.name for layer in setup.layers],
                 "tag_codes": {name: code for code, name, _ in mc.EVENT_TAGS}})
    mc.write_info(path, info)
    with open(os.path.join(folder, "hits_summary.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved {path} and hits_summary.txt")
    return path


if __name__ == "__main__":
    main()
