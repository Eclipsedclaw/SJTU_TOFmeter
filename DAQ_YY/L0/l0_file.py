#!/usr/bin/env python3
"""
l0_file.py  -  L0 step 3 of the paddle muon analysis: the L0 data file

Keeps what the next levels need from L0's full intermediate files (work/pulses.root
of step 1, work/events.root of step 2) and writes it to l0.root in the L0 folder.
Almost every event of a run is one end of one paddle (noise, radioactivity); the
next levels need the track events, the run's numbers, and the tA - tB of every
muon that crossed a paddle (for the paddles' calibration). l0.root holds:

    events     the track events: every event with hits (either end) in two layers or
               more (keep bit 1: a particle crossed the setup; also the events where
               one layer fired at one end only, which the efficiency needs), and the
               events with two-end hits in two paddles side by side of one layer
               (keep bit 2: the board offsets check of L1). Event numbers stay those
               of the full list of the run, so they name the same event everywhere.
    hits       every hit of those events, two-end and one-end, as in step 2; pulseA and
               pulseB point into the pulses tree below
    pulses     the pulses of those hits, every column of step 1; channel and entry point
               to the raw record (the event pictures read its waveform from the raw file)
    edges      EVERY two-end hit of the run, in a few columns: paddle, tdiff_ns, hA, hB,
               flags (flagsA | flagsB), tdiff_cfd_ns (tA - tB from the 20 % crossings).
               L1 fits the tA - tB edges of all muons crossing a paddle: the hits of
               tracks alone are about 10 x fewer and thin out near the paddle ends
    channels   one entry per channel: records, pulses used, rate, DAQ threshold, baseline
               noise (median and 68 % range), dead time, flagged waveforms
    paddles    one entry per paddle: pulses at each end, two-end and one-end hits, rate
    templates, shapes   each channel's rising-edge template and mean pulse shape (step 1)
    info       the run: its files, start, length, setup and settings; the totals (records,
               triggers = distinct trigger time tags, pulses, hits, events by layers),
               the coincidences with the numbers expected by chance, and what was kept

Usage:
    python3 l0_file.py                         # asks for the L0 folder
    python3 l0_file.py /path/to/run00073/L0
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "common"))
import muon_common as mc  # noqa: E402

# columns of the full files that are not needed after L0 (the pulse tests' raw numbers stay in pulses)
EDGE_COLUMNS = ("paddle", "tdiff_ns", "hA", "hB", "flags", "tdiff_cfd_ns")


def neighbour_events(H, setup, n_events):
    """Events with two-end hits in two paddles side by side of one layer (any time apart: the board offsets
    check of L1 takes them all, as it always did)."""
    ab = np.where(H["kind"] == mc.HIT_AB)[0]
    ev = H["event"][ab]
    several = np.bincount(ev, minlength=n_events) >= 2
    sel = ab[several[ev]]
    out = np.zeros(n_events, dtype=bool)
    if not len(sel):
        return out
    pairs = {(p.index, q.index) for p in setup.paddles for q in setup.paddles if p.neighbours(q)}
    order = np.argsort(H["event"][sel], kind="stable")
    sel = sel[order]
    ev = H["event"][sel]
    starts = np.r_[0, np.flatnonzero(np.diff(ev)) + 1]
    ends = np.r_[starts[1:], len(sel)]
    pad = H["paddle"][sel]
    for a, b in zip(starts, ends):
        ps = pad[a:b]
        if any((int(ps[i]), int(ps[j])) in pairs for i in range(len(ps)) for j in range(i + 1, len(ps))):
            out[ev[a]] = True
    return out


def channel_table(P, pinfo, setup):
    """One entry per channel of the run: its numbers from step 1 and its baseline noise."""
    chids = sorted(int(k) for k in pinfo["channels"])
    cols = {k: [] for k in ("channel", "board", "paddle", "end", "records", "used", "rate_hz", "threshold",
                            "positive", "noise_median_adc", "noise_p16_adc", "noise_p84_adc", "dead_percent",
                            "median_height_adc", "fit_percent")}
    cols.update({f"flag_{name}": [] for _, name, _ in mc.PULSE_FLAGS})
    ends = {chid: (p.index, end) for p in setup.paddles for end, chid in p.channels.items()}
    for chid in chids:
        c = pinfo["channels"][str(chid)]
        r = P["baseline_rms"][P["channel"] == chid]
        q = np.percentile(r, [16, 50, 84]) if len(r) else [np.nan] * 3
        pad, end = ends.get(chid, (-1, "?"))
        t = c.get("timing") or {}
        cols["channel"].append(chid)
        cols["board"].append(mc.channel_board(chid))
        cols["paddle"].append(pad)
        cols["end"].append({"A": 0, "B": 1}.get(end, -1))
        cols["records"].append(c["records"])
        cols["used"].append(c["used"])
        cols["rate_hz"].append(c["rate_hz"])
        cols["threshold"].append(c["threshold"] if c["threshold"] is not None else -1)
        cols["positive"].append(1 if c["positive"] else 0)
        cols["noise_p16_adc"].append(q[0])
        cols["noise_median_adc"].append(q[1])
        cols["noise_p84_adc"].append(q[2])
        cols["dead_percent"].append(c["dead_percent"])
        cols["median_height_adc"].append(c["median_height"] if c["median_height"] is not None else np.nan)
        cols["fit_percent"].append(100.0 * t["fitted"] / max(t["with_crossing"], 1) if t.get("status") == "fitted"
                                   else np.nan)
        for _, name, _ in mc.PULSE_FLAGS:
            cols[f"flag_{name}"].append(c["flags"][name])
    ints = {"channel", "board", "paddle", "end", "records", "used", "threshold", "positive"} | \
        {f"flag_{name}" for _, name, _ in mc.PULSE_FLAGS}
    return {k: np.array(v, dtype=np.int32 if k in ints else np.float64) for k, v in cols.items()}


def paddle_table(einfo, setup):
    cols = {k: [] for k in ("paddle", "layer", "pulses_A", "pulses_B", "AB", "A_only", "B_only", "AB_rate_hz")}
    for p in setup.paddles:
        c = einfo["paddles"].get(p.name, {})
        cols["paddle"].append(p.index)
        cols["layer"].append(p.layer.index)
        for k in ("pulses_A", "pulses_B", "AB", "A_only", "B_only"):
            cols[k].append(int(c.get(k, 0)))
        cols["AB_rate_hz"].append(float(c.get("AB_rate_hz", np.nan)))
    return {k: np.array(v, dtype=np.float64 if k == "AB_rate_hz" else np.int32) for k, v in cols.items()}


def triggers(P):
    """The DAQ's trigger count per board: distinct trigger time tags (records of one board in the same 2 ns tick
    share one)."""
    return {int(b): int(len(np.unique(P["ttt"][P["board"] == b]))) for b in np.unique(P["board"])}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", nargs="?", default=None, help="L0 folder with work/ (asked for if left out)")
    ap.add_argument("--setup", default=None, help="Setup file (default: the one step 1 used)")
    args = ap.parse_args()
    folder = mc.ask_analysis_folder(args.folder, os.path.join(mc.WORK_DIR, mc.EVENTS_FILE), "build_events.py")
    run(folder, args.setup)


def run(folder, setup_path=None):
    """Step 3 for one L0 folder; returns the path of l0.root."""
    pp = mc.need_file(folder, os.path.join(mc.WORK_DIR, mc.PULSES_FILE), "extract_pulses.py")
    ep = mc.need_file(folder, os.path.join(mc.WORK_DIR, mc.EVENTS_FILE), "build_events.py")
    pinfo, einfo = mc.read_info(pp), mc.read_info(ep)
    setup = mc.setup_of(folder, setup_path)
    names = [layer.name for layer in setup.layers]
    bar = mc.Progress("L0 file", 5)

    E = mc.read_tree(ep, "events")
    H = mc.read_tree(ep, "hits")
    n_ev = len(E["event"])
    fired = sum((((E[f"n_ab_{nm}"] + E[f"n_one_{nm}"]) > 0).astype(np.int32)) for nm in names)
    keep = np.where(fired >= 2, mc.KEEP_LAYERS, 0).astype(np.int32)
    keep |= np.where(neighbour_events(H, setup, n_ev), mc.KEEP_NEIGHBOURS, 0).astype(np.int32)
    bar.update(1, "events kept")

    # every two-end hit of the run: the edge table
    P = mc.read_tree(pp, "pulses")
    ab = H["kind"] == mc.HIT_AB
    ia, ib = H["pulseA"][ab], H["pulseB"][ab]
    edges = {"paddle": H["paddle"][ab].astype(np.int32), "tdiff_ns": H["tdiff_ns"][ab].astype(np.float64),
             "hA": H["hA"][ab].astype(np.float32), "hB": H["hB"][ab].astype(np.float32),
             "flags": (H["flagsA"][ab] | H["flagsB"][ab]).astype(np.int32)}
    if pinfo.get("pulse_settings", {}).get("timing") == "fit":     # the same hits timed with the crossings
        shift = (P["edge_cfd"] - P["edge"]) * mc.NS_PER_SAMPLE
        edges["tdiff_cfd_ns"] = H["tdiff_ns"][ab] + shift[ia] - shift[ib]
    else:
        edges["tdiff_cfd_ns"] = np.full(int(ab.sum()), np.nan)
    trig = triggers(P)
    totals = {"records": int(len(P["ttt"])), "triggers": int(sum(trig.values())),
              "triggers_per_board": {str(b): n for b, n in trig.items()},
              "pulses_used": int(((P["flags"] & mc.REJECT_MASK) == 0).sum()), "hits": int(len(H["t_ns"])),
              "two_end_hits": int(ab.sum()), "events": int(n_ev)}
    chan = channel_table(P, pinfo, setup)
    bar.update(1, "edge table")

    # the kept events, their hits and their pulses
    ek = keep > 0
    Ek = {k: v[ek] for k, v in E.items()}
    Ek["keep"] = keep[ek]
    hk = ek[H["event"]]
    Hk = {k: v[hk] for k, v in H.items()}
    used = np.unique(np.concatenate([Hk["pulseA"][Hk["pulseA"] >= 0], Hk["pulseB"][Hk["pulseB"] >= 0]]))
    Pk = {k: v[used] for k, v in P.items()}
    for end in ("A", "B"):
        idx = Hk[f"pulse{end}"]
        Hk[f"pulse{end}"] = np.where(idx >= 0, np.searchsorted(used, np.maximum(idx, 0)), -1).astype(np.int64)
    del P, H, E
    bar.update(1, "kept events")

    path = os.path.join(folder, mc.L0_FILE)
    mc.write_tree(path, "events", Ek)
    mc.write_tree(path, "hits", Hk, update=True)
    mc.write_tree(path, "pulses", Pk, update=True)
    mc.write_tree(path, "edges", edges, update=True)
    mc.write_tree(path, "channels", chan, update=True)
    mc.write_tree(path, "paddles", paddle_table(einfo, setup), update=True)
    for tree in ("templates", "shapes"):
        f = mc.open_root(pp)
        has = bool(f.Get(tree))
        f.Close()
        if has:
            mc.write_tree(path, tree, mc.read_tree(pp, tree), update=True)
    bar.update(1, "written")

    kept = {"rule": "events with hits (either end) in two layers or more (keep 1), or with two-end hits in two "
                    "paddles side by side of one layer (keep 2)",
            "events": int(ek.sum()), "events_layers": int(((keep & mc.KEEP_LAYERS) != 0).sum()),
            "events_neighbours_only": int((keep == mc.KEEP_NEIGHBOURS).sum()), "hits": int(hk.sum()),
            "pulses": int(len(used)), "edges": int(len(edges["paddle"]))}
    info = {**pinfo, **einfo}
    info.update(mc.stamp("L0"))
    info.update({"steps": {"extract_pulses": {k: pinfo[k] for k in ("step", "version", "created")},
                           "build_events": {k: einfo[k] for k in ("step", "version", "created")}},
                 "totals": totals, "kept": kept, "layers": names})
    mc.write_info(path, info)
    bar.update(1, "info")
    bar.close()
    span_s = info["span_ns"] * 1e-9
    print(f"Kept {kept['events']} of {n_ev} events ({100 * kept['events'] / max(n_ev, 1):.2f} %: "
          f"{kept['events_layers']} with hits in two layers or more, {kept['events_neighbours_only']} more with "
          f"side-by-side two-end hits in one layer), {kept['hits']} hits, {kept['pulses']} pulses; "
          f"edge table: {kept['edges']} two-end hits; {totals['triggers']} triggers in {span_s:.1f} s")
    print(f"Saved {path} ({os.path.getsize(path) / 2 ** 20:.1f} MiB)")
    return path


if __name__ == "__main__":
    main()
