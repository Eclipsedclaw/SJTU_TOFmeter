#!/usr/bin/env python3
"""
sim_signature.py  -  what a muon trident looks like in the top and middle layers, from the simulation

Reads TOFmeter simulation files with muon tridents (Geant4, the trees of SJTU_TOFmeter/simulation: /EventFilter 3
keeps the events with a trident) and prints, for the detectable tridents (the primary after its trident and
the produced mu+ and mu- each cross the top and the middle TOF), how many bars of each layer get more than the
threshold, side by side or apart, their energy (in MIP: 1.2 MeV, a vertical muon through 0.6 cm of plastic),
the time spread of a layer's bars, where the tridents happened, and the class each would get in the trident
selection (dense: one bar per layer with >= 2.5 MIP in both; candidate: two bars or more in a layer).

The default files are the searches of scripts/trident_views_lyso.sh in the simulation's work folder (the LYSO
setup with 10 cm of lead 20-30 cm above the top TOF, tridents made 1e5 times more often; 2026-11-07). The
simulation's bars are 4.0 cm apart, the real paddles 4.2 cm; it has no light, no thresholds, no timing.

Usage:
    python3 sim_signature.py
    python3 sim_signature.py /path/to/trident_*.root --threshold 0.5
"""

import argparse
import collections
import glob
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, os.pardir, "common"))
import muon_common as mc  # noqa: E402  (ROOT in batch mode)

DEFAULT = "/data/data/jiancheng/SJTU_TOFmeter-work/output/trident_views_lyso/jobs/search_*.root"
MIP_MEV = 1.2          # a vertical muon through 0.6 cm of plastic scintillator
TRIDENT_PROCESS = 49   # tmu_proc of a muon made by a trident


def side_by_side(ids):
    ids = sorted(set(ids))
    return all(b - a == 1 for a, b in zip(ids, ids[1:]))


def read(files, threshold):
    rows = []
    for path in files:
        f = mc.ROOT.TFile.Open(path)
        if not f or f.IsZombie():
            sys.exit(f"ERROR: cannot open {path}")
        tree = f.Get("events")
        for ev in tree:
            pair = [int(ev.tmu_st[i]) for i in range(len(ev.tmu_proc)) if int(ev.tmu_proc[i]) == TRIDENT_PROCESS]
            detectable = (int(ev.prim_st) & 3) == 3 and len(pair) == 2 and all((s & 3) == 3 for s in pair)
            bars = [(int(ev.bar_st[i]), int(ev.bar_id[i]), float(ev.bar_e[i]), float(ev.bar_t[i]))
                    for i in range(len(ev.bar_st)) if ev.bar_e[i] > threshold]
            rows.append({"detectable": detectable, "z": float(ev.tri_z[0]) if len(ev.tri_z) else np.nan,
                         "top": [b for b in bars if b[0] == 0], "mid": [b for b in bars if b[0] == 1]})
        f.Close()
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("files", nargs="*", help=f"Simulation files (default: {DEFAULT})")
    ap.add_argument("--threshold", type=float, default=0.5, help="Bar energy counted as a hit, MeV (default 0.5)")
    ap.add_argument("--dense-min-mip", type=float, default=2.5, help="As the selection's dense_min_mip (2.5)")
    args = ap.parse_args()
    files = sorted(sum((glob.glob(p) for p in (args.files or [DEFAULT])), []))
    if not files:
        sys.exit(f"ERROR: no files: {' '.join(args.files or [DEFAULT])}")
    rows = read(files, args.threshold)
    det = [r for r in rows if r["detectable"]]
    print(f"{len(files)} files, {len(rows)} trident events, {len(det)} detectable "
          f"(the three muons through the top and the middle TOF); bars above {args.threshold:g} MeV")
    if not det:
        return
    pat = collections.Counter()
    for r in det:
        key = []
        for layer in ("top", "mid"):
            ids = [b[1] for b in r[layer]]
            n = len(set(ids))
            key.append(f"{n}" + ("" if n < 2 else (" side by side" if side_by_side(ids) else " apart")))
        pat[tuple(key)] += 1
    print(f"\n  {'top layer':<18}{'middle layer':<18}{'tridents':>9}")
    for (t, m), n in sorted(pat.items(), key=lambda kv: -kv[1]):
        print(f"  {t:<18}{m:<18}{n:>9}  ({100 * n / len(det):.0f} %)")
    one = [r for r in det if len(r["top"]) == 1 and len(r["mid"]) == 1]
    multi = [r for r in det if len({b[1] for b in r["top"]}) > 1 or len({b[1] for b in r["mid"]}) > 1]
    dense = [r for r in one if all(sum(b[2] for b in r[k]) / MIP_MEV >= args.dense_min_mip for k in ("top", "mid"))]
    print(f"\none bar in each layer: {len(one)} ({100 * len(one) / len(det):.0f} %), of them >= "
          f"{args.dense_min_mip:g} MIP in both (class dense): {len(dense)}")
    print(f"two bars or more in a layer (class candidate): {len(multi)} ({100 * len(multi) / len(det):.0f} %)")
    for layer, name in (("top", "top"), ("mid", "middle")):
        total = np.array([sum(b[2] for b in r[layer]) for r in det if r[layer]]) / MIP_MEV
        spread = [max(b[3] for b in r[layer]) - min(b[3] for b in r[layer]) for r in det if len(r[layer]) > 1]
        line = (f"{name:<7}: signal of the layer median {np.median(total):.1f} MIP (16-84 %: "
                f"{np.percentile(total, 16):.1f}-{np.percentile(total, 84):.1f})")
        if spread:
            line += f"; time spread of its bars median {mc.to_ps(np.median(spread)):.0f} ps"
        print(line)
    z = np.array([r["z"] for r in det])
    print(f"vertex height (cm, the simulation's frame; top TOF at 70.1): median {np.median(z):.1f}, "
          f"range {np.min(z):.1f}-{np.max(z):.1f}")


if __name__ == "__main__":
    main()
