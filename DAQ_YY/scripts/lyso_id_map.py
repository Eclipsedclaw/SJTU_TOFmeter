#!/usr/bin/env python3
"""
lyso_id_map.py

The reference crystal ID map of the LYSO panel (20 x 20 crystals read out at its four corners P, Q, R, S): where
each crystal's spot lies in the 512 x 512 PQRS flood map. Made once from many runs (the summed flood map), saved as
an editable CSV next to the setup file, and used by pqrs_area.py for every run of that setup, so a crystal has the
same ID in every run.

Only the crystals seen in the flood map get a spot. The corner crystals and the outer rings are missing: their far
corner stays below the trigger threshold, so their events never have all four corners (2026-12-12, runs 118/131/133).
The script does not force 400 spots (the MATLAB PQRS_area.m does, and then splits spots in the middle).

Steps:
  1. Flood map: the complete events (all four corners, clean) with s > en_min of the runs' LYSO/pqrs/lyso_events.root
     (pqrs_area.py must have run on them), summed; en_min = en_max / 10 as in pqrs_area.py.
  2. Spots: the map smoothed with sigma 1.5 bins; a spot is the highest bin within 11 x 11 bins that stands out
     from its surroundings (smoothed map / the map smoothed with sigma 6 > 1.15) and has at least 10 % of the
     median density of the filled bins; its centre = the count-weighted mean of the bins within 5 bins.
  3. Lattice: from the spot nearest the map centre, the neighbouring sites (row +-1, col +-1) are filled best first:
     each empty site is predicted from its lattice neighbours (a row neighbour + a column neighbour - their common
     diagonal neighbour; else straight on), and the site whose nearest free spot is closest to its prediction
     (relative to the spot spacing, < 0.45) is filled first.
  4. Global check: a smooth polynomial (degree 4 in row and col) is fitted to the inner 12 x 12 sites of step 3,
     predicted for every site, and the sites are matched one to one to the spots with the least total squared
     distance (a site farther than 0.45 spacings from every spot stays empty); fit and match are repeated with all
     the matched sites. This fixes the outer rows where the local steps jump.
  5. Numbering on the panel: row and col 1..20 such that the map centre (X = Y = 0, the middle of the panel for equal
     corner gains) lies between rows 10 and 11 and between columns 10 and 11 (row along xx, col along yy, as
     pqrs_area.py: crystal = (row - 1) x 20 + col). The summary gives how far the centre is from that (in crystal
     spacings) and whether the seen rows and columns are symmetric.

Editing by hand: the CSV has one line per crystal with a spot (crystal,row,col,xx,yy,events,source). Move a spot
(change xx, yy), add a crystal (a new line) or remove one (delete its line), and set source to 'hand'. Then
    python3 lyso_id_map.py 109-118 --check       # plots and summary of the edited file (nothing is searched again)
and rerun pqrs_area.py (and the LYSO steps after it). The file is never overwritten without --force (which keeps a
dated copy of the old file next to it).

Usage (ROOT's environment, /usr/bin/python3):
    python3 lyso_id_map.py 109-118                 # build setups/<setup>_lyso_id_map.csv from runs 109-118
    python3 lyso_id_map.py 109-118 --check         # only the plots and summary of the existing file
    python3 lyso_id_map.py 109-118 --force         # build again (the old file is kept as <name>.<date>.bak)
Options: --setup FILE, --out FILE (the CSV), --plots DIR, --en-min (ADC x ns).

Output:
    setups/<setup>_lyso_id_map.csv        the ID map (or --out)
    <data>/combined/<runs>/LYSO/id_map/   (or --plots)
        id_map_summary.txt   the numbers
        id_map_spots.png     the summed flood map with the spots, the lattice and the row / column numbers
        id_map_cells.png     the map with each crystal's cell (as pqrs_area.py assigns events)
        id_map_panel.png     the 20 x 20 panel: events per crystal with a spot (blank: no spot)
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import datetime
import heapq
import math
import shutil
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import pqrs_area as pa  # noqa: E402  (its flood-map plots, the ID map reader, muon_common)
mc = pa.mc

VERSION = "1.0.0"
NPIX, MAP = pa.NPIX, pa.MAP
SMOOTH, BACKGROUND, BOX, CONTRAST, DENSITY = 1.5, 6.0, 11, 1.15, 0.10   # step 2
CENTROID_R = 5
TOL = 0.45                 # steps 3, 4: a spot belongs to a site closer than this x the spot spacing
DEGREE = 4                 # step 4
INNER = 6                  # step 4: the first fit uses the sites within +-6 of the centre (12 x 12)
ITERATIONS = 4


# =====================================================================
# 1. the summed flood map
# =====================================================================

def flood_map(runs, en_min_given):
    s_all, xx_all, yy_all, used = [], [], [], []
    for folder in runs:
        path = os.path.join(mc.level_dir(folder, "LYSO"), "pqrs", "lyso_events.root")
        if not os.path.exists(path):
            sys.exit(f"ERROR: no {path}: run pqrs_area.py on {os.path.basename(os.path.normpath(folder))} first")
        d = mc.ROOT.RDataFrame("events", path).Filter("complete == 1").AsNumpy(["s", "xx", "yy"])
        s_all.append(np.asarray(d["s"], np.float64))
        xx_all.append(np.asarray(d["xx"], np.int64))
        yy_all.append(np.asarray(d["yy"], np.int64))
        used.append(path)
    s, xx, yy = np.concatenate(s_all), np.concatenate(xx_all), np.concatenate(yy_all)
    good = np.isfinite(s) & (s > 0)
    en_max = pa.nice_up(float(np.percentile(s[good], pa.EN_PERCENTILE))) if good.any() else 1.0
    en_min = en_min_given if en_min_given is not None else en_max / 10
    ok = good & (s > en_min) & (xx >= 0) & (yy >= 0) & (xx < MAP) & (yy < MAP)
    M = np.bincount(xx[ok] * MAP + yy[ok], minlength=MAP * MAP).reshape(MAP, MAP)
    return M, en_min, int(len(s)), int(ok.sum()), used


# =====================================================================
# 2. spots
# =====================================================================

def find_spots(M):
    """Spot centres (xx, yy, events within CENTROID_R bins) of the flood map M, any number of them."""
    from scipy import ndimage as ndi
    Mf = M.astype(np.float64)
    g1 = ndi.gaussian_filter(Mf, SMOOTH, mode="nearest")
    gw = ndi.gaussian_filter(Mf, BACKGROUND, mode="nearest")
    contrast = g1 / np.maximum(gw, 1e-9)
    nmin = DENSITY * float(np.median(g1[Mf > 0])) if (Mf > 0).any() else 1.0
    peak = (g1 == ndi.maximum_filter(g1, size=BOX, mode="nearest")) & (contrast > CONTRAST) & (g1 > nmin)
    r = CENTROID_R
    dy, dx = np.mgrid[-r:r + 1, -r:r + 1]
    disk = dx ** 2 + dy ** 2 <= r * r
    out = []
    for a, b in zip(*np.nonzero(peak)):
        a0, a1, b0, b1 = max(a - r, 0), min(a + r + 1, MAP), max(b - r, 0), min(b + r + 1, MAP)
        w = Mf[a0:a1, b0:b1] * disk[a0 - a + r:a1 - a + r, b0 - b + r:b1 - b + r]
        if w.sum() <= 0:
            continue
        ra, cb = np.mgrid[a0:a1, b0:b1]
        out.append((float((w * ra).sum() / w.sum()), float((w * cb).sum() / w.sum()), float(w.sum())))
    return np.array(out).reshape(-1, 3), nmin


# =====================================================================
# 3. lattice, grown from the centre
# =====================================================================

def grow(pos):
    """Lattice sites (i, j) relative to the spot nearest the map centre -> spot index, best first."""
    seed = int(np.argmin(np.hypot(pos[:, 0] - MAP / 2 + 0.5, pos[:, 1] - MAP / 2 + 0.5)))
    d = pos - pos[seed]
    dist = np.hypot(d[:, 0], d[:, 1])
    dist[seed] = np.inf
    near = np.argsort(dist)[:8]
    er = d[near][np.argmax(np.abs(d[near, 0]) - np.abs(d[near, 1]))]
    er = er if er[0] > 0 else -er                                   # +row: +xx
    ec = d[near][np.argmax(np.abs(d[near, 1]) - np.abs(d[near, 0]))]
    ec = ec if ec[1] > 0 else -ec                                   # +col: +yy
    node = {(0, 0): seed}
    free = np.ones(len(pos), dtype=bool)
    free[seed] = False
    dirs = ((1, 0), (-1, 0), (0, 1), (0, -1))

    def step(n, di, dj):
        back = (n[0] - di, n[1] - dj)
        if back in node:
            return pos[node[n]] - pos[node[back]]
        acc = [pos[node[(a + di, c + dj)]] - pos[k] for (a, c), k in node.items()
               if (a + di, c + dj) in node and abs(a - n[0]) + abs(c - n[1]) <= 2]
        if acc:
            return np.mean(acc, axis=0)
        base = er if di else ec
        return base if di + dj > 0 else -base

    while True:
        best = None
        for t in {(a + di, c + dj) for (a, c) in node for di, dj in dirs} - set(node):
            preds, scales = [], []
            for di in (1, -1):                       # parallelogram: row neighbour + column neighbour - diagonal
                for dj in (1, -1):
                    n1, n2, dg = (t[0] - di, t[1]), (t[0], t[1] - dj), (t[0] - di, t[1] - dj)
                    if n1 in node and n2 in node and dg in node:
                        preds.append(pos[node[n1]] + pos[node[n2]] - pos[node[dg]])
                        scales.append(0.5 * (np.hypot(*(pos[node[n1]] - pos[node[dg]])) +
                                             np.hypot(*(pos[node[n2]] - pos[node[dg]]))))
            quality = 1.0
            if not preds:                            # straight on from each lattice neighbour
                for di, dj in dirs:
                    n = (t[0] - di, t[1] - dj)
                    if n in node:
                        st = step(n, di, dj)
                        preds.append(pos[node[n]] + st)
                        scales.append(float(np.hypot(*st)))
                quality = 1.3 if len(preds) >= 2 else 1.6
            pr, sc = np.mean(preds, axis=0), float(np.mean(scales))
            dd = np.hypot(pos[:, 0] - pr[0], pos[:, 1] - pr[1])
            dd[~free] = np.inf
            k = int(np.argmin(dd))
            if dd[k] / sc < TOL and (best is None or dd[k] / sc * quality < best[0]):
                best = (dd[k] / sc * quality, t, k)
        if best is None:
            return node
        node[best[1]] = best[2]
        free[best[2]] = False


# =====================================================================
# 4. global fit and one-to-one matching
# =====================================================================

def design(i, j, deg=DEGREE):
    u, v = np.asarray(i, np.float64) / 10.0, np.asarray(j, np.float64) / 10.0
    return np.column_stack([u ** a * v ** b for a in range(deg + 1) for b in range(deg + 1 - a)])


def fit_lattice(node, pos):
    ij = np.array(list(node.keys()))
    k = np.array(list(node.values()))
    A = design(ij[:, 0], ij[:, 1])
    cx = np.linalg.lstsq(A, pos[k, 0], rcond=None)[0]
    cy = np.linalg.lstsq(A, pos[k, 1], rcond=None)[0]
    return cx, cy, np.hypot(A @ cx - pos[k, 0], A @ cy - pos[k, 1])


def match(node, pos, span=12):
    """Refit and rematch the lattice (sites -span..span-1 around the seed); returns the sites and the last fit."""
    from scipy.optimize import linear_sum_assignment
    n_side = 2 * span
    I, J = np.meshgrid(np.arange(-span, span), np.arange(-span, span), indexing="ij")
    I, J = I.ravel(), J.ravel()
    cur = {k: v for k, v in node.items() if max(abs(k[0] + 0.5), abs(k[1] + 0.5)) <= INNER}
    log = []
    for it in range(ITERATIONS):
        cx, cy, res = fit_lattice(cur, pos)
        A = design(I, J)
        G = np.stack([A @ cx, A @ cy], axis=1).reshape(n_side, n_side, 2)
        sp = np.full((n_side, n_side), np.nan)
        for a in range(n_side):
            for b in range(n_side):
                nb = [G[a + da, b + db] for da, db in ((1, 0), (-1, 0), (0, 1), (0, -1))
                      if 0 <= a + da < n_side and 0 <= b + db < n_side]
                sp[a, b] = np.mean([np.hypot(*(G[a, b] - q)) for q in nb])
        cut = (TOL * sp.ravel()) ** 2
        px, py = G[..., 0].ravel(), G[..., 1].ravel()
        d2 = (px[:, None] - pos[None, :, 0]) ** 2 + (py[:, None] - pos[None, :, 1]) ** 2
        big = 1e12
        C = np.where(d2 < cut[:, None], d2, big)
        dummy = np.full((len(I), len(I)), big)
        np.fill_diagonal(dummy, cut)
        r, c = linear_sum_assignment(np.hstack([C, dummy]))
        cur = {(int(I[a]), int(J[a])): int(b) for a, b in zip(r, c) if b < len(pos) and C[a, b] < big}
        log.append(f"iteration {it + 1}: fit on the sites so far (residual median {np.median(res):.1f}, max "
                   f"{res.max():.1f} bins), {len(cur)} sites matched")
    cx, cy, res = fit_lattice(cur, pos)
    return cur, (cx, cy), res, log


def centre_on_lattice(coef, i0=0.0, j0=0.0):
    """The lattice coordinates (i, j) of the map centre: Newton on the fitted polynomial."""
    cx, cy = coef
    target = np.array([MAP / 2 - 0.5, MAP / 2 - 0.5])
    ij = np.array([i0, j0], np.float64)
    for _ in range(30):
        A = design([ij[0]], [ij[1]])
        f = np.array([(A @ cx)[0], (A @ cy)[0]]) - target
        h = 1e-4
        Ai, Aj = design([ij[0] + h], [ij[1]]), design([ij[0]], [ij[1] + h])
        Jm = np.array([[((Ai @ cx)[0] - (A @ cx)[0]) / h, ((Aj @ cx)[0] - (A @ cx)[0]) / h],
                       [((Ai @ cy)[0] - (A @ cy)[0]) / h, ((Aj @ cy)[0] - (A @ cy)[0]) / h]])
        stepv = np.linalg.solve(Jm, f)
        ij -= stepv
        if np.abs(stepv).max() < 1e-6:
            break
    return ij


# =====================================================================
# output
# =====================================================================

def write_csv(path, rows, head):
    with open(path, "w", encoding="utf-8") as f:
        for h in head:
            f.write(f"# {h}\n")
        f.write("crystal,row,col,xx,yy,events,source\n")
        for r in sorted(rows, key=lambda t: (t[0], t[1])):
            f.write(f"{(r[0] - 1) * NPIX + r[1]},{r[0]},{r[1]},{r[2]:.2f},{r[3]:.2f},{r[4]:.0f},auto\n")


def plot_panel(idm, counts, path, foot, sub):
    v = np.full((NPIX, NPIX), np.nan)
    v[idm.row - 1, idm.col - 1] = counts
    pa.plot_crystal_map(v, path, "LYSO crystals with a spot in the ID map: events per crystal", sub, "events",
                        lambda x: f"{x / 1000:.1f}k" if x >= 1000 else f"{x:.0f}",
                        "Complete events with s > en_min in each crystal's cell (as pqrs_area.py assigns them). Blank: "
                        "no spot in the flood map (the corners and the outer rings: their far corner stays below the "
                        "trigger threshold).", foot)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[1], formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("runs", nargs="+", help="runs: numbers, ranges (109-118), comma lists or run folders")
    ap.add_argument("--setup", help="setup file (default: the one valid for the first run's date)")
    ap.add_argument("--out", help="the ID map file (default: setups/<setup>_lyso_id_map.csv)")
    ap.add_argument("--plots", help="folder of the plots (default <data>/combined/<runs>/LYSO/id_map)")
    ap.add_argument("--en-min", type=float, help="flood-map cut on s, ADC x ns (default en_max / 10, as pqrs_area.py)")
    ap.add_argument("--check", action="store_true", help="only plots and summary of the existing ID map file")
    ap.add_argument("--force", action="store_true", help="build again over an existing file (a dated copy is kept)")
    args = ap.parse_args()
    try:
        runs = mc.parse_runs(args.runs)
    except ValueError as err:
        sys.exit(f"ERROR: {err}")
    files = mc.run_files(runs[0]).files
    setup = mc.choose_setup(args.setup, files[0])
    out = os.path.abspath(args.out) if args.out else os.path.splitext(setup.path)[0] + pa.ID_MAP_SUFFIX
    if not args.check and os.path.exists(out) and not args.force:
        sys.exit(f"ERROR: {out} exists (maybe edited by hand). --check shows it; --force builds it again "
                 "(the old file is kept as a dated copy)")
    if args.check and not os.path.exists(out):
        sys.exit(f"ERROR: no {out} to check; build it first (without --check)")
    name = mc.combined_name(runs)
    plots = os.path.abspath(args.plots) if args.plots else mc.combined_out(runs, "LYSO/id_map", None)
    os.makedirs(plots, exist_ok=True)
    print(f"Flood map of {len(runs)} run(s) ({name}) from their lyso_events.root")
    M, en_min, n_complete, n_map, used = flood_map(runs, args.en_min)
    print(f"  {n_complete:,} complete events, {n_map:,} with s > {en_min:.0f} in the map")
    lines = [f"lyso_id_map.py {VERSION}, {datetime.datetime.now():%Y-%m-%d %H:%M:%S}",
             f"Setup {os.path.basename(setup.path)}; ID map {out}", "",
             f"Flood map: runs {name}, {n_complete:,} complete events, {n_map:,} with s > {en_min:.0f} ADC x ns"]
    if not args.check:
        spots, nmin = find_spots(M)
        pos = spots[:, :2]
        print(f"  {len(spots)} spots")
        node = grow(pos)
        sites, coef, res, log = match(node, pos)
        ci, cj = centre_on_lattice(coef)
        oi, oj = int(round(10.5 - ci)), int(round(10.5 - cj))
        rows = [(i + oi, j + oj, pos[k, 0], pos[k, 1], spots[k, 2]) for (i, j), k in sites.items()]
        outside = [r for r in rows if not (1 <= r[0] <= NPIX and 1 <= r[1] <= NPIX)]
        rows = [r for r in rows if 1 <= r[0] <= NPIX and 1 <= r[1] <= NPIX]
        unused = len(spots) - len(sites)
        rr, cc = np.array([r[0] for r in rows]), np.array([r[1] for r in rows])
        off = (10.5 - ci - oi, 10.5 - cj - oj)
        lines += [f"Spots (step 2): {len(spots)} (smoothing {SMOOTH} bins, contrast > {CONTRAST}, density > {nmin:.1f} "
                  f"events per bin)",
                  f"Lattice (step 3, grown from the centre): {len(node)} sites"] + [f"  {t}" for t in log] + [
                  f"Matched (step 4): {len(sites)} sites; spots on no site: {unused}; fit residual median "
                  f"{np.median(res):.1f}, max {res.max():.1f} bins",
                  f"Numbering (step 5): map centre at lattice row {ci + oi:.2f}, col {cj + oj:.2f} (10.5 = between "
                  f"crystals 10 and 11; off by {off[0]:+.2f}, {off[1]:+.2f} crystal spacings)",
                  f"  rows seen {rr.min()}..{rr.max()}, cols seen {cc.min()}..{cc.max()} "
                  f"({'symmetric' if rr.min() + rr.max() == 21 and cc.min() + cc.max() == 21 else 'NOT symmetric: check the numbering'})"]
        if max(abs(off[0]), abs(off[1])) > 0.3:
            lines.append("  WARNING: the map centre is not between four crystals: the numbering may be one off; "
                         "check id_map_spots.png and edit the file")
        if outside:
            lines.append(f"  WARNING: {len(outside)} site(s) fell outside the 20 x 20 panel and were dropped")
        if os.path.exists(out):
            keep = f"{out}.{datetime.datetime.now():%Y%m%d_%H%M%S}.bak"
            shutil.copy2(out, keep)
            lines.append(f"Old file kept as {keep}")
        head = [f"LYSO crystal ID map of setup {os.path.basename(setup.path)} (pqrs_area.py reads it for every run of "
                "this setup)",
                f"built {datetime.date.today():%Y-%m-%d} by lyso_id_map.py {VERSION} from runs {name}: {n_map:,} "
                f"complete events with s > {en_min:.0f} ADC x ns",
                "xx, yy: the spot's centre in the 512 x 512 flood map (bins, 0-based; xx = (X + 1) x 256 down the "
                "rows, yy = (Y + 1) x 256)",
                "row, col: the crystal on the 20 x 20 panel, crystal = (row - 1) x 20 + col; the map centre lies "
                "between rows and columns 10 and 11",
                "events: complete events within 5 bins of the spot; source: auto (found) or hand (edited)",
                "Crystals without a line have no spot (corners, outer rings: their far corner stays below the "
                "trigger threshold).",
                "To edit: move (xx, yy), add or delete a line, set source to hand; then lyso_id_map.py <runs> --check "
                "and rerun pqrs_area.py"]
        write_csv(out, rows, head)
        print(f"  ID map: {len(rows)} crystals -> {out}")
    idm = pa.read_id_map(out)
    # events per crystal (cells, as pqrs_area.py) and the plots
    counts = np.bincount(idm.lut.ravel(), weights=M.ravel(), minlength=NPIX * NPIX + 1)
    per = counts[idm.crystal]
    none = float(counts[0])
    lines += ["", f"ID map file: {len(idm.row)} crystals with a spot ({int((idm.source == 'hand').sum())} by hand), "
              f"rows {idm.row.min()}..{idm.row.max()}, cols {idm.col.min()}..{idm.col.max()}",
              f"  events per crystal: min {per.min():.0f}, median {np.median(per):.0f}, max {per.max():.0f}",
              f"  events in the map without a crystal: {none:,.0f} ({100 * none / max(n_map, 1):.1f} %)",
              "  crystals seen per row: " + ", ".join(f"{r}: {int((idm.row == r).sum())}" for r in np.unique(idm.row)),
              "", "Runs: " + ", ".join(os.path.basename(os.path.dirname(os.path.dirname(os.path.dirname(u))))
                                     for u in used)]
    foot = f"{name}  ·  LYSO ID map (lyso_id_map.py {VERSION})  ·  {datetime.date.today():%Y-%m-%d}"
    res = argparse.Namespace(countmap=M, idm=idm, lut=idm.lut, n_map=n_map, n_none=int(none))
    pa.plot_spots_idmap(res, os.path.join(plots, "id_map_spots.png"), foot, "")
    pa.plot_grid_idmap(res, os.path.join(plots, "id_map_cells.png"), foot, "")
    plot_panel(idm, per, os.path.join(plots, "id_map_panel.png"), foot,
               f"{len(idm.row)} of {NPIX * NPIX} crystals have a spot; runs {name}")
    with open(os.path.join(plots, "id_map_summary.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"Plots and summary: {plots}")


if __name__ == "__main__":
    main()
