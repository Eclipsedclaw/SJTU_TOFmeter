#!/usr/bin/env python3
"""
muonic_xray.py  -  L3: the LYSO spectrum of the muons that stop in the Al block (muonic X-rays)

A negative muon that stops in the Al block is caught by an Al atom and falls to the atom's ground state within
~1e-13 s, sending out muonic X-rays at once (Al: K-alpha 347 keV, K-beta 413 keV, L lines ~66 keV). The LYSO panel
2 cm under the block can see them at the time of the muon, in L2 muonic's prompt window.

This step reads only L2 muonic's results (../../L2/muonic/muonic_select.py: muonic.root, its tree 'tracks' and its
'info'). The tracks, the stop selection, the board-8 time offset and the matched LYSO events with their crystals
(found on the flood map by ../../scripts/pqrs_area.py) all come from there; no detector constant is applied here.

Selection, with L2 muonic's flags:
    stop candidates   one particle in the top and in the middle layer (one two-end hit, or neighbouring hits merged),
                      both points inside their paddles ('clean'); the straight line through the two points meets
                      the bottom layer inside its outer edges ('accepted': a muon that went on would cross it), has
                      a path in the Al block ('into'), and the bottom layer has no hit at all ('vetoed')
    prompt LYSO       the LYSO event of the candidate in L2's prompt window (board-8 offset +- the window)
      four corners    P, Q, R and S each once with a clean pulse: its signal s = P + Q + R + S (ADC x ns as
                      measured: no crystal gain, no keV) and its crystal on the flood map (row, column; the crystal's
                      centre in the panel's own frame)
      missing corners the other prompt events: the sum of the corners that have a charge (too low when a corner is
                      missing; no crystal); shown apart
    position          every prompt event with a charge, at X, Y of its corners' charges (pqrs_area.py's formula,
                      the flood map's axes; a corner without a charge counted as 0, so rough for the events
                      without four clean corners), on the crystal spots of the setup's ID map
Expected by chance: L2's LYSO event rate x the prompt window x the stop candidates (Lu-176 in the crystals).

Usage (ROOT's environment, /usr/bin/python3):
    python3 muonic_xray.py --multi 102-107
    python3 muonic_xray.py /data/data/jiancheng/DAQ_yy_data/raw/run00105
    python3 muonic_xray.py /data/data/jiancheng/DAQ_yy_data/combined/run00102-00107/L2/muonic
Needs L2 muonic's results of the same runs, made by muonic_select.py 0.3.2 or later on LYSO events of
pqrs_area.py 1.1.0 or later.
Output (several runs: <data>/combined/runAAAAA-BBBBB/L3/muonic_xray; one run: runNNNNN/L3/muonic_xray; an L2 muonic
folder given: the L3/muonic_xray beside its L2; or --out):
    muonic_xray_summary.txt   the selection step by step, the LYSO's live share, the chance expectation, the events
    stop_lyso_events.csv      every stop candidate with a prompt LYSO event
    plots/ (one plot per file):
        stop_spectrum                    s of the four-corner prompt LYSO events of the stop candidates
        stop_spectrum_missing_corners    the sum of the corners present, for their other prompt LYSO events
        stop_spectrum_all                every prompt LYSO event of the stop candidates with a charge, four
                                         corners or not (the four-corner ones also drawn on their own)
        stop_crystals                    where every prompt event with a charge hit the panel: X, Y of its
                                         corners' charges, a marker for each kind (four clean corners in a
                                         crystal or not, a bad corner, three, two, one corner), on the crystal
                                         spots of setups/<setup>_lyso_id_map.csv
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import csv
import datetime
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, os.pardir, os.pardir, "common")))
import muon_common as mc  # noqa: E402
from muon_common import INK, INK2, MUTED, GRID, CATEGORICAL  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
from matplotlib.ticker import MaxNLocator  # noqa: E402

VERSION = "0.2.1"
L2_FILE = "muonic.root"
ID_MAP_SUFFIX = "_lyso_id_map.csv"   # setups/<setup>_lyso_id_map.csv: the crystal spots (../../scripts/lyso_id_map.py)
MAP_HALF = 256.0                # flood-map bins per unit of X and Y (pqrs_area.py: xx = floor((X + 1) x 256))
K = 1000.0                      # spectra in 1000 ADC x ns
STEPS_K = (10, 20, 25, 50, 100, 200, 250, 500)   # bin widths to choose from (1000 ADC x ns), <= MAX_BINS bins
MAX_BINS = 80
LABEL_EVENTS = 6                # stop_crystals labels each event (run, event, s) only up to this many
NEEDED = ("run", "event", "t_ns", "clean", "accepted", "into", "vetoed", "heavy", "late", "x_block", "y_block",
          "path_block_cm", "theta_tm_deg", "x_lyso", "y_lyso", "crosses_lyso", "lyso_core", "lyso_n",
          "lyso_dt_ns", "lyso_q", "lyso_complete", "lyso_mask", "lyso_flags", "lyso_n_records", "lyso_crystal",
          "lyso_row", "lyso_col", "lyso_xp_cm", "lyso_yp_cm", "lyso_map", "lyso_qP", "lyso_qQ", "lyso_qR", "lyso_qS")
MAP_TEXT = {0: "-", 1: "own", 2: "all runs", 3: "ID map"}
# stop_crystals: the kinds of prompt events (key, legend, marker, colour, filled); blue = four clean corners (the
# flood map's own position), orange = rough (a corner without a charge counted as 0, or a bad corner)
KINDS = (("crystal", "four clean corners, in a crystal", "s", CATEGORICAL[0], True),
         ("edge", "four clean corners, outside every crystal cell", "D", CATEGORICAL[0], True),
         ("bad", "four corners, not all clean", "o", CATEGORICAL[1], False),
         ("three", "three corners", "^", CATEGORICAL[1], False),
         ("two", "two corners", "v", CATEGORICAL[1], False),
         ("one", "one corner", "x", CATEGORICAL[1], False))
FLAG_WORDS = ((1, "short"), (2, "no-edge"), (4, "saturated"), (8, "clipped"), (16, "long"))   # pqrs_area.py's pulse flags


# ---- input and output ----

def locate(args):
    """The L2 muonic file and the output folder."""
    if args.multi is not None:
        runs = mc.select_runs(([args.source] if args.source else []) + args.multi)
        if len(runs) > 1:
            return (os.path.join(mc.combined_out(runs, "L2/muonic"), L2_FILE),
                    mc.combined_out(runs, "L3/muonic_xray", args.out))
        return (os.path.join(mc.level_of(runs[0], "L2"), "muonic", L2_FILE),
                args.out or os.path.join(mc.level_of(runs[0], "L3"), "muonic_xray"))
    if not args.source:
        sys.exit("ERROR: give a run folder, an L2 muonic folder (or its muonic.root), or several runs with --multi")
    p = os.path.realpath(os.path.expanduser(args.source))
    if os.path.isdir(p) and os.path.isfile(os.path.join(p, L2_FILE)):
        p = os.path.join(p, L2_FILE)
    if os.path.isfile(p) and os.path.basename(p) == L2_FILE:          # an L2 muonic folder or file
        l2 = os.path.dirname(p)
        if args.out:
            return p, os.path.realpath(args.out)
        if os.path.basename(l2) == "muonic" and os.path.basename(os.path.dirname(l2)) == "L2":
            return p, os.path.join(os.path.dirname(os.path.dirname(l2)), "L3", "muonic_xray")
        sys.exit(f"ERROR: {l2} is not an L2/muonic folder: give the output folder with --out")
    run = mc.run_folder_of(p) if os.path.isdir(p) else None
    if not run:
        sys.exit(f"ERROR: {args.source} is neither a run folder nor an L2 muonic folder")
    return (os.path.join(mc.level_of(run, "L2"), "muonic", L2_FILE),
            args.out or os.path.join(mc.level_of(run, "L3"), "muonic_xray"))


def load(path):
    if not os.path.isfile(path):
        sys.exit(f"ERROR: no {path}: run ../../L2/muonic/muonic_select.py for these runs first")
    T = mc.read_tree(path, "tracks")
    info = mc.read_info(path)
    missing = [c for c in NEEDED if c not in T]
    if missing:
        sys.exit(f"ERROR: {path} has no {', '.join(missing)} (made by {info.get('script', '?')}): rerun "
                 "../../scripts/pqrs_area.py (1.1.0 or later), then ../../L2/muonic/muonic_select.py (0.3.2 or later)")
    return T, info


def read_spots(info):
    """The crystal spots of the setup's ID map (setups/<setup>_lyso_id_map.csv: row, col and the spot's centre xx, yy
    in flood-map bins, 0-based) at their X, Y; None without one."""
    path = os.path.join(mc.SETUPS, f"{info['setup']}{ID_MAP_SUFFIX}") if info.get("setup") else None
    if not path or not os.path.isfile(path):
        return None
    with open(path, encoding="utf-8") as f:
        rows = list(csv.DictReader(ln for ln in f if ln.strip() and not ln.startswith("#")))
    try:
        v = {k: np.array([float(r[k]) for r in rows]) for k in ("row", "col", "xx", "yy")}
    except (KeyError, TypeError, ValueError):
        print(f"  {path}: no columns row, col, xx, yy: stop_crystals has no crystal spots")
        return None
    return {"X": (v["xx"] + 0.5) / MAP_HALF - 1.0, "Y": (v["yy"] + 0.5) / MAP_HALF - 1.0,   # bin centres
            "row": v["row"].astype(int), "col": v["col"].astype(int), "path": path}


# ---- the numbers ----

def corners(mask):
    return "".join(r if int(mask) & (1 << j) else "-" for j, r in enumerate("PQRS"))


def why_partial(T, r):
    """Why a prompt LYSO event has no clean four-corner set."""
    m = int(T["lyso_mask"][r])
    if m != 15:
        return "missing " + ", ".join(c for j, c in enumerate("PQRS") if not m & (1 << j))
    if T["lyso_n_records"][r] > 4:
        return "pile-up"
    bits = [w for b, w in FLAG_WORDS if int(T["lyso_flags"][r]) & b]
    return " and ".join(bits) + " corner" if bits else "?"


def corner_position(T):
    """X, Y of every row from its corners' charges, pqrs_area.py's formula X = (P + Q - R - S) / s,
    Y = (P + S - Q - R) / s, with a corner without a charge counted as 0; NaN without any charge."""
    q = np.stack([T[f"lyso_q{c}"] for c in "PQRS"], axis=1)
    P, Q, R, S = np.where(np.isfinite(q), q, 0.0).T
    s = P + Q + R + S
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(s > 0, (P + Q - R - S) / s, np.nan), np.where(s > 0, (P + S - Q - R) / s, np.nan)


def numbers(T, info):
    """The samples (boolean masks) and the reference numbers."""
    S = argparse.Namespace()
    S.clean = T["clean"] == 1
    S.accepted = T["accepted"] == 1
    S.into = S.accepted & (T["into"] == 1)
    S.stop = S.into & (T["vetoed"] == 1)
    S.prompt = S.stop & (T["lyso_n"] > 0)
    S.four = S.prompt & (T["lyso_complete"] == 1) & np.isfinite(T["lyso_q"])
    S.part = S.prompt & ~S.four
    S.part_q = S.part & np.isfinite(T["lyso_q"]) & (T["lyso_q"] > 0)
    S.X, S.Y = corner_position(T)
    n_corners = sum((T["lyso_mask"].astype(int) >> j) & 1 for j in range(4))
    S.kind = np.full(len(n_corners), "", dtype=object)       # stop_crystals: every prompt event with a position
    with_pos = S.prompt & np.isfinite(S.X) & np.isfinite(S.Y)
    for key, sel in (("crystal", S.four & (T["lyso_row"] > 0)), ("edge", S.four & (T["lyso_row"] <= 0)),
                     ("bad", S.part & (n_corners == 4)), ("three", S.part & (n_corners == 3)),
                     ("two", S.part & (n_corners == 2)), ("one", S.part & (n_corners == 1))):
        S.kind[with_pos & sel] = key
    core = S.clean & (T["lyso_core"] == 1)
    S.n_core, S.n_core_live = int(core.sum()), int((core & (T["lyso_n"] > 0)).sum())
    S.n_clean, S.n_accepted, S.n_into = int(S.clean.sum()), int(S.accepted.sum()), int(S.into.sum())
    cnt = info.get("counts")
    if cnt:     # L2 muonic 0.3.0 keeps only the stop candidates and the tracks with a prompt LYSO event as rows
        S.n_core, S.n_core_live = int(cnt["core"]), int(cnt["core_live"])
        S.n_clean, S.n_accepted, S.n_into = int(cnt["kept"]), int(cnt["accepted"]), int(cnt["into"])
    S.live = S.n_core_live / S.n_core if S.n_core else float("nan")
    through = S.clean & (T["crosses_lyso"] == 1) & (T["vetoed"] == 0) & (T["lyso_n"] > 0) & \
        (T["lyso_complete"] == 1) & np.isfinite(T["lyso_q"])
    S.n_through = int(through.sum())
    S.through_median = float(np.median(T["lyso_q"][through])) if S.n_through else float("nan")
    off = info.get("lyso_offset") or {}
    S.window = off.get("window")
    rate = info.get("lyso_rate_hz")
    S.rate = float(rate) if rate is not None else float("nan")
    width = (S.window[1] - S.window[0]) if S.window else float("nan")
    S.chance = int(S.stop.sum()) * S.rate * width * 1e-9
    return S


def bins_for(values, ref):
    """Bins (1000 ADC x ns) from 0 to above every value and the reference, of a round width."""
    top = max([1000.0] + [1.15 * v / K for v in values] + ([1.6 * ref / K] if np.isfinite(ref) else []))
    step = next((s for s in STEPS_K if top / s <= MAX_BINS), STEPS_K[-1])
    return np.arange(0.0, (np.floor(top / step) + 1) * step + 0.5 * step, step), step


# ---- plots (one per file) ----

def spectrum(ctx, values, bins, step, S, name, title, sub, label, cap, part=None):
    fig, ax = mc.figure(6.4, 4.2)
    counts, _ = np.histogram(values / K, bins)
    down, up = mc.poisson_band(counts)
    m = counts > 0
    ax.errorbar((0.5 * (bins[1:] + bins[:-1]))[m], counts[m], yerr=[down[m], up[m]], fmt="o", ms=4, color=INK,
                mec="white", mew=0.8, elinewidth=0.9, capsize=0, label=label, zorder=4)
    if part is not None:
        mc.stairs(ax, part[0] / K, bins, CATEGORICAL[0], label=part[1])
    if np.isfinite(S.through_median):
        ax.axvline(S.through_median / K, color=MUTED, lw=0.9, ls=":",
                   label=f"muons that went through the panel: median of {S.n_through} (measured)")
    ax.set_xlim(bins[0], bins[-1])
    ax.set_ylim(0, max(3.0, 1.45 * (counts.max() + up[counts.argmax()] if len(counts) else 0)))
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_xlabel("LYSO signal (1000 ADC × ns)")
    ax.set_ylabel(f"events per {step * K:,.0f} ADC × ns")
    ax.legend(loc="upper left", fontsize=7, frameon=False)
    mc.title(ax, title, sub)
    mc.caption(ax, cap)
    ctx.save(fig, name)


def plot_crystals(ctx, T, S, names, spots):
    """Where the prompt LYSO events hit the panel: each at X, Y of its corners' charges (the flood map's axes, turned
    as pqrs_area.py's crystal maps: X down, Y across), a marker for each kind, on the crystal spots of the ID map."""
    rows = np.where(S.kind != "")[0]
    if not len(rows):
        return False
    fig, ax = mc.figure(6.0, 6.0)
    ax.plot([-1, 1, 1, -1, -1], [-1, -1, 1, 1, -1], color=GRID, lw=0.8, zorder=1)     # all positions: |X|, |Y| <= 1
    if spots is not None:
        ax.plot(spots["Y"], spots["X"], "o", ms=2.6, mew=0, color=MUTED, alpha=0.5, zorder=2,
                label=f"crystal spots of the ID map: {len(spots['X'])}")
        y0, x0 = float(np.min(spots["Y"])) - 0.05, float(np.min(spots["X"])) - 0.05     # like axis labels: rows in
        for v in np.unique(spots["row"]):                     # one strip left of all the spots, columns in one strip
            ax.text(y0, float(np.median(spots["X"][spots["row"] == v])), str(v), ha="right", va="center",  # above them
                    fontsize=5.5, color=MUTED)                # (along the round edge they would mix)
        for v in np.unique(spots["col"]):
            ax.text(float(np.median(spots["Y"][spots["col"] == v])), x0, str(v), ha="center", va="bottom",
                    fontsize=5.5, color=MUTED)
    many = len(rows) > LABEL_EVENTS     # many: labels would hide each other (the list is in the summary)
    for key, text, marker, color, filled in KINDS:
        k = rows[S.kind[rows] == key]
        if not len(k):
            continue
        style = {"color": color, "mec": INK, "mew": 0.6} if filled else {"color": color, "mfc": "none", "mew": 1.2}
        ax.plot(S.Y[k], S.X[k], marker, ls="none", ms=6 if marker == "D" else 7, zorder=4 if filled else 3,
                label=f"{text}: {len(k)}", **style)
    where = {}
    for r in rows:
        where.setdefault((round(float(S.X[r]), 3), round(float(S.Y[r]), 3)), []).append(r)
    for (x, y), same in where.items():
        if len(same) > 1:
            right = y > 0.9
            ax.annotate(f"×{len(same)}", (y, x), xytext=(-6 if right else 6, 3), textcoords="offset points",
                        ha="right" if right else "left", fontsize=7.5, color=INK, zorder=5)
    if not many:
        for r in rows:
            ax.annotate(f"{names.get(int(T['run'][r]), '?')} ev {int(T['event'][r])}\n{T['lyso_q'][r] / K:,.0f} k",
                        (S.Y[r], S.X[r]), xytext=(6, -10), textcoords="offset points", fontsize=6.5, color=INK2,
                        zorder=5)
    for (x, y), letter in (((-1, -1), "R"), ((-1, 1), "S"), ((1, -1), "Q"), ((1, 1), "P")):
        ax.text(1.07 * y, 1.07 * x, letter, ha="center", va="center", fontsize=8, color=MUTED)
    lim = max(1.13, 1.05 * float(np.nanmax(np.abs(np.concatenate([S.X[rows], S.Y[rows]])))))
    ax.set_xlim(-lim, lim)
    ax.set_ylim(lim, -lim)
    ax.set_aspect("equal")
    ticks = [-1, -0.5, 0, 0.5, 1]
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.set_xlabel("Y = (P + S − Q − R) / s   (across, towards the P–S edge)")
    ax.set_ylabel("X = (P + Q − R − S) / s   (down, towards the P–Q edge)")
    ax.grid(False)
    ax.legend(loc="upper left", bbox_to_anchor=(1.03, 1.0), borderaxespad=0.0, fontsize=7, frameon=False)
    n_noq = int((S.prompt & (S.kind == "")).sum())
    mc.title(ax, "Where the stop candidates' LYSO events hit the panel",
             f"all {len(rows)} prompt event{'s' if len(rows) != 1 else ''} with a charge, at X, Y of the corners' "
             "charges")
    mc.caption(ax, "X, Y: pqrs_area.py's position (the flood map's axes) from the corners' charges, here for every "
                   "event: a corner without a charge (no pulse recorded, or its record too short) counts as 0, which "
                   "pulls the event towards the corners that have one (one corner: on it; two: on their edge). Blue: "
                   "four clean corners, as on the flood map; a diamond lies outside every crystal cell of the ID map "
                   "(the outer rings have no spots: there the far corner mostly stays below its threshold), so it "
                   "has no crystal. Orange: rough, from fewer corners or with a bad one (a saturated or clipped "
                   "corner's charge is too low). "
                   + (f"Grey: the crystal spots of {os.path.basename(spots['path'])}, with their rows (left) and "
                      "columns (top). " if spots is not None else
                      "No crystal ID map for this setup (setups/<setup>" + ID_MAP_SUFFIX + "): no crystal spots. ")
                   + ("×n: n events at the same place. " if any(len(v) > 1 for v in where.values()) else "")
                   + ("" if many else "Label: run, event and s (1000 ADC × ns). ")
                   + (f"{n_noq} prompt event{'s' if n_noq != 1 else ''} without any charge "
                      f"{'are' if n_noq != 1 else 'is'} not drawn. " if n_noq else "")
                   + "Run, event, s, corners and X, Y of each are in the summary and stop_lyso_events.csv. How the "
                   "panel is turned in the setup's x, y is not known, so the tracks are not drawn here.")
    ctx.save(fig, "stop_crystals")
    return True


# ---- summary and table ----

def report(out, path, T, info, S, names, made_crystals):
    lines = []
    say = lines.append
    top, mid, bot = (info.get("layers") or ["top", "middle", "bottom"])[:3]
    say(f"muonic_xray.py {VERSION}  ·  {mc.now_text()}")
    say(f"Input    : {path} ({info.get('script', '?')}, {info.get('created', '?')})")
    say(f"Runs     : {', '.join(names[i] for i in sorted(names))} ({len(names)} run{'s' if len(names) != 1 else ''})"
        + (f"; setup {info['setup']}" if info.get("setup") else ""))
    st = info.get("settings") or {}
    say(f"L2 cuts  : bottom >= {st.get('bottom_sigma', '?')} sigma inside its edges; heavy >= "
        f"{st.get('heavy_mip', '?')} muon peaks; late > {st.get('late_sigma', '?')} x the early width")
    say("")
    say("Selection (L2 muonic's flags):")
    flow = [(f"kept tracks: one particle in the {top} and the {mid} layer, both points inside", S.n_clean),
            (f"  the line meets the {bot} layer inside its edges (accepted)", S.n_accepted),
            ("    the line has a path in the Al block (into)", S.n_into),
            (f"      no hit at all in the {bot} layer: stop candidates", int(S.stop.sum())),
            ("        with a prompt LYSO event", int(S.prompt.sum())),
            ("          all four corners: plot stop_spectrum", int(S.four.sum())),
            ("          corners missing or bad: plot stop_spectrum_missing_corners", int(S.part.sum()))]
    for text, n in flow:
        say(f"  {text:78s} {n:7d}")
    n_noq = int((S.part & ~S.part_q).sum())
    if n_noq:
        say(f"  {'            of them without any charge (not in the plots)':78s} {n_noq:7d}")
    drawn = {key: int((S.kind == key).sum()) for key, *_ in KINDS}
    say(f"  plot stop_crystals, every prompt event with a charge at X, Y of its corners: {sum(drawn.values())} ("
        + "; ".join(f"{text}: {drawn[key]}" for key, text, *_ in KINDS if drawn[key]) + ")")
    say("")
    say("LYSO (from L2 muonic):")
    if S.window:
        say(f"  prompt window t_LYSO - t_{mid} = {S.window[0]:.1f} .. {S.window[1]:.1f} ns")
    else:
        say("  L2 found no board-8 time offset: no prompt LYSO events (give it to muonic_select.py with --offset-ns)")
    say(f"  live share for muons: kept tracks whose line crosses the panel 2 cm inside its edges with a prompt LYSO "
        f"event: {S.n_core_live} of {S.n_core}" + (f" ({100 * S.live:.1f} %)" if np.isfinite(S.live) else ""))
    if np.isfinite(S.chance):
        say(f"  expected by chance (Lu-176): {S.rate:,.0f} LYSO events/s x {S.window[1] - S.window[0]:.1f} ns x "
            f"{int(S.stop.sum())} stop candidates = {S.chance:.3f} events")
    if S.n_through:
        say(f"  muons that went through the panel (line crosses it, {bot} hit, four-corner prompt event): "
            f"{S.n_through}, median s {S.through_median:,.0f} ADC x ns")
    say("")
    sel = np.where(S.prompt)[0]
    sel = sel[np.lexsort((T["event"][sel], T["run"][sel], ~S.four[sel]))]
    say(f"Stop candidates with a prompt LYSO event ({len(sel)}; four-corner events first):")
    say(f"  {'run':9s} {'event':>7s} {'t (s)':>8s} {'x blk':>6s} {'y blk':>6s} {'path':>5s} {'mid pk':>6s} "
        f"{'H':>1s} {'L':>1s} {'x lyso':>6s} {'y lyso':>6s} {'cross':>5s} {'dt ns':>6s} {'corners':>7s} "
        f"{'s (ADC ns)':>11s} {'X':>6s} {'Y':>6s} {'crystal':>7s} {'row':>3s} {'col':>3s} {'xp cm':>6s} {'yp cm':>6s} "
        f"{'map':>8s}  note")
    hm = f"hmip_{mid}"
    for r in sel:
        four = bool(S.four[r])
        q, xp, yp = T["lyso_q"][r], T["lyso_xp_cm"][r], T["lyso_yp_cm"][r]
        mip = T[hm][r] if hm in T else float("nan")
        cell = {"s": f"{q:,.0f}" if np.isfinite(q) else "-",
                "xp": f"{xp:.2f}" if four and np.isfinite(xp) else "-",
                "yp": f"{yp:.2f}" if four and np.isfinite(yp) else "-",
                "map": MAP_TEXT.get(int(T["lyso_map"][r]), "?") if four else "-",
                "note": "four corners" if four else why_partial(T, r),
                "X": f"{S.X[r]:+.3f}" if np.isfinite(S.X[r]) else "-",
                "Y": f"{S.Y[r]:+.3f}" if np.isfinite(S.Y[r]) else "-"}
        crystal = [int(T[k][r]) if four else 0 for k in ("lyso_crystal", "lyso_row", "lyso_col")]
        say(f"  {names.get(int(T['run'][r]), '?'):9s} {int(T['event'][r]):7d} {T['t_ns'][r] * 1e-9:8.2f} "
            f"{T['x_block'][r]:6.1f} {T['y_block'][r]:6.1f} {T['path_block_cm'][r]:5.1f} {mip:6.2f} "
            f"{'H' if T['heavy'][r] else '.'} {'L' if T['late'][r] else '.'} {T['x_lyso'][r]:6.1f} "
            f"{T['y_lyso'][r]:6.1f} {'yes' if T['crosses_lyso'][r] else 'no':>5s} {T['lyso_dt_ns'][r]:6.1f} "
            f"{corners(T['lyso_mask'][r]):>7s} {cell['s']:>11s} {cell['X']:>6s} {cell['Y']:>6s} {crystal[0]:7d} "
            f"{crystal[1]:3d} {crystal[2]:3d} "
            f"{cell['xp']:>6s} {cell['yp']:>6s} {cell['map']:>8s}  {cell['note']}")
    say(f"  (x/y blk: where the line meets the block's top face, cm; path: in the block, cm; mid pk: {mid}-layer "
        "signal in muon peaks; H heavy, L late (L2); x/y lyso: where the line crosses the panel's middle, cm, setup "
        "frame; cross: inside the panel; dt: t_LYSO - t_middle; corners: the corners with a pulse; s: the sum of "
        "their charges; X/Y: the position from the corners' charges (pqrs_area.py's formula, a corner without a "
        "charge counted as 0: rough without four clean corners; plot stop_crystals); xp/yp: the crystal's centre in "
        "the panel's own frame; map: where the crystal comes from "
        "(pqrs_area.py): the setup's ID map, the run's own crystal map or that of all the runs; flags: OR of the corners' pulse flags, pqrs_area.py's bits 1 short, "
        "2 no edge, 4 saturated, 8 clipped, 16 long record)")
    say("")
    say("Files: muonic_xray_summary.txt, stop_lyso_events.csv, plots/stop_spectrum.png, "
        "plots/stop_spectrum_missing_corners.png" + (", plots/stop_crystals.png" if made_crystals else
                                                      " (no prompt event with a charge: no stop_crystals.png)"))
    text = "\n".join(lines) + "\n"
    with open(os.path.join(out, "muonic_xray_summary.txt"), "w", encoding="utf-8") as f:
        f.write(text)
    print(text)
    cols = [("run", lambda r: names.get(int(T["run"][r]), "")), ("event", lambda r: int(T["event"][r])),
            ("t_s", lambda r: f"{T['t_ns'][r] * 1e-9:.6f}"),
            ("four_corners", lambda r: int(S.four[r])), ("corners", lambda r: corners(T["lyso_mask"][r])),
            ("note", lambda r: "" if S.four[r] else why_partial(T, r)), ("kind", lambda r: S.kind[r]),
            ("X_corners", lambda r: f"{S.X[r]:.4f}" if np.isfinite(S.X[r]) else ""),
            ("Y_corners", lambda r: f"{S.Y[r]:.4f}" if np.isfinite(S.Y[r]) else "")]
    for k, spec in (("x_block", "{:.2f}"), ("y_block", "{:.2f}"), ("path_block_cm", "{:.2f}"),
                    ("theta_tm_deg", "{:.1f}"), (hm, "{:.3f}"), ("heavy", "{:d}"), ("late", "{:d}"),
                    ("x_lyso", "{:.2f}"), ("y_lyso", "{:.2f}"), ("crosses_lyso", "{:d}"), ("lyso_n", "{:d}"),
                    ("lyso_dt_ns", "{:.1f}"), ("lyso_q", "{:.0f}"), ("lyso_qP", "{:.0f}"), ("lyso_qQ", "{:.0f}"),
                    ("lyso_qR", "{:.0f}"), ("lyso_qS", "{:.0f}"), ("lyso_complete", "{:d}"), ("lyso_mask", "{:d}"),
                    ("lyso_flags", "{:d}"), ("lyso_n_records", "{:d}"), ("lyso_crystal", "{:d}"),
                    ("lyso_row", "{:d}"), ("lyso_col", "{:d}"), ("lyso_xp_cm", "{:.2f}"), ("lyso_yp_cm", "{:.2f}"),
                    ("lyso_map", "{:d}")):
        if k in T:
            cols.append((k, (lambda kk, sp: (lambda r: sp.format(int(T[kk][r])) if sp == "{:d}" else
                                             (sp.format(T[kk][r]) if np.isfinite(T[kk][r]) else "")))(k, spec)))
    with open(os.path.join(out, "stop_lyso_events.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow([c for c, _ in cols])
        for r in sel:
            w.writerow([fn(r) for _, fn in cols])


# ---- main ----

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("source", nargs="?", default=None,
                    help="A run folder, or an L2 muonic folder (or its muonic.root)")
    ap.add_argument("--multi", nargs="*", default=None, metavar="RUN", help=mc.MULTI_HELP)
    ap.add_argument("--out", default=None, help="Output folder (default: the L3/muonic_xray beside the L2 results)")
    args = ap.parse_args()
    path, out = locate(args)
    out = os.path.realpath(out)
    os.makedirs(out, exist_ok=True)
    T, info = load(path)
    names = {int(v): k for k, v in (info.get("run_index") or {}).items()}
    S = numbers(T, info)
    label = mc.combined_name(info.get("runs") or [])
    foot = f"{label}  ·  L3 muonic_xray.py {VERSION}  ·  {datetime.date.today():%Y-%m-%d}"
    ctx = mc.PlotContext(out, foot)
    n_stop, n_prompt = int(S.stop.sum()), int(S.prompt.sum())
    q4, qp = T["lyso_q"][S.four], T["lyso_q"][S.part_q]
    bins, step = bins_for(np.concatenate([q4, qp]), S.through_median)
    live = f"{100 * S.live:.1f} %" if np.isfinite(S.live) else "?"
    chance = f"{S.chance:.3f}" if np.isfinite(S.chance) else "?"
    base = (f"{n_stop} stop candidates (L2 muonic: one particle in the top and the middle layer, the line through "
            f"them into the Al block and onto the bottom layer, no bottom hit), {n_prompt} with a prompt LYSO event "
            f"(board 8 was live for {live} of the muons crossing the panel). Expected by chance (Lu-176): {chance} "
            "events.")
    spectrum(ctx, q4, bins, step, S, "stop_spectrum", "LYSO spectrum of the stop candidates (muons that may stop in "
             "the Al block)",
             "prompt LYSO events with all four corners: s = P + Q + R + S", f"four-corner events: {len(q4)}",
             base + " s as measured (ADC × ns): no crystal gain correction, no keV calibration yet.")
    kinds = {}
    for r in np.where(S.part)[0]:
        kinds[why_partial(T, r)] = kinds.get(why_partial(T, r), 0) + 1
    spectrum(ctx, qp, bins, step, S, "stop_spectrum_missing_corners",
             "LYSO signal of the stop candidates, events without four clean corners",
             "prompt events, a corner missing or bad: sum of the corners with a charge",
             f"events: {len(qp)}",
             base + f" {int(S.part.sum())} prompt events lack a clean four-corner set ("
             + "; ".join(f"{v} {k}" for k, v in sorted(kinds.items())) + "); "
             + (f"{int((S.part & ~S.part_q).sum())} have no charge at all and are not shown. " if
                (S.part & ~S.part_q).any() else "")
             + "Their sum is too low when a corner is missing, and they have no crystal (no flood-map position).")
    spectrum(ctx, np.concatenate([q4, qp]), bins, step, S, "stop_spectrum_all",
             "LYSO signal of the stop candidates, every prompt event",
             "four corners or not: s = P + Q + R + S, or the sum of the corners with a charge",
             f"all prompt events with a charge: {len(q4) + len(qp)}",
             base + f" Points: all {len(q4) + len(qp)} prompt events with a charge; line: the {len(q4)} with all "
             f"four corners (stop_spectrum). The other {len(qp)} lack a corner or have a bad one, so their sum is "
             "too low (stop_spectrum_missing_corners). As measured (ADC × ns), no keV.",
             part=(q4, f"of them four corners: {len(q4)}"))
    made = plot_crystals(ctx, T, S, names, read_spots(info))
    report(out, path, T, info, S, names, made)
    print(f"Plots: {len(ctx.made)} in {ctx.plots}")
    print(f"Results in {out}")


if __name__ == "__main__":
    main()
