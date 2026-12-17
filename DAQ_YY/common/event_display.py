#!/usr/bin/env python3
"""
event_display.py  -  pictures of single events of the paddle muon analysis

For every chosen track it draws one page, event_<n>.png in event_displays/ of the
L2 muons folder (n = the event number of the run, the same in L0, L1 and L2; with
several runs runNNNNN_event_<n>.png), with four views of the event (2026-12-11):
    TOP view and two side views   the paddles (the ones that fired filled), each paddle
    (from -y, from +x)            end's readout as a small box coloured by its pulse
                                  height in this event (the light sharing at a glance),
                                  every hit at its own paddle with its ±1 sigma error as
                                  the track fit used it: as measured (setup [tracks] points
                                  = "measured", the default; near an end it can lie beyond
                                  the paddle), or the best estimate inside ("inside", with
                                  an open marker where tA - tB alone puts the hit), the
                                  fitted track as an arrow (the way the particle went),
                                  and a side of the room marked if the setup's [display]
                                  names one (the wall of the first setup)
    3D view                       the setup as L0's plots/setup_3d.png draws it (true
                                  proportions, the same angle, the [[objects]] such as the
                                  Al block and the LYSO panel), with the paddles that fired
                                  in their layer's colour, the readout boxes coloured as in
                                  the TOP view, the hits and the track's arrow
The track's numbers are in the title lines. With --waveforms a second page,
event_<n>_waveforms.png, holds the waveforms and the hit table:
    hit table                     the track's numbers and every hit's
    waveforms                     the event's records on one time axis, and their rising
                                  edges divided by the height, where the time differences
                                  show, with the samples each edge fit used and the fitted
                                  template (needs the raw ROOT file)

Usage (the L2 muons step 3 draws them; by hand, with an L2 muons folder):
    python3 event_display.py /path/run00073/L2/muons                   # the first 10 tracks
    python3 event_display.py FOLDER --first 20
    python3 event_display.py FOLDER --events 12,57,301
    python3 event_display.py FOLDER --all            # every track (also --all-events)
    python3 event_display.py FOLDER --several 5     # also 5 tracks with several paddles of one layer
    python3 event_display.py COMBINED_FOLDER --run 85   # several runs: the pages of run 85
    python3 event_display.py FOLDER --events 12 --waveforms   # also the waveform page
Reads L0's pulses, L1's hits and calibration, L2's tracks, and for --waveforms the raw ROOT files. An event
without a track (no two-end hit in two layers) has a page of its own, event_page_no_track(data, event,
folder): the paddles that fired and its two-end hits as measured in the same four views, and with waveforms
every hit in a table next to the waveforms (used by ../L2/trident/trident_pages.py for its examples).
"""

import json
import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import math
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import FancyArrowPatch, Rectangle

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import muon_common as mc  # noqa: E402
from muon_common import INK, INK2, MUTED, AXIS, SURFACE, CATEGORICAL  # noqa: E402
import tracking  # noqa: E402


def parse_events(text):
    out = []
    for part in str(text).replace(" ", "").split(","):
        if not part:
            continue
        if "-" in part:
            a, b = part.split("-", 1)
            out.extend(range(int(a), int(b) + 1))
        else:
            out.append(int(part))
    return out


class Data:
    """One run's event data: L0's pulses and templates (and the run's raw files, for the waveforms), L1's hits and
    calibration, and the run's tracks: those of an L2 muons folder (tracks_folder; several runs: the tracks with
    run == run_index), or, without one, reconstructed here from the L1 hits (tracking.run_tracks). The hit numbers
    of the tracks (points 'hit', tracks 'hit_<layer>') are turned into rows of H, the run's L1 hits."""

    def __init__(self, run, tracks_folder=None, run_index=0, setup_path=None):
        self.l0, self.l1 = mc.l0_of(run), mc.l1_of(run)
        self.folder = self.l1
        lp = mc.need_file(self.l0, mc.L0_FILE, "../L0/run_l0.py")
        hp = mc.need_file(self.l1, mc.L1_FILE, "../L1/run_l1.py")
        self.setup = mc.setup_of(self.l0, setup_path)
        self.pinfo = mc.read_info(lp)
        info1 = mc.read_info(hp)
        f = mc.open_root(lp)
        has_templates = bool(f.Get("templates"))
        f.Close()
        fit = has_templates and self.pinfo["pulse_settings"].get("timing") == "fit"
        self.P = mc.read_tree(lp, "pulses", ["channel", "entry", "ttt", "t_ns", "edge", "baseline", "height", "flags"]
                              + (["edge_cfd", "fit_amp"] if fit else []))
        self.templates = {}
        if fit:
            tm = mc.read_tree(lp, "templates")
            for chid in np.unique(tm["channel"]):
                sel = tm["channel"] == chid
                self.templates[int(chid)] = (tm["x_ns"][sel], tm["y"][sel])
        self.H = mc.read_tree(hp, "hits", ["event", "hit", "paddle", "layer", "kind", "t_ns", "tdiff_ns", "hA", "hB",
                                           "pulseA", "pulseB", "x", "y", "z", "u_meas", "t_cross_ns", "sx", "sy",
                                           "uamp", "hgeo", "hmip", "outside"])
        cal = mc.current_path(info1.get("calibration")) or os.path.join(self.l1, mc.CALIB_FILE)
        if not os.path.isfile(cal):
            cal = os.path.join(self.l1, mc.CALIB_FILE)
        if os.path.isfile(cal):
            self.calib = mc.read_json(cal)
        else:
            print(f"WARNING: no calibration for {self.l1}: the pages use the setup's default speeds and resolutions")
            self.calib = {"paddles": {}}
        if tracks_folder:
            tp = mc.need_file(tracks_folder, mc.TRACKS_FILE, "../L2/muons/tracks.py")
            T = mc.read_tree(tp, "tracks")
            mine = np.where(T["run"] == run_index)[0]
            self.Tr = {k: v[mine] for k, v in T.items()}
            Pt = mc.read_tree(tp, "points")
            keep = Pt["run"] == run_index
            self.Pts = {k: v[keep] for k, v in Pt.items()}
            self.Pts["track"] = self.Pts["track"] - (int(mine[0]) if len(mine) else 0)   # rows of this run's tracks
        else:
            self.Tr, self.Pts = tracking.run_tracks(self.l1, self.setup, self.calib, 0)
        rows = lambda hit: np.searchsorted(self.H["hit"], hit)                          # noqa: E731
        self.Pts["hit"] = rows(self.Pts["hit"])
        for L in self.setup.layers:
            h = self.Tr[f"hit_{L.name}"]
            self.Tr[f"hit_{L.name}"] = np.where(h >= 0, rows(np.maximum(h, 0)), -1)
        self.run = self.pinfo["run"]
        self.short = mc.short_run(self.run)
        # the run's ROOT files in step 1's order (entries count on from file to file), found again if moved;
        # opened only when a waveform is drawn (--waveforms)
        found = [mc.locate_raw(f, self.l0) for f in (self.pinfo.get("raw_files") or [self.pinfo.get("raw_file")])]
        self._raw_files = found if found and all(found) else None
        self._raw = False

    @property
    def raw(self):
        """The run's raw records (RawRecords), opened on first use; None without the raw files."""
        if self._raw is False:
            self._raw = RawRecords(self._raw_files) if self._raw_files else None
        return self._raw

    def waveform(self, chid, entry):
        return None if self.raw is None else self.raw.read(chid, entry)


class RawRecords:
    """The run's raw records, read back one at a time: each read opens the record's file, takes the entry's
    samples from its channel tree and closes the file again, so nothing stays in memory between reads. (Trees
    kept open keep the baskets they read: with 36 channels about 50 MB more per page, 2026-11-28.)
    A reduced run (../scripts/reduce_run.py, 2026-12-17): its files keep only some records, while L0 numbers the
    entries of the full run; reduction_entries.npz beside its reduction.json gives per channel the full-run entries
    kept (in order), so an entry is found again in the reduced files (a record that was not kept: None)."""

    def __init__(self, files):
        self.files = list(files)
        counts = {}
        for k, path in enumerate(self.files):
            f = mc.open_root(path)
            if f is None:
                sys.exit(f"ERROR: cannot open {path}")
            for chans in mc.channel_trees(f).values():
                for name in chans.values():
                    counts.setdefault(int(name[2:]), [0] * len(self.files))[k] = int(f.Get(name).GetEntries())
            f.Close()
        # first entry of each file per channel: entries count on from file to file, as step 1 numbers them
        self.starts = {chid: np.concatenate([[0], np.cumsum(n)]) for chid, n in counts.items()}
        self.kept = reduced_entries(self.files[0], {c: int(s[-1]) for c, s in self.starts.items()}) \
            if self.files else {}

    def read(self, chid, entry):
        kept = self.kept.get(int(chid))
        if kept is not None:                 # a reduced run: the full run's entry -> the reduced files' entry
            j = int(np.searchsorted(kept, entry))
            if j >= len(kept) or kept[j] != entry:
                return None
            entry = j
        starts = self.starts.get(int(chid))
        if starts is None or not 0 <= entry < starts[-1]:
            return None
        k = int(np.searchsorted(starts, entry, "right") - 1)
        f = mc.open_root(self.files[k])
        tree = f.Get(f"ch{int(chid)}")
        tree.SetBranchStatus("*", 0)
        for name in ("chdata", "nsamps"):
            tree.SetBranchStatus(name, 1)
        tree.GetEntry(int(entry - starts[k]))
        samples = np.frombuffer(tree.chdata, dtype=np.uint16, count=tree.nsamps).astype(np.float64)
        f.Close()
        return samples


def reduced_entries(path, have):
    """{channel: the full-run entries kept, sorted} of the reduced run that `path` belongs to (mc.REDUCTION_ENTRIES
    beside its reduction.json), for the channels whose files hold the reduced records (have: entries per channel in
    the files); {} for a run with its full raw data."""
    rec = mc.reduction_of(path)
    if rec is None:
        return {}
    npz = os.path.join(os.path.dirname(rec["path"]), mc.REDUCTION_ENTRIES)
    if not os.path.isfile(npz):
        print(f"WARNING: {npz} is missing: the waveforms of this reduced run cannot be found")
        return {c: np.zeros(0, np.int64) for c in have}
    with np.load(npz) as z:
        chans, full, start, ent = (z[k] for k in ("channels", "full", "start", "entries"))
    out = {}
    for i, c in enumerate(chans.tolist()):
        e = ent[start[i]:start[i + 1]]
        if have.get(c) == len(e):
            out[c] = e
        elif have.get(c) != int(full[i]):     # neither the reduced nor the full records: entries cannot be trusted
            print(f"WARNING: ch{c}: {have.get(c)} records in the files, {len(e)} kept and {int(full[i])} in the full "
                  f"run by {npz}: its waveforms are not shown")
            out[c] = np.zeros(0, np.int64)
    return out


READOUT_LEN = 2.0      # cm: the readout box drawn beyond each paddle end
VIEW_MARGIN = 0.8      # cm: a hit measured beyond the view is drawn this far inside its edge


def end_heights(d, e):
    """{(paddle index, end): pulse height} of every pulse of event e (two-end and one-end hits)."""
    out = {}
    for i in np.where(d.H["event"] == e)[0]:
        for end in ("A", "B"):
            if int(d.H[f"pulse{end}"][i]) >= 0:
                out[(int(d.H["paddle"][i]), end)] = float(d.H[f"h{end}"][i])
    return out


def paddle_box(p, view):
    """(x0, y0, width, height) of the paddle in a view: 'xy' from above, 'xz' or 'yz' from the side."""
    if view == "xy":
        return p.x - 0.5 * p.size_x, p.y - 0.5 * p.size_y, p.size_x, p.size_y
    if view == "xz":
        return p.x - 0.5 * p.size_x, p.z - 0.5 * p.thickness, p.size_x, p.thickness
    return p.y - 0.5 * p.size_y, p.z - 0.5 * p.thickness, p.size_y, p.thickness


def readout_box(p, end, view, aside=0):
    """(x0, y0, w, h) of an end's readout box beyond the paddle, and its label's anchor (x, y, alignment;
    top view only); None when the view looks along the paddle (its ends point at the viewer).
    aside = +1 or -1: the label sits next to the box on that side across the paddle, which leaves the
    space beyond the box to a hit drawn there."""
    sign = p.a_sign if end == "A" else -p.a_sign          # the end sits at + or - along the axis
    half, size = 0.5 * p.length, READOUT_LEN
    if view == "xy":   # label just beyond the box, growing away from the end (or next to the box)
        if p.axis == "x":
            x0 = p.x + sign * half + (0 if sign > 0 else -size)
            box = (x0, p.y - 0.5 * p.width, size, p.width)
            if aside:
                return box, (x0 + 0.5 * size, p.y + aside * (0.5 * p.width + 0.3),
                             dict(ha="center", va="bottom" if aside > 0 else "top"))
            return box, (p.x + sign * (half + size + 0.3), p.y, dict(ha="left" if sign > 0 else "right", va="center"))
        y0 = p.y + sign * half + (0 if sign > 0 else -size)
        box = (p.x - 0.5 * p.width, y0, p.width, size)
        if aside:
            return box, (p.x + aside * (0.5 * p.width + 0.3), y0 + 0.5 * size,
                         dict(ha="left" if aside > 0 else "right", va="center", rotation=90))
        return box, (p.x, p.y + sign * (half + size + 0.3),
                     dict(ha="center", va="bottom" if sign > 0 else "top", rotation=90))
    horizontal = "x" if view == "xz" else "y"
    if p.axis != horizontal:
        return None
    c = p.x if horizontal == "x" else p.y
    x0 = c + sign * half + (0 if sign > 0 else -size)
    return (x0, p.z - 0.5 * size, size, size), None


def clip_segment(a, b, box):
    """The part of the segment a -> b inside box = (x0, x1, y0, y1), or in 3D (x0, x1, y0, y1, z0, z1)
    (Liang-Barsky), or None. The track's arrow is drawn on this part: matplotlib leaves out an arrow whose tip
    lies outside the axes."""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    d = b - a
    t0, t1 = 0.0, 1.0
    for k in range(len(a)):
        for p, q in ((-d[k], a[k] - box[2 * k]), (d[k], box[2 * k + 1] - a[k])):
            if p == 0:
                if q < 0:
                    return None
                continue
            t = q / p
            if p < 0:
                t0 = max(t0, t)
            else:
                t1 = min(t1, t)
            if t0 >= t1:
                return None
    return tuple(a + t0 * d), tuple(a + t1 * d)


def fired_paddles(d, e):
    """{paddle index: True for a two-end hit, False for one end only} of the paddles that fired in event e."""
    ab = {}
    for i in np.where(d.H["event"] == e)[0]:
        k = int(d.H["paddle"][i])
        ab[k] = ab.get(k, False) or d.H["kind"][i] == mc.HIT_AB
    return ab


def outer_side(p):
    """+1 or -1: the side across the paddle away from the other paddles of its layer."""
    others = [q.y if p.axis == "x" else q.x for q in p.layer.paddles if q is not p]
    own = p.y if p.axis == "x" else p.x
    return 1 if not others or own >= float(np.mean(others)) else -1


def hit_points(d, row):
    """Every two-end hit of the track's layers at its own paddle: (x, y, z, sx, sy, paddle, hit, u, u_meas):
    the point and its errors as the track fit used them (setup [tracks] points: as measured, or the best
    estimate inside the paddle), and where tA - tB alone puts the hit."""
    s = d.setup
    T = d.Tr
    pts = []
    if d.Pts is not None:
        for j in np.where(d.Pts["track"] == row)[0]:
            p = s.paddles[int(d.Pts["paddle"][j])]
            # along the paddle as reconstruct.py: the resolution ("measured"), or the spread of the
            # measurement's Gaussian cut to the paddle ("inside"); across: the paddle's width / sqrt 12
            _, s_u = mc.track_point(d.Pts["u_meas"][j], p, mc.position_sigma(d.calib, p, s), s)
            across = p.width / math.sqrt(12)
            sx, sy = (float(s_u), across) if p.axis == "x" else (across, float(s_u))
            pts.append((d.Pts["x"][j], d.Pts["y"][j], d.Pts["z"][j], sx, sy, p, int(d.Pts["hit"][j]),
                        d.Pts["u"][j], d.Pts["u_meas"][j]))
    else:
        for L in s.layers:
            k = int(T[f"paddle_{L.name}"][row])
            if k >= 0:
                p = s.paddles[k]
                pts.append((T[f"x_{L.name}"][row], T[f"y_{L.name}"][row], T[f"z_{L.name}"][row],
                            T[f"sx_{L.name}"][row], T[f"sy_{L.name}"][row], p, int(T[f"hit_{L.name}"][row]),
                            T[f"u_{L.name}"][row], T[f"u_meas_{L.name}"][row]))
    return pts


def draw_views(d, row, axes, heights, norm, event=None, points=None):
    """The TOP view and two side views; row None: an event without a track (`event`, its `points`), no track line."""
    s = d.setup
    T = d.Tr
    e = int(T["event"][row]) if row is not None else int(event)
    pts = hit_points(d, row) if points is None else points
    top = mc.TopView(s)          # the TOP view is drawn turned as [display] top_up says; side views as set up
    # a hit that tA - tB alone puts beyond its paddle's end is drawn there (the hit itself, or with
    # [tracks] points = "inside" an open marker); that end's label moves aside
    beyond = {(p.index, "A" if um > 0 else "B") for x, y, z, sx, sy, p, hit, u, um in pts
              if np.isfinite(um) and abs(um) > 0.5 * p.length}
    ab = fired_paddles(d, e)
    # a paddle right under another one in the TOP view (three layers: the bottom paddles under the middle
    # ones) gets its readout boxes just beyond the upper paddle's, and the two share a two-line label
    below, hidden = {}, set()
    for p in sorted(top.paddles, key=lambda q: -q.z):
        for q in top.paddles:
            if (q.z > p.z and q.axis == p.axis and abs(q.x - p.x) < 0.5 and abs(q.y - p.y) < 0.5
                    and q.index not in below and q.index not in hidden):
                below[q.index] = p
                hidden.add(p.index)
                break
    ext = max(max(abs(p.x) + 0.5 * p.size_x, abs(p.y) + 0.5 * p.size_y) for p in s.paddles) + \
        READOUT_LEN * (2 if hidden else 1) + 7.5
    zs = [p.z for p in s.paddles]
    z_lo, z_hi = min(zs) - 9, max(zs) + 9
    zz = np.array([z_hi, z_lo])
    if row is not None:
        lx = T["ax"][row] + T["bx"][row] * (zz - T["z0"][row])
        ly = T["ay"][row] + T["by"][row] * (zz - T["z0"][row])
    for ax, view in zip(axes, ("xy", "xz", "yz")):
        for p in (top.paddles if view == "xy" else s.paddles):
            col = mc.layer_color(p.layer.index)
            x0, y0, w, h = paddle_box(p, view)
            fired = p.index in ab
            ax.add_patch(Rectangle((x0, y0), w, h, facecolor=col if fired else mc.GRID,
                                   alpha=(0.28 if ab.get(p.index) else 0.12) if fired else 0.55, lw=0, zorder=1))
            ax.add_patch(Rectangle((x0, y0), w, h, fill=False, edgecolor=col if fired else AXIS, zorder=2,
                                   lw=1.1 if fired else 0.7, ls="-" if (not fired or ab.get(p.index)) else (0, (3, 2))))
            for end in ("A", "B"):
                box = readout_box(p, end, view, outer_side(p) if (p.index, end) in beyond else 0)
                if box is None:
                    continue
                (bx0, by0, bw, bh), label = box
                sign = p.a_sign if end == "A" else -p.a_sign
                if view == "xy" and p.index in hidden:          # beyond the upper paddle's box
                    bx0, by0 = (bx0 + sign * READOUT_LEN, by0) if p.axis == "x" else (bx0, by0 + sign * READOUT_LEN)
                hgt = heights.get((p.index, end))
                face = mc.SEQUENTIAL(norm(hgt)) if hgt is not None else SURFACE
                ax.add_patch(Rectangle((bx0, by0), bw, bh, facecolor=face, edgecolor=INK2 if hgt is not None else AXIS,
                                       lw=0.7, zorder=3))
                if view == "xy" and p.index not in hidden:
                    tx, ty, align = label
                    text = f"{p.name}-{end}" + (f" {hgt:.0f}" if hgt is not None else "")
                    q = below.get(p.index)
                    q_h = None
                    if q is not None:                           # the paddle under it: its end on this side
                        q_end = "A" if q.a_sign == sign else "B"
                        q_h = heights.get((q.index, q_end))
                        text += f"\n{q.name}-{q_end}" + (f" {q_h:.0f}" if q_h is not None else "")
                        if (p.index, end) not in beyond:        # beyond both boxes
                            tx, ty = (tx + sign * READOUT_LEN, ty) if p.axis == "x" else (tx, ty + sign * READOUT_LEN)
                    ax.text(tx, ty, text, fontsize=6, color=INK2 if (hgt is not None or q_h is not None) else MUTED,
                            zorder=3, **align)
        # the track: a line through the detector with an arrow the way the particle went (down)
        if row is None:
            continue
        if view == "xy":
            start, stop = top.page(lx[0], ly[0]), top.page(lx[1], ly[1])
            box = (-ext + 0.3, ext - 0.3, -ext + 0.3, ext - 0.3)
        elif view == "xz":
            start, stop = (lx[0], zz[0]), (lx[1], zz[1])
            box = (-ext + 0.3, ext - 0.3, z_lo + 0.3, z_hi - 0.3)
        else:
            start, stop = (ly[0], zz[0]), (ly[1], zz[1])
            box = (-ext + 0.3, ext - 0.3, z_lo + 0.3, z_hi - 0.3)
        seg = clip_segment(start, stop, box)        # the part in view (a steep track leaves it)
        if seg is not None:
            ax.annotate("", xy=seg[1], xytext=seg[0], zorder=6, annotation_clip=False,
                        arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.3, mutation_scale=11, shrinkA=0, shrinkB=0))
    ax_xy, ax_xz, ax_yz = axes
    seen = {}
    shown = {"o": False, "edge": False, "hit_edge": False, "unused": False}
    lim = ext - VIEW_MARGIN
    unused = set()                  # hits of the track's layers that the fit did not use (another group)
    if d.Pts is not None and row is not None and "used" in d.Pts:
        unused = set(d.Pts["hit"][(d.Pts["track"] == row) & (d.Pts["used"] == 0)].astype(int).tolist())
    for x, y, z, sx, sy, p, hit, u, um in pts:
        col = mc.layer_color(p.layer.index)
        seen.setdefault(p.layer.name, col)
        kw = dict(fmt="o", ms=6.5, color=col, mec=SURFACE, mew=1.4, elinewidth=1.6, capsize=0, zorder=7)
        if hit in unused:
            kw.update(mfc=SURFACE, mec=col)
            shown["unused"] = True
        c = p.x if p.axis == "x" else p.y
        hp = c + p.a_sign * u                                # the hit point along the paddle's axis
        q = top.paddles[p.index]                             # the same paddle, the hit and its errors in the TOP view
        X, Y = top.page(x, y)
        SX, SY = top.errors(sx, sy)
        qc = q.x if q.axis == "x" else q.y
        qhp = qc + q.a_sign * u
        if abs(hp) > lim:          # measured beyond the view: a triangle at its edge in the views along the paddle
            shown["hit_edge"] = True
            edge = math.copysign(lim, qhp)
            mk = dict(ms=7, color=col, mec=SURFACE, mew=1.2, ls="none", zorder=7)
            ax_xy.plot(*((edge, Y) if q.axis == "x" else (X, edge)),
                       marker=(">" if qhp > 0 else "<") if q.axis == "x" else ("^" if qhp > 0 else "v"), **mk)
        else:
            ax_xy.errorbar(X, Y, xerr=SX, yerr=SY, **kw)
        for side, h, err, along in ((ax_xz, x, sx, p.axis == "x"), (ax_yz, y, sy, p.axis == "y")):
            if along and abs(hp) > lim:
                side.plot(math.copysign(lim, hp), z, marker=">" if hp > 0 else "<", ms=7, color=col, mec=SURFACE,
                          mew=1.2, ls="none", zorder=7)
            else:
                side.errorbar(h, z, xerr=err, **kw)
        # [tracks] points = "inside": the point lies inside; mark where tA - tB alone put it beyond the end
        if np.isfinite(um) and abs(um - u) > 1e-6 and abs(um) > 0.5 * p.length:
            pos = c + p.a_sign * um
            qpos = qc + q.a_sign * um                        # the same point in the TOP view
            pulled = abs(pos) > lim                          # further out than the view: drawn at its edge
            pos, qpos = min(max(pos, -lim), lim), min(max(qpos, -lim), lim)
            out, qout = (1 if pos > c else -1), (1 if qpos > qc else -1)
            shown["edge" if pulled else "o"] = True
            mk = dict(ms=5.5, mfc="none", mec=col, mew=1.2, ls="none", zorder=6)
            xm, ym = (qpos, q.y) if q.axis == "x" else (q.x, qpos)
            ax_xy.plot([X, xm], [Y, ym], color=col, lw=0.8, ls=":", zorder=6)
            ax_xy.plot(xm, ym, marker=("o" if not pulled else (">" if qout > 0 else "<") if q.axis == "x"
                                       else ("^" if qout > 0 else "v")), **mk)
            side, a = (ax_xz, x) if p.axis == "x" else (ax_yz, y)   # the side view along the paddle
            side.plot([a, pos], [z, z], color=col, lw=0.8, ls=":", zorder=6)
            side.plot(pos, z, marker=("o" if not pulled else ">" if out > 0 else "<"), **mk)
    # the room side (the wall): in the TOP view where top_up turns it, and in the side view across it
    side, label = s.display.get("side", ""), s.display.get("side_label", "")
    if side in ("+x", "-x", "+y", "-y") and label:
        band = 1.6
        page = top.side(side)
        sgn = 1 if page[0] == "+" else -1
        if page[1] == "y":
            ax_xy.add_patch(Rectangle((-ext, sgn * ext - (band if sgn > 0 else 0)), 2 * ext, band, color=AXIS, lw=0, zorder=1))
            ax_xy.text(0, sgn * (ext - 0.5 * band), label, ha="center", va="center", fontsize=7.5, color=INK, zorder=2)
        else:
            ax_xy.add_patch(Rectangle((sgn * ext - (band if sgn > 0 else 0), -ext), band, 2 * ext, color=AXIS, lw=0, zorder=1))
            ax_xy.text(sgn * (ext - 0.5 * band), 0, label, rotation=90, ha="center", va="center", fontsize=7.5, color=INK)
        sgn = 1 if side[0] == "+" else -1
        across = ax_yz if side[1] == "y" else ax_xz
        across.axvspan(sgn * ext - (band if sgn > 0 else 0), sgn * ext + (0 if sgn > 0 else band), color=AXIS, lw=0)
        across.text(sgn * (ext - 0.5 * band), 0.5 * (z_lo + z_hi), label, rotation=90, ha="center", va="center",
                    fontsize=7.5, color=INK)
    ax_xy.set_xlim(-ext, ext)
    ax_xy.set_ylim(-ext, ext)
    ax_xy.set_aspect("equal")
    top.label_axes(ax_xy)
    ax_xy.grid(False)
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], marker="o", ms=6.5, color=col, mec=SURFACE, mew=1.4, ls="none", label=f"{name} layer hit")
               for name, col in seen.items()]
    for show, marker, filled, text in ((shown["unused"], "o", False, "hit not used by the track fit"),
                                       (shown["hit_edge"], ">", True, "hit beyond the view, at its edge"),
                                       (shown["o"] or shown["edge"], "o", False, "from tA - tB alone (beyond the end)"),
                                       (shown["edge"], ">", False, "the same, beyond the view")):
        if show:
            handles.append(Line2D([], [], marker=marker, ms=5.5, ls="none", mew=1.2, label=text,
                                  **(dict(color=INK2, mec=SURFACE) if filled else dict(mfc="none", mec=INK2))))
    ax_xy.set_title("TOP view (seen from above" + (f", {top.up} up)" if top.turned else ")"), loc="left",
                    fontsize=8.5, color=INK2)
    for ax, lab, name in ((ax_xz, "x (cm)", "seen from the side (from -y)"), (ax_yz, "y (cm)", "seen from the side (from +x)")):
        ax.set_xlim(-ext, ext)
        ax.set_ylim(z_lo, z_hi)
        ax.set_xlabel(lab)
        ax.set_ylabel("z (cm)")
        ax.grid(False)
        ax.set_title(name, loc="left", fontsize=8.5, color=INK2)
        for layer in s.layers:
            ax.text(ext - 0.6, layer.z + 1.2, layer.name, ha="right", va="bottom", fontsize=7, color=INK2)
    return pts, handles


class Arrow3D(FancyArrowPatch):
    """An arrow between two points of a 3D axes (matplotlib draws arrows only in 2D): its two ends are projected
    onto the page at every draw."""

    def __init__(self, a, b, **kwargs):
        super().__init__((0, 0), (0, 0), **kwargs)
        self._ends = (a, b)

    def do_3d_projection(self, renderer=None):
        from mpl_toolkits.mplot3d import proj3d
        (xa, ya, za), (xb, yb, zb) = self._ends
        xs, ys, zs = proj3d.proj_transform(np.array([xa, xb]), np.array([ya, yb]), np.array([za, zb]), self.axes.M)
        self.set_positions((xs[0], ys[0]), (xs[1], ys[1]))
        return float(np.min(zs))


def draw_3d(d, row, ax, heights, norm, pts, e):
    """The 3D view: the setup as L0's setup_3d.png draws it (mc.draw_setup_3d: true proportions, the same angle,
    the wall and the [[objects]]) with event e in it: the paddles that fired in their layer's colour (dashed edges:
    one end only), the others pale, every readout box coloured by its pulse height as in the TOP view, the names
    of the paddles that fired beyond their A end (of two neighbours only the one with more signal), the hits (pts,
    as the track fit used them) and the fitted track
    as an arrow (row None: no track). A hit beyond the drawn box is drawn at its edge as a triangle. Returns the
    box's aspect (for fit_3d) and the names of the objects cut at the drawing's edge."""
    from matplotlib.colors import to_rgba
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    s, T = d.setup, d.Tr
    box = READOUT_LEN
    ab = fired_paddles(d, e)
    reach = max(max(abs(p.x) + 0.5 * p.size_x, abs(p.y) + 0.5 * p.size_y) for p in s.paddles) + box + 6.0
    zs = [L.z for L in s.layers]
    z_lo, z_hi = min(zs) - 8.0, max(zs) + 8.0
    side, label = s.display.get("side", ""), s.display.get("side_label", "")
    if side in mc.UNIT and label:                        # the wall: a pale plane at the setup's edge
        ux, uy = mc.UNIT[side]
        if ux:
            c = ux * reach
            wall, at = [[(c, -reach, z_lo), (c, reach, z_lo), (c, reach, z_hi), (c, -reach, z_hi)]], (c, 0.0, z_hi)
        else:
            c = uy * reach
            wall, at = [[(-reach, c, z_lo), (reach, c, z_lo), (reach, c, z_hi), (-reach, c, z_hi)]], (0.0, c, z_hi)
        ax.add_collection3d(Poly3DCollection(wall, facecolor=to_rgba(AXIS, 0.22), edgecolor=to_rgba(AXIS, 0.6),
                                             linewidths=0.6, zorder=0))
        ax.text(*at, f" {label}", fontsize=7.5, color=INK2, zorder=1)
    named = set()                 # names of fired paddles, most signal first, none right beside another (they
    for L in s.layers:            # would overlap at this size; the TOP view names every paddle)
        for p in sorted((q for q in L.paddles if q.index in ab),
                        key=lambda q: -(heights.get((q.index, "A"), 0) + heights.get((q.index, "B"), 0))):
            if all(math.hypot(p.x - q.x, p.y - q.y) > 1.5 * p.width for q in L.paddles if q.index in named):
                named.add(p.index)
    order = 2
    for L in sorted(s.layers, key=lambda L: L.z):        # drawn from the lowest up: the higher ones in front
        col = mc.layer_color(L.index)
        for p in L.paddles:
            fired = p.index in ab
            ax.add_collection3d(Poly3DCollection(
                mc.box_faces(p.x, p.y, p.z, p.size_x, p.size_y, p.thickness),
                facecolor=to_rgba(col, 0.3 if ab.get(p.index) else 0.15) if fired else to_rgba(mc.GRID, 0.3),
                edgecolor=to_rgba(col, 0.95) if fired else to_rgba(AXIS, 0.8), linewidths=0.9 if fired else 0.4,
                linestyles="-" if not fired or ab.get(p.index) else (0, (3, 2)), zorder=order))
            for end in p.channels:
                sign = p.a_sign if end == "A" else -p.a_sign
                off = sign * (0.5 * p.length + 0.5 * box)
                cx, cy = (p.x + off, p.y) if p.axis == "x" else (p.x, p.y + off)
                sx, sy = (box, p.width) if p.axis == "x" else (p.width, box)
                h = heights.get((p.index, end))
                ax.add_collection3d(Poly3DCollection(
                    mc.box_faces(cx, cy, p.z, sx, sy, p.thickness),
                    facecolor=mc.SEQUENTIAL(norm(h)) if h is not None else to_rgba(SURFACE, 0.9),
                    edgecolor=to_rgba(INK2 if h is not None else AXIS, 0.8), linewidths=0.4, zorder=order))
            if p.index in named and "A" in p.channels:   # the name just beyond the A end's readout
                off = p.a_sign * (0.5 * p.length + box + 0.8)
                tx, ty = (p.x + off, p.y) if p.axis == "x" else (p.x, p.y + off)
                ax.text(tx, ty, p.z, p.name, fontsize=6.3, color=INK, zorder=order + 1,
                        ha="right" if (p.a_sign < 0) == (p.axis == "x") else "left", va="center")
        order += 2
    cut = set()
    for o in s.objects:                                  # boxes that are not paddles, between the layers they lie in
        col = mc.OBJECT_COLOR.get(o["kind"], MUTED)
        (cx, cy, cz), (sx, sy, sz) = o["centre"], o["size"]
        x0, x1 = max(cx - sx / 2, -reach), min(cx + sx / 2, reach)       # a big plate is cut at the drawing's edge
        y0, y1 = max(cy - sy / 2, -reach), min(cy + sy / 2, reach)
        if (x1 - x0, y1 - y0) != (sx, sy):
            cut.add(o["name"])
        ax.add_collection3d(Poly3DCollection(mc.box_faces(0.5 * (x0 + x1), 0.5 * (y0 + y1), cz, x1 - x0, y1 - y0, sz),
                                             facecolor=to_rgba(col, 0.3), edgecolor=to_rgba(col, 0.9), linewidths=0.6,
                                             zorder=2 * sum(L.z < cz for L in s.layers) + 1))
    over = order + 10                                    # the track and the hits over everything
    for x, y, z, sx, sy, p, hit, u, um in pts:
        out = abs(x) > reach or abs(y) > reach
        ax.plot([min(max(x, -reach), reach)], [min(max(y, -reach), reach)], [z], ls="none", zorder=over + 1,
                marker=">" if out else "o", ms=6 if out else 5.5, color=mc.layer_color(p.layer.index), mec=SURFACE,
                mew=1.1)
    if row is not None:
        zz = np.array([z_hi, z_lo])
        lx = T["ax"][row] + T["bx"][row] * (zz - T["z0"][row])
        ly = T["ay"][row] + T["by"][row] * (zz - T["z0"][row])
        seg = clip_segment((lx[0], ly[0], zz[0]), (lx[1], ly[1], zz[1]), (-reach, reach, -reach, reach, z_lo, z_hi))
        if seg is not None:
            ax.add_artist(Arrow3D(seg[0], seg[1], arrowstyle="-|>", color=INK, lw=1.3, mutation_scale=11,
                                  shrinkA=0, shrinkB=0, zorder=over))
    ax.set_xlim(-reach, reach)
    ax.set_ylim(-reach, reach)
    ax.set_zlim(z_lo, z_hi)
    aspect = (2 * reach, 2 * reach, z_hi - z_lo)
    ax.set_box_aspect(aspect, zoom=1.0)                  # true proportions; fit_3d sizes it to the column
    for axis, name in ((ax.xaxis, "x"), (ax.yaxis, "y")):
        axis.set_label_text(f"{name} (cm)", color=INK2, fontsize=8)
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.set_pane_color(to_rgba(SURFACE, 0.0))
    layers = sorted(s.layers, key=lambda L: L.z)
    ax.set_zticks([L.z for L in layers])                 # grid lines at the layers, named by their tick labels
    ax.set_zticklabels([L.name for L in layers], fontsize=7.5, color=INK2)
    ax.tick_params(labelsize=7, colors=INK2, pad=0)
    ax.view_init(elev=20, azim=-45)
    ax.set_title("3D view (true proportions, as L0's setup_3d)", loc="left", fontsize=8.5, color=INK2)
    return aspect, cut


def fit_3d(ax, aspect, fill=0.88):
    """Zoom a drawn 3D axes (ax.M of the last draw, made with zoom 1) so that its box fills `fill` of the axes'
    width or height, whichever it reaches first: a tall stack of three layers and a low one of two both use
    their column. The perspective makes the size not quite proportional to the zoom: twice is close enough."""
    from mpl_toolkits.mplot3d import proj3d
    zoom = 1.0
    for k in range(2):
        if k:
            ax.figure.canvas.draw()
        (x0, x1), (y0, y1), (z0, z1) = ax.get_xlim(), ax.get_ylim(), ax.get_zlim()
        c = np.array([(x, y, z) for x in (x0, x1) for y in (y0, y1) for z in (z0, z1)])
        xs, ys, _ = proj3d.proj_transform(c[:, 0], c[:, 1], c[:, 2], ax.M)
        pix = ax.transData.transform(np.column_stack([xs, ys]))
        bb = ax.get_window_extent()
        zoom *= fill * min(bb.width / np.ptp(pix[:, 0]), bb.height / np.ptp(pix[:, 1]))
        ax.set_box_aspect(aspect, zoom=zoom)


def info_table(d, row, ax, pts):
    s = d.setup
    T = d.Tr
    ax.axis("off")
    fl = mc.flag_text(int(T["flags"][row]), mc.TRACK_FLAGS)
    rows = [("zenith θ", f"{T['theta_deg'][row]:.1f} ± {T['sigma_theta_deg'][row]:.1f}°"),
            ("azimuth φ (arrival)", f"{T['phi_deg'][row]:.0f}°"),
            ("path between layers", f"{T['s_cm'][row]:.1f} cm"),
            ("time of flight", f"{T['tof_ns'][row]:.2f} ns"),
            ("light would need", f"{T['tof_expected_ns'][row]:.2f} ns"),
            ("β (no time offsets)", f"{T['beta'][row]:.2f}"),
            ("track flags", fl)]
    lines = [f"{k:<21}{v}" for k, v in rows]
    inside = s.tracks["points"] == "inside"
    lines += ["", f"{'hit':<6}{'u ± σ cm':>11}" + (f"{'meas.':>7}" if inside else "") + f"{'hA':>6}{'hB':>6}{'tA-tB':>7}"]
    for x, y, z, sx, sy, p, i, u, um in pts:
        su = sx if p.axis == "x" else sy
        lines.append(f"{p.name:<6}{f'{u:+.1f} ± {su:.1f}':>11}" + (f"{um:>+7.1f}" if inside else "") +
                     f"{d.H['hA'][i]:>6.0f}{d.H['hB'][i]:>6.0f}{d.H['tdiff_ns'][i]:>+7.2f}")
    lines += [""] + (["u ± σ: along the paddle, + towards end A:", "   best estimate inside the paddle and",
                      "   its error, as the track fit used them", "meas.: from tA - tB alone"] if inside else
                     ["u ± σ: along the paddle, + towards end A:", "   from tA - tB as measured, and the",
                      "   resolution (as the track fit used them)"]) + \
        ["hA, hB: pulse heights (ADC)", "tA-tB in ns"]
    ax.text(0.0, 1.0, "\n".join(lines), transform=ax.transAxes, ha="left", va="top", fontsize=7.4, color=INK,
            family="monospace", linespacing=1.45)


def no_track_table(d, e, ax, pts):
    """Every hit of event e (an event without a track) in a table; returns the time of its first hit (ns)."""
    s = d.setup
    idx = np.where(d.H["event"] == e)[0]
    t0 = float(np.min(d.H["t_ns"][idx]))
    ax.axis("off")
    kinds = {mc.HIT_AB: "A and B", mc.HIT_A_ONLY: "A only", mc.HIT_B_ONLY: "B only"}
    lines = ["no track: a two-end hit in fewer", "than two layers", "",
             f"{'hit':<6}{'ends':<9}{'u cm':>6}{'hA':>6}{'hB':>6}{'t ns':>7}"]
    u_of = {hit: u for x, y, z, sx, sy, p, hit, u, um in pts}
    for i in idx:
        p = s.paddles[int(d.H["paddle"][i])]
        u = f"{u_of[int(i)]:+.1f}" if int(i) in u_of else "-"
        hA = f"{d.H['hA'][i]:.0f}" if int(d.H["pulseA"][i]) >= 0 else "-"
        hB = f"{d.H['hB'][i]:.0f}" if int(d.H["pulseB"][i]) >= 0 else "-"
        lines.append(f"{p.name:<6}{kinds.get(int(d.H['kind'][i]), '?'):<9}{u:>6}{hA:>6}{hB:>6}"
                     f"{d.H['t_ns'][i] - t0:>+7.2f}")
    lines += ["", "u: along the paddle from tA - tB,", "   + towards end A (two-end hits)", "hA, hB: pulse heights (ADC)",
              "t: hit time from the event's first", "   hit (two-end: (tA + tB) / 2)"]
    ax.text(0.0, 1.0, "\n".join(lines), transform=ax.transAxes, ha="left", va="top", fontsize=7.4, color=INK,
            family="monospace", linespacing=1.45)
    return t0


def draw_waveforms(d, row, ax, az, event=None, t_event=None):
    """The event's records (left) and their rising edges divided by the height (right); row None: an event
    without a track (`event`, its first hit's time `t_event`)."""
    s = d.setup
    T = d.Tr
    e = int(T["event"][row]) if row is not None else int(event)
    t_event = T["t_ns"][row] if row is not None else float(t_event)
    ps = d.pinfo["pulse_settings"]
    ref = int(d.pinfo["trigger_sample"])
    origin = int(d.pinfo["ttt_origin"])
    frac = float(ps["cfd_fraction"])
    mhz = float(ps.get("lowpass_mhz", 0) or 0)
    rows = []
    for i in np.where(d.H["event"] == e)[0]:
        for end in ("A", "B"):
            k = int(d.H[f"pulse{end}"][i])
            if k >= 0:
                rows.append((int(d.H["paddle"][i]), end, k))
    rows.sort()
    lowpass = mc.lowpass
    from matplotlib.lines import Line2D
    times, handles = [], []
    for n, (pi, end, k) in enumerate(rows[:8]):
        chid = int(d.P["channel"][k])
        w = d.waveform(chid, d.P["entry"][k])
        if w is None:
            continue
        sign = 1 if d.pinfo["channels"].get(str(chid), {}).get("positive", True) else -1
        y_raw = (w - d.P["baseline"][k]) * sign
        y = ((lowpass(w[None, :], mhz, ps.get("lowpass_kind", "gauss"))[0] - d.P["baseline"][k]) * sign
             if mhz > 0 else y_raw)
        t = ((int(d.P["ttt"][k]) - origin) * mc.NS_PER_TICK + (np.arange(len(w)) - ref) * mc.NS_PER_SAMPLE
             - s.time_offset(chid) - t_event)
        col = CATEGORICAL[n % len(CATEGORICAL)]
        p = s.paddles[pi]
        h = float(d.P["height"][k])
        tp = d.P["t_ns"][k] - t_event
        amp = float(d.P["fit_amp"][k]) if "fit_amp" in d.P else float("nan")
        fitted = np.isfinite(amp) and chid in d.templates
        level = frac * (amp if fitted else h)          # the pulse time is where the (fitted) edge reaches this
        mark = "D" if fitted else "o"                  # the same marker for the pulse time in both panels
        ax.plot(t, y, color=col, lw=0.9)
        ax.plot(tp, level, mark, ms=5, color=col, mec=SURFACE, mew=1.2, zorder=4)
        handles.append(Line2D([], [], color=col, lw=1.2, marker=mark, ms=5, mec=SURFACE, mew=1.0,
                              label=f"{p.name}-{end}  ch{chid}  {h:.0f} ADC"))
        az.plot(t, y_raw / h, "o", ms=2.6, color=col, alpha=0.45 if mhz > 0 else 0.9, mew=0)
        if fitted:
            j = int(math.floor(d.P["edge_cfd"][k])) + np.arange(int(ps["fit_window"][0]), int(ps["fit_window"][1]) + 1)
            j = j[(j >= 0) & (j < len(t))]
            tx, ty = d.templates[chid]
            tt = np.linspace(t[j[0]], t[j[-1]], 200)
            az.plot(t, y / h, color=col, lw=0.8, alpha=0.75)
            az.plot(tt, amp * np.interp(tt - tp, tx, ty, left=0.0, right=ty[-1]) / h, color=col, lw=2.2,
                    alpha=0.5, solid_capstyle="round", zorder=3)
            az.plot(t[j], y[j] / h, "o", ms=3.8, color=col, mec=SURFACE, mew=0.6, zorder=4)
        else:
            az.plot(t, y / h, color=col, lw=1.2)
        az.plot(tp, level / h, mark, ms=6, color=col, mec=SURFACE, mew=1.2, zorder=5)
        az.axvline(tp, color=col, lw=0.7, alpha=0.6)
        times.append((p, end, tp))
    if not times:
        for a in (ax, az):
            a.text(0.5, 0.5, "raw waveforms not available", transform=a.transAxes, ha="center", color=MUTED)
        return
    t0, t1 = min(x[2] for x in times), max(x[2] for x in times)
    ax.set_xlim(t0 - 60, t0 + 340)
    ax.axhline(0, color=AXIS, lw=0.8)
    ax.set_xlabel("time from the event's first hit (ns)")
    ax.set_ylabel("ADC above the baseline")
    mc.headroom(ax, 1.2)
    legend = dict(handles=handles, fontsize=6.5, ncol=2 if len(handles) > 4 else 1)   # the same in both panels
    ax.legend(loc="upper right", **legend)
    az.legend(loc="upper left", **legend)
    filt = f"{ps.get('lowpass_kind')} low-pass {mhz:g} MHz" if mhz > 0 else "no filter"
    ax.set_title(f"the records ({filt}); {'◆' if d.templates else '●'} = pulse time of each channel",
                 loc="left", fontsize=8.5, color=INK2)
    az.set_xlim(t0 - 14, t1 + 10)
    az.set_ylim(-0.15, 1.15)
    az.axhline(frac, color=MUTED, lw=0.8, ls="--")
    az.axhline(0, color=AXIS, lw=0.8)
    az.set_xlabel("time from the event's first hit (ns)")
    az.set_ylabel("signal / pulse height")
    if d.templates:
        az.set_title(f"rising edges / height: thin = {'filtered' if mhz > 0 else 'samples'}, big dots = the samples "
                     f"each fit uses, thick = fitted template;\n◆ = pulse time ({frac:.0%} of the fitted height); "
                     f"faint dots = raw samples (2 ns)", loc="left", fontsize=8, color=INK2)
    else:
        az.set_title(f"rising edges: dots = samples (2 ns), lines = {'filtered' if mhz > 0 else 'between samples'}; "
                     f"dashed: {frac:.0%}, where each pulse's time is taken", loc="left", fontsize=8.5, color=INK2)
    by_paddle = {}
    for p, end, tp in times:
        by_paddle.setdefault(p.name, {})[end] = tp
    lines = [f"{name}: tA - tB = {ends['A'] - ends['B']:+.2f} ns" for name, ends in by_paddle.items()
             if "A" in ends and "B" in ends]
    if row is not None and np.isfinite(T["tof_ns"][row]):
        lines.append(f"time of flight {T['tof_ns'][row]:.2f} ns (light {T['tof_expected_ns'][row]:.2f})")
    az.text(0.98, 0.04, "\n".join(lines), transform=az.transAxes, ha="right", va="bottom", fontsize=7.5,
            color=INK2, linespacing=1.5, bbox=dict(boxstyle="round,pad=0.45", fc=SURFACE, ec=mc.GRID, lw=0.6))


def views_page(d, row, out_dir, title, sub, foot, prefix="", event=None, points=None):
    """The page of one event, event_<n>.png: the TOP view (left), the side views from -y and from +x (middle) and
    the 3D view (right); under them the hit markers' legend and the readout boxes' colour scale. row None: an
    event without a track (`event`, its `points`). Returns its path."""
    from matplotlib.colors import Normalize
    from matplotlib.colorbar import ColorbarBase
    e = int(d.Tr["event"][row]) if row is not None else int(event)
    heights = end_heights(d, e)
    norm = Normalize(vmin=0, vmax=max(max(heights.values()) if heights else 1, 1))
    fig = plt.figure(figsize=(16.5, 7.9))
    gs = GridSpec(2, 3, figure=fig, width_ratios=[1.3, 1.0, 1.25], hspace=0.42, wspace=0.2,
                  top=0.87, bottom=0.17, left=0.05, right=0.99)
    ax_xy = fig.add_subplot(gs[0:2, 0])
    ax_xz, ax_yz = fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 1])
    ax_3d = fig.add_subplot(gs[0:2, 2], projection="3d", computed_zorder=False)
    pts, handles = draw_views(d, row, (ax_xy, ax_xz, ax_yz), heights, norm, event=e, points=points)
    aspect, cut = draw_3d(d, row, ax_3d, heights, norm, pts, e)
    fig.canvas.draw()
    fit_3d(ax_3d, aspect)
    # under the 2D views (below their x labels): the hit markers left, the colour scale under the side views
    renderer = fig.canvas.get_renderer()
    low = min(a.get_tightbbox(renderer).y0 for a in (ax_xy, ax_xz, ax_yz)) / fig.bbox.height
    left, mid = ax_xy.get_position().x0, ax_yz.get_position()
    if handles:
        fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(left, low - 0.01), ncol=min(len(handles), 3),
                   fontsize=7.5, frameon=False, handletextpad=0.4, columnspacing=1.6)
    cax = fig.add_axes([mid.x0, low - 0.045, 0.85 * mid.width, 0.018])
    cb = ColorbarBase(cax, cmap=mc.SEQUENTIAL, norm=norm, orientation="horizontal")
    cb.outline.set_visible(False)
    cb.set_label("readout boxes: pulse height in this event (ADC)", color=INK2, fontsize=7.5)
    cax.tick_params(labelsize=7)
    if d.setup.objects:                                  # under the 3D view: what its other boxes are
        from matplotlib.colors import to_rgba
        from matplotlib.patches import Patch
        objs = [Patch(facecolor=to_rgba(mc.OBJECT_COLOR.get(o["kind"], MUTED), 0.45),
                      edgecolor=mc.OBJECT_COLOR.get(o["kind"], MUTED),
                      label=f"{o['name']} ({' x '.join(f'{v:g}' for v in o['size'])} cm"
                            + (", cut at the drawing's edge)" if o["name"] in cut else ")")) for o in d.setup.objects]
        fig.legend(handles=objs, loc="upper left", bbox_to_anchor=(ax_3d.get_position().x0, low - 0.01), ncol=1,
                   fontsize=7.5, frameon=False, handlelength=1.4, handletextpad=0.5)
    fig.text(0.05, 0.975, title, ha="left", va="top", fontsize=12, color=INK)
    fig.text(0.05, 0.94, sub, ha="left", va="top", fontsize=8.5, color=INK2)
    mc.footer(fig, foot)
    path = os.path.join(out_dir, f"{prefix}event_{e}.png")
    mc.save_figure(fig, path)
    return path


def waveform_page(d, row, out_dir, title, prefix="", event=None, points=None):
    """The second page of an event (--waveforms), event_<n>_waveforms.png: its records and rising edges
    (draw_waveforms) and its hits in a table. row None: an event without a track (`event`, its `points`).
    Returns its path."""
    e = int(d.Tr["event"][row]) if row is not None else int(event)
    fig = plt.figure(figsize=(16.0, 5.8))
    gs = GridSpec(1, 3, figure=fig, width_ratios=[1.0, 1.0, 0.62], wspace=0.22, top=0.83, bottom=0.12,
                  left=0.05, right=0.985)
    ax_w, ax_z, ax_info = (fig.add_subplot(gs[0, k]) for k in range(3))
    if row is not None:
        info_table(d, row, ax_info, hit_points(d, row) if points is None else points)
        t0 = None
    else:
        t0 = no_track_table(d, e, ax_info, event_points(d, e) if points is None else points)
    if d.raw is not None:
        draw_waveforms(d, row, ax_w, ax_z, event=e, t_event=t0)
    else:
        for a in (ax_w, ax_z):
            a.axis("off")
            a.text(0.5, 0.5, "waveforms not drawn (no raw file)", transform=a.transAxes, ha="center", color=MUTED)
    fig.text(0.05, 0.965, f"{title}  ·  waveforms and hits", ha="left", va="top", fontsize=12, color=INK)
    mc.footer(fig, f"{d.run}  ·  setup {d.setup.name}  ·  the views of this event: {prefix}event_{e}.png")
    path = os.path.join(out_dir, f"{prefix}event_{e}_waveforms.png")
    mc.save_figure(fig, path)
    return path


def event_page(d, row, out_dir, waveforms=False, note=None, prefix=""):
    """The page of one track's event (views_page), and with waveforms its waveform page too; `note` (optional) is
    added to the title line. Returns the path of the page."""
    s = d.setup
    T = d.Tr
    e = int(T["event"][row])
    title = f"Event {e}  ·  {d.short}  ·  {T['t_ns'][row] * 1e-9:.6f} s into the run" + (f"  ·  {note}" if note else "")
    lt = [(L.name, T[f"t_{L.name}"][row]) for L in s.layers if np.isfinite(T[f"t_{L.name}"][row])]
    sub = (f"zenith {T['theta_deg'][row]:.1f} ± {T['sigma_theta_deg'][row]:.1f}°, azimuth {T['phi_deg'][row]:.0f}° "
           f"(arrival), path {T['s_cm'][row]:.1f} cm, time of flight {T['tof_ns'][row]:.2f} ns (light would need "
           f"{T['tof_expected_ns'][row]:.2f} ns), "
           + (f"β {T['beta'][row]:.2f} (no time offsets)" if np.isfinite(T['beta'][row]) else "no β (poor timing)")
           + (f", χ²/ndf {T['chi2'][row]:.1f}/{int(T['ndf'][row])}" if T['ndf'][row] > 0 else "")
           + (", layer times after the first: " + ", ".join(f"{n} {t - min(v for _, v in lt):+.2f}" for n, t in lt)
              + " ns" if lt else "")
           + f", track flags {mc.flag_text(int(T['flags'][row]), mc.TRACK_FLAGS)}")
    if s.tracks["points"] == "inside":
        bars = ("bars: ±1σ of each hit as the track fit used it (along the paddle: from the timing, cut to the "
                "paddle, so smaller near an end; across: width / √12)  ·  open marker: where tA - tB alone puts "
                "a hit that lies beyond its paddle's end")
    else:
        bars = ("each hit as measured, as in L1's heat maps: along the paddle from tA - tB (near an end it can lie "
                "beyond the paddle), across on the centre line  ·  bars: ±1σ as the track fit used them (along: "
                "the resolution; across: width / √12)")
    foot = (f"{d.run}  ·  setup {s.name}  ·  filled: paddle seen at both ends (dashed outline: one end)  ·  arrow: "
            f"the fitted track, the way the particle went\n" + bars)
    path = views_page(d, row, out_dir, title, sub, foot, prefix)
    if waveforms:
        waveform_page(d, row, out_dir, title, prefix)
    return path


def event_points(d, e):
    """The two-end hits of event e as points, as the track fit would take them (tracking.track_points)."""
    idx = np.where((d.H["event"] == e) & (d.H["kind"] == mc.HIT_AB))[0]
    if not len(idx):
        return []
    X = tracking.track_points({k: v[idx] for k, v in d.H.items()}, d.setup, d.calib)
    return [(X["x"][j], X["y"][j], X["z"][j], X["sx"][j], X["sy"][j], d.setup.paddles[int(d.H["paddle"][i])],
             int(i), X["u"][j], X["u_meas"][j]) for j, i in enumerate(idx)]


def event_page_no_track(d, e, out_dir, waveforms=False, note=None, prefix=""):
    """The page of an event without a track (no two-end hit in two layers): the paddles that fired and its two-end
    hits as measured in the four views; with waveforms also its waveform page, with every hit in a table."""
    s = d.setup
    pts = event_points(d, e)
    idx = np.where(d.H["event"] == e)[0]
    t0 = float(np.min(d.H["t_ns"][idx]))
    title = f"Event {e}  ·  {d.short}  ·  {t0 * 1e-9:.6f} s into the run" + (f"  ·  {note}" if note else "")
    sub = f"{len(idx)} hit{'s' if len(idx) != 1 else ''}, no track (no fit, no arrow)"
    foot = (f"{d.run}  ·  setup {s.name}  ·  filled: paddle seen at both ends (dashed outline: one end)\n"
            "two-end hits as measured: along the paddle from tA - tB, across on the centre line  ·  bars: ±1σ "
            "(along: the resolution; across: width / √12)")
    path = views_page(d, None, out_dir, title, sub, foot, prefix, event=e, points=pts)
    if waveforms:
        waveform_page(d, None, out_dir, title, prefix, event=e, points=pts)
    return path


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", help="L2 muons folder (one run or several)")
    ap.add_argument("--run", default=None,
                    help="With several runs: the run to draw (its number or its line in runs.txt from 0; default the "
                         "first)")
    ap.add_argument("--events", default=None, help="Event numbers, e.g. 12,57,300-310")
    ap.add_argument("--first", type=int, default=10, help="The first N tracks (default 10)")
    ap.add_argument("--all", "--all-events", dest="all", action="store_true",
                    help="Every track (a 30-minute run: ~640 pages)")
    ap.add_argument("--several", type=int, default=0,
                    help="Also the first N tracks with several paddles of one layer (default 0)")
    ap.add_argument("--waveforms", action="store_true",
                    help="Also a second page per event, event_<n>_waveforms.png: the waveforms and the hit table "
                         "(needs the raw ROOT files)")
    ap.add_argument("--no-waveforms", action="store_true", help=argparse.SUPPRESS)   # the default since 2026-12-11
    ap.add_argument("--setup", default=None, help="Setup file (default: the one L0 used)")
    args = ap.parse_args()
    folder = os.path.realpath(args.folder)
    runs, _ = folder_runs(folder)
    k = 0
    if args.run is not None:
        nums = [mc.run_number(r) for r in runs]
        k = nums.index(int(args.run)) if int(args.run) in nums else int(args.run)
    events = parse_events(args.events) if args.events else None
    run(folder, events, None if args.all else args.first, args.waveforms, args.setup, args.several, k)


def folder_runs(folder):
    """The runs of an L2 muons folder and whether its tracks.root holds their tracks (one run; folders made before
    2026-12-14 also for several). Several runs now: track_sums.npz only, the pages make the run's tracks again (with
    its own calibration)."""
    tp, sp = os.path.join(folder, mc.TRACKS_FILE), os.path.join(folder, "track_sums.npz")
    sums_runs = None
    if os.path.isfile(sp):
        with np.load(sp, allow_pickle=False) as z:
            sums_runs = json.loads(str(z["info"])).get("runs", [])
    if os.path.isfile(tp):                   # not a joined file of other runs (made before runs were added: --add)
        runs = mc.read_info(tp).get("runs", [])
        if sums_runs is None or runs == sums_runs:
            return runs, True
    if sums_runs is not None:
        return sums_runs, False
    sys.exit(f"ERROR: no {mc.TRACKS_FILE} or track_sums.npz in {folder}: run ../L2/muons/tracks.py first")


def run(folder, events=None, first=10, waveforms=False, setup_path=None, several=0, run_index=0):
    """Event pages of one run of an L2 muons folder (several runs: the one in line run_index of runs.txt), in
    folder/event_displays, with waveforms also the waveform pages; returns the list of event pages."""
    runs, joined = folder_runs(folder)
    runs = [mc.current_path(r) for r in runs]
    d = Data(runs[run_index], folder if joined else None, run_index, setup_path)
    prefix = f"{mc.short_run(d.run)}_" if len(runs) > 1 else ""
    if events is not None:
        rows = [int(np.where(d.Tr["event"] == e)[0][0]) for e in events if (d.Tr["event"] == e).any()]
        missing = [e for e in events if not (d.Tr["event"] == e).any()]
        if missing:
            print(f"Note: no track in event(s) {', '.join(map(str, missing))}")
    else:
        rows = list(range(len(d.Tr["event"]) if first is None else min(first, len(d.Tr["event"]))))
    if several:
        odd = np.where((d.Tr["flags"] & (mc.TRACK_ADJACENT | mc.TRACK_AMBIGUOUS)) != 0)[0]
        rows += [int(r) for r in odd if int(r) not in rows][:several]
    out_dir = os.path.join(folder, mc.DISPLAY_DIR)
    os.makedirs(out_dir, exist_ok=True)
    if len(rows) > 50:
        print(f"Drawing {len(rows)} event pages" + (" and their waveform pages" if waveforms else ""))
    if waveforms and d.raw is None:
        print(f"Note: raw file {d.pinfo.get('raw_file')} not found: waveform pages without waveforms")
    made = []
    bar = mc.Progress("Event pages", max(len(rows), 1))
    for row in rows:
        made.append(event_page(d, row, out_dir, waveforms, prefix=prefix))
        bar.update(1, f"event {int(d.Tr['event'][row])}")
    bar.close()
    print(f"Saved {len(made)} pages in {out_dir}")
    return made


if __name__ == "__main__":
    main()
