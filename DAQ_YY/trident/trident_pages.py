#!/usr/bin/env python3
"""
trident_pages.py  -  step 3 of the trident candidate selection (L1): event pages to look at

Draws the L0 event page (../analysis/event_display.py: the setup from above and from two sides with every
two-end hit, the info table, the waveforms) of the kept events, grouped by class and pattern, and of a few
rejected ones to check the rejection, into event_displays/ of the trident folder:
    event_displays/<group>/event_<n>.png   n = the L0 event number; groups: dense_1+1, candidate_<pattern>
                                           for the 8 most frequent patterns, candidate_other (the rest),
                                           rejected_edge, rejected_pileup
    event_displays/pages.txt               one line per page: group, event, time, per layer hits, signal,
                                           spread and time spread
Each kept group gets up to pages_per_group pages (default 20), each rejected one pages_rejected (5), the
first ones of the run. Pages of an earlier call in these groups are removed first. Each page's title adds
the class, the pattern (two-end hits per layer, top first) and the signal of each layer (MIP).

Usage:
    python3 trident_pages.py /data/data/jiancheng/DAQ_yy_data/run00073/trident
    python3 trident_pages.py FOLDER --pages 50          # 50 per kept group
    python3 trident_pages.py FOLDER --all               # every kept event (thousands: ~1.2 s and 0.3 MB each)
    python3 trident_pages.py FOLDER --events 12,57      # these events (L0 numbers), into chosen/
    python3 trident_pages.py FOLDER --no-waveforms
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import glob

import numpy as np

import trident_common as tc
from trident_common import mc
import event_display as ed

TOP_PATTERNS = 8      # candidate patterns with a group of their own; the rest share candidate_other


def pattern_of(E, names, r):
    return tc.pattern_text([E[f"n_ab_{nm}"][r] for nm in names])


def page_groups(E, names, per_group, per_rejected, everything=False, chosen=None):
    """[(group folder, [rows of trident.root's events])]; rows in time order."""
    if chosen is not None:
        rows = [int(r) for r in np.flatnonzero(np.isin(E["event"], chosen))]
        return [("chosen", rows)] if rows else []
    order = np.argsort(E["t_s"], kind="stable")
    cls = E["cls"][order]
    take = (lambda rows: rows) if everything else (lambda rows: rows[:per_group])
    out = []
    dense = [int(r) for r in order[cls == tc.CODE["dense"]]]
    if dense:
        out.append(("dense_1+1" if len(names) == 2 else "dense", take(dense)))
    cand = [int(r) for r in order[cls == tc.CODE["candidate"]]]
    by = {}
    for r in cand:
        by.setdefault(pattern_of(E, names, r), []).append(r)
    ranked = sorted(by, key=lambda p: -len(by[p]))
    for p in ranked[:TOP_PATTERNS]:
        out.append((f"candidate_{p}", take(by[p])))
    rest = sorted((r for p in ranked[TOP_PATTERNS:] for r in by[p]), key=lambda r: E["t_s"][r])
    if rest:
        out.append(("candidate_other", take(rest)))
    for name in ("edge", "pileup"):
        rows = [int(r) for r in order[cls == tc.CODE[name]]][:per_rejected]
        if rows:
            out.append((f"rejected_{name}", rows))
    return out


def clear_old(pages_dir):
    """Remove the pages and index of an earlier call (only what this step writes)."""
    for path in glob.glob(os.path.join(pages_dir, "*", "event_*.png")):
        os.remove(path)
    for sub in glob.glob(os.path.join(pages_dir, "*")):
        if os.path.isdir(sub) and not os.listdir(sub):
            os.rmdir(sub)
    index = os.path.join(pages_dir, "pages.txt")
    if os.path.isfile(index):
        os.remove(index)


def run(folder, per_group=None, waveforms=True, everything=False, chosen=None):
    """Step 3 for one trident folder; returns the list of pages."""
    path = mc.need_file(folder, tc.SELECT_FILE, "trident_select.py")
    info = mc.read_info(path)
    E = mc.read_tree(path, "events")
    names = info["layers"]
    st = info["settings"]
    per_group = int(st.get("pages_per_group", 20) if per_group is None else per_group)
    groups = page_groups(E, names, per_group, int(st.get("pages_rejected", 5)), everything, chosen)
    pages_dir = os.path.join(folder, tc.PAGES_DIR)
    os.makedirs(pages_dir, exist_ok=True)
    if chosen is None:
        clear_old(pages_dir)
    total = sum(len(rows) for _, rows in groups)
    if not total:
        print("No events to draw")
        return []
    print(f"Drawing {total} event pages in {len(groups)} groups: about {total * 1.2 / 60:.0f} minutes, "
          f"{total * 0.3:.0f} MB")
    d = ed.Data(info["l0_folder"])
    if waveforms and d.raw is None:
        print(f"Note: raw file {d.pinfo.get('raw_file')} not found: pages without waveforms")
    track_row = {int(e): i for i, e in enumerate(d.Tr["event"])}
    made, index = [], []
    bar = mc.Progress("Trident pages", total)
    for group, rows in groups:
        out_dir = os.path.join(pages_dir, group)
        os.makedirs(out_dir, exist_ok=True)
        for r in rows:
            e = int(E["event"][r])
            if e not in track_row:
                bar.update(1)
                continue
            name = tc.NAME[int(E["cls"][r])]
            pat = pattern_of(E, names, r)
            signal = ", ".join(f"{nm} {E[f'sum_mip_{nm}'][r]:.1f}" for nm in names)
            note = f"L1: {name} {pat}  ·  signal {signal} MIP"
            made.append(ed.event_page(d, track_row[e], out_dir, waveforms, note=note))
            per_layer = "  ".join(f"{nm}: {E[f'n_ab_{nm}'][r]} hit{'s' if E[f'n_ab_{nm}'][r] != 1 else ' '} "
                                  f"{E[f'sum_mip_{nm}'][r]:5.2f} MIP "
                                  f"spread {np.nan_to_num(E[f'spread_cm_{nm}'][r]):4.1f} cm "
                                  f"dt {mc.to_ps(np.nan_to_num(E[f'dt_ns_{nm}'][r])):4.0f} ps"
                                  for nm in names)
            index.append(f"{group:<18}{e:>9}{E['t_s'][r]:>12.3f} s  {name:<10}{pat:<6}  {per_layer}  "
                         f"theta {E['theta_deg'][r]:4.1f}  beta {E['beta'][r]:5.2f}")
            bar.update(1, f"{group} event {e}")
    bar.close()
    index_name = "pages.txt" if chosen is None else "pages_chosen.txt"
    with open(os.path.join(pages_dir, index_name), "w", encoding="utf-8") as f:
        f.write(f"# trident_pages.py {mc.now_text()}: {info['run']}, {len(made)} pages; dt = time spread of a "
                f"layer's hits, spread = across, between the outermost hit paddles\n")
        f.write("\n".join(index) + "\n")
    print(f"Saved {len(made)} pages in {pages_dir} (index: {index_name})")
    return made


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", help="The trident folder (with trident.root), or the run folder")
    ap.add_argument("--pages", type=int, default=None, help="Pages per kept group (default: the setting, 20)")
    ap.add_argument("--all", action="store_true", help="Every kept event")
    ap.add_argument("--events", default=None, help="Only these events (L0 event numbers, e.g. 12,57,300-310)")
    ap.add_argument("--no-waveforms", action="store_true", help="Leave out the waveforms (faster)")
    args = ap.parse_args()
    folder = os.path.realpath(os.path.expanduser(args.folder))
    if not os.path.isfile(os.path.join(folder, tc.SELECT_FILE)):
        folder = tc.default_out(tc.find_l0(folder))
    chosen = ed.parse_events(args.events) if args.events else None
    run(folder, args.pages, not args.no_waveforms, args.all, chosen)


if __name__ == "__main__":
    main()
