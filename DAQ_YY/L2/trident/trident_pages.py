#!/usr/bin/env python3
"""
trident_pages.py  -  step 3 of the trident candidate selection (L2): event pages to look at

Draws the event page (../../common/event_display.py: the TOP view, the two side views and the 3D view with
every two-end hit; with --waveforms also a second page with the waveforms and the hit table) of the kept events,
grouped by class and pattern, and of a few rejected ones to check the rejection, into event_displays/ of the
trident folder:
    event_displays/<group>/event_<n>.png   n = the run's event number; groups: dense_1+1, candidate_<pattern>
                                           for the 8 most frequent patterns, candidate_other (the rest),
                                           rejected_edge, rejected_late_hit
    event_displays/pages.txt               one line per page: group, event, time, per layer hits, signal,
                                           spread and time spread
Each kept group gets up to pages_per_group pages (default 20), each rejected one pages_rejected (5), the
first ones of the run. Pages of an earlier call in these groups are removed first. Each page's title adds
the class, the pattern (two-end hits per layer, top first) and the signal of each layer (MIP).

Usage:
    python3 trident_pages.py /data/data/jiancheng/DAQ_yy_data/raw/run00073/L2/trident
    python3 trident_pages.py FOLDER --pages 50          # 50 per kept group
    python3 trident_pages.py FOLDER --all               # every kept event (thousands: ~2 s and 0.4 MB each)
    python3 trident_pages.py FOLDER --events 12,57      # these events (the run's numbers), into chosen/
    python3 trident_pages.py FOLDER --waveforms         # also each page's waveform page (event_<n>_waveforms.png)
    python3 trident_pages.py FOLDER --examples-only     # only the examples, 3 per line of the cut flow
Also (unless --no-examples or --events): event_displays/examples/NN_<line>_<k>_event_<n>.png, 3 examples per line
of selection_summary.txt's cut flow (the first events of the run that show what the line adds; late_hit: the
clearest; line 1: the kinds of events without a track that L0 keeps, drawn by event_display.event_page_no_track; line 8:
one failing each edge test), and examples.txt, why each was chosen.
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
    for name in ("edge", "late_hit"):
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


# example pages per line of the cut flow (selection_summary.txt): (number, file key, the line, short name)
EXAMPLES_PER_LINE = 3
EXAMPLES = [
    (1, "all_events", "all events of the run", "an event without a track"),
    (2, "track_events", "track events (a two-end hit in two layers or more)", "the run's first track event"),
    (3, "late_hit", "late hit: separate time groups", "late hit"),
    (4, "one_per_layer", "one two-end hit per layer", "one two-end hit per layer"),
    (5, "single_muon", "single muon", "single muon"),
    (6, "dense", "dense", "dense"),
    (7, "several_hits", "several two-end hits in a layer (one time group)", "several two-end hits in every layer"),
    (8, "two_neighbours", "two neighbours in one layer, one hit elsewhere", "two neighbours, not an edge double"),
    (9, "edge_double", "edge double: one muon through both", "edge double"),
    (10, "candidate", "candidates: all the others", "candidate"),
]


def pick_examples(E, Hh, info, d, k=0, exclude=None):
    """{number: (L0 event, row in trident.root or None, why)}: for each line of the cut flow the first event of the
    run, not in exclude[number], that shows what the line adds (late hit: its clearest; a line that only sums the lines
    below: what its own step means: the first track event, one-end hits that do not count, several hits in every
    layer, two neighbours that fail the edge test). k, the example's index, picks the kind for line 1 (a two-end
    hit in one layer alone, only one-end hits, a two-end hit in one layer with more) and the failed test for line 8."""
    names, st = info["layers"], info["settings"]
    exclude = exclude or {}
    order = np.argsort(E["t_s"], kind="stable")
    cls = E["cls"]
    nab = np.array([E[f"n_ab_{nm}"] for nm in names])
    none = np.array([E[f"n_one_{nm}"] for nm in names])
    sig = np.array([E[f"sum_mip_{nm}"] for nm in names])
    topo = (E["edge_layer"] >= 0) & ((E["edge_flags"] & tc.EDGE_NEIGHBOURS) > 0)

    def first(mask, num):
        rows = [int(x) for x in order[mask[order]] if int(E["event"][x]) not in exclude.get(num, ())]
        return rows[0] if rows else None

    def signals(r):
        return ", ".join(f"{nm} {sig[k, r]:.1f}" for k, nm in enumerate(names)) + " MIP"

    out = {}
    # line 1, no track: the kinds L0 keeps (both layers fired, or side-by-side two-end hits in one layer); the
    # shares of all events from L0's counts (the other events, e.g. a lone hit in one layer, are not in l0.root)
    first_run = mc.current_path((info.get("runs") or [None])[0])
    E0 = mc.read_tree(os.path.join(mc.l1_of(first_run), mc.L1_FILE), "events", ["event", "n_hits", "n_layers_ab", "tag"])
    kind, text = [(E0["tag"] == mc.TAG_ONE_LAYER, "two-end hits side by side in one layer only"),
                  ((E0["n_layers_ab"] == 0) & (E0["tag"] == mc.TAG_PARTIAL), "both layers fired, at one end only"),
                  ((E0["n_layers_ab"] == 1) & (E0["tag"] == mc.TAG_PARTIAL),
                   "a two-end hit in one layer, the other layer at one end only")][k % 3]
    ev1 = [int(x) for x in E0["event"][kind] if int(x) not in exclude.get(1, ())][:1]
    if ev1:
        cats = mc.read_info(os.path.join(mc.l0_of(first_run), mc.L0_FILE)).get("categories", {})
        total = max(sum(cats.values()), 1)
        one_layer = sum(n for key, n in cats.items() if key != "one-end hits only" and "+" not in key)
        share = 100 * one_layer / total
        only_one_end = 100 * cats.get("one-end hits only", 0) / total
        out[1] = (ev1[0], None, f"no track: {text} ({share:.0f} % of all events have two-end hits in one layer only, "
                                f"{only_one_end:.0f} % only one-end hits)")
    r = first(np.ones(len(cls), dtype=bool), 2)
    out[2] = (int(E["event"][r]), r, f"the run's first track events (class {tc.NAME[int(cls[r])]})")
    single_pat = np.all(nab == 1, axis=0)
    # late hit: the clearest one, one muon-like hit per layer (>= 0.7 MIP) and the largest gap (else any)
    gaps = {int(r): float(np.max(np.diff(np.sort(Hh["t_ns"][Hh["row"] == r]))))
            for r in np.flatnonzero(cls == tc.CODE["late_hit"])}
    clear = [r for r in gaps if single_pat[r] and np.all(sig[:, r] >= 0.7)]
    pool = [x for x in sorted(clear, key=lambda q: -gaps[q]) + sorted(gaps, key=lambda q: -gaps[q])
            if int(E["event"][x]) not in exclude.get(3, ())]
    if pool:
        r = pool[0]
        clear = r in clear
        out[3] = (int(E["event"][r]), r, f"{tc.pattern_text(nab[:, r])}: its hits {gaps[r]:.1f} ns apart (> "
                                       f"{st['pileup_gap_ns']:g} ns: two time groups, not one particle), {signals(r)}"
                                       + ("; one muon-like hit per layer" if clear else ""))
    r = first(single_pat & (none.sum(axis=0) >= 1) & np.isin(cls, [tc.CODE["single"], tc.CODE["dense"]]), 4)
    if r is not None:
        out[4] = (int(E["event"][r]), r, f"one two-end hit per layer and {int(none[:, r].sum())} one-end hit(s) "
                                       f"elsewhere: one-end hits do not count (class {tc.NAME[int(cls[r])]})")
    clean = np.all((sig >= 0.7) & (sig <= 1.5), axis=0) & (none.sum(axis=0) == 0) & (E["theta_deg"] < 30) & \
        (E["track_flags"] == 0)
    r = first((cls == tc.CODE["single"]) & clean, 5)
    if r is not None:
        out[5] = (int(E["event"][r]), r, f"one two-end hit per layer, nothing else, {signals(r)}")
    dense = np.flatnonzero(cls == tc.CODE["dense"])
    good = []
    dense = np.array([x for x in dense if int(E["event"][x]) not in exclude.get(6, ())], dtype=np.int64)
    for r in dense[np.argsort(E["t_s"][dense], kind="stable")]:
        hits = np.searchsorted(d.H["hit"], Hh["hit"][Hh["row"] == r])          # rows of the run's L1 hits
        inside = np.all(np.abs(Hh["a_cm"][Hh["row"] == r]) <= 15)
        clipped = any((int(d.H[f"pulse{end}"][i]) >= 0 and
                       int(d.P["flags"][int(d.H[f"pulse{end}"][i])]) & mc.FLAG_SATURATED) for i in hits for end in "AB")
        if inside and not clipped:
            good.append(int(r))
            break
    if good or len(dense):
        r = good[0] if good else int(dense[np.argmin(E["t_s"][dense])])
        out[6] = (int(E["event"][r]), r, f"one paddle per layer with {signals(r)}"
                  + ("; every hit within 15 cm of the centre, no end clipped" if good else ""))
    r = first((cls == tc.CODE["candidate"]) & np.all(nab >= 2, axis=0), 7)
    if r is not None:
        out[7] = (int(E["event"][r]), r, f"{tc.pattern_text(nab[:, r])}: several two-end hits in every layer, "
                                       f"{signals(r)}")
    test = (tc.EDGE_SIGNAL, tc.EDGE_SAME_U, tc.EDGE_SLOPE)[k % 3]       # line 8: the k-th example fails this test
    cand8 = topo & (cls == tc.CODE["candidate"])
    r = first(cand8 & (E["edge_flags"] == (tc.EDGE_ALL & ~test)), 8)
    r = first(cand8 & ((E["edge_flags"] & test) == 0), 8) if r is None else r
    r = first(cand8, 8) if r is None else r
    if r is not None:
        f = int(E["edge_flags"][r])
        failed = [text for bit, text in ((tc.EDGE_SIGNAL, f"signal {E['edge_sum_mip'][r]:.1f} MIP > "
                                          f"{st['edge_max_mip']:g}"),
                                         (tc.EDGE_SAME_U, f"positions along {E['edge_du_sig'][r]:.1f} sigma apart"),
                                         (tc.EDGE_SLOPE, f"slope {abs(E['edge_slope'][r]):.2f} too near vertical"))
                  if not f & bit]
        out[8] = (int(E["event"][r]), r, "two neighbours in one layer, one hit in the other, but not one muon: "
                  + "; ".join(failed) + " (a candidate)")
    r = first(cls == tc.CODE["edge"], 9)
    if r is not None:
        out[9] = (int(E["event"][r]), r, f"two neighbours, one muon could make them: signal {E['edge_sum_mip'][r]:.1f}"
                                       f" MIP, positions along {E['edge_du_sig'][r]:.1f} sigma apart, slope "
                                       f"{abs(E['edge_slope'][r]):.2f} ± {E['edge_slope_err'][r]:.2f} ({E['edge_need'][r]:.2f} "
                                       f"needed, within {st['edge_slope_nsigma']:g} x its error)")
    clusters = np.array([E[f"clusters_{nm}"] for nm in names])
    apart = np.any(clusters >= 2, axis=0) & (nab.sum(axis=0) == len(names) + 1)
    r = first((cls == tc.CODE["candidate"]) & ~topo & apart, 10)
    r = first((cls == tc.CODE["candidate"]) & ~topo, 10) if r is None else r
    if r is not None:
        k = int(np.argmax(nab[:, r]))
        out[10] = (int(E["event"][r]), r, f"{tc.pattern_text(nab[:, r])}: the {names[k]} layer's hits "
                                        f"{np.nan_to_num(E[f'spread_cm_{names[k]}'][r]):.1f} cm apart, {signals(r)}")
    return out


def draw_examples(folder, info, E, d, waveforms=False, n=EXAMPLES_PER_LINE):
    """n pages per line of the cut flow into event_displays/examples/, and examples.txt; returns the pages."""
    out_dir = os.path.join(folder, tc.PAGES_DIR, "examples")
    os.makedirs(out_dir, exist_ok=True)
    for old in glob.glob(os.path.join(out_dir, "*.png")) + glob.glob(os.path.join(out_dir, "examples.txt")):
        os.remove(old)
    path = os.path.join(folder, tc.SELECT_FILE)
    Hh = mc.read_tree(path, "hits")
    used = {num: set() for num, _, _, _ in EXAMPLES}
    rounds = []
    for k in range(n):                                   # the k-th example of every line, not one already shown
        rounds.append(pick_examples(E, Hh, info, d, k, {num: frozenset(v) for num, v in used.items()}))
        for num, pick in rounds[-1].items():
            used[num].add(pick[0])
    track_row = {int(e): i for i, e in enumerate(d.Tr["event"])}
    lines = [f"# trident_pages.py {mc.now_text()}: {info['run']}, {n} examples per line of the cut flow "
             f"(selection_summary.txt), the first events of the run that show what the line adds"]
    made = []
    bar = mc.Progress("Example pages", n * len(EXAMPLES))
    for (num, key, line, short), (k, picks) in ((ex, kp) for ex in EXAMPLES for kp in enumerate(rounds)):
        if num not in picks:
            lines.append(f"{num:02d}.{k + 1}  {line}: no more events of this kind in the run")
            bar.update(1)
            continue
        e, r, why = picks[num]
        kept = "" if r is None else ("  ·  KEPT" if int(E["cls"][r]) in tc.KEPT else "  ·  rejected")
        if num in (2, 4, 7, 8):
            kept = ""                                      # lines that group others: no verdict of their own
        note = f"cut flow {num:02d} ({k + 1}/{n}): {short}{kept}"
        page = (ed.event_page_no_track(d, e, out_dir, waveforms, note=note) if r is None or e not in track_row
                else ed.event_page(d, track_row[e], out_dir, waveforms, note=note))
        target = os.path.join(out_dir, f"{num:02d}_{key}_{k + 1}_event_{e}.png")
        os.replace(page, target)
        made.append(target)
        lines.append(f"{num:02d}.{k + 1}  {line}\n    event {e}: {why}\n    {os.path.basename(target)}")
        bar.update(1, f"{num:02d} {key}")
    bar.close()
    with open(os.path.join(out_dir, "examples.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved {len(made)} example pages in {out_dir} (index: examples.txt)")
    return made


def run(folder, per_group=None, waveforms=False, everything=False, chosen=None, examples=True):
    """Step 3 for one trident folder: the group pages (none with per_group 0) and, unless `chosen` events are
    asked for, EXAMPLES_PER_LINE examples per line of the cut flow; returns the list of pages."""
    path = mc.need_file(folder, tc.SELECT_FILE, "trident_select.py")
    info = mc.read_info(path)
    E = mc.read_tree(path, "events")
    names = info["layers"]
    st = info["settings"]
    per_group = int(st.get("pages_per_group", 20) if per_group is None else per_group)
    groups = page_groups(E, names, per_group, int(st.get("pages_rejected", 5)), everything, chosen) \
        if per_group > 0 or everything or chosen is not None else []
    examples = examples and chosen is None
    pages_dir = os.path.join(folder, tc.PAGES_DIR)
    os.makedirs(pages_dir, exist_ok=True)
    if chosen is None:
        clear_old(pages_dir)
    total = sum(len(rows) for _, rows in groups)
    if not total and not examples:
        print("No events to draw")
        return []
    if total:
        print(f"Drawing {total} event pages in {len(groups)} groups: about {total * 2.5 / 60:.0f} minutes, "
              f"{total * 0.3:.0f} MB")
    runs = [mc.current_path(r) for r in info.get("runs") or []] or \
        [mc.run_folder_of(mc.current_path(info["l0_folder"]))]
    several = len(runs) > 1
    run_of = E["run"].astype(np.int64) if "run" in E else np.zeros(len(E["event"]), dtype=np.int64)
    by_run = {}
    for group, rows in groups:
        for r in rows:
            by_run.setdefault(int(run_of[r]), []).append((group, r))
    made, index = [], []
    bar = mc.Progress("Trident pages", total) if total else None
    d, d_run = None, None
    for k in sorted(by_run):                          # one run's data in memory at a time
        d, d_run = None, None                         # free the previous run's before loading the next
        d, d_run = ed.Data(runs[k]), k
        if waveforms and d.raw is None:
            print(f"Note: raw file {d.pinfo.get('raw_file')} not found: waveform pages without waveforms")
        track_row = {int(e): i for i, e in enumerate(d.Tr["event"])}
        tag = mc.short_run(d.pinfo.get("run", f"run{k}"))
        for group, r in by_run.get(k, []):
            out_dir = os.path.join(pages_dir, group)
            os.makedirs(out_dir, exist_ok=True)
            e = int(E["event"][r])
            if e not in track_row:
                bar.update(1)
                continue
            name = tc.NAME[int(E["cls"][r])]
            pat = pattern_of(E, names, r)
            signal = ", ".join(f"{nm} {E[f'sum_mip_{nm}'][r]:.1f} MIP" if E[f"n_ab_{nm}"][r] > 0 else f"{nm} no hit"
                               for nm in names)
            note = f"L2 trident: {name} {pat}  ·  signal {signal}"     # the page's title names the run
            page = ed.event_page(d, track_row[e], out_dir, waveforms, note=note)
            if several:                               # two runs can share an event number
                target = os.path.join(out_dir, f"{tag}_{os.path.basename(page)}")
                os.replace(page, target)
                page = target
            made.append(page)
            per_layer = "  ".join(f"{nm}: {E[f'n_ab_{nm}'][r]} hit{'s' if E[f'n_ab_{nm}'][r] != 1 else ' '} "
                                  f"{E[f'sum_mip_{nm}'][r]:5.2f} MIP "
                                  f"spread {np.nan_to_num(E[f'spread_cm_{nm}'][r]):4.1f} cm "
                                  f"dt {mc.to_ps(np.nan_to_num(E[f'dt_ns_{nm}'][r])):4.0f} ps"
                                  for nm in names)
            index.append(f"{group:<18}" + (f"{tag:>10}" if several else "") + f"{e:>9}{E['t_s'][r]:>12.3f} s  "
                         f"{name:<10}{pat:<6}  {per_layer}  theta {E['theta_deg'][r]:4.1f}  beta {E['beta'][r]:5.2f}")
            bar.update(1, f"{group} event {e}")
    index.sort(key=lambda line: line[:18])
    if bar:
        bar.close()
        index_name = "pages.txt" if chosen is None else "pages_chosen.txt"
        with open(os.path.join(pages_dir, index_name), "w", encoding="utf-8") as f:
            f.write(f"# trident_pages.py {mc.now_text()}: {info['run']}, {len(made)} pages; dt = time spread of a "
                    f"layer's hits, spread = across, between the outermost hit paddles\n")
            f.write("\n".join(index) + "\n")
        print(f"Saved {len(made)} pages in {pages_dir} (index: {index_name})")
    if examples:
        if d_run != 0:
            d, d_run = None, None
            d = ed.Data(runs[0])
        if several:                                   # the examples come from the first run (its rows come first)
            n0 = int(np.sum(run_of == 0))
            E = {key: v[:n0] for key, v in E.items()}
            print(f"Examples from the first run, {mc.short_run(d.pinfo.get('run', ''))}")
        made += draw_examples(folder, info, E, d, waveforms)
    return made


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", help="The trident folder (with trident.root), or the run folder")
    ap.add_argument("--pages", type=int, default=None, help="Pages per kept group (default: the setting, 20)")
    ap.add_argument("--all", action="store_true", help="Every kept event")
    ap.add_argument("--events", default=None, help="Only these events (the run's event numbers, e.g. 12,57,300-310)")
    ap.add_argument("--waveforms", action="store_true",
                    help="Also a waveform page per event page (event_<n>_waveforms.png; needs the raw ROOT files)")
    ap.add_argument("--no-waveforms", action="store_true", help=argparse.SUPPRESS)   # the default since 2026-12-11
    ap.add_argument("--examples-only", action="store_true", help="Only the ten example pages (one per cut-flow line)")
    ap.add_argument("--no-examples", action="store_true", help="No example pages")
    args = ap.parse_args()
    folder = os.path.realpath(os.path.expanduser(args.folder))
    if not os.path.isfile(os.path.join(folder, tc.SELECT_FILE)):
        folder = tc.default_out(tc.find_run(folder))
    chosen = ed.parse_events(args.events) if args.events else None
    run(folder, 0 if args.examples_only else args.pages, args.waveforms, args.all and not args.examples_only,
        chosen, not args.no_examples)


if __name__ == "__main__":
    main()
