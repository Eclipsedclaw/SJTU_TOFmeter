#!/usr/bin/env python3
"""
reduce_run.py  -  shrink a run of the LYSO + TOF setup after its analysis (a 30-min multi-thread run: ~68 GB -> ~1 GB)

After its analysis a run's raw data are needed again only for a small part: the event pages' waveforms of the
events with tracks, and the LYSO records near them. This script keeps that part and deletes the rest (the user's
rules, 2026-12-16/17):
  .dat   each file is checked: its .root file holds the same records (per channel, in order: ttt, tbusy, nsamps
         and a checksum of every sample) and its reduced file exactly the kept ones (read back). Since 2026-12-17
         (1.1.0; 3 days since 1.1.2) a checked .dat is deleted only when older than 3 days; younger ones stay, and purge_dat.py deletes
         them later (only the same file: its size and time are noted). The .conf files stay.
  TOF    (every board but the LYSO's): the records of L0's events with at least one two-end hit, whole (their
         one-end hits stay); events of one-end hits only and the records L0 put in no event (noise bursts) go.
  LYSO   (the board of the panel's four corners): the records within -10 .. +20 us of a kept TOF event (its earliest
         record); no extra Lu-176 sample (the random LYSO records inside the windows are one).
  LYSO/pqrs/lyso_events.root: shrunk the same way (its events within -10 .. +20 us of a kept TOF event); its info
         keeps the full run's count ("reduction": events_full), so that L2 muonic's LYSO rate stays right.
The reduced .root files replace the full ones (same names, trees, branches and bw_vs_time graphs).

A reduced run is never analysed again from its raw data (../common/muon_common.py reduction_of): its L0, L1 and LYSO
results and the partial files made from them stay as made from the full data. So these must exist first, made from
these very raw files (checked before anything is written):
  L0 with --keep-work (L0/l0.root, L0/work/pulses.root and events.root);
  LYSO/pqrs: lyso_events.root, partial_records.npz (of these raw files) and partial_events.npz;
  L3/lyso_energy/partial_hist.npz of this lyso_events.root (../L3/lyso_energy/lyso_energy.py --partials-only).
Written in the run folder:
  root/                   the reduced .root files
  reduction.json          the rules, the check of every file, the full run's numbers the reduced files cannot give
                          (records, rate and busy share of every channel; LYSO events), the sizes
  reduction_entries.npz   per channel the full-run entries kept: L0 numbers the entries of the full run, and the event
                          pages find a waveform in the reduced files through this map (../common/event_display.py)
Order: per file the check, its reduced file (root_reduced/), read back, then its .dat deleted if old enough
(reduction_progress.json notes the files done: a run stopped half-way goes on at the next call without checking
them again);
after the last file the entry map and the shrunk lyso_events.root under other names, reduction.json, then root/ <-
root_reduced/ and the shrunk lyso_events.root in place (its time stamp kept, so the combine does not redo the steps
that read it: their results of the full data stay); the full .root files go last.
A run that direct_run.py analyses from its .dat files (direct_run.json; its root/ holds the TOF channels only) is
reduced by that script, with these rules: this one refuses it.

Usage (ROOT's environment, /usr/bin/python3):
    python3 reduce_run.py 109                  # one run (numbers, ranges, comma lists or run folders)
    python3 reduce_run.py 109-118 --check      # only the conditions above; nothing written
    python3 reduce_run.py 207 --keep-full      # check and reduce into root_reduced/ (the entry map, the shrunk
                                               # lyso_events.root and reduction.json there too); nothing deleted
Several runs go one after the other (a run that fails is reported, the next one goes on; exit code 1 if any
failed). Memory: ~1 GiB for a 30-min single-thread run, ~4.7 GiB for a 30-min multi-thread run (run 200); time:
~3 min per 2 GB .dat file.
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import fcntl
import glob
import json
import mmap
import shutil
import struct
import sys
import time
import traceback
from array import array

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, os.pardir, "common")))
import muon_common as mc  # noqa: E402

ROOT = mc.ROOT
VERSION = "1.1.6"
WINDOW_NS = (-10_000, 20_000)               # LYSO time - kept TOF event time
TICK_NS, BUSY_NS = int(mc.NS_PER_TICK), int(mc.NS_PER_BUSY_TICK)     # ttt counts 2 ns, tbusy 4 ns (integers here)
CHUNK = 50_000                              # .dat records hashed at once
REDUCER_LOCK = ".reduce_run.lock"           # (1.1.5) one reduce_run.py per run: its own lock file in the run folder
G = np.uint64(0x9E3779B97F4A7C15)
HEADER = struct.Struct("<IIQQ")             # .dat record header: protocol << 24 | length, chid, ttt, tbusy
HEADER_SIZE = HEADER.size                   # 24 bytes, then the samples (uint16)
PROTOCOLS = (0xB1, 0xB2)
PROGRESS = "reduction_progress.json"
REDUCED_DIR = "root_reduced"
OLD_DIR = "root_full.deleting"
LYSO_EVENTS = os.path.join("pqrs", "lyso_events.root")
LYSO_TMP = "lyso_events.root.reduced.tmp"
FREE_MIN = 5e9                              # bytes free on the run's disk before starting
DAT_KEEP_DAYS = 3                           # a checked .dat is deleted only when older (the user, 2026-12-17);
                                            # younger ones stay for purge_dat.py

ROOT.gInterpreter.Declare("""
#pragma cling optimize(2)
#include <algorithm>
#include <cmath>
#include <memory>
#include <vector>
#include <TFile.h>
#include <TTree.h>
namespace reduce_run {
struct Cols { std::vector<ULong64_t> ttt, tbusy, h; std::vector<UInt_t> nsamps; };
Cols read(const char* path, const char* name) {      // ttt, tbusy, nsamps and the sample checksum of every entry
    Cols c;                                           // (its own TFile: the caller's trees keep their addresses)
    std::unique_ptr<TFile> f(TFile::Open(path, "READ"));
    TTree* t = f ? f->Get<TTree>(name) : nullptr;
    if (!t) return c;
    static std::vector<UShort_t> buf(8388607);       // raw2root_new's own buffer size
    ULong64_t ttt = 0, tbusy = 0;
    UInt_t ns = 0;
    t->SetBranchStatus("*", 0);
    for (const char* b : {"ttt", "tbusy", "nsamps", "chdata"}) t->SetBranchStatus(b, 1);
    t->SetBranchAddress("ttt", &ttt);
    t->SetBranchAddress("tbusy", &tbusy);
    t->SetBranchAddress("nsamps", &ns);
    t->SetBranchAddress("chdata", buf.data());
    const Long64_t n = t->GetEntries();
    c.ttt.reserve(n); c.tbusy.reserve(n); c.nsamps.reserve(n); c.h.reserve(n);
    for (Long64_t i = 0; i < n; ++i) {
        t->GetEntry(i);
        ULong64_t h = 0;
        const UShort_t* p = buf.data();
        for (UInt_t k = 0; k < ns; ++k) h += (ULong64_t(p[k]) + 1ULL) * ((ULong64_t(k) + 1ULL) * 0x9E3779B97F4A7C15ULL);
        c.ttt.push_back(ttt); c.tbusy.push_back(tbusy); c.nsamps.push_back(ns); c.h.push_back(h);
    }
    t->ResetBranchAddresses();
    return c;
}
std::vector<Long64_t> tev;                            // the kept TOF events' times (ns, sorted)
double lo = 0, hi = 0;                                // the window: t - t_event in [lo, hi]
void set(const void* p, size_t n, double l, double h) {    // p: numpy int64
    auto q = static_cast<const Long64_t*>(p); tev.assign(q, q + n); lo = l; hi = h; }
bool near(double t) {
    auto it = std::lower_bound(tev.begin(), tev.end(), (Long64_t)std::ceil(t - hi));
    return it != tev.end() && *it <= t - lo;
}
}
""")


# ---- reading ----

def index_dat(path):
    """The headers of every complete record of a .dat file (no samples), as arrays (the reader of Web9694DAQ's
    rawstream.index_headers): a header that is not one (a damaged file) ends the reading, `damaged` says where."""
    chid, ttt, tbusy, nsamps, offset = array("q"), array("Q"), array("Q"), array("q"), array("q")
    damaged = ""
    with open(path, "rb") as f:
        size = os.fstat(f.fileno()).st_size
        if size:
            with mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as mm:
                pos, unpack = 0, HEADER.unpack_from
                while pos + HEADER_SIZE <= size:
                    header, c, t, b = unpack(mm, pos)
                    proto, length = header >> 24, header & 0xFFFFFF
                    if proto not in PROTOCOLS or length < HEADER_SIZE or (length - HEADER_SIZE) % 2:
                        damaged = f"bad record header 0x{header:08x} at byte {pos}"
                        break
                    if pos + length > size:
                        break
                    chid.append(c)
                    ttt.append(t)
                    tbusy.append(b)
                    nsamps.append((length - HEADER_SIZE) // 2)
                    offset.append(pos)
                    pos += length
    return argparse.Namespace(chid=np.frombuffer(chid, np.int64), ttt=np.frombuffer(ttt, np.uint64),
                              tbusy=np.frombuffer(tbusy, np.uint64), nsamps=np.frombuffer(nsamps, np.int64),
                              offset=np.frombuffer(offset, np.int64), damaged=damaged)


def dat_hashes(u16, off, ns):
    """The same checksum as reduce_run::read for .dat records (byte offsets off, sample counts ns), CHUNK records at
    a time."""
    out = np.zeros(len(off), np.uint64)
    for s in range(0, len(off), CHUNK):
        o, n = off[s:s + CHUNK], ns[s:s + CHUNK].astype(np.int64)
        tot = int(n.sum())
        if not tot:
            continue
        starts = np.cumsum(n) - n
        k = np.arange(tot, dtype=np.int64) - np.repeat(starts, n)
        v = u16[np.repeat(o // 2 + HEADER_SIZE // 2, n) + k].astype(np.uint64) + np.uint64(1)
        p = v * ((k.astype(np.uint64) + np.uint64(1)) * G)                        # wraps mod 2^64, as in C++
        nz = n > 0
        out[s:s + CHUNK][nz] = np.add.reduceat(p, starts[nz])
    return out


def trees_of(f):
    """{channel id: latest cycle of its ch<id> tree} and the other objects of a raw2root_new file."""
    trees, other, seen = {}, [], set()
    for key in f.GetListOfKeys():
        name = key.GetName()
        if name in seen:                    # older cycles of a tree (AutoSave) come after the newest one
            continue
        seen.add(name)
        if key.GetClassName() == "TTree" and name.startswith("ch") and name[2:].isdigit():
            trees[int(name[2:])] = f.Get(name)
        else:
            other.append(name)
    return trees, other


def read_tree(path, chid):
    c = ROOT.reduce_run.read(path, f"ch{chid}")
    vec = lambda v, dt: np.frombuffer(v.data(), dtype=dt, count=v.size()).copy() if v.size() else np.zeros(0, dt)  # noqa: E731
    return {"ttt": vec(c.ttt, np.uint64), "tbusy": vec(c.tbusy, np.uint64),
            "nsamps": vec(c.nsamps, np.uint32).astype(np.int64), "h": vec(c.h, np.uint64)}


def load_l0(run):
    """Kept TOF records {channel: (sorted global entries, their ttt)} and the sorted times (ns) of the kept TOF
    events (L0's work files: the events with at least one two-end hit, the earliest record of each)."""
    work = os.path.join(mc.level_dir(run, "L0"), mc.WORK_DIR)
    ep = os.path.join(work, mc.EVENTS_FILE)
    f = ROOT.TFile.Open(ep)
    ab_cols = sorted(b.GetName() for b in f.Get("events").GetListOfBranches() if b.GetName().startswith("n_ab_"))
    f.Close()
    P = mc.read_tree(os.path.join(work, "pulses.root"), "pulses", ["channel", "entry", "ttt"])
    H = mc.read_tree(ep, "hits", ["pulseA", "pulseB", "event"])
    E = mc.read_tree(ep, "events", ["event"] + ab_cols)
    ab = np.sum([E[c] for c in ab_cols], axis=0) > 0
    keep_ev = np.zeros(int(E["event"].max()) + 1 if len(E["event"]) else 1, bool)
    keep_ev[E["event"][ab]] = True
    pul = np.concatenate([H["pulseA"], H["pulseB"]]).astype(np.int64)
    evh = np.concatenate([H["event"], H["event"]]).astype(np.int64)
    sel = (pul >= 0) & keep_ev[evh]
    pul, evh = pul[sel], evh[sel]
    t = P["ttt"].astype(np.int64) * TICK_NS
    big = np.iinfo(np.int64).max
    first = np.full(len(keep_ev), big)
    np.minimum.at(first, evh, t[pul])
    t_ev = np.sort(first[keep_ev & (first < big)])
    kept = {}
    ch, ent, tt = P["channel"][pul].astype(np.int64), P["entry"][pul].astype(np.int64), P["ttt"][pul].astype(np.uint64)
    for c in np.unique(ch):
        m = ch == c
        e, o = np.unique(ent[m], return_index=True)   # a record in two hits of one event counts once
        kept[int(c)] = (e, tt[m][o])
    info = {"events": int(len(E["event"])), "events_kept": int(ab.sum()), "tof_pulses": int(len(P["ttt"])),
            "tof_records_kept": int(len(np.unique(pul))), "two_end_columns": ab_cols}
    return kept, t_ev, info


def npz_key(path, name):
    with np.load(path, allow_pickle=False) as z:
        return json.loads(str(z[name]))


# ---- the conditions ----

def run_paths(run):
    lyso = os.path.join(mc.level_dir(run, "LYSO"), LYSO_EVENTS)
    return argparse.Namespace(run=run, dat=os.path.join(run, "dat"), root=os.path.join(run, "root"),
                              reduced=os.path.join(run, REDUCED_DIR), old=os.path.join(run, OLD_DIR),
                              progress=os.path.join(run, PROGRESS), record=os.path.join(run, mc.REDUCTION_FILE),
                              entries=os.path.join(run, mc.REDUCTION_ENTRIES), l0=mc.level_dir(run, "L0"),
                              lyso=lyso, lyso_tmp=os.path.join(os.path.dirname(lyso), LYSO_TMP),
                              pqrs=os.path.dirname(lyso),
                              hist=os.path.join(mc.level_dir(run, "L3"), "lyso_energy", "partial_hist.npz"))


def dat_id(path):
    """[name, size, mtime_ns]: the .dat file as it was checked (purge_dat.py deletes only the same file)."""
    st = os.stat(path)
    return [os.path.basename(path), int(st.st_size), int(st.st_mtime_ns)]


def dat_old(path):
    """Older than DAT_KEEP_DAYS (its last write: the end of its recording)?"""
    return time.time() - os.path.getmtime(path) > DAT_KEEP_DAYS * 86400


def lock_run(run):
    """The run's locks while it is reduced, as open files ([], "" when the caller holds the run's lock), or None and
    the reason. Its single_run_analysis.log SHARED (1.1.5): the analysis shells, direct_run.py, purge_dat.py and
    remove_full_root.py take it exclusively, as they change the run's files, so none of them starts while the run is
    reduced and swapped; combine_run_analysis.sh, which only reads the results of a run it has nothing to make for,
    takes it shared and goes on (1.1.3 took it exclusively: a combination waited up to 2 h for each run being
    reduced, then left it out). And REDUCER_LOCK exclusively: no second reduce_run.py on the run."""
    if os.environ.get("DAQYY_RUN_LOCKED"):
        return [], ""
    held = []
    for name, mode, how, busy in (
            ("single_run_analysis.log", "a+", fcntl.LOCK_SH,       # ("a+": on NFS a shared lock needs reading)
             "another analysis works on it now (its lock, single_run_analysis.log, is taken)"),
            (REDUCER_LOCK, "a", fcntl.LOCK_EX, f"another reduce_run.py reduces it now ({REDUCER_LOCK})")):
        try:
            fh = open(os.path.join(run, name), mode)
        except OSError as err:
            unlock(held)
            return None, f"its lock {name} cannot be opened ({err.strerror})"
        held.append(fh)
        try:
            fcntl.flock(fh, how | fcntl.LOCK_NB)
        except OSError:
            unlock(held)
            return None, f"{busy}: next time"
        if os.fstat(fh.fileno()).st_uid == os.getuid():
            os.fchmod(fh.fileno(), 0o664)          # (the other members of the run folder's group may lock it too)
    return held, ""


def unlock(held):
    for fh in held:
        fh.close()


def read_progress(R):
    if not os.path.isfile(R.progress):
        return {"files": {}}
    with open(R.progress, encoding="utf-8") as f:
        return json.load(f)


def write_json(path, data):
    tmp = f"{path}.{os.getpid()}.tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=1)
    os.chmod(tmp, 0o664)
    os.replace(tmp, path)


def conditions(R, keep_full):
    """Problems that forbid the reduction (empty: go), the run's (.dat, .root) pairs, the progress record."""
    bad = []
    if mc.run_number(R.run) in mc.keep_full_runs():
        return ["a source or special run (setups/keep_full_runs.txt): it stays whole"], [], {}
    if mc.reduction_of(R.run) is not None:
        return ["already reduced (" + mc.REDUCTION_FILE + ")"], [], {}
    if mc.direct_of(R.run) is not None:          # its root/: the TOF channels only, the LYSO records in the .dat files
        return [f"a direct pass started ({mc.DIRECT_FILE}; root/ holds the TOF channels only): go on with "
                "direct_run.py"], [], {}
    prog = read_progress(R)
    done = prog.get("files", {})
    roots = sorted(glob.glob(os.path.join(R.root, "*.root")))
    dats = {os.path.basename(p)[:-4]: p for p in glob.glob(os.path.join(R.dat, "*.dat"))
            if os.path.getsize(p)}            # an empty .dat (no record) gets no ROOT file from the DAQ either
    pairs = []
    for r in roots:
        stem = os.path.basename(r)[:-5]
        d = dats.pop(stem, None)
        if d is None and stem not in done:
            bad.append(f"{os.path.basename(r)} has no .dat file (and was not checked before)")
        pairs.append((d or os.path.join(R.dat, stem + ".dat"), r))
    if dats:
        bad.append(f"{len(dats)} .dat file(s) without a .root file (still converting? a run without ROOT files: "
                   "direct_run.py): " + ", ".join(sorted(dats)[:3]))
    if not roots:
        bad.append("no .root file")
    other = sorted(set(os.listdir(R.root)) - {os.path.basename(r) for r in roots}) if os.path.isdir(R.root) else []
    if other:
        bad.append(f"root/ holds other files too ({', '.join(other[:3])}; a .part file: still being written)")
    if not keep_full:
        for p in (R.run, R.dat, R.root):
            if not os.access(p, os.W_OK):
                bad.append(f"{p} cannot be written by this account (its owner can allow it: chmod g+w)")
    for p in (os.path.join(R.l0, mc.L0_FILE), os.path.join(R.l0, mc.WORK_DIR, "pulses.root"),
              os.path.join(R.l0, mc.WORK_DIR, mc.EVENTS_FILE), R.lyso, os.path.join(R.pqrs, "partial_records.npz"),
              os.path.join(R.pqrs, "partial_events.npz"), R.hist):
        if not os.path.isfile(p):
            bad.append(f"no {os.path.relpath(p, R.run)}" + (" (lyso_energy.py --partials-only)" if p == R.hist else
                                                             " (L0 with --keep-work)" if mc.WORK_DIR in p else ""))
    if bad:
        return bad, pairs, prog
    info0 = mc.read_info(os.path.join(R.l0, mc.L0_FILE))
    raw = [os.path.basename(p) for p in (info0.get("raw_files") or [info0.get("raw_file")])]
    if raw != [os.path.basename(r) for r in roots]:
        bad.append(f"L0 was made from other raw files ({len(raw)}: {', '.join(raw[:2])}...) than root/ holds "
                   f"({len(roots)})")
    ids = [[os.path.basename(r), os.stat(r).st_size, os.stat(r).st_mtime_ns] for r in roots]
    if npz_key(os.path.join(R.pqrs, "partial_records.npz"), "key").get("files") != ids:
        bad.append("LYSO/pqrs/partial_records.npz was not made from these raw files (rerun pqrs_area.py on the run)")
    st = os.stat(R.lyso)
    if npz_key(os.path.join(R.pqrs, "partial_records.npz"), "events_file") != \
            [os.path.basename(R.lyso), st.st_size, st.st_mtime_ns]:
        bad.append("LYSO/pqrs/partial_records.npz does not belong to this lyso_events.root")
    if npz_key(R.hist, "key").get("lyso") != [os.path.realpath(R.lyso), st.st_size, st.st_mtime_ns]:
        bad.append("L3/lyso_energy/partial_hist.npz was not made from this lyso_events.root (lyso_energy.py "
                   "--partials-only)")
    for stem, rec in done.items():               # a file checked before: its .root file must be the same
        r = os.path.join(R.root, stem + ".root")
        if os.path.isfile(r) and rec.get("root_id") != [os.stat(r).st_size, os.stat(r).st_mtime_ns]:
            bad.append(f"{stem}.root changed since its check ({PROGRESS})")
    if shutil.disk_usage(R.run).free < FREE_MIN:
        bad.append(f"less than {FREE_MIN / 1e9:.0f} GB free on the run's disk")
    return bad, pairs, prog


# ---- one run ----

def shrink_lyso(R, t_ev, dest):
    """LYSO/pqrs/lyso_events.root -> dest with its events within WINDOW_NS of a kept TOF event; info + reduction.
    Returns (events of the full run, events kept)."""
    src = R.lyso
    t = mc.read_tree(src, "events", ["time_ns"])["time_ns"]
    keep = (np.searchsorted(t_ev, t - WINDOW_NS[1], "left") < np.searchsorted(t_ev, t - WINDOW_NS[0], "right"))
    tev = np.ascontiguousarray(t_ev, dtype=np.int64)
    ROOT.reduce_run.set(tev if len(tev) else np.zeros(1, np.int64), len(tev), float(WINDOW_NS[0]),
                        float(WINDOW_NS[1]))
    f = ROOT.TFile.Open(src)
    tree = f.Get("events")
    cols = ROOT.std.vector["std::string"]()
    for b in tree.GetListOfBranches():
        cols.push_back(b.GetName())
    comp = f.GetCompressionSettings()
    f.Close()
    opts = ROOT.RDF.RSnapshotOptions()
    opts.fCompressionAlgorithm = ROOT.RCompressionSetting.EAlgorithm.EValues(comp // 100)
    opts.fCompressionLevel = comp % 100
    if keep.any():
        ROOT.RDataFrame("events", src).Filter("reduce_run::near(time_ns)").Snapshot("events", dest, cols, opts)
    else:                   # (1.1.4) no event kept (a short test run): RDF's Snapshot would write no tree at all
        fin = ROOT.TFile.Open(src)
        fout = ROOT.TFile(dest, "RECREATE", "", comp)
        fout.cd()
        fin.Get("events").CloneTree(0).Write()          # the same branches, no entries
        fout.Close()
        fin.Close()
    info = mc.read_info(src)
    info["reduction"] = {"script": f"reduce_run.py {VERSION}", "created": mc.now_text(), "events_full": int(len(t)),
                         "events_kept": int(keep.sum()), "window_ns": list(WINDOW_NS),
                         "rule": "the events within the window of a kept TOF event (L0: at least one two-end hit)"}
    mc.write_info(dest, info)
    back = mc.read_tree(dest, "events", ["time_ns"])["time_ns"]
    if not np.array_equal(back, t[keep]):
        raise RuntimeError(f"{dest}: the shrunk lyso_events.root does not hold the selected events")
    return int(len(t)), int(keep.sum())


def reduce_one(run, keep_full):
    t0 = time.time()
    R = run_paths(run)
    name = os.path.basename(run)
    bad, pairs, prog = conditions(R, keep_full)
    if bad:
        print(f"{name}: not reduced:\n    " + "\n    ".join(bad), flush=True)
        return False
    done = prog.setdefault("files", {})
    lyso_info = mc.read_info(R.lyso)
    lyso_chans = {int(c) for c in (lyso_info.get("channels") or {}).values()}
    boards = {c // 10 - 1000 for c in lyso_chans}
    if len(boards) != 1:
        print(f"{name}: not reduced: the LYSO corners {sorted(lyso_chans)} are not on one board", flush=True)
        return False
    lyso_board = boards.pop()
    kept_tof, t_ev, l0info = load_l0(run)
    print(f"{name}: L0 {l0info['events']:,} events, {l0info['events_kept']:,} with a two-end hit; "
          f"{l0info['tof_records_kept']:,} of {l0info['tof_pulses']:,} TOF records in them; LYSO board {lyso_board}",
          flush=True)
    os.makedirs(R.reduced, exist_ok=True)
    if not keep_full:                 # left by a --keep-full test: the swap would move them into root/
        for p in ("lyso_events.root", mc.REDUCTION_FILE, mc.REDUCTION_ENTRIES):
            if os.path.isfile(os.path.join(R.reduced, p)):
                os.remove(os.path.join(R.reduced, p))
    offset, stats, checks, problems = {}, {}, [], []
    kept_entries = {}
    for i, (dat, root) in enumerate(pairs):
        ts = time.time()
        stem = os.path.basename(root)[:-5]
        have_dat = os.path.isfile(dat)            # (checked now unless it was before and is the same file)
        have_dat = have_dat and not (stem in done and done[stem].get("dat_id") == dat_id(dat))
        fin = ROOT.TFile.Open(root)
        trees, other = trees_of(fin)
        bad = []
        if have_dat:
            H = index_dat(dat)
            u16 = np.memmap(dat, dtype=np.uint16, mode="r")
            dat_ch = set(np.unique(H.chid).tolist())
            dat_h = dat_hashes(u16, H.offset, H.nsamps)  # every record's checksum in file order: the file read once
                                                          # (per channel, it was read again for each: 1.1.1)
            if dat_ch != set(trees):
                bad.append(f"channels differ: .dat {sorted(dat_ch - set(trees))} ROOT {sorted(set(trees) - dat_ch)}")
        out = os.path.join(R.reduced, os.path.basename(root))
        fout = ROOT.TFile(out, "RECREATE", "", fin.GetCompressionSettings())
        n_in = n_kept = 0
        expect = {}
        for chid in sorted(trees):
            T = read_tree(root, chid)
            n = len(T["ttt"])
            if have_dat:
                m = H.chid == chid
                if int(m.sum()) != n:
                    bad.append(f"ch{chid}: {int(m.sum())} records in the .dat, {n} in the ROOT file")
                elif not (np.array_equal(H.ttt[m], T["ttt"]) and np.array_equal(H.tbusy[m], T["tbusy"])
                          and np.array_equal(H.nsamps[m], T["nsamps"])):
                    bad.append(f"ch{chid}: time stamps, busy counters or lengths differ")
                elif not np.array_equal(dat_h[m], T["h"]):
                    bad.append(f"ch{chid}: samples differ")
            st = stats.setdefault(chid, {"records": 0, "kept": 0, "ttt_first": None})
            if n:
                st["records"] += n
                if st["ttt_first"] is None:
                    st["ttt_first"], st["tbusy_first"] = int(T["ttt"][0]), int(T["tbusy"][0])
                st["ttt_last"], st["tbusy_last"] = int(T["ttt"][-1]), int(T["tbusy"][-1])
            base = offset.get(chid, 0)
            offset[chid] = base + n
            if chid // 10 - 1000 == lyso_board:          # LYSO: within the window of a kept TOF event
                tl = T["ttt"].astype(np.int64) * TICK_NS
                keep = (np.searchsorted(t_ev, tl - WINDOW_NS[1], "left")
                        < np.searchsorted(t_ev, tl - WINDOW_NS[0], "right"))
                local = np.nonzero(keep)[0]
            else:                                         # TOF: the records of the kept events
                ent, ltt = kept_tof.get(chid, (np.zeros(0, np.int64), np.zeros(0, np.uint64)))
                s = (ent >= base) & (ent < base + n)
                local = ent[s] - base
                if not np.array_equal(T["ttt"][local], ltt[s]):
                    bad.append(f"ch{chid}: L0's entries do not point at the same records")
            t_in = trees[chid]
            fout.cd()
            t_out = t_in.CloneTree(0)
            for e in local:
                t_in.GetEntry(int(e))
                t_out.Fill()
            t_out.Write()
            st["kept"] += len(local)
            kept_entries.setdefault(chid, []).append(local.astype(np.int64) + base)
            n_in += n
            n_kept += len(local)
            expect[chid] = (T["ttt"][local], T["tbusy"][local], T["h"][local])
        for nm in other:                                  # bw_vs_time graphs: kept as they were
            obj = fin.Get(nm)
            fout.cd()
            obj.Write(nm)
        fout.Close()
        fin.Close()
        if have_dat:
            del u16
        for chid, (ett, ebu, eh) in expect.items():       # the reduced file, read back: exactly the kept records
            V = read_tree(out, chid)
            if not (np.array_equal(V["ttt"], ett) and np.array_equal(V["tbusy"], ebu) and np.array_equal(V["h"], eh)):
                bad.append(f"ch{chid}: the reduced tree does not hold the kept records")
        check = {"file": stem, "records": int(n_in), "kept": int(n_kept), "ok": not bad, "problems": bad,
                 "dat_check": "now" if have_dat else f"before ({done.get(stem, {}).get('checked', '?')})"}
        if have_dat:
            check["dat_damaged"] = H.damaged
        checks.append(check)
        problems += [f"{stem}: {b}" for b in bad]
        what = ""
        if not bad and have_dat:
            rs = os.stat(root)
            done[stem] = {"checked": mc.now_text(), "dat_bytes": int(os.path.getsize(dat)), "dat_id": dat_id(dat),
                          "root_id": [rs.st_size, rs.st_mtime_ns], "records": int(n_in), "kept": int(n_kept)}
            if not keep_full:
                write_json(R.progress, prog)
                if dat_old(dat):                          # the user's rule: only a .dat older than 3 days
                    os.remove(dat)
                    what = ", .dat deleted"
                else:
                    what = f", .dat kept (< {DAT_KEEP_DAYS} days old: purge_dat.py)"
        check["dat_id"] = done.get(stem, {}).get("dat_id")
        print(f"  [{i + 1}/{len(pairs)}] {stem}: {n_in:,} records checked{'' if have_dat else ' (.dat checked before)'}, "
              f"{n_kept:,} kept, {'OK' if not bad else 'PROBLEM: ' + '; '.join(bad[:3])}{what}"
              f"  ({time.time() - ts:.0f} s)", flush=True)
        if bad:
            break
    if problems:
        write_json(os.path.join(run, "reduction_failed.json"),
                   {"script": f"reduce_run.py {VERSION}", "created": mc.now_text(), "check": checks,
                    "problems": problems})
        print(f"{name}: {len(problems)} problem(s): stopped; the full .root files stay (reduction_failed.json)",
              flush=True)
        return False
    for chid, st in stats.items():
        span = (st["ttt_last"] - st["ttt_first"]) * TICK_NS if st["ttt_first"] is not None else 0
        st["span_s"] = span / 1e9
        st["rate_hz"] = st["records"] / (span / 1e9) if span else None
        st["busy_share"] = (st["tbusy_last"] - st["tbusy_first"]) * BUSY_NS / span if span else None
    w = WINDOW_NS[1] - WINDOW_NS[0]                   # time covered by the LYSO windows (overlaps once)
    exposure_s = float((np.minimum(np.diff(t_ev), w).sum() + w) / 1e9) if len(t_ev) else 0.0
    chans = sorted(kept_entries)
    ent = [np.concatenate(kept_entries[c]) for c in chans]
    where = R.reduced if keep_full else R.run
    tmp = os.path.join(where, f"{mc.REDUCTION_ENTRIES[:-4]}.{os.getpid()}.tmp.npz")
    np.savez_compressed(tmp, channels=np.array(chans, np.int64), full=np.array([offset[c] for c in chans], np.int64),
                        start=np.concatenate([[0], np.cumsum([len(e) for e in ent])]).astype(np.int64),
                        entries=np.concatenate(ent) if ent else np.zeros(0, np.int64))
    os.chmod(tmp, 0o664)
    lyso_dest = os.path.join(R.reduced, "lyso_events.root") if keep_full else R.lyso_tmp
    n_lyso, n_lyso_kept = shrink_lyso(R, t_ev, lyso_dest)
    size = lambda paths: int(sum(os.path.getsize(p) for p in paths if os.path.isfile(p)))     # noqa: E731
    reduced_files = sorted(glob.glob(os.path.join(R.reduced, "*.root")))
    record = {"script": f"reduce_run.py {VERSION}", "created": mc.now_text(), "run": run, "state": "swapping",
              "rules": {"dat": f"checked record by record (ttt, tbusy, nsamps, sample checksum); deleted then only "
                               f"if older than {DAT_KEEP_DAYS} days, else kept for purge_dat.py",
                        "tof": "records of the L0 events with at least one two-end hit (whole events)",
                        "lyso": f"board-{lyso_board} records within the window of a kept TOF event (its earliest "
                                "record)", "lyso_window_ns": list(WINDOW_NS), "lu176_slice": "none",
                        "lyso_events": "LYSO/pqrs/lyso_events.root shrunk the same way; info 'reduction' keeps the "
                                       "full run's count"},
              "l0": l0info, "lyso_window_exposure_s": exposure_s,
              "lyso_events": {"events_full": n_lyso, "events_kept": n_lyso_kept},
              "entries_file": mc.REDUCTION_ENTRIES, "check": checks,
              "channels": {str(c): stats[c] for c in sorted(stats)},
              "sizes_bytes": {"dat": sum(v.get("dat_bytes", 0) for v in done.values()),
                              "root_full": size([r for _, r in pairs]), "root_reduced": size(reduced_files),
                              "lyso_events_full": os.path.getsize(R.lyso),
                              "lyso_events_reduced": os.path.getsize(lyso_dest)}}
    if keep_full:
        os.replace(tmp, os.path.join(R.reduced, mc.REDUCTION_ENTRIES))
        record["state"] = "test (--keep-full): nothing deleted, everything in root_reduced/"
        write_json(os.path.join(R.reduced, mc.REDUCTION_FILE), record)
    else:
        os.replace(tmp, R.entries)
        write_json(R.record, record)                     # from here on the run counts as reduced
        finish(R, record)
    sz = record["sizes_bytes"]
    print(f"{name}: .dat {sz['dat'] / 1e9:.2f} GB, full .root {sz['root_full'] / 1e9:.2f} GB -> reduced .root "
          f"{sz['root_reduced'] / 1e9:.3f} GB; lyso_events.root {n_lyso:,} -> {n_lyso_kept:,} events "
          f"({sz['lyso_events_full'] / 1e6:.0f} -> {sz['lyso_events_reduced'] / 1e6:.1f} MB); "
          f"{'nothing deleted (--keep-full): ' + R.reduced if keep_full else 'done'} in {time.time() - t0:.0f} s",
          flush=True)
    return True


def finish(R, record):
    """The swap after reduction.json (state 'swapping'): root/ <- root_reduced/, the shrunk lyso_events.root in place
    (its time stamp kept), the full .root files deleted; each step can be done again after a stop."""
    gid = os.stat(R.run).st_gid                 # the run folder's group (JC_work): its members may handle them
    for p in (R.record, R.entries):
        if os.path.isfile(p):
            os.chown(p, -1, gid)
    if os.path.isdir(R.reduced):
        os.chown(R.reduced, -1, gid)
        os.chmod(R.reduced, 0o2775)
        for p in glob.glob(os.path.join(R.reduced, "*.root")):
            os.chown(p, -1, gid)
            os.chmod(p, 0o664)
        if os.path.isdir(R.root) and not os.path.isdir(R.old):
            os.rename(R.root, R.old)
        if not os.path.isdir(R.root):
            os.rename(R.reduced, R.root)
    if os.path.isfile(R.lyso_tmp):
        st = os.stat(R.lyso)
        os.chmod(R.lyso_tmp, st.st_mode & 0o7777)
        os.replace(R.lyso_tmp, R.lyso)
        os.utime(R.lyso, ns=(st.st_atime_ns, st.st_mtime_ns))
    if os.path.isdir(R.old):
        shutil.rmtree(R.old)
    record.pop("path", None)
    record["state"] = "done"
    record["finished"] = mc.now_text()
    write_json(R.record, record)
    for p in (R.progress, os.path.join(R.run, "reduction_failed.json")):
        if os.path.isfile(p):
            os.remove(p)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="+", help="runs: numbers, ranges (109-118), comma lists or run folders")
    ap.add_argument("--check", action="store_true", help="only check the conditions; write nothing")
    ap.add_argument("--keep-full", action="store_true",
                    help="reduce into root_reduced/ (with the entry map, the shrunk lyso_events.root and "
                         "reduction.json there); delete nothing")
    args = ap.parse_args()
    try:
        runs = mc.parse_runs(args.runs)
    except ValueError as err:
        sys.exit(f"ERROR: {err}")
    failed = []
    for run in runs:
        R = run_paths(run)
        lock, why = ([], "") if args.check else lock_run(run)
        if why:
            print(f"{os.path.basename(run)}: not reduced: {why}", flush=True)
            failed.append(os.path.basename(run))
            continue
        try:
            rec = mc.reduction_of(run)          # (read with the lock held: another reduction may just have finished)
            if rec is not None and rec.get("state") == "swapping" and not args.check:
                print(f"{os.path.basename(run)}: reduced but stopped during the swap: finished now", flush=True)
                finish(R, rec)
                continue
            if rec is not None:
                print(f"{os.path.basename(run)}: already reduced ({rec.get('finished') or rec.get('created', '?')}): "
                      "nothing to do", flush=True)
                continue
            if args.check:
                bad = conditions(R, args.keep_full)[0]
                print(f"{os.path.basename(run)}: " + ("ready" if not bad else "not ready:\n    " + "\n    ".join(bad)),
                      flush=True)
                if bad:
                    failed.append(os.path.basename(run))
                continue
            try:
                ok = reduce_one(run, args.keep_full)
            except Exception as err:                # noqa: BLE001  (one run's failure never stops the others)
                traceback.print_exc()
                print(f"{os.path.basename(run)}: stopped: {err}", flush=True)
                ok = False
            if not ok:
                failed.append(os.path.basename(run))
        finally:
            unlock(lock or [])
    if len(runs) > 1:
        print(f"{len(runs) - len(failed)} of {len(runs)} run(s) "
              + ("ready" if args.check else "reduced") + (f"; not: {', '.join(failed)}" if failed else ""))
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
