#!/usr/bin/env python3
"""
remove_full_root.py  -  delete the DAQ's full ROOT files of runs that keep their .dat files (the user, 2026-12-17)

The DAQ's ROOT conversion (raw2root_new) holds the records of a .dat file a second time. A ROOT file is deleted only
after its .dat file has been checked to hold the same records, record by record, as reduce_run.py checks: the same
channels, and per channel the same number of records with the same time stamps (ttt), busy counters (tbusy), lengths
and samples (a checksum of each record's samples). A ROOT file without its .dat file, or one that differs from it,
stays.
Runs left alone:
  * the source and special runs (setups/keep_full_runs.txt: they keep their ROOT files; the user, 2026-12-17);
  * runs for reduce_run.py (its inputs are there: L0's work files and the LYSO partials, i.e. the run_LYSO runs),
    runs it reduces now or reduced, and runs of the direct pass (direct_run.py): root/ holds or gets reduced files;
  * runs an analysis works on now (their lock, single_run_analysis.log, is taken): next time.
Each run's results go to runNNNNN/full_root_removal.json; a file checked OK and not changed since is not checked again.
Back to ROOT files: python3 scripts/direct_run.py <run> --full converts every .dat file again, as raw2root_new does
(checked identical on run 207). Do that before rerunning steps 1-3 of such a run (direct_run.py without --full stops
on it: its direct pass would reduce a LYSO run).

Usage (/usr/bin/python3, from DAQ_YY/; --jobs files are checked at once, one thread each):
    python3 scripts/remove_full_root.py                     # every run: its ROOT files and what happens (nothing read)
    python3 scripts/remove_full_root.py 0-101 --check       # check these runs' files (nothing deleted)
    python3 scripts/remove_full_root.py 0-101 --delete      # check (unless checked OK before), delete those that pass
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse  # noqa: E402
import fcntl  # noqa: E402
import glob  # noqa: E402
import json  # noqa: E402
import multiprocessing as mp  # noqa: E402
import pwd  # noqa: E402
import re  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "common"))
import muon_common as mc  # noqa: E402
import reduce_run as rr  # noqa: E402   (its record-by-record check of a .dat file against its ROOT file)

ROOT = mc.ROOT
VERSION = "1.0.3"
KEEP = mc.keep_full_runs()                  # source and special runs: ROOT files kept (setups/keep_full_runs.txt)
RECORD = mc.FULL_ROOT_FILE                  # runNNNNN/full_root_removal.json
RECENT_S = 600                              # a file changed less long ago is left (still written?)
MEM_MIN_GIB = 4.0                           # a check starts only with this much memory available
rr.CHUNK = 5_000                            # .dat records hashed at once (long paddle records: less memory)


def runs_of(tokens):
    """Run folders: numbers, ranges (0-101; every folder of a number: run 68 has two), comma lists or folders;
    default every run."""
    found = mc.run_folders()
    if not tokens:
        return [p for n in sorted(found) for p in found[n]]
    out = []
    for tok in tokens:
        for part in tok.split(","):
            if re.fullmatch(r"\d+(-\d+)?", part):
                a, _, b = part.partition("-")
                for n in range(int(a), int(b or a) + 1):
                    out += found.get(n, [])
            elif os.path.isdir(part):
                p = os.path.realpath(part)
                out.append(mc.run_folder_of(p) or p)
            elif part:
                sys.exit(f"ERROR: no such run or folder: {part}")
    return list(dict.fromkeys(out))


def plan(run):
    """(files [(stem, .dat path or None, .root path)], why the run is left alone or "")."""
    roots = sorted(glob.glob(os.path.join(run, "root", "*.root")))      # (the DAQ's hidden .part files not)
    if not roots:
        return [], ""
    if mc.run_number(run) in KEEP:
        return [], "kept whole (a source or special run)"
    if mc.reduction_of(run) is not None or mc.direct_of(run) is not None:
        return [], "reduced or analysed by the direct pass: root/ holds reduced files"
    R = rr.run_paths(run)
    if os.path.isdir(R.reduced) or os.path.isfile(R.progress):
        return [], "reduce_run.py is reducing it"
    if os.path.isdir(os.path.join(R.l0, mc.WORK_DIR)) and os.path.isfile(os.path.join(R.pqrs, "partial_records.npz")):
        return [], "left to reduce_run.py (its L0 work files and LYSO partials are there)"
    files = []
    for r in roots:
        stem = os.path.basename(r)[:-5]
        d = os.path.join(R.dat, stem + ".dat")
        files.append((stem, d if os.path.isfile(d) and os.path.getsize(d) else None, r))
    return files, ""


def check_file(job):
    """One ROOT file against its .dat file (in a worker process): (run, stem, result)."""
    run, stem, dat, root = job
    while mc.memory_available_gib() < MEM_MIN_GIB:
        time.sleep(30)
    t0 = time.time()
    res = {"checked": mc.now_text(), "script": f"remove_full_root.py {VERSION}", "dat_id": rr.dat_id(dat),
           "root_id": rr.dat_id(root)}
    bad, records, channels = [], 0, 0
    try:
        H = rr.index_dat(dat)
        records = int(len(H.chid))
        if H.damaged:
            bad.append(f".dat damaged: {H.damaged}")
        f = ROOT.TFile.Open(root)
        if not f or f.IsZombie():
            raise RuntimeError("the ROOT file cannot be opened")
        trees, _ = rr.trees_of(f)
        f.Close()
        channels = len(trees)
        dat_ch = set(np.unique(H.chid).tolist())
        if dat_ch != set(trees):
            bad.append(f"channels differ: .dat only {sorted(dat_ch - set(trees))}, ROOT only "
                       f"{sorted(set(trees) - dat_ch)}")
        u16 = np.memmap(dat, dtype=np.uint16, mode="r") if records else None
        dat_h = rr.dat_hashes(u16, H.offset, H.nsamps) if records else np.zeros(0, np.uint64)   # in file order: the
                                                                                    # file read once, not per channel
        for chid in sorted(trees):
            if bad:
                break
            T = rr.read_tree(root, chid)
            m = H.chid == chid
            if int(m.sum()) != len(T["ttt"]):
                bad.append(f"ch{chid}: {int(m.sum())} records in the .dat, {len(T['ttt'])} in the ROOT file")
            elif not (np.array_equal(H.ttt[m], T["ttt"]) and np.array_equal(H.tbusy[m], T["tbusy"])
                      and np.array_equal(H.nsamps[m], T["nsamps"])):
                bad.append(f"ch{chid}: time stamps, busy counters or lengths differ")
            elif not np.array_equal(dat_h[m], T["h"]):
                bad.append(f"ch{chid}: samples differ")
        del u16
    except Exception as e:                          # noqa: BLE001  (reported; the ROOT file stays)
        bad.append(f"{type(e).__name__}: {e}")
    if rr.dat_id(dat) != res["dat_id"] or rr.dat_id(root) != res["root_id"]:
        bad.append("a file changed during the check")
    res.update(ok=not bad, problems=bad, records=records, channels=channels, seconds=round(time.time() - t0, 1))
    return run, stem, res


def lock_owner(run):
    """The account owning the run's lock file (single_run_analysis.log; the run folder's when it has none)."""
    for p in (os.path.join(run, "single_run_analysis.log"), run):
        try:
            return pwd.getpwuid(os.stat(p).st_uid).pw_name
        except (OSError, KeyError):
            continue
    return "?"


def read_record(run):
    p = os.path.join(run, RECORD)
    if not os.path.isfile(p):
        return {"files": {}}
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def finish_run(run, files, results, delete, rec):
    """The run's checked files: deleted (with --delete, the run locked) and noted in its record. Returns
    (bytes deleted, note)."""
    gone, note, lock = 0, "", None
    writable = os.access(run, os.W_OK)
    if delete:
        try:
            lock = open(os.path.join(run, "single_run_analysis.log"), "a")
            if os.fstat(lock.fileno()).st_uid == os.getuid():
                os.fchmod(lock.fileno(), 0o664)      # (the group's other account can take the lock too)
        except OSError as e:                # (1.0.2) not "busy": this account cannot write the run's lock file
            delete = False
            note = (f"cannot open its lock file single_run_analysis.log for writing ({e.strerror}; it belongs to "
                    f"{lock_owner(run)}): nothing deleted; run this script as {lock_owner(run)}")
        else:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except OSError:
                lock.close()
                lock, delete, note = None, False, "an analysis works on it now: nothing deleted (next time)"
    try:
        for stem, dat, root in files:
            res = results.get(stem)
            if res is None:
                continue
            rec["files"][stem] = res
            if not (delete and res.get("ok")) or res.get("deleted"):
                continue
            if dat is None or not os.path.isfile(dat) or rr.dat_id(dat) != res["dat_id"] or \
                    rr.dat_id(root) != res["root_id"]:
                res.update(ok=False, problems=["changed since its check: not deleted"])
                continue
            size = os.path.getsize(root)
            os.remove(root)
            res["deleted"] = mc.now_text()
            gone += size
        if writable and results:
            rec.update(script=f"remove_full_root.py {VERSION}", updated=mc.now_text(),
                       note="the DAQ's ROOT files (raw2root_new) deleted after the check: the .dat files hold the same "
                            "records; python3 scripts/direct_run.py <run> --full converts them again")
            rr.write_json(os.path.join(run, RECORD), rec)
    finally:
        if lock:
            lock.close()
    return gone, note


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="*", help="runs: numbers, ranges (0-101), comma lists or run folders (default: every "
                                            "run)")
    what = ap.add_mutually_exclusive_group()
    what.add_argument("--check", action="store_true", help="check the files (nothing deleted)")
    what.add_argument("--delete", action="store_true", help="check, then delete the ROOT files that passed")
    ap.add_argument("--jobs", type=int, default=3, help="files checked at once (default 3)")
    args = ap.parse_args()
    if not 1 <= args.jobs <= mc.max_parallel():
        sys.exit(f"ERROR: --jobs {args.jobs}: 1 to {mc.max_parallel()} (90 % of the physical cores)")
    now = time.time()
    todo, plans, alone, cannot, recent = [], {}, {}, [], set()
    for run in runs_of(args.runs):
        files, why = plan(run)
        if why:
            alone.setdefault(why, []).append(os.path.basename(run))
            continue
        if not files:
            continue
        rec = read_record(run)
        plans[run] = (files, rec)
        if args.delete and not os.access(os.path.join(run, "root"), os.W_OK):
            cannot.append(run)
            continue
        for stem, dat, root in files:
            old = rec["files"].get(stem, {})
            if dat is None or not (args.delete or args.check):
                continue
            if max(os.path.getmtime(dat), os.path.getmtime(root)) > now - RECENT_S:
                recent.add((run, stem))
                continue
            if old.get("ok") and not old.get("deleted") and old.get("dat_id") == rr.dat_id(dat) and \
                    old.get("root_id") == rr.dat_id(root):
                continue                                      # checked OK before, the same files
            todo.append((run, stem, dat, root))

    print(f"remove_full_root.py {VERSION}  {time.strftime('%Y-%m-%d %H:%M:%S')}  "
          f"{'check and delete' if args.delete else 'check (nothing deleted)' if args.check else 'list (nothing read)'}")
    for why, names in alone.items():
        print(f"  left alone, {why}: {len(names)} run(s): {' '.join(n.replace('run', '') for n in names)}")
    nbytes = sum(os.path.getsize(r) for files, _ in plans.values() for _, _, r in files)
    print(f"  {len(plans)} run(s) with full ROOT files: {sum(len(f) for f, _ in plans.values())} file(s), "
          f"{nbytes / 1e9:.2f} GB; {len(todo)} file(s) to check now")

    results = {run: {} for run in plans}
    left = {run: sum(1 for j in todo if j[0] == run) for run in plans}
    gone_total, problems, notes = 0, [], []

    def done_run(run):
        nonlocal gone_total
        files, rec = plans[run]
        old = {s: r for s, r in rec["files"].items()}
        merged = {s: results[run].get(s, old.get(s)) for s, _, _ in files if results[run].get(s, old.get(s))}
        gone, note = finish_run(run, files, merged, args.delete, rec)
        gone_total += gone
        if note:
            notes.append(f"{os.path.basename(run)}: {note}")
        if gone:
            print(f"  {os.path.basename(run)}: {sum(1 for r in merged.values() if r.get('deleted'))} ROOT file(s) "
                  f"deleted ({gone / 1e9:.2f} GB)", flush=True)

    if todo:
        todo.sort(key=lambda j: -os.path.getsize(j[3]))       # the biggest first
        bar = mc.Progress("Checking ROOT files", len(todo))
        with mp.get_context("fork").Pool(args.jobs, maxtasksperchild=1) as pool:
            for run, stem, res in pool.imap_unordered(check_file, todo):
                results[run][stem] = res
                if not res["ok"]:
                    problems.append(f"{os.path.basename(run)}/{stem}: {'; '.join(res['problems'][:2])}")
                bar.update(note=f"{stem}: {'OK' if res['ok'] else 'PROBLEM'} ({res['seconds']:.0f} s)")
                left[run] -= 1
                if left[run] == 0:
                    done_run(run)
        bar.close()
    for run in plans:                                         # runs with nothing to check now (checked before)
        if left[run] == 0 and run not in cannot and not any(j[0] == run for j in todo) and args.delete:
            done_run(run)

    n_ok = n_del = 0
    keep = {}
    for run, (files, rec) in plans.items():
        for stem, dat, root in files:
            r = results[run].get(stem) or rec["files"].get(stem) or {}
            if r.get("deleted"):
                n_del += 1
            elif dat is None:
                keep.setdefault("no .dat file", []).append(f"{os.path.basename(run)}/{stem}")
            elif run in cannot:
                keep.setdefault("this account cannot change root/", []).append(f"{os.path.basename(run)}/{stem}")
            elif (run, stem) in recent:
                keep.setdefault(f"changed less than {RECENT_S // 60} minutes ago (still written?)", []).append(
                    f"{os.path.basename(run)}/{stem}")
            elif r.get("ok"):
                n_ok += 1
            elif r:
                keep.setdefault("differs from its .dat file", []).append(f"{os.path.basename(run)}/{stem}")
            else:
                keep.setdefault("not checked yet", []).append(f"{os.path.basename(run)}/{stem}")
    print(f"{n_del} ROOT file(s) deleted ({gone_total / 1e9:.2f} GB now); {n_ok} checked OK and still there")
    for why, items in keep.items():
        print(f"  kept, {why}: {len(items)}: " + " ".join(items[:6]) + (" ..." if len(items) > 6 else ""))
    for p in problems:
        print(f"  PROBLEM {p}")
    for n in notes:
        print(f"  {n}")
    if cannot:
        nums = ",".join(str(mc.run_number(r)) for r in cannot)
        print(f"  runs {nums}: root/ cannot be changed by this account; its owner can run:\n"
              f"    /usr/bin/python3 {os.path.abspath(__file__)} {nums} --delete")


if __name__ == "__main__":
    main()
