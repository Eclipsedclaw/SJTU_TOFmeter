#!/usr/bin/env python3
"""
purge_dat.py  -  delete the .dat files of reduced runs once they are older than 3 days (the user's rule, 2026-12-17)

reduce_run.py and direct_run.py check every .dat file of a run while they reduce it, but delete a checked .dat file
only when it is older than 3 days; the younger ones stay (a reduction found wrong can then still be made again).
This script deletes them later. A .dat file goes only when all of these hold:
  * the run is reduced (reduction.json, state "done");
  * reduction.json lists the file's check as OK, with the file's size and time at the check ("dat_id"; reductions
    before reduce_run 1.1.0 / direct_run 1.1.0 noted none: their .dat files were deleted at the check anyway);
  * the file is still that same file (same size and time) and older than 3 days (its time: the end of its recording);
  * no analysis works on the run now (its lock, single_run_analysis.log, is free).
Nothing else is touched: .conf files, ROOT files, runs that are not reduced, and the source and special runs
(setups/keep_full_runs.txt) keep everything even if reduced.

Usage (/usr/bin/python3; e.g. once a day from your crontab):
    python3 purge_dat.py                      # every run: what would go (nothing deleted)
    python3 purge_dat.py 102-207              # these runs only
    python3 purge_dat.py --delete             # delete them; one line per file in the run's purge_dat.log
    crontab:  30 6 * * *  /usr/bin/python3 <this folder>/purge_dat.py --delete >> <log file> 2>&1
Run it (and its crontab line) as the account that runs the analysis (claude): --delete must write each run's lock file.
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import fcntl
import glob
import json
import pwd
import sys
import time

VERSION = "1.0.3"
DAYS = 3                                    # reduce_run.DAT_KEEP_DAYS (not imported: no ROOT needed here)
DATA_ROOT = os.environ.get("DAQYY_DATA", "/data/data/jiancheng/DAQ_yy_data")
LOG = "purge_dat.log"
KEEP_FULL_FILE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "setups",
                              "keep_full_runs.txt")


def keep_full_runs():
    """muon_common.keep_full_runs (not imported: no ROOT needed here): the runs that stay whole."""
    try:
        with open(KEEP_FULL_FILE, encoding="utf-8") as f:
            return {int(line.split("#")[0].split()[0]) for line in f if line.split("#")[0].strip()}
    except (OSError, ValueError) as err:
        sys.exit(f"ERROR: cannot read the runs to keep whole ({KEEP_FULL_FILE}): {err}")


def run_folders(args_runs):
    """The run folders: the given numbers / ranges / paths, or every runNNNNN* folder under DATA_ROOT/raw."""
    if not args_runs:
        return sorted(p for p in glob.glob(os.path.join(DATA_ROOT, "raw", "run[0-9]*")) if os.path.isdir(p))
    out = []
    for tok in args_runs:
        for part in tok.split(","):
            if part.replace("-", "").isdigit():
                a, _, b = part.partition("-")
                for n in range(int(a), int(b or a) + 1):
                    out += sorted(p for p in glob.glob(os.path.join(DATA_ROOT, "raw", f"run{n:05d}*"))
                                  if os.path.isdir(p))
            elif os.path.isdir(part):
                out.append(os.path.realpath(part))
            else:
                sys.exit(f"ERROR: no such run or folder: {part}")
    return list(dict.fromkeys(out))


def file_id(path):
    st = os.stat(path)
    return [os.path.basename(path), int(st.st_size), int(st.st_mtime_ns)]


def lock_owner(run):
    """The account owning the run's lock file (single_run_analysis.log; the run folder's when it has none)."""
    for p in (os.path.join(run, "single_run_analysis.log"), run):
        try:
            return pwd.getpwuid(os.stat(p).st_uid).pw_name
        except (OSError, KeyError):
            continue
    return "?"


def purge_run(run, delete, now, keep):
    """Returns (deleted or to delete: [(name, bytes)], kept: {reason: count}, note for the whole run or "")."""
    rec_path = os.path.join(run, "reduction.json")
    if not os.path.isfile(rec_path):
        return [], {}, "not reduced"
    with open(rec_path, encoding="utf-8") as f:
        rec = json.load(f)
    if rec.get("state") != "done":
        return [], {}, f"reduction not finished (state {rec.get('state')})"
    if os.path.basename(run)[3:8].isdigit() and int(os.path.basename(run)[3:8]) in keep:
        return [], {}, "a source or special run (setups/keep_full_runs.txt): its .dat files stay"
    dats = sorted(p for p in glob.glob(os.path.join(run, "dat", "*.dat")) if os.path.getsize(p))
    if not dats:
        return [], {}, ""
    checks = {c.get("file"): c for c in rec.get("check", [])}
    lock = None
    if delete:
        if not os.access(os.path.join(run, "dat"), os.W_OK):
            return [], {}, "dat/ cannot be written by this account (its owner can run this script)"
        try:
            lock = open(os.path.join(run, "single_run_analysis.log"), "a")
            if os.fstat(lock.fileno()).st_uid == os.getuid():
                os.fchmod(lock.fileno(), 0o664)      # (the group's other account can take the lock too)
        except OSError as e:                # (1.0.2) not "busy": this account cannot write the run's lock file
            return [], {}, (f"cannot open its lock file single_run_analysis.log for writing ({e.strerror}; it "
                            f"belongs to {lock_owner(run)}): nothing deleted; run this script as {lock_owner(run)}")
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            lock.close()
            return [], {}, "an analysis works on it now: next time"
    gone, kept = [], {}
    try:
        for p in dats:
            stem = os.path.basename(p)[:-4]
            c = checks.get(stem)
            age = (now - os.path.getmtime(p)) / 86400
            if c is None or not c.get("ok"):
                why = "no OK check in reduction.json"
            elif not c.get("dat_id"):
                why = "its check noted no size and time"
            elif c["dat_id"] != file_id(p):
                why = "changed since its check"
            elif age <= DAYS:
                why = f"younger than {DAYS} days"
            else:
                why = ""
            if why:
                kept[why] = kept.get(why, 0) + 1
                continue
            size = os.path.getsize(p)
            if delete:
                os.remove(p)
                with open(os.path.join(run, LOG), "a", encoding="utf-8") as f:
                    f.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} purge_dat.py {VERSION}: deleted {stem}.dat "
                            f"({size} bytes, {age:.1f} days old; checked OK by {rec.get('script', '?')}, "
                            f"{rec.get('created', '?')})\n")
            gone.append((stem, size))
    finally:
        if lock:
            lock.close()
    return gone, kept, ""


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="*", help="runs: numbers, ranges (102-207), comma lists or run folders (default: "
                                            "every run under $DAQYY_DATA/raw)")
    ap.add_argument("--delete", action="store_true", help="delete them (without it: only show what would go)")
    args = ap.parse_args()
    now = time.time()
    keep = keep_full_runs()
    runs = run_folders(args.runs)
    total_n = total_b = 0
    print(f"purge_dat.py {VERSION}  {time.strftime('%Y-%m-%d %H:%M:%S')}  {len(runs)} run folder(s), .dat files "
          f"older than {DAYS} days{'' if args.delete else '  (nothing deleted: --delete to delete)'}")
    for run in runs:
        gone, kept, note = purge_run(run, args.delete, now, keep)
        if not gone and not kept and note in ("", "not reduced"):
            continue
        name = os.path.basename(run)
        parts = []
        if gone:
            b = sum(s for _, s in gone)
            parts.append(f"{len(gone)} {'deleted' if args.delete else 'to delete'} ({b / 1e9:.2f} GB)")
            total_n += len(gone)
            total_b += b
        parts += [f"{n} kept: {why}" for why, n in kept.items()]
        print(f"  {name}: " + ("; ".join(parts) if parts else note))
    print(f"{total_n} .dat file(s) {'deleted' if args.delete else 'to delete'}, {total_b / 1e9:.2f} GB")


if __name__ == "__main__":
    main()
