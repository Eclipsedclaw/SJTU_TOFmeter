#!/usr/bin/env bash
# combine_run_analysis.sh - several runs of the LYSO + TOF setup analysed together as one data set (the levels'
# --multi). Results that exist are used as they are and not made again.
#
# Per run, only what the run does not have yet (one run after the other; the steps of single_run_analysis.sh):
#   0  direct pass     scripts/direct_run.py <run>                   a run with only .dat files: makes 1 and 3 and
#                      reduces the run (its .dat files deleted once older than 3 days; see single_run_analysis.sh)
#   1  L0              L0/run_l0.py <run> --keep-work                if no L0/l0.root + summary        ~2 min a run
#   2  L1              L1/run_l1.py <run>                            if no L1/l1.root + summary        ~2 min a run
#   3  LYSO            scripts/pqrs_area.py <run>                    if no LYSO/pqrs/lyso_events.root  ~1 min a run
# All the runs together, in <data>/combined/runAAAAA-BBBBB/ (first and last run; _<n>runs when runs in between are
# left out), when the results are missing or older than what they are made from:
#   4  L1 table        each run's L1 constants side by side (L1 not redone)    L1/constants_by_run.txt
#   5  LYSO all runs   scripts/pqrs_area.py <runs> --combined-only             flood map, crystals of all the runs
#   6  L2 muonic       L2/muonic/muonic_select.py --multi <runs>               stops in the Al block, LYSO match
#   7  L3 muonic_xray  L3/muonic_xray/muonic_xray.py --multi <runs>            LYSO spectrum of the stop candidates
#                      (+ corner_select.py: the hand-chosen cuts of setups/<setup>_muonic.cuts; editing them redoes 7)
#   8  L2 muons        L2/muons/run_muons.py --multi <runs> --to 3             tracks, angles, 1/beta, event pages
# Times for runs 109-111 (3 x 30 min, everything per run there): steps 4-8 took 0:03, 2:08, 0:53, 0:08 and 2:07
# (~5 min); they grow about in proportion to the runs (109-118: ~17 min). Steps 5, 6 and 8 take the runs one at a
# time and keep small partial files in each run (LYSO/pqrs/partial_*.npz, L2/muonic/partial.npz,
# L2/muons/partial_tracks.npz; made once and used again while what they are made from is unchanged: their key holds
# the input files and the script's PARTIAL_VERSION, so a code change that alters them needs PARTIAL_VERSION raised,
# or the partial files deleted; --force does not make them again), so their memory does not grow with the runs: step 5 needs ~0.5 GiB per million LYSO
# records of the biggest file (pqrs_area.py 1.7.0 reads a run file by file; the biggest file is taken as a run's
# records / (its files - 1), as every file but the last is full; without the setup's crystal ID map: 0.25
# GiB per million records of all the runs together; the script estimates it
# first). Step 5 sums the runs in the setup's frozen energy range (setups/frozen/<setup>.toml): if there is none
# yet, the script freezes it first from the runs of this combination (pqrs_area.py --freeze; logged).
#
# Usage:
#   sh combine_run_analysis.sh 109-118               # runs 109 to 118, steps 1-8
#   sh combine_run_analysis.sh 102-107 109-118       # several pieces (runs without data, like 108, are left out)
#   sh combine_run_analysis.sh 102,105,109-111       # single runs and pieces in one word (commas, no spaces)
#   sh combine_run_analysis.sh 109-118 --to 7        # without L2 muons
#   sh combine_run_analysis.sh 109-118 --force       # make the combined results (steps 4-8) again
#   sh combine_run_analysis.sh 109-118 --dry-run     # show what exists and what would run; start nothing
#   sh combine_run_analysis.sh 135-140 --add run00102-0XXXX   # add runs 135-140 to that combined folder
#   sh combine_run_analysis.sh --add run00102-0XXXX --force    # the folder's own runs again (steps 4-8 from the
#                                                              # runs' partial files, see above)
#   sh combine_run_analysis.sh 225-240 --parallel 2  # steps 0-3 of two runs at a time (two direct passes fill the
#                                                    # 1 Gbit/s link to the data disk; up to 4)
# <runs> as for --multi: numbers, ranges (109-118), comma lists (109,111-113), run folders or anything inside them.
# --add <folder>: a combined folder that keeps growing (a path, or a name in <data>/combined/; made if missing). Its
# runs.txt lists the runs it holds; the runs given join them and steps 4-8 are made again for them all (the runs'
# partial files are used again, so only the new runs are read in full). The folder keeps its name. A run left out
# (see below) does not join it, or leaves it: the end prints the command that adds it again. To take a run out,
# delete its line in runs.txt: steps 4-8 are then made again.
#
# A run's L0, L1 and LYSO results are never made again once they are complete (to redo one: single_run_analysis.sh);
# an L0 made without --keep-work (no L0/work/) gives no delayed hits in step 6 (a note says so). Steps 4-8 run when
# their results are missing or older than one of their inputs (a run's L1 done again, ...), or with --force (after a
# change of the combined code, which the file times do not show; the runs' partial files are used again).
# Python: /usr/bin/python3 (or $PYTHON), one thread per step; step 3 reads the four LYSO corners in four threads.
# --parallel N (1-4, default 1): steps 0-3 of N runs at the same time, each run in the background (its own lock,
# as before) with its messages in <combined folder>/parallel/<run>.out; the terminal shows a line when a run starts
# and when it ends (and the last lines of a run that fails). The threads are shared (90 % of the cores, 10 here):
# step 3 then reads with 10/N - 1 threads (DAQYY_PQRS_THREADS); a direct pass uses 2. A further run starts only
# while the memory in use plus 3 GiB for each run in progress (and the new one) stays below 85 %. Steps 4-8 stay
# one at a time. Ctrl-C stops the runs in progress too (what is finished is kept). Only one direct pass at a time
# reads its .dat files over the network (DAQYY_READ_GATE; two at once fill the link and push each other's files out
# of the page cache); the other runs do their L0, LYSO, L1 and reduction meanwhile.
# On a terminal, bars stay at its bottom (scripts/progress_bars.sh): the step in progress, its run and the whole
# combination (--parallel: one line per run); DAQYY_NO_BARS=1: none.
# The script waits while the DAQ still records or converts a run (at most 1 h), and while single_run_analysis.sh
# works on a run (at most 2 h). Before each step the memory is checked: at 85 % or more in use (step 5: with its own
# estimate added) it stops. A run whose step 1-3 fails, whose raw data are not ready, or that another analysis holds
# for 2 h is reported and left out: the combined steps go on with the other runs (at least 2; in the folder named
# after them) and the script ends with exit code 4. With --from 4 or later, a run without the finished results the
# combined steps read (4: L1; 5: raw data; 6: L0, L1, LYSO; 8: L0, L1) is left out the same way. A combined step that
# fails stops it, with the command that goes on (what is finished is kept).
# Log: combine_run_analysis.log in the combined folder (one line per step); the steps made for a run also get a line
# in that run's single_run_analysis.log.

[ -n "${BASH_VERSION:-}" ] || exec bash "$0" "$@"          # started with sh (dash): go on in bash
set -u

SELF=$(realpath -- "${BASH_SOURCE[0]}")
DAQ=$(dirname -- "$(dirname -- "$SELF")")                   # .../DAQ_YY
PY=${PYTHON:-/usr/bin/python3}
ORIG=("$@")
SHORT=("direct pass" "L0" "L1" "LYSO" "L1 table" "LYSO all runs" "L2 muonic" "L3 muonic_xray" "L2 muons")
WHAT=("from the .dat files: TOF channels into root/, L0, LYSO, Lu-176 histograms, reduction (.dat kept 3 days)"
      "pulses, times, events" "calibration, physical hits" "P, Q, R, S charges, flood map, crystals"
      "each run's L1 constants side by side" "flood map and crystals of all the runs together"
      "stops in the Al block, LYSO match" "LYSO spectrum of the stop candidates, corner selection"
      "tracks, angles, 1/beta, event pages")
SUMMARY=("" "" "" "" L1/constants_by_run.txt LYSO/pqrs/summary.txt L2/muonic/muonic_summary.txt
         L3/muonic_xray/muonic_xray_summary.txt L2/muons/muons_summary.txt)
USUAL=(1800 150 160 120 10 300 120 60 180)    # a step's time (s) for the bars when the logs have none yet
. "$(dirname -- "$SELF")/progress_bars.sh"
# plots no longer made (2026-12-11): removed before the step that made them, in a run (L0) or the combined folder
RETIRED=("" "L0/plots/event_quality.png" "L1/plots/hitmap_*.png L1/plots/position_P*.png L1/plots/tdiff_vs_ratio_P*.png" "" "" "" "" "" "L2/muons/plots/track_tdiff.png L2/muons/plots/tracks_3d.gif")

die() { echo "ERROR: $*" >&2; exit 1; }
usage() { awk 'NR > 1 && /^#/ { sub(/^# ?/, ""); print; next } NR > 1 { exit }' "$SELF"; }
hms() { printf '%d:%02d' $(( $1 / 60 )) $(( $1 % 60 )); }
in_range() { [ "$1" -ge "$FROM" ] && [ "$1" -le "$TO" ]; }

# ---- options
WORDS=() FROM=1 TO=8 DRY=0 FORCE=0 ADD="" JOIN=1 PAR=1
while [ $# -gt 0 ]; do
    case $1 in
        -h|--help) usage; exit 0 ;;
        --add)
            [ $# -ge 2 ] && [ -n "$2" ] && [[ $2 != -* ]] || die "--add needs the combined folder (a path, or a name in <data>/combined/)"
            ADD=$2; shift 2 ;;
        --from|--to)
            [ $# -ge 2 ] || die "$1 needs a step number (1-8)"
            [[ $2 =~ ^[1-8]$ ]] || die "$1 $2: the steps are 1-8 (see --help)"
            if [ "$1" = --from ]; then FROM=$2; else TO=$2; fi
            shift 2 ;;
        --force) FORCE=1; shift ;;
        --dry-run) DRY=1; shift ;;
        --parallel)
            [ $# -ge 2 ] && [[ $2 =~ ^[1-4]$ ]] || die "--parallel needs the number of runs at a time: 1 to 4"
            PAR=$2; shift 2 ;;
        -*) die "unknown option $1 (see --help)" ;;
        *) WORDS+=("$1"); shift ;;
    esac
done
[ ${#WORDS[@]} -gt 0 ] || [ -n "$ADD" ] || { usage; echo; die "give the runs, e.g. 109-118"; }
[ "$FROM" -le "$TO" ] || die "--from $FROM comes after --to $TO"
again() {                       # the command that goes on from step $1 (same runs and options)
    local a=() i=0
    while [ $i -lt ${#ORIG[@]} ]; do
        case ${ORIG[$i]} in --from) i=$((i + 2)); continue ;; --dry-run) i=$((i + 1)); continue ;; esac
        a+=("${ORIG[$i]}"); i=$((i + 1))
    done
    [ "$1" -gt 1 ] && a+=(--from "$1")
    printf 'sh %q' "$SELF"; printf ' %q' "${a[@]}"; echo
}

# ---- Python with ROOT; one thread per step
pycheck() { "$PY" -c 'import ROOT, numpy, scipy, matplotlib, tomllib' >/dev/null 2>&1; }
if ! pycheck; then
    if [ -f /opt/root/root_install/bin/thisroot.sh ]; then
        set +u; . /opt/root/root_install/bin/thisroot.sh >/dev/null 2>&1; set -u
    fi
    pycheck || die "$PY cannot import ROOT, numpy, scipy, matplotlib and tomllib (needs Python 3.11+ with ROOT; or set PYTHON=...)"
fi
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1} OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-1}
export MKL_NUM_THREADS=${MKL_NUM_THREADS:-1} NUMEXPR_NUM_THREADS=${NUMEXPR_NUM_THREADS:-1}
export ROOT_HIST=0 PYTHONUNBUFFERED=1
LIMIT=$(( $(lscpu -p=Core,Socket 2>/dev/null | grep -v '^#' | sort -u | wc -l) * 9 / 10 ))   # 90 % of the cores
[ "$LIMIT" -ge 1 ] || LIMIT=1
if [ "$PAR" -gt 1 ]; then       # the threads of N runs at a time: a direct pass 2, pqrs_area.py 10/N - 1 + 1
    [ $(( LIMIT / PAR )) -ge 2 ] || die "--parallel $PAR: a run needs 2 threads, and this computer allows $LIMIT in all (90 % of its physical cores)"
    export DAQYY_PQRS_THREADS=$(( LIMIT / PAR - 1 ))
fi

# ---- the runs (as --multi reads them), the runs without data, the combined folder, the words for the commands
IFS= read -r -d '' FIND_RUNS <<'PYEOF'
import glob, os, re, sys
sys.path.insert(0, os.path.join(sys.argv[1], "common"))
import muon_common as mc

add = os.environ.get("ADD_DIR", "")              # --add: that folder, whatever its name; its runs.txt = its runs
members = []
if add:
    p = os.path.expanduser(add)
    comb_add = os.path.realpath(p if "/" in add or os.path.exists(p) else os.path.join(mc.DATA_ROOT, mc.COMBINED_DIR, add))
    listing = os.path.join(comb_add, mc.RUNS_LIST)
    if os.path.isfile(listing):
        with open(listing, encoding="utf-8") as fh:
            lines = [line.strip() for line in fh if line.strip()]
        gone = [line for line in lines if not mc.is_run_folder(mc.current_path(line))]
        if gone:
            sys.exit(f"ERROR: {listing} lists run folders that are not found: {', '.join(gone)} (moved? the data "
                     "disk not mounted?); to leave them out of the folder, delete their lines")
        members = [os.path.realpath(mc.current_path(line)) for line in lines]
    elif os.path.isdir(comb_add) and os.listdir(comb_add):
        sys.exit(f"ERROR: {comb_add} has no {mc.RUNS_LIST}, so it is not a combined folder: give a new or empty "
                 "folder, or one made by combine_run_analysis.sh")
try:
    found = mc.parse_runs(sys.argv[2:]) if len(sys.argv) > 2 else []
except ValueError as err:
    sys.exit(f"ERROR: {err}")
there = mc.run_folders()                          # numbers of a range without a run folder (not taken yet?)
absent = sorted({n for w in sys.argv[2:] for part in w.split(",")
                 if re.fullmatch(r"\d+-\d+", part.strip())
                 for n in range(int(part.split("-")[0]), int(part.split("-")[1]) + 1) if n not in there})
if absent:
    spans = [[absent[0], absent[0]]]
    for n in absent[1:]:
        if n == spans[-1][1] + 1:
            spans[-1][1] = n
        else:
            spans.append([n, n])
    print("ABSENT\t" + ", ".join(str(a) if a == b else f"{a}-{b}" for a, b in spans))
runs = []
for p in found:
    f = mc.run_folder_of(p if os.path.isdir(p) else os.path.dirname(p))
    if f is None or mc.run_number(f) is None:
        sys.exit(f"ERROR: {p}: not a run folder (runNNNNN with root/ or dat/ inside), nor inside one")
    if f not in runs:
        runs.append(f)
if add and os.environ.get("ADD_JOIN") == "1":   # the folder's runs and the runs given (after runs were left out: those)
    runs += [m for m in members if m not in runs]
runs.sort(key=lambda f: (mc.run_number(f), f))
keep, left = [], []
for f in runs:
    dats = glob.glob(os.path.join(f, "dat", "*.dat"))
    if glob.glob(os.path.join(f, "root", "*.root")) or any(os.path.getsize(d) > 0 for d in dats):
        keep.append(f)
    else:
        left.append(f"{os.path.basename(f)} (no data: no ROOT file, {'only empty .dat files' if dats else 'no .dat file'})")
if len(keep) < 2:
    sys.exit("ERROR: " + (f"only one run with data ({os.path.basename(keep[0])}): use single_run_analysis.sh"
                          if keep else "no run with data") + ("; left out: " + ", ".join(left) if left else ""))
for text in left:
    print(f"LEFT\t{text}")
for f in keep:
    print(f"RUN\t{os.path.basename(f)}\t{f}")
nums = [mc.run_number(f) for f in keep]           # the folder name: the rule of muon_common.combined_out
first, last = min(nums), max(nums)
name = f"run{first:05d}-{last:05d}" + ("" if len(set(nums)) == last - first + 1 else f"_{len(nums)}runs")
root = os.path.dirname(os.path.realpath(keep[0]))
if os.path.basename(root) == "raw":
    root = os.path.dirname(root)
comb = comb_add if add else os.path.join(root, mc.COMBINED_DIR, name)
print(f"COMBINED\t{comb}")
listing = os.path.join(comb, mc.RUNS_LIST)
if add:                                           # what joins the folder, what leaves it; LIST = its new runs.txt
    real = [os.path.realpath(f) for f in keep]
    print(f"MEMBERS\t{len(members)}")
    for f in keep:
        if os.path.realpath(f) not in members:
            print(f"NEW\t{os.path.basename(f)}")
    for m in members:
        if m not in real:
            print(f"DROPPED\t{os.path.basename(m)}")
    old = open(listing, encoding="utf-8").read() if os.path.isfile(listing) else None
    if old != "".join(r + "\n" for r in real):
        print("CHANGED\t1")
    for r in real:
        print(f"LIST\t{r}")
elif os.path.isfile(listing):
    with open(listing, encoding="utf-8") as fh:
        before = [os.path.realpath(mc.current_path(line.strip())) for line in fh if line.strip()]
    if before != [os.path.realpath(f) for f in keep]:
        print(f"CONFLICT\t{listing}")


def alone(n, f):            # does the number alone give this run folder?
    try:
        return [os.path.realpath(x) for x in mc.parse_runs([str(n)])] == [f]
    except ValueError:
        return False


items = [(mc.run_number(f), f, alone(mc.run_number(f), f)) for f in keep]
i = 0
while i < len(items):                             # numbers, consecutive ones as ranges; paths where needed
    n, f, ok = items[i]
    j = i
    while ok and j + 1 < len(items) and items[j + 1][2] and items[j + 1][0] == items[j][0] + 1:
        j += 1
    print("WORD\t" + (f if not ok else str(n) if j == i else f"{n}-{items[j][0]}"))
    i = j + 1
PYEOF
find_runs() {                   # find_runs <words>: RUNS, NAMES, LEFT, ARGS, COMB, ABSENT, TITLE of these runs
    local hout kind a b         # (--add: also the folder's runs when JOIN=1; NEW, DROPPED, MEMBERS, CHANGED, LIST)
    hout=$(ADD_DIR="$ADD" ADD_JOIN="$JOIN" "$PY" -c "$FIND_RUNS" "$DAQ" "$@") || exit 1
    RUNS=() NAMES=() LEFT=() ARGS=() COMB="" CONFLICT="" ABSENT="" NEW=() DROPPED=() MEMBERS=0 CHANGED=0 LIST=()
    while IFS=$'\t' read -r kind a b; do
        case $kind in
            RUN) NAMES+=("$a"); RUNS+=("$b") ;;
            LEFT) LEFT+=("$a") ;;
            ABSENT) ABSENT=$a ;;
            COMBINED) COMB=$a ;;
            WORD) ARGS+=("$a") ;;
            CONFLICT) CONFLICT=$a ;;
            MEMBERS) MEMBERS=$a ;;
            NEW) NEW+=("$a") ;;
            DROPPED) DROPPED+=("$a") ;;
            CHANGED) CHANGED=1 ;;
            LIST) LIST+=("$a") ;;
        esac
    done <<<"$hout"
    [ -n "$COMB" ] && [ ${#RUNS[@]} -ge 2 ] && [ ${#ARGS[@]} -ge 1 ] || die "could not work out the runs"
    [ -z "$CONFLICT" ] || die "$(dirname -- "$CONFLICT") was made for other runs (see $CONFLICT): move it away, or choose other runs"
    TITLE="${COMB##*/} (${#RUNS[@]} runs)"
}
absent_line() {                 # numbers of a range without a run folder
    [ -z "$ABSENT" ] || echo "Not found: run $ABSENT (no run folder: not taken yet?); $([ -n "$ADD" ] && echo "not added" || echo "the combined folder is named after the runs found")"
}
add_lines() {                   # --add: what the folder holds and what joins it
    [ -n "$ADD" ] || return 0
    echo "Add      : the folder holds $MEMBERS run(s) (runs.txt); joining: ${NEW[*]:-no new run}"
    [ ${#DROPPED[@]} -eq 0 ] || echo "           leaving it (left out this time): ${DROPPED[*]}"
}
find_runs "${WORDS[@]}"
ALL_RUNS=("${RUNS[@]}") ALL_NAMES=("${NAMES[@]}")   # every run asked for (the final table), also those left out

# ---- what a run has
res() {                         # res <run> <path>: a result of the run (in the run folder, or runNNNNN_analysis)
    local b; for b in "$1" "${1}_analysis"; do [ -e "$b/$2" ] && { echo "$b/$2"; return 0; }; done; return 1
}
have() {                        # have <run> <step 1-3>: is the step's result there, and finished?
    local main sum
    case $2 in                  # finished = the file written last is not older than the one written before it
        1) main=$(res "$1" L0/l0.root) && sum=$(res "$1" L0/l0_summary.txt) && ! [ "$sum" -ot "$main" ] ;;
        2) main=$(res "$1" L1/l1.root) && sum=$(res "$1" L1/l1_summary.txt) && ! [ "$sum" -ot "$main" ] ;;
        3) sum=$(res "$1" LYSO/pqrs/summary.txt) && main=$(res "$1" LYSO/pqrs/lyso_events.root) && ! [ "$main" -ot "$sum" ] ;;
    esac
}
mark() {                        # y there, - missing, ! started but not finished (made again)
    if have "$1" "$2"; then echo y; return; fi
    case $2 in 1) res "$1" L0/l0.root ;; 2) res "$1" L1/l1.root ;; 3) res "$1" LYSO/pqrs/lyso_events.root ;; esac \
        >/dev/null && echo '!' || echo -
}
missing() { local s out=""; for s in 1 2 3; do in_range "$s" && { ! have "$1" "$s" || { [ "$s" != 2 ] && stopped_direct "$1"; }; } && out+="$s "; done; echo "${out% }"; }
stopped_direct() { [ -f "$1/direct_run.json" ] && ! grep -q '"state": "done"' "$1/direct_run.json" &&   # step 0 goes on
                   ! grep -qs '"state": "done"' "$1/reduction.json"; }      # (L0 and LYSO there, the reduction not)
raw_state() {       # ready | empty | converting N | recording N | missing N | dat N | direct  (N: .dat without .root)
    local dat n=0 full=0 recent=0
    if [ -f "$1/direct_run.json" ] && ! grep -q '"state": "done"' "$1/direct_run.json" &&
       ! grep -qs '"state": "done"' "$1/reduction.json"; then echo direct; return; fi   # root/: TOF channels only
    for dat in "$1"/dat/*.dat; do
        [ -s "$dat" ] || continue
        full=$((full + 1))
        if [ ! -s "$1/root/$(basename -- "${dat%.dat}").root" ]; then
            n=$((n + 1))
            [ -n "$(find "$dat" -mmin -2 2>/dev/null)" ] && recent=1
        fi
    done
    if [ "$full" -eq 0 ] && ! compgen -G "$1/root/*.root" >/dev/null; then echo empty
    elif [ "$n" -eq 0 ]; then echo ready
    elif compgen -G "$1/root/.*.part" >/dev/null; then echo "converting $n"
    elif [ "$recent" -eq 1 ]; then echo "recording $n"
    elif [ "$n" -eq "$full" ] && ! compgen -G "$1/root/*.root" >/dev/null; then echo "dat $n"   # step 0 makes it
    else echo "missing $n"; fi
}
direct_todo() {                 # direct_todo <run> <its todo>: step 0 first? (only .dat files, or a direct pass stopped)
    local st; [[ " $2 " == *" 1 "* || " $2 " == *" 3 "* ]] || return 1
    st=$(raw_state "$1"); [[ $st == dat* || $st == direct ]]
}
lock_file() {                   # the run's lock: its single_run_analysis.log, as single_run_analysis.sh holds it
    if [ -w "$1" ]; then echo "$1/single_run_analysis.log"; else echo "${1}_analysis/single_run_analysis.log"; fi
}
group_w() { [ -O "$1" ] && chmod g+w -- "$1" 2>/dev/null; return 0; }   # a lock file of ours: 664 (the group's
                                                # other account can take it too)
busy() { local f; f=$(lock_file "$1"); [ -e "$f" ] || return 1; ( exec 7<"$f"; ! flock -n -s 7 ); }

# ---- what the combined results are made from (OUT in the order they are written; INP = the inputs)
outputs_of() {
    local r f p; OUT=() INP=()
    case $1 in
        4) OUT=("$COMB/L1/constants_by_run.txt")
           for r in "${RUNS[@]}"; do f=$(res "$r" L1/calibration.json) && INP+=("$f"); done ;;
        5) OUT=("$COMB/LYSO/pqrs/channel_spectra.png" "$COMB/LYSO/pqrs/summary.txt")
           for r in "${RUNS[@]}"; do      # (a reduced run's root/ is not read again: its partials stay)
               grep -qs '"state": "done"' "$r/reduction.json" ||
                   for f in "$r"/root/*.root; do [ -f "$f" ] && INP+=("$f"); done
               f=$(res "$r" LYSO/pqrs/lyso_events.root) && INP+=("$f")     # a run's step 3 done again
           done
           f=$(idmap_of); [ -n "$f" ] && INP+=("$f")
           f=$(frozen_of); [ -n "$f" ] && [ -f "$f" ] && INP+=("$f") ;;
        6) OUT=("$COMB/L2/muonic/muonic_summary.txt" "$COMB/L2/muonic/muonic.root")
           for r in "${RUNS[@]}"; do
               for p in L0/l0.root L0/work/events.root L1/l1.root LYSO/pqrs/lyso_events.root; do
                   f=$(res "$r" "$p") && INP+=("$f")
               done
           done
           f=$(setup_file_of); [ -n "$f" ] && [ -f "$f" ] && INP+=("$f") ;;
        7) OUT=("$COMB/L3/muonic_xray/muonic_xray_summary.txt" "$COMB/L3/muonic_xray/corner/corner_select_summary.txt")
           INP=("$COMB/L2/muonic/muonic.root")
           for r in "${RUNS[@]}"; do      # the panel's sum spectrum and the runs' own Lu-176 keV scales
               for p in LYSO/pqrs/partial_events.npz L3/lyso_energy/lyso_calibration.json; do
                   f=$(res "$r" "$p") && INP+=("$f")
               done
           done
           for f in "$(mipsim_of)" "$(cuts_of)" "$COMB/L3/lyso_energy/lyso_calibration.json"; do
               [ -f "$f" ] && INP+=("$f")
           done ;;
        8) OUT=("$COMB/L2/muons/track_sums.npz" "$COMB/L2/muons/muons_summary.txt")
           for r in "${RUNS[@]}"; do
               for p in L0/l0.root L1/l1.root L1/calibration.json; do f=$(res "$r" "$p") && INP+=("$f"); done
           done
           f=$(setup_file_of); [ -n "$f" ] && [ -f "$f" ] && INP+=("$f") ;;
    esac
    [ -n "$ADD" ] && [ -f "$COMB/runs.txt" ] && INP+=("$COMB/runs.txt")   # --add: made again when the runs change
    return 0
}
combined_state() {              # done | missing | unfinished | older N (N inputs newer than the results)
    local k n f
    outputs_of "$1"
    for k in "${!OUT[@]}"; do
        [ -s "${OUT[$k]}" ] || { echo missing; return; }
        [ "$k" -gt 0 ] && [ "${OUT[$k]}" -ot "${OUT[$((k - 1))]}" ] && { echo unfinished; return; }
    done
    if [ "$1" -eq 8 ] && [ -z "$(find "$COMB/L2/muons/event_displays" -name '*event_*.png' -newer "${OUT[1]}" 2>/dev/null | head -n 1)" ]; then
        echo unfinished; return
    fi
    [ "$CHANGED" = 1 ] && { echo runs; return; }          # --add: runs join or leave the folder
    n=0; for f in "${INP[@]}"; do [ "$f" -nt "${OUT[0]}" ] && n=$((n + 1)); done   # (not find: so many arguments
                                                    # fail beyond ARG_MAX at ~1000 runs, and it counted 0 = done)
    if [ "$n" -eq 0 ]; then echo done; else echo "older $n"; fi
}
step5_gib() {                   # step 5's memory, counted in the runs' LYSO summaries (records, files): with the setup's
    local r f nomap=1           # crystal ID map pqrs_area.py (1.7.0) reads a run file by file, ~0.5 GiB per million
    [ -n "$(idmap_of)" ] && nomap=0   # records of the biggest file (run 204: 4.0 million a file, 2.4 GiB peak; every
    for r in "${RUNS[@]}"; do   # run then uses the map, whatever older summaries say); without one, 0.25 GiB per million
        f=$(res "$r" LYSO/pqrs/summary.txt) || continue           # records of every run together (all in memory)
        awk '/^Run run[0-9]+.*: [0-9]+ file\(s\)/ { nf = $3 }
             /ch[0-9]+: +[0-9,]+ records/ { split($0, a, "records"); n = split(a[1], w, " "); gsub(",", "", w[n]); s += w[n] }
             END { printf "run %d %d\n", s, (nf > 0 ? nf : 1) }' "$f"
    done | awk -v nomap="$nomap" '$1 == "run" { s += $2; b = $2 / ($3 > 1 ? $3 - 1 : 1); if (b > m) m = b }
                END { printf "%.1f", 1.0 + (nomap ? s * 0.25 : m * 0.5) / 1e6 }'   # 1.0: Python + ROOT (fake runs: 0.98 GiB peak)
}
idmap_of() {                    # the setup's crystal ID map, as the runs' LYSO summaries name it; nothing without one
    local r f idm
    for r in "${RUNS[@]}"; do
        f=$(res "$r" LYSO/pqrs/summary.txt) || continue
        idm=$(sed -n 's/^  ID map *: *//p' "$f" | head -n 1)
        [ -n "$idm" ] && [ -f "$idm" ] && { echo "$idm"; return; }
    done
}
frozen_of() {                   # the setup's frozen-range file, setups/frozen/<setup>.toml (beside its ID map)
    local idm
    idm=$(idmap_of)
    [ -n "$idm" ] && echo "$(dirname -- "$idm")/frozen/$(basename -- "$idm" _lyso_id_map.csv).toml"
}
setup_file_of() {               # the setup file, setups/<setup>.toml (beside its ID map; the partials' keys hold it)
    local idm
    idm=$(idmap_of)
    [ -n "$idm" ] && echo "$(dirname -- "$idm")/$(basename -- "$idm" _lyso_id_map.csv).toml"
}
mipsim_of() {                   # the setup's simulated muon peak, setups/simulation/<setup>_lyso_mip.toml (step 7)
    local idm
    idm=$(idmap_of)
    [ -n "$idm" ] && echo "$(dirname -- "$idm")/simulation/$(basename -- "$idm" _lyso_id_map.csv)_lyso_mip.toml"
}
cuts_of() {                     # the setup's muonic X-ray cuts, setups/<setup>_muonic.cuts (step 7, corner_select.py)
    local idm
    idm=$(idmap_of)
    [ -n "$idm" ] && echo "$(dirname -- "$idm")/$(basename -- "$idm" _lyso_id_map.csv)_muonic.cuts"
}
state_text() {
    case $1 in
        done) echo "up to date: kept" ;;
        missing) echo "not made yet" ;;
        unfinished) echo "not finished last time: made again" ;;
        older*) echo "older than ${1#older } of its inputs: made again" ;;
        runs) echo "the folder's runs change: made again" ;;
    esac
}

cmd_of() {                      # CMD = the command of step $1 (run $2 for steps 1-3)
    case $1 in
        0) CMD=(env DAQYY_RUN_LOCKED=1 "$PY" "$DAQ/scripts/direct_run.py" "$2") ;;     # this script holds the lock
        1) CMD=("$PY" "$DAQ/L0/run_l0.py" "$2" --keep-work) ;;
        2) CMD=("$PY" "$DAQ/L1/run_l1.py" "$2") ;;
        3) CMD=("$PY" "$DAQ/scripts/pqrs_area.py" "$2") ;;
        4) CMD=("$PY" -c "$L1_TABLE" "$DAQ" "${RUNS[@]}") ;;
        5) CMD=("$PY" "$DAQ/scripts/pqrs_area.py" "${ARGS[@]}" --combined-only) ;;
        6) CMD=("$PY" "$DAQ/L2/muonic/muonic_select.py" --multi "${ARGS[@]}") ;;
        7) CMD=("$PY" "$DAQ/L3/muonic_xray/muonic_xray.py" --multi "${ARGS[@]}") ;;
        8) CMD=("$PY" "$DAQ/L2/muons/run_muons.py" --multi "${ARGS[@]}" --to 3) ;;
    esac
}
show_cmd() {                    # the command as text (step 4: what the inline Python does)
    if [ "$1" -eq 4 ]; then echo "$PY -c 'constants_table() of L1/run_l1.py, as run_l1.py --multi writes it' ${ARGS[*]}"
    else printf '%q ' "${CMD[@]}"; echo; fi
}
IFS= read -r -d '' L1_TABLE <<'PYEOF'
import contextlib, io, os, sys
sys.path.insert(0, os.path.join(sys.argv[1], "L1"))
import run_l1                   # constants_table: the table of run_l1.py --multi, read from each run's L1 results
runs = sys.argv[2:]
out = run_l1.mc.combined_out(runs, "L1")
with contextlib.redirect_stdout(io.StringIO()):
    path = run_l1.constants_table(runs, out)
print(f"{len(runs)} runs: every paddle's L1 constants run by run -> {path}")
PYEOF

run_table() {                   # the runs and their results (--add: the new ones and those with something to make)
    local i r todo note hid=0
    printf '  %-10s %-14s %-3s %-5s %-3s %-5s %s\n' run "raw data" L0 work L1 LYSO "steps to make"
    for i in "${!RUNS[@]}"; do
        r=${RUNS[$i]}; todo=$(missing "$r"); note=""
        direct_todo "$r" "$todo" && todo=$(echo 0 ${todo//[13]/})     # step 0 makes 1 and 3
        if [ -n "$ADD" ] && [ -z "$todo" ] && [[ " ${NEW[*]} " != *" ${NAMES[$i]} "* ]]; then hid=$((hid + 1)); continue; fi
        busy "$r" && note="  (another analysis works on it now: waited for)"
        [[ $(raw_state "$r") != recording* ]] || note+="  (still recorded: 0 2 instead if the DAQ does not convert it)"
        printf '  %-10s %-14s %-3s %-5s %-3s %-5s %s\n' "${NAMES[$i]}" "$(raw_state "$r")" "$(mark "$r" 1)" \
            "$(res "$r" L0/work/events.root >/dev/null && echo y || echo -)" "$(mark "$r" 2)" "$(mark "$r" 3)" \
            "${todo:--}$note"
    done
    [ "$hid" -eq 0 ] || echo "  (and $hid run(s) of the folder with all their results: not listed)"
    echo "  (y there, - missing, ! started but not finished; steps 1-3 make only what is missing)"
}
notes() {                       # what the results of the runs lack (kept as they are)
    local i r a b nowork=() older=()
    for i in "${!RUNS[@]}"; do
        r=${RUNS[$i]}
        have "$r" 1 && ! res "$r" L0/work/events.root >/dev/null && nowork+=("${NAMES[$i]}")
        a=$(res "$r" L1/l1.root) && b=$(res "$r" L0/l0.root) && [ "$a" -ot "$b" ] && older+=("${NAMES[$i]}")
    done
    [ ${#nowork[@]} -eq 0 ] || echo "Note: no L0/work/ (L0 made without --keep-work) for ${nowork[*]}: step 6 has no delayed hits from them (redo: single_run_analysis.sh <run> --to 1)"
    [ ${#older[@]} -eq 0 ] || echo "Note: L1 older than L0 for ${older[*]}: kept as it is (redo: single_run_analysis.sh <run> --from 2 --to 2)"
    [ ${#LEFT[@]} -eq 0 ] || echo "Left out: ${LEFT[*]}"
    return 0
}

# ---- dry run: what is there and what would run
if [ "$DRY" = 1 ]; then
    echo "Runs     : $TITLE: ${ARGS[*]}"
    absent_line
    echo "Combined : $COMB"; add_lines
    echo "Steps    : $FROM-$TO, dry run (nothing is started)"
    [ "$PAR" -gt 1 ] && echo "Parallel : steps 0-3 of up to $PAR runs at a time (step 3 with $DAQYY_PQRS_THREADS thread(s) each)"
    if [ "$FROM" -le 3 ]; then echo; run_table; fi
    echo
    for i in "${!RUNS[@]}"; do
        todo=$(missing "${RUNS[$i]}"); direct_todo "${RUNS[$i]}" "$todo" && todo="0 ${todo//[13]/}"
        for s in $todo; do
            cmd_of "$s" "${RUNS[$i]}"; printf '  %d %-15s ' "$s" "${SHORT[$s]}"; show_cmd "$s"
        done
    done
    for s in 4 5 6 7 8; do
        in_range "$s" || continue
        st=$(combined_state "$s"); txt=$(state_text "$st")
        [ "$FORCE" = 1 ] && [ "$st" = done ] && txt="up to date, made again (--force)"
        [ "$s" -eq 7 ] && [ "${made6:-0}" = 1 ] && [ "$st" = done ] && txt="made again after step 6, its input"
        [ "$s" -eq 6 ] && { [ "$st" != done ] || [ "$FORCE" = 1 ]; } && made6=1
        [ "$s" -eq 5 ] && txt="$txt  (needs ~$(step5_gib) GiB of memory)"
        cmd_of "$s"; printf '  %d %-15s %s\n      ' "$s" "${SHORT[$s]}" "$txt"; show_cmd "$s"
    done
    echo; notes
    exit 0
fi

# ---- log (one line per step) and lock (one copy of this script per combined folder at a time)
mkdir -p -- "$COMB" || die "cannot make $COMB"
LOG=$COMB/combine_run_analysis.log
exec 9>>"$LOG" || die "cannot write $LOG"
group_w "$LOG"
flock -n 9 || die "combine_run_analysis.sh is already running on $TITLE (it holds $LOG)"
log() { printf '%s %s\n' "$(date '+%F %T')" "$*" >&9; }
rlog() { printf '%s %s combine_run_analysis.sh (%s): %s\n' "$(date '+%F %T')" "$1" "${COMB##*/}" "$2" >&8; }
mem() { awk '/^MemTotal/{t=$2} /^MemAvailable/{a=$2} /^SwapTotal/{s=$2} /^SwapFree/{f=$2}
             END{u = int(100*(t-a)/t); printf "%d mem_used=%d%% avail=%.1fGiB swap_used=%dMiB", u, u, a/1048576, (s-f)/1024}' /proc/meminfo; }

T0=$(date +%s)
echo "combine_run_analysis.sh  ·  $(date '+%F %T')"
echo "Runs     : $TITLE: ${ARGS[*]}"
absent_line
echo "Combined : $COMB"; add_lines
echo "Steps    : $FROM-$TO  (per run, only what is missing: 1 L0, 2 L1, 3 LYSO; all runs together: 4 L1 table,"
echo "           5 LYSO all runs, 6 L2 muonic, 7 L3 muonic_xray, 8 L2 muons)"
echo "Python   : $PY;  code in $DAQ"
[ "$PAR" -gt 1 ] && echo "Parallel : steps 0-3 of up to $PAR runs at a time (step 3 with $DAQYY_PQRS_THREADS thread(s) each; messages per run in $COMB/parallel/)"
echo "Log      : $LOG"
log "start: $TITLE (${ARGS[*]}), steps $FROM-$TO$([ "$FORCE" = 1 ] && echo ', --force')$([ "$PAR" -gt 1 ] && echo ", --parallel $PAR")$([ -n "$ADD" ] && echo ", --add (holds $MEMBERS; joining: ${NEW[*]:-none})"), code in $DAQ"
if [ "$FROM" -le 3 ]; then echo; run_table; fi
notes

# ---- the bars: each step's usual time (last runs' logs, the combined folders' logs), what there is to do
HLOGS=(); while IFS= read -r f; do HLOGS+=("$f"); done < <(ls -1 "$(dirname -- "${RUNS[0]}")"/run*/single_run_analysis.log 2>/dev/null | tail -n 8)
CLOGS=(); while IFS= read -r f; do CLOGS+=("$f"); done < <(ls -1t "$(dirname -- "$COMB")"/*/combine_run_analysis.log 2>/dev/null | head -n 4)
declare -a E; declare -A RTOT=(); PB_SLOT=1 PB_RDONE=0 PB_RTOTAL=0
for s in 0 1 2 3; do E[$s]=$(pb_expect "${USUAL[$s]}" "${SHORT[$s]}" "${HLOGS[@]}"); done
for s in 4 5 6 7 8; do E[$s]=$(pb_expect "${USUAL[$s]}" "${SHORT[$s]}" "${CLOGS[@]}"); done
if [ "$PAR" -gt 1 ] && [ "$FROM" -le 3 ]; then pb_begin "$COMB/.progress_bars.$$" $(( PAR + 1 )) compact
else pb_begin "$COMB/.progress_bars.$$" 3 full; fi
trap 'pb_end' EXIT
if [ "$PB_ON" = 1 ]; then
    tot=0 nrun=0
    if [ "$FROM" -le 3 ]; then
        for i in "${!RUNS[@]}"; do
            todo=$(missing "${RUNS[$i]}"); [ -n "$todo" ] || continue
            direct_todo "${RUNS[$i]}" "$todo" && todo="0 ${todo//[13]/}"
            RTOT[$i]=0; for s in $todo; do RTOT[$i]=$(( RTOT[$i] + E[s] )); done
            tot=$(( tot + RTOT[$i] )) nrun=$(( nrun + 1 ))
        done
    fi
    CTOT=0; for s in 4 5 6 7 8; do in_range "$s" && CTOT=$(( CTOT + E[s] )); done
    pb_all "$nrun" $(( tot + CTOT ))
fi

CUR="" GO=$FROM
declare -A WORKER=() WSTART=()  # --parallel: WORKER[<pid>] = the index of the run it works on; WSTART[<pid>] = start
stop_workers() {                # the runs in the background ignore Ctrl-C (as background jobs do): each stops its step
    local p
    for p in "${!WORKER[@]}"; do kill -TERM "$p" 2>/dev/null; done
    [ ${#WORKER[@]} -eq 0 ] || wait 2>/dev/null
    for p in "${!WORKER[@]}"; do keep_out "${NAMES[${WORKER[$p]}]}"; done
    return 0
}
keep_out() {                    # keep_out <run>: its worker's messages as <run>.out (if any: a call with nothing to do
    local tmp=$PARDIR/.$1.out.tmp   # keeps the messages of the call before)
    if [ -s "$tmp" ]; then mv -f -- "$tmp" "$PARDIR/$1.out"; else rm -f -- "${PARDIR:?}/.${1:?}.out.tmp"; fi
}
trap 'echo; log "interrupted${CUR:+ during $CUR}"; stop_workers;
      echo "Interrupted${CUR:+ during $CUR}. Go on with (what is finished is kept):" >&2; again "$GO" >&2; exit 130' INT TERM

declare -A DID=()               # DID[<run>,<step>]: what was made for a run;  DID[all,<step>]: for the combined steps
declare -A FAILED=()            # FAILED[<run>]: why the run is left out of the combined steps
note() { [ -n "${STATUS:-}" ] && printf '%s\t%s\t%s\t%s\n' "$@" >> "$STATUS"; return 0; }   # a worker's result
drop() {                        # drop <run> <why>: report the run and leave it out; the other runs go on
    FAILED[$1]=$2; note FAILED "$1" "$2" ""
    log "$1: LEFT OUT of the combined steps: $2"
    echo "LEFT OUT: $1: $2. The other runs go on." >&2
}
retire() {                      # retire <step> <folder>: removes the step's retired plots there
    local pat f n=0
    for pat in ${RETIRED[$1]}; do
        for f in $2/$pat; do [ -f "$f" ] && rm -f -- "$f" && n=$((n + 1)); done
    done
    if [ "$n" -gt 0 ]; then echo "(removed $n old plot file(s) that this step no longer makes)"; log "step $1: removed $n retired plot file(s) in $2"; fi
    return 0
}
table() {
    local i name s r v x kept hid=0
    echo
    echo "==== $TITLE: steps $FROM-$TO, $(hms $(( $(date +%s) - T0 ))) ===="
    if [ "$FROM" -le 3 ]; then
        printf '  %-17s %-16s %-16s %s\n' "per run" "1 L0" "2 L1" "3 LYSO"
        for i in "${!ALL_RUNS[@]}"; do
            name=${ALL_NAMES[$i]} r=${ALL_RUNS[$i]}; v=()
            for s in 1 2 3; do
                if ! in_range "$s"; then v+=("-")
                elif [ -n "${DID[$name,$s]:-}" ]; then v+=("${DID[$name,$s]}")
                elif have "$r" "$s"; then v+=("kept")
                elif [ -n "${FAILED[$name]:-}" ]; then v+=("not run")
                else v+=("missing"); fi
            done
            kept=1; for x in "${v[@]}"; do [ "$x" = kept ] || [ "$x" = - ] || kept=0; done
            if [ -n "$ADD" ] && [ "$kept" = 1 ] && [[ " ${NEW[*]} " != *" $name "* ]]; then hid=$((hid + 1)); continue; fi
            printf '  %-17s %-16s %-16s %s\n' "$name" "${v[@]}"
        done
        [ "$hid" -eq 0 ] || echo "  (and $hid run(s) of the folder, all kept: not listed)"
    fi
    for s in 4 5 6 7 8; do
        in_range "$s" && printf '  %d %-15s %s\n' "$s" "${SHORT[$s]}" "${DID[all,$s]:-not run}"
    done
    for name in $(printf '%s\n' "${!FAILED[@]}" | sort); do printf '  LEFT OUT %-8s %s\n' "$name" "${FAILED[$name]}"; done
}
step() {                        # step <step> <name> <folders for RETIRED...>: runs CMD; stops the script if it fails
    local s=$1 name=$2 used memtxt t rc dt f r=${3:-}
    shift 2
    read -r used memtxt <<<"$(mem)"
    if [ "$used" -ge 85 ]; then
        log "$name: step $s ${SHORT[$s]} not started: $memtxt"
        echo "STOP before step $s (${SHORT[$s]}, $name): $memtxt (85 % or more in use). The 5 biggest memory users:" >&2
        ps -eo user,pid,rss,etime,comm --sort=-rss | head -n 6 >&2
        echo "Go on when there is room again (what is finished is kept):" >&2; again "$GO" >&2
        exit 3
    fi
    echo
    echo "==== step $s ${SHORT[$s]}, $name: ${WHAT[$s]} ===="
    show_cmd "$s"; echo "  ($memtxt)"
    log "$name: step $s ${SHORT[$s]} start ($memtxt)"
    [ "$s" -le 3 ] && rlog "$name" "step $s ${SHORT[$s]} start ($memtxt)"
    for f in "$@"; do retire "$s" "$f"; done
    CUR="step $s ${SHORT[$s]} ($name)"; t=$(date +%s)
    pf=""; [ "$PB_ON" = 1 ] && [ "$s" -eq 0 ] && pf=$PB_DIR/step0_$name      # the direct pass reports its files there
    pb_slot "$PB_SLOT" "$([ "$s" -le 3 ] && echo "$name" || echo combined)" "$s" "${SHORT[$s]}" "${E[$s]}" "$PB_RDONE" "$PB_RTOTAL" "${pf:--}"
    if [ -n "${STATUS:-}" ]; then   # a worker of --parallel: the step in the background, so that TERM reaches it
        (cd "$DAQ" && export DAQYY_PROGRESS_FILE="$pf" && exec "${CMD[@]}") 8>&- 9>&- &
        CHILD=$!; wait "$CHILD"; rc=$?; CHILD=""
    else
        (cd "$DAQ" && export DAQYY_PROGRESS_FILE="$pf" && exec "${CMD[@]}") 8>&- 9>&-
        rc=$?
    fi
    CUR=""; dt=$(hms $(( $(date +%s) - t )))
    PB_RDONE=$(( PB_RDONE + E[s] )); pb_done "${E[$s]}"
    if [ "$s" -le 3 ]; then f=$name; else f=all; fi
    if [ "$rc" -ne 0 ]; then
        DID[$f,$s]="FAILED ($rc)"; note DID "$f" "$s" "${DID[$f,$s]}"
        log "$name: step $s ${SHORT[$s]} FAILED, exit code $rc, after $dt"
        if [ "$s" -le 3 ]; then
            rlog "$name" "step $s ${SHORT[$s]} FAILED, exit code $rc, after $dt"
            drop "$name" "step $s ${SHORT[$s]} failed (exit code $rc; its messages are above; redo: sh $DAQ/scripts/single_run_analysis.sh $(printf %q "$r") $([ "$s" -eq 0 ] && echo "--to 3" || echo "--from $s"))"
            return 1
        fi
        table
        echo "Step $s (${SHORT[$s]}, $name) failed with exit code $rc: its messages are above. When it is fixed, go on with" >&2
        echo "(what is finished is kept):" >&2; again "$GO" >&2
        exit "$rc"
    fi
    DID[$f,$s]="made, $dt"; note DID "$f" "$s" "${DID[$f,$s]}"
    log "$name: step $s ${SHORT[$s]} ok, $dt"
    [ "$s" -le 3 ] && rlog "$name" "step $s ${SHORT[$s]} ok, $dt"
    return 0
}

# ---- steps 1-3: each run, only what it lacks (--parallel N: N runs at a time, each in a background worker)
run_steps() {                   # run_steps <i>: steps 0-3 of run i, as far as it lacks them
        r=${RUNS[$1]} name=${NAMES[$1]}
        todo=$(missing "$r"); lf=$(lock_file "$r")
        PB_RDONE=0 PB_RTOTAL=${RTOT[$1]:-0}
        if [ -n "$todo" ]; then             # something to make: the run's lock is ours (single_run_analysis.sh waits)
            mkdir -p -- "$(dirname -- "$lf")" 2>/dev/null; exec 8>>"$lf" || die "cannot write $lf"; mode=-x
        elif [ -e "$lf" ]; then exec 8<"$lf" || return 0; mode=-s     # nothing to make: wait while another works on it
        else return 0; fi
        group_w "$lf"
        waited=0
        until flock -n "$mode" 8; do
            [ $((waited % 300)) -eq 0 ] && echo "Waiting: another analysis works on $name (single_run_analysis.sh or a second combine; $(hms "$waited") so far, at most 2 h; Ctrl-C stops)"
            if [ "$waited" -ge 7200 ]; then drop "$name" "another analysis has worked on it for 2 h (see $lf)"; break; fi
            sleep 20; waited=$((waited + 20))
        done
        [ -n "${FAILED[$name]:-}" ] && { exec 8>&-; return 0; }
        [ "$waited" -gt 0 ] && log "$name: waited $(hms "$waited") for the other analysis to finish"
        todo=$(missing "$r")                # what it still lacks now
        if [ -z "$todo" ]; then exec 8>&-; return 0; fi
        if [ "$mode" = -s ]; then
            exec 8>&-; exec 8>>"$lf" && flock -w 7200 -x 8 || die "cannot lock $lf (held for 2 h)"
            todo=$(missing "$r")            # made meanwhile by the other analysis?
            if [ -z "$todo" ]; then exec 8>&-; return 0; fi
        fi
        if [[ " $todo " == *" 1 "* || " $todo " == *" 3 "* ]]; then   # L0 and LYSO read the raw data
            st=$(raw_state "$r") waited=0
            while [[ $st == converting* || $st == recording* ]]; do
                if [ $((waited % 300)) -eq 0 ]; then
                    [[ $st == recording* ]] && what="still being recorded" || what="being converted to ROOT by the DAQ"
                    echo "Waiting: $name is $what (${st#* } .dat without its .root; $(hms "$waited") so far, at most 1 h; Ctrl-C stops)"
                fi
                [ "$waited" -ge 3600 ] && break
                sleep 20; waited=$((waited + 20)); st=$(raw_state "$r")
            done
            if [[ $st == dat* || $st == direct ]]; then      # .dat files only, or a direct pass that stopped
                cmd_of 0 "$r"; step 0 "$name" "$r" || { exec 8>&-; return 0; }
                for s in 1 3; do in_range "$s" && { DID[$name,$s]="step 0, ${DID[$name,0]#made, }"; note DID "$name" "$s" "${DID[$name,$s]}"; }; done
                todo=$(missing "$r") st=ready             # L0 and LYSO made by it; L1 still to do
            fi
            if [ "$st" != ready ]; then
                case $st in
                    converting*|recording*) why="raw data still not ready after 1 h ($st; see the DAQ page)" ;;
                    empty) why="no raw data" ;;
                    *) why="${st#missing } .dat file(s) without a ROOT file, and none is being recorded or converted (a DAQ conversion that failed or was stopped?): convert those first, the .dat files staying: $PY $DAQ/scripts/direct_run.py $(printf %q "$r") --full" ;;
                esac
                drop "$name" "$why"; exec 8>&-; return 0
            fi
            [ "$waited" -gt 0 ] && log "$name: raw data ready after $(hms "$waited") of waiting"
        fi
        for s in $todo; do cmd_of "$s" "$r"; step "$s" "$name" "$r" "${r}_analysis" || break; done
        exec 8>&-
        return 0
}
room() {                        # --parallel: room for one more run: in use + 3 GiB per run in progress < 85 %
    awk -v n=$(( ${#WORKER[@]} + 1 )) '/^MemTotal/{t=$2} /^MemAvailable/{a=$2}
        END{exit !(100 * (t - a + n * 3 * 1048576) < 85 * t)}' /proc/meminfo
}
reap() {                        # --parallel: waits until a worker ends; its run's results into DID and FAILED
    local pid="" rc kind a b c name txt="" s
    wait -n -p pid; rc=$?
    [ -n "$pid" ] && [ -n "${WORKER[$pid]+x}" ] || return 0
    name=${NAMES[${WORKER[$pid]}]}
    while IFS=$'\t' read -r kind a b c; do
        case $kind in DID) DID[$a,$b]=$c ;; FAILED) FAILED[$a]=$b ;; esac
    done < "$PARDIR/$name.status"
    rm -f -- "${PARDIR:?}/${name:?}.status"
    keep_out "$name"
    for s in 0 1 2 3; do [ -n "${DID[$name,$s]:-}" ] && txt+="${txt:+; }$s ${SHORT[$s]} ${DID[$name,$s]}"; done
    [ -n "${FAILED[$name]:-}" ] && txt+="${txt:+; }LEFT OUT: ${FAILED[$name]}"
    [ "$rc" -eq 0 ] || txt+="${txt:+; }its worker stopped (exit code $rc)"
    [ -n "$txt" ] && echo "  $name: $txt  ($(hms $(( $(date +%s) - WSTART[$pid] ))); messages: $PARDIR/$name.out)"
    if [ -n "${FAILED[$name]:-}" ] || [ "$rc" -ne 0 ]; then
        echo "  ---- the last lines of $name's messages:"; tail -n 15 -- "$PARDIR/$name.out" | sed 's/^/  | /'
    fi
    pb_free "${SLOT[$pid]:-0}"; [ -n "${RTOT[${WORKER[$pid]}]+x}" ] && pb_done 0 R
    unset "WORKER[$pid]" "WSTART[$pid]" "SLOT[$pid]"
    case $rc in 0) ;; 3) STOP=3 ;; *) [ -n "$STOP" ] || STOP=$rc ;; esac
    return 0
}
if [ "$FROM" -le 3 ]; then
    if [ "$PAR" -le 1 ]; then
        for i in "${!RUNS[@]}"; do run_steps "$i"; [ -n "${RTOT[$i]+x}" ] && pb_done 0 R; done
        pb_free 1
    else
        PARDIR=$COMB/parallel STOP=""
        mkdir -p -- "$PARDIR" || die "cannot make $PARDIR"
        export DAQYY_READ_GATE=$PARDIR/.read_gate     # one direct pass at a time reads its .dat files (direct_run.py)
        declare -A SLOT=()      # SLOT[<pid>]: its line among the bars
        echo; echo "Steps 0-3: up to $PAR runs at a time in the background; each run's messages in $PARDIR/<run>.out"
        CUR="steps 0-3 of the runs in the background"
        for i in "${!RUNS[@]}"; do
            r=${RUNS[$i]} name=${NAMES[$i]}
            todo=$(missing "$r")
            [ -z "$todo" ] && [ ! -e "$(lock_file "$r")" ] && continue     # nothing to make (as run_steps finds)
            waitmem=0
            while [ -z "$STOP" ] && { [ ${#WORKER[@]} -ge "$PAR" ] || { [ ${#WORKER[@]} -gt 0 ] && ! room; }; }; do
                if [ ${#WORKER[@]} -lt "$PAR" ] && [ "$waitmem" = 0 ]; then
                    waitmem=1; log "$name: waits for memory ($(mem | cut -d' ' -f2-); 3 GiB per run in progress)"
                    echo "  $name: waits until a run ends (memory: $(mem | cut -d' ' -f2-); 3 GiB per run in progress)"
                fi
                reap
            done
            [ -n "$STOP" ] && break
            : > "$PARDIR/$name.status"
            k=1; while printf '%s\n' "${SLOT[@]}" | grep -qx "$k"; do k=$((k + 1)); done    # a free line for its bar
            ( trap '[ -n "${CHILD:-}" ] && kill -TERM "$CHILD" 2>/dev/null; exit 143' TERM
              STATUS=$PARDIR/$name.status PB_SLOT=$k; run_steps "$i" ) > "$PARDIR/.$name.out.tmp" 2>&1 < /dev/null &
            WORKER[$!]=$i WSTART[$!]=$(date +%s) SLOT[$!]=$k
            [ -n "$todo" ] && echo "  $name: started (lacks steps ${todo// /, }; $(mem | cut -d' ' -f2-))"
        done
        while [ ${#WORKER[@]} -gt 0 ]; do reap; done
        CUR=""
        if [ -n "$STOP" ]; then
            pb_end; table
            if [ "$STOP" = 3 ]; then echo "STOP: a run's step found 85 % or more of the memory in use (see above). Go on when there is room again (what is finished is kept):" >&2
            else echo "STOP: a run in the background stopped with exit code $STOP (see above). When it is fixed, go on with (what is finished is kept):" >&2; fi
            again "$GO" >&2; exit "$STOP"
        fi
    fi
fi

# ---- runs left out: a step 1-3 failed, or a run lacks what the combined steps read; the others go on
if [ "$TO" -ge 4 ]; then
    need=""; in_range 4 && need+=" 2"; in_range 6 && need+=" 1 2 3"; in_range 8 && need+=" 1 2"
    raw5=0; in_range 5 && { [ "$FORCE" = 1 ] || [ "$(combined_state 5)" != done ]; } && raw5=1
    for i in "${!RUNS[@]}"; do
        name=${NAMES[$i]} r=${RUNS[$i]}
        [ -n "${FAILED[$name]:-}" ] && continue
        for s in 1 2 3; do
            if [[ " $need " == *" $s "* ]] && ! have "$r" "$s"; then
                drop "$name" "no finished ${SHORT[$s]} result (make it: sh $DAQ/scripts/single_run_analysis.sh $(printf %q "$r") --from $s --to $s)"; break
            fi
        done
        [ -z "${FAILED[$name]:-}" ] && [ "$raw5" = 1 ] && rs=$(raw_state "$r") && [ "$rs" != ready ] &&
            drop "$name" "step 5 reads the raw data, which are not ready ($rs$([[ $rs == dat* || $rs == direct ]] && echo "; its direct pass first: sh $DAQ/scripts/single_run_analysis.sh $(printf %q "$r") --to 3"))"
    done
    if [ ${#FAILED[@]} -gt 0 ]; then
        kept=(); for i in "${!RUNS[@]}"; do [ -z "${FAILED[${NAMES[$i]}]:-}" ] && kept+=("${RUNS[$i]}"); done
        if [ ${#kept[@]} -lt 2 ]; then
            table; log "stopped: ${#kept[@]} run(s) left for the combined steps"
            die "only ${#kept[@]} run(s) left after leaving out $(printf '%s\n' "${!FAILED[@]}" | sort | tr '\n' ' ')(see above): nothing to combine"
        fi
        old=$COMB left0=("${LEFT[@]}") JOIN=0             # --add: these runs only (the folder stays)
        find_runs "${kept[@]}"; LEFT=("${left0[@]}")      # the runs without data stay in the notes
        echo; echo "${#FAILED[@]} run(s) left out (listed at the end); the combined steps go on with $TITLE: ${ARGS[*]}"
        echo "Combined : $COMB"; add_lines
        log "left out $(printf '%s\n' "${!FAILED[@]}" | sort | tr '\n' ' ')-> the combined steps go on with $TITLE in $COMB"
        if [ "$COMB" != "$old" ]; then          # the folder is named after the runs in it: its own log and lock
            mkdir -p -- "$COMB" || die "cannot make $COMB"
            exec 9>&-; LOG=$COMB/combine_run_analysis.log
            exec 9>>"$LOG" || die "cannot write $LOG"
            group_w "$LOG"
            flock -n 9 || die "combine_run_analysis.sh is already running on $TITLE (it holds $LOG)"
            log "start: $TITLE (${ARGS[*]}), steps $(( FROM > 4 ? FROM : 4 ))-$TO$([ "$FORCE" = 1 ] && echo ', --force'), for the call on ${old##*/} with runs left out (see $old/combine_run_analysis.log)"
        fi
    fi
fi

# ---- steps 4-8: all the runs together, when the results are missing or older than their inputs
if [ -n "$ADD" ] && [ "$TO" -ge 4 ] && [ "$CHANGED" = 1 ]; then   # --add: these runs are now the folder's runs
    printf '%s\n' "${LIST[@]}" > "$COMB/runs.txt.tmp" && mv -f -- "$COMB/runs.txt.tmp" "$COMB/runs.txt" ||
        die "cannot write $COMB/runs.txt"
    log "runs.txt: ${#LIST[@]} runs (was $MEMBERS); joined: ${NEW[*]:-none}; left: ${DROPPED[*]:-none}"
fi
export DAQYY_COMBINED=$COMB     # the Python steps write there (muon_common.combined_out), whatever its name
GO=4; [ "$FROM" -gt 4 ] && GO=$FROM
PB_SLOT=1 PB_RDONE=0 PB_RTOTAL=${CTOT:-0}
for s in 4 5 6 7 8; do
    in_range "$s" || continue
    GO=$s
    st=$(combined_state "$s")
    if [ "$st" = done ] && [ "$FORCE" = 0 ]; then
        PB_RDONE=$(( PB_RDONE + E[s] )); pb_done "${E[$s]}"
        DID[all,$s]="kept (up to date)"; echo; echo "==== step $s ${SHORT[$s]}: up to date, kept"; continue
    fi
    if [ "$s" -eq 5 ]; then                 # reads every run's raw data and keeps their LYSO records in memory
        for i in "${!RUNS[@]}"; do
            rs=$(raw_state "${RUNS[$i]}")
            [ "$rs" = ready ] || die "step 5 reads the raw data, but ${NAMES[$i]} is not ready ($rs): wait for the DAQ, or leave step 5 out (--from 6)"
        done
        need=$(step5_gib)
        read -r tot avail <<<"$(awk '/^MemTotal/{t=$2} /^MemAvailable/{a=$2} END{printf "%.1f %.1f", t/1048576, a/1048576}' /proc/meminfo)"
        if awk -v t="$tot" -v a="$avail" -v n="$need" 'BEGIN { exit !((t - a + n) / t >= 0.85) }'; then
            log "step 5 not started: needs ~$need GiB, $avail of $tot GiB available"
            echo "STOP before step 5: it needs ~$need GiB of memory for the LYSO records, which would bring the memory" >&2
            echo "in use to 85 % or more ($avail of $tot GiB available now). The 5 biggest memory users:" >&2
            ps -eo user,pid,rss,etime,comm --sort=-rss | head -n 6 >&2
            echo "Go on later, with fewer runs, or without step 5: $(again 6)" >&2
            exit 3
        fi
        echo; echo "(step 5 needs ~$need GiB of memory: the LYSO records of the biggest file, or of all runs without an ID map; $avail GiB available)"
        frz=$(frozen_of)
        if [ -n "$frz" ] && [ ! -f "$frz" ]; then          # the setup's first combination: freeze its energy range
            log "step 5: no frozen energy range for the setup yet: pqrs_area.py --freeze with these runs -> $frz"
            echo; echo "==== the setup's LYSO energy range is not frozen yet: freezing it with these runs ($frz)"
            "$PY" "$DAQ/scripts/pqrs_area.py" "${ARGS[@]}" --freeze ||
                log "step 5: pqrs_area.py --freeze failed: step 5 takes the range of these runs instead"
        fi
    fi
    case $st in done) why="--force" ;; missing) why="new" ;; unfinished) why="last one unfinished" ;; runs) why="runs changed" ;; *) why="inputs newer" ;; esac
    log "step $s: ${SHORT[$s]} $why ($st)"
    cmd_of "$s"; step "$s" "all runs" "$COMB"
    DID[all,$s]="${DID[all,$s]} ($why)"
done

# ---- the end: what ran, the main numbers, where to look
pb_end; table
log "done: steps $FROM-$TO in $(hms $(( $(date +%s) - T0 )))"
first_line() { [ -f "$1" ] || return 0; grep -m1 -E -- "$2" "$1" | sed -E 's/^ +//; s/ {2,}/ /g' | cut -c1-150; }
last_word() { [ -f "$1" ] || return 0; grep -m1 -- "$2" "$1" | awk '{ print $NF }'; }
if [ "$TO" -ge 5 ]; then
    echo
    echo "Main numbers ($TITLE):"
    for s in 5 6 7 8; do
        in_range "$s" || continue
        f=$COMB/${SUMMARY[$s]}
        case $s in
            5) printf '  %-15s %s\n' "LYSO all runs" "$(first_line "$f" '^All [0-9]+ runs:')"
               printf '  %-15s %s\n' "" "$(first_line "$f" 'peak \(energy_peak')" ;;
            6) printf '  %-15s %s\n' "L2 muonic" "$(first_line "$f" 'offset t_LYSO|no LYSO events|no clear peak')" ;;
            7) printf '  %-15s stop candidates %s, with a prompt LYSO event %s, with all four corners %s\n' "L3" \
                   "$(last_word "$f" '(into): candidates')" "$(last_word "$f" 'with a prompt LYSO event')" "$(last_word "$f" 'all four corners')" ;;
            8) printf '  %-15s %s\n' "L2 muons" "$(first_line "$f" 'measured / expected')" ;;
        esac
    done
fi
if [ "$TO" -ge 4 ]; then
    echo "Start with:"
    for s in 4 5 6 7 8; do
        in_range "$s" && [ -f "$COMB/${SUMMARY[$s]}" ] && printf '  %d %-15s %s\n' "$s" "${SHORT[$s]}" "$COMB/${SUMMARY[$s]}"
    done
fi
notes
echo "Log: $LOG"
if [ ${#FAILED[@]} -gt 0 ]; then
    log "done with $(printf '%s\n' "${!FAILED[@]}" | sort | tr '\n' ' ')left out"
    if [ -n "$ADD" ]; then              # --add: not among the folder's runs; added once they are redone
        a=(); for i in "${!ALL_NAMES[@]}"; do [ -n "${FAILED[${ALL_NAMES[$i]}]:-}" ] && a+=("${ALL_RUNS[$i]}"); done
        echo "WARNING: ${#FAILED[@]} run(s) left out (LEFT OUT lines above), so not in the folder's runs. Redo them, then add them:" >&2
        { printf 'sh %q' "$SELF"; printf ' %q' "${a[@]}" --add "$COMB"; echo; } >&2
    else
        echo "WARNING: ${#FAILED[@]} run(s) left out (LEFT OUT lines above). Redo them, then this again for all the runs:" >&2
        again "$FROM" >&2
    fi
    exit 4
fi
