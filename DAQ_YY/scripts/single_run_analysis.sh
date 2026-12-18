#!/usr/bin/env bash
# single_run_analysis.sh - one run of the LYSO + TOF setup through every step of the muonic X-ray search, one step
# after the other. Every step gets the run folder (times for run 109, 30 min, thresholds 600 ADC; ~8 min in all):
#   0  direct pass     scripts/direct_run.py <run>             only a run with .dat files and no ROOT files (below)
#   1  L0              L0/run_l0.py <run> --keep-work          pulses, times, events                     ~2 min
#   2  L1              L1/run_l1.py <run>                      calibration, physical hits                 ~2 min
#   3  LYSO            scripts/pqrs_area.py <run>              P, Q, R, S charges, flood map, crystals    ~1 min
#   4  L2 muonic       L2/muonic/muonic_select.py <run>        stops in the Al block, LYSO match          <1 min
#   5  L3 muonic_xray  L3/muonic_xray/muonic_xray.py <run>     LYSO spectrum of the stop candidates       seconds
#   6  L2 muons        L2/muons/run_muons.py <run> --to 3      tracks, angles, 1/beta, event pages        ~2 min
#
# Usage:
#   sh single_run_analysis.sh /data/data/jiancheng/DAQ_yy_data/raw/run00110                 # steps 1-6
#   sh single_run_analysis.sh /data/data/jiancheng/DAQ_yy_data/raw/run00109 --from 3 --to 5  # steps 3-5 only
#   sh single_run_analysis.sh <run> --to 5         # without L2 muons
#   sh single_run_analysis.sh <run> --dry-run      # show the commands, start nothing
# <run>: the run folder (raw/runNNNNN) or anything inside it (its .root or .dat file, its L1/ folder, ...).
#
# The first step that fails stops the script; it prints the command that goes on from there (--from N). Before each
# step the memory is checked: at 85 % or more in use the script stops. While the run is still being recorded, or
# converted to ROOT by the DAQ (a .part file in root/), the script waits for it (at most 1 h; Ctrl-C stops).
# A run with only .dat files (the DAQ converts to ROOT only when asked, since Web9694DAQ 1.0.34) gets step 0 first:
# scripts/direct_run.py puts its TOF channels into root/, runs L0, the LYSO analysis from the .dat files and the Lu-176
# histograms, then reduces the run as reduce_run.py does (a checked .dat is deleted once older than 3 days; younger
# ones by scripts/purge_dat.py later); it makes steps 1
# and 3 (a direct pass that stopped goes on at the next call). A run to keep whole (a source run, ...): first
# python3 scripts/direct_run.py <run> --full (every channel converted, the .dat kept), or the DAQ's conversion on.
# One line per step start and end goes to single_run_analysis.log in the run folder; each step's results and
# summary are in its own folder (L0/, L1/, LYSO/pqrs/, L2/muonic/, L3/muonic_xray/, L2/muons/).
# Plots the code no longer makes (2026-12-11, see RETIRED) are removed before the step that made them, so a run
# done again holds only what the current code makes.
# Python: /usr/bin/python3 (or $PYTHON), one thread per step.
# On a terminal, two bars stay at its bottom (scripts/progress_bars.sh): the step in progress and the whole run (step
# 0 counts its files; the other steps compare their time with their usual time in the runs' logs). DAQYY_NO_BARS=1: none.

[ -n "${BASH_VERSION:-}" ] || exec bash "$0" "$@"          # started with sh (dash): go on in bash
set -u

SELF=$(realpath -- "${BASH_SOURCE[0]}")
DAQ=$(dirname -- "$(dirname -- "$SELF")")                   # .../DAQ_YY
PY=${PYTHON:-/usr/bin/python3}
SHORT=("direct pass" "L0" "L1" "LYSO" "L2 muonic" "L3 muonic_xray" "L2 muons")
WHAT=("from the .dat files: TOF channels into root/, L0, LYSO, Lu-176 histograms, reduction (.dat kept 3 days)"
      "pulses, times, events (~2 min)" "calibration, physical hits (~2 min)"
      "P, Q, R, S charges, flood map, crystals (~1 min)" "stops in the Al block, LYSO match (<1 min)"
      "LYSO spectrum of the stop candidates (seconds)" "tracks, angles, 1/beta, event pages (~2 min)")
SUMMARY=("" L0/l0_summary.txt L1/l1_summary.txt LYSO/pqrs/summary.txt L2/muonic/muonic_summary.txt
         L3/muonic_xray/muonic_xray_summary.txt L2/muons/muons_summary.txt)
USUAL=(1800 150 160 120 60 20 150)      # a step's time (s) for the bars when the runs' logs have none yet
. "$(dirname -- "$SELF")/progress_bars.sh"

# plots no longer made (2026-12-11), per step: removed from the run's results before that step runs
RETIRED=("" "L0/plots/event_quality.png" "L1/plots/hitmap_*.png L1/plots/position_P*.png L1/plots/tdiff_vs_ratio_P*.png" "" "" "" "L2/muons/plots/track_tdiff.png L2/muons/plots/tracks_3d.gif")

die() { echo "ERROR: $*" >&2; exit 1; }
usage() { awk 'NR > 1 && /^#/ { sub(/^# ?/, ""); print; next } NR > 1 { exit }' "$SELF"; }
hms() { printf '%d:%02d' $(( $1 / 60 )) $(( $1 % 60 )); }

cmd_of() {                                                  # CMD = the command of step $1
    case $1 in
        0) CMD=(env DAQYY_RUN_LOCKED=1 "$PY" "$DAQ/scripts/direct_run.py" "$RUN") ;;   # this script holds the lock
        1) CMD=("$PY" "$DAQ/L0/run_l0.py" "$RUN" --keep-work) ;;
        2) CMD=("$PY" "$DAQ/L1/run_l1.py" "$RUN") ;;
        3) CMD=("$PY" "$DAQ/scripts/pqrs_area.py" "$RUN") ;;
        4) CMD=("$PY" "$DAQ/L2/muonic/muonic_select.py" "$RUN") ;;
        5) CMD=("$PY" "$DAQ/L3/muonic_xray/muonic_xray.py" "$RUN") ;;
        6) CMD=("$PY" "$DAQ/L2/muons/run_muons.py" "$RUN" --to 3) ;;
    esac
}

# ---- options
RUN_IN="" FROM=1 TO=6 DRY=0
while [ $# -gt 0 ]; do
    case $1 in
        -h|--help) usage; exit 0 ;;
        --from|--to)
            [ $# -ge 2 ] || die "$1 needs a step number (1-6)"
            [[ $2 =~ ^[1-6]$ ]] || die "$1 $2: the steps are 1-6 (see --help)"
            if [ "$1" = --from ]; then FROM=$2; else TO=$2; fi
            shift 2 ;;
        --dry-run) DRY=1; shift ;;
        -*) die "unknown option $1 (see --help)" ;;
        *) [ -z "$RUN_IN" ] || die "one run per call (got $RUN_IN and $1)"
           RUN_IN=$1; shift ;;
    esac
done
[ -n "$RUN_IN" ] || { usage; echo; die "give the run folder, e.g. /data/data/jiancheng/DAQ_yy_data/raw/run00110"; }
[ "$FROM" -le "$TO" ] || die "--from $FROM comes after --to $TO"

# ---- the run folder (runNNNNN with root/ or dat/ inside), from anything inside it
[ -e "$RUN_IN" ] || die "no such file or folder: $RUN_IN"
p=$(realpath -- "$RUN_IN"); [ -d "$p" ] || p=$(dirname -- "$p")
RUN=""
while :; do
    b=$(basename -- "$p")
    if [[ $b =~ ^(run[0-9]+.*)_analysis$ ]]; then          # the results folder beside a read-only run folder
        b=${BASH_REMATCH[1]}; p=$(dirname -- "$p")/$b
    fi
    if [[ $b =~ ^run[0-9]+ ]] && { [ -d "$p/root" ] || [ -d "$p/dat" ]; }; then RUN=$p; break; fi
    [ "$p" = / ] && break
    p=$(dirname -- "$p")
done
[ -n "$RUN" ] || die "$RUN_IN is not a run folder (runNNNNN with root/ or dat/ inside), nor inside one"
NAME=$(basename -- "$RUN")

# ---- the raw data (steps 1 and 3 read it): every non-empty .dat needs its .root
raw_state() {        # ready | empty | converting N | recording N | missing N | dat N | direct  (N: .dat without .root)
    local dat n=0 full=0 recent=0
    if [ -f "$RUN/direct_run.json" ] && ! grep -q '"state": "done"' "$RUN/direct_run.json" &&
       ! grep -qs '"state": "done"' "$RUN/reduction.json"; then echo direct; return; fi   # root/: TOF channels only
    for dat in "$RUN"/dat/*.dat; do
        [ -s "$dat" ] || continue
        full=$((full + 1))
        if [ ! -s "$RUN/root/$(basename -- "${dat%.dat}").root" ]; then
            n=$((n + 1))
            [ -n "$(find "$dat" -mmin -2 2>/dev/null)" ] && recent=1
        fi
    done
    if [ "$full" -eq 0 ] && ! compgen -G "$RUN/root/*.root" >/dev/null; then echo empty
    elif [ "$n" -eq 0 ]; then echo ready
    elif compgen -G "$RUN/root/.*.part" >/dev/null; then echo "converting $n"
    elif [ "$recent" -eq 1 ]; then echo "recording $n"
    elif [ "$n" -eq "$full" ] && ! compgen -G "$RUN/root/*.root" >/dev/null; then echo "dat $n"   # step 0 makes it
    else echo "missing $n"; fi
}
steps() {                        # the steps to run: step 0 (direct pass) first and then not 1 and 3, which it makes
    local s; [ "$DIRECT" = 1 ] && echo 0    # (a reduced run: not 1 and 3 either, they were made from the full data)
    for s in $(seq "$FROM" "$TO"); do [ "$DIRECT$REDUCED" != 00 ] && { [ "$s" = 1 ] || [ "$s" = 3 ]; } || echo "$s"; done
}
from_of() { if [ "${1:-0}" -eq 0 ]; then echo "$FROM"; else echo "$1"; fi; }   # go on from: step 0 -> --from FROM
state="not needed (steps $FROM-$TO do not read it)"
if [ "$FROM" -eq 1 ] || { [ "$FROM" -le 3 ] && [ "$TO" -ge 3 ]; }; then state=$(raw_state); fi   # step 1 or 3
case $state in
    empty) die "$NAME has no data (no ROOT file, empty .dat): nothing to analyse" ;;
    missing*) die "$NAME: ${state#missing } .dat file(s) without a ROOT file, and none is being recorded or converted (a DAQ conversion that failed or was stopped?). Convert those as raw2root_new does (the .dat files stay): $PY $DAQ/scripts/direct_run.py $RUN --full; then run this again" ;;
esac
DIRECT=0; [[ $state == dat* || $state == direct ]] && DIRECT=1   # .dat files only (or a direct pass that stopped)
REDUCED=0; [ "$DIRECT" = 0 ] && [ -f "$RUN/reduction.json" ] && REDUCED=1   # L0 and LYSO refuse reduced raw data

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

if [ "$DRY" = 1 ]; then
    echo "Run      : $NAME  ($RUN)"
    echo "Raw data : $state"
    echo "Steps $FROM-$TO, dry run (nothing is started):"
    for s in $(steps); do
        cmd_of "$s"; printf '  %d %-15s ' "$s" "${SHORT[$s]}"; printf '%q ' "${CMD[@]}"; echo
    done
    [ "$DIRECT" = 0 ] || echo "  (steps 1 and 3: made by step 0, which also reduces the run; its .dat files go after 3 days)"
    [ "$REDUCED" = 0 ] || echo "  (steps 1 and 3: kept; the run is reduced, and their results were made from the full data)"
    [[ $state != recording* ]] || echo "  (waits for the recording first; if the DAQ does not convert the run to ROOT, step 0 makes steps 1 and 3)"
    exit 0
fi

# ---- log (one line per step) and lock (one copy of this script per run at a time)
if [ -w "$RUN" ]; then LOGDIR=$RUN; else
    LOGDIR=${RUN}_analysis; mkdir -p -- "$LOGDIR" 2>/dev/null || die "cannot write in $RUN, nor make $LOGDIR"
fi
LOG=$LOGDIR/single_run_analysis.log
exec 9>>"$LOG" || die "cannot write $LOG"
[ -O "$LOG" ] && chmod g+w -- "$LOG" 2>/dev/null     # (664: the group's other account can take the lock too)
flock -n 9 || die "another analysis works on $NAME now (single_run_analysis.sh, combine_run_analysis.sh, direct_run.py, reduce_run.py, purge_dat.py or remove_full_root.py holds $LOG): try again when it is done"
log() { printf '%s %s %s\n' "$(date '+%F %T')" "$NAME" "$*" >&9; }
mem() { awk '/^MemTotal/{t=$2} /^MemAvailable/{a=$2} /^SwapTotal/{s=$2} /^SwapFree/{f=$2}
             END{u = int(100*(t-a)/t); printf "%d mem_used=%d%% avail=%.1fGiB swap_used=%dMiB", u, u, a/1048576, (s-f)/1024}' /proc/meminfo; }

T0=$(date +%s)
echo "single_run_analysis.sh  ·  $(date '+%F %T')"
echo "Run      : $NAME  ($RUN)"
echo "Steps    : $FROM-$TO  (1 L0, 2 L1, 3 LYSO, 4 L2 muonic, 5 L3 muonic_xray, 6 L2 muons)"
echo "Raw data : $state"
echo "Python   : $PY;  code in $DAQ"
echo "Log      : $LOG"
log "start: steps $FROM-$TO, code in $DAQ"

CUR=""
trap 'echo; log "interrupted${CUR:+ during step $CUR}";
      echo "Interrupted${CUR:+ during step $CUR}. Go on with: sh $SELF $RUN --from $(from_of "$CUR") --to $TO" >&2; exit 130' INT TERM

# ---- wait while the DAQ still records the run or converts it to ROOT
if [[ $state == converting* || $state == recording* ]]; then
    waited=0
    while [[ $state == converting* || $state == recording* ]]; do
        if [ $((waited % 300)) -eq 0 ]; then
            [[ $state == recording* ]] && what="still being recorded" || what="being converted to ROOT by the DAQ"
            echo "Waiting: $NAME is $what (${state#* } .dat without its .root; $(hms $waited) so far, at most 1 h; Ctrl-C stops)"
        fi
        if [ "$waited" -ge 3600 ]; then log "gave up waiting for the raw data ($state)"; die "waited 1 h for $NAME ($state): see the DAQ page"; fi
        sleep 20; waited=$((waited + 20)); state=$(raw_state)
    done
    [[ $state == ready || $state == dat* ]] || { log "raw data: $state"; die "$NAME: ${state#missing } .dat file(s) without a ROOT file after the wait (a DAQ conversion that failed or was stopped?). Convert those as raw2root_new does (the .dat files stay): $PY $DAQ/scripts/direct_run.py $RUN --full; then run this again"; }
    log "raw data $state after $(hms "$waited") of waiting"
    [[ $state == dat* ]] && DIRECT=1
fi

declare -a STATUS TIME
[ "$REDUCED" = 1 ] && STATUS[1]="kept (reduced)" && STATUS[3]="kept (reduced)"
retire() {                       # removes step $1's retired plots (in the run folder or runNNNNN_analysis)
    local pat b f n=0
    for pat in ${RETIRED[$1]}; do
        for b in "$RUN" "${RUN}_analysis"; do
            for f in $b/$pat; do [ -f "$f" ] && rm -f -- "$f" && n=$((n + 1)); done
        done
    done
    if [ "$n" -gt 0 ]; then echo "(removed $n old plot file(s) that this step no longer makes)"; log "step $1: removed $n retired plot file(s)"; fi
    return 0
}
res() { local b; for b in "$RUN" "${RUN}_analysis"; do [ -e "$b/$1" ] && { echo "$b/$1"; return 0; }; done; return 1; }
table() {
    local s                      # (a global s gave the failure message and its go-on command the last step)
    echo
    echo "==== $NAME: steps $FROM-$TO, $(hms $(( $(date +%s) - T0 ))) ===="
    for s in $([ "$DIRECT" = 0 ] || echo 0) $(seq "$FROM" "$TO"); do
        printf '  %d %-15s %-12s %s\n' "$s" "${SHORT[$s]}" "${STATUS[$s]:-not run}" "${TIME[$s]:-}"
    done
}

# ---- the steps (the bars: each step's usual time from the last runs' logs)
HLOGS=(); while IFS= read -r f; do HLOGS+=("$f"); done < <(ls -1 "$(dirname -- "$RUN")"/run*/single_run_analysis.log 2>/dev/null | tail -n 8)
declare -a E; RTOTAL=0 RDONE=0
for s in $(steps); do E[$s]=$(pb_expect "${USUAL[$s]}" "${SHORT[$s]}" "${HLOGS[@]}"); RTOTAL=$(( RTOTAL + E[s] )); done
pb_begin "$LOGDIR/.progress_bars.$$" 2 full
trap 'pb_end' EXIT
for s in $(steps); do
    cmd_of "$s"
    if [ "$s" -eq 4 ] && ! res LYSO/pqrs/lyso_events.root >/dev/null; then
        log "step 4 not started: no LYSO/pqrs/lyso_events.root"
        die "no LYSO events for $NAME yet (LYSO/pqrs/lyso_events.root): run step 3 first: sh $SELF $RUN --from 3 --to $TO"
    fi
    read -r used memtxt <<<"$(mem)"
    if [ "$used" -ge 85 ]; then
        log "step $s ${SHORT[$s]} not started: $memtxt"
        echo "STOP before step $s: $memtxt (85 % or more in use). The 5 biggest memory users:" >&2
        ps -eo user,pid,rss,etime,comm --sort=-rss | head -n 6 >&2
        echo "Go on when there is room again: sh $SELF $RUN --from $(from_of "$s") --to $TO" >&2
        exit 3
    fi
    echo
    echo "==== step $s of $FROM-$TO: ${SHORT[$s]} - ${WHAT[$s]} ===="
    printf '%q ' "${CMD[@]}"; echo "  ($memtxt)"
    log "step $s ${SHORT[$s]} start ($memtxt)"
    retire "$s"
    CUR=$s; t=$(date +%s)
    pf=""; [ "$PB_ON" = 1 ] && [ "$s" -eq 0 ] && pf=$PB_DIR/step0      # the direct pass reports its files there
    pb_slot 1 "$NAME" "$s" "${SHORT[$s]}" "${E[$s]}" "$RDONE" "$RTOTAL" "${pf:--}"
    (cd "$DAQ" && export DAQYY_PROGRESS_FILE="$pf" && exec "${CMD[@]}") 9>&-
    rc=$?
    CUR=""; TIME[$s]=$(hms $(( $(date +%s) - t )))
    RDONE=$(( RDONE + E[s] ))
    if [ "$rc" -ne 0 ]; then
        STATUS[$s]="FAILED ($rc)"; log "step $s ${SHORT[$s]} FAILED, exit code $rc, after ${TIME[$s]}"
        pb_end; table
        echo "Step $s (${SHORT[$s]}) failed with exit code $rc: its messages are above. When it is fixed, go on with:" >&2
        echo "  sh $SELF $RUN --from $(from_of "$s") --to $TO" >&2
        exit "$rc"
    fi
    STATUS[$s]=ok; log "step $s ${SHORT[$s]} ok, ${TIME[$s]}"
    [ "$s" -eq 0 ] && STATUS[1]="done (step 0)" && STATUS[3]="done (step 0)"
done

# ---- the end: what ran, the main numbers, where to look
pb_end; table
log "done: steps $FROM-$TO in $(hms $(( $(date +%s) - T0 )))"
first_line() { local f; f=$(res "$1") || return 0; grep -m1 -E -- "$2" "$f" | sed -E 's/^ +//; s/ {2,}/ /g' | cut -c1-150; }
last_word() { local f; f=$(res "$1") || return 0; grep -m1 -- "$2" "$f" | awk '{ print $NF }'; }
echo
echo "Main numbers:"
for s in $(seq "$FROM" "$TO"); do
    case $s in
        1) printf '  %-15s %s\n' L0 "$(first_line L0/l0_summary.txt '^Setup')"
           printf '  %-15s %s\n' "" "$(first_line L0/l0_summary.txt '^Run ')" ;;
        3) printf '  %-15s %s\n' LYSO "$(first_line LYSO/pqrs/summary.txt 'complete \(4 x 1')" ;;
        4) printf '  %-15s %s\n' "L2 muonic" "$(first_line L2/muonic/muonic_summary.txt 'offset t_LYSO|no LYSO events|no clear peak')" ;;
        5) f=L3/muonic_xray/muonic_xray_summary.txt
           printf '  %-15s stop candidates %s, with a prompt LYSO event %s, with all four corners %s\n' "L3" \
               "$(last_word $f '(into): candidates')" "$(last_word $f 'with a prompt LYSO event')" "$(last_word $f 'all four corners')" ;;
        6) printf '  %-15s %s\n' "L2 muons" "$(first_line L2/muons/muons_summary.txt 'measured / expected')" ;;
    esac
done
echo "Start with:"
for s in $(seq "$FROM" "$TO"); do
    f=$(res "${SUMMARY[$s]}") && printf '  %d %-15s %s\n' "$s" "${SHORT[$s]}" "$f"
done
echo "Log: $LOG"
