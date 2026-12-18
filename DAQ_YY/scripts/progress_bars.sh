# progress_bars.sh - live progress bars pinned to the bottom of the terminal, for single_run_analysis.sh and
# combine_run_analysis.sh (sourced by them; not a script to run). The steps' own messages and bars scroll above.
#
#   Step 3 LYSO         [██████████░░░░░░░░░░░░░░]  42 %  1:10 of ~2:45
#   Run  run00225       [███████░░░░░░░░░░░░░░░░░]  29 %  2 of 4 steps; 4:30 so far, ~11:00 left
#   All  1 of 8 runs    [███░░░░░░░░░░░░░░░░░░░░░]  12 %  27:30 so far, ~3:20:00 left
#
# How far a step is: the direct pass (step 0) says it itself (scripts/direct_run.py writes "phase k n" to
# $DAQYY_PROGRESS_FILE: files converted, files reduced); any other step by its time so far against its usual time
# (the median of its last 5 times in the runs' logs; below 100 % until it ends). Drawn only on a terminal (not when
# the output goes to a file or cron) and not with DAQYY_NO_BARS=1. A background loop redraws every 2 s; it stops
# with the script (pb_end), or by itself when the script is gone. If a killed script leaves the terminal scrolling
# in its top part only: type reset.
#
# Use: pb_begin <dir> <lines> <layout>   layout "full" (step + run lines per slot) or "compact" (one line a slot)
#      pb_slot <slot> <label> <step no> <step name> <usual s> <run done s> <run total s> <progress file or ->
#      pb_free <slot>; pb_done <seconds> [R]  (a step finished; R: a whole run finished too)
#      pb_all <runs to do> <total s>       (the All line; none without it)
#      pb_expect <default s> <step name> <log files...>   -> usual seconds;   pb_end

PB_ON=0 PB_DIR="" PB_N=0
pb_expect() {                   # median of the last 5 "step N <name> ok, m:ss" lines of the logs (else the default)
    local def=$1 name=$2; shift 2
    [ $# -gt 0 ] || { echo "$def"; return; }
    cat -- "$@" 2>/dev/null | awk -v name="$name" -v d="$def" '
        { i = index($0, " " name " ok, "); if (!i || $0 !~ /step [0-9] /) next
          t = substr($0, i + length(name) + 6); if (split(t, a, ":") != 2) next
          v[++k] = a[1] * 60 + a[2] }
        END { if (!k) { print d; exit }
              m = 0; for (j = (k > 5 ? k - 4 : 1); j <= k; j++) w[++m] = v[j]
              for (x = 2; x <= m; x++) for (y = x; y > 1 && w[y - 1] > w[y]; y--) { z = w[y]; w[y] = w[y - 1]; w[y - 1] = z }
              print w[int((m + 1) / 2)] }'
}
pb_begin() {                    # pb_begin <dir> <lines> <layout>: reserve the bottom lines, start the redraw loop
    PB_ON=0
    [ -t 1 ] && [ "${TERM:-dumb}" != dumb ] && [ -z "${DAQYY_NO_BARS:-}" ] || return 0
    local rows; rows=$(stty size < /dev/tty 2>/dev/null | cut -d' ' -f1)
    [[ $rows =~ ^[0-9]+$ ]] && [ "$rows" -gt $(( $2 + 8 )) ] || return 0
    PB_DIR=$1 PB_N=$2 PB_LAYOUT=$3
    mkdir -p -- "$PB_DIR" 2>/dev/null || return 0
    rm -f -- "${PB_DIR:?}"/slot_* "${PB_DIR:?}"/all "${PB_DIR:?}"/done
    PB_ON=1 PB_T0=$(date +%s)
    printf '\n%.0s' $(seq "$PB_N"); printf '\033[%dA\0337\033[1;%dr\0338' "$PB_N" $(( rows - PB_N ))
    ( pb_loop "$$" "$rows" < /dev/null & echo $! > "$PB_DIR/loop.pid" )
}
pb_end() {                      # stop the loop, clear the lines, give the whole terminal back
    [ "$PB_ON" = 1 ] || return 0
    PB_ON=0
    local pid rows j s=""
    pid=$(cat -- "$PB_DIR/loop.pid" 2>/dev/null) && [ -n "$pid" ] && kill "$pid" 2>/dev/null
    sleep 0.1
    rows=$(stty size < /dev/tty 2>/dev/null | cut -d' ' -f1)
    if [[ $rows =~ ^[0-9]+$ ]]; then
        for j in $(seq "$PB_N"); do s+=$(printf '\033[%d;1H\033[2K' $(( rows - PB_N + j ))); done
        printf '\0337%s\033[r\0338' "$s"
    fi
    rm -rf -- "${PB_DIR:?}"
}
pb_write() { [ "$PB_ON" = 1 ] || return 0; printf '%s\n' "$2" > "$PB_DIR/.$1.tmp" && mv -f -- "$PB_DIR/.$1.tmp" "$PB_DIR/$1"; }
pb_slot() { local k=$1; shift; pb_write "slot_$k" "$(printf '%s\t' "$@" "$(date +%s)")"; }
pb_free() { [ "$PB_ON" = 1 ] && rm -f -- "${PB_DIR:?}/slot_$1"; return 0; }
pb_done() { [ "$PB_ON" = 1 ] && echo "$1 ${2:-}" >> "$PB_DIR/done"; return 0; }
pb_all() { pb_write all "$1 $2"; }

# ---- the redraw loop (a background process; reads the files above)
pb_clock() { local t=$1; if [ "$t" -ge 3600 ]; then printf '%d:%02d:%02d' $(( t / 3600 )) $(( t / 60 % 60 )) $(( t % 60 ))
             else printf '%d:%02d' $(( t / 60 )) $(( t % 60 )); fi; }
pb_bar() {                      # pb_bar <per mille> <width>
    local f=$1 w=$2 n b="" i
    [ "$f" -gt 1000 ] && f=1000; [ "$f" -lt 0 ] && f=0
    n=$(( (f * w + 500) / 1000 ))
    for (( i = 0; i < w; i++ )); do if [ "$i" -lt "$n" ]; then b+=$PB_FULL; else b+=$PB_EMPTY; fi; done
    printf '[%s]' "$b"
}
pb_step() {                     # pb_step <file>: SF (per mille), SLEFT (s), SNOTE, plus the slot's fields
    local now=$1 ph k n e el w0 w1 u
    { IFS=$'\t' read -r S_LABEL S_NO S_NAME S_E S_RDONE S_RTOTAL S_PF S_T0 < "$2"; } 2>/dev/null || return 1
    el=$(( now - S_T0 )); S_EL=$el; SNOTE="" S_REAL=0
    [ "$S_E" -gt 0 ] || S_E=1
    SF=$(( 1000 * el / S_E )); [ "$SF" -gt 990 ] && SF=990
    if [ "$S_PF" != - ] && { read -r ph k n < "$S_PF"; } 2>/dev/null; then
        u=0; case $ph in        # the direct pass: convert 0-50 %, L0 -70, LYSO -85, histograms -88, reduce -100
            wait) SF=0 SNOTE="waits: another run reads its .dat files" ;;
            convert) SF=$(( n > 0 ? 500 * k / n : 0 )) SNOTE="convert, file $k of $n" S_REAL=1 ;;
            L0) w0=500 w1=200 u=360 SNOTE="L0" ;;
            L0+LYSO) w0=500 w1=350 u=300 SNOTE="L0 and LYSO at the same time" ;;    # (direct_run.py 1.5.0)
            LYSO) w0=700 w1=150 u=300 SNOTE="LYSO" ;;
            hist) w0=850 w1=30 u=60 SNOTE="Lu-176 histograms" ;;
            reduce) SF=$(( 880 + (n > 0 ? 120 * k / n : 0) )) SNOTE="reduce, file $k of $n" S_REAL=1 ;;
        esac
        if [ "$u" -gt 0 ]; then
            e=$(( now - $(stat -c %Y -- "$S_PF" 2>/dev/null || echo "$now") ))
            [ "$e" -gt $(( u * 95 / 100 )) ] && e=$(( u * 95 / 100 ))
            SF=$(( w0 + w1 * e / u )) S_REAL=1
        fi
    fi
    if [ "$S_REAL" = 1 ] && [ "$SF" -ge 30 ]; then SLEFT=$(( el * (1000 - SF) / SF ))
    elif [ "$S_REAL" = 1 ]; then SLEFT=$(( S_E * (1000 - SF) / 1000 ))
    else SLEFT=$(( S_E > el ? S_E - el : 0 )); fi
}
pb_loop() {                     # pb_loop <script pid> <rows>
    local parent=$1 rows=$2 cols now s f lines j line rf left done_s done_r all_runs all_e af el t
    trap 'exit 0' TERM
    while kill -0 "$parent" 2>/dev/null; do
        now=$(date +%s)
        read -r t cols < <(stty size < /dev/tty 2>/dev/null)
        if [[ $t =~ ^[0-9]+$ ]] && [ "$t" != "$rows" ] && [ "$t" -gt $(( PB_N + 8 )) ]; then   # resized
            rows=$t; printf '\0337\033[1;%dr\0338' $(( rows - PB_N ))
        fi
        [[ $cols =~ ^[0-9]+$ ]] || cols=100
        lines=() done_s=0 done_r=0 af=0
        if [ -f "$PB_DIR/done" ]; then
            read -r done_s done_r < <(awk '{ s += $1; if ($2 == "R") r++ } END { printf "%d %d\n", s, r }' "$PB_DIR/done" 2>/dev/null)
        fi
        for f in "$PB_DIR"/slot_*; do
            [ -f "$f" ] && pb_step "$now" "$f" || continue
            af=$(( af + SF * S_E / 1000 ))
            rf=$(( S_RTOTAL > 0 ? (1000 * S_RDONE + SF * S_E) / S_RTOTAL : SF ))
            left=$(( SLEFT + (S_RTOTAL > S_RDONE + S_E ? S_RTOTAL - S_RDONE - S_E : 0) ))
            if [ "$PB_LAYOUT" = full ]; then
                lines+=("$(printf 'Step %-15s %s %3d %%  %s' "$S_NO ${S_NAME:0:13}" "$(pb_bar "$SF" 24)" $(( SF / 10 )) \
                    "$(pb_clock "$S_EL")$([ "$S_REAL" = 1 ] && echo ", ~$(pb_clock "$SLEFT") left" || echo " of ~$(pb_clock "$S_E")")${SNOTE:+  ($SNOTE)}")")
                lines+=("$(printf 'Run  %-15s %s %3d %%  ~%s left' "${S_LABEL:0:15}" "$(pb_bar "$rf" 24)" $(( rf / 10 )) "$(pb_clock "$left")")")
            else
                lines+=("$(printf '%-9s %-17s %s %3d %%  run %s %3d %%  ~%s left%s' "${S_LABEL:0:9}" "$S_NO ${S_NAME:0:15}" \
                    "$(pb_bar "$SF" 12)" $(( SF / 10 )) "$(pb_bar "$rf" 12)" $(( rf / 10 )) "$(pb_clock "$left")" "${SNOTE:+  ($SNOTE)}")")
            fi
        done
        if { read -r all_runs all_e < "$PB_DIR/all"; } 2>/dev/null && [ "${all_e:-0}" -gt 0 ]; then
            f=$(( 1000 * (done_s + af) / all_e )); [ "$f" -gt 999 ] && f=999
            el=$(( now - PB_T0 ))
            if [ "$f" -ge 20 ]; then left="~$(pb_clock $(( el * (1000 - f) / f ))) left"; else left="~$(pb_clock $(( all_e - done_s - af ))) left (serial)"; fi
            lines+=("$(printf 'All  %-15s %s %3d %%  %s so far, %s' "$done_r of $all_runs runs" "$(pb_bar "$f" 24)" $(( f / 10 )) "$(pb_clock "$el")" "$left")")
        fi
        s=""
        for (( j = 0; j < PB_N; j++ )); do
            line=${lines[$j]:-}
            s+=$(printf '\033[%d;1H\033[2K%s' $(( rows - PB_N + 1 + j )) "${line:0:$(( cols - 1 ))}")
        done
        printf '\0337%s\0338' "$s"
        sleep 2
    done
    printf '\0337\033[r\0338'           # the script is gone (killed): the whole terminal scrolls again
}
if [ "$(locale charmap 2>/dev/null)" = UTF-8 ]; then PB_FULL='█' PB_EMPTY='░'; else PB_FULL='#' PB_EMPTY='-'; fi
