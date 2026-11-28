#!/bin/sh
# Slow cosmic muons through the top and middle TOF (2026-11-28), for the comparison with the measured time of flight
# of the paddle data (SJTU_TOFmeter/DAQ_YY/slow_muons): sea-level cosmic muons (EXPACS or Guan spectrum) through the
# setup as built in the lab (the default geometry: 10 cm lead roof and lead walls, frame, the TOF stations; no Si/YSO
# stack, no target), under CONCRETE_CM of concrete standing for the building's floors, placed just above the lead
# roof (the order of the absorbers hardly matters for the muons' energy loss; the plane can stay small).
# Several TOFmeter processes at the same time, one thread each, at most 90% of the physical cores. Run it in the
# build directory:
#   sh scripts/slow_muon_tof.sh MODEL CONCRETE_CM [jobs=10] [muons per job=1000000] [first job=1] [folder]
#     MODEL: expacs or guan; folder: default output/slow_muon_tof/<model>_c<cm>
# Writes output/slow_muon_tof/<model>_c<cm>/slow_<k>.root: only events with energy in a top and in a middle bar
# (/EventFilter 4); the run tree's live_time is the exposure of each job. Job macros and logs in .../log/, and
# job<k>.done once a job ran to its end; jobs with a .done are skipped. Refuses to start at 85% memory use or more.
# Source plane: just above the concrete (or the lead roof), zenith < THETA_MAX (environment, default 45 deg: the
# comparison takes tracks below 35 deg; the two layers 30 cm apart see up to ~62 deg), half-size 20 cm + (height
# above the middle TOF) x tan THETA_MAX.
model=${1:-}
concrete=${2:-}
jobs=${3:-10}
muons=${4:-1000000}
first=${5:-1}
dir=${6:-}
case "$model" in
  expacs) m=1 ;;
  guan) m=2 ;;
  *) echo "usage: sh scripts/slow_muon_tof.sh expacs|guan CONCRETE_CM [jobs] [muons per job] [first job] [folder]" >&2; exit 1 ;;
esac
for v in "$concrete" "$jobs" "$muons" "$first"; do
  case "$v" in
    ''|*[!0-9]*) echo "CONCRETE_CM, jobs, muons and first job take whole numbers" >&2; exit 1 ;;
  esac
done
limit=$(( $(lscpu -p=Core,Socket | grep -v '^#' | sort -u | wc -l) * 9 / 10 ))
if [ "$jobs" -lt 1 ] || [ "$jobs" -gt "$limit" ]; then
  echo "jobs must be 1 to $limit (90% of the physical cores)" >&2
  exit 1
fi
if [ ! -x ./TOFmeter ]; then
  echo "Run this in the build directory (./TOFmeter is missing)" >&2
  exit 1
fi
used=$(awk '/^MemTotal/{t=$2} /^MemAvailable/{a=$2} END{printf "%d", 100*(t-a)/t}' /proc/meminfo)
if [ "$used" -ge 85 ]; then
  echo "memory: $used% in use, not starting (85% or more)" >&2
  exit 1
fi
# geometry (cm): the lead roof's top at 101, the middle TOF at 40.1
roof=101
bottom=$roof
[ "$concrete" -gt 0 ] && bottom=$(awk -v r=$roof 'BEGIN{print r + 0.5}')
plane=$(awk -v b=$bottom -v t=$concrete 'BEGIN{print b + t + 1}')
theta=${THETA_MAX:-45}
half=$(awk -v p=$plane -v t=$theta 'BEGIN{h = 20 + (p - 40) * sin(t / 57.29578) / cos(t / 57.29578); print 5 * int(h / 5 + 1)}')
side=$(awk -v h=$half 'BEGIN{print 2 * h + 10}')
world=$(awk -v s=$side 'BEGIN{print (s + 20 > 600) ? s + 20 : 600}')
[ -n "$dir" ] || dir=output/slow_muon_tof/${model}_c$concrete
log=$dir/log
mkdir -p "$log"
start=$(date +%s)
last=$((first + jobs - 1))
pids=""
for k in $(seq "$first" "$last"); do
  job=$log/job$k
  if [ -e "$job.done" ]; then
    echo "job $k is done already ($job.done)"
    continue
  fi
  {
    echo "/control/verbose 2"
    echo "/tof/det/worldSize $world $world 400 cm"
    echo "/tof/det/stack false"
    echo "/tof/target/enable false"
    echo "/tof/blocks/clear"
    if [ "$concrete" -gt 0 ]; then
      echo "/tof/blocks/add Floors G4_CONCRETE 0 0 $(awk -v b=$bottom -v t=$concrete 'BEGIN{print b + t / 2}') $side $side $concrete cm"
    fi
    echo "/update"
    echo "/OutputFormat 1"
    echo "/EventFilter 4"
    echo "/OutputDirectory $dir"
    echo "/OutputFile slow_$k"
    echo "/gun/seed $((m * 1000000 + concrete * 1000 + k))"
    echo "/GeneralParticleSource 2"
    echo "/tof/cosmic/model $model"
    if [ "$model" = expacs ]; then
      echo "/tof/cosmic/species mu+ mu-"
      echo "/tof/cosmic/angular all 2 mu+ guan mu- guan"
    else
      echo "/tof/cosmic/charge both"
    fi
    echo "/tof/cosmic/planeCenter 0 0 $plane cm"
    echo "/tof/cosmic/halfX $half cm"
    echo "/tof/cosmic/halfY $half cm"
    echo "/tof/cosmic/thetaMax $theta deg"
    echo "/tof/cosmic/energyMin 0 GeV"
    echo "/tof/cosmic/energyMax 1000 GeV"
    echo "/run/verbose 1"                 # the log then ends with "Number of events processed : <muons>"
    echo "/run/beamOn $muons"
  } > "$job.mac"
  (
    OMP_NUM_THREADS=1 ./TOFmeter "$job.mac" > "$job.log" 2>&1
    status=$?
    if [ "$status" -eq 0 ] && grep -q "Number of events processed : $muons\$" "$job.log" && [ -s "$dir/slow_$k.root" ]; then
      touch "$job.done"
      exit 0
    fi
    echo "job $k FAILED (TOFmeter's exit status $status): see $job.log" >&2
    exit 1
  ) &
  pids="$pids $!"
done
echo "$(date '+%F %T')  started jobs $first-$last: $muons $model muons each under $concrete cm of concrete (plane z $plane cm, half $half cm, zenith < $theta deg) -> $dir"
status=0
for p in $pids; do
  wait "$p" || status=1
done
echo "$(date '+%F %T')  finished after $(( $(date +%s) - start )) s: $(ls "$log"/job*.done 2>/dev/null | wc -l) jobs done in $log"
exit $status
