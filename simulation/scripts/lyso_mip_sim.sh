#!/bin/sh
# Cosmic muons through the lab setup of 2026-12-10 for the LYSO panel's muon (MIP) reference (2026-12-14): the energy
# that straight through-going muons leave in the panel. DAQ_YY's L3 muonic_xray sets the measured muon peak to it,
# with 0, for a preliminary keV scale; DAQ_YY/L3/muonic_xray/lyso_mip_sim.py analyses the files and writes the
# reference, DAQ_YY/setups/simulation/<setup>_lyso_mip.toml.
# Geometry: macro/geom_al_block_lyso.mac (DAQ_YY setup three_layer_2026-12-10: the 20 x 20 x 4 cm Al block under the
# middle TOF and the 20 x 20 pixel LYSO panel, 3 mm crystals, 2 cm below it) in the default lab geometry (10 cm lead
# roof and walls, frame, the three TOF stations); no concrete (the simulations' default since 2026-12-11) and no
# Lu-176 (pure muon deposits). Source: sea-level cosmic mu+ and mu- (EXPACS spectrum, Guan zenith shape) from a plane
# just above the lead roof, zenith < THETA_MAX (environment, default 45 deg; the top-LYSO-bottom tracks stay below
# ~40 deg). Several TOFmeter processes at the same time, one thread each, at most 90% of the physical cores. Run it
# in the build directory:
#   sh scripts/lyso_mip_sim.sh [jobs=7] [muons per job=920000] [first job=1] [folder]
#     folder: default output/lyso_mip/three_layer_2026-12-10
# Writes <folder>/mip_<k>.root: only events with energy in the LYSO panel and a middle-TOF hit (/EventFilter 8); the
# run tree's live_time is each job's exposure (0.114 h per 1.2 x 10^5 muons, ~1.4 ms a muon: 7 x 920 000 muons = 6.1 h
# of exposure in ~21 min; the reference of 2026-12-14 used 7 x 330 000 = 2.2 h, 8 min).
# Job macros and logs in <folder>/log/, job<k>.done once a job ran to its end; jobs with a .done are skipped.
# Refuses to start at 85% memory use or more.
jobs=${1:-7}
muons=${2:-920000}
first=${3:-1}
dir=${4:-output/lyso_mip/three_layer_2026-12-10}
for v in "$jobs" "$muons" "$first"; do
  case "$v" in
    ''|*[!0-9]*) echo "usage: sh scripts/lyso_mip_sim.sh [jobs] [muons per job] [first job] [folder] (whole numbers)" >&2; exit 1 ;;
  esac
done
limit=$(( $(lscpu -p=Core,Socket | grep -v '^#' | sort -u | wc -l) * 9 / 10 ))
if [ "$jobs" -lt 1 ] || [ "$jobs" -gt "$limit" ]; then
  echo "jobs must be 1 to $limit (90% of the physical cores)" >&2
  exit 1
fi
if [ ! -x ./TOFmeter ] || [ ! -f macro/geom_al_block_lyso.mac ]; then
  echo "Run this in the build directory (./TOFmeter or macro/geom_al_block_lyso.mac is missing)" >&2
  exit 1
fi
used=$(awk '/^MemTotal/{t=$2} /^MemAvailable/{a=$2} END{printf "%d", 100*(t-a)/t}' /proc/meminfo)
if [ "$used" -ge 85 ]; then
  echo "memory: $used% in use, not starting (85% or more)" >&2
  exit 1
fi
# geometry (cm): the lead roof's top at 101, the middle TOF at 40.1; the plane 1 cm above the roof, its half-size
# 20 cm + (height above the middle TOF) x tan THETA_MAX, as scripts/slow_muon_tof.sh without concrete
plane=102
theta=${THETA_MAX:-45}
half=$(awk -v p=$plane -v t=$theta 'BEGIN{h = 20 + (p - 40) * sin(t / 57.29578) / cos(t / 57.29578); print 5 * int(h / 5 + 1)}')
world=$(awk -v h=$half 'BEGIN{s = 2 * h + 10; print (s + 20 > 600) ? s + 20 : 600}')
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
    echo "/tof/blocks/clear"
    echo "/control/execute macro/geom_al_block_lyso.mac"     # the Al block and the LYSO panel; ends with /update
    echo "/OutputFormat 1"
    echo "/EventFilter 8"
    echo "/OutputDirectory $dir"
    echo "/OutputFile mip_$k"
    echo "/gun/seed $((12100000 + k))"
    echo "/GeneralParticleSource 2"
    echo "/tof/cosmic/model expacs"
    echo "/tof/cosmic/species mu+ mu-"
    echo "/tof/cosmic/angular all 2 mu+ guan mu- guan"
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
    if [ "$status" -eq 0 ] && grep -q "Number of events processed : $muons\$" "$job.log" && [ -s "$dir/mip_$k.root" ]; then
      touch "$job.done"
      exit 0
    fi
    echo "job $k FAILED (TOFmeter's exit status $status): see $job.log" >&2
    exit 1
  ) &
  pids="$pids $!"
done
echo "$(date '+%F %T')  started jobs $first-$last: $muons EXPACS muons each (plane z $plane cm, half $half cm, zenith < $theta deg) -> $dir"
status=0
for p in $pids; do
  wait "$p" || status=1
done
echo "$(date '+%F %T')  finished after $(( $(date +%s) - start )) s: $(ls "$log"/job*.done 2>/dev/null | wc -l) jobs done in $log"
exit $status
