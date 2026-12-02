#!/bin/sh
# What the 11 x 11 pixel CZT under the middle TOF would measure (2026-12-01, the user: top TOF + middle TOF + a
# 22 x 22 x 10 mm CZT of 11 x 11 pixels, 1 cm under the Al panel that holds the middle TOF; can it see the muonic X-rays
# of the aluminium?). Local TOFmeter jobs, one thread each, at most --jobs (10: 90% of the 12 physical cores) at a time,
# in four bands:
#   cosmic  sea-level cosmic muons (EXPACS, mu+ and mu-) through the setup as built (TOFmeter's default geometry: 10 cm
#           lead roof and walls, frame, Al plates, TOF stations; no Si/YSO stack, no target) under 60 cm of concrete for
#           the floors above, zenith < 45 deg, as scripts/slow_muon_tof.sh; /EventFilter 9 keeps the events with energy
#           in the CZT, with a top and a middle TOF hit, or whose muon stopped in an Al plate; live_time in the run tree
#   stops   mu- at rest in Al2 (the 3 mm plate under the middle TOF, z 37.5-37.8 cm), uniform within +-15 cm of the CZT:
#           the CZT's entries per mu- stop (muonic X-rays, capture products, decay electrons); the cosmic band gives how
#           many stop there per day (analysis/czt_al_xray.C)
#   floor   the natural decays of a 30 cm concrete floor (U-238, Th-232, K-40, U-235, each chain in secular
#           equilibrium) in its inner region, x and y within +-55 cm (97% of the floor's entries in the steel study's
#           room background), as macro/room_decay.mac
#   radon   Rn-222 with its short-lived daughters in the air inside the lead castle
# The CZT: 11 x 11 pixels of 2.0 mm (the 22 mm crystal; the pads are 1.975 mm) side by side, 10 mm of Cd0.9Zn0.1Te,
# centred at x = y = 0 with its top 1 cm under Al2 (z 35.5-36.5 cm). Physics: --preinit macro/preinit_lyso.mac
# (radioactive decay, fluorescence), Auger electrons off, the measured muonic X-ray energies.
# Run in the build directory (after cmake . and make):
#   sh scripts/czt_al_xray.sh [--test] [--dir output/czt_al_xray] [--jobs 10] [--cosmic-jobs 20]
#        [--cosmic-muons 7300000] [--floor-days 0.02] [--radon-days 0.25] [--stops 2000000]
# 7.3e6 muons are 0.1 day of exposure (the slow-muon runs: 5e5 muons = 589 s); the floor's decays per day follow from
# its 2.3 g/cm3 and K-40 400, U-238 40, Th-232 30 Bq/kg (U-235 the natural share), radon 50 Bq/m3 in 0.7147 m3, as
# analysis/room_background_spectrum.C. --test: a few thousand events of each band into <dir>_test (the speeds).
# Files: <dir>/<band>/<band>_<k>.root, and in <dir>/<band>/log/ each job's macro job<k>.mac, TOFmeter's log job<k>.log
# and job<k>.done when the job ran to its end; jobs with a .done are skipped (run the same command again to resume).
# Refuses to start at 85% memory use or more.

dir=output/czt_al_xray
jobs=10
cosmicJobs=20
cosmicMuons=7300000
floorDays=0.02
radonDays=0.25
stops=2000000
test=no

# one job: sh scripts/czt_al_xray.sh --run-one <job macro> (as xargs calls it)
if [ "${1:-}" = "--run-one" ]; then
  mac=$2
  log=${mac%.mac}.log
  events=$(sed -n 's/^\/run\/beamOn //p' "$mac")
  out=$(sed -n 's/^\/OutputDirectory //p' "$mac")/$(sed -n 's/^\/OutputFile //p' "$mac").root
  OMP_NUM_THREADS=1 ./TOFmeter --preinit macro/preinit_lyso.mac "$mac" > "$log" 2>&1
  status=$?
  if [ "$status" -eq 0 ] && grep -q "Number of events processed : $events\$" "$log" && [ -s "$out" ]; then
    touch "${mac%.mac}.done"
    echo "$(date '+%F %T')  done: $mac"
    exit 0
  fi
  echo "$(date '+%F %T')  FAILED (TOFmeter's exit status $status): $mac, see $log" >&2
  exit 1
fi

while [ $# -gt 0 ]; do
  case "$1" in
    --test) test=yes; shift ;;
    --dir) dir=$2; shift 2 ;;
    --jobs) jobs=$2; shift 2 ;;
    --cosmic-jobs) cosmicJobs=$2; shift 2 ;;
    --cosmic-muons) cosmicMuons=$2; shift 2 ;;
    --floor-days) floorDays=$2; shift 2 ;;
    --radon-days) radonDays=$2; shift 2 ;;
    --stops) stops=$2; shift 2 ;;
    *) echo "unknown option $1 (see the head of $0)" >&2; exit 1 ;;
  esac
done
for v in "$jobs" "$cosmicJobs" "$cosmicMuons" "$stops"; do
  case "$v" in
    ''|*[!0-9]*) echo "--jobs, --cosmic-jobs, --cosmic-muons and --stops take whole numbers" >&2; exit 1 ;;
  esac
done
limit=$(( $(lscpu -p=Core,Socket | grep -v '^#' | sort -u | wc -l) * 9 / 10 ))
if [ "$jobs" -lt 1 ] || [ "$jobs" -gt "$limit" ]; then
  echo "--jobs: 1-$limit at a time (90% of the physical cores)" >&2
  exit 1
fi
if [ ! -x ./TOFmeter ] || [ ! -f macro/preinit_lyso.mac ]; then
  echo "run this in the build directory (./TOFmeter and macro/preinit_lyso.mac)" >&2
  exit 1
fi
if ! strings ./TOFmeter | grep -q "whose primary ended in an Al plate"; then
  echo "./TOFmeter has no /EventFilter 9: build it again (make) from the current sources" >&2
  exit 1
fi
used=$(awk '/^MemTotal/{t=$2} /^MemAvailable/{a=$2} END{printf "%d", 100*(t-a)/t}' /proc/meminfo)
if [ "$used" -ge 85 ]; then
  echo "memory: $used% in use, not starting (85% or more)" >&2
  exit 1
fi
if [ "$test" = yes ]; then
  dir=${dir}_test
  cosmicJobs=1; cosmicMuons=20000; stops=20000
fi

# the floor's inner region (x, y within +-55 cm, 30 cm deep): its mass, and the decays of each chain in floorDays
floorKg=$(awk 'BEGIN{print 110 * 110 * 30 * 2.3 / 1000}')
decays() {   # <Bq/kg> <days>
  if [ "$test" = yes ]; then echo "$3"; return; fi
  awk -v a="$1" -v m="$floorKg" -v d="$2" 'BEGIN{printf "%.0f", a * m * d * 86400}'
}
radonChains=$(awk -v d="$radonDays" 'BEGIN{printf "%.0f", 50 * 0.7147 * d * 86400}')
[ "$test" = yes ] && radonChains=2000

czt() {
  echo "/tof/czt/enable true"
  echo "/tof/czt/name CZT"
  echo "/tof/czt/material CZT"
  echo "/tof/czt/pixels 11"
  echo "/tof/czt/pixelSize 2.0 mm"
  echo "/tof/czt/pitch 0 mm"
  echo "/tof/czt/thickness 10 mm"
  echo "/tof/czt/position 0 0 36.0 cm"
}
setup_cosmic() {   # the cosmic and stops bands: 60 cm of concrete above the lead roof, as scripts/slow_muon_tof.sh
  echo "/control/verbose 2"
  echo "/tof/det/worldSize 600 600 400 cm"
  echo "/tof/det/stack false"
  echo "/tof/target/enable false"
  echo "/tof/blocks/clear"
  echo "/tof/blocks/add Floors G4_CONCRETE 0 0 131.5 300 300 60 cm"
  czt
  echo "/update"
  echo "/tof/physics/muonXrayEnergies measured"
  echo "/OutputFormat 1"
}
setup_room() {   # the floor and radon bands: the 30 cm floor under the setup, as macro/room_decay.mac
  echo "/control/verbose 2"
  echo "/tof/det/worldSize 420 420 300 cm"
  echo "/tof/det/stack false"
  echo "/tof/target/enable false"
  echo "/tof/blocks/clear"
  echo "/tof/blocks/add Floor G4_CONCRETE 0 0 -15 420 420 30 cm"
  czt
  echo "/update"
  echo "/OutputFormat 1"
  echo "/EventFilter 7"
}
tail_run() {   # <events>
  echo "/process/em/auger false"
  echo "/process/em/augerCascade false"
  echo "/run/verbose 1"
  echo "/run/printProgress 100000"
  echo "/run/beamOn $1"
}
ion() {   # <band> <k> <Z> <A> <x y z halfx halfy halfz> <volume> <threshold years> <events> <seed>
  echo "/OutputDirectory $dir/$1"
  echo "/OutputFile $1_$2"
  echo "/gun/seed ${14}"
  echo "/GeneralParticleSource 1"
  echo "/gps/particle ion"
  echo "/gps/ion $3 $4 0 0"
  echo "/gps/pos/type Volume"
  echo "/gps/pos/shape Para"
  echo "/gps/pos/centre $5 $6 $7 cm"
  echo "/gps/pos/halfx $8 cm"
  echo "/gps/pos/halfy $9 cm"
  shift 9
  echo "/gps/pos/halfz $1 cm"
  echo "/gps/pos/confine $2"
  echo "/gps/ang/type iso"
  echo "/gps/ene/type Mono"
  echo "/gps/ene/mono 0 keV"
  echo "/process/had/rdm/thresholdForVeryLongDecayTime $3 year"
  tail_run "$4"
}

list=$dir/joblist.txt
mkdir -p "$dir/cosmic/log" "$dir/stops/log" "$dir/floor/log" "$dir/radon/log"
: > "$list"
add() {   # <band> <k>: write the macro unless the job is done, and list it
  job=$dir/$1/log/job$2
  if [ -e "$job.done" ]; then cat > /dev/null; return; fi
  cat > "$job.mac"
  echo "$job.mac" >> "$list"
}
# cosmic: the longest jobs first
k=1
while [ "$k" -le "$cosmicJobs" ]; do
  {
    setup_cosmic
    echo "/EventFilter 9"
    echo "/OutputDirectory $dir/cosmic"
    echo "/OutputFile cosmic_$k"
    echo "/gun/seed $((13100000 + k))"
    echo "/GeneralParticleSource 2"
    echo "/tof/cosmic/model expacs"
    echo "/tof/cosmic/species mu+ mu-"
    echo "/tof/cosmic/angular all 2 mu+ guan mu- guan"
    echo "/tof/cosmic/planeCenter 0 0 162.5 cm"
    echo "/tof/cosmic/halfX 145 cm"
    echo "/tof/cosmic/halfY 145 cm"
    echo "/tof/cosmic/thetaMax 45 deg"
    echo "/tof/cosmic/energyMin 0 GeV"
    echo "/tof/cosmic/energyMax 1000 GeV"
    tail_run "$cosmicMuons"
  } | add cosmic "$k"
  k=$((k + 1))
done
# floor: two jobs each for U-238, Th-232 and K-40, one for U-235 (inner region)
k=1
for spec in "92 238 40 2 3000" "90 232 30 2 3000" "19 40 400 2 30000" "92 235 1.8406 1 3000"; do
  set -- $spec
  n=$(decays "$3" "$floorDays" "$5")
  per=$(( (n + $4 - 1) / $4 ))
  i=1
  while [ "$i" -le "$4" ]; do
    ion floor "$k" "$1" "$2" 0 0 -15 55 55 15 Floor 1e60 "$per" "$((13200000 + k))" | { setup_room; cat; } | add floor "$k"
    k=$((k + 1)); i=$((i + 1))
  done
done
# radon in the castle's air, then the mu- stops
ion radon 1 86 222 0 0 45.5 45 45 45.5 WorldPhys 1 "$radonChains" 13300001 | { setup_room; cat; } | add radon 1
{
  setup_cosmic
  echo "/EventFilter 7"
  echo "/OutputDirectory $dir/stops"
  echo "/OutputFile stops_1"
  echo "/gun/seed 13400001"
  echo "/GeneralParticleSource 1"
  echo "/gps/particle mu-"
  echo "/gps/pos/type Volume"
  echo "/gps/pos/shape Para"
  echo "/gps/pos/centre 0 0 37.65 cm"
  echo "/gps/pos/halfx 15 cm"
  echo "/gps/pos/halfy 15 cm"
  echo "/gps/pos/halfz 0.15 cm"
  echo "/gps/pos/confine FrameworkAlPhys2"
  echo "/gps/ang/type iso"
  echo "/gps/ene/type Mono"
  echo "/gps/ene/mono 0 keV"
  tail_run "$stops"
} | add stops 1

n=$(wc -l < "$list")
if [ "$n" -eq 0 ]; then
  echo "every job of $dir is done already"
  exit 0
fi
start=$(date +%s)
echo "$(date '+%F %T')  $n jobs, $jobs at a time -> $dir (cosmic $cosmicJobs x $cosmicMuons muons; floor $floorDays day of" \
     "the inner region, $floorKg kg; radon $radonChains chains; $stops mu- stops)"
status=0
xargs -P "$jobs" -I{} sh "$0" --run-one {} < "$list" || status=1
echo "$(date '+%F %T')  finished after $(( $(date +%s) - start )) s: $(ls "$dir"/*/log/job*.done 2>/dev/null | wc -l) jobs done in $dir"
exit $status
