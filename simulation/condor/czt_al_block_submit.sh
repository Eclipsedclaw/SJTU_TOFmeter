#!/bin/sh
# The CZT under a 5 x 5 x 4 cm Al block, as HTCondor jobs (2026-12-02). The user: an aluminium block of 5 x 5 x 4 cm
# under the Al panel that holds the middle TOF (Al2), centred over the 11 x 11 pixel CZT (22 x 22 x 10 mm), which moves
# down to 1 cm below the block; how does it change what the CZT sees of the muonic Al X-rays? This is the local run of
# the CZT 1 cm under Al2 (scripts/czt_al_xray.sh) with the block added, on a cluster with a shared filesystem such as
# SJTU's INPAC cluster (condor/README.md). One core per job, five bands:
#   cosmic  sea-level cosmic muons (EXPACS, mu+ and mu-, zenith < 45 deg, from a 290 x 290 cm plane at z = 162.5 cm)
#           through the setup as built (TOFmeter's default geometry: 10 cm lead roof and walls, frame, Al plates, TOF
#           stations; no Si/YSO stack) under 60 cm of concrete for the floors above, as scripts/slow_muon_tof.sh;
#           /EventFilter 9 keeps the events with energy in the CZT, with a top and a middle TOF hit, or whose muon
#           stopped in an Al plate or in the block; live_time in the run tree (8600 s per 7.3e6 muons)
#   block   mu- at rest in the block, uniform in its volume: the CZT's entries per stop (muonic X-rays, capture
#           products, decay electrons); the cosmic band tells how many stop there per day, where, and with which tags
#   plate   mu- at rest in Al2 (3 mm, 62 x 80 cm, z 37.5-37.8 cm), uniform over all of it: the same for the plate
#   floor   the natural decays of a 30 cm concrete floor (U-238, Th-232, K-40, U-235, each chain in secular
#           equilibrium) in its inner region, x and y within +-55 cm (97% of the floor's entries in the steel study's
#           room background), as scripts/czt_al_xray.sh
#   radon   Rn-222 with its short-lived daughters in the air inside the lead castle
#   cosmiclow (2026-12-04, only when asked for with --bands) the cosmic band's muons of 0.4-1.3 GeV kinetic energy at
#           the plane alone (19% of them): every mu- that stops in the block or Al2 and every muon slow at the TOF comes
#           from them (99% in the 30-day cosmic run), so the background of tight TOF cuts gets ~5x the statistics per
#           muon; its live_time is that of this band of the spectrum, so an analysis adds its muons of 0.4-1.3 GeV to
#           the cosmic band's of the same energies (analysis/czt_al_block_optimize.C)
# Geometry: the block is TOFmeter's target (volume "Target", /tof/target/...): G4_Al, 5 x 5 x 4 cm, centred at x = y = 0
# with its top against Al2's bottom, z 33.5-37.5 cm. The CZT: 11 x 11 pixels of 2.0 mm (the 22 mm crystal; the pads are
# 1.975 mm) side by side, 10 mm of Cd0.9Zn0.1Te, centred at x = y = 0 with its top --gap (1 cm) under the block, i.e.
# z 31.5-32.5 cm. Physics: --preinit macro/preinit_lyso.mac (radioactive decay, fluorescence), Auger electrons off, the
# measured muonic X-ray energies.
# The process table (band: process numbers -> events each):
#   cosmic  1-302  7.3e6 muons, 0.0995 day each: 30.1 days (--cosmic-jobs n)
#   block   1-5    2e6 mu- stops
#   plate   1-10   2e6 mu- stops
#   floor   1-7    0.02 day of the inner region (U-238 1-2, Th-232 3-4, K-40 5-6, U-235 7) at K-40 400, U-238 40,
#                  Th-232 30 Bq/kg (U-235 the natural share) and 2.3 g/cm3
#   radon   1      0.25 day at 50 Bq/m3 in the castle's 0.7147 m3
#   cosmiclow 1-570  7.3e6 muons of 0.4-1.3 GeV each, 0.458 day of them each (39603 s): 261 days (--lowe-jobs n); per
#                  muon as fast as the whole spectrum (local test, 2026-12-04: 2.2 ms), so ~2.9 h per job on the cluster,
#                  ~1650 core-hours; ~28 MB per job, ~16 GB
# Speed (the local run without the block, 2026-12-01, Geant4 11.2.2, one core per job): 7.3e6 cosmic muons in 3.6-5.4 h,
# 2e6 stops in 0.5 h, floor jobs 0.5-4 h, radon 1.6 h: about 1370 core-hours, a day on 60 cores. Output ~24 MB per
# cosmic job, ~7.5 GB in all.
# Seeds: cosmic b + k, block b + 100000 + k, plate b + 200000 + k, floor b + 300000 + k, radon b + 400000 + k,
# cosmiclow b + 500000 + k, with b = --seed-base (13500000; the run without the block used 13100001-13400001).
# The run's folder is output/czt_al_block_gap<gap>cm (--dir to choose; --storage <path> puts it under <path>/output/,
# e.g. on the cluster's Lustre storage). A folder holds one geometry. At most 60 jobs at a time (max_materialize), and
# no submission while jobs of the same folder are still in the queue. The jobs run beam_steel_job.sh, the one beside
# this script (it runs one job macro of any band), in this build directory. Their environment is this shell's (getenv:
# set up Geant4 first); with --setup <file> each job also sources that file before TOFmeter starts. In the build
# directory:
#   sh condor/czt_al_block_submit.sh [--bands floor,radon,block,plate,cosmic] [--gap cm] [--cosmic-jobs n]
#        [--lowe-jobs n] [--seed-base b] [--dir path] [--storage path] [--max n] [--setup file] [--os-major n]
#        [--no-submit]     (--bands cosmiclow for the low-energy muons)
#   sh condor/czt_al_block_submit.sh --test [the same options]   (cosmic, block, plate and radon once, the floor once
#        per nuclide, 2 x 10^4 events each, into <the folder>_condor_test)
# e.g. on the INPAC cluster's CentOS 7 workers:
#   sh condor/czt_al_block_submit.sh --setup ~/tof_setup_c7.sh --os-major 7 --storage /lustre/neutrino/zengjiancheng/SJTU_TOFmeter-work
# Of the processes of the bands asked for, those without <dir>/<band>/log/job<k>.done are submitted (the same command
# again resumes a run). Files:
#   - <dir>/<band>/log/job<k>.mac, and beside them TOFmeter's log job<k>.log and the job's output and errors .out, .err;
#   - the outputs <dir>/<band>/<band>_<k>.root;
#   - per submission <dir>/condor/submit_<date>.sub, with HTCondor's log of its jobs (submit_<date>.log).
# Check them with sh condor/czt_al_block_check.sh <dir> (each job's state, verified; read-only). --os-major n: run only
# on workers of that OS major version (TARGET.OpSysMajorVer, 7 for CentOS 7), the one TOFmeter was built on.

dir=
storage=
bandlist=floor,radon,block,plate,cosmic   # the queue's order: the short jobs first, so that none trails at the end
gap=1
cosmicJobs=302
lowJobs=570
seedbase=13500000
max=60
setup=
osmajor=
submit=yes
test=no
while [ $# -gt 0 ]; do
  case "$1" in
    --bands) bandlist=$2; shift 2 ;;
    --gap) gap=$2; shift 2 ;;
    --cosmic-jobs) cosmicJobs=$2; shift 2 ;;
    --lowe-jobs) lowJobs=$2; shift 2 ;;
    --dir) dir=${2%/}; shift 2 ;;
    --storage) storage=${2%/}; shift 2 ;;
    --seed-base) seedbase=$2; shift 2 ;;
    --max) max=$2; shift 2 ;;
    --setup) setup=$2; shift 2 ;;
    --os-major) osmajor=$2; shift 2 ;;
    --no-submit) submit=no; shift ;;
    --test) test=yes; shift ;;
    -*) echo "unknown option $1 (see the head of $0)" >&2; exit 1 ;;
    *) echo "no arguments besides the options (the process table is fixed): $1" >&2; exit 1 ;;
  esac
done

for v in "$max" "$seedbase" "$cosmicJobs" "$lowJobs"; do
  case "$v" in
    ''|*[!0-9]*) echo "--max, --seed-base, --cosmic-jobs and --lowe-jobs take whole numbers" >&2; exit 1 ;;
  esac
done
if [ "$max" -lt 1 ] || [ "$max" -gt 60 ]; then
  echo "--max: 1-60 jobs at a time (one core each, 60 cores at most)" >&2
  exit 1
fi
if [ "$cosmicJobs" -lt 1 ] || [ "$cosmicJobs" -gt 99999 ] || [ "$lowJobs" -lt 1 ] || [ "$lowJobs" -gt 99999 ]; then
  echo "--cosmic-jobs, --lowe-jobs: 1-99999 (each band's seeds stay within its 100000)" >&2
  exit 1
fi
if ! printf '%s' "$gap" | grep -Eq '^([0-9]+\.?[0-9]*|\.[0-9]+)$' || ! awk -v g="$gap" 'BEGIN { exit !(g <= 10) }'; then
  echo "--gap: the CZT's top below the block's bottom in cm, 0 to 10 (e.g. 1)" >&2
  exit 1
fi
gap=$(awk -v g="$gap" 'BEGIN { printf "%g", g }')
cztz=$(awk -v g="$gap" 'BEGIN { printf "%g", 33.0 - g }')   # the CZT's centre: its top at 33.5 - gap, 10 mm thick
case "$osmajor" in
  *[!0-9]*) echo "--os-major: a whole number, e.g. 7" >&2; exit 1 ;;
esac
bands=
for b in $(printf '%s' "$bandlist" | tr ',' ' '); do
  case "$b" in
    cosmic|block|plate|floor|radon|cosmiclow) case " $bands " in *" $b "*) ;; *) bands="$bands $b" ;; esac ;;
    *) echo "--bands: a comma-separated list of cosmic, block, plate, floor, radon, cosmiclow (got $b)" >&2; exit 1 ;;
  esac
done
bands=${bands# }
[ -n "$bands" ] || { echo "--bands: no band given" >&2; exit 1; }
if [ -n "$storage" ]; then
  case "$storage" in
    /*) ;;
    *) echo "--storage: an absolute path, e.g. /lustre/neutrino/zengjiancheng/SJTU_TOFmeter-work" >&2; exit 1 ;;
  esac
  if [ ! -d "$storage" ] || [ ! -w "$storage" ]; then
    echo "--storage: $storage is not a folder you can write to (make it first)" >&2
    exit 1
  fi
fi

# the run's folder
home=${storage:+$storage/}output/czt_al_block_gap${gap}cm
[ -n "$dir" ] || dir=$home
basedir=$dir   # the resubmit line names this one (with --test for a test folder)
retest=
if [ "$test" = yes ]; then dir=${dir}_condor_test; retest="--test "; fi
case "$dir$setup" in
  *[[:space:]]*) echo "--dir, --setup and --storage: paths without spaces" >&2; exit 1 ;;
esac
if [ -n "$setup" ]; then
  if [ ! -f "$setup" ] || [ ! -r "$setup" ]; then
    echo "--setup: cannot read $setup" >&2
    exit 1
  fi
  setup=$(cd "$(dirname "$setup")" && pwd -P)/$(basename "$setup")
fi
preinit=macro/preinit_lyso.mac
job=$(cd "$(dirname "$0")" && pwd -P)/beam_steel_job.sh
for f in ./TOFmeter "$preinit" data/expacs_spectrum.txt "$job"; do
  if [ ! -e "$f" ]; then
    echo "Run this in the build directory ($f is missing)" >&2
    exit 1
  fi
done
if ! grep -a -q "or in the target (/tof/target/" ./TOFmeter; then
  echo "./TOFmeter's /EventFilter 9 does not keep the muons that stop in the target: build it again (make) from the" \
       "current sources" >&2
  exit 1
fi
batch=tof_$(basename "$dir")
if [ "$submit" = yes ]; then
  if ! command -v condor_submit > /dev/null; then
    echo "no condor_submit here: run this on the cluster's login node (or with --no-submit)" >&2
    exit 1
  fi
  # HTCondor's programs must start in this shell; a shell set up for Geant4 (another system's libraries) can keep them
  # from it
  out=$(condor_submit -version 2>&1)
  case "$out" in
    *"error while loading shared libraries"*|*"not found (required by"*)
      printf '%s\n' "$out" >&2
      echo "condor_submit cannot start in this shell's environment; nothing was written or submitted. Run this in a shell" >&2
      echo "where it starts (condor_q is a quick test); add --setup <file> for the jobs' Geant4" >&2
      exit 1 ;;
  esac
  if condor_q -af JobBatchName 2> /dev/null | grep -qx "$batch"; then
    echo "jobs of $dir (batch $batch) are still in the queue (condor_q): submit when they are over, or condor_rm them" >&2
    exit 1
  fi
fi

# the process table: one line per process, "k events kind [Z A nuclide region]"
floorKg=$(awk 'BEGIN { print 110 * 110 * 30 * 2.3 / 1000 }')   # the floor's inner region, 30 cm deep
plan() {   # <band>
  awk -v band="$1" -v test="$test" -v cosmic="$cosmicJobs" -v low="$lowJobs" -v kg="$floorKg" 'BEGIN {
    if (band == "cosmic" || band == "cosmiclow") {
      n = test == "yes" ? 1 : (band == "cosmic" ? cosmic : low)
      for (k = 1; k <= n; ++k) printf "%d %d cosmic\n", k, test == "yes" ? 20000 : 7300000
    }
    if (band == "block" || band == "plate") {
      n = test == "yes" ? 1 : (band == "block" ? 5 : 10)
      for (k = 1; k <= n; ++k) printf "%d %d stops\n", k, test == "yes" ? 20000 : 2000000
    }
    if (band == "floor") {   # Z A nuclide Bq/kg jobs: 0.02 day of the inner region (test: each nuclide once)
      m = split("92 238 U-238 40 2|90 232 Th-232 30 2|19 40 K-40 400 2|92 235 U-235 1.8406 1", src, "|")
      k = 0
      for (i = 1; i <= m; ++i) {
        split(src[i], f, " ")
        jobs = test == "yes" ? 1 : f[5]
        all = sprintf("%.0f", f[4] * kg * 0.02 * 86400)
        per = test == "yes" ? 20000 : int((all + jobs - 1) / jobs)
        for (j = 0; j < jobs; ++j) printf "%d %d decay %s %s %s inner\n", ++k, per, f[1], f[2], f[3]
      }
    }
    if (band == "radon") printf "1 %d decay 86 222 Rn-222 castle\n", test == "yes" ? 20000 : 50 * 0.7147 * 0.25 * 86400 + 0.5
  }'
}

# the job macros' lines: the block and the CZT (every band), then each band's world and source
geometry() {
  echo "/tof/target/enable true"
  echo "/tof/target/material G4_Al"
  echo "/tof/target/size 5 5 4 cm"
  echo "/tof/target/position 0 0 35.5 cm"
  echo "/tof/czt/enable true"
  echo "/tof/czt/name CZT"
  echo "/tof/czt/material CZT"
  echo "/tof/czt/pixels 11"
  echo "/tof/czt/pixelSize 2.0 mm"
  echo "/tof/czt/pitch 0 mm"
  echo "/tof/czt/thickness 10 mm"
  echo "/tof/czt/position 0 0 $cztz cm"
}
setup_cosmic() {   # cosmic, block, plate: 60 cm of concrete above the lead roof, as scripts/slow_muon_tof.sh
  echo "/tof/det/worldSize 600 600 400 cm"
  echo "/tof/det/stack false"
  echo "/tof/blocks/clear"
  echo "/tof/blocks/add Floors G4_CONCRETE 0 0 131.5 300 300 60 cm"
  geometry
  echo "/update"
  echo "/tof/physics/muonXrayEnergies measured"
  echo "/OutputFormat 1"
}
setup_room() {   # floor, radon: the 30 cm floor under the setup, as macro/room_decay.mac
  echo "/tof/det/worldSize 420 420 300 cm"
  echo "/tof/det/stack false"
  echo "/tof/blocks/clear"
  echo "/tof/blocks/add Floor G4_CONCRETE 0 0 -15 420 420 30 cm"
  geometry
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
stops() {   # <x y z halfx halfy halfz (cm)> <volume>: mu- at rest, uniform in that volume
  echo "/GeneralParticleSource 1"
  echo "/gps/particle mu-"
  echo "/gps/pos/type Volume"
  echo "/gps/pos/shape Para"
  echo "/gps/pos/centre $1 $2 $3 cm"
  echo "/gps/pos/halfx $4 cm"
  echo "/gps/pos/halfy $5 cm"
  echo "/gps/pos/halfz $6 cm"
  echo "/gps/pos/confine $7"
  echo "/gps/ang/type iso"
  echo "/gps/ene/type Mono"
  echo "/gps/ene/mono 0 keV"
}
ion() {   # <Z> <A> <x y z halfx halfy halfz (cm)> <volume> <threshold years>: nuclei at rest, each with its whole chain
  echo "/GeneralParticleSource 1"
  echo "/gps/particle ion"
  echo "/gps/ion $1 $2 0 0"
  echo "/gps/pos/type Volume"
  echo "/gps/pos/shape Para"
  echo "/gps/pos/centre $3 $4 $5 cm"
  echo "/gps/pos/halfx $6 cm"
  echo "/gps/pos/halfy $7 cm"
  echo "/gps/pos/halfz $8 cm"
  echo "/gps/pos/confine $9"
  echo "/gps/ang/type iso"
  echo "/gps/ene/type Mono"
  echo "/gps/ene/mono 0 keV"
  echo "/process/had/rdm/thresholdForVeryLongDecayTime ${10} year"
}

# a folder holds one geometry: every job macro there must have the block and CZT lines of this one
want=$(geometry)
for band in $bands; do
  mkdir -p "$dir/$band/log"
  for mac in "$dir/$band"/log/job*.mac; do
    [ -e "$mac" ] || continue
    have=$(grep -E '^/tof/(target|czt)/' "$mac")
    if [ "$have" != "$want" ]; then
      echo "$dir holds $band jobs of another geometry ($mac):" >&2
      printf '%s\n' "$have" | sed 's/^/  /' >&2
      echo "give another --dir for this one (the CZT $gap cm under the block, centre at z = $cztz cm)" >&2
      exit 1
    fi
  done
done

# the macros of the processes to run
items=
n=0
finished=0
summary=
for band in $bands; do
  sub=$dir/$band
  [ -e "$sub/started" ] || date +%s > "$sub/started"
  case "$band" in
    cosmic) base=$seedbase ;;
    block) base=$((seedbase + 100000)) ;;
    plate) base=$((seedbase + 200000)) ;;
    floor) base=$((seedbase + 300000)) ;;
    radon) base=$((seedbase + 400000)) ;;
    cosmiclow) base=$((seedbase + 500000)) ;;
  esac
  nb=0
  plan "$band" > "$sub/log/plan.txt.new"
  while read -r k events kind z a nuclide reg; do
    if [ -e "$sub/log/job$k.done" ]; then
      finished=$((finished + 1))
      continue
    fi
    {
      echo "# preinit $preinit"   # read by beam_steel_job.sh: TOFmeter --preinit <file>
      case "$band" in
        cosmic) echo "# source cosmic muons (EXPACS mu+ mu-, zenith < 45 deg)" ;;
        cosmiclow) echo "# source cosmic muons of 0.4-1.3 GeV (EXPACS mu+ mu-, zenith < 45 deg)" ;;
        block) echo "# source mu- at rest in the block" ;;
        plate) echo "# source mu- at rest in Al2" ;;
        floor) echo "# source $nuclide chain in the floor's inner region" ;;
        radon) echo "# source $nuclide chain in the castle's air" ;;
      esac
      echo "/control/verbose 2"
      echo "/control/alias bmEvents $events"   # read by beam_steel_job.sh and the check script
      echo "/control/alias bmFile ${band}_$k"
      case "$band" in
        cosmic|cosmiclow|block|plate) setup_cosmic ;;
        *) setup_room ;;
      esac
      case "$band" in
        cosmic|cosmiclow) echo "/EventFilter 9" ;;
        block|plate) echo "/EventFilter 7" ;;
      esac
      echo "/OutputDirectory $sub"
      echo "/OutputFile ${band}_$k"
      echo "/gun/seed $((base + k))"
      emin=0; emax=1000   # GeV
      [ "$band" = cosmiclow ] && { emin=0.4; emax=1.3; }
      case "$band" in
        cosmic|cosmiclow)
          echo "/GeneralParticleSource 2"
          echo "/tof/cosmic/model expacs"
          echo "/tof/cosmic/species mu+ mu-"
          echo "/tof/cosmic/angular all 2 mu+ guan mu- guan"
          echo "/tof/cosmic/planeCenter 0 0 162.5 cm"
          echo "/tof/cosmic/halfX 145 cm"
          echo "/tof/cosmic/halfY 145 cm"
          echo "/tof/cosmic/thetaMax 45 deg"
          echo "/tof/cosmic/energyMin $emin GeV"
          echo "/tof/cosmic/energyMax $emax GeV" ;;
        block) stops 0 0 35.5 2.5 2.5 2 Target ;;
        plate) stops 0 0 37.65 31 40 0.15 FrameworkAlPhys2 ;;
        floor) ion "$z" "$a" 0 0 -15 55 55 15 Floor 1e60 ;;
        radon) ion "$z" "$a" 0 0 45.5 45 45 45.5 WorldPhys 1 ;;   # the castle's air: 90 x 90 cm between the walls
      esac
      tail_run "$events"
    } > "$sub/log/job$k.mac"
    items="${items}$band $k
"
    n=$((n + 1))
    nb=$((nb + 1))
  done < "$sub/log/plan.txt.new"
  mv "$sub/log/plan.txt.new" "$sub/log/plan.txt"
  summary="$summary $band $nb,"
done
summary=${summary%,}
if [ "$n" -eq 0 ]; then
  echo "nothing to submit: the processes of $dir asked for are done ($finished .done markers)"
  [ "$test" = yes ] && echo "to test again: rm -r $dir"
  exit 0
fi

# the submit file: the jobs start in this directory (initialdir) and see it, nothing is transferred; bash, as setup
# files are mostly written for it
mkdir -p "$dir/condor"
here=$(pwd -P)
stamp=$(date +%Y%m%d_%H%M%S)
file="$dir/condor/submit_$stamp.sub"
{
  echo "# HTCondor jobs of the CZT under the 5 x 5 x 4 cm Al block (--preinit $preinit), by condor/czt_al_block_submit.sh on $(date '+%F %T')"
  echo "# in $here: processes per band$summary ($finished done before), at most $max at a time;"
  echo "# the block G4_Al at z 33.5-37.5 cm under Al2, the 11 x 11 pixel CZT $gap cm below it (centre z = $cztz cm); seeds $seedbase + k (cosmic), + 100000 + k (block), + 200000 + k (plate), + 300000 + k (floor), + 400000 + k (radon), + 500000 + k (cosmiclow);"
  echo "# environment: the submitting shell's${setup:+, then $setup sourced by each job}"
  echo "# resubmit: sh condor/czt_al_block_submit.sh ${retest}--bands $(printf '%s' "$bands" | tr ' ' ',') --gap $gap --cosmic-jobs $cosmicJobs --lowe-jobs $lowJobs --seed-base $seedbase --dir $basedir --max $max${setup:+ --setup $setup}${osmajor:+ --os-major $osmajor}"
  echo "universe              = vanilla"
  echo "executable            = /bin/bash"
  echo "arguments             = \"$job $dir \$(band) \$(k)${setup:+ $setup}\""
  echo "transfer_executable   = False"
  echo "should_transfer_files = NO"
  echo "initialdir            = $here"
  echo "getenv                = True"
  [ -n "$osmajor" ] && echo "requirements          = (TARGET.OpSysMajorVer == $osmajor)"
  echo "request_cpus          = 1"
  echo "request_memory        = 1024"
  echo "notification          = Never"
  echo "batch_name            = $batch"
  echo "max_materialize       = $max"
  echo "on_exit_hold          = ExitCode =!= 0"
  echo "on_exit_hold_reason   = \"TOFmeter failed or stopped early: see $dir/\$(band)/log/job\$(k).err and .log\""
  echo "periodic_hold         = (JobStatus == 2) && (time() - EnteredCurrentStatus > 23 * 3600)"
  echo "periodic_hold_reason  = \"running for over 23 h (jobs must end within 24 h)\""
  echo "log                   = $dir/condor/submit_$stamp.log"
  echo "output                = $dir/\$(band)/log/job\$(k).out"
  echo "error                 = $dir/\$(band)/log/job\$(k).err"
  echo "queue band, k from ("
  printf '%s' "$items"
  echo ")"
} > "$file"
echo "$(date '+%F %T')  the CZT $gap cm under the 5 x 5 x 4 cm Al block: processes per band$summary ($finished done before), at most $max at a time: $file"
if [ "$submit" = no ]; then
  echo "not submitted (--no-submit); to submit: condor_submit $file"
  exit 0
fi
out=$(condor_submit "$file" 2>&1)
status=$?
printf '%s\n' "$out"
if [ "$status" -ne 0 ]; then
  echo "condor_submit FAILED (its message above)" >&2
  case "$out" in
    *aterializ*) echo "this HTCondor does not take max_materialize: delete that line of $file and submit at most 60 processes at once" >&2 ;;
  esac
  exit 1
fi
echo "check:  sh condor/czt_al_block_check.sh $dir   (each job: queued, running, held, finished OK, failed; read-only)"
