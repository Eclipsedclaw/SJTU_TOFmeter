#!/bin/sh
# The CZT run of scripts/muonic_xray_czt.sh as HTCondor jobs, on a cluster with a shared filesystem such as SJTU's INPAC
# cluster (condor/README.md): one job of one core per process (TOFmeter runs sequentially), with the macros, seeds
# (9500000 + k slow, 9600000 + k fast), outputs and .done markers of the shared server's run, so that processes run in
# either place fit together process by process. --target <NIST material> runs the same setup with another target
# material (/tof/target/material in every job macro; default G4_Al), into its own folder (output/muonic_xray_czt_<name>,
# e.g. output/muonic_xray_czt_si for G4_Si) with its own seeds (--seed-base b: slow b + k, fast b + 100000 + k;
# G4_Al 9500000, G4_Si 9700000, any other target needs one); a folder holds the jobs of one target only. --detector lyso
# (2026-11-03): the LYSO panel with its Lu-176 (macro/muonic_xray_lyso.mac, TOFmeter --preinit macro/preinit_lyso.mac,
# the pixels' centre cztZ 32.332 cm) in place of the CZT plane, into output/muonic_xray_lyso[_<target>], seeds G4_Al
# 9900000, G4_Si 10100000; a folder holds one detector too. --lab (2026-12-18, with --detector lyso): the lab setup of
# DAQ_YY setups/three_layer_2026-12-10.toml (macro/geom_al_block_lyso.mac): the 20 x 20 x 4 cm target right under the Al
# plate of the middle TOF (centre tgtZ 35.5 cm, z 33.5-37.5) and the panel 2 cm below it (pixels' centre cztZ 31.332 cm),
# into output/muonic_xray_lyso_lab[_<target>], seeds G4_Al 15000000; without it the target's centre is 34.5 cm and the
# panel touches it. --fluo (2026-11-04, CZT only): the CZT run with fluorescence
# (TOFmeter --preinit macro/preinit_fluo.mac: K X-rays, escape peaks, the shield's Pb X-rays), into
# output/muonic_xray_czt_fluo[_<target>], seeds G4_Al 10300000, G4_Si 10500000. --storage <path> (absolute, an existing
# folder you can write to): the run folders <path>/output/... in place of the build directory's output/..., e.g. on the
# cluster's Lustre storage; TOFmeter still runs in the build directory. At most 60 jobs at a time (max_materialize; 60 cores may be used), and
# no submission while jobs of the same folder are still in the queue (the limit is per submission, and no process may
# run twice). The jobs run muonic_xray_czt_job.sh, the one beside this script, in this build directory, and write into
# it. Their environment is that of this shell (getenv: set up Geant4 first); with --setup <file> each job also sources
# that file before TOFmeter starts, for when condor_submit does not start in a shell set up for Geant4 (submit from one
# without it). In the build directory:
#   sh condor/muonic_xray_czt_submit.sh [--detector lyso [--lab] | --fluo] [--target G4_Si] [--storage path] [--seed-base b] [--dir path] [--muons n] [--max n] [--setup file] [--os-major n] [--no-submit] <band> <first> <last> [<band> <first> <last> ...]
#   sh condor/muonic_xray_czt_submit.sh --test [--detector lyso [--lab] | --fluo] [--target G4_Si] [--storage path] [--setup file] [--os-major n] [--no-submit]
# <band> is slow (0-1 GeV) or fast (1-1000 GeV); of its processes first-last, those without <dir>/<band>/log/job<k>.done
# are submitted, e.g. slow 79 88 fast 47 168 (what the shared server's run had not finished on 2026-10-31). Defaults:
# output/muonic_xray_czt, 5 x 10^6 muons per process (~35 min slow, ~50 min fast on the shared server; a job must end
# within 24 h, one still running after 23 h is put on hold), 60 jobs at a time. --test: process 1 of each band with
# 2 x 10^5 muons into <the target's folder>_condor_test (output/muonic_xray_czt_condor_test for G4_Al), a few minutes (with
# G4_Al the seeds of the shared server's process 1, so these are its first 2 x 10^5 muons: condor/muonic_xray_czt_compare.C). --no-submit: write the macros and the submit file
# only. Writes the macros as muonic_xray_czt.sh does (<dir>/<band>/log/job<k>.mac; beside them TOFmeter's log
# job<k>.log and the job's output and errors job<k>.out, job<k>.err) and per submission <dir>/condor/submit_<date>.sub
# with HTCondor's log of its jobs (submit_<date>.log). Check them with condor/muonic_xray_czt_check.sh <dir> (each job's
# state, verified: finished OK, failed, held, ...); failed ones: condor_q -hold, then condor_release after a fix. --os-major n: run only on workers of that OS major version (TARGET.OpSysMajorVer,
# e.g. 9 for EL9, 7 for CentOS 7), the one TOFmeter was built on; condor_status -af Machine OpSysAndVer lists them.

dir=
detector=czt
lab=no
fluo=no
storage=
target=G4_Al
seedbase=
muons=5000000
max=60
setup=
osmajor=
submit=yes
test=no
while [ $# -gt 0 ]; do
  case "$1" in
    --dir) dir=$2; shift 2 ;;
    --detector) detector=$2; shift 2 ;;
    --fluo) fluo=yes; shift ;;
    --lab) lab=yes; shift ;;
    --storage) storage=${2%/}; shift 2 ;;
    --target) target=$2; shift 2 ;;
    --seed-base) seedbase=$2; shift 2 ;;
    --muons) muons=$2; shift 2 ;;
    --max) max=$2; shift 2 ;;
    --setup) setup=$2; shift 2 ;;
    --os-major) osmajor=$2; shift 2 ;;
    --no-submit) submit=no; shift ;;
    --test) test=yes; shift ;;
    *) break ;;
  esac
done
# the target: its folder and seeds
case "$target" in
  G4_[A-Za-z]*) ;;
  *) echo "--target: a NIST material name such as G4_Si" >&2; exit 1 ;;
esac
case "$target" in
  *[!A-Za-z0-9_]*) echo "--target: a NIST material name such as G4_Si" >&2; exit 1 ;;
esac
# the detector: its main macro, the pre-initialisation one (none for the CZT) and the panel's centre (cm)
case "$detector" in
  czt) mainmac=macro/muonic_xray_czt.mac; preinit=; cztz=32 ;;
  lyso) mainmac=macro/muonic_xray_lyso.mac; preinit=macro/preinit_lyso.mac; cztz=32.332 ;;
  *) echo "--detector: czt (default) or lyso" >&2; exit 1 ;;
esac
run=$detector   # the run's name: czt, czt_fluo, lyso or lyso_lab
tgtz=34.5       # the target's centre (cm): 4 cm thick, z 32.5-36.5 cm
if [ "$lab" = yes ]; then
  if [ "$detector" != lyso ]; then
    echo "--lab: with --detector lyso only (the lab setup's LYSO panel)" >&2
    exit 1
  fi
  tgtz=35.5     # the lab setup (macro/geom_al_block_lyso.mac): the target at z 33.5-37.5 cm, under the Al plate
  cztz=31.332   # the panel's top face 2 cm below the target: the pixels at z 31.182-31.482 cm
  run=lyso_lab
  # the lab's paddles: 2 mm gaps (4.2 cm pitch) in all three layers, the bottom ones along y as the middle ones
  stations="/tof/det/barPitch 4.2 cm
/tof/det/bottomAlongY true"
fi
if [ "$fluo" = yes ]; then
  if [ "$detector" != czt ]; then
    echo "--fluo: for the CZT run only (the LYSO runs have fluorescence on already)" >&2
    exit 1
  fi
  preinit=macro/preinit_fluo.mac
  run=czt_fluo
fi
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
if [ "$target" = G4_Al ]; then
  home=${storage:+$storage/}output/muonic_xray_$run
else
  home=${storage:+$storage/}output/muonic_xray_${run}_$(printf '%s' "${target#G4_}" | tr 'A-Z' 'a-z')
fi
if [ -z "$seedbase" ]; then
  case "$run$target" in
    cztG4_Al) seedbase=9500000 ;;
    cztG4_Si) seedbase=9700000 ;;
    lysoG4_Al) seedbase=9900000 ;;
    lysoG4_Si) seedbase=10100000 ;;
    lyso_labG4_Al) seedbase=15000000 ;;
    czt_fluoG4_Al) seedbase=10300000 ;;
    czt_fluoG4_Si) seedbase=10500000 ;;
    *) echo "--seed-base: give one for $target (slow seeds base + k, fast base + 100000 + k; CZT G4_Al 9500000," >&2
       echo "G4_Si 9700000, LYSO G4_Al 9900000, G4_Si 10100000, LYSO --lab G4_Al 15000000, CZT with --fluo G4_Al 10300000," >&2
       echo "G4_Si 10500000;" >&2
       echo "8000000-9300000 other runs')" >&2
       exit 1 ;;
  esac
fi
case "$seedbase" in
  ''|*[!0-9]*) echo "--seed-base takes a whole number" >&2; exit 1 ;;
esac
[ -n "$dir" ] || dir=$home
if [ "$test" = yes ]; then
  dir=${home}_condor_test
  muons=200000
  set -- slow 1 1 fast 1 1
fi
if [ $# -eq 0 ] || [ $(($# % 3)) -ne 0 ]; then
  echo "usage: sh condor/muonic_xray_czt_submit.sh [--detector lyso [--lab] | --fluo] [--target G4_Si] [--storage path] [--seed-base b] [--dir path] [--muons n] [--max n] [--setup file] [--os-major n] [--no-submit] <band> <first> <last> ..." >&2
  echo "       sh condor/muonic_xray_czt_submit.sh --test [--detector lyso [--lab] | --fluo] [--target G4_Si] [--storage path] [--setup file] [--os-major n] [--no-submit]" >&2
  exit 1
fi
for v in "$muons" "$max"; do
  case "$v" in
    ''|*[!0-9]*) echo "--muons and --max take whole numbers" >&2; exit 1 ;;
  esac
done
if [ "$muons" -lt 1 ]; then
  echo "--muons: at least 1" >&2
  exit 1
fi
if [ "$max" -lt 1 ] || [ "$max" -gt 60 ]; then
  echo "--max: 1-60 jobs at a time (one core each, 60 cores at most)" >&2
  exit 1
fi
case "$osmajor" in
  *[!0-9]*) echo "--os-major: a whole number, e.g. 9" >&2; exit 1 ;;
esac
case "$dir$setup$storage" in
  *[[:space:]]*) echo "--dir, --setup and --storage: paths without spaces" >&2; exit 1 ;;
esac
if [ -n "$setup" ]; then
  if [ ! -f "$setup" ] || [ ! -r "$setup" ]; then
    echo "--setup: cannot read $setup" >&2
    exit 1
  fi
  setup=$(cd "$(dirname "$setup")" && pwd -P)/$(basename "$setup")
fi
job=$(cd "$(dirname "$0")" && pwd -P)/muonic_xray_czt_job.sh
for f in ./TOFmeter "$mainmac" ${preinit:+"$preinit"} data/expacs_spectrum.txt "$job"; do
  if [ ! -e "$f" ]; then
    echo "Run this in the build directory ($f is missing)" >&2
    exit 1
  fi
done
if [ "$lab" = yes ] && ! grep -q bottomAlongY ./TOFmeter; then
  echo "--lab: this TOFmeter has no /tof/det/bottomAlongY (built before 2026-12-18): git pull, cmake and make it first" >&2
  exit 1
fi
name=tof_$(basename "$dir")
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
      echo "where it starts (condor_q is a quick test); if the jobs need more than that shell's environment, add" >&2
      echo "--setup <file>: each job sources the file before TOFmeter starts" >&2
      exit 1 ;;
  esac
  if condor_q -af JobBatchName 2> /dev/null | grep -qx "$name"; then
    echo "jobs of $dir (batch $name) are still in the queue (condor_q): submit when they are over, or condor_rm them" >&2
    exit 1
  fi
fi

# a folder holds the jobs of one target: its macros so far must all name this one (none: G4_Al, the default)
for mac in "$dir"/slow/log/job*.mac "$dir"/fast/log/job*.mac; do
  [ -e "$mac" ] || continue
  m=$(sed -n 's/^\/tof\/target\/material //p' "$mac")
  if [ "${m:-G4_Al}" != "$target" ]; then
    echo "$dir holds jobs with the target ${m:-G4_Al} ($mac): give another --dir for $target" >&2
    exit 1
  fi
  if ! grep -qx "/control/execute $mainmac" "$mac"; then
    echo "$dir holds jobs of another detector than $detector ($mac): give another --dir" >&2
    exit 1
  fi
  t=$(sed -n 's/^\/control\/alias tgtZ //p' "$mac")
  [ "$lab" = yes ] && ! grep -qx "/tof/det/bottomAlongY true" "$mac" && t="$t (the stations before the paddle fix)"
  if [ "$t" != "$tgtz" ]; then
    echo "$dir holds jobs with the target's centre at ${t:-?} cm, not $tgtz ($mac): give another --dir" >&2
    exit 1
  fi
  p=$(sed -n 's/^# preinit //p' "$mac")
  if [ "$p" != "$preinit" ]; then
    echo "$dir holds jobs with the pre-initialisation ${p:-none}, not ${preinit:-none} ($mac): give another --dir" >&2
    exit 1
  fi
done

# the macros of the processes to run, as scripts/muonic_xray_czt.sh writes them
items=
ranges=
n=0
finished=0
while [ $# -gt 0 ]; do
  band=$1
  first=$2
  last=$3
  shift 3
  case "$band" in
    slow) emin=0; emax=1; base=$seedbase ;;
    fast) emin=1; emax=1000; base=$((seedbase + 100000)) ;;
    *) echo "band $band: slow or fast" >&2; exit 1 ;;
  esac
  for v in "$first" "$last"; do
    case "$v" in
      ''|*[!0-9]*) echo "$band $first $last: processes are numbered 1, 2, ..." >&2; exit 1 ;;
    esac
  done
  if [ "$first" -lt 1 ] || [ "$last" -lt "$first" ]; then
    echo "$band $first $last: first at least 1, last at least first" >&2
    exit 1
  fi
  sub="$dir/$band"
  mkdir -p "$sub/log"
  [ -e "$sub/started" ] || date +%s > "$sub/started"
  for k in $(seq "$first" "$last"); do
    if [ -e "$sub/log/job$k.done" ]; then
      finished=$((finished + 1))
      continue
    fi
    {
      # read by muonic_xray_czt_job.sh: TOFmeter --preinit <file>
      [ -n "$preinit" ] && echo "# preinit $preinit"
      echo "/control/verbose 2"
      echo "/control/alias czSeed $((base + k))"
      echo "/control/alias czEvents $muons"
      echo "/control/alias czDir $sub"
      echo "/control/alias czFile stk_$k"
      echo "/control/alias czEmin $emin"
      echo "/control/alias czEmax $emax"
      echo "/control/alias tgtCm 4"
      echo "/control/alias tgtZ $tgtz"
      echo "/control/alias cztZ $cztz"
      echo "/tof/target/material $target"
      [ -n "${stations:-}" ] && echo "$stations"
      echo "/control/execute $mainmac"
    } > "$sub/log/job$k.mac"
    items="$items$band $k
"
    n=$((n + 1))
  done
  ranges="$ranges${ranges:+, }$band $first-$last"
done
if [ "$n" -eq 0 ]; then
  echo "nothing to submit: $ranges of $dir are done ($finished .done markers)"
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
  echo "# HTCondor jobs of the $run run ($mainmac${preinit:+, --preinit $preinit}), by condor/muonic_xray_czt_submit.sh on $(date '+%F %T')"
  echo "# in $here: $ranges, $n processes of $muons muons ($finished done before), at most $max at a time;"
  echo "# target $target, seeds $seedbase + k (slow) and $((seedbase + 100000)) + k (fast);"
  echo "# environment: the submitting shell's${setup:+, then $setup sourced by each job}"
  echo "# resubmit: sh condor/muonic_xray_czt_submit.sh --detector $detector$([ "$lab" = yes ] && echo " --lab")$([ "$fluo" = yes ] && echo " --fluo") --target $target --seed-base $seedbase --dir $dir --muons $muons --max $max${setup:+ --setup $setup}${osmajor:+ --os-major $osmajor}"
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
  echo "batch_name            = $name"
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
echo "$(date '+%F %T')  $run, $target: $n processes ($ranges; $finished done before) of $muons muons, at most $max at a time: $file"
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
echo "check:  sh condor/muonic_xray_czt_check.sh $dir   (each job: queued, running, held, finished OK, failed; read-only)"
echo "follow: sh condor/muonic_xray_czt_status.sh --dir $dir [--watch 60] (progress bars, time left); condor_q (batch $name)"
