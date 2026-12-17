#!/bin/bash -l
#SBATCH -J gemma_cicheck
#SBATCH -p day
#SBATCH -c 4
#SBATCH --mem=8G
#SBATCH -t 00:30:00
# CI recipe of a frozen tree in the conda env: make; make check with 1 and 4 BLAS threads;
# optionally make golden-check with 1 and 4 threads (GOLDEN=1). Failures do not abort.
# Usage: sbatch -o <rundir>/ci_check.out -e <rundir>/ci_check.err ci_check.sbatch <project_dir> <rundir> <tag>
set -u
PROJ=$1; RUNDIR=$2; TAG=$3
source "$RUNDIR/env_setup.sh" "$PROJ"
SUM=$RUNDIR/SUMMARY_$TAG.txt; : > "$SUM"; mkdir -p "$RUNDIR/steps"
note() { echo "$*" | tee -a "$SUM"; }
step() {  # step <name> <cmd...>   (runs in $S)
  local name=$1; shift; local t0=$(date +%s)
  ( cd "$S" && eval "$@" ) > "$RUNDIR/steps/$name.log" 2>&1
  local rc=$?; note "step $name rc=$rc time=$(( $(date +%s) - t0 ))s cmd: $*"; return $rc
}
S=$RUNDIR/src
RP="EXTRA_FLAGS='-Wl,-rpath,$CONDA_PREFIX/lib'"
note "tag=$TAG sha=$(cat "$RUNDIR/SHA") host=$(hostname) cxx=$(${CXX:-g++} --version | head -1)"
note "gsl=$(gsl-config --version) ruby=$(ruby --version | cut -d' ' -f1-2) minitest=$(gem list minitest 2>/dev/null | tr -d '\n')"
step make "make -j4 $RP"
step check_t1 "rm -f output/*; OPENBLAS_NUM_THREADS=1 make check $RP"
step check_t4 "rm -f output/*; OPENBLAS_NUM_THREADS=4 make check $RP"
for t in t1 t4; do
  note "check_$t catch:    $(grep -E 'All tests passed|test cases' "$RUNDIR/steps/check_$t.log" | tail -1)"
  note "check_$t minitest: $(grep -E 'runs, .* assertions' "$RUNDIR/steps/check_$t.log" | tail -1)"
done
if [ "${GOLDEN:-0}" = 1 ]; then
  step golden_t1 "make golden-check GOLDEN_THREADS=1 $RP"
  note "golden_t1: $(grep '^summary:' "$RUNDIR/steps/golden_t1.log")"
  mv "$S/test/golden/output" "$RUNDIR/golden_output_t1" 2>/dev/null
  step golden_t4 "make golden-check GOLDEN_THREADS=4 $RP"
  note "golden_t4: $(grep '^summary:' "$RUNDIR/steps/golden_t4.log")"
  grep -E ' (FAIL|error|XPASS) ' "$RUNDIR/steps/golden_t4.log" | sed 's/^/  t4 /' >> "$SUM"
  mv "$S/test/golden/output" "$RUNDIR/golden_output_t4" 2>/dev/null
fi
