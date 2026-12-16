#!/bin/bash -l
#SBATCH -J gemma_check
#SBATCH -p day
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 01:00:00
# Build a frozen source tree and run make, make check, make unittests.
# Failures do not abort the job; results go to SUMMARY_<tag>.txt and steps/*.log.
#
# Usage: sbatch -o <rundir>/check.out -e <rundir>/check.err check.sbatch <project_dir> <rundir> <tag>
#   <rundir>/src/ must contain the source (from `git archive <sha>`); <rundir>/SHA holds the sha.
#   Set CI_REPRO=1 to also run the CI recipe (make debug; make check) in a second clean copy.
set -u
PROJ=$1; RUNDIR=$2; TAG=$3
source "$RUNDIR/env_setup.sh" "$PROJ"
SHA=$(cat "$RUNDIR/SHA")
SUM=$RUNDIR/SUMMARY_$TAG.txt
mkdir -p "$RUNDIR/steps"
: > "$SUM"
note() { echo "$*" | tee -a "$SUM"; }
step() {  # step <name> <dir> <cmd...>
  local name=$1 dir=$2; shift 2
  local t0=$(date +%s)
  ( cd "$dir" && eval "$@" ) > "$RUNDIR/steps/$name.log" 2>&1
  local rc=$?
  note "step $name rc=$rc time=$(( $(date +%s) - t0 ))s cmd: $*"
  return $rc
}

note "tag=$TAG sha=$SHA host=$(hostname) cpus=${SLURM_CPUS_PER_TASK:-?}"
note "cxx=$(${CXX:-g++} --version | head -1)"
note "gsl=$(gsl-config --version 2>/dev/null) ruby=$(ruby --version) openblas=$(ls $CONDA_PREFIX/lib/libopenblas*.so* 2>/dev/null | head -1)"

S=$RUNDIR/src
step make "$S" make -j4 EXTRA_FLAGS="'-Wl,-rpath,$CONDA_PREFIX/lib'"
[ -x "$S/bin/gemma" ] && cp "$S/bin/gemma" "$RUNDIR/gemma_${SHA:0:7}"

# make check as-is (fast-check: unittests + test/dev_tests.rb)
step check "$S" make check EXTRA_FLAGS="'-Wl,-rpath,$CONDA_PREFIX/lib'"
step unittests "$S" make unittests EXTRA_FLAGS="'-Wl,-rpath,$CONDA_PREFIX/lib'"

# Workarounds, recorded separately so the as-is result stays visible:
#  - catch2/catch.hpp is not in the conda env: shim it to the vendored Catch 1.9.7
#  - minitest >= 5.19 dropped the MiniTest alias unless MT_COMPAT is set
#    (only trees from before the vendored Catch2 v2.13.10, i.e. master at ce5e778)
if [ -f "$S/contrib/catch-1.9.7/catch.hpp" ]; then
mkdir -p "$RUNDIR/shim/catch2"
ln -sf "$S/contrib/catch-1.9.7/catch.hpp" "$RUNDIR/shim/catch2/catch.hpp"
step unittests_shim "$S" CPATH="$RUNDIR/shim:\$CPATH" make unittests EXTRA_FLAGS="'-Wl,-rpath,$CONDA_PREFIX/lib'"
step devtests_compat "$S" "rm -f output/*; MT_COMPAT=1 ruby -Eutf-8 -Itest ./test/dev_tests.rb -v"
fi

if [ "${CI_REPRO:-0}" = 1 ]; then
  rm -rf "$RUNDIR/src_ci" && mkdir -p "$RUNDIR/src_ci"
  tar -C "$S" --exclude='*.o' --exclude=bin/gemma --exclude=bin/unittests-gemma -cf - . | tar -C "$RUNDIR/src_ci" -xf -
  step ci_make_debug "$RUNDIR/src_ci" make -j4 debug EXTRA_FLAGS="'-Wl,-rpath,$CONDA_PREFIX/lib'"
  step ci_make_check "$RUNDIR/src_ci" make check EXTRA_FLAGS="'-Wl,-rpath,$CONDA_PREFIX/lib'"
fi

note "minitest summary (as-is):  $(grep -E 'runs, .* assertions' "$RUNDIR/steps/check.log" | tail -1)"
note "minitest summary (compat): $(grep -E 'runs, .* assertions' "$RUNDIR/steps/devtests_compat.log" | tail -1)"
note "catch summary (shim):      $(grep -E 'test cases|All tests passed' "$RUNDIR/steps/unittests_shim.log" | tail -1)"
