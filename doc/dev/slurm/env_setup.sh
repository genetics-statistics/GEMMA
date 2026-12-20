# Source from job scripts: activate envs/gemma-dev and make the GEMMA Makefile find it.
# Usage: source env_setup.sh <project_dir>
module load miniconda
conda activate "$1/envs/gemma-dev"
# conda's compiler activation exports CPPFLAGS/CXXFLAGS (incl. -DNDEBUG -O2), which the
# Makefile would append to; clear them so builds use exactly the Makefile's flags.
unset CPPFLAGS CXXFLAGS CFLAGS DEBUG_CPPFLAGS DEBUG_CXXFLAGS DEBUG_CFLAGS
export CPATH="$CONDA_PREFIX/include"
export LIBRARY_PATH="$CONDA_PREFIX/lib"
export LD_LIBRARY_PATH="$CONDA_PREFIX/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
# The reference toolchain for the golden tests: BSLMM/predict cases compared exactly
# (decision 16, test/golden/mcmc_rules.tsv)
export GEMMA_GOLDEN_REFERENCE=1
