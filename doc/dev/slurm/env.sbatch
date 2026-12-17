#!/bin/bash -l
#SBATCH -J gemma_env
#SBATCH -p day
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 01:30:00
# Create the gemma-dev conda environment from environment.yml.
# Usage: sbatch -o <rundir>/env.out -e <rundir>/env.err env.sbatch <project_dir> <environment.yml>
set -euo pipefail
PROJ=$1; YML=$2
module load miniconda
PREFIX=$PROJ/envs/gemma-dev
if ! conda env create -y -f "$YML" -p "$PREFIX"; then
  echo "full environment failed; retrying without optional gh, htslib" >&2
  rm -rf "$PREFIX"
  grep -v -E '^\s*- (gh|htslib)\b' "$YML" > "$PROJ/envs/environment.noopt.yml"
  conda env create -y -f "$PROJ/envs/environment.noopt.yml" -p "$PREFIX"
fi
conda env export -p "$PREFIX" > "$PROJ/envs/gemma-dev.export.yml"
conda list -p "$PREFIX" | grep -E '^(gsl|openblas|libopenblas|gxx|gcc|ruby|python|htslib|gh) '
