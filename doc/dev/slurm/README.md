# Slurm job scripts (Bouchet / YCRC)

Used by Claude Code sessions; see `CLAUDE.md` ("Running on Bouchet"). Each job is run from a
frozen copy in `runs/<tag>/` (scripts copied there, sources from `git archive <sha>`).

| Script | Purpose |
|---|---|
| `env_setup.sh` | sourced by jobs: activates `envs/gemma-dev`, clears conda's `CPPFLAGS`/`CXXFLAGS`, sets include/library paths, 1 BLAS thread by default |
| `env.sbatch` | creates `envs/gemma-dev` from `environment.yml` and writes the `conda env export` |
| `check.sbatch` | `make`, `make check`, `make unittests` on a frozen tree; `CI_REPRO=1` also runs the old CI recipe (`make debug; make check`) |
| `golden.sbatch` | generates golden references from a frozen binary and validates the harness (self-compare, 4 threads, perturbation, missing column, BSLMM seed, demo values) |
| `status.sbatch` | dependency job: writes `STATUS_<tag>.txt` with `sacct` state, runtime, memory and the job's `SUMMARY_*.txt` |

Example:

    sbatch --parsable -o runs/v01_x/check.out -e runs/v01_x/check.err \
        runs/v01_x/check.sbatch $PWD $PWD/runs/v01_x v01_x
    sbatch --dependency=afterany:<id> -o runs/v01_x/status.out \
        runs/v01_x/status.sbatch $PWD/runs/v01_x v01_x <id>
