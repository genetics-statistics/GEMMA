#!/bin/bash -l
#SBATCH -J gemma_status
#SBATCH -p day
#SBATCH -c 1
#SBATCH --mem=1G
#SBATCH -t 00:10:00
# Write STATUS_<tag>.txt for finished jobs.
# Usage: sbatch --dependency=afterany:<ids> status.sbatch <rundir> <tag> <id1,id2,...>
RUNDIR=$1; TAG=$2; IDS=$3
OUT=$RUNDIR/STATUS_$TAG.txt
{
  echo "tag: $TAG"; echo "written: $(date -Is)"; echo "jobs: $IDS"; echo
  sacct -j "$IDS" -X -P -o JobID,JobName,Partition,State,ExitCode,Elapsed,AllocCPUS,ReqMem
  echo; echo "# steps (MaxRSS)"
  sacct -j "$IDS" -P -o JobID,State,ExitCode,Elapsed,MaxRSS,TotalCPU
  for f in "$RUNDIR"/SUMMARY*.txt; do [ -f "$f" ] && { echo; echo "== $f"; cat "$f"; }; done
} > "$OUT" 2>&1
