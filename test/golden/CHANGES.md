# Deliberate changes to golden outputs

Each entry: case ids, issue number, what changed and why, Xiang's approval (PR link).

(none yet)

## All cases that read genotypes: SNP filter report added to the logs (#278, #266, #234, #267)

- Files: 47 `*.log.txt` references (every case that reads a genotype file).
- Additive only: after `## number of analyzed SNPs/var = N`, the new lines
  `## SNPs removed by each filter ...`, one `##   <filter> = count` line per active
  filter, `##   analyzed after filtering = N`, and one `##   chr <name> = total, -snps,
  -miss, -maf, monomorphic, -hwe, -r2, analyzed` line per chromosome. No existing line
  changed (checked line by line); the inserted lines were taken from the
  feat/filter-report build (9b4a57a, runs/v03_fr) and spliced into the v0.98.5
  references (runs/v03_scripts/splice_log_lines.py).
- Additive log lines: no `needs-xiang` (HANDOFF v03).

## All cases that read genotypes: allele1 frequency count added to the logs (#240, #235, #248)

- Files: the same 47 `*.log.txt` references.
- Additive only: one line `## analyzed SNPs with allele1 frequency above 0.5 = N` after
  `##   analyzed after filtering`. No existing line changed; spliced from the
  feat/effect-allele build (a75802e, runs/v03_ea).
- Additive log line: no `needs-xiang` (HANDOFF v03).
