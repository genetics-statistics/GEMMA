#!/bin/bash
# Runs the example commands of the GEMMA 1.0 manual (the Quarto book doc/manual/*.qmd)
# and the quick start (docs/) and writes, for each example NAME, doc/examples/out/NAME.txt:
# the command line(s) as a user types them (from the example/ folder) followed by the
# real output that the manual shows (selected lines of the screen output, the result
# files and the log). Run from a copy of the repository with a built bin/gemma:
#
#     bash doc/examples/run_examples.sh [OUTDIR]
#
# The manual's chapters include these files (doc/manual/examples_md.py turns them into
# doc/manual/_examples/*.md), so the manual always shows what the current build prints. Timings and dates in the outputs differ from run to run.
set -u
# tabs expanded (as verbatim prints them) and lines longer than 108 characters wrapped for the
# PDF (scriptsize verbatim); " \" marks a continued line
# command lines: broken at a space into shell continuation lines of at most 108 characters
wrapcmd() { awk '{ n = split($0, w, " "); line = w[1]
  for (i = 2; i <= n; i++) { if (length(line) + 1 + length(w[i]) > 106) { print line " \\"; line = "    " w[i] }
                             else line = line " " w[i] }
  print line }'; }
wrap108() { expand | awk '{ while (length($0) > 108) { print substr($0, 1, 106) " \\"; $0 = "  " substr($0, 107) } print }'; }
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
OUT=${1:-$ROOT/doc/examples/out}
G=$ROOT/bin/gemma
W=$(mktemp -d)
mkdir -p "$OUT"
cp "$ROOT"/example/mouse_hs1940.* "$ROOT"/example/BXD_* "$W"/
cp "$ROOT"/test/golden/data/human1000.* "$W"/
cd "$W"
export OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-1}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

# ex NAME 'command line as shown' -- prints it, runs it (gemma -> $G), keeps stdout+stderr
ex() {
  local name=$1 cmd=$2
  local f="$OUT/$name.txt"
  { echo "\$ $cmd" | wrapcmd; } >> "$f"
  ( eval "${cmd/#gemma /$G }" ) > "$W/$name.screen" 2>&1
  echo "rc=$?" > "$W/$name.rc"
}
# show NAME 'title' lines... : append a block of output to NAME.txt
show() {
  local name=$1; shift
  { echo; echo "$@"; } >> "$OUT/$name.txt"
}
# screen NAME PATTERN: lines of the screen output matching PATTERN (no progress bars)
screen() {
  tr '\r' '\n' < "$W/$1.screen" | grep -v '^ *[0-9]*%$\|=====' | grep -E "$2" | wrap108 >> "$OUT/$1.txt"
}
headn() { # NAME FILE N : first N lines of a result file, long lines cut
  head -n "$3" "$2" | wrap108 >> "$OUT/$1.txt"
}
logkeys() { # NAME LOG PATTERN
  grep -E "$3" "$2" | sed "s#Command Line Input = [^ ]*/gemma #Command Line Input = gemma #" |
    wrap108 >> "$OUT/$1.txt"
}
rm -f "$OUT"/*.txt

# 1. Relatedness matrix, BIMBAM
ex kinship 'gemma -g mouse_hs1940.geno.txt.gz -p mouse_hs1940.pheno.txt -gk 1 -o mouse_hs1940'
show kinship '# output/mouse_hs1940.cXX.txt: 1940 x 1940, first 3 rows and columns'
cut -f1-3 output/mouse_hs1940.cXX.txt | head -3 >> "$OUT/kinship.txt"
show kinship '# screen'
screen kinship '^## |WARNING|ERROR|Done'

# 2. Univariate LMM, all tests, 4 threads
ex lmm4 'gemma -g mouse_hs1940.geno.txt.gz -p mouse_hs1940.pheno.txt -n 1 -a mouse_hs1940.anno.txt -k output/mouse_hs1940.cXX.txt -lmm 4 -threads 4 -o mouse_hs1940_CD8_lmm'
show lmm4 '# output/mouse_hs1940_CD8_lmm.assoc.txt (first 4 lines)'
headn lmm4 output/mouse_hs1940_CD8_lmm.assoc.txt 4
show lmm4 '# screen (filter report and summary)'
screen lmm4 '^## |^[a-z].*= |WARNING|ERROR|Done'
show lmm4 '# output/mouse_hs1940_CD8_lmm.log.txt (null model)'
logkeys lmm4 output/mouse_hs1940_CD8_lmm.log.txt 'null model|^##   (threads|SNP threads)|genotype block'

# 3. PLINK input and -loco all
ex loco 'gemma -bfile mouse_hs1940 -n 1 -loco all -lmm 4 -threads 4 -o mouse_hs1940_loco'
show loco '# output/mouse_hs1940_loco.loco.txt (first 4 chromosomes)'
headn loco output/mouse_hs1940_loco.loco.txt 5
show loco '# output/mouse_hs1940_loco.assoc.txt (first 3 lines)'
headn loco output/mouse_hs1940_loco.assoc.txt 3

# 4. Multivariate LMM
ex mvlmm 'gemma -g mouse_hs1940.geno.txt.gz -p mouse_hs1940.pheno.txt -n 1 6 -a mouse_hs1940.anno.txt -k output/mouse_hs1940.cXX.txt -lmm 1 -threads 4 -o mouse_hs1940_CD8MCH_mvlmm'
show mvlmm '# output/mouse_hs1940_CD8MCH_mvlmm.assoc.txt (first 3 lines)'
headn mvlmm output/mouse_hs1940_CD8MCH_mvlmm.assoc.txt 3

# 5. Many phenotypes (-n-each), human-like simulated data (3 traits, no missing values)
ex neach 'gemma -bfile human1000 -gk 1 -o human1000'
ex neach 'gemma -bfile human1000 -c human1000.cov.txt -k output/human1000.cXX.txt -n-each 1-3 -lmm 4 -threads 4 -o human1000_each'
show neach '# output files'
ls output | grep human1000_each >> "$OUT/neach.txt"
show neach '# output/human1000_each.pheno_null.txt'
cut -f1-4,11 output/human1000_each.pheno_null.txt >> "$OUT/neach.txt"

# 6. Threads, BLAS threads, memory limit
ex threads 'gemma -bfile mouse_hs1940 -n 1 -k output/mouse_hs1940.cXX.txt -lmm 4 -threads 8 -blas-threads 2 -mem-limit 1G -o mouse_threads'
show threads '# screen'
screen threads '^## (threads|genotype block)'
show threads '# output/mouse_threads.log.txt'
logkeys threads output/mouse_threads.log.txt '^##   (threads|SNP threads)|genotype block'

# 7. Binary relatedness matrix
ex kbin 'gemma -bfile mouse_hs1940 -gk 1 -kbin -o mouse_hs1940_bin'
ex kbin 'gemma -bfile mouse_hs1940 -n 1 -k output/mouse_hs1940_bin.cXX.bin -lmm 1 -o mouse_hs1940_kbin'
show kbin '# output files'
ls -l output/mouse_hs1940_bin.cXX.bin output/mouse_hs1940.cXX.txt | awk '{print $5, $9}' >> "$OUT/kbin.txt"

# 8. BSLMM (short chain)
ex bslmm 'gemma -g mouse_hs1940.geno.txt.gz -p mouse_hs1940.pheno.txt -n 2 -a mouse_hs1940.anno.txt -bslmm 1 -w 1000 -s 10000 -seed 1 -o mouse_hs1940_CD8_bslmm'
show bslmm '# output/mouse_hs1940_CD8_bslmm.hyp.txt (first 3 lines)'
headn bslmm output/mouse_hs1940_CD8_bslmm.hyp.txt 3
show bslmm '# log (chain summary)'
logkeys bslmm output/mouse_hs1940_CD8_bslmm.log.txt 'estimated mean|acceptance ratio|^##   threads'

# 9. Filter report on BXD (FAQ "why were SNPs removed"); covariates need an intercept column
awk 'BEGIN{OFS="\t"} {print 1, $1, $2}' BXD_covariates2.txt > BXD_cov.txt
ex bxdk 'gemma -g BXD_geno.txt.gz -p BXD_pheno.txt -gk 1 -o BXD'
ex filters 'gemma -g BXD_geno.txt.gz -p BXD_pheno.txt -c BXD_cov.txt -a BXD_snps.txt -k output/BXD.cXX.txt -lmm 4 -maf 0.05 -o BXD_lmm'
screen filters '^## |WARNING'

# 10. Warnings: collinear covariates (FAQ)
awk 'BEGIN{OFS="\t"} {print 1, $2, 2*$2}' BXD_cov.txt > BXD_collinear.txt
ex collinear 'gemma -g BXD_geno.txt.gz -p BXD_pheno.txt -c BXD_collinear.txt -a BXD_snps.txt -k output/BXD.cXX.txt -lmm 1 -o BXD_collinear'
screen collinear 'WARNING|ERROR|FAILED|rank'

# 12. Output checks (-checks)
ex checks 'gemma -g BXD_geno.txt.gz -p BXD_pheno.txt -c BXD_cov.txt -a BXD_snps.txt -k output/BXD.cXX.txt -lmm 4 -maf 0.05 -checks -o BXD_checks'
screen checks '^## checks'
show checks '# output/BXD_checks.checks.txt: header and the first 3 rows that are not ok'
{ head -1 output/BXD_checks.checks.txt; awk -F'\t' 'NR > 1 && $4 != "ok"' output/BXD_checks.checks.txt | head -3; } |
  wrap108 >> "$OUT/checks.txt"

# 13. VCF input (-vcf, needs a GEMMA built with make WITH_HTSLIB=1)
if "$G" --version | grep -q '^htslib [0-9]'; then
  python3 "$ROOT/doc/examples/make_example_vcf.py" mouse_hs1940 mouse_hs1940.vcf.gz mouse_hs1940.ids.txt
  ex vcf 'gemma -vcf mouse_hs1940.vcf.gz -ids mouse_hs1940.ids.txt -p mouse_hs1940.pheno.txt -gk 1 -o mouse_vcf'
  ex vcf 'gemma -vcf mouse_hs1940.vcf.gz -ids mouse_hs1940.ids.txt -p mouse_hs1940.pheno.txt -n 1 -k output/mouse_vcf.cXX.txt -lmm 4 -o mouse_vcf_lmm'
  screen vcf '^## (VCF|number of analyzed|checks: [0-9])'
  show vcf '# output/mouse_vcf_lmm.assoc.txt (first 3 rows)'
  headn vcf output/mouse_vcf_lmm.assoc.txt 4
  ex vcf 'gemma -bfile mouse_hs1940 -n 1 -k output/mouse_vcf.cXX.txt -lmm 4 -o mouse_bfile_lmm'
  if cmp -s output/mouse_vcf_lmm.assoc.txt output/mouse_bfile_lmm.assoc.txt; then r=identical; else r=different; fi
  show vcf "# output/mouse_vcf_lmm.assoc.txt and output/mouse_bfile_lmm.assoc.txt: $r"
  # the quick start's VCF command (docs/index.md), with the BIMBAM relatedness matrix
  ex qs_vcf 'gemma -vcf mouse_hs1940.vcf.gz -ids mouse_hs1940.ids.txt -p mouse_hs1940.pheno.txt -n 1 -k output/mouse_hs1940.cXX.txt -lmm 4 -o mouse_vcf_lmm'
  screen qs_vcf '^## checks: [0-9]|ERROR'
fi

# 11. Help for the thread and memory options
ex help 'gemma -h 8'
# each entry: the option's line and its continuation lines (indented by 20+ spaces)
awk '/^ -(threads|blas-threads|mem-limit|n-each) / {on = 1; print; next}
     on && /^                    / {print; next} {on = 0}' "$W/help.screen" | wrap108 >> "$OUT/help.txt"

# exit codes
for f in "$W"/*.rc; do echo "$(basename $f .rc) $(cat $f)"; done > "$OUT/exit_codes.list"
cat "$OUT/exit_codes.list"
rm -rf "$W"
