#!/bin/bash -l
#SBATCH -J gemma_golden
#SBATCH -p day
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 01:00:00
# Generate golden expected outputs from a frozen reference binary and validate the harness.
# Usage: sbatch -o <rundir>/golden.out -e <rundir>/golden.err golden.sbatch <project_dir> <rundir> <tag> <gemma_binary>
#   <rundir>/src/ holds `git archive` of the harness branch (test/golden, example/).
set -u
PROJ=$1; R=$2; TAG=$3; BIN=$4
source "$R/env_setup.sh" "$PROJ"
G=$R/src/test/golden
SUM=$R/SUMMARY_$TAG.txt
: > "$SUM"
note() { echo "$*" | tee -a "$SUM"; }
run() { python3 "$G/run.py" --gemma "$BIN" --example "$R/src/example" "$@"; }

note "tag=$TAG binary=$BIN host=$(hostname)"
note "$("$BIN" -v 2>&1 | grep -i -m1 version)"

# 1. expected outputs (1 thread)
t0=$(date +%s)
run --out "$R/gen_t1" --expected "$R/expected" --update > "$R/gen_t1.log" 2>&1
note "generate rc=$? time=$(( $(date +%s) - t0 ))s $(tail -2 "$R/gen_t1.log" | head -1)"

# 2. same binary again, compared -> 0 failures expected
run --out "$R/self_t1" --expected "$R/expected" > "$R/self_t1.log" 2>&1
note "self-compare (1 thread) rc=$? $(tail -2 "$R/self_t1.log" | head -1)"

# 3. 4 OpenBLAS threads, compared, plus per-column differences vs the 1-thread run
run --out "$R/run_t4" --expected "$R/expected" --threads 4 > "$R/run_t4.log" 2>&1
note "4-thread compare rc=$? $(tail -2 "$R/run_t4.log" | head -1)"
python3 - "$G" "$R/gen_t1" "$R/run_t4" "$R/thread_diff.csv" <<'EOF2'
# per case and output column: max abs/rel difference 4 vs 1 threads, values outside tolerance
import csv, os, sys
G, A, B, out = sys.argv[1:]
sys.path.insert(0, G); sys.dont_write_bytecode = True
import compare
cases = {r['id']: r for r in csv.DictReader(open(os.path.join(G, 'cases.tsv')), delimiter='\t')}
with open(out, 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['case_id', 'output_file', 'column', 'max_abs_diff', 'max_rel_diff', 'n_outside_tolerance'])
    for cid in sorted(os.listdir(A)):
        if cid.startswith('_') or not os.path.isdir(os.path.join(B, cid)):
            continue
        ign = tuple(k for k in (cases.get(cid, {}).get('ignore') or '').split(';') if k)
        errors, diffs = [], []
        compare.compare_dirs(os.path.join(A, cid), os.path.join(B, cid), errors, diffs, ign)
        for e in errors:
            if 'differ' not in e:
                w.writerow([cid, e, '', '', '', 'STRUCTURE'])
        for fn, col, mabs, mrel, nbad in diffs:
            w.writerow([cid, fn, col, '%.3e' % mabs, '%.3e' % mrel, nbad])
EOF2
note "thread diff: max rel over all columns = $(awk -F, 'NR>1 && $5+0>m {m=$5+0; w=$1" "$2" "$3} END{printf "%.3e (%s)", m, w}' "$R/thread_diff.csv")"
note "thread diff: columns with values outside tolerance: $(awk -F, 'NR>1 && $6!="0"' "$R/thread_diff.csv" | wc -l) in cases: $(awk -F, 'NR>1 && $6!="0"{print $1}' "$R/thread_diff.csv" | sort -u | tr '\n' ' ')"

# 4. perturbation: one numeric column x (1 + 1e-5) must be flagged
P=$R/perturb; rm -rf "$P"; mkdir -p "$P"
f=$(ls "$R"/gen_t1/lmm1_mouse/*.assoc.txt)
python3 - "$f" "$P/perturbed.assoc.txt" "$P/missing_col.assoc.txt" <<'EOF'
import sys
src, pert, miss = sys.argv[1:]
rows = [l.rstrip('\n').split('\t') for l in open(src)]
h = rows[0]; b = h.index('beta'); s = h.index('se')
with open(pert, 'w') as f:
    f.write('\t'.join(h) + '\n')
    for r in rows[1:]:
        r = list(r); r[b] = '%.10e' % (float(r[b]) * (1 + 1e-5)); f.write('\t'.join(r) + '\n')
with open(miss, 'w') as f:
    for r in rows:
        f.write('\t'.join(x for i, x in enumerate(r) if i != s) + '\n')
EOF
python3 "$G/compare.py" "$f" "$P/perturbed.assoc.txt" > "$P/perturbed.log" 2>&1
rc=$?; note "perturbation (beta x 1.00001) rc=$rc -> $([ $rc -ne 0 ] && echo FLAGGED || echo NOT-FLAGGED): $(head -1 "$P/perturbed.log")"
python3 "$G/compare.py" "$f" "$P/missing_col.assoc.txt" > "$P/missing.log" 2>&1
rc=$?; note "missing column (se) rc=$rc -> $(grep -q MISSING "$P/missing.log" && [ $rc -ne 0 ] && echo HARD-FAIL || echo NOT-DETECTED): $(head -1 "$P/missing.log")"

# 5. BSLMM with fixed seed twice -> byte-identical (log files: numeric lines only)
B=bslmm1_mouse,bslmm2_mouse,bslmm3_mouse
run --out "$R/bslmm_a" --only "$B" --update --expected "$R/bslmm_exp_unused" > /dev/null 2>&1
run --out "$R/bslmm_b" --only "$B" --update --expected "$R/bslmm_exp_unused" > /dev/null 2>&1
nd=0
for c in ${B//,/ }; do
  for x in "$R/bslmm_a/$c"/*; do
    y="$R/bslmm_b/$c/$(basename "$x")"
    case "$x" in
      *.log.txt) python3 "$G/compare.py" --ignore-log-key "vg estimate in the null model" --ignore-log-key "ve estimate in the null model" "$x" "$y" > /dev/null 2>&1 || { nd=$((nd+1)); note "  bslmm differs: $c/$(basename "$x") (log values)"; } ;;
      *) cmp -s "$x" "$y" || { nd=$((nd+1)); note "  bslmm differs: $c/$(basename "$x")"; } ;;
    esac
  done
done
note "bslmm fixed seed twice: files differing = $nd"

# 5b. matrix summaries: flipped eigenvector sign passes; perturbed kinship entry is flagged
M=$R/matrix_checks; rm -rf "$M"; mkdir -p "$M"
cp "$R"/gen_t1/eigen_bxd/eigen_bxd.eigen?.txt "$M"/
cp "$R"/gen_t1/kin_mouse_gk1/kin_mouse_gk1.cXX.txt "$M"/
python3 - "$M" <<'EOF2'
import sys
M = sys.argv[1]
U = [l.split() for l in open(M + '/eigen_bxd.eigenU.txt')]
D = [float(l) for l in open(M + '/eigen_bxd.eigenD.txt')]
for k in sorted(range(len(D)), key=lambda k: -D[k])[:3]:   # flip the 3 leading columns
    for r in U:
        r[k] = repr(-float(r[k]))
open(M + '/eigen_bxd.eigenU.txt', 'w').write('\n'.join('\t'.join(r) for r in U) + '\n')
K = [l.split() for l in open(M + '/kin_mouse_gk1.cXX.txt')]
K[2][3] = repr(float(K[2][3]) * (1 + 1e-4))   # off-grid entry, symmetric pair untouched
open(M + '/kin_mouse_gk1.cXX.txt', 'w').write('\n'.join('\t'.join(r) for r in K) + '\n')
EOF2
python3 "$G/compare.py" "$R/expected/eigen_bxd/eigen_bxd.eigenU.txt.summary.tsv.gz" "$M/eigen_bxd.eigenU.txt" > "$M/eigen.log" 2>&1
rc=$?; note "eigenvector sign flip (3 leading columns) rc=$rc -> $([ $rc -eq 0 ] && echo PASS || echo FLAGGED-WRONGLY) $(head -1 "$M/eigen.log")"
python3 "$G/compare.py" "$R/expected/kin_mouse_gk1/kin_mouse_gk1.cXX.txt.summary.tsv.gz" "$M/kin_mouse_gk1.cXX.txt" > "$M/kin.log" 2>&1
rc=$?; note "kinship entry [3,4] x (1+1e-4) rc=$rc -> $([ $rc -ne 0 ] && echo FLAGGED || echo NOT-FLAGGED): $(head -1 "$M/kin.log")"
note "expected outputs gzipped: $(du -sb "$R/expected" | cut -f1) bytes on disk-apparent; $(find "$R/expected" -type f | wc -l) files; largest: $(find "$R/expected" -type f -printf '%s %P\n' | sort -n | tail -1)"

# 6. demo.txt sanity values on the full mouse data
D=$R/demo; mkdir -p "$D"; cd "$D"
EX=$R/src/example
"$BIN" -g $EX/mouse_hs1940.geno.txt.gz -p $EX/mouse_hs1940.pheno.txt -a $EX/mouse_hs1940.anno.txt -gk -o mouse_hs1940 > gk.out 2>&1
"$BIN" -g $EX/mouse_hs1940.geno.txt.gz -p $EX/mouse_hs1940.pheno.txt -n 1 -a $EX/mouse_hs1940.anno.txt -k output/mouse_hs1940.cXX.txt -lmm -o mouse_hs1940_CD8_lmm > lmm.out 2>&1
"$BIN" -g $EX/mouse_hs1940.geno.txt.gz -p $EX/mouse_hs1940.pheno.txt -n 1 6 -a $EX/mouse_hs1940.anno.txt -k output/mouse_hs1940.cXX.txt -lmm -o mouse_hs1940_CD8MCH_lmm > mvlmm.out 2>&1
note "demo kinship[1,1:3] = $(head -1 output/mouse_hs1940.cXX.txt | cut -f1-3)"
note "demo lmm: $(grep -E 'pve estimate in the null model|se\(pve\)' output/mouse_hs1940_CD8_lmm.log.txt | tr '\n' ' ')"
note "demo lmm rs3683945: $(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i} $2=="rs3683945"{print "p_wald=" $h["p_wald"]}' output/mouse_hs1940_CD8_lmm.assoc.txt)"
note "demo mvlmm rs3683945: $(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i} $2=="rs3683945"{print "p_wald=" $h["p_wald"]}' output/mouse_hs1940_CD8MCH_lmm.assoc.txt)"
du -sh "$R/expected" | sed 's/^/expected outputs size: /' | tee -a "$SUM"
