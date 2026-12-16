# Golden-output tests

Safety net for GEMMA 1.0 work: every mode is run on the example data and its outputs are
compared with reference outputs produced by v0.98.5 (commit `ce5e778`).

    make golden-check                    # 1 BLAS thread
    make golden-check GOLDEN_THREADS=4

- `cases.tsv`: the command matrix (id, mode, input format, expect, gemma arguments).
  `{ex}` = `example/`, `{data}` = `test/golden/data/`, `{out}` = the run's output root;
  a case that reads `{out}/<id>/...` depends on case `<id>` and is skipped if it failed.
  `expect = xfail` marks modes that fail on v0.98.5 (e.g. BIMBAM `-gxe`, #241); once fixed,
  such a case reports `XPASS` and must be promoted to a real golden case.
- `expected/<id>/`: gzipped reference outputs, one directory per case.
- `compare.py REF NEW`: compares by column name. Rows and row order must match; string and
  integer columns exactly; numeric columns within `|new - ref| <= 1e-10 + 1e-6*|ref|`;
  `nan` must match `nan`. A missing or renamed column or file is a hard failure. Log files
  are compared on their numeric `## key = value` lines (timings, dates, versions ignored).
  `compare.py --diff REF NEW` prints the max abs/rel difference per column.
- `run.py`: runs the matrix, writes `results.csv` (runtime, peak RSS, status) and keeps
  stdout/stderr of every case in `<out>/_logs/`.
- `CHANGES.md`: deliberate, approved changes to golden outputs (issue number, approval).

To keep the reference small, mouse cases use `-nind 400` and association cases use
`example/mouse_hs1940_snps.txt` (1000 SNPs); HLC cases use every 200th SNP
(`data/HLC_snps.txt`). `data/mouse_env.txt` is a synthetic 0/1 environment for `-gxe`.

Regenerate references only from the reference binary, never from a modified build:

    python3 test/golden/run.py --gemma <ce5e778 binary> --out /tmp/g --update
