### The GEMMA user manual

The manual is a [Quarto](https://quarto.org) book in `doc/manual/` (one `.qmd` file per
chapter; it replaced the LaTeX `doc/manual.tex` in v10b). One source gives

- the website, published on GitHub Pages under `/manual/` by
  `.github/workflows/manual.yml` (on master; pull requests render it as the check
  `manual (quarto)`), and
- the release PDF, `doc/manual.pdf`.

Build locally (needs `quarto`; the PDF also a TeX engine, e.g. `quarto install tinytex`):

```bash
make -C doc html      # doc/manual/_book/index.html
make -C doc pdf       # doc/manual/_book/GEMMA-manual.pdf
make -C doc release   # ... copied to doc/manual.pdf
```

The example outputs that the manual shows are the files `doc/examples/out/*.txt`, written
by running the examples with the current build:

```bash
make -j4 && bash doc/examples/run_examples.sh
```

`doc/manual/examples_md.py` (run by `make -C doc html|pdf`) turns them into the
`doc/manual/_examples/*.md` blocks that the chapters include. The options in the Options
chapter (`11-options.qmd`) must match `gemma -h` (`test/regression/test_manual_options.py`).
