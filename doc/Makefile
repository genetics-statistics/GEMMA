# The user manual is a Quarto book in doc/manual (v10b; the LaTeX manual.tex was retired).
#   make manual    HTML book (manual/_book/) and PDF (manual/_book/GEMMA-manual.pdf)
#   make html | pdf
#   make release   the PDF copied to doc/manual.pdf (the release PDF)
# Needs quarto (https://quarto.org) and, for the PDF, a TeX engine (quarto install tinytex,
# or PDF_ENGINE=tectonic). The example outputs come from examples/out/*.txt, written by
# examples/run_examples.sh with a built bin/gemma.
QUARTO ?= quarto
PDF_ENGINE ?= xelatex

all: manual

manual: html pdf

examples:
	python3 manual/examples_md.py

html: examples
	cd manual && $(QUARTO) render --to html

pdf: examples
	cd manual && $(QUARTO) render --to pdf -M pdf-engine:$(PDF_ENGINE)

release: pdf
	cp manual/_book/GEMMA-manual.pdf manual.pdf

clean:
	rm -rf manual/_book manual/_examples manual/.quarto

.PHONY: all manual examples html pdf release clean
