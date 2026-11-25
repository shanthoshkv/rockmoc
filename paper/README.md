# rockmoc paper

- Figures: `py -3.12 paper/make_figures.py` (from the repo root; needs `rockmoc`, matplotlib, pandas; no CFD or slow solvers run, takes about 2 min).
- Build PDF: `cd paper && latexmk -pdf rockmoc.tex` (BibTeX is run automatically and writes `rockmoc.bbl`).
- arXiv tarball: after a clean build, `cd paper && tar czf arxiv_submission.tar.gz rockmoc.tex rockmoc.bbl refs.bib figures/` (keep only the figures the .tex uses; arXiv needs the `.bbl`).
- The `% TODO: add contact email` line in `rockmoc.tex` is intentional.
