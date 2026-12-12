# Research preprints

SHIN09-git · 12 December 2026 · Unrefereed, with AI assistance acknowledged in each manuscript.

- [A global phase diagram and energy barriers for planar two-site Lennard-Jones cells](../output/pdf/two-site-landscape.pdf) · [LaTeX source](two-site-landscape.tex). Sections 1-6 classify the minimizing shifts, Section 7 classifies the critical orbits and Sections 8-11 give sharp separation, path and filling results. The appendices describe the interval calculations and their scope.

The numerical and interval certificates are reproducible without generating the papers. See [the reproduction guide](../REPRODUCE.md). The main certificate snapshot is [a8167f6](https://github.com/SHIN09-git/lj-two-site-phase-diagram/tree/a8167f6a1305a0e8e6ab2cf7ad488482929d5df8). Corresponding links in the text use immutable revisions.

## Building the PDF files

Install pdfLaTeX with Latin Modern, geometry, amsmath, amssymb, amsthm, booktabs, graphicx, xcolor and hyperref. At the repository root, with Python 3.10 or later and the packages below, run

```sh
python -m pip install reportlab pypdf
python -B paper/build.py
```

The checked build uses Python 3.12, ReportLab 4.4.9, pypdf 6.21.4 and MiKTeX pdfTeX 1.40.28. Other TeX distributions may give slightly different page breaks. The builder draws vector plates with ReportLab, runs pdfLaTeX three times and checks pagination, text, links and references before copying the PDF files to [the output directory](../output/pdf). Intermediate files are placed in `tmp/pdfs/`. The builder checks the local targets of repository links. It does not require network access or rerun the interval verification.

[The landscape plates](figures.py) use the graph approximations in [phase_model.csv](../phase_model.csv), the Bravais path from [barrier_paths.csv](../barrier_paths.csv) and a finite sum for the illustrative relaxed path along grid sides. The proofs use bounds on the infinite sums. No conclusions are based on pixels or sampled energies.
