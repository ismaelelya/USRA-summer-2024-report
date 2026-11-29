# USRA Summer 2024 report

**Chromatic Symmetric Functions and Log Concavity**  
Zareen Hyatt and Ismael El Yassini

The manuscript is [report.tex](report.tex), with the compiled
[report.pdf](report.pdf). The shared bibliography is in
[path_chromatic_refs.bib](path_chromatic_refs.bib). The **figures**
directory contains the three figure files used in the manuscript.

To build from this folder, run:

~~~sh
./build_report.sh
~~~

The build uses pdfLaTeX, latexmk and Biber, with the amsart, geometry,
graphicx, AMS, TikZ, booktabs, needspace, hyperref and biblatex packages.

The [computations guide](computations/README.md) describes the scripts,
three executed SageMath notebooks, and exact results that accompany
the report. The archived saturation log is an input to the historical
comparison. The [antidiagonal proof notes](docs/antidiagonal_unimodality_proof.md) describe the finite certificate
and its use in both proofs.
