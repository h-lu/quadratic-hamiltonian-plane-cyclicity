# The sharp plane bound and simultaneous limits near quadratic Hamiltonian fields with a center

## Building the A4 manuscript

Run the commands below from this `paper/` directory, or run `make paper` from the repository root.
Use pdfLaTeX with AMS-LaTeX, Latin Modern, geometry, etoolbox, mathtools,
xcolor, microtype, hyperref and PGF/TikZ including arrows.meta.
All four figures are drawn in the document. No external images, shell
escape, Python, BibTeX or network access are needed to compile the paper.

~~~sh
set -eu
export SOURCE_DATE_EPOCH=1797292303 TZ=Asia/Tokyo
for pass in 1 2 3
do
  pdflatex -interaction=nonstopmode -halt-on-error -file-line-error -recorder core.tex
done
sha256sum core.pdf
~~~

The entry point is core.tex. It selects the main text in global.tex and
the nine files in proof/. References are in global.tex. Keep this
directory structure and the file names. The fixed timestamp permits a
byte comparison on the same toolchain. Different package or font versions
can affect line breaks and the PDF digest.

The reference build used pdfTeX 1.40.28 (TeX Live 2025/Debian),
LaTeX2e 2025-11-01, amsart 2.20.6, PGF/TikZ 3.1.11a, mathtools 1.31,
xcolor 3.02, microtype 3.2d and hyperref 7.01o.

## Figures

The common TikZ styles in figures/style.tex load figures/paths.tex.
Each figure file includes its caption. The mathematical text introducing
the first three figures is in those files. The discussion of Figure 4
is in proof/triangle.tex.

1. figures/levels.tex uses an equilateral drawing of the barycentric
   triangle and the oval 27xyz = 1/2. The vertical slice has t = 3/5.
   The plotted functions are Hamiltonian energies before perturbation.
2. figures/roots.tex gives two schematic graphs of the polynomial P
   divided by its leading coefficient, with the signs required
   in the two cases. The graphs are alternatives.
3. figures/escape.tex draws the common scaled ellipse and the finite
   accumulation sets for u = 0 and u = 2 in the window 0 <= x <= 4.
   Both branches continue beyond the right edge.
4. figures/turns.tex illustrates the contradiction in the joint count
   at the triangle. The open circles mark hypothetical crossings and the
   horizontal tangents mark the required stationary points.

### Optional regeneration of plotting coordinates

In a separate extracted copy, run the following commands to regenerate
figures/paths.tex with Python 3 and its standard library.

~~~sh
sha256sum figures/paths.tex
python3 -B figures/geometry.py
sha256sum figures/paths.tex
~~~

The script checks the rounded sample coordinates against the level and
branch equations. The drawing code reflects the upper branches and adds
the segment on the vertical axis. Figures 2 and 4 are drawn directly
with TikZ paths.
