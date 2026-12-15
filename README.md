# The sharp plane bound and simultaneous limits near quadratic Hamiltonian fields with a center

**Haibo Lu · Shanghai Institute of Technology**

[Read the 63-page illustrated preprint](manuscript.pdf) · [Browse the TeX sources](paper) · [Browse the mathematical checks](checks) · [Verify the downloads](SHA256SUMS)

## The question

Start with a real planar Hamiltonian vector field of degree **exactly two** that has a center. Perturb its coefficients in the full space of real vector fields of degree at most two; the perturbation need not preserve Hamiltonian structure or reversibility. How many isolated periodic orbits can **one and the same** nearby field have anywhere in the plane? Where can those orbits go as the perturbation vanishes?

## Main results

| Base Hamiltonian | Sharp whole-plane bound |
| --- | ---: |
| A level contains a triangle formed by three real lines | **3** |
| Every other genuinely quadratic Hamiltonian base with a center | **2** |

**Theorem 1.1** counts total multiplicity, using the order of vanishing of the first-return displacement. The neighborhood is allowed to depend on the base. The count includes cycles that travel beyond every fixed disk and is not restricted to a neighborhood of any one period annulus. The bound is attained by distinct hyperbolic cycles along a single straight line in coefficient space; their limits can be any prescribed distinct regular ovals of the base. Three cycles at a triangular base are nested with alternating stability; two distinct cycles in the nontriangular case have opposite stability.

**Theorem 1.2** classifies where cycles can accumulate and which limits can occur together. At a triangular base, any three finite levels can be prescribed: the center, regular ovals, or the full outer boundary of the period annulus. At a nontriangular base, any two individually available positions can be prescribed together, including the refined escape limits where available. Repeated positions are allowed: distinct hyperbolic cycles can tend to the same set along one smooth perturbation curve. Escape is possible precisely when the cubic homogeneous part of the Hamiltonian has a repeated linear factor. For a double factor, the same scaled outer limit can correspond to different finite accumulation sets in the original coordinates.

These are results near the stated Hamiltonian bases. They are not an upper bound for arbitrary quadratic systems or a result about perturbations of a linear center.

## How the proof works

- **Nontriangular bases:** In suitable coordinates the dynamics reduce to Liénard-type equations. Comparisons of weighted travel times on the two velocity branches control finite loops, degenerate boundaries and distant wells. When nests can occur on both sides of a separating line, the same quadratic polynomial controls the signs on both sides. Two cycles on one side and a cycle on the other require incompatible root signs. This is why separate local bounds cannot simply be added.
- **The triangular base:** Uniform division near the families of centers and estimates for the return displacement near the three-saddle boundary let the proof count interior and boundary cycles together. The key comparison is made with one perturbation, not with independently chosen coefficients in different regions.
- **Sharpness and simultaneous limits:** Interpolation at regular ovals gives sharpness along one straight line. For a prescribed list that includes repeated or boundary limits, the proof first chooses nearby Hamiltonian ovals and then constructs a single smooth curve carrying the required hyperbolic cycles. At a double direction at infinity, one common rescaling tracks the outer shape, while a minimum-coordinate limit distinguishes the finite accumulation sets.

A reading route: **p. 3** shows how three cycles can approach two positions, **p. 28** illustrates the shared-polynomial obstruction, **p. 30** separates the scaled limit from the finite accumulation set, and **p. 53** shows the extra stationary point in the triangular count. The diagrams illustrate the proofs; plotted ovals and hypothetical crossings are not numerical certificates for limit cycles.

## Relation to earlier work

- [Gavrilov (2001)](https://doi.org/10.1007/s002220000112) proved a sharp plane bound of two under four distinct affine critical values. [Gavrilov and Iliev (2000)](https://doi.org/10.1017/S0143385700000936) treated a reversible family. Earlier work also counted cycles near individual period annuli, including annuli with [elliptic segment loops](https://doi.org/10.1017/S0143385702000184) and a [non-Morse critical point](https://doi.org/10.1006/jdeq.1999.3704).
- [Gavrilov and Iliev (2015)](https://doi.org/10.1016/j.anihpc.2013.12.001) proved an upper bound of three near quadratic Hamiltonian two-saddle loops and their closed annuli. Their plane result has specific critical-point and critical-value hypotheses; they conjectured that the optimal bound is two. The present manuscript obtains a multiplicity bound of two throughout the plane for the covered nontriangular bases, including the two-saddle cases with a center.
- The number three at the triangular base has precedents: [Iliev (1996)](https://doi.org/10.1006/jdeq.1996.0097) proved cyclicity three for the open annulus, and [Xiong, Han and Xiao (2021)](https://doi.org/10.1016/j.jde.2021.01.016) constructed at least three cycles from the triangle itself. The contribution here is the joint, sharp whole-plane upper count and the prescribed simultaneous limits, not the first construction of three cycles.
- [Gavrilov and Iliev (2002)](https://doi.org/10.4153/CJM-2002-038-6) studied bifurcation at infinity in families with a receding focus. The present manuscript counts escaping cycles together with finite ones and distinguishes the scaled geometry from the finite accumulation sets in the double-factor case.

## Source files and reproducibility

No ZIP is needed. Browse the files on GitHub or clone the repository.

| Path | Contents |
| --- | --- |
| [`manuscript.pdf`](manuscript.pdf) | The 63-page illustrated A4 preprint |
| [`paper/`](paper) | Complete TeX sources; entry point: [`paper/core.tex`](paper/core.tex) |
| [`paper/figures/`](paper/figures) | The four TikZ figures, plotting-coordinate generator and checked coordinates |
| [`checks/`](checks) | Three Python scripts for algebraic identities and rational sign tests, with expected output |
| [`SHA256SUMS`](SHA256SUMS) | Checksums of the manuscript, source files and accompanying checks |

Run from the repository root:

~~~sh
sha256sum -c SHA256SUMS
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
make checks
make figures
make paper
~~~

`make paper` needs pdfLaTeX and the packages listed in the [build notes](paper/README.md); no Python packages or external graphics are needed to compile the manuscript. The output is `build/core.pdf`. With the reference TeX Live 2025 toolchain it matches the released PDF byte for byte. `make figures` checks the generated coordinates without touching the source tree. The scripts check selected algebraic identities and exact rational enclosures; they do not replace the paper's proofs.

**Version:** v1.0.1 reorganizes the reproducibility materials as browsable files; the preprint is unchanged from v1.0.0. This repository does not claim journal acceptance or formal verification of the full manuscript.
