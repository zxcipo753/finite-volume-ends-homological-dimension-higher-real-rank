# Finite-volume ends and homological dimension of discrete subgroups in higher real rank

Peiwei Wu and Qian Peng · December 27, 2026

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [MIT license](LICENSE)

## Results

Let $G$ be a connected noncompact simple real Lie group with finite center and real rank $r\ge 2$. Let $K$ be maximal compact, $d=\dim(G/K)$, and $Y=\Lambda\backslash G/K$ for a torsion-free discrete subgroup $\Lambda<G$. A horospherical lattice is a uniform lattice in the full unipotent radical of a proper real parabolic, using its connected lift in a finite central cover.

- **Theorem A.** If a component of the complement of a compact smooth domain in $Y$ has finite volume and noncompact closure, then $\Lambda$ contains a horospherical lattice. The same conclusion holds if $H_{d-1}(Y;\mathbb R)\ne 0$.
- **Theorem B.** At infinite covolume, there are exactly two possibilities. Either $Y$ has one end and $\operatorname{hd}_{\mathbb Z}\Lambda\le d-2$ for arbitrary modules, or $\Lambda$ is a uniform lattice in the kernel of the modular character of a proper real parabolic. In the second case $Y$ is a product of a closed aspherical manifold and a line, with one finite-volume and one infinite-volume end, and $\operatorname{hd}_{\mathbb Z}\Lambda=d-1$. This case is equivalent to $H_{d-1}(Y;\mathbb R)\ne 0$. The $d-2$ bound holds whenever $Y$ is noncompact and $\Lambda$ contains no horospherical lattice, and in particular for Zariski-dense adjoint image at infinite covolume.
- **Theorem C.** In rank at least three at infinite covolume, $H_c^2(Y;\mathbb Z)$ is torsion-free and the map to $H^2(Y;\mathbb Z)$ is zero integrally. For every $\varepsilon>0$ and compact $C\subset Y$, the inclusion of $\{y:\operatorname{inj}_Y(y)<\varepsilon\}\setminus C$ surjects on ordinary integral homology in degree $d-2$. If the adjoint image also contains no nonidentity unipotent, then $H_i(\Lambda;E)=0$ for $i\ge d-2$ and every submodule $E\subseteq\mathbb Z[S]$ for any $\Lambda$-set $S$.
- **Corollary D.** Under the last hypotheses of C, an integral Poincaré duality group has homological dimension at most $d-3$.
- **Theorem E.** Without nonidentity adjoint unipotents, sufficiently thin parts have zero image in the homology of $Y$ in every degree above $d-r$ with arbitrary local coefficients.
- **Theorem F.** If Cartan projections escape every bounded neighborhood of the Weyl translates of one root hyperplane, the dimension is at most $d-r$, with a refinement in terms of perpendicular roots. Escape for all roots, in particular for a regular limit cone, gives the additional bound $5d/6$ outside type $A_2$.

No ambient lattice, finite generation or uniform lower bound on injectivity radius is assumed. The final section explains the limitation of the coefficient argument in C and gives a necessary condition for a hypothetical affine crystallographic example with dense linear part in $\mathrm{SO}(4,3)$. The general $d-r$ bound for dense nonlattices and the affine question are not settled here.

## Reproduction

Run the following commands in this directory. The bibliography is part of the LaTeX source. Tectonic may download TeX packages on its first run.

```sh
tectonic main.tex
OMP_NUM_THREADS=1 python3 -I -B verify.py
```

The script uses only the Python standard library and requires assertions to be enabled. A successful run ends with `PASS: finite diagnostics only`.

## What the script checks

- Five fixed products of formal exponentials through degree six give 2,113 nonzero coefficients. The tests cover denominators and the Dynkin projection, with a leading commutator check for one word.
- The Heisenberg example checks the index-two discrepancy, 343 grid points, covolume identities from formulas for 27 diagonal scalings, and 3,125 transverse-coordinate identities for orbits of left multiplication.
- The root counts cover 2,958 choices of omitted simple roots in 38 systems of specified type and rank, including 2,943 choices in rank at least three. The script checks the heights used in the flag argument. It also uses the symmetrized Cartan matrices to count perpendicular roots for 1,172 positive wall normals, separating root lengths. These checks count individual roots without restricted multiplicities.
- The normalizer tests examine 430 nonempty closed positive-root subsets in the split systems $A_2,A_3,B_2,G_2,B_3,C_3$. They use the one-sided root description of the radical as input.
- The final arithmetic check compares dimensions for $\mathrm{SO}_0(4,3)$.

The computations are finite examples. The general denominator induction, return argument, arbitrary root multiplicities, cohomological comparison, integral localization and dimension bounds rely on the proofs in the paper.
