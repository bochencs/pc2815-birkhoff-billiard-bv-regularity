# PC-2815 · Birkhoff billiards with a BV curvature derivative

**Partial progress on the caustic-collar problem for convex planar billiards.** A jump in the derivative of continuous curvature leaves a fourth-order signature in the longest inscribed polygons. A full caustic collar rules out that signature.

Assume a regular $C^2$ boundary with absolutely continuous curvature $\kappa$ whose arclength derivative has bounded variation. Let $P_q$ be the greatest perimeter of an ordered once-around inscribed $q$-gon, and $P_q(z)$ the greatest such perimeter through $z$.

- **A · Pinned perimeter.** With positive curvature, any nonzero jump of $\kappa_s$ implies $\limsup_{q\to\infty}q^4\max_z(P_q-P_q(z))>0$. No collar is needed. Countably many jumps of either sign and a singular continuous part are allowed.
- **B · Regularity.** A full caustic collar forces positive curvature and a $C^3$ boundary.
- **C · Removable singularities.** Under the same collar and BV hypotheses, smoothness outside a finite set implies global $C^\infty$ smoothness.

The [proof](PROOF.md) defines the collar in §1. Its main calculation, §§3–6, lets the optimizing vertices shift rather than freezing a uniform grid. The limiting energy charges both the cost of that shift and its effect on the jump phases. Two pins detect the signed jump measure even when its total mass is zero. Section 7 removes exceptional points by varying a pin in the plane.

These are nonperturbative results. They require neither an initially smooth boundary, central symmetry, nor closeness to an ellipse. **They do not resolve the unrestricted $C^2$ conjecture.** Continuous curvature need not satisfy the BV derivative assumption, and B alone need not supply the smooth arcs used in C.

## Reproduce the checks

With Python 3 and NumPy, SciPy and SymPy installed, run from this directory:

```sh
python certify_pc2815.py
shasum -a 256 -c SHA256SUMS.txt
```

The offline script checks **11 exact identities**: the first-variation density, four endpoint values and slopes, three kernel statistics, two expansions and the mesh identity. A separate exact hinge integral checks the sign independently.

The numerical experiment in [§8](PROOF.md#8-a-one-jump-example) solves the internal reflection equations by tridiagonal Newton iteration with residual below $2\times10^{-14}$. It scans 32 pin phases and refines the best candidate locally. The table gives $q^4$ times the candidate perimeter gap; the last row evaluates the analytic formula $A^3|b|/256$.

| Period | Positive radius perturbation | Negative radius perturbation |
| ---: | ---: | ---: |
| 5 | 1.260174 | 1.106468 |
| 10 | 1.297565 | 1.100932 |
| 20 | 1.306872 | 1.100446 |
| 40 | 1.309198 | 1.100360 |
| 80 | 1.309780 | 1.100341 |
| Limit | 1.309974 | 1.100334 |

The curvature-derivative jump has sign opposite to the perturbation. Each column must approach its target with decreasing relative error, below 0.1% at periods 40 and 80. These are finite-period checks of stationary candidates, not certificates of global maximality or a formal verification of the proof.

## References

- V. Lazutkin (1973), *The existence of caustics for a billiard problem in a convex domain*, [DOI](https://doi.org/10.1070/IM1973v007n01ABEH001932). Accumulating invariant curves need not fill a collar.
- J. Mather (1982), *Glancing billiards*, [DOI](https://doi.org/10.1017/S0143385700001681). A flat point obstructs grazing invariant separators. Section 2 proves the positivity needed here directly.
- S. Marvizi and R. Melrose (1982), *Spectral invariants of convex planar regions*, [DOI](https://doi.org/10.4310/jdg/1214437138). Smooth periodic length asymptotics differ from the pinned problem, where reflection at the pin is not imposed.
- A. Hubacher (1987), *Instability of the boundary in the billiard ball problem*, [DOI](https://doi.org/10.1007/BF01212321). The discontinuity there is in curvature itself, not its derivative.
- M. Bialy (1993), *Convex billiards and a theorem by E. Hopf*, Math. Z. 214, 147–154. The Hopf rigidity result concerns the full phase space rather than a shallow collar.
- A. Avila, J. De Simoi and V. Kaloshin (2016), [*An integrable deformation of an ellipse of small eccentricity is an ellipse*](https://annals.math.princeton.edu/2016/184-2/p05). Local rigidity near small-eccentricity ellipses.
- V. Kaloshin and A. Sorrentino (2018), [arXiv:1612.09194](https://arxiv.org/abs/1612.09194). Local Birkhoff rigidity near ellipses under high regularity and perturbative control.
- M. Bialy and A. Mironov (2022), [DOI](https://doi.org/10.4007/annals.2022.196.1.2). A $C^2$ rigidity result with central symmetry and a foliation reaching a four-periodic graph.
- I. Koval, [arXiv:2111.12171](https://arxiv.org/abs/2111.12171), [Inventiones Mathematicae (2026)](https://doi.org/10.1007/s00222-025-01397-y). Local rational integrability beyond a cutoff, with high regularity and exceptional eccentricities.

Two preprints dated **24 September 2026** both assume a regular **$C^\infty$ boundary with positive curvature**:

1. *Continuous Phase Foliations Create Analytic Caustic Collars*, Theorems 1.1, 1.3 and 3.1. The stated input is a continuous foliation by invariant essential circles on an open annulus containing a full grazing strip. It does not assume smooth initial phase leaves. Compare §2.3 for rational rotations.
2. *Rigidity of Smooth Billiards with a Continuous Caustic Collar*, Definition 1.1 and Theorem 1.2. The physical collar theorem requires smooth regular strictly convex caustics and concludes that the table is an ellipse.

For C with initially nonsmooth leaves, §2 supplies the phase foliation and C supplies the smooth boundary. **Conditional on the preprints' claims**, apply the phase result first to obtain an analytic physical collar, then the physical rigidity result to conclude ellipticity. Neither claim is an input to A–C.
