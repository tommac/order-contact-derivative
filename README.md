# Nonlinear order-contact rigidity of the Newton difference-quotient limit on everywhere-differentiable functions

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25182678.svg)](https://doi.org/10.5281/zenodo.25182678)

## Abstract

Operator-equation characterizations of the derivative (K\"onig and Milman, 2018) assume continuous outputs in $C(\Omega)$ and thus do not apply directly to everywhere-differentiable functions $\mathcal{D}(\mathbb{R})$ (where $f'$ can be discontinuous) or to codomain $\mathbb{R}^{\mathbb{R}}$, while linear point derivations (Newns and Walker, 1956) face infinite-dimensional cotangent quotients and second-order comparison tests (Courr\`ege, 1966; Guillen and Schwab, 2019) require $C^2$ regularity. Writing $\kappa = |\mathbb{R}|$, we prove the exact Peano identification $I_{x_0}^2 = (x - x_0)I_{x_0} = \{h \in \mathcal{D}_{x_0} : h(x_0) = 0,\, \lim_{x \to x_0} h(x)/(x - x_0)^2 \in \mathbb{R}\}$ in the pointwise differentiability ring $\mathcal{D}_{x_0}$ and establish the dimension dichotomy $\dim_{\mathbb{R}}(I_{x_0}(\mathcal{A})/I_{x_0}(\mathcal{A})^2) = \kappa$ for $\mathcal{A} \in \{C^1(\mathbb{R}), \mathcal{D}(\mathbb{R})\}$ ($2^{\kappa}$ wild linear derivations) versus $2^{\kappa}$ on $\mathcal{D}_{x_0}$ ($2^{2^{\kappa}}$ wild derivations). Next, using the same-domain majorant $E(x) = \sqrt{r(x)^2 + (x - x_0)^4}$, we show without linearity, product/chain rules, or continuity that Galilean shear equivariance, Fermat global extremality, and global contact comparison characterize $(Tf)(x) = \lim_{h \to 0} (f(x+h) - f(x))/h$ for $T : \mathcal{A} \to \mathbb{R}^{\mathbb{R}}$ on $\mathcal{A} \in \{C^1(\mathbb{R}), \mathcal{D}(\mathbb{R})\}$ and $\tau(f) = \lim_{h \to 0}(f(x_0+h)-f(x_0))/h$ for $\tau : \mathcal{D}_{x_0} \to \mathbb{R}$. Separately, we construct an integral-free rational-spline global $C^1(\mathbb{R})$ majorant $M \ge |r|$ ($M(x_0) = M'(x_0) = 0$) for rough residuals $r \in \mathcal{D}(\mathbb{R}) \setminus C^1(\mathbb{R})$, and prove mutual independence of the axioms.

## What was done

- Exact Peano-limit identification of I_{x_0}^2 and exact cotangent dimensions (Proposition 1): proves I_{x_0}^2 = (x - x_0) I_{x_0} = {h in D_{x_0} : h(x_0) = 0, lim_{x -> x_0} h(x)/(x - x_0)^2 in R}, establishing dim_R(I_{x_0}(A)/I_{x_0}(A)^2) = |R| on A in {C^1(R), D(R)} (via continuity on Q, giving 2^|R| wild linear derivations) versus dim_R(I_{x_0}(D_{x_0})/I_{x_0}(D_{x_0})^2) = 2^|R| on D_{x_0} (via dyadic-ray indicator families, giving 2^(2^|R|) wild derivations).
- Nonlinear order-contact rigidity via elementary same-domain majorants and a separate cross-regularity C^1 rational-spline envelope (Theorem 2, Theorem 4 & Corollary 3): proves directly via the elementary majorant E(x) = sqrt(r(x)^2 + (x - x_0)^4) in A (and max(+-r, 0) in D_{x_0}) that Galilean shear equivariance, Fermat global extremality, and global contact comparison uniquely force T = D : A -> R^R on A in {C^1(R), D(R)} and tau(f) = f'(x_0) on D_{x_0}, while establishing as an independent cross-regularity theorem an integral-free global C^1(R) rational-spline majorant M >= |r| (M(x_0) = M'(x_0) = 0) for rough tangent-zero r in D(R) \ C^1(R).
- Strict mutual independence of (G), (F), and (M) (Proposition 5): constructs three explicit closed-form integral-free counterexample operators T_{no-G}, T_{no-F}, and T_{no-M} on C^1(R) and D(R).

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (7 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) symbolically verifying rational-arch derivative/bound polynomials in Q[delta, u] and shear identities, and checking both E(u) and the truncated M_{30,6} envelope (with analytic two-sided annulus bounds) on an uncapped everywhere-differentiable witness. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026ordercontactderiv,
  author = {Maciejewski, Tom},
  title  = {Nonlinear order-contact rigidity of the {Newton} difference-quotient limit on everywhere-differentiable functions},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.25182678},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
