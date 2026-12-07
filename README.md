# Nonlinear order-contact rigidity of the Newton difference-quotient limit on everywhere-differentiable functions

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24945419.svg)](https://doi.org/10.5281/zenodo.24945419)

## Abstract

Algebraic characterizations of the derivative operator, via linear point derivations (Newns and Walker, 1956) or nonlinear Leibniz and chain-rule equations (K\"onig and Milman, 2018), break down on the natural domain $\mathcal{D}(\mathbb{R})$ of everywhere-differentiable functions $f : \mathbb{R} \to \mathbb{R}$: derivatives $f'$ need not lie in $C(\mathbb{R})$, while for operators into $\mathbb{R}^{\mathbb{R}}$ (even on $C^1(\mathbb{R})$) the cotangent quotient $I_{x_0}/(\mathbb{R}(x - x_0) \oplus I_{x_0}^2)$ is infinite-dimensional. Meanwhile, Courr\`ege-type comparison characterizations (Guillen and Schwab, 2019) require $C^2$ paraboloids and Lipschitz continuity, both unavailable on $C^1(\mathbb{R})$ and $\mathcal{D}(\mathbb{R})$. We first prove an exact Peano-limit identification $I_{x_0}^2 = (x - x_0)I_{x_0} = \{h \in \mathcal{D}_{x_0} : h(x_0) = 0,\, \lim_{x \to x_0} h(x)/(x - x_0)^2 \in \mathbb{R}\}$ in the pointwise differentiability ring $\mathcal{D}_{x_0}$, yielding $2^{|\mathbb{R}|}$ wild linear Leibniz derivations on $C^1(\mathbb{R})$ and $\mathcal{D}(\mathbb{R})$. We then construct an integral-free rational-spline global $C^1(\mathbb{R})$ envelope $M(u) \ge |r(u)|$ with $M(0) = M'(0) = 0$ for every tangent-zero $r \in \mathcal{D}(\mathbb{R})$, and prove that on $\mathcal{A} \in \{C^1(\mathbb{R}), \mathcal{D}(\mathbb{R}), \mathcal{D}_{x_0}\}$, assuming no linearity, homogeneity, product/chain rule, or continuity on $T$ or $Tf$, three axioms (Galilean shear equivariance, Fermat global extremality, and global contact comparison) uniquely force $(Tf)(x) = \lim_{h \to 0} (f(x+h) - f(x))/h$. Closed-form counterexamples prove strict mutual independence of the axioms.

## What was done

- Exact Peano-limit identification of I_{x_0}^2 and breakdown of linear derivations (Proposition 1): proves I_{x_0}^2 = (x - x_0) I_{x_0} = {h in D_{x_0} : h(x_0) = 0, lim_{x -> x_0} h(x)/(x - x_0)^2 in R} in the pointwise differentiability ring D_{x_0}, showing {|x - x_0|^(1 + alpha)}_{alpha in (0, 1)} is uncountably linearly independent modulo R . 1 (+) R(x - x_0) (+) I_{x_0}^2 and generating 2^|R| wild linear Leibniz derivations on C^1(R) and D(R).
- Integral-free global C^1 rational-spline majorant and nonlinear order-contact rigidity (Lemma 2 & Theorem 3): constructs an explicit non-negative M in C^1(R) from rational arches u^2/(delta_n + |u|) and locally finite cubic splines satisfying M(x_0) = M'(x_0) = 0 and |r(x)| <= M(x) for every tangent-zero r in D(R) without invoking integration, and proves that on C^1(R), D(R), and D_{x_0}—with zero linearity, Leibniz/chain-rule, or continuity assumptions on T or Tf—Galilean shear equivariance, Fermat global extremality, and global contact comparison uniquely force (Tf)(x) = lim_{h -> 0} (f(x + h) - f(x))/h.
- Strict mutual independence of (G), (F), and (M) (Proposition 5): constructs three explicit closed-form integral-free counterexample operators T_{no-G}, T_{no-F}, and T_{no-M} on C^1(R) and D(R).

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (9 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; under a second) checking rational-arch derivative identities over Q, the global C^1 rational-spline majorant across 12 orders of magnitude, and all three mutual-independence counterexample operators. |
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
  doi    = {10.5281/zenodo.24945419},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
