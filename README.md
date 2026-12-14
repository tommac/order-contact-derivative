# Nonlinear order-contact rigidity of the Newton difference-quotient limit on everywhere-differentiable functions

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25205180.svg)](https://doi.org/10.5281/zenodo.25205180)

## Abstract

Operator-equation characterizations of the derivative (K\"onig and Milman, 2018) stipulate continuous outputs in $C(\Omega)$ and thus do not apply directly to everywhere-differentiable functions $\mathcal{D}(\mathbb{R})$ (where $f'$ may be discontinuous) or to unrestricted codomain $\mathbb{R}^{\mathbb{R}}$, while linear point derivations (Newns and Walker, 1956) face infinite-dimensional cotangent quotients and min–max representations of comparison-preserving operators (Courr\`ege, 1966; Guillen and Schwab, 2019) require linearity or Lipschitz continuity and admit second-order or nonlocal generators. Writing $\kappa = |\mathbb{R}|$, we prove the exact Peano identification $I_{x_0}^2 = (x - x_0)I_{x_0} = \{h \in \mathcal{D}_{x_0} : h(x_0) = 0,\, \lim_{x \to x_0} h(x)/(x - x_0)^2 \in \mathbb{R}\}$ in the pointwise differentiability ring $\mathcal{D}_{x_0}$, establish the choice-free lower bound $|I_{x_0}(\mathcal{D}_{x_0})/I_{x_0}(\mathcal{D}_{x_0})^2| \ge 2^{\kappa}$ in $\mathrm{ZF}$, and prove in $\mathrm{ZFC}$ the Hamel dimension jump from $\kappa$ on $C^1(\mathbb{R})$ and $\mathcal{D}(\mathbb{R})$ ($2^{\kappa}$ normalized wild linear derivations) to $2^{\kappa}$ on $\mathcal{D}_{x_0}$ ($2^{2^{\kappa}}$ wild derivations). Using the same-domain majorant $E(x) = \sqrt{r(x)^2 + (x - x_0)^4}$, we show without linearity, product/chain rules, or continuity that Galilean shear equivariance, Fermat global extremality, and global contact comparison characterize $(Tf)(x) = \lim_{h \to 0} (f(x+h) - f(x))/h$ for $T : \mathcal{A} \to \mathbb{R}^{\mathbb{R}}$ on $\mathcal{A} \in \{C^1(\mathbb{R}), \mathcal{D}(\mathbb{R})\}$ and $\tau(f) = f'(x_0)$ on $\mathcal{D}_{x_0}$. Because $E$ need not be $C^1(\mathbb{R})$ when $r \in \mathcal{D}(\mathbb{R}) \setminus C^1(\mathbb{R})$, we construct an integral-free global $C^1(\mathbb{R})$ majorant series of rational arches and locally finite cubic ramps, and prove nonredundancy of the three axioms.

## What was done

- Exact Peano-limit identification of I_{x_0}^2 and ZF/ZFC cotangent dichotomy (Proposition 1): proves I_{x_0}^2 = (x - x_0) I_{x_0} = {h in D_{x_0} : h(x_0) = 0, lim_{x -> x_0} h(x)/(x - x_0)^2 in R}, establishes the choice-free ZF lower bound |I_{x_0}(D_{x_0})/I_{x_0}(D_{x_0})^2| >= 2^|R| via dyadic-ray families, and proves in ZFC the Hamel dimension jump from |R| on C^1(R) and D(R) (2^|R| normalized wild linear derivations) to 2^|R| on D_{x_0} (2^(2^|R|) wild derivations).
- Nonlinear order-contact rigidity and integral-free global C^1(R) envelope (Theorem 2, Corollary 3, Remark 4, & Theorem 5): proves via the elementary same-domain majorant E(x) = sqrt(r(x)^2 + (x - x_0)^4) that Galilean shear equivariance (G), Fermat global extremality (F), and global contact comparison (M) characterize T = D : A -> R^R on A in {C^1(R), D(R)} and tau(f) = f'(x_0) on D_{x_0}; demonstrates both when E fails to be C^1 and when E remains C^1 despite unbounded r'; and constructs in ZF an integral-free global C^1(R) majorant series of rational arches and locally finite cubic ramps forcing T = D on D(R) under C^1-restricted tests (F_{C^1}) and (M_{C^1}).
- Nonredundancy of (G), (F), and (M) (Proposition 6): constructs three explicit closed-form integral-free counterexample operators T_{no-G}, T_{no-F} (shear-equivariant), and T_{no-M} on C^1(R) and D(R).

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (8 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) checking exact Q[delta, u] rational-arch derivative bounds (|phi_n'| < 1), 7-variable Q-polynomial shear equivariance/invariance identities, exact Fraction dyadic thresholds delta_n = 2^(-2n-4), and sampled numerical evaluations of E(u), M_{30,6}(u), and the r_1/r_2 regularity witnesses. |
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
  doi    = {10.5281/zenodo.25205180},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
