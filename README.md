# Global Canonical Hamiltonian Foliation and Positive-Measure Quasi-Periodicity in Asymmetric Structural Balance

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25545956-blue.svg)](https://doi.org/10.5281/zenodo.25545956) · Originally published 2026-12-22 ([10.5281/zenodo.25545957](https://doi.org/10.5281/zenodo.25545957))

*Tavis Rudd · December 2026*

- [Manuscript (PDF)](https://tavisrudd.github.io/hamiltonian-foliation-asymmetric-balance/main.pdf) · [LaTeX source](main.tex) · [Verification suite](verification/README.md)

## Overview

We prove that the asymmetric pure-influence ordinary differential equation of structural balance, $\dot{X} = \mathrm{off}(X^2)$ on the space $V$ of real $n \times n$ matrices with zero diagonal, admits an exact global family of semi-conjugate $n$-degree-of-freedom canonical Hamiltonian systems for every integer $n \ge 2$. For every invertible $A \in \mathrm{GL}_n(\mathbf{R})$, the real-analytic Hamiltonian

$$H_A(\theta, \rho) = -\sum_{i=1}^{n} \log \rho_i - 2 \log\bigl|\det\bigl(\mathrm{diag}(\cos\theta)\, A + \mathrm{diag}(\sin\theta)\bigr)\bigr|$$

on $(\mathbf{R}/2\pi\mathbf{Z})^n \times \mathbf{R}_{>0}^n$ with the standard Darboux symplectic form $\sum_{i=1}^{n} d\theta_i \wedge d\rho_i$ is globally semi-conjugate to $\dot{X} = \mathrm{off}(X^2)$ via an explicit smooth map $\Phi_A$.

As a consequence, we refute Conjecture 1(i) of Cisneros-Velarde, Friedkin, Proskurnikov, and Bullo (2021) for every even $n = 2m \ge 6$ by a self-contained argument combining an analytic proof with a finite interval-arithmetic certificate (and, combined with the $n = 4$ refutation of Rudd (2026), for every even $n \ge 4$): the set of initial matrices in $V \cong \mathbf{R}^{n(n-1)}$ whose trajectories remain bounded, smooth, and quasi-periodic on embedded real-analytic invariant $2m$-tori for all time—neither reaching structural balance nor blowing up—has strictly positive $n(n-1)$-dimensional Lebesgue measure. This resolves the "sufficiently large $n$" clause left open at $n = 4$ and explains why all $\binom{2m}{m}$ degree-$m$ bipartition determinants are exact global first integrals of $\dot{X} = \mathrm{off}(X^2)$.

## Verification

All structural theorems are proved analytically in [main.tex](main.tex). The two finite building-block Kolmogorov twist certificates (the explicit rational $n = 4$ Pythagorean witness and the explicit rational $n = 6$ Cayley witness) are certified rigorously in outward-rounded 50-digit interval arithmetic (`mpmath.iv`) in [verification/verify.py](verification/verify.py) (see [verification/README.md](verification/README.md)):

```sh
uv run --no-project --with numpy --with scipy --with mpmath python3 verification/verify.py
```

## Build

```sh
make check
```

## AI assistance

This project was developed with extensive assistance from OpenAI Codex and Anthropic Claude. Under the author's direction, the systems assisted with proof exploration, literature research, exact computation, verification, and manuscript drafting and revision. The author checked the resulting arguments, computations, code, and cited sources, reviewed and edited all AI-assisted material, and assumes responsibility for all content.

## Citation

Tavis Rudd, *Global Canonical Hamiltonian Foliation and Positive-Measure Quasi-Periodicity in Asymmetric Structural Balance*, December 2026. DOI: [10.5281/zenodo.25545956](https://doi.org/10.5281/zenodo.25545956).

## License

This work is licensed under [CC BY 4.0](LICENSE).
