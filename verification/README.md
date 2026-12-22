# Verification Suite

This directory contains the self-contained computational verification and
rigorous interval-arithmetic certification suite for *Global Canonical
Hamiltonian Foliation and Positive-Measure Quasi-Periodicity in Asymmetric
Structural Balance*.

## Replay

```sh
uv run --no-project --with numpy --with scipy --with mpmath python3 verification/verify.py
```

Expected runtime: ~8 seconds on a single CPU core. Expected exit status: `0`,
ending with `ALL VERIFICATION CHECKS PASSED.`

## Scope and Trust Boundary

The paper's structural theorems (`thm:global-hamiltonian-foliation`,
`prop:euler-homogeneity`, `prop:poisson-foliation`, `prop:jacobi-determinants`,
`prop:hadamard-spectrum`, `lem:zariski-full-rank`, `lem:kolmogorov-schur`,
`lem:ambient-bnf-bridge`, and the block-diagonal decoupling, KAM persistence,
embedded-torus, and Fubini measure transfer in `thm:all-even-n-refutation`) are
proved analytically in the text.

`verification/verify.py` supplies **rigorous outward-rounded interval-arithmetic
certificates** (`mpmath.iv` at 50 decimal digits of precision, built from exact
`fractions.Fraction` rational matrices with Weyl and Davis–Kahan eigenpair
enclosures) for the two explicit exact rational building-block witnesses used
in `prop:building-blocks`:
- $n=4$: the Pythagorean witness $S_4(2/7, 3/7, 6/7)$;
- $n=6$: the rational Cayley witness $S_6 = Q J_6 Q^T$, where
  $Q = (I_6 - K)(I_6 + K)^{-1}$ with $\det(I_6 + K) = 56$ and six integer
  entries $K_{12}=K_{13}=K_{35}=K_{56}=1$, $K_{24}=K_{46}=2$ (1-indexed).

Checks:
1. `[1/5]` **Global canonical Hamiltonian semi-conjugacy, $\pi$-shift
   equivariance, exact $S^1$ symmetry, and canonical gauge action:** DOP853
   integration (`rtol=1e-13`, `atol=1e-14`) comparing
   $X(t) = \Phi_A(\theta(t),\rho(t))$ against $\dot X = \operatorname{off}(X^2)$
   for odd $n=5$ ($T=0.5$) and even $n=6, 8$ ($T=50$), plus exact checks of
   $\Phi_A(\theta + \pi e_i, \rho) = D_i \Phi_A(\theta, \rho) D_i$ for all $e_i$,
   $H_{S^{-1}}(\theta + s\mathbf{1}, \rho) = H_{S^{-1}}(\theta, \rho)$, and the
   canonical gauge action $A \mapsto DAD + \operatorname{diag}(u)$ via
   $(D^2 q - u, D^{-2} r)$.
2. `[2/5]` **Jacobi bipartition-determinant conservation:** Checks all
   $\binom{6}{3}=20$ determinants at $n=6$ and all $\binom{8}{4}=70$
   determinants at $n=8$ on same-sign isoenergetic shells $\{H_A = H_0\}$ to
   $< 10^{-14}$ (verifying $\operatorname{sgn}(\det M)$ does not flip).
3. `[3/5]` **Generalized Hadamard spectrum, hyperbolic $\mathcal{E}_4$ example,
   and $c=2$ periodic orbit:** Checks the closed-form Pythagorean $n=4$
   frequencies, the purely imaginary spectrum of a non-skew diagonal conjugate
   $D S_6 D^{-1} \in \mathcal{E}_6$, the real hyperbolic eigenvalues $\pm 2$ of
   $L_{X_{\mathrm{hyp}}}$ for $B = \bigl(\begin{smallmatrix}1&1\\1&2\end{smallmatrix}\bigr)$,
   and the exact periodic orbit $\gamma_0(t) = (-ct\mathbf{1}, c^{-1}\mathbf{1})$
   at $A_0 = c X_{\mathrm{eq}}^{-1}$ for $c = 2$.
4. `[4/5]` **Rigorous interval-arithmetic certification ($n=4$ and $n=6$):**
   Constructs $S_4$ and Cayley $S_6$ in exact `fractions.Fraction` arithmetic
   (verifying $S^T = -S$, $\operatorname{diag}(S) = 0$, $S^2 = -I$ identically),
   encloses every eigenpair of $H_\circ$ via Weyl and Davis–Kahan bounds in
   `mpmath.iv` (50 dps), exhaustively certifies $|k|_1 \le 4$ Poincaré
   non-resonance $\min\operatorname{dist}((k\cdot\omega)/2, \mathbb{Z}) > 0$
   (with width $< 0.5$ guard), encloses $B_{H=0}$, $B^{\mathrm{can}}$,
   $\Delta_{\mathrm{Schur}}$, and
   $\det(D^2 \bar H_{S^{-1}}(n/2,0)) = \frac{4}{n}\det(B_{H=0}) > 0$ to width
   $< 10^{-40}$, and independently cross-checks $T^{H=0}_{00}$ against DOP853
   integration of $H_{S^{-1}}$ ($T=800$, relative error $< 4\times 10^{-5}$).
   The algebraic bridge equating `verify.py`'s third-order Poincaré–Dulac normal
   form on the $S^1$-invariant leaf $\Phi_{S^{-1}}(\{H_{S^{-1}}=0\})$ (via
   skew-symmetry of $L_S$, symplectic scaling $I_k = \frac{8}{\omega_k}|z_k|^2$,
   and the exact quadratic jet $X^{(2)}$) to Lemma 5.1's $B_{H=0}$ is proved
   explicitly in `lem:ambient-bnf-bridge` of `main.tex`.
5. `[5/5]` **Zariski full-rank witness, Lie-bracket involutivity, cubic Poisson
   rank, $n=4$ sharpness, and ambient persistence:** Checks full rank $2n$ of
   $X = C_n$ at odd $n=3,5,7$ and $X = C_n + \frac{1}{2}E_{1,5}$ at
   $n=6,7,8,10,12$, verifies $[V_i,V_j]=0$, $[V_i,W_j]=2\delta_{ij}W_j$, and
   $[W_i,W_j]=X_{ij}X_{ji}(V_i-V_j)$ at $n=6$, confirms sharpness at $n=4$
   ($\dim\mathcal{D}_X = 7$, $\operatorname{rank}\Pi = 6$), verifies
   persistence, symplecticity, and unit-circle Floquet multipliers of $\gamma_A$
   at $n=6$, and checks full rank $2n$ of $D\Phi_A$ near block-diagonal
   $A_0 = \operatorname{diag}(S_4^{-1},\dots)$ at $n=8,10,12$.
