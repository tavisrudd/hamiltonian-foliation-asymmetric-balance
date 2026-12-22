"""
Self-contained computational verification and rigorous interval certification for:
  "Global Canonical Hamiltonian Foliation and Positive-Measure
   Quasi-Periodicity in Asymmetric Structural Balance"

Checks:
  [1/5] Global canonical Hamiltonian semi-conjugacy X(t) = Phi_A(theta(t), rho(t))
        on (R / 2 pi Z)^n x R_{>0}^n for odd n = 5 and even n = 6, 8 (crossing ~16
        projective chart boundaries), exact pi-shift equivariance for all e_i,
        exact S^1 symmetry H_{S^{-1}}(theta + s 1, rho) = H_{S^{-1}}(theta, rho),
        and exact canonical gauge action A -> D A D + diag(u) via (D^2 q - u, D^{-2} r).
  [2/5] Exact Jacobi bipartition-determinant conservation on isoenergetic shells
        {H_A = H_0} for all 20 bipartitions at n = 6 and all 70 at n = 8 (verifying
        also that det M does not change sign).
  [3/5] Generalized Hadamard spectrum on E_{2m}:
        - Exact Pythagorean S_4(2/7, 3/7, 6/7) frequencies
        - Non-skew diagonal conjugate D S_6 D^{-1} in E_6 (purely imaginary spectrum)
        - Non-skew hyperbolic counterexample in E_4 (B = [[1,1],[1,2]], explicitly
          verifying real eigenvalues +-2 of L_{X_hyp})
        - Exact periodic orbit gamma_0(t) = (-c t 1, c^{-1} 1) at A_0 = c X_eq^{-1} for c = 2.
  [4/5] RIGOROUS INTERVAL-ARITHMETIC CERTIFICATION (mpmath.iv, 45-digit outward-rounded
        intervals + exact fractions.Fraction matrix construction, Weyl + Davis-Kahan
        eigenpair enclosures) of the two explicit rational witnesses:
        - n = 4 Pythagorean S_4(2/7, 3/7, 6/7)
        - n = 6 Rational Cayley S_6 = Q J_6 Q^T, Q = (I_6 - K)(I_6 + K)^{-1} (det(I_6+K) = 56).
        Certifies strictly positive |k|_1 <= 4 Poincare resonance gaps and strictly
        positive Kolmogorov Hessian determinants det(D^2 H_bar(n/2, 0)) > 0, plus
        independent float64 cross-check of B^{can} = B_{H=0} + (1/n) omega omega^T
        and DOP853 ODE frequency regression of T^{H=0}_{00}.
  [5/5] Zariski full-rank witness X = C_n + (1/2) E_{1,5} (n = 6, 7, 8, 10, 12),
        sharpness at n = 4 (generic rank 7/8), ambient persisting elliptic periodic
        orbit gamma_A at n = 6, and full rank 2n of D Phi_A near block-diagonal
        A_0 = diag(S_4^{-1}, ...) at n = 8, 10, 12.

Replay:
  uv run --no-project --with numpy --with scipy --with mpmath python3 verification/verify.py
"""

from fractions import Fraction
from itertools import combinations, product
import mpmath as mp
from mpmath import iv
import numpy as np
from scipy.integrate import solve_ivp


def off(M):
    A = M.copy()
    np.fill_diagonal(A, 0.0)
    return A


def exact_S4_frac():
    a, b, c0 = Fraction(2, 7), Fraction(3, 7), Fraction(6, 7)
    S = [
        [Fraction(0), a, b, c0],
        [-a, Fraction(0), c0, -b],
        [-b, -c0, Fraction(0), a],
        [-c0, b, -a, Fraction(0)],
    ]
    Ssq = _exact_mat_mul(S, S)
    for i in range(4):
        assert S[i][i] == 0
        for j in range(4):
            assert S[i][j] == -S[j][i]
            assert Ssq[i][j] == Fraction(-1 if i == j else 0)
    return S


def _exact_mat_mul(A, B):
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def _exact_mat_inv(A):
    n = len(A)
    M = [row[:] + [Fraction(1 if i == j else 0) for j in range(n)] for i, row in enumerate(A)]
    for col in range(n):
        piv = next(r for r in range(col, n) if M[r][col] != 0)
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][j] - fac * M[col][j] for j in range(2 * n)]
    return [row[n:] for row in M]


def exact_S6_frac():
    """Exact rational Cayley witness S_6 = Q J_6 Q^T in O(6, Q) cap so(6, Q) with det(I_6+K) = 56."""
    n = 6
    J6 = [[Fraction(0)] * n for _ in range(n)]
    for k in range(3):
        J6[2 * k][2 * k + 1] = Fraction(1)
        J6[2 * k + 1][2 * k] = Fraction(-1)
    K = [[Fraction(0)] * n for _ in range(n)]
    for i, j, v in [(0, 1, 1), (0, 2, 1), (1, 3, 2), (2, 4, 1), (3, 5, 2), (4, 5, 1)]:
        K[i][j] = Fraction(v)
        K[j][i] = Fraction(-v)
    I = [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    IpK = [[I[i][j] + K[i][j] for j in range(n)] for i in range(n)]
    ImK = [[I[i][j] - K[i][j] for j in range(n)] for i in range(n)]
    Q = _exact_mat_mul(ImK, _exact_mat_inv(IpK))
    QT = [[Q[j][i] for j in range(n)] for i in range(n)]
    S6 = _exact_mat_mul(_exact_mat_mul(Q, J6), QT)
    S6sq = _exact_mat_mul(S6, S6)
    for i in range(n):
        assert S6[i][i] == 0
        for j in range(n):
            assert S6[i][j] == -S6[j][i]
            assert S6sq[i][j] == Fraction(-1 if i == j else 0)
    return S6


def frac_to_np(M):
    return np.array([[float(x) for x in row] for row in M], dtype=float)


def pythagorean_S4():
    return frac_to_np(exact_S4_frac())


def rational_cayley_S6():
    return frac_to_np(exact_S6_frac())


def X_from_tr(A, th, rho):
    """Smooth semi-conjugacy Phi_A(theta, rho) on (R / 2 pi Z)^n x R_{>0}^n."""
    n = A.shape[0]
    c = np.cos(th)
    s = np.sin(th)
    M = c[:, None] * A + np.diag(s)
    Minv = np.linalg.inv(M)
    AMinv = A @ Minv
    Q = np.zeros((n, n))
    for i in range(n):
        if abs(c[i]) >= abs(s[i]):
            Q[i, :] = Minv[i, :] / c[i]
        else:
            Q[i, :] = -AMinv[i, :] / s[i]
    inv_sr = 1.0 / np.sqrt(rho)
    X = (inv_sr[:, None] * Q) * inv_sr[None, :]
    np.fill_diagonal(X, 0.0)
    return X


def H_A(A, th, rho):
    c = np.cos(th)
    s = np.sin(th)
    return float(-np.sum(np.log(rho)) - 2.0 * np.log(abs(np.linalg.det(c[:, None] * A + np.diag(s)))))


def rhs_A(A, t, z):
    n = A.shape[0]
    th = z[:n]
    rho = z[n:]
    c = np.cos(th)
    s = np.sin(th)
    M = c[:, None] * A + np.diag(s)
    dM = -s[:, None] * A + np.diag(c)
    Minv = np.linalg.inv(M)
    return np.concatenate([-1.0 / rho, 2.0 * np.sum(dM * Minv.T, axis=1)])


def rhs_X_flat(n, t, y):
    X = y.reshape((n, n))
    return off(X @ X).ravel()


def check_part1_semiconjugacy():
    print("[1/5] Global canonical Hamiltonian semi-conjugacy, pi-shift equivariance, S^1 & gauge symmetry")
    # (a) Odd n = 5 generic invertible zero-diagonal X0
    rng = np.random.default_rng(505)
    X5 = off(rng.standard_normal((5, 5)))
    X5 /= np.linalg.norm(X5)
    A5 = np.linalg.inv(X5)
    sol_tr = solve_ivp(
        lambda t, z: rhs_A(A5, t, z), [0.0, 0.5],
        np.concatenate([np.zeros(5), np.ones(5)]),
        method="DOP853", rtol=1e-13, atol=1e-14,
    )
    sol_X = solve_ivp(
        lambda t, y: rhs_X_flat(5, t, y), [0.0, 0.5], X5.ravel(),
        method="DOP853", rtol=1e-13, atol=1e-14,
    )
    err5 = float(np.linalg.norm(
        X_from_tr(A5, sol_tr.y[:5, -1], sol_tr.y[5:, -1]) - sol_X.y[:, -1].reshape((5, 5))
    ))
    dH5 = abs(H_A(A5, sol_tr.y[:5, -1], sol_tr.y[5:, -1]) - H_A(A5, np.zeros(5), np.ones(5)))
    assert err5 < 1e-12 and dH5 < 1e-12, (err5, dH5)

    # (b) Exact pi-shift equivariance for ALL e_i, exact S^1 symmetry, and canonical gauge symmetry
    S6 = rational_cayley_S6()
    A6 = np.linalg.inv(S6)
    th_test = np.array([0.13, -0.27, 0.41, -0.19, 0.33, -0.08])
    rho_test = np.array([1.1, 0.9, 1.2, 0.85, 1.05, 0.95])
    X_base = X_from_tr(A6, th_test, rho_test)
    max_eq_err = 0.0
    for i in range(6):
        th_shift = th_test.copy()
        th_shift[i] += np.pi
        Di = np.ones(6)
        Di[i] = -1.0
        Di_mat = np.diag(Di)
        max_eq_err = max(max_eq_err, float(np.linalg.norm(X_from_tr(A6, th_shift, rho_test) - Di_mat @ X_base @ Di_mat)))
    s1_err = abs(H_A(A6, th_test + 0.73, rho_test) - H_A(A6, th_test, rho_test))

    # Canonical gauge action A_tilde = D A D + diag(u), (q_tilde, r_tilde) = (D^2 q - u, D^{-2} r)
    d_vec = np.array([1.1, 0.85, 1.25, 0.9, 1.05, 0.95])
    u_vec = np.array([0.2, -0.15, 0.3, -0.1, 0.05, -0.25])
    D_mat = np.diag(d_vec)
    A_tilde = D_mat @ A6 @ D_mat + np.diag(u_vec)
    q_base = np.tan(th_test)
    r_base = rho_test * (np.cos(th_test) ** 2)
    q_tilde = (d_vec ** 2) * q_base - u_vec
    r_tilde = (d_vec ** -2) * r_base
    th_tilde = np.arctan(q_tilde)
    rho_tilde = r_tilde / (np.cos(th_tilde) ** 2)
    gauge_X_err = float(np.linalg.norm(X_from_tr(A_tilde, th_tilde, rho_tilde) - X_base))
    gauge_H_err = abs((H_A(A_tilde, th_tilde, rho_tilde) - H_A(A6, th_test, rho_test)) + 2.0 * np.sum(np.log(d_vec)))
    assert max_eq_err < 1e-14 and s1_err < 1e-14 and gauge_X_err < 1e-13 and gauge_H_err < 1e-13

    # (c) Even n = 6, 8 generic ambient X0 = S + 0.02 v_amb over T = 50 (~16 chart crossings)
    S4 = pythagorean_S4()
    S8 = np.block([[S4, np.zeros((4, 4))], [np.zeros((4, 4)), S4]])
    errs = {}
    for n, S in [(6, S6), (8, S8)]:
        v_amb = off(np.random.default_rng(999 + n).standard_normal((n, n)))
        v_amb /= np.linalg.norm(v_amb)
        X0 = S + 0.02 * v_amb
        A = np.linalg.inv(X0)
        sol_tr = solve_ivp(
            lambda t, z: rhs_A(A, t, z), [0.0, 50.0],
            np.concatenate([np.zeros(n), np.ones(n)]),
            method="DOP853", rtol=1e-13, atol=1e-14,
        )
        sol_X = solve_ivp(
            lambda t, y: rhs_X_flat(n, t, y), [0.0, 50.0], X0.ravel(),
            method="DOP853", rtol=1e-13, atol=1e-14,
        )
        err = float(np.linalg.norm(
            X_from_tr(A, sol_tr.y[:n, -1], sol_tr.y[n:, -1]) - sol_X.y[:, -1].reshape((n, n))
        ))
        dH = abs(H_A(A, sol_tr.y[:n, -1], sol_tr.y[n:, -1]) - H_A(A, np.zeros(n), np.ones(n)))
        assert err < 1e-10 and dH < 1e-11, (n, err, dH)
        errs[n] = (err, dH)
    print(f"  PASS (n=5 err={err5:.2e}; n=6 err={errs[6][0]:.2e}; n=8 err={errs[8][0]:.2e}; eq={max_eq_err:.2e}; gauge={gauge_X_err:.2e})")


def check_part2_jacobi_determinants():
    print("[2/5] Exact Jacobi bipartition-determinant formula on isoenergetic shells {H_A = H_0}")
    S4 = pythagorean_S4()
    S6 = rational_cayley_S6()
    S8 = np.block([[S4, np.zeros((4, 4))], [np.zeros((4, 4)), S4]])
    for n, S in [(6, S6), (8, S8)]:
        m = n // 2
        v_amb = off(np.random.default_rng(999 + n).standard_normal((n, n)))
        v_amb /= np.linalg.norm(v_amb)
        X0 = S + 0.05 * v_amb
        A = np.linalg.inv(X0)
        H0 = H_A(A, np.zeros(n), np.ones(n))
        sgn0 = np.sign(np.linalg.det(A))
        rng = np.random.default_rng(77 + n)
        th = rng.standard_normal(n) * 0.25
        rho = np.exp(rng.standard_normal(n) * 0.25)
        sgn1 = np.sign(np.linalg.det(np.cos(th)[:, None] * A + np.diag(np.sin(th))))
        assert sgn1 == sgn0, "Sampled point crossed det(M)=0 component boundary"
        dH = H_A(A, th, rho) - H0
        rho_iso = rho * np.exp(dH / n)
        X_iso = X_from_tr(A, th, rho_iso)
        all_idx = set(range(n))
        max_err = 0.0
        for I in combinations(range(n), m):
            J = tuple(sorted(all_idx - set(I)))
            d0 = float(np.linalg.det(X0[np.ix_(I, J)]))
            d1 = float(np.linalg.det(X_iso[np.ix_(I, J)]))
            max_err = max(max_err, abs(d1 - d0))
        assert max_err < 1e-14, (n, max_err)
    print("  PASS (all 20 dets at n=6 and 70 dets at n=8 conserved to < 1e-14 on same-sign {H_A = H_0})")


def check_part3_hadamard_spectrum():
    print("[3/5] Generalized Hadamard spectrum on E_{2m}, hyperbolic E_4 example, and c=2 orbit")
    S4 = pythagorean_S4()
    assert np.linalg.norm(S4 @ S4 + np.eye(4)) < 1e-14
    H4 = -(S4 * S4.T)
    ev4 = np.sort(np.linalg.eigvalsh(H4))
    omega4 = np.sqrt(2.0 * (1.0 - ev4[:-1]))
    expected4 = np.sort([
        2.0 * np.sqrt((3.0 / 7.0) ** 2 + (6.0 / 7.0) ** 2),
        2.0 * np.sqrt((2.0 / 7.0) ** 2 + (6.0 / 7.0) ** 2),
        2.0 * np.sqrt((2.0 / 7.0) ** 2 + (3.0 / 7.0) ** 2),
    ])
    assert np.max(np.abs(np.sort(omega4) - expected4)) < 1e-14

    S6 = rational_cayley_S6()
    D = np.diag([1.0, 1.15, 0.88, 1.07, 0.93, 1.04])
    Xeq = D @ S6 @ np.linalg.inv(D)
    assert np.linalg.norm(Xeq @ Xeq + np.eye(6)) < 1e-13
    assert np.linalg.norm(Xeq + Xeq.T) > 0.1
    H_circ = -(Xeq * Xeq.T)
    assert np.linalg.norm(H_circ - H_circ.T) < 1e-14 and np.min(H_circ) >= -1e-15
    ev6 = np.linalg.eigvalsh(H_circ)
    omega6_pred = np.sort(np.sqrt(2.0 * (1.0 - ev6[:-1])))
    idx = [(i, j) for i in range(6) for j in range(6) if i != j]
    L = np.zeros((len(idx), len(idx)))
    for col, (i, j) in enumerate(idx):
        E = np.zeros((6, 6))
        E[i, j] = 1.0
        Y = off(Xeq @ E + E @ Xeq)
        L[:, col] = [Y[p, q] for p, q in idx]
    eigs = np.linalg.eigvals(L)
    assert np.max(np.abs(eigs.real)) < 1e-12
    pos_im = np.sort(eigs.imag[eigs.imag > 1e-6])
    expected_im = np.sort(np.concatenate([omega6_pred, np.full(3, 2.0)]))
    assert np.max(np.abs(pos_im - expected_im)) < 1e-12

    # General non-skew X_eq in E_4 with hyperbolic eigenvalues +-2 (explicitly checking L_{X_hyp})
    B = np.array([[1.0, 1.0], [1.0, 2.0]])
    X_hyp = np.block([[np.zeros((2, 2)), B], [-np.linalg.inv(B), np.zeros((2, 2))]])
    assert np.linalg.norm(X_hyp @ X_hyp + np.eye(4)) < 1e-14
    idx4 = [(i, j) for i in range(4) for j in range(4) if i != j]
    L_hyp = np.zeros((12, 12))
    for col, (i, j) in enumerate(idx4):
        E = np.zeros((4, 4))
        E[i, j] = 1.0
        Y = off(X_hyp @ E + E @ X_hyp)
        L_hyp[:, col] = [Y[p, q] for p, q in idx4]
    eigs_hyp = np.linalg.eigvals(L_hyp)
    real_eigs = np.sort(eigs_hyp[np.abs(eigs_hyp.imag) < 1e-10].real)
    assert abs(real_eigs[0] - (-2.0)) < 1e-12 and abs(real_eigs[-1] - 2.0) < 1e-12

    # Exact periodic orbit gamma_0(t) = (-c t 1, c^{-1} 1) at A_0 = c X_eq^{-1} for c = 2
    c_val = 2.0
    X_c2 = c_val * S4
    A0_c2 = c_val * np.linalg.inv(X_c2)
    z_t = np.concatenate([-c_val * 0.37 * np.ones(4), (1.0 / c_val) * np.ones(4)])
    dz = rhs_A(A0_c2, 0.37, z_t)
    assert np.linalg.norm(dz - np.concatenate([-c_val * np.ones(4), np.zeros(4)])) < 1e-14
    assert np.linalg.norm(X_from_tr(A0_c2, z_t[:4], z_t[4:]) - X_c2) < 1e-14
    print(f"  PASS (Pythagorean S_4 freqs={np.round(expected4, 6)}; non-skew E_6 max|Re|={np.max(np.abs(eigs.real)):.2e}; hyp E_4 +-2; c=2 orbit exact)")


def certify_witness_interval(label, S_frac):
    """
    Rigorous outward-rounded interval-arithmetic certification (mpmath.iv, 45 dps)
    of |k|_1 <= 4 Poincare non-resonance and det(D^2 H_bar(n/2, 0)) > 0
    for an exact rational skew-orthogonal witness S_frac in O(2m, Q) cap so(2m, Q).
    """
    mp.mp.dps = 55
    iv.dps = 50
    assert mp.mp.prec >= iv.prec
    n = len(S_frac)
    d = n - 1
    frac_to_iv = lambda f: iv.mpf(f.numerator) / iv.mpf(f.denominator)
    hi = lambda x: mp.mpf(x.b.mid)
    conj = lambda z: iv.mpc(z.real, -z.imag)

    H_frac = [[S_frac[i][j] * S_frac[i][j] for j in range(n)] for i in range(n)]
    H_mp = mp.matrix([[mp.mpf(H_frac[i][j].numerator) / mp.mpf(H_frac[i][j].denominator) for j in range(n)] for i in range(n)])
    evals_mp, evecs_mp = mp.eigh(H_mp)

    H_iv = [[frac_to_iv(H_frac[i][j]) for j in range(n)] for i in range(n)]
    lam_iv, V_iv, r_bounds, v_hats = [], [], [], []
    for k in range(n):
        vk = [evecs_mp[i, k] for i in range(n)]
        if k < d:
            mean = sum(vk) / n
            vk = [x - mean for x in vk]
        nrm = mp.sqrt(sum(x * x for x in vk))
        vk = [x / nrm for x in vk]
        v_hats.append(vk)
        v_i = [iv.mpf(x) for x in vk]
        v_nrm = iv.sqrt(sum(x * x for x in v_i))
        lh = iv.mpf(evals_mp[k])
        res2 = iv.mpf(0)
        for i in range(n):
            Hv_i = sum(H_iv[i][j] * v_i[j] for j in range(n))
            diff = Hv_i - lh * v_i[i]
            res2 += diff * diff
        rk = iv.sqrt(iv.mpf([0, max(mp.mpf(0), hi(res2))])) / v_nrm
        rb = hi(rk)
        r_bounds.append(rb)
        lam_iv.append(iv.mpf(evals_mp[k]) + iv.mpf([-rb, rb]))

    assert iv.mpf(1) in lam_iv[d], (label, lam_iv[d])
    # Weyl eigenvalue separation (via iv lower bounds) + Davis-Kahan eigenvector enclosures
    for k in range(d):
        gap = min(abs(lam_iv[k] - lam_iv[j]).a for j in range(n) if j != k)
        assert gap > 1e-4, (label, k, gap)
        v_i = [iv.mpf(x) for x in v_hats[k]]
        v_nrm_err_iv = abs(iv.sqrt(sum(x * x for x in v_i)) - 1)
        err_v_iv = iv.mpf(2) * (iv.mpf(r_bounds[k]) / iv.mpf(gap) + v_nrm_err_iv)
        err_v = hi(err_v_iv)
        vk_iv = [iv.mpf(x) + iv.mpf([-err_v, err_v]) for x in v_hats[k]]
        assert iv.mpf(0) in sum(vk_iv), (label, k)
        V_iv.append(vk_iv)

    omega_iv = [iv.sqrt(2 * (1 - lam_iv[k])) for k in range(d)]

    # Exhaustive interval certification of |k|_1 <= 4 Poincare non-resonance
    min_gap = iv.mpf(10)
    for L1 in range(1, 5):
        for ks in product(range(-L1, L1 + 1), repeat=d):
            if sum(abs(x) for x in ks) != L1:
                continue
            nz = [x for x in ks if x != 0]
            if nz[0] < 0:
                continue
            val = sum(ks[j] * omega_iv[j] for j in range(d)) / 2
            assert (val.b - val.a) < 0.5, (label, ks, val)
            nearest = int(round(float(val.mid)))
            dist = abs(val - nearest)
            assert dist.a > 0, (label, ks, dist)
            if dist.a < min_gap.a:
                min_gap = dist

    S_iv = [[frac_to_iv(S_frac[i][j]) for j in range(n)] for i in range(n)]
    idx = [(i, j) for i in range(n) for j in range(n) if i != j]
    N = len(idx)

    def v2m(v):
        M = [[iv.mpc(0)] * n for _ in range(n)]
        for c_i, (i, j) in enumerate(idx):
            M[i][j] = v[c_i]
        return M

    E_cols, F_cols = [], []
    for k in range(d):
        vk = V_iv[k]
        ek = [(vk[i] + vk[j]) * S_iv[i][j] for i, j in idx]
        fk = [(2 / omega_iv[k]) * sum(S_iv[i][t] * vk[t] * S_iv[t][j] for t in range(n)) for i, j in idx]
        E_cols.append(ek)
        F_cols.append(fk)

    Vc = (
        [[iv.mpc(E_cols[k][r], -F_cols[k][r]) for r in range(N)] for k in range(d)]
        + [[iv.mpc(E_cols[k][r], F_cols[k][r]) for r in range(N)] for k in range(d)]
    )
    norm2_Vc = [sum(Vc[a][r].real ** 2 + Vc[a][r].imag ** 2 for r in range(N)) for a in range(2 * d)]

    def Pc_dot(a, vec):
        return sum(conj(Vc[a][r]) * vec[r] for r in range(N)) / norm2_Vc[a]

    def Q_vec(u, w):
        U = v2m(u)
        W = v2m(w)
        return [sum(U[i][t] * W[t][j] + W[i][t] * U[t][j] for t in range(n)) / 2 for i, j in idx]

    th_basis = (
        [[iv.mpc(0, 2) / omega_iv[k] * V_iv[k][i] for i in range(n)] for k in range(d)]
        + [[iv.mpc(0, -2) / omega_iv[k] * V_iv[k][i] for i in range(n)] for k in range(d)]
    )
    dr_basis = [[-2 * V_iv[k][i] for i in range(n)] for k in range(d)] * 2

    F2 = [[[iv.mpc(0)] * (2 * d) for _ in range(2 * d)] for _ in range(2 * d)]
    H_perp = [[None] * (2 * d) for _ in range(2 * d)]
    for p in range(2 * d):
        for q in range(p, 2 * d):
            qvec = Q_vec(Vc[p], Vc[q])
            f2_pq = [Pc_dot(a, qvec) for a in range(2 * d)]
            F2[p][q] = f2_pq
            F2[q][p] = f2_pq

            tp, tq = th_basis[p], th_basis[q]
            rp, rq = dr_basis[p], dr_basis[q]
            tp_IH_tq = sum(tp[i] * tq[i] for i in range(n)) - sum(
                tp[i] * H_iv[i][j] * tq[j] for i in range(n) for j in range(n)
            )
            c_par = (sum(rp[i] * rq[i] for i in range(n)) / 2 + tp_IH_tq) / n

            Q1_p = [[iv.mpc(0) if i == j else -sum(S_iv[i][t] * tp[t] * S_iv[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
            Q1_q = [[iv.mpc(0) if i == j else -sum(S_iv[i][t] * tq[t] * S_iv[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
            SDtpS = [[sum(S_iv[i][t] * tp[t] * S_iv[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
            SDtqS = [[sum(S_iv[i][t] * tq[t] * S_iv[t][j] for t in range(n)) for j in range(n)] for i in range(n)]

            X2_pq = []
            for i, j in idx:
                q2_th = (
                    sum(SDtpS[i][t] * tq[t] * S_iv[t][j] + SDtqS[i][t] * tp[t] * S_iv[t][j] for t in range(n))
                    + S_iv[i][j] * (tp[j] * tq[j] + tp[i] * tq[i])
                ) / 2
                q2_mix = -((rp[i] + rp[j]) * Q1_q[i][j] + (rq[i] + rq[j]) * Q1_p[i][j]) / 4
                q2_r = (
                    iv.mpf(3) / 8 * (rp[i] * rq[i] + rp[j] * rq[j])
                    + iv.mpf(1) / 8 * (rp[i] * rq[j] + rq[i] * rp[j])
                    - c_par
                ) * S_iv[i][j]
                X2_pq.append(q2_th + q2_mix + q2_r)
            proj = [Pc_dot(a, X2_pq) for a in range(2 * d)]
            hvec = [X2_pq[r] - sum(Vc[a][r] * proj[a] for a in range(2 * d)) for r in range(N)]
            H_perp[p][q] = hvec
            H_perp[q][p] = hvec

    lam_c = [iv.mpc(0, omega_iv[k]) for k in range(d)] + [iv.mpc(0, -omega_iv[k]) for k in range(d)]
    h2 = [[[None] * (2 * d) for _ in range(2 * d)] for _ in range(2 * d)]
    for p in range(2 * d):
        for q in range(2 * d):
            for a in range(2 * d):
                denom = lam_c[p] + lam_c[q] - lam_c[a]
                assert iv.mpf(0) not in denom.imag, (label, p, q, a, denom)
                h2[p][q][a] = F2[p][q][a] / denom

    B_H0 = iv.matrix(d, d)
    B_can = iv.matrix(d, d)
    for j in range(d):
        for k in range(d):
            kb = k + d
            if j == k:
                cm_v = [4 * a + 2 * b for a, b in zip(Q_vec(Vc[j], H_perp[j][kb]), Q_vec(Vc[kb], H_perp[j][j]))]
                df2 = 4 * sum(F2[j][r][j] * h2[j][kb][r] for r in range(2 * d)) + 2 * sum(F2[kb][r][j] * h2[j][j][r] for r in range(2 * d))
                val = Pc_dot(j, cm_v) + df2
            else:
                q1 = Q_vec(Vc[j], H_perp[k][kb])
                q2 = Q_vec(Vc[k], H_perp[j][kb])
                q3 = Q_vec(Vc[kb], H_perp[j][k])
                cm_v = [4 * (a + b + c) for a, b, c in zip(q1, q2, q3)]
                df2 = 4 * sum(
                    F2[j][r][j] * h2[k][kb][r] + F2[k][r][j] * h2[j][kb][r] + F2[kb][r][j] * h2[j][k][r]
                    for r in range(2 * d)
                )
                val = Pc_dot(j, cm_v) + df2
            assert iv.mpf(0) in val.real, (label, j, k, val.real)
            B_H0[j, k] = (omega_iv[k] / 8) * val.imag
            B_can[j, k] = B_H0[j, k] + (omega_iv[j] * omega_iv[k]) / n

    for j in range(d):
        for k in range(j + 1, d):
            assert iv.mpf(0) in (B_H0[j, k] - B_H0[k, j]), (label, j, k)
    det_BH0 = iv.det(B_H0)
    det_Bcan = iv.det(B_can)
    assert iv.mpf(0) not in det_Bcan, (label, det_Bcan)
    det_H = (iv.mpf(4) / n) * det_BH0
    schur = (n * det_BH0) / det_Bcan
    assert det_H.a > 0, (label, det_H)
    for name, iv_val in [
        ("min_gap", min_gap),
        ("det_BH0", det_BH0),
        ("det_Bcan", det_Bcan),
        ("schur", schur),
        ("det_H", det_H),
    ]:
        assert (iv_val.b - iv_val.a) < mp.mpf("1e-40"), (label, name, iv_val.b - iv_val.a)
    T00_mid = float((2 * B_H0[0, 0] / omega_iv[0]).mid)
    omega0_mid = float(omega_iv[0].mid)
    return min_gap, det_BH0, det_Bcan, schur, det_H, omega0_mid, T00_mid


def check_part4_building_blocks():
    print("[4/5] Rigorous interval certification (mpmath.iv, 50 dps) of explicit rational S_4 & Cayley S_6")
    for label, S_frac in [
        ("n=4 Pythagorean S_4(2/7,3/7,6/7)", exact_S4_frac()),
        ("n=6 Rational Cayley S_6 (det(I+K)=56)", exact_S6_frac()),
    ]:
        min_gap, det_BH0, det_Bcan, schur, det_H, omega0_mid, T00_mid = certify_witness_interval(label, S_frac)

        # Independent DOP853 ODE cross-check of T^{H=0}_{00}
        S = frac_to_np(S_frac)
        n = S.shape[0]
        A = np.linalg.inv(S)
        _, evecs = np.linalg.eigh(-(S * S.T))
        v0 = evecs[:, 0]
        eps = 0.01
        rho0 = np.exp(-2.0 * eps * v0)
        assert abs(H_A(A, np.zeros(n), rho0)) < 1e-14

        def zero_cross(t, z):
            return float(v0 @ (z[n:] - 1.0))

        zero_cross.direction = -1
        sol = solve_ivp(
            lambda t, z: rhs_A(A, t, z), [0.0, 800.0],
            np.concatenate([np.zeros(n), rho0]),
            method="DOP853", rtol=1e-13, atol=1e-14, events=zero_cross,
        )
        omega0_ode = 2.0 * np.pi / float(np.mean(np.diff(sol.t_events[0])))
        T00_ode = (omega0_ode - omega0_mid) / (eps ** 2)
        rel_err = abs(T00_ode - T00_mid) / max(abs(T00_mid), 1e-6)
        assert rel_err < 5e-3, (label, T00_ode, T00_mid, rel_err)
        print(
            f"  {label}:\n"
            f"    res_gap(|k|<=4) in [{mp.nstr(min_gap.a.mid, 8)}, {mp.nstr(min_gap.b.mid, 8)}] > 0\n"
            f"    det(B_H0)       in [{mp.nstr(det_BH0.a.mid, 8)}, {mp.nstr(det_BH0.b.mid, 8)}] > 0\n"
            f"    det(B^can)      in [{mp.nstr(det_Bcan.a.mid, 8)}, {mp.nstr(det_Bcan.b.mid, 8)}]\n"
            f"    Delta_Schur     in [{mp.nstr(schur.a.mid, 8)}, {mp.nstr(schur.b.mid, 8)}]\n"
            f"    det(D^2 H_bar)  in [{mp.nstr(det_H.a.mid, 8)}, {mp.nstr(det_H.b.mid, 8)}] > 0\n"
            f"    ODE cross-check T^{{H=0}}_{{00}}: BNF={T00_mid:.6f}, ODE={T00_ode:.6f} (rel err={rel_err:.2e})"
        )


def check_part5_zariski_and_ambient():
    print("[5/5] Zariski full-rank witness (n=6,7,8,10,12), n=4 sharpness (rank 7/8), ambient gamma_A (n=6), & block-diag rank")
    for n in (6, 7, 8, 10, 12):
        X = np.zeros((n, n))
        for i in range(n):
            X[i, (i + 1) % n] = 1.0
        X[0, 4] = 0.5
        assert abs(abs(np.linalg.det(X)) - 1.0) < 1e-12
        cols = []
        for k in range(n):
            E = np.zeros((n, n))
            E[k, k] = 1.0
            cols.append(off(E @ X + X @ E).ravel())
            cols.append(off(X @ E @ X).ravel())
        rk = int(np.linalg.matrix_rank(np.column_stack(cols), tol=1e-10))
        assert rk == 2 * n, (n, rk)

    # Sharpness at n = 4: generic rank is 7 = 2n - 1
    X4_rand = off(np.random.default_rng(42).standard_normal((4, 4)))
    cols4 = []
    for k in range(4):
        E = np.zeros((4, 4))
        E[k, k] = 1.0
        cols4.append(off(E @ X4_rand + X4_rand @ E).ravel())
        cols4.append(off(X4_rand @ E @ X4_rand).ravel())
    assert int(np.linalg.matrix_rank(np.column_stack(cols4), tol=1e-10)) == 7

    # Ambient persisting elliptic periodic orbit gamma_A at n = 6 (near rational Cayley S_6)
    eps = 1e-7
    S4 = pythagorean_S4()
    S6 = rational_cayley_S6()
    n = 6
    v_amb = off(np.random.default_rng(999 + n).standard_normal((n, n)))
    v_amb /= np.linalg.norm(v_amb)
    X0 = S6 + 0.02 * v_amb
    A = np.linalg.inv(X0)
    H0 = H_A(A, np.zeros(n), np.ones(n))
    d1 = n - 1

    def poincare_map(z2d):
        th = np.append(z2d[:d1], 0.0)
        rho_d = z2d[d1:]
        c = np.cos(th)
        s = np.sin(th)
        log_det = np.log(abs(np.linalg.det(c[:, None] * A + np.diag(s))))
        rho_last = np.exp(-H0 - np.sum(np.log(rho_d)) - 2.0 * log_det)
        z0 = np.concatenate([th, rho_d, [rho_last]])

        def ev(t, z):
            return z[d1] + np.pi

        ev.terminal = True
        ev.direction = -1
        sol = solve_ivp(
            lambda t, z: rhs_A(A, t, z), [0.0, 5.0], z0,
            method="DOP853", rtol=1e-13, atol=1e-14, events=ev,
        )
        zf = sol.y_events[0][0]
        th_out = ((zf[:d1] + np.pi / 2.0) % np.pi) - np.pi / 2.0
        return np.concatenate([th_out, zf[n : n + d1]])

    z = np.concatenate([np.zeros(d1), np.ones(d1)])
    for _ in range(8):
        f = poincare_map(z) - z
        if np.linalg.norm(f) < 1e-12:
            break
        J = np.zeros((2 * d1, 2 * d1))
        for k in range(2 * d1):
            e = np.zeros(2 * d1)
            e[k] = eps
            J[:, k] = (poincare_map(z + e) - poincare_map(z - e)) / (2.0 * eps)
        z -= np.linalg.solve(J - np.eye(2 * d1), f)

    assert float(np.linalg.norm(poincare_map(z) - z)) < 1e-12
    J = np.zeros((2 * d1, 2 * d1))
    for k in range(2 * d1):
        e = np.zeros(2 * d1)
        e[k] = eps
        J[:, k] = (poincare_map(z + e) - poincare_map(z - e)) / (2.0 * eps)
    Omega = np.block([[np.zeros((d1, d1)), np.eye(d1)], [-np.eye(d1), np.zeros((d1, d1))]])
    assert float(np.linalg.norm(J.T @ Omega @ J - Omega)) < 1e-5
    assert float(np.max(np.abs(np.abs(np.linalg.eigvals(J)) - 1.0))) < 1e-5

    # Check Lie-bracket involutivity, cubic Poisson bivector Pi, odd-cycle rank, and n=4 rank(Pi)=6
    rng_p = np.random.default_rng(2026)
    X6 = off(rng_p.standard_normal((6, 6)))
    def _Vi(M, i):
        E = np.zeros_like(M); E[i, i] = 1.0; return E @ M + M @ E
    def _Wi(M, i):
        E = np.zeros_like(M); E[i, i] = 1.0; return off(M @ E @ M)
    def _br(F, G, M, h=1e-6):
        return (G(M + h * F(M)) - G(M - h * F(M))) / (2 * h) - (F(M + h * G(M)) - F(M - h * G(M))) / (2 * h)
    for i in range(6):
        for j in range(6):
            assert np.max(np.abs(_br(lambda M, i=i: _Vi(M, i), lambda M, j=j: _Vi(M, j), X6))) < 1e-8
            assert np.max(np.abs(_br(lambda M, i=i: _Vi(M, i), lambda M, j=j: _Wi(M, j), X6) - (2.0 if i == j else 0.0) * _Wi(X6, j))) < 1e-8
            assert np.max(np.abs(_br(lambda M, i=i: _Wi(M, i), lambda M, j=j: _Wi(M, j), X6) - X6[i, j] * X6[j, i] * (_Vi(X6, i) - _Vi(X6, j)))) < 1e-8
    for n_odd in (3, 5, 7):
        C = np.zeros((n_odd, n_odd))
        for k in range(n_odd):
            C[k, (k + 1) % n_odd] = 1.0
        cols = [_Vi(C, k).ravel() for k in range(n_odd)] + [_Wi(C, k).ravel() for k in range(n_odd)]
        assert np.linalg.matrix_rank(np.column_stack(cols)) == 2 * n_odd
    X4 = off(rng_p.standard_normal((4, 4)))
    idx4 = [(i, j) for i in range(4) for j in range(4) if i != j]
    Pi4 = np.zeros((12, 12))
    for k in range(4):
        v = np.array([_Vi(X4, k)[i, j] for i, j in idx4])
        w = np.array([_Wi(X4, k)[i, j] for i, j in idx4])
        Pi4 += 0.5 * (np.outer(w, v) - np.outer(v, w))
    assert np.linalg.matrix_rank(Pi4) == 6

    # Full rank 2n of D Phi_A near block-diagonal A_0 = diag(S_4^{-1}, ...) at n = 8, 10, 12
    for name, blocks in [
        ("n=8 (4+4)", [S4, S4]),
        ("n=10 (4+6)", [S4, S6]),
        ("n=12 (4+4+4)", [S4, S4, S4]),
    ]:
        nb = sum(b.shape[0] for b in blocks)
        A0 = np.zeros((nb, nb))
        pos = 0
        for b in blocks:
            k = b.shape[0]
            A0[pos : pos + k, pos : pos + k] = np.linalg.inv(b)
            pos += k
        E = np.random.default_rng(77 + nb).standard_normal((nb, nb))
        Ab = A0 + 0.02 * E / np.linalg.norm(E)
        th = np.random.default_rng(88 + nb).standard_normal(nb) * 0.15
        rho = np.exp(np.random.default_rng(99 + nb).standard_normal(nb) * 0.15)
        J_phi = np.zeros((nb * nb, 2 * nb))
        for k in range(nb):
            e = np.zeros(nb)
            e[k] = 1.0
            J_phi[:, k] = ((X_from_tr(Ab, th + eps * e, rho) - X_from_tr(Ab, th - eps * e, rho)) / (2.0 * eps)).ravel()
            J_phi[:, nb + k] = ((X_from_tr(Ab, th, rho + eps * e) - X_from_tr(Ab, th, rho - eps * e)) / (2.0 * eps)).ravel()
        sv = np.linalg.svd(J_phi, compute_uv=False)
        assert int(np.sum(sv > 1e-6)) == 2 * nb, (name, sv[-1])
    print("  PASS (Zariski n=6,7,8,10,12; n=4 rank=7/8 sharp; ambient gamma_A n=6; block-diag rank n=8,10,12)")


if __name__ == "__main__":
    check_part1_semiconjugacy()
    check_part2_jacobi_determinants()
    check_part3_hadamard_spectrum()
    check_part4_building_blocks()
    check_part5_zariski_and_ambient()
    print("ALL VERIFICATION CHECKS PASSED.")
