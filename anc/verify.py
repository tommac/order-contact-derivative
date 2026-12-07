#!/usr/bin/env python3
"""Standalone exact and numerical verification suite for:
Nonlinear order-contact rigidity of the Newton difference-quotient limit
on everywhere-differentiable functions.

Uses only the Python 3 standard library (fractions, math) so that offline container replay
runs with zero external dependencies.
"""
from fractions import Fraction
import math


def check_peano_and_rational_arch():
    for delta in (Fraction(1, 8), Fraction(1, 2), Fraction(3)):
        for u in (Fraction(1, 5), Fraction(2, 3), Fraction(7, 4)):
            # Rational arch phi(u) = u^2 / (delta + u) for u > 0:
            # quotient-rule derivative d(phi)/du = (2*u*(delta + u) - u^2) / (delta + u)^2
            dphi_pos = (2 * u * (delta + u) - u * u) / ((delta + u) ** 2)
            expected_pos = (2 * delta * u + u * u) / ((delta + u) ** 2)
            assert dphi_pos == expected_pos
            assert dphi_pos > 0

            # Strict bound 2 - phi'(u) == (2*delta^2 + 2*delta*u + u^2) / (delta + u)^2 > 0
            gap_from_2 = 2 - dphi_pos
            expected_gap = (2 * delta * delta + 2 * delta * u + u * u) / ((delta + u) ** 2)
            assert gap_from_2 == expected_gap
            assert gap_from_2 > 0

            # For u_neg = -u < 0: phi(u_neg) = u_neg^2 / (delta - u_neg)
            u_neg = -u
            dphi_neg = (2 * u_neg * (delta - u_neg) - (u_neg * u_neg) * (-1)) / (
                (delta - u_neg) ** 2
            )
            expected_neg = (2 * delta * u_neg - u_neg * u_neg) / ((delta - u_neg) ** 2)
            assert dphi_neg == expected_neg
            assert -2 < dphi_neg < 0

    # Asymptotic linear independence check for |x|^(1 + alpha) as x -> 0^+:
    a1, a2 = 1.0 / 3.0, 2.0 / 3.0
    assert (1e-18 ** (a2 - a1)) < 1e-5
    assert (1e-18 ** (1.0 - a1)) < 1e-11
    print("[PASS] 1. Rational-arch derivative identities and uniform bound |phi'(u)| < 2 verified over Q.")


def check_global_c1_envelope():
    # Oscillatory non-C^2 function r in D(R) with r(0) = r'(0) = 0 and rapid growth away from 0
    def r_func(val: float) -> float:
        if val == 0.0:
            return 0.0
        a = abs(val)
        return (a**1.5) * math.sin(1.0 / val) + (val * val) * math.exp(min(0.1 * val * val, 15.0))

    # Canonical dyadic selection of delta_n = 2^{-k_n} for n = 1..30
    deltas = []
    prev_k = 0
    for n in range(1, 31):
        k = max(n, prev_k + 1)
        while True:
            d = 2.0 ** (-k)
            upper_ratio = math.sqrt(d) + d * math.exp(0.1 * d * d)
            if upper_ratio <= 2.0 ** (-(n + 1)):
                break
            k += 1
        deltas.append(2.0 ** (-k))
        prev_k = k

    d1 = deltas[0]
    assert d1 <= 0.5
    c0 = max(abs(r_func(d1 + (1.0 - d1) * j / 2000.0)) for j in range(2001))
    ck = {m: max(abs(r_func(m + j / 2000.0)) for j in range(2001)) for m in range(1, 5)}

    def M_env(val: float) -> float:
        a = abs(val)
        m_loc = 4.0 * sum(
            (2.0 ** (-idx)) * (a * a) / (dn + a) for idx, dn in enumerate(deltas, start=1)
        )
        m_far = (8.0 * c0 / (d1**3)) * (max(a - 0.5 * d1, 0.0) ** 3)
        for m in range(1, 5):
            if a > m - 0.5:
                m_far += 8.0 * ck[m] * ((a - (m - 0.5)) ** 3)
        return m_loc + m_far

    assert M_env(0.0) == 0.0
    assert M_env(1e-11) / 1e-11 < 1e-3

    # Verify -M(u) <= r(u) <= M(u) across 12 orders of magnitude from 10^{-11} up to 4.5
    grid = [0.0]
    for j in range(601):
        mag = 10.0 ** (-11.0 + 11.65 * j / 600.0)
        if mag <= 4.5:
            grid.extend([-mag, mag])
    for pt in grid:
        mv = M_env(pt)
        rv = r_func(pt)
        assert -mv - 1e-18 <= rv <= mv + 1e-18
    print("[PASS] 2. Integral-free global C^1 rational-spline majorant verified across 12 decades.")


def check_independence_operators():
    # 1. T_{no-G}
    def T_no_G(f, df, x: float) -> float:
        d = df(x)
        return d + (abs(d) / (1.0 + abs(d))) * math.atan(f(x + 1.0) - f(x) - d)

    for m_val in (-3.2, 0.0, 4.7):
        assert abs(T_no_G(lambda z: m_val * z + 1.9, lambda z: m_val, 0.5) - m_val) < 1e-15
    assert abs(T_no_G(lambda z: z * z, lambda z: 2.0 * z, 0.0)) < 1e-15
    assert abs(T_no_G(lambda z: -(z**4), lambda z: -4.0 * (z**3), 0.0)) < 1e-15
    val_g = T_no_G(lambda z: 2.0 * z + z * z, lambda z: 2.0 + 2.0 * z, 0.0)
    val_h = T_no_G(lambda z: 2.0 * z + 3.0 * z * z, lambda z: 2.0 + 6.0 * z, 0.0)
    assert val_g < val_h
    val_fail_G = T_no_G(lambda z: z + z * z, lambda z: 1.0 + 2.0 * z, 0.0)
    assert abs(val_fail_G - (1.0 + math.pi / 8.0)) < 1e-15

    # 2. T_{no-F} over Q: (T_{no-F} f)(x) = f'(x) + f(x + 1) + f(x - 1) - 2*f(x)
    def T_no_F_q(f_q, df_q, x_q):
        return df_q(x_q) + f_q(x_q + 1) + f_q(x_q - 1) - 2 * f_q(x_q)

    for m_q in (Fraction(-7, 3), Fraction(0), Fraction(5, 2)):
        for b_q in (Fraction(-2), Fraction(9, 4)):
            for x_q in (Fraction(-1, 2), Fraction(0), Fraction(3, 5)):
                base_f = lambda z: z * z * z - 2 * z * z
                base_df = lambda z: 3 * z * z - 4 * z
                sh_f = lambda z: base_f(z) + m_q * z + b_q
                sh_df = lambda z: base_df(z) + m_q
                assert T_no_F_q(sh_f, sh_df, x_q) - T_no_F_q(base_f, base_df, x_q) == m_q
    assert T_no_F_q(lambda z: z * z, lambda z: 2 * z, Fraction(0)) == Fraction(2)

    # 3. T_{no-M}
    def T_no_M(f, df, x: float) -> float:
        d = df(x)
        r_plus = f(x + 1.0) - f(x) - d
        r_minus = f(x - 1.0) - f(x) + d
        return d + math.sqrt(max(r_plus, 0.0) * max(-r_minus, 0.0))

    base = T_no_M(lambda z: z**3, lambda z: 3.0 * z * z, 0.4)
    sheared = T_no_M(lambda z: z**3 + 3.5 * z - 1.2, lambda z: 3.0 * z * z + 3.5, 0.4)
    assert abs(sheared - (base + 3.5)) < 1e-14
    assert abs(T_no_M(lambda z: z * z, lambda z: 2.0 * z, 0.0)) < 1e-15
    assert abs(T_no_M(lambda z: -z * z, lambda z: -2.0 * z, 0.0)) < 1e-15
    g_val = T_no_M(lambda z: z**3, lambda z: 3.0 * z * z, 0.0)
    h_val = T_no_M(lambda z: max(z, 0.0) ** 3, lambda z: 3.0 * (max(z, 0.0) ** 2), 0.0)
    assert abs(g_val - 1.0) < 1e-15 and abs(h_val - 0.0) < 1e-15
    assert g_val > h_val
    print("[PASS] 3. Strict mutual independence of (G), (F), and (M) verified.")


if __name__ == "__main__":
    check_peano_and_rational_arch()
    check_global_c1_envelope()
    check_independence_operators()
    print("ALL CHECKS PASSED.")
