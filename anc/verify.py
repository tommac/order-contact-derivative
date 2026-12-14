#!/usr/bin/env python3
"""Standalone symbolic and finite-witness verification suite for:
Nonlinear order-contact rigidity of the Newton difference-quotient limit
on everywhere-differentiable functions (v3.0.0).

Uses only the Python 3 standard library (fractions, math) with explicit
RuntimeError checks so that offline container replay runs identically under -O.
"""
from fractions import Fraction
import math


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"Verification failed: {msg}")


def poly_clean(p):
    return {e: c for e, c in p.items() if c != 0}


def poly_const(c, nvars):
    cf = Fraction(c)
    return {} if cf == 0 else {(0,) * nvars: cf}


def poly_var(idx, nvars):
    e = [0] * nvars
    e[idx] = 1
    return {tuple(e): Fraction(1, 1)}


def poly_add(a, b):
    out = dict(a)
    for e, c in b.items():
        out[e] = out.get(e, Fraction(0, 1)) + c
    return poly_clean(out)


def poly_sub(a, b):
    out = dict(a)
    for e, c in b.items():
        out[e] = out.get(e, Fraction(0, 1)) - c
    return poly_clean(out)


def poly_mul(a, b):
    out = {}
    for ea, ca in a.items():
        for eb, cb in b.items():
            ec = tuple(x + y for x, y in zip(ea, eb))
            out[ec] = out.get(ec, Fraction(0, 1)) + ca * cb
    return poly_clean(out)


def poly_deriv(a, idx):
    out = {}
    for e, c in a.items():
        deg = e[idx]
        if deg > 0:
            ne = list(e)
            ne[idx] = deg - 1
            out[tuple(ne)] = out.get(tuple(ne), Fraction(0, 1)) + c * deg
    return poly_clean(out)


def check_symbolic_arch_and_shear_identities() -> None:
    # 1a. Symbolic quotient-rule numerator and sharp uniform slope bound |phi'(u)| < 1 in Q[delta, u]:
    nv = 2
    delta, u = poly_var(0, nv), poly_var(1, nv)
    two = poly_const(2, nv)

    # For u > 0, phi(u) = u^2 / (delta + u), phi'(u) = (2*delta*u + u^2) / (delta + u)^2 = 1 - delta^2 / (delta + u)^2.
    num_pos = poly_mul(u, u)
    den_pos = poly_add(delta, u)
    qrule_num_pos = poly_sub(
        poly_mul(poly_deriv(num_pos, 1), den_pos),
        poly_mul(num_pos, poly_deriv(den_pos, 1)),
    )
    expected_num_pos = poly_add(poly_mul(two, poly_mul(delta, u)), poly_mul(u, u))
    require(poly_sub(qrule_num_pos, expected_num_pos) == {}, "Symbolic positive-branch arch derivative failed")

    # Sharp gap numerator: (delta + u)^2 - (2*delta*u + u^2) == delta^2 (> 0 for delta > 0), proving |phi'(u)| < 1:
    sharp_gap = poly_sub(poly_mul(den_pos, den_pos), qrule_num_pos)
    require(sharp_gap == poly_mul(delta, delta), "Sharp gap (delta+u)^2 - (2*delta*u+u^2) != delta^2")

    # For u < 0, phi(u) = u^2 / (delta - u):
    den_neg = poly_sub(delta, u)
    qrule_num_neg = poly_sub(
        poly_mul(poly_deriv(num_pos, 1), den_neg),
        poly_mul(num_pos, poly_deriv(den_neg, 1)),
    )
    expected_num_neg = poly_sub(poly_mul(two, poly_mul(delta, u)), poly_mul(u, u))
    require(poly_sub(qrule_num_neg, expected_num_neg) == {}, "Symbolic negative-branch arch derivative failed")

    # 1b. Symbolic Galilean shear equivariance of T_{no-F} (T_{no-F}(f + m*x + b) = T_{no-F}(f) + m)
    #     and shear invariance of second-order remainders r_+, r_- in Q[x, m, b, f0, fp1, fm1, df0]:
    nv7 = 7
    x, m, b_var, f0, fp1, fm1, df0 = [poly_var(i, nv7) for i in range(nv7)]
    one = poly_const(1, nv7)
    two7 = poly_const(2, nv7)

    g0 = poly_add(f0, poly_add(poly_mul(m, x), b_var))
    gp1 = poly_add(fp1, poly_add(poly_mul(m, poly_add(x, one)), b_var))
    gm1 = poly_add(fm1, poly_add(poly_mul(m, poly_sub(x, one)), b_var))
    dg0 = poly_add(df0, m)

    t_nof_f = poly_sub(poly_add(df0, poly_add(fp1, fm1)), poly_mul(two7, f0))
    t_nof_g = poly_sub(poly_add(dg0, poly_add(gp1, gm1)), poly_mul(two7, g0))
    require(poly_sub(t_nof_g, poly_add(t_nof_f, m)) == {}, "Symbolic Galilean shear equivariance of T_{no-F} failed")

    rp_f = poly_sub(poly_sub(fp1, f0), df0)
    rp_g = poly_sub(poly_sub(gp1, g0), dg0)
    rm_f = poly_add(poly_sub(fm1, f0), df0)
    rm_g = poly_add(poly_sub(gm1, g0), dg0)
    require(poly_sub(rp_g, rp_f) == {}, "Symbolic shear invariance of r_+ failed")
    require(poly_sub(rm_g, rm_f) == {}, "Symbolic shear invariance of r_- failed")


def check_exact_thresholds_and_sampled_envelopes() -> None:
    # 2a. Exact Fraction proof of conservative dyadic thresholds delta_n = 2^{-(2n + 4)} (n = 1, ..., 30)
    #     for r(u) = |u|^{3/2} sin(1/u) + u^2 (cosh(u) - 1).
    #     Analytically, for 0 <= d <= 1, cosh(d) - 1 = sum_{j>=1} d^{2j}/(2j)! <= d^2 * sum_{j>=1} 2^{-j} = d^2,
    #     so sup_{|u|<=d} |r(u)|/|u| <= sqrt(d) + d*(cosh(d) - 1) <= sqrt(d) + d^3.
    #     With delta_n = 2^{-(2n + 4)}, sqrt(delta_n) = 2^{-(n + 2)} is an exact rational, avoiding any
    #     floating-point underflow of cosh(d) - 1!
    deltas_q = []
    for n in range(1, 31):
        dn_q = Fraction(1, 1 << (2 * n + 4))
        sqrt_dn_q = Fraction(1, 1 << (n + 2))
        upper_slope_q = sqrt_dn_q + dn_q * dn_q * dn_q
        target_q = Fraction(1, 1 << (n + 1))
        require(upper_slope_q < target_q, f"Exact rational threshold bound failed at n={n}")
        deltas_q.append(dn_q)

    deltas = [float(d) for d in deltas_q]
    d1 = deltas[0]    # 2^{-6} = 0.015625
    d30 = deltas[-1]  # 2^{-64} (exact IEEE-754 binary power)
    require(d1 == 2.0 ** (-6) and d30 == 2.0 ** (-64), "Exact binary power conversion failed")

    # 2b. Sampled IEEE-754 numerical illustration of BOTH E(u) and truncated M_{30,6}(u) on the
    #     SAME 1,403-point grid {0} U {+-u_j : j=0..700} spanning [delta_30, 6.8] including exact endpoints:
    def r_func(val: float) -> float:
        if val == 0.0:
            return 0.0
        a = abs(val)
        return (a**1.5) * math.sin(1.0 / val) + (val * val) * (math.cosh(a) - 1.0)

    def analytic_bound(a: float) -> float:
        return (a**1.5) + (a * a) * (math.cosh(a) - 1.0)

    c0_bound = analytic_bound(1.0)
    ck_bounds = {m: analytic_bound(float(m + 1)) for m in range(1, 7)}

    def m_trunc(val: float) -> float:
        a = abs(val)
        m_loc = 4.0 * sum(
            (2.0 ** (-idx)) * (a * a) / (dn + a) for idx, dn in enumerate(deltas, start=1)
        )
        m_far = (8.0 * c0_bound / (d1**3)) * (max(a - 0.5 * d1, 0.0) ** 3)
        for m in range(1, 7):
            if a > m - 0.5:
                m_far += 8.0 * ck_bounds[m] * ((a - (m - 0.5)) ** 3)
        return m_loc + m_far

    require(m_trunc(0.0) == 0.0, "M_{30,6}(0) != 0")
    require(m_trunc(1e-12) / 1e-12 < 1e-3, "Tangent-zero slope check failed at 1e-12")

    pos_mags = [d30 * ((6.8 / d30) ** (j / 700.0)) for j in range(700)] + [6.8]
    require(pos_mags[0] == d30 and pos_mags[-1] == 6.8, "Exact grid endpoints [delta_30, 6.8] missing")
    grid = [0.0]
    for mag in pos_mags:
        grid.extend([-mag, mag])
    require(len(grid) == 1403, f"Expected 1403 grid points, got {len(grid)}")

    for pt in grid:
        rv = r_func(pt)
        ev = math.hypot(rv, pt * pt)
        mv = m_trunc(pt)
        require(-ev <= rv <= ev, f"Same-domain majorant E(u) failed at u={pt}")
        require(-mv <= rv <= mv, f"Truncated envelope M_{{30,6}}(u) failed at u={pt}")

    # 2c. Sampled numerical illustration of Remark 4's two regularity witnesses:
    #     (i) r_1(u) = |u|^{3/2} sin(1/u) at u_m = 1/(2*pi*m + pi/4) has E_1'(u_m) -> -infinity;
    #     (ii) r_2(u) = u^4 sin(1/u^4) has unbounded r_2' yet |E_2'(u)| <= 4|u|^5 + 3|u| -> 0.
    e1_slopes = []
    for m in (10, 1000, 100000):
        um = 1.0 / (2.0 * math.pi * m + 0.25 * math.pi)
        s, c = math.sin(1.0 / um), math.cos(1.0 / um)
        r1 = (um**1.5) * s
        dr1 = 1.5 * math.sqrt(um) * s - (c / math.sqrt(um))
        e1 = math.hypot(r1, um * um)
        de1 = (r1 * dr1 + 2.0 * (um**3)) / e1
        e1_slopes.append(de1)
    require(e1_slopes[0] < -3.0 and e1_slopes[1] < -30.0 and e1_slopes[2] < -300.0, f"Unexpected E_1' growth: {e1_slopes}")

    for k in (10, 100, 1000):
        u2 = (2.0 * math.pi * k) ** (-0.25)  # cos(1/u2^4) = 1, so |r_2'(u2)| = 1/u2 -> +infinity
        r2 = (u2**4) * math.sin(1.0 / (u2**4))
        dr2 = 4.0 * (u2**3) * math.sin(1.0 / (u2**4)) - (1.0 / u2) * math.cos(1.0 / (u2**4))
        e2 = math.hypot(r2, u2 * u2)
        de2 = (r2 * dr2 + 2.0 * (u2**3)) / e2
        require(abs(dr2) > 0.9 / u2 and abs(de2) <= 4.0 * (u2**5) + 3.0 * u2, "Remark 4 r_2 bound failed")


def check_independence_witnesses() -> None:
    # Specific failure witnesses for Proposition 6 operators:
    def t_no_g(f, df, x):
        d = df(x)
        return d + (abs(d) / (1.0 + abs(d))) * math.atan(f(x + 1.0) - f(x) - d)

    for m_val in (-3.2, 0.0, 4.7):
        require(abs(t_no_g(lambda z: m_val * z + 1.9, lambda z: m_val, 0.5) - m_val) < 1e-15, "T_{no-G} affine calibration")
    require(abs(t_no_g(lambda z: z * z, lambda z: 2.0 * z, 0.0)) < 1e-15, "T_{no-G} min witness")
    require(abs(t_no_g(lambda z: -(z**4), lambda z: -4.0 * (z**3), 0.0)) < 1e-15, "T_{no-G} max witness")
    val_fail_g = t_no_g(lambda z: z + z * z, lambda z: 1.0 + 2.0 * z, 0.0)
    require(abs(val_fail_g - (1.0 + math.pi / 8.0)) < 1e-15, "T_{no-G} (G)-failure witness mismatch")

    # T_{no-F} failure of (F) on x^2 at 0 over Q:
    t_nof_x2 = Fraction(0, 1) + Fraction(1, 1) + Fraction(1, 1) - Fraction(0, 1)
    require(t_nof_x2 == Fraction(2, 1), "T_{no-F}(x^2)(0) != 2")

    # T_{no-M} failure of (M) on x^3 <= max(x, 0)^3 at x_0 = 0:
    def t_no_m(f, df, x):
        d = df(x)
        rp = f(x + 1.0) - f(x) - d
        rm = f(x - 1.0) - f(x) + d
        return d + math.sqrt(max(rp, 0.0) * max(-rm, 0.0))

    g_val = t_no_m(lambda z: z**3, lambda z: 3.0 * z * z, 0.0)
    h_val = t_no_m(lambda z: max(z, 0.0) ** 3, lambda z: 3.0 * (max(z, 0.0) ** 2), 0.0)
    require(abs(g_val - 1.0) < 1e-15 and abs(h_val) < 1e-15 and g_val > h_val, "T_{no-M} (M)-failure witness")


def main() -> None:
    check_symbolic_arch_and_shear_identities()
    print("[PASS] 1. Exact Q[delta,u] sharp arch slope (|phi_n'|<1) & 7-var shear equivariance/invariance verified.")
    check_exact_thresholds_and_sampled_envelopes()
    print("[PASS] 2. Exact Q thresholds delta_n=2^(-2n-4), common 1403-pt E & M_{30,6} grid [delta_30,6.8], and r_1/r_2 slopes checked.")
    check_independence_witnesses()
    print("[PASS] 3. Explicit failure witnesses for T_{no-G}, T_{no-F}, and T_{no-M} verified.")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
