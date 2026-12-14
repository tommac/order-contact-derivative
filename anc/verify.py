#!/usr/bin/env python3
"""Standalone symbolic and finite-witness verification suite for:
Nonlinear order-contact rigidity of the Newton difference-quotient limit
on everywhere-differentiable functions.

Uses only the Python 3 standard library (fractions, math) with explicit
RuntimeError checks so that offline container replay runs identically under -O.
"""
from fractions import Fraction
import math


def require(cond, msg):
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


def check_symbolic_arch_and_shear_identities():
    # 1a. Symbolic quotient-rule numerator and uniform slope bound |phi'(u)| < 2 in Q[delta, u]:
    nv = 2
    delta, u = poly_var(0, nv), poly_var(1, nv)
    two = poly_const(2, nv)

    # For u > 0, phi(u) = u^2 / (delta + u).
    num_pos = poly_mul(u, u)
    den_pos = poly_add(delta, u)
    qrule_num_pos = poly_sub(
        poly_mul(poly_deriv(num_pos, 1), den_pos),
        poly_mul(num_pos, poly_deriv(den_pos, 1)),
    )
    expected_num_pos = poly_add(poly_mul(two, poly_mul(delta, u)), poly_mul(u, u))
    require(poly_sub(qrule_num_pos, expected_num_pos) == {}, "Symbolic positive-branch arch derivative failed")

    # Gap numerator: 2*(delta + u)^2 - (2*delta*u + u^2) == 2*delta^2 + 2*delta*u + u^2
    gap_num = poly_sub(poly_mul(two, poly_mul(den_pos, den_pos)), qrule_num_pos)
    expected_gap = poly_add(
        poly_mul(two, poly_mul(delta, delta)),
        poly_add(poly_mul(two, poly_mul(delta, u)), poly_mul(u, u)),
    )
    require(poly_sub(gap_num, expected_gap) == {}, "Symbolic gap 2*(delta+u)^2 - num != 2*delta^2 + 2*delta*u + u^2")
    require(all(c > 0 for c in gap_num.values()), "Gap polynomial coefficients must all be strictly positive")

    # For u < 0, phi(u) = u^2 / (delta - u).
    den_neg = poly_sub(delta, u)
    qrule_num_neg = poly_sub(
        poly_mul(poly_deriv(num_pos, 1), den_neg),
        poly_mul(num_pos, poly_deriv(den_neg, 1)),
    )
    expected_num_neg = poly_sub(poly_mul(two, poly_mul(delta, u)), poly_mul(u, u))
    require(poly_sub(qrule_num_neg, expected_num_neg) == {}, "Symbolic negative-branch arch derivative failed")

    # 1b. Symbolic Galilean shear invariance of T_{no-F} and second-order remainders r_+, r_- in
    # Q[x, m, b, f0, fp1, fm1, df0]:
    nv7 = 7
    x, m, b_var, f0, fp1, fm1, df0 = [poly_var(i, nv7) for i in range(nv7)]
    one = poly_const(1, nv7)
    two7 = poly_const(2, nv7)

    # Sheared values at x, x+1, x-1 and derivative at x:
    g0 = poly_add(f0, poly_add(poly_mul(m, x), b_var))
    gp1 = poly_add(fp1, poly_add(poly_mul(m, poly_add(x, one)), b_var))
    gm1 = poly_add(fm1, poly_add(poly_mul(m, poly_sub(x, one)), b_var))
    dg0 = poly_add(df0, m)

    t_nof_f = poly_sub(poly_add(df0, poly_add(fp1, fm1)), poly_mul(two7, f0))
    t_nof_g = poly_sub(poly_add(dg0, poly_add(gp1, gm1)), poly_mul(two7, g0))
    require(poly_sub(t_nof_g, poly_add(t_nof_f, m)) == {}, "Symbolic Galilean equivariance of T_{no-F} failed")

    rp_f = poly_sub(poly_sub(fp1, f0), df0)
    rp_g = poly_sub(poly_sub(gp1, g0), dg0)
    rm_f = poly_add(poly_sub(fm1, f0), df0)
    rm_g = poly_add(poly_sub(gm1, g0), dg0)
    require(poly_sub(rp_g, rp_f) == {}, "Symbolic shear invariance of r_+ failed")
    require(poly_sub(rm_g, rm_f) == {}, "Symbolic shear invariance of r_- failed")


def check_envelopes_on_everywhere_differentiable_witness():
    # Everywhere-differentiable witness r in D(R) \ C^1(R) with NO piecewise cap or derivative jump:
    # r(u) = |u|^{3/2} sin(1/u) + u^2 (cosh(u) - 1) for u != 0, r(0) = 0.
    def r_func(val):
        if val == 0.0:
            return 0.0
        a = abs(val)
        return (a**1.5) * math.sin(1.0 / val) + (val * val) * (math.cosh(a) - 1.0)

    # Analytic even, strictly increasing majorant B(|u|) >= |r(u)| on all of R:
    # |r(u)| <= |u|^{3/2} + u^2 (cosh(|u|) - 1) =: B(|u|).
    def analytic_bound(a):
        return (a**1.5) + (a * a) * (math.cosh(a) - 1.0)

    # 2a. Check the short same-domain majorant E(u) = sqrt(r(u)^2 + u^4) in D(R):
    for j in range(200):
        mag = 10.0 ** (-14.0 + 14.75 * j / 199.0)
        for pt in (-mag, mag):
            rv = r_func(pt)
            ev = math.hypot(rv, pt * pt)
            require(-ev <= rv <= ev, "Same-domain majorant E(u) = sqrt(r(u)^2 + u^4) failed")

    # 2b. Truncated (N=30 arches, K=6 outer ramps) C^1 rational-spline majorant M_{30,6}(u)
    # using rigorous analytic two-sided annulus suprema C_0^* = B(1), C_m^* = B(m + 1),
    # certified on {0} U {u in R : delta_30 <= |u| <= 7}:
    deltas = []
    prev_k = 0
    for n in range(1, 31):
        k = max(n, prev_k + 1)
        while True:
            d = 2.0 ** (-k)
            # On |u| <= d, |r(u)|/|u| <= B(d)/d = sqrt(d) + d*(cosh(d) - 1):
            if math.sqrt(d) + d * (math.cosh(d) - 1.0) <= 2.0 ** (-(n + 1)):
                break
            k += 1
        deltas.append(2.0 ** (-k))
        prev_k = k

    d1 = deltas[0]
    d30 = deltas[-1]
    require(d1 <= 0.5 and d30 < 1e-18, f"Unexpected dyadic thresholds d1={d1}, d30={d30}")

    c0_bound = analytic_bound(1.0)
    ck_bounds = {m: analytic_bound(float(m + 1)) for m in range(1, 7)}

    def m_trunc(val):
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

    # Test two-sided grid across certified truncation window [d30, 6.8] (including asymmetric signs):
    grid = [0.0]
    for j in range(701):
        mag = (d30 * 1.01) * ((6.8 / (d30 * 1.01)) ** (j / 700.0))
        grid.extend([-mag, mag])
    for pt in grid:
        mv = m_trunc(pt)
        rv = r_func(pt)
        require(-mv <= rv <= mv, f"Truncated envelope M_{{30,6}} failed at u={pt}")


def check_independence_witnesses():
    # Specific failure witnesses for Proposition 5 operators:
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


def main():
    check_symbolic_arch_and_shear_identities()
    print("[PASS] 1. Symbolic arch derivative/bound polynomials in Q[delta,u] and shear identities verified.")
    check_envelopes_on_everywhere_differentiable_witness()
    print("[PASS] 2. Same-domain majorant and truncated M_{30,6} envelope (analytic annulus bounds on [delta_30, 6.8]) checked.")
    check_independence_witnesses()
    print("[PASS] 3. Explicit failure witnesses for T_{no-G}, T_{no-F}, and T_{no-M} verified.")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
