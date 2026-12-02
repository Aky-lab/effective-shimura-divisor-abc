"""
Computational Helper Suite for:
  "Effective Shimura-Curve Integrality Bounds and an Effective R^(5/3+eps)
   Divisor-Product Estimate for abc-Triples"

Scope note: These tests verify concrete numerical norm checks, independent 2x2
matrix algebra identities, full finite-set SL_2/Gamma_0 quotient bijections,
exhaustive local prime-power root counts (step = 1, 497,204 primitive cases),
exact rational exponent checks at representative parameter values, and explicit
regression examples supporting the proofs. They are helper checks and do not
independently prove the global analytic or Shimura-curve theorems.

Pure Python standard library (zero third-party dependencies).
"""

import math
from fractions import Fraction
from itertools import product


def mat2_mul(A, B):
    return (
        A[0] * B[0] + A[1] * B[2],
        A[0] * B[1] + A[1] * B[3],
        A[2] * B[0] + A[3] * B[2],
        A[2] * B[1] + A[3] * B[3],
    )


def mat2_sub(A, B):
    return (A[0] - B[0], A[1] - B[1], A[2] - B[2], A[3] - B[3])


def mat2_det(A):
    return A[0] * A[3] - A[1] * A[2]


def mat2_tr(A):
    return A[0] + A[3]


def mat2_frob_sq(A):
    return A[0] * A[0] + A[1] * A[1] + A[2] * A[2] + A[3] * A[3]


def mat_mul_mod(A, B, mod):
    return (
        (A[0] * B[0] + A[1] * B[2]) % mod,
        (A[0] * B[1] + A[1] * B[3]) % mod,
        (A[2] * B[0] + A[3] * B[2]) % mod,
        (A[2] * B[1] + A[3] * B[3]) % mod,
    )


def mat_inv_sl2_mod(A, mod):
    # For det(A) = 1 mod `mod`, inverse is [[d, -b], [-c, a]]
    return (A[3] % mod, (-A[1]) % mod, (-A[2]) % mod, A[0] % mod)


def test_1_hyperbolic_norms_and_commutator():
    # (a) Elliptic trace-zero matrix constructed explicitly, conjugated by g_{z0}
    #     with z0 = x0 + i*y0 -> i via g_{z0} = (1/sqrt(y0)) * [[1, -x0], [0, y0]].
    elliptic_checks = 0
    for d in (1.0, 3.0, 7.0, 19.0):
        for x, y in ((0.0, 1.0), (0.5, 1.5), (-1.2, 0.7), (2.3, 3.1)):
            # Construct trace-zero elliptic matrix fixing tau = x + i*y with det = +d
            # at z0 = i (so g_{z0} = I): w = sqrt(d)/y, u = w*x, v = -(d+u^2)/w
            w = math.sqrt(d) / y
            u = w * x
            v = -(d + u * u) / w
            gamma = (u, v, w, -u)
            assert abs(mat2_tr(gamma)) < 1e-12
            assert abs(mat2_det(gamma) - d) < 1e-10
            norm_sq = mat2_frob_sq(gamma)
            cosh_d = (x * x + y * y + 1.0) / (2.0 * y)
            cosh_2d = 2.0 * cosh_d * cosh_d - 1.0
            assert abs(norm_sq - 2.0 * d * cosh_2d) < 1e-10
            elliptic_checks += 1

    # (b) Hyperbolic trace-zero matrix gamma = diag(sqrt(d), -sqrt(d)) (axis i*R_{>0})
    #     evaluated at z0 = r*e^(i*theta) via explicit conjugation g_{z0} * gamma * g_{z0}^(-1)
    hyperbolic_checks = 0
    for d in (1.0, 5.0, 11.0, 23.0):
        sd = math.sqrt(d)
        gamma = (sd, 0.0, 0.0, -sd)
        for r, theta in ((0.7, 0.4), (1.3, 1.1), (2.5, 2.2)):
            x0 = r * math.cos(theta)
            y0 = r * math.sin(theta)
            sy = math.sqrt(y0)
            g = (1.0 / sy, -x0 / sy, 0.0, sy)
            g_inv = (sy, x0 / sy, 0.0, 1.0 / sy)
            conj = mat2_mul(mat2_mul(g, gamma), g_inv)
            assert abs(mat2_tr(conj)) < 1e-12
            assert abs(mat2_det(conj) + d) < 1e-10
            norm_sq = mat2_frob_sq(conj)
            cosh_d = 1.0 / math.sin(theta)
            cosh_2d = 2.0 * cosh_d * cosh_d - 1.0
            assert abs(norm_sq - 2.0 * d * cosh_2d) < 1e-10
            hyperbolic_checks += 1

    # (c) Independent 2x2 integer matrix commutator b1*b2 - b2*b1 and p^a | det([b1, b2])
    checks = 0
    for pa in (2, 3, 4, 5, 7, 9, 25):
        for x1, y1, z1, x2, y2, z2 in product(range(-2, 3), repeat=6):
            b1 = (x1, y1, pa * z1, -x1)
            b2 = (x2, y2, pa * z2, -x2)
            comm = mat2_sub(mat2_mul(b1, b2), mat2_mul(b2, b1))
            # Verify commutator matches displayed entrywise expansion & trace-zero property
            assert mat2_tr(comm) == 0
            c11 = pa * (y1 * z2 - y2 * z1)
            c12 = 2 * (x1 * y2 - x2 * y1)
            c21 = 2 * pa * (z1 * x2 - z2 * x1)
            assert comm == (c11, c12, c21, -c11)
            det_comm = mat2_det(comm)
            assert det_comm % pa == 0
            checks += 1

    total_norm_checks = elliptic_checks + hyperbolic_checks
    print(
        f"[PASS] Test 1 (Hyperbolic Frobenius norms & Eichler commutator): "
        f"{total_norm_checks} numerical norm checks ({elliptic_checks} elliptic, "
        f"{hyperbolic_checks} hyperbolic) + {checks} exact integer matrix commutator checks."
    )


def canonical_p1(u, v, p, mod):
    # Canonical representative of [u : v] in P^1(Z/p^a Z)
    if math.gcd(u, p) == 1:
        u_inv = pow(u, -1, mod)
        return (1, (v * u_inv) % mod)
    v_inv = pow(v, -1, mod)
    return ((u * v_inv) % mod, 1)


def test_2_local_eichler_root_count():
    # (a) Right-coset invariance vs. left-coset failure (exact mod-p counterexample)
    for p in (3, 5, 7, 11):
        gamma0 = (0, 0, 1, 0)
        g = (0, (-1) % p, 1, 0)
        u = (1, 1, 0, 1)  # u in Gamma_0(p)
        h_g = mat_mul_mod(mat_inv_sl2_mod(g, p), mat_mul_mod(gamma0, g, p), p)
        ug = mat_mul_mod(u, g, p)
        gu = mat_mul_mod(g, u, p)
        h_ug = mat_mul_mod(mat_inv_sl2_mod(ug, p), mat_mul_mod(gamma0, ug, p), p)
        h_gu = mat_mul_mod(mat_inv_sl2_mod(gu, p), mat_mul_mod(gamma0, gu, p), p)
        assert h_g[2] == 0, "g^-1 gamma0 g is in O_0(p)"
        assert h_ug[2] == 1, "Left coset u*g breaks O_0(p) membership"
        assert h_gu[2] == 0, "Right coset g*u preserves O_0(p) membership"

    # (b) FULL finite-set enumeration of SL_2(Z/p^a Z) and Gamma_0(p^a) verifying the
    #     exact quotient bijection SL_2(Z/p^a Z)/Gamma_0(p^a) <-> P^1(Z/p^a Z),
    #     right-coset invariance over ALL u in Gamma_0(p^a), and exact match with Q_{gamma0}(u, v).
    for p, a in ((2, 2), (3, 2), (5, 1)):
        mod = p ** a
        sl2 = []
        gamma0_sub = []
        for u_c in range(mod):
            for r_c in range(mod):
                for v_c in range(mod):
                    for s_c in range(mod):
                        if (u_c * s_c - v_c * r_c) % mod == 1:
                            m = (u_c, r_c, v_c, s_c)
                            sl2.append(m)
                            if v_c == 0:
                                gamma0_sub.append(m)
        expected_p1_size = (p ** (a - 1)) * (p + 1)
        assert len(sl2) == expected_p1_size * len(gamma0_sub)

        # Partition SL_2(Z/p^a Z) into right cosets g * Gamma_0(p^a)
        seen = set()
        cosets = []
        for g in sl2:
            if g in seen:
                continue
            coset = frozenset(mat_mul_mod(g, u_mat, mod) for u_mat in gamma0_sub)
            assert len(coset) == len(gamma0_sub)
            seen.update(coset)
            cosets.append((g, coset))
        assert len(cosets) == expected_p1_size

        # Verify first-column map is constant on each right coset and bijects onto P^1(Z/p^a Z),
        # and verify membership of g^-1 * gamma0 * g in O_0(p^a) is invariant on every coset.
        gamma0_test = (1, 2, 3 % mod, (-1) % mod)
        x0, y0, z0 = gamma0_test[0], gamma0_test[1], gamma0_test[2]
        p1_images = set()
        for g_rep, coset in cosets:
            pt = canonical_p1(g_rep[0], g_rep[2], p, mod)
            p1_images.add(pt)
            q_val = (z0 * pt[0] * pt[0] - 2 * x0 * pt[0] * pt[1] - y0 * pt[1] * pt[1]) % mod
            expected_in_o0 = (q_val == 0)
            for g in coset:
                assert canonical_p1(g[0], g[2], p, mod) == pt
                h = mat_mul_mod(mat_inv_sl2_mod(g, mod), mat_mul_mod(gamma0_test, g, mod), mod)
                assert (h[2] == 0) == expected_in_o0
        assert len(p1_images) == expected_p1_size

    # (c) Exhaustive check (step = 1) over ALL primitive coefficient triples (x, y, z)
    #     and ALL P^1(Z/p^a Z) points: e_p(gamma; p^a) <= 4 * p^(c_p) * p^(a // 2)
    total_cases = 0
    max_ratio = 0.0
    mod25_cases = 0
    for p, a in ((2, 2), (2, 3), (2, 4), (3, 1), (3, 2), (3, 3), (5, 1), (5, 2), (7, 1), (7, 2)):
        mod = p ** a
        p1_pts = [(1, v) for v in range(mod)] + [(p * u, 1) for u in range(mod // p)]
        p1_len = len(p1_pts)
        # Precompute (u^2 mod mod, -2uv mod mod, -v^2 mod mod) for fast inner loop
        quad_coeffs = [
            ((u * u) % mod, (-2 * u * v) % mod, (-v * v) % mod)
            for u, v in p1_pts
        ]
        p_half = p ** (a // 2)
        c_mods = [(c_p, p ** (a - c_p), 4 * (p ** c_p) * p_half) for c_p in range(0, a + 1)]
        for x in range(mod):
            x_div_p = (x % p == 0)
            for y in range(mod):
                xy_div_p = x_div_p and (y % p == 0)
                for z in range(mod):
                    if xy_div_p and (z % p == 0):
                        continue  # skip non-primitive triples mod p
                    # Count hits simultaneously across all c_p in 0..a
                    # (c_val * q_val) % p^a == 0  <=>  q_val % p^(a - c_p) == 0
                    hits_by_cp = [0] * (a + 1)
                    hits_by_cp[a] = p1_len
                    for u2, m2uv, mv2 in quad_coeffs:
                        q_val = (z * u2 + x * m2uv + y * mv2) % mod
                        for c_p in range(a):
                            if q_val % c_mods[c_p][1] == 0:
                                hits_by_cp[c_p] += 1
                    for c_p, _, bound in c_mods:
                        hits = hits_by_cp[c_p]
                        assert hits <= bound, (
                            f"Failed at p={p}, a={a}, c_p={c_p}, (x,y,z)=({x},{y},{z}): {hits} > {bound}"
                        )
                        ratio = hits / bound
                        if ratio > max_ratio:
                            max_ratio = ratio
                        total_cases += 1
                        if p == 5 and a == 2:
                            mod25_cases += 1

    assert mod25_cases > 0, "mod 25 must be covered!"
    assert total_cases == 497204, f"Expected 497204 exhaustive cases, got {total_cases}"
    print(
        f"[PASS] Test 2 (Right-coset invariance, full SL2/Gamma0 quotient bijection & exhaustive root count): "
        f"counterexample + full finite-set quotient bijections + {total_cases} primitive cases "
        f"(step=1, incl. {mod25_cases} mod-25 cases; e_p <= 4*p^c*p^(a//2), max ratio = {max_ratio:.3f} <= 1.0)."
    )


def vp(n, p):
    # Exact p-adic valuation of a nonzero integer n
    assert n != 0
    n = abs(n)
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def weierstrass_disc(a1, a2, a3, a4, a6):
    # Standard Tate discriminant formula for Y^2 + a1 XY + a3 Y = X^3 + a2 X^2 + a4 X + a6
    b2 = a1 * a1 + 4 * a2
    b4 = 2 * a4 + a1 * a3
    b6 = a3 * a3 + 4 * a6
    b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4
    c4 = b2 * b2 - 24 * b4
    delta = -b2 * b2 * b8 - 8 * (b4 ** 3) - 27 * (b6 ** 2) + 9 * b2 * b4 * b6
    return delta, c4


def test_3_exact_exponent_and_parameter_audit():
    # Verify algebraic exponent simplifications at representative parameter values,
    # plus INDEPENDENT Weierstrass discriminant computations for the odd-D family (3, 32t, 32t+3)
    # and an algebraic optimality check for beta* = sqrt(theta/2).
    for eps in (Fraction(1, 2), Fraction(1, 10), Fraction(1, 100), Fraction(1, 1000)):
        # Theorem 1.1 (5/12): delta = min(1/8, eps), theta = delta/5, x = N^(2/3 + delta)
        delta1 = min(Fraction(1, 8), eps)
        theta1 = delta1 / 5
        w_exp = (Fraction(2, 3) + delta1) * (Fraction(3, 2) - delta1 - theta1)
        assert w_exp >= 1 + delta1 / 2
        assert 1 + delta1 / 2 > 1 + delta1 / 5  # dominates LemmaZeros N^(1+delta/5)
        net_5_12 = Fraction(1, 2) * (Fraction(5, 3) + delta1) + Fraction(1, 2) * (
            Fraction(1, 6) + delta1 - (1 + delta1 / 2)
        )
        assert net_5_12 == Fraction(5, 12) + Fraction(3, 4) * delta1
        assert net_5_12 < Fraction(5, 12) + eps

        # Theorem 1.2 (1/3): eta = min(1/12, eps/4), delta = eta/4, eps_geom = eta/4
        eta = min(Fraction(1, 12), eps / 4)
        delta2 = eta / 4
        eps_geom = eta / 4
        t1 = 1 + eps_geom - 3 * eta
        t2 = 1 + eps_geom + delta2 - 2 * eta
        t3 = 1 + eps_geom + Fraction(3, 2) * delta2 - 3 * eta
        assert t1 == 1 - Fraction(11, 4) * eta < 1 - eta
        assert t2 == 1 - Fraction(3, 2) * eta < 1 - eta
        assert t3 == 1 - Fraction(19, 8) * eta < 1 - eta
        net_1_3 = Fraction(1, 2) * (Fraction(5, 3) + delta2) + Fraction(1, 2) * (
            -1 + eta + delta2 / 2
        )
        assert net_1_3 == Fraction(1, 3) + Fraction(11, 16) * eta
        assert net_1_3 < Fraction(1, 3) + eps

        # Theorem 1.3 odd-omega cyclic 3-prime deletion: m > 6 + 16/eps
        m = int(6 + 16 / eps) + 1
        odd_exp = (Fraction(5, 3) + eps / 4) * Fraction(m, m - 3) + Fraction(3, m - 3)
        assert odd_exp < Fraction(5, 3) + Fraction(7, 8) * eps

    # Lemma 2.1 anchored Borel-Caratheodory disc geometry & Montgomery zero-density exponent
    sigma0 = Fraction(19, 20)
    assert 3 * (1 - sigma0) / (2 - sigma0) == Fraction(1, 7)
    s0_re = Fraction(41, 40)
    r_outer, r_mid, r_inner = Fraction(3, 40), Fraction(5, 80), Fraction(4, 80)
    assert s0_re - r_outer == sigma0
    assert s0_re - r_inner == Fraction(39, 40)
    assert r_mid - r_inner == Fraction(1, 80)
    assert s0_re + r_inner == Fraction(43, 40)

    # Lemma 3.2 uniform-R Range 2 exponent DERIVED from separate orbital & lifting pieces
    for e_geom in (Fraction(1, 2), Fraction(1, 10), Fraction(1, 48), Fraction(1, 1000)):
        alpha = Fraction(6, 7) * e_geom
        m_exp = alpha / 2
        d_exp = alpha / 3
        c_rem_exp = -2 * alpha / 3
        assert d_exp <= m_exp and c_rem_exp <= 0
        joint_n_exp = max(m_exp, d_exp)
        kn_exp = alpha / 3 + alpha / 6
        r_extra_exp = 2 * kn_exp
        total_range2_n_exp = joint_n_exp + Fraction(2, 3) * r_extra_exp
        assert total_range2_n_exp == e_geom

    # Lemma 3.2 p=2 zero-root regression: Q_tilde(u,v) = u^2 + u*v + v^2 (x=-1, z=2, y=-2)
    # has 0 roots in P^1(F_2), confirming "at most 2" (not "exactly 2") roots mod 2^(m-1).
    p1_f2 = ((1, 0), (0, 1), (1, 1))
    assert sum(1 for u, v in p1_f2 if (u * u + u * v + v * v) % 2 == 0) == 0

    # Theorem 1.3 odd-D regression check COMPUTED DIRECTLY via Tate's discriminant formula:
    # For (a, b, c) = (3, 32*t, 32*t + 3) with odd squarefree t (3 \nmid t), the Frey curve
    # y^2 = x(x - 3)(x + 32*t) transforms via x = 4X, y = 8Y + 4X to the integral minimal model
    # Y^2 + XY = X^3 + (8*t - 1)X^2 - 6*t*X. Compute Delta and c_4 directly from Tate formulas!
    for t, odd_primes in ((1, (3, 5, 7)), (5, (3, 5, 163)), (35, (3, 5, 7, 1123))):
        a_ex, b_ex, c_ex = 3, 32 * t, 32 * t + 3
        assert a_ex + b_ex == c_ex and math.gcd(a_ex, b_ex) == 1
        abc_ex = a_ex * b_ex * c_ex
        delta_frey, _ = weierstrass_disc(0, b_ex - a_ex, 0, -a_ex * b_ex, 0)
        assert delta_frey == 16 * (abc_ex ** 2)
        delta_min, c4_min = weierstrass_disc(1, 8 * t - 1, 0, -6 * t, 0)
        assert delta_min * (2 ** 12) == delta_frey  # u = 2 scaling: Delta_min = Delta_frey / 2^12
        assert math.gcd(c4_min, delta_min) == 1  # multiplicative reduction at EVERY prime | Delta_min!
        # Discrepancy at p = 2 (why D must be odd):
        assert vp(delta_min, 2) == 2 * vp(abc_ex, 2) - 8  # = 2 != 10 = 2*v_2(abc)
        assert vp(delta_min, 2) != 2 * vp(abc_ex, 2)
        # Exact agreement at every odd prime p | abc computed from actual valuations:
        for p_odd in odd_primes:
            assert vp(delta_min, p_odd) == 2 * vp(abc_ex, p_odd)

    # Arithmetic in the uniform Manin-constant bound of Lemma 4.1(2).
    lattice_bound = max(4 * (3 * 2 ** (n - 1)) + 48 for n in range(2, 9))
    assert lattice_bound == 1584
    assert 2 ** 7 <= 163 < 2 ** 8
    assert 2 * lattice_bound + 7 == 3175

    # Lemma 4.2(3): certify the integer logarithm by its defining inequalities.
    for ell, i_fh, h_isog in ((2, 10, 7), (3, 6, 4), (5, 0, 3), (163, 0, 1), (167, 0, 0)):
        assert ell ** h_isog <= 163 < ell ** (h_isog + 1)
        c_bound = 2 if ell == 2 else 0
        j_fh = c_bound + 3 * h_isog + 2 * i_fh
        step_exp = Fraction(1, 2) * (2 * h_isog + 2 * i_fh + 2 * j_fh)
        assert step_exp == 4 * h_isog + 3 * i_fh + c_bound

    # Packing overlap constant K_ov = sinh^2(5r/4) / sinh^2(r/4) at r = 1 / (8*(log 6)^3)
    r = 1.0 / (8.0 * (math.log(6.0) ** 3))
    k_ov = (math.sinh(5.0 * r / 4.0) / math.sinh(r / 4.0)) ** 2
    assert k_ov < 26.0

    # Corollary 1.5 LFL optimal balance: verify global optimality identity
    # (beta + theta/(2*beta)) - sqrt(2*theta) = (beta - sqrt(theta/2))^2 / beta >= 0
    for theta in (Fraction(8, 3), Fraction(11, 6), Fraction(5, 3)):
        th = float(theta)
        b_star = math.sqrt(th / 2.0)
        opt_val = math.sqrt(2.0 * th)
        assert abs((b_star + th / (2.0 * b_star)) - opt_val) < 1e-12
        for mult in (0.1, 0.5, 0.9, 1.1, 2.0, 10.0):
            beta = b_star * mult
            diff = (beta + th / (2.0 * beta)) - opt_val
            expected_sq = ((beta - b_star) ** 2) / beta
            assert diff > 0.0 and abs(diff - expected_sq) < 1e-12

    print(
        f"[PASS] Test 3 (Representative exponent checks, Tate discriminant odd-D family & beta-optimality): "
        f"Lemma 2.1 BC discs, Lemma 3.2 joint bound + p=2 zero-root check, "
        f"Tate Delta for (3,32t,32t+3), K_ov={k_ov:.3f} < 26, Lemma 4.2 K_FH, and beta* optimality verified."
    )


def test_4_elkies_goel_quantifier_and_rszb_witness():
    # Regression test: Elkies-Goel triple 271^3 + 2^3 * 3^5 * 73^3 = 919^3
    # Compute Frey curve discriminant & odd component-group orders c_r(E) = v_r(Delta_E) DIRECTLY!
    a = 271 ** 3
    b = (2 ** 3) * (3 ** 5) * (73 ** 3)
    c = 919 ** 3
    assert a + b == c
    assert math.gcd(a, b) == 1
    delta_frey, c4_frey = weierstrass_disc(0, b - a, 0, -a * b, 0)
    assert delta_frey == 16 * ((a * b * c) ** 2)
    odd_primes = (3, 73, 271, 919)
    # Verify multiplicative reduction at each odd prime (p \nmid c4_frey) and compute c_r(E) = v_r(Delta_E)
    odd_c = {}
    for r_p in odd_primes:
        assert c4_frey % r_p != 0  # multiplicative reduction -> minimal model at r_p has c_r(E) = v_r(Delta_frey)
        odd_c[r_p] = vp(delta_frey, r_p)
    assert odd_c == {3: 10, 73: 6, 271: 6, 919: 6}
    # Confirm NO single odd r avoids all odd primes simultaneously:
    assert all(any(val % ell == 0 for ell in (3, 5)) for val in odd_c.values())
    # Confirm FOR EVERY odd prime l, THERE EXISTS r_l with l \nmid c_{r_l}(E):
    # An odd prime fails precisely when it divides the gcd of all component orders.
    assert math.gcd(*odd_c.values()) == 2
    # Confirm THERE EXISTS r_2 with v_2(c_{r_2}(E)) <= 2:
    assert any(val % 8 != 0 for val in odd_c.values())

    # Direct 2x2 integer matrix construction of +gamma and -gamma for RZB (l=2, L=32) and RSZB (l=3, L=27)
    for ell, c_exp in ((2, 5), (3, 3)):
        L = ell ** c_exp
        mod = ell ** (2 * c_exp + 1)
        gamma_pos = (1 + L * L, L, L, 1)
        gamma_neg = (-(1 + L * L), -L, -L, -1)
        for G in (gamma_pos, gamma_neg):
            det_g = mat2_det(G)
            tr_g = mat2_tr(G)
            assert det_g == 1
            assert (tr_g - (1 + det_g)) % mod != 0
        assert all((gamma_pos[i] - (1 if i in (0, 3) else 0)) % L == 0 for i in range(4))
        assert all((gamma_neg[i] + (1 if i in (0, 3) else 0)) % L == 0 for i in range(4))

    print(
        "[PASS] Test 4 (Elkies-Goel Tate-derived component orders & direct 2x2 matrix RZB/RSZB +/-gamma witnesses) verified."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that verification assertions are enabled.")
    test_1_hyperbolic_norms_and_commutator()
    test_2_local_eichler_root_count()
    test_3_exact_exponent_and_parameter_audit()
    test_4_elkies_goel_quantifier_and_rszb_witness()
    print("[ALL PASS] verify_helpers.py: all 4 programmed helper suites passed (these check local/algebraic helpers, not the global analytic theorems).")
