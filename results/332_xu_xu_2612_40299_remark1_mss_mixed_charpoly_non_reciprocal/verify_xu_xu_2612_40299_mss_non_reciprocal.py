"""Independent exact verifier for Xu-Xu 2612.40299v1 Remark 1 non-reciprocal MSS counterexamples."""
from fractions import Fraction
import math
import os
import pathlib
import subprocess
import sys
import tempfile


def require(cond, tag):
    if not cond:
        raise ValueError("CHECK_FAIL:" + tag)


def ipow(base, exp):
    out = 1
    b = base
    e = exp
    while e > 0:
        if e & 1:
            out = out * b
        b = b * b
        e = e >> 1
    return out


def fpow(frac, exp):
    return Fraction(ipow(frac.numerator, exp), ipow(frac.denominator, exp))


def ptrim(poly):
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return poly


def padd(a, b):
    n = max(len(a), len(b))
    res = []
    for i in range(n):
        va = a[i] if i < len(a) else 0
        vb = b[i] if i < len(b) else 0
        res.append(va + vb)
    return ptrim(res)


def pmul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x != 0:
            for j, y in enumerate(b):
                c[i + j] += x * y
    return ptrim(c)


def pscale(a, s):
    return ptrim([s * t for t in a])


def pder(a):
    if len(a) <= 1:
        return [0]
    return [i * a[i] for i in range(1, len(a))]


def peval(poly, x):
    acc = 0
    for c in reversed(poly):
        acc = acc * x + c
    return acc


def ptaylor_int(poly, x):
    out = []
    n = len(poly)
    for k in range(n):
        s = 0
        for j in range(k, n):
            s += math.comb(j, k) * poly[j] * ipow(x, j - k)
        out.append(s)
    return out


def ptaylor_frac(poly, x):
    out = []
    n = len(poly)
    for k in range(n):
        s = Fraction(0, 1)
        for j in range(k, n):
            s += math.comb(j, k) * poly[j] * fpow(x, j - k)
        out.append(s)
    return out


def falling_fact(d, k):
    out = 1
    for i in range(k):
        out *= d - i
    return out


def pform(d, n_ops):
    p = [0] * (d + 1)
    lim = min(d, n_ops)
    for k in range(lim + 1):
        sign = -1 if (k & 1) else 1
        p[d - k] = sign * math.comb(n_ops, k) * falling_fact(d, k)
    return p


def apply_shift(poly, s):
    return padd(poly, pscale(pder(poly), -s))


def jacobi_laguerre(m, alpha):
    u = [0]
    v = [1]
    for j in range(m):
        lin = [-(2 * j + alpha + 1), 1]
        nxt = padd(pmul(lin, v), pscale(u, -j * (j + alpha)))
        u, v = v, nxt
    return v


def check_ode_jacobi_grid():
    count = 0
    for d in range(1, 12):
        for n_ops in range(1, 13):
            p = pform(d, n_ops)
            q = [0] * d + [1]
            for _ in range(n_ops):
                q = apply_shift(q, 1)
            require(q == p, "binomial_operator")
            m = min(d, n_ops)
            alpha = abs(d - n_ops)
            base = jacobi_laguerre(m, alpha)
            require(p == [0] * (d - m) + base, "jacobi_zeros")
            require(p[d - m:] == pform(n_ops, d)[n_ops - m:], "symmetry")
            p1 = pder(p)
            p2 = pder(p1)
            p3 = pder(p2)
            b_val = n_ops - d + 1
            ode = padd(padd(pmul([0, 1], p2), pmul([b_val, -1], p1)), pscale(p, d))
            require(ode == [0], "ode_zero")
            v = padd(
                padd(pmul([0, 1], pmul(p2, p2)), pscale(pmul([0, 1], pmul(p3, p1)), -1)),
                padd(pscale(pmul(p1, p1), 1 - d), pscale(pmul(p1, p2), -1)),
            )
            while len(v) >= len(base):
                v = padd(v, pscale([0] * (len(v) - len(base)) + base, -v[-1]))
            require(v == [0], "second_moment_quotient")
            count += 1
    return count


def exact_moments(d, n_ops, z):
    s1 = Fraction(1, 2) * (Fraction(1, 1) - Fraction(n_ops - d + 1, z))
    s2 = Fraction(1, 3) * ((Fraction(d - 1, 1) + 2 * s1) * Fraction(1, z) - s1 * s1)
    return s1, s2


def check_explicit_root_shifts():
    cases = [(d, 1, d, [0] * (d - 1)) for d in range(2, 14)]
    for j in (2, 3, 4):
        n_val = j * j
        cases.append((2, n_val, n_val + j, [n_val - j]))
        cases.append((n_val, 2, n_val + j, [0] * (n_val - 2) + [n_val - j]))
    total = 0
    for d, n_ops, z, others in cases:
        s1, s2 = exact_moments(d, n_ops, z)
        p = pform(d, n_ops)
        prod = [1]
        for rt in [z] + others:
            prod = pmul(prod, [-rt, 1])
        require(prod == p, "known_roots")
        sum1 = sum(Fraction(1, z - r) for r in others)
        sum2 = sum(Fraction(1, (z - r) * (z - r)) for r in others)
        require(s1 == sum1 and Fraction(0, 1) < s1 < Fraction(1, 1), "s1_exact")
        require(s2 == sum2 and s2 > Fraction(0, 1), "s2_exact")
        for s in (Fraction(1, 7), Fraction(1, 2), Fraction(4, 5), Fraction(1, 1)):
            denom_hi = Fraction(1, 1) - s * s1
            require(denom_hi > Fraction(0, 1), "hi_denom")
            hi = s * Fraction(denom_hi.denominator, denom_hi.numerator)
            denom_lo = denom_hi + s * hi * s2
            lo = s * Fraction(denom_lo.denominator, denom_lo.numerator)
            q = apply_shift(p, s)
            require(Fraction(0, 1) < lo < hi, "lo_lt_hi")
            require(peval(q, Fraction(z, 1) + lo) <= Fraction(0, 1), "lo_eval")
            tvals = ptaylor_frac(q, Fraction(z, 1) + hi)
            require(min(tvals) > Fraction(0, 1), "hi_taylor")
            total += 1
    return len(cases), total


def q2_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def q2_scale(x, k):
    return (k * x[0], k * x[1])


def q2_mul(x, y):
    return (x[0] * y[0] + 2 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def q2_pow(x, n):
    out = (1, 0)
    b = x
    e = n
    while e > 0:
        if e & 1:
            out = q2_mul(out, b)
        b = q2_mul(b, b)
        e = e >> 1
    return out


DYADIC_DEN = 1 << 512
SQRT2_LO = math.isqrt(2 * DYADIC_DEN * DYADIC_DEN)


def q2_pos(x):
    a, b = x
    bound = SQRT2_LO if b >= 0 else SQRT2_LO + 1
    return a * DYADIC_DEN + b * bound > 0


def choose_safe(n, k):
    if k < 0 or k > n:
        return 0
    return math.comb(n, k)


def scalar_poly_q2(d, n_ops, eps_pair, h_den, x_den):
    w_q2 = q2_scale(eps_pair, x_den)
    r_q2 = q2_scale(q2_add((d * h_den, 0), q2_scale(eps_pair, -n_ops)), x_den)
    pows = [q2_pow(w_q2, j) for j in range(min(n_ops, d) + 1)]
    coeffs = [(0, 0)] * (d + 1)
    lim = min(d, n_ops + 1)
    for j in range(lim + 1):
        u = q2_scale(pows[j], choose_safe(n_ops, j)) if j <= n_ops else (0, 0)
        v = q2_scale(q2_mul(r_q2, pows[j - 1]), choose_safe(n_ops, j - 1)) if j > 0 else (0, 0)
        sign = -1 if (j & 1) else 1
        coeffs[d - j] = q2_scale(q2_add(u, v), sign * falling_fact(d, j))
    return coeffs


def translate_q2(coeffs, x_int):
    n = len(coeffs)
    out = []
    for k in range(n):
        sa = 0
        sb = 0
        for j in range(k, n):
            fac = math.comb(j, k) * ipow(x_int, j - k)
            sa += fac * coeffs[j][0]
            sb += fac * coeffs[j][1]
        out.append((sa, sb))
    return out


def top_poly_eval(d_top, m_ops, x_num, x_den):
    p = pform(d_top, m_ops)
    acc = 0
    for i, coeff in enumerate(p):
        acc += coeff * ipow(m_ops * x_num, i) * ipow(x_den, d_top - i)
    return acc


def check_certificate(d, r0, m_ops, n_ops, eps_pair, h_den, x_num, x_den):
    require(q2_pos(q2_add((d * h_den, 0), q2_scale(eps_pair, -n_ops))), "floor_lo")
    require(q2_pos(q2_add(q2_scale(eps_pair, n_ops + 1), (-d * h_den, 0))), "floor_hi")
    if eps_pair[1] == 0:
        k_bot = divmod(r0 * h_den, eps_pair[0])[0]
        require(m_ops * eps_pair[0] == (d - r0) * h_den and n_ops == m_ops + k_bot, "rat_multiset")
    else:
        n_top = d - r0
        require(eps_pair == (0, 1) and h_den == 1 and r0 == 1 and n_ops == m_ops, "irrat_params")
        require(2 * m_ops * m_ops - n_top * n_top == 1 and m_ops > 0 and n_top > 0, "pell_upper")
        require(q2_pos((-n_top, m_ops)) and q2_pos((2 - 2 * n_top * m_ops, n_top * n_top)), "irrat_trace")
    t_rows = translate_q2(scalar_poly_q2(d, n_ops, eps_pair, h_den, x_den), d * h_den * x_num)
    require(all(q2_pos(val) for val in t_rows), "scalar_taylor_pos")
    if r0 == 1:
        require(x_num > x_den, "linear_bottom_sep")
    else:
        k_bot = divmod(r0 * h_den, eps_pair[0])[0]
        b_rows = translate_q2(scalar_poly_q2(r0, k_bot, eps_pair, h_den, x_den), r0 * h_den * x_num)
        require(all(q2_pos(val) for val in b_rows), "bottom_taylor_pos")
    require(top_poly_eval(d - r0, m_ops, x_num, x_den) < 0, "top_neg")
    return len(t_rows)


def check_auxiliary_and_limits():
    require(SQRT2_LO * SQRT2_LO < 2 * DYADIC_DEN * DYADIC_DEN < (SQRT2_LO + 1) * (SQRT2_LO + 1), "sqrt2_bracket")
    require(q2_pos((0, 1)) and not q2_pos((0, -1)) and q2_pos((3, -2)) and not q2_pos((7, -5)), "q2_order")
    require(q2_mul((2, 3), (7, -1)) == (8, 19), "q2_mul_check")
    for d, n_ops, eps_pair, h_den in ((4, 2, (3, 0), 2), (5, 3, (0, 1), 1), (4, 5, (3, 0), 4)):
        weights = [eps_pair] * n_ops + [q2_add((h_den * d, 0), q2_scale(eps_pair, -n_ops))]
        pol = [(0, 0)] * d + [(1, 0)]
        for w in weights:
            nxt = []
            for i, c in enumerate(pol):
                if i + 1 < len(pol):
                    nxt.append(q2_add(c, q2_scale(q2_mul(w, pol[i + 1]), -(i + 1))))
                else:
                    nxt.append(c)
            pol = nxt
        require(pol == scalar_poly_q2(d, n_ops, eps_pair, h_den, 1), "scalar_operator_match")
    for u in (Fraction(1, 3), Fraction(1, 2), Fraction(3, 2), Fraction(5, 3), Fraction(3, 1)):
        u2 = u * u
        inv_u = Fraction(u.denominator, u.numerator)
        inv_u2 = inv_u * inv_u
        for r0 in range(1, 9):
            r_over_eps = Fraction(r0, 1) * inv_u2
            k = divmod(r_over_eps.numerator, r_over_eps.denominator)[0]
            theta = r_over_eps - Fraction(k, 1)
            if theta == Fraction(0, 1):
                continue
            denom_j = Fraction(1, 1) + (Fraction(1, 1) - theta) * u
            inv_dj = Fraction(denom_j.denominator, denom_j.numerator)
            j_val = theta * (Fraction(1, 1) + u) * inv_dj
            gap = theta * (Fraction(1, 1) - theta) * u * (Fraction(1, 1) + u) * inv_dj
            lhs = (
                Fraction(r0, 1) * (Fraction(1, 1) + inv_u) * (Fraction(1, 1) + inv_u)
                - Fraction(r0, 1) * (Fraction(1, 1) + inv_u)
                - Fraction(k, 1) * (Fraction(1, 1) + u)
                - j_val
            )
            require(lhs == gap and gap > Fraction(0, 1), "limit_gap_identity")
            unif_gap = (Fraction(1, 1) - theta) * u * (Fraction(1, 1) + u)
            p_minus_u = (
                j_val - (Fraction(1, 1) + u)
                + (Fraction(1, 1) - theta) * (Fraction(1, 1) + u) * (Fraction(1, 1) + u)
            )
            require(p_minus_u == unif_gap - gap and unif_gap > gap, "uniform_gap_identity")


def check_core():
    grid_n = check_ode_jacobi_grid()
    fam_n, shift_n = check_explicit_root_shifts()
    check_auxiliary_and_limits()
    witnesses = (
        (152, 2, 200, 202, (3, 0), 4, 3328729, 1000000),
        (82, 2, 64, 65, (5, 0), 4, 414, 100),
        (64, 4, 12, 12, (5, 0), 1, 907, 100),
        (42, 1, 29, 29, (0, 1), 1, 421, 100),
    )
    rows_tot = 0
    for w in witnesses:
        rows_tot += check_certificate(*w)
    return (grid_n, fam_n, shift_n, len(witnesses), rows_tot)


MUTANTS = [
    ('b_val = n_ops - d + 1', 'b_val = n_ops - d + 2'),
    ('pscale(u, -j * (j + alpha))', 'pscale(u, -j * (j + alpha + 1))'),
    ('denom_hi = Fraction(1, 1) - s * s1', 'denom_hi = Fraction(1, 1) + s * s1'),
    ('denom_lo = denom_hi + s * hi * s2', 'denom_lo = denom_hi - s * hi * s2'),
    ('x[0] * y[0] + 2 * x[1] * y[1]', 'x[0] * y[0] + 3 * x[1] * y[1]'),
    ('2 * m_ops * m_ops - n_top * n_top == 1', '2 * m_ops * m_ops - n_top * n_top == -1'),
    ('require(all(q2_pos(val) for val in t_rows), "scalar_taylor_pos")',
     'require(all(q2_pos(q2_scale(val, -1)) for val in t_rows), "scalar_taylor_pos")'),
    ('require(top_poly_eval(d - r0, m_ops, x_num, x_den) < 0, "top_neg")',
     'require(top_poly_eval(d - r0, m_ops, x_num, x_den) > 0, "top_neg")'),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == "--probe":
        try:
            check_core()
        except ValueError:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    res = check_core()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    head, tail = src.split(chr(10) + "MUTANTS = [", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(MUTANTS):
            require(head.count(old) == 1 and old != new, "anchor_" + str(idx))
            mut = head.replace(old, new) + chr(10) + "MUTANTS = [" + tail
            f = pathlib.Path(tmp).joinpath("m" + str(idx) + ".py")
            f.write_bytes(mut.encode("ascii"))
            for fl in ([], ["-O"]):
                r = subprocess.run([sys.executable, "-B", "-S"] + fl + [os.fspath(f), "--probe"],
                                   capture_output=True, timeout=120)
                require((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""),
                        "survivor_" + str(idx))
            killed += 1
    print("Xu-Xu 2612.40299 Remark 1 non-reciprocal MSS counterexamples OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
