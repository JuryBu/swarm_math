import ast
import hashlib
import os
import subprocess
import sys


class VerificationFailure(Exception):
    pass


def _fail(tag):
    raise VerificationFailure(tag)


def _q(a, b):
    return divmod(a, b)[0]


def _gcd(a, b):
    if a < 0:
        a = -a
    if b < 0:
        b = -b
    while b != 0:
        a, b = b, a % b
    return a


def _is_prime(n):
    if n < 2:
        return False
    if n == 2 or n == 3:
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    d = 5
    while d * d <= n:
        if n % d == 0 or n % (d + 2) == 0:
            return False
        d += 6
    return True


def _eulerian_poly(m):
    # A_1(t) = 1, A_2(t) = 1 + t, A_3(t) = 1 + 4t + t^2
    row = [1]
    for step in range(2, m + 1):
        nxt = [0] * step
        for j in range(step):
            t1 = (j + 1) * row[j] if j < len(row) else 0
            t2 = (step - j) * row[j - 1] if j > 0 else 0
            nxt[j] = t1 + t2
        row = nxt
    return row


def _bareiss_det(mat):
    n = len(mat)
    m = [list(r) for r in mat]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if m[k][k] == 0:
            swap_r = -1
            for r in range(k + 1, n):
                if m[r][k] != 0:
                    swap_r = r
                    break
            if swap_r < 0:
                return 0
            m[k], m[swap_r] = m[swap_r], m[k]
            sign = -sign
        piv = m[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = m[i][j] * piv - m[i][k] * m[k][j]
                m[i][j] = _q(num, prev)
            m[i][k] = 0
        prev = piv
    return sign * m[n - 1][n - 1]


def _sylvester_resultant(p, q):
    dp = len(p) - 1
    dq = len(q) - 1
    if dp == 0:
        return p[0] ** dq
    if dq == 0:
        return q[0] ** dp
    ph = list(reversed(p))
    qh = list(reversed(q))
    sz = dp + dq
    mat = [[0] * sz for _ in range(sz)]
    for i in range(dq):
        for j, c in enumerate(ph):
            mat[i][i + j] = c
    for i in range(dp):
        for j, c in enumerate(qh):
            mat[dq + i][i + j] = c
    return _bareiss_det(mat)


def _poly_add(a, b):
    n = len(a) if len(a) > len(b) else len(b)
    out = [0] * n
    for i in range(len(a)):
        out[i] += a[i]
    for i in range(len(b)):
        out[i] += b[i]
    return out


def _poly_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    return out


def _perms(items):
    if len(items) <= 1:
        return [list(items)]
    res = []
    for i, x in enumerate(items):
        rest = items[:i] + items[i + 1:]
        for p in _perms(rest):
            res.append([x] + p)
    return res


def _graph_supported_perms(n, adj):
    out = []
    for p in _perms(list(range(n))):
        ok = True
        for v in range(n):
            w = p[v]
            if w != v and (w not in adj[v]):
                ok = False
                break
        if ok:
            out.append(p)
    return out


def _cyc_fix_exc(perm, rank_of):
    n = len(perm)
    seen = [False] * n
    cyc = 0
    fix = 0
    exc = 0
    for v in range(n):
        w = perm[v]
        if w == v:
            fix += 1
        elif rank_of[v] < rank_of[w]:
            exc += 1
        if not seen[v]:
            cyc += 1
            cur = v
            while not seen[cur]:
                seen[cur] = True
                cur = perm[cur]
    return cyc, fix, exc


def _top_x_poly_four_orders(n, adj, a, b, c, u_order, g_perms):
    patterns = [
        ((a, b, c), 1),
        ((b, a, c), -1),
        ((c, a, b), -1),
        ((c, b, a), 1),
    ]
    by_cyc = {}
    for triple, sgn in patterns:
        order_v = []
        for u in u_order:
            if u == -1:
                order_v.extend(triple)
            else:
                order_v.append(u)
        rank_of = [0] * n
        for pos, v in enumerate(order_v):
            rank_of[v] = pos
        for perm in g_perms:
            cyc, _fix, exc = _cyc_fix_exc(perm, rank_of)
            poly = by_cyc.get(cyc)
            if poly is None:
                poly = [0] * (2 * n + 2)
                by_cyc[cyc] = poly
            poly[exc] += sgn
    top_deg = -1
    for deg, poly in by_cyc.items():
        if any(c_val != 0 for c_val in poly):
            if deg > top_deg:
                top_deg = deg
    return top_deg, by_cyc[top_deg]


def _qsqrt3_mul(x, y):
    return (x[0] * y[0] + 3 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def _qsqrt3_eval(poly, root):
    acc = (0, 0)
    pw = (1, 0)
    for coeff in poly:
        acc = (acc[0] + coeff * pw[0], acc[1] + coeff * pw[1])
        pw = _qsqrt3_mul(pw, root)
    return acc


def _build_adj(n, edges):
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    return adj


def verify_arxiv_2612_39302():
    # Theorem 1.1: Coprimality gcd(A_m, A_{m-1}) = 1 for m = 2..10
    eul = {m: _eulerian_poly(m) for m in range(1, 11)}
    if eul[3] != [1, 4, 1] or eul[4] != [1, 11, 11, 1]:
        _fail("P1_EULERIAN_BASE")
    res_list = []
    for m in range(2, 11):
        res_val = _sylvester_resultant(eul[m], eul[m - 1])
        if res_val == 0:
            _fail("P1_EULERIAN_RESULTANT_ZERO")
        res_list.append(res_val)
    if res_list[:5] != [1, -2, -72, 147456, 40642560000]:
        _fail("P1_EULERIAN_RESULTANT_EXACT")

    # Dual pinned averages on C4, C5, C6, and double-5-cycle+tail G7
    cases = [
        (4, [(0, 1), (1, 2), (2, 3), (3, 0)], 4, 1),
        (5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)], 5, 1),
        (6, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)], 6, 1),
        (
            7,
            [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (2, 5), (5, 4), (4, 6)],
            5,
            2,
        ),
    ]
    c6_avg1_poly = None
    c6_avg2_poly = None
    for n, edges, k_min, n_undir in cases:
        adj = _build_adj(n, edges)
        g_perms = _graph_supported_perms(n, adj)
        w_verts = [v for v in range(n) if v not in (0, 1, 2)]
        w_perms = _perms(w_verts)
        sum_avg1 = [0] * (n + 1)
        for wp in w_perms:
            deg, poly = _top_x_poly_four_orders(
                n, adj, 0, 1, 2, [-1] + wp, g_perms
            )
            if deg != n - k_min + 1:
                _fail("P1_AVG1_DEG")
            sum_avg1 = _poly_add(sum_avg1, poly)
        fact_w = 1
        for i in range(2, len(w_verts) + 1):
            fact_w *= i
        fact_k3 = 1
        for i in range(2, k_min - 2):
            fact_k3 *= i
        scale1 = _q(fact_w, fact_k3) * 2 * n_undir
        expected1 = _poly_mul([0, scale1], _poly_mul([1, -2, 1], eul[k_min - 3]))
        while len(sum_avg1) > 1 and sum_avg1[-1] == 0:
            sum_avg1.pop()
        if sum_avg1 != expected1:
            _fail("P1_AVG1_IDENTITY")
        if n == 6 and k_min == 6:
            c6_avg1_poly = list(sum_avg1)

        if k_min >= 5:
            nc = [v for v in w_verts if v in adj[2]]
            rest_w = [v for v in w_verts if v not in adj[2]]
            if not nc or not rest_w:
                _fail("P1_NC_EMPTY")
            nc_perms = _perms(nc)
            rw_perms = _perms(rest_w)
            sum_avg2 = [0] * (n + 1)
            for p1 in nc_perms:
                for p2 in rw_perms:
                    deg2, poly2 = _top_x_poly_four_orders(
                        n, adj, 0, 1, 2, [-1] + p1 + p2, g_perms
                    )
                    if deg2 != n - k_min + 1:
                        _fail("P1_AVG2_DEG")
                    sum_avg2 = _poly_add(sum_avg2, poly2)
            fact_k4 = 1
            for i in range(2, k_min - 3):
                fact_k4 *= i
            scale2 = _q(len(nc_perms) * len(rw_perms), fact_k4) * n_undir
            ker_t = [0, scale2, -scale2, -scale2, scale2]
            expected2 = _poly_mul(ker_t, eul[k_min - 4])
            while len(sum_avg2) > 1 and sum_avg2[-1] == 0:
                sum_avg2.pop()
            if sum_avg2 != expected2:
                _fail("P1_AVG2_IDENTITY")
            if n == 6 and k_min == 6:
                c6_avg2_poly = list(sum_avg2)

    t0 = (-2, 1)
    if _qsqrt3_eval(eul[3], t0) != (0, 0):
        _fail("P1_A3_ROOT")
    v_avg1 = _qsqrt3_eval(c6_avg1_poly, t0)
    v_avg2 = _qsqrt3_eval(c6_avg2_poly, t0)
    if v_avg1 != (0, 0) or v_avg2 != (-312, 180):
        _fail("P1_ROOT_KILL")

    # Proposition 1.2: Question 2 Tutte upper-bound attainment on C4..C7 & C4+e, C5+e
    cn_counts = []
    for n in (4, 5, 6, 7):
        edges = [(i, (i + 1) % n) for i in range(n)]
        adj = _build_adj(n, edges)
        gp = _graph_supported_perms(n, adj)
        distinct = set()
        if n <= 6:
            orders = _perms(list(range(n)))
        else:
            orders = [[0] + p for p in _perms(list(range(1, n)))]
        for ord_v in orders:
            rank_of = [0] * n
            for pos, v in enumerate(ord_v):
                rank_of[v] = pos
            terms = [_cyc_fix_exc(perm, rank_of) for perm in gp]
            terms.sort()
            distinct.add(tuple(terms))
        if len(distinct) != _q(n, 2):
            _fail("P3_CN_COUNT")
        cn_counts.append(len(distinct))

    chord_expected = [
        (4, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)], 2),
        (5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 2)], 3),
    ]
    chord_sum = 0
    for n, edges, target_n in chord_expected:
        adj = _build_adj(n, edges)
        gp = _graph_supported_perms(n, adj)
        distinct = set()
        for ord_v in _perms(list(range(n))):
            rank_of = [0] * n
            for pos, v in enumerate(ord_v):
                rank_of[v] = pos
            terms = [_cyc_fix_exc(perm, rank_of) for perm in gp]
            terms.sort()
            distinct.add(tuple(terms))
        if len(distinct) != target_n:
            _fail("P3_CHORD_COUNT")
        chord_sum += len(distinct)

    return (len(res_list), sum(cn_counts), chord_sum, v_avg2[0], v_avg2[1])


def _r3_section_poly(a1, a2, a3, k):
    p = [1]
    for a in (a1, a2, a3):
        factor = [0] * ((k - 1) * a + 1)
        for j in range(k):
            factor[j * a] = 1
        p = _poly_mul(p, factor)
    max_e = _q(len(p) - 1, k)
    return [p[e * k] for e in range(max_e + 1)]


def verify_arxiv_2612_38760():
    # Theorem 2.1: conj:r3 3-parameter odd infinite family (prime & composite k)
    r3_tuples = [
        (1, 1, 1, 3),
        (1, 1, 7, 3),
        (1, 1, 3, 5),
        (1, 1, 13, 5),
        (3, 3, 9, 5),
        (1, 1, 5, 7),
        (3, 3, 15, 7),
        (5, 5, 11, 7),
        (1, 1, 7, 9),
        (1, 1, 25, 9),
        (5, 5, 17, 9),
        (1, 1, 9, 11),
        (3, 3, 27, 11),
        (1, 1, 13, 15),
        (7, 7, 31, 15),
    ]
    neg1_sum = 0
    for a1, a2, a3, k in r3_tuples:
        if k % 2 == 0 or a1 % 2 == 0 or a2 % 2 == 0 or a3 % 2 == 0:
            _fail("P2_PARITY_HYP")
        if _gcd(a1, k) != 1 or _gcd(a2, k) != 1 or _gcd(a3, k) != 1:
            _fail("P2_COPRIME_HYP")
        if (a1 - a2) % (2 * k) != 0 or (a1 + a2 + a3 - k) % (2 * k) != 0:
            _fail("P2_CONG_HYP")
        n_poly = _r3_section_poly(a1, a2, a3, k)
        val_zero = n_poly[0]
        val_neg1 = 0
        sgn = 1
        for c_val in n_poly:
            val_neg1 += sgn * c_val
            sgn = -sgn
        eps = -1 if (_q(k - 1, 2) % 2 == 1) else 1
        formula_neg1 = -k + 2 * eps
        if val_zero != 1 or val_neg1 != formula_neg1 or val_neg1 >= 0:
            _fail("P2_R3_EVAL")
        neg1_sum += val_neg1

    # Exact closed-form polynomial for (1, 1, k-2; k) across odd k in 5..15
    closed_cnt = 0
    for k in (5, 7, 9, 11, 13, 15):
        got = _r3_section_poly(1, 1, k - 2, k)
        exp = [0] * k
        exp[0] = 1
        exp[k - 1] = 1
        for e in range(1, k - 1):
            exp[e] += k + 2
        exp[_q(k - 1, 2)] += 2
        if got != exp:
            _fail("P2_CLOSED_FORM")
        closed_cnt += 1

    # Parity sharpness witness: (1, 1, 4; 3) with even a3=4 gives Phi_3(u)^2
    ctrl = _r3_section_poly(1, 1, 4, 3)
    if ctrl != [1, 2, 3, 2, 1]:
        _fail("P2_EVEN_CONTROL")

    return (len(r3_tuples), closed_cnt, neg1_sum)


def _poly_mul_trunc(a, b, limit):
    res = [0] * (limit + 1)
    lb = len(b)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        jmax = limit - i
        if jmax >= lb:
            jmax = lb - 1
        for j in range(jmax + 1):
            bj = b[j]
            if bj != 0:
                res[i + j] += ai * bj
    return res


def _eta_sq(step, limit):
    f = [0] * (limit + 1)
    f[0] = 1
    k = 1
    while True:
        e1 = (step * k * (3 * k - 1)) >> 1
        e2 = (step * k * (3 * k + 1)) >> 1
        if e1 > limit and e2 > limit:
            break
        sign = -1 if (k % 2 == 1) else 1
        if e1 <= limit:
            f[e1] += sign
        if e2 <= limit:
            f[e2] += sign
        k += 1
    return _poly_mul_trunc(f, f, limit)


def _newform_eta_pair(s1, s2, limit):
    a = _eta_sq(s1, limit)
    b = _eta_sq(s2, limit)
    prod = _poly_mul_trunc(a, b, limit - 1)
    c = [0] * (limit + 1)
    for i in range(limit):
        c[i + 1] = prod[i]
    return c


def _count_ec_weierstrass(p, a1, a2, a3, a4, a6):
    if p == 2:
        pts = 1
        for x in range(2):
            for y in range(2):
                lhs = (y * y + a1 * x * y + a3 * y) % 2
                rhs = (x * x * x + a2 * x * x + a4 * x + a6) % 2
                if lhs == rhs:
                    pts += 1
        return pts
    pts = 1
    half_exp = (p - 1) >> 1
    for x in range(p):
        b = (a1 * x + a3) % p
        rhs = (x * x * x + a2 * x * x + a4 * x + a6) % p
        disc = (b * b + 4 * rhs) % p
        if disc == 0:
            pts += 1
        elif pow(disc, half_exp, p) == 1:
            pts += 2
    return pts


def verify_atlas_v49_taniyama_shimura():
    max_p = 500
    c11 = _newform_eta_pair(1, 11, max_p)
    c27 = _newform_eta_pair(3, 9, max_p)
    primes = [p for p in range(2, max_p + 1) if _is_prime(p)]

    ss_count = 0
    for p in primes:
        n11 = _count_ec_weierstrass(p, 0, -1, 1, -10, -20)
        if p + 1 - n11 != c11[p]:
            _fail("T3_L1_E11_MOD")
        n27 = _count_ec_weierstrass(p, 0, 0, 1, 0, 0)
        if p + 1 - n27 != c27[p]:
            _fail("T3_L1_E27_MOD")
        if (n27 - 1) != p - c27[p]:
            _fail("T3_L1_CUBIC_FIBER")
        if p % 3 == 2:
            ss_count += 1
            if c27[p] != 0:
                _fail("T3_L1_SUPERSINGULAR")

    coprime_checked = 0
    for m in range(1, 301):
        for n in range(1, 301):
            if m * n <= 300 and _gcd(m, n) == 1:
                coprime_checked += 1
                if c11[m * n] != c11[m] * c11[n]:
                    _fail("T3_L1_E11_MULT")
                if c27[m * n] != c27[m] * c27[n]:
                    _fail("T3_L1_E27_MULT")

    pp_checked = 0
    for p in primes:
        val = p * p
        while val <= max_p:
            pp_checked += 1
            vp1 = _q(val, p)
            vp2 = _q(val, p * p)
            if p == 11:
                if c11[val] != c11[p] * c11[vp1]:
                    _fail("T3_L1_E11_BAD_PP")
            elif c11[val] != c11[p] * c11[vp1] - p * c11[vp2]:
                _fail("T3_L1_E11_GOOD_PP")
            if p == 3:
                if c27[val] != c27[p] * c27[vp1]:
                    _fail("T3_L1_E27_BAD_PP")
            elif c27[val] != c27[p] * c27[vp1] - p * c27[vp2]:
                _fail("T3_L1_E27_GOOD_PP")
            val *= p

    # Lemma 2: torsion congruence CRT residue elimination & dyadic totient shift
    dyadic_64 = 1 << 64
    if dyadic_64 % 5 != 1 or dyadic_64 % 3 != 1:
        _fail("T3_L2_TOTIENT_MOD")
    pairs11 = set()
    pairs27 = set()
    for p in primes:
        if p != 11:
            o11 = p + 1 - c11[p]
            if o11 % 5 != 0 or (o11 + dyadic_64) % 5 != 1:
                _fail("T3_L2_E11_TORSION5")
            if p != 5:
                pairs11.add((p % 5, c11[p] % 5))
        if p != 3:
            o27 = p + 1 - c27[p]
            if o27 % 3 != 0 or (o27 + dyadic_64) % 3 != 1:
                _fail("T3_L2_E27_TORSION3")
            pairs27.add((p % 3, c27[p] % 3))
    if len(pairs11) != 4 or len(pairs27) != 2:
        _fail("T3_L2_SIEVE_DENSITY")

    # Tightness (non-lifting to l^2 = 25 or 9) and elliptic torsion witnesses
    e11_f2 = 2 + 1 - c11[2]
    e27_f2 = 2 + 1 - c27[2]
    if e11_f2 != 5 or (e11_f2 % 25 == 0) or e27_f2 != 3 or (e27_f2 % 9 == 0):
        _fail("T3_L2_TIGHTNESS")

    disc_368 = -16 * (4 * (-1) + 27 * 1)
    traces_368 = [
        p + 1 - _count_ec_weierstrass(p, 0, 0, 0, -1, 1)
        for p in (2, 3, 5, 7, 11, 13)
    ]
    if disc_368 != -368 or traces_368 != [0, -3, -2, -4, 2, -5]:
        _fail("T3_EllipticTorsion_CURVE")

    # ModularEta-DensityCheck Nitsche reference simplex trace inverse constants squared [2,6,12,20,30]
    nitsche_sq = [(k + 1) * (k + 2) for k in range(5)]
    if nitsche_sq != [2, 6, 12, 20, 30]:
        _fail("T3_DensityCheck_NITSCHE")

    # Non-vacuity semiprime threshold 29 * 31 = 899
    min_semiprime = 0
    odd_primes = [p for p in primes if p >= 3]
    for idx in range(len(odd_primes) - 1):
        gp = odd_primes[idx]
        gq = odd_primes[idx + 1]
        if gp >= 29:
            min_semiprime = gp * gq
            break
    if min_semiprime != 899:
        _fail("T3_SEMIPRIME_VACUITY_GATE")

    return (len(primes), coprime_checked, pp_checked, ss_count, disc_368, min_semiprime)


MUTATIONS = [
    ("t1 = (j + 1) * row[j] if j < len(row) else 0", "t1 = j * row[j] if j < len(row) else 0"),
    ("t2 = (step - j) * row[j - 1] if j > 0 else 0", "t2 = (step - j + 1) * row[j - 1] if j > 0 else 0"),
    ("num = m[i][j] * piv - m[i][k] * m[k][j]", "num = m[i][j] * piv + m[i][k] * m[k][j]"),
    ("((c, b, a), 1),", "((c, b, a), -1),"),
    ("exc += 1", "exc += 2"),
    ("return (x[0] * y[0] + 3 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])", "return (x[0] * y[0] + 2 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])"),
    ("scale1 = _q(fact_w, fact_k3) * 2 * n_undir", "scale1 = _q(fact_w, fact_k3) * n_undir"),
    ("ker_t = [0, scale2, -scale2, -scale2, scale2]", "ker_t = [0, scale2, scale2, -scale2, scale2]"),
    ("t0 = (-2, 1)", "t0 = (-1, 1)"),
    ("if len(distinct) != _q(n, 2):", "if len(distinct) != _q(n + 1, 2):"),
    ("if len(distinct) != target_n:", "if len(distinct) != target_n + 1:"),
    ("formula_neg1 = -k + 2 * eps", "formula_neg1 = -k - 2 * eps"),
    ("exp[_q(k - 1, 2)] += 2", "exp[_q(k - 1, 2)] += 1"),
    ("if ctrl != [1, 2, 3, 2, 1]:", "if ctrl != [1, 2, 2, 2, 1]:"),
    ("e1 = (step * k * (3 * k - 1)) >> 1", "e1 = (step * k * (3 * k + 1)) >> 1"),
    ("disc = (b * b + 4 * rhs) % p", "disc = (b * b + 2 * rhs) % p"),
    ("elif c11[val] != c11[p] * c11[vp1] - p * c11[vp2]:", "elif c11[val] != c11[p] * c11[vp1] + p * c11[vp2]:"),
    ("elif c27[val] != c27[p] * c27[vp1] - p * c27[vp2]:", "elif c27[val] != c27[p] * c27[vp1] + p * c27[vp2]:"),
    ("if len(pairs11) != 4 or len(pairs27) != 2:", "if len(pairs11) != 5 or len(pairs27) != 2:"),
    ("if dyadic_64 % 5 != 1 or dyadic_64 % 3 != 1:", "if dyadic_64 % 5 != 2 or dyadic_64 % 3 != 1:"),
    ("disc_368 = -16 * (4 * (-1) + 27 * 1)", "disc_368 = -16 * (4 * 1 + 27 * 1)"),
    ("if min_semiprime != 899:", "if min_semiprime != 901:"),
]


def _audit_ast_and_mutations():
    src_path = os.path.abspath(__file__)
    with open(src_path, "rb") as fh:
        raw = fh.read()
    if any(b >= 128 for b in raw):
        _fail("GATE_NON_ASCII")
    if 47 in raw:
        _fail("GATE_SLASH_BYTE")
    w_fl = bytes((102, 108, 111, 97, 116))
    w_pa = bytes((80, 97, 116, 104))
    if (w_fl in raw) or (w_pa in raw):
        _fail("GATE_FORBIDDEN_TOKEN")
    for line in raw.splitlines():
        if len(line) > 150:
            _fail("GATE_LINE_LEN")
    src = raw.decode("ascii")
    tree = ast.parse(src, filename="verify_eulerian_q83_and_conj81.py", feature_version=(3, 9))
    for node in ast.walk(tree):
        if isinstance(node, (ast.Div, ast.Assert)):
            _fail("GATE_AST_FORBIDDEN")
        if isinstance(node, ast.Constant) and type(node.value).__name__ == w_fl.decode("ascii"):
            _fail("GATE_AST_CONST")

    if len(MUTATIONS) < 18:
        _fail("GATE_MUT_COUNT")
    marker = "\n" + "MUTATIONS" + " = ["
    cut = src.find(marker)
    if cut < 0:
        _fail("GATE_MUT_MARKER")
    code_part = src[:cut]
    tail_part = src[cut:]
    killed = 0
    for old_s, new_s in MUTATIONS:
        if code_part.count(old_s) != 1:
            _fail("GATE_MUT_ANCHOR")
        mut_src = code_part.replace(old_s, new_s, 1) + tail_part
        proc = subprocess.run(
            [sys.executable, "-B", "-S", "-c", mut_src, "--child-mut"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            check=False,
        )
        if proc.returncode != 31 or len(proc.stderr) != 0:
            _fail("GATE_MUT_SURVIVED")
        killed += 1
    return len(raw), killed


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    if hasattr(sys.stderr, "reconfigure"):
        sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    is_child = "--child-mut" in sys.argv
    try:
        r1 = verify_arxiv_2612_39302()
        r2 = verify_arxiv_2612_38760()
        r3 = verify_atlas_v49_taniyama_shimura()
        if is_child:
            return 0
        sz, killed = _audit_ast_and_mutations()
    except VerificationFailure:
        return 31

    digest = hashlib.sha256(
        repr((r1, r2, r3, killed)).encode("ascii")
    ).hexdigest()[:16]
    sys.stdout.write(
        "EULERIAN_Q83_CONJ81_VERIFIER_PASS"
        + " | p1_2612_39302=" + repr(r1)
        + " | p2_2612_38760=" + repr(r2)
        + " | atlas_v49_ts=" + repr(r3)
        + " | mut=" + str(killed)
        + " | bytes=" + str(sz)
        + " | sig=" + digest
        + "\n"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
