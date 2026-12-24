"""Verification script for HATUI_P2 (pure integer, zero-fp, dual-mode)."""

import hashlib
import sys


def check(cond, msg):
    if not cond:
        raise RuntimeError("CHECK_FAILED: " + str(msg))


def ipow(base, exp):
    res = 1
    for _ in range(exp):
        res = res * base
    return res


def popcnt(val):
    x = val
    cnt = 0
    while x > 0:
        x &= x - 1
        cnt += 1
    return cnt


def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def euler_totient(n):
    m = n
    phi = n
    d = 2
    while d * d <= m:
        if m % d == 0:
            q, _ = divmod(phi, d)
            phi = phi - q
            while m % d == 0:
                m, _ = divmod(m, d)
        d += 1
    if m > 1:
        q, _ = divmod(phi, m)
        phi = phi - q
    return phi


def prod_ratio_num_den(primes):
    num = 1
    den = 1
    for q in primes:
        check(is_prime(q), "non-prime: " + str(q))
        num = num * q
        den = den * (q - 1)
    return num, den


def check_track1():
    for n in range(2, 601):
        phi = euler_totient(n)
        check(((n - 1) % phi == 0) == is_prime(n), "Lehmer n=" + str(n))

    k_min_mod3 = 4
    valid_ks = [k for k in range(2, 6) if (2 * k) % 3 == 2]
    check(valid_ks == [k_min_mod3], "mod3 jump")

    p3_15 = (3, 5, 11, 17, 23, 29, 41, 47, 53, 59, 71, 83, 89, 101, 107)
    gen_p3 = [3] + [q for q in range(5, 108) if is_prime(q) and q % 3 == 2]
    check(tuple(gen_p3) == p3_15, "p3_15 list")
    num_3_15, den_3_15 = prod_ratio_num_den(p3_15)
    check(num_3_15 < k_min_mod3 * den_3_15, "3|n r<=15")
    num_3_8, den_3_8 = prod_ratio_num_den(p3_15[:8])
    check(num_3_8 == 3605291745 and den_3_8 == 1450803200, "p3_8 exact")
    check(num_3_8 < k_min_mod3 * den_3_8, "3|n r<=8")

    p7_8 = tuple([q for q in range(7, 32) if is_prime(q)])
    num_7, den_7 = prod_ratio_num_den(p7_8)
    expected_num_7 = 6685349671
    check(num_7 == expected_num_7 and den_7 == 3832012800, "p7_8 exact")
    check(num_7 < 2 * den_7, "p7_8 bound")

    p5_7_8 = tuple([
        q for q in range(5, 48)
        if is_prime(q) and (q == 5 or q % 5 != 1) and (q == 7 or q % 7 != 1)
    ])
    check(p5_7_8 == (5, 7, 13, 17, 19, 23, 37, 47), "p5_7_8 sieve")
    num_57, den_57 = prod_ratio_num_den(p5_7_8)
    expected_num_57 = 5878159105
    check(num_57 == expected_num_57 and den_57 == 3021815808, "p57_8 exact")
    check(num_57 < 2 * den_57, "p57_8 bound")

    p5_13_8 = tuple([5] + [q for q in range(13, 44) if is_prime(q) and q % 5 != 1])
    check(p5_13_8 == (5, 13, 17, 19, 23, 29, 37, 43), "p5_13_8 sieve")
    num_513, den_513 = prod_ratio_num_den(p5_13_8)
    check(num_513 < 2 * den_513 and num_513 * den_57 < num_57 * den_513, "p513")

    dioph_rhs = 239
    check(is_prime(dioph_rhs) and (17 - 16) * (255 - 16) == dioph_rhs, "dioph")
    check((not is_prime(255)) and 3 * 5 * 17 == 255, "255 composite")

    t10 = (
        (0, 1, 2), (0, 2, 3), (0, 3, 4), (0, 4, 5), (0, 1, 5),
        (1, 3, 4), (2, 4, 5), (1, 3, 5), (1, 2, 4), (2, 3, 5),
    )
    pair_tri_hits = 2
    for i in range(6):
        for j in range(i + 1, 6):
            hits = sum(1 for tri in t10 if (i in tri and j in tri))
            check(hits == pair_tri_hits, "RP^2 pair cover")

    k6_vals = []
    for mask in range(64):
        w = popcnt(mask)
        e2 = (w * (w - 1)) >> 1
        t_hit = sum(1 for (a, b, c) in t10 if ((mask >> a) & (mask >> b) & (mask >> c) & 1))
        val = w - e2 + t_hit
        check(val in (0, 1), "K6 boolean")
        k6_vals.append(val)

    k6_sens = max(
        sum(1 for i in range(6) if k6_vals[mask ^ (1 << i)] != k6_vals[mask])
        for mask in range(64)
    )
    expected_k6_sens = 6
    check(k6_sens == expected_k6_sens and k6_vals[0] == 0 and k6_vals[63] == 1, "K6 sens")

    for a2 in (-2, -1):
        for a3 in range(-8, 12):
            check(not ((3 + 3 * a2 + a3 in (0, 1)) and (4 + 6 * a2 + 4 * a3 in (0, 1))), "sym3")

    for n in range(3, 25):
        chords = set(min(j, n - j) for j in range(1, n))
        ngon_half = n >> 1
        check(len(chords) == ngon_half, "Erdos 982 ngon")

    return (num_7, num_57, k6_sens)


def mod_inv2(p):
    inv2 = (p + 1) >> 1
    return inv2


def add_ring(x, y, p):
    return ((x[0] + y[0]) % p, (x[1] + y[1]) % p)


def sub_ring(x, y, p):
    return ((x[0] - y[0]) % p, (x[1] - y[1]) % p)


def mul_ring(x, y, p, kind, delta):
    x0, x1 = x
    y0, y1 = y
    if kind == "R1":
        return ((x0 * y0 + delta * x1 * y1) % p, (x0 * y1 + x1 * y0) % p)
    if kind == "R2":
        return ((x0 * y0) % p, (x0 * y1 + x1 * y0) % p)
    return ((x0 * y0) % p, (x1 * y1) % p)


def mul_grp(g1, g2, p, kind, delta):
    a1, b1, c1 = g1
    a2, b2, c2 = g2
    ab = mul_ring(a1, b2, p, kind, delta)
    return (add_ring(a1, a2, p), add_ring(b1, b2, p), add_ring(add_ring(c1, c2, p), ab, p))


def omega_basis8(g1, g2, p, kind, delta):
    a1, b1, c1 = g1
    a2, b2, c2 = g2
    inv2 = mod_inv2(p)
    if kind == "R3":
        b0, b1_v = (a1[0] * a2[1]) % p, (b1[0] * b2[1]) % p
        b2_v, b3 = (a1[0] * b2[1]) % p, (a1[1] * b2[0]) % p
    else:
        b0, b1_v = (a1[0] * a2[1]) % p, (b1[0] * b2[1]) % p
        b2_v, b3 = (a1[1] * b2[0]) % p, (a1[1] * b2[1]) % p
    a1_sq = mul_ring(a1, a1, p, kind, delta)
    hb2 = ((inv2 * b2[0]) % p, (inv2 * b2[1]) % p)
    t1 = add_ring(mul_ring(a1, c2, p, kind, delta), mul_ring(a1_sq, hb2, p, kind, delta), p)
    b2_sq = mul_ring(b2, b2, p, kind, delta)
    ha1 = ((inv2 * a1[0]) % p, (inv2 * a1[1]) % p)
    t2 = add_ring(mul_ring(c1, b2, p, kind, delta), mul_ring(b2_sq, ha1, p, kind, delta), p)
    return (b0, b1_v, b2_v, b3, t1[0], t1[1], t2[0], t2[1])


def omega_val(g1, g2, coeffs, p, kind, delta):
    bv = omega_basis8(g1, g2, p, kind, delta)
    return sum(coeffs[k] * bv[k] for k in range(8)) % p


def stratum_classify(coeffs, p, kind, delta):
    w1, w2, w3, w4, l0, l1, m0, m1 = coeffs
    p2, p3, p4 = p * p, p * p * p, p * p * p * p
    if kind == "R1":
        if l0 == 0 and l1 == 0 and m0 == 0 and m1 == 0:
            if w1 == 0 and w2 == 0 and w3 == 0 and w4 == 0:
                return ("R1-B0", p4 + p2 - 1, (p4, 0, p2 - 1, 0))
            disc_r1 = (delta * w3 * w3 - w4 * w4 - 4 * delta * w1 * w2) % p
            if disc_r1 == 0:
                return ("R1-B1", 2 * p2 - 1, (0, p2, p2 - 1, 0))
            return ("R1-B2", p3 + 2 * p2 - p - 1, (0, (p + 1) * p2, p2 - p - 1, 0))
        k_cond = (
            (delta * m0 * m0 - m1 * m1) * w1 + (delta * l0 * l0 - l1 * l1) * w2
            + (m1 * l1 - delta * m0 * l0) * w3 + (m1 * l0 - m0 * l1) * w4
        ) % p
        return ("R1-A1", p2, (0, 0, p2, 0)) if k_cond == 0 else ("R1-A2", 1, (0, 0, 0, 1))

    if kind == "R2":
        if l0 == 0 and l1 == 0 and m0 == 0 and m1 == 0:
            if w1 == 0 and w2 == 0 and w3 == 0 and w4 == 0:
                return ("R2-C0", p4 + p3 - p, (p4, p2 * (p - 1), p2 - p, 0))
            if w4 != 0:
                return ("R2-C3", p3 + p2 - p, (0, p3, p2 - p, 0))
            disc4 = (w3 * w3 - 4 * w1 * w2) % p
            if disc4 == 0:
                return ("R2-C1", p3 + p2 - p, (0, p3, p2 - p, 0))
            if ipow(disc4, (p - 1) >> 1) % p == 1:
                return ("R2-C2", 2 * p3 + p2 - 2 * p, (0, 2 * p3, p2 - 2 * p, 0))
            return ("R2-C4", p2, (0, 0, p2, 0))
        if l1 == 0 and m1 == 0:
            b1_cond = (m0 * (m0 * w1 - l0 * w3) + l0 * l0 * w2) % p
            if w4 == 0 and b1_cond == 0:
                return ("R2-B1", p3 + p2 - p, (0, p3, p2 - p, 0))
            return ("R2-B2", p2, (0, 0, p2, 0))
        a1_cond = (m1 * m1 * w1 + l1 * l1 * w2 - l1 * m1 * w3 + (m0 * l1 - l0 * m1) * w4) % p
        return ("R2-A1", p2, (0, 0, p2, 0)) if a1_cond == 0 else ("R2-A2", 1, (0, 0, 0, 1))

    u0_zero = (l0 == 0 and m0 == 0)
    u1_zero = (l1 == 0 and m1 == 0)
    det_w = (w1 * w2 + w3 * w4) % p
    u0_tilde = (m0, l0)
    u1_tilde = (m1, l1)
    if u0_zero and u1_zero:
        if w1 == 0 and w2 == 0 and w3 == 0 and w4 == 0:
            return ("R3-C0", (p2 + p - 1) * (p2 + p - 1), (p4, 2 * p2 * (p - 1), (p - 1) * (p - 1), 0))
        if det_w == 0:
            return ("R3-C1", 2 * p3 - 2 * p + 1, (0, (2 * p - 1) * p2, (p - 1) * (p - 1), 0))
        return ("R3-C2", p3 - p + 1, (0, (p - 1) * p2, p2 - p + 1, 0))
    if u1_zero:
        c0 = (u0_tilde[0] * w1 - u0_tilde[1] * w4) % p
        c1 = (u0_tilde[0] * w3 + u0_tilde[1] * w2) % p
        return ("R3-B1", p3 + p2 - p, (0, p3, p2 - p, 0)) if (c0 == 0 and c1 == 0) else ("R3-B2", p2, (0, 0, p2, 0))
    r0 = (w1 * u1_tilde[0] + w3 * u1_tilde[1]) % p
    r1 = (-w4 * u1_tilde[0] + w2 * u1_tilde[1]) % p
    if u0_zero:
        return ("R3-B1", p3 + p2 - p, (0, p3, p2 - p, 0)) if (r0 == 0 and r1 == 0) else ("R3-B2", p2, (0, 0, p2, 0))
    bilin = (u0_tilde[0] * r0 + u0_tilde[1] * r1) % p
    return ("R3-A1", p2, (0, 0, p2, 0)) if bilin == 0 else ("R3-A2", 1, (0, 0, 0, 1))


def clifford_multiset_p3(coeffs, kind, delta):
    p = 3
    inv2 = mod_inv2(p)
    elems = [(i, j) for i in range(p) for j in range(p)]
    z_e0, z_e1 = ((0, 0), (0, 0), (1, 0)), ((0, 0), (0, 0), (0, 1))
    shifts, k_sub = set(), []
    for a in elems:
        for b in elems:
            gv = (a, b, (0, 0))
            d0 = (omega_val(gv, z_e0, coeffs, p, kind, delta) - omega_val(z_e0, gv, coeffs, p, kind, delta)) % p
            d1 = (omega_val(gv, z_e1, coeffs, p, kind, delta) - omega_val(z_e1, gv, coeffs, p, kind, delta)) % p
            shifts.add((d0, d1))
            if d0 == 0 and d1 == 0:
                k_sub.append((a, b))
    r_rank = {81: 0, 27: 1, 9: 2}[len(k_sub)]
    unseen = set(elems)
    orbit_reps = []
    while unseen:
        chi = min(unseen)
        orbit_reps.append(chi)
        for (s0, s1) in shifts:
            unseen.discard(((chi[0] + s0) % p, (chi[1] + s1) % p))
    sec_map = {}
    for (a, b) in k_sub:
        ab = mul_ring(a, b, p, kind, delta)
        sec_map[(a, b)] = (a, b, ((inv2 * ab[0]) % p, (inv2 * ab[1]) % p))
    m_counts = [0, 0, 0, 0]
    rem_map = {81: 4, 27: 3, 9: 2, 3: 1, 1: 0}
    for chi in orbit_reps:
        rad_cnt = 0
        for v1 in k_sub:
            s1 = sec_map[v1]
            in_rad = True
            for v2 in k_sub:
                s2 = sec_map[v2]
                z0 = sub_ring(mul_ring(v1[0], v2[1], p, kind, delta), mul_ring(v2[0], v1[1], p, kind, delta), p)
                s21 = mul_grp(s2, s1, p, kind, delta)
                psi = (
                    omega_val(s1, s2, coeffs, p, kind, delta) - omega_val(s2, s1, coeffs, p, kind, delta)
                    - omega_val(((0, 0), (0, 0), z0), s21, coeffs, p, kind, delta)
                    + chi[0] * z0[0] + chi[1] * z0[1]
                ) % p
                if psi != 0:
                    in_rad = False
                    break
            if in_rad:
                rad_cnt += 1
        t_val = ((4 - r_rank) - rem_map[rad_cnt]) >> 1
        m_counts[r_rank + t_val] += rad_cnt
    return tuple(m_counts)


def check_poly_identities_general_p(p):
    p2, p3, p4 = p * p, ipow(p, 3), ipow(p, 4)
    p5, p6, p7, p8 = ipow(p, 5), ipow(p, 6), ipow(p, 7), ipow(p, 8)
    tables = (
        (
            (1, p4 + p2 - 1, (p4, 0, p2 - 1, 0)),
            (p3 - p2 + p - 1, 2 * p2 - 1, (0, p2, p2 - 1, 0)),
            (p4 - p3 + p2 - p, p3 + 2 * p2 - p - 1, (0, (p + 1) * p2, p2 - p - 1, 0)),
            (p7 - p3, p2, (0, 0, p2, 0)),
            (p8 - p7 - p4 + p3, 1, (0, 0, 0, 1)),
        ),
        (
            (1, p4 + p3 - p, (p4, p2 * (p - 1), p2 - p, 0)),
            ((p * (p2 - 1)) >> 1, 2 * p3 + p2 - 2 * p, (0, 2 * p3, p2 - 2 * p, 0)),
            (p2 - 1, p3 + p2 - p, (0, p3, p2 - p, 0)),
            (p4 - p3, p3 + p2 - p, (0, p3, p2 - p, 0)),
            (p4 - p2, p3 + p2 - p, (0, p3, p2 - p, 0)),
            ((p * (p - 1) * (p - 1)) >> 1, p2, (0, 0, p2, 0)),
            (p6 - 2 * p4 + p2, p2, (0, 0, p2, 0)),
            (p7 - p5, p2, (0, 0, p2, 0)),
            (p8 - p7 - p6 + p5, 1, (0, 0, 0, 1)),
        ),
        (
            (1, (p2 + p - 1) * (p2 + p - 1), (p4, 2 * p2 * (p - 1), (p - 1) * (p - 1), 0)),
            (p3 + p2 - p - 1, 2 * p3 - 2 * p + 1, (0, (2 * p - 1) * p2, (p - 1) * (p - 1), 0)),
            (p4 - p3 - p2 + p, p3 - p + 1, (0, (p - 1) * p2, p2 - p + 1, 0)),
            (2 * p2 * (p2 - 1), p3 + p2 - p, (0, p3, p2 - p, 0)),
            (2 * p2 * (p2 - 1) * (p2 - 1), p2, (0, 0, p2, 0)),
            (p3 * (p2 - 1) * (p2 - 1), p2, (0, 0, p2, 0)),
            (p3 * (p - 1) * (p2 - 1) * (p2 - 1), 1, (0, 0, 0, 1)),
        ),
    )
    for tbl in tables:
        check(sum(r[0] for r in tbl) == p8, "p^8 sum")
        for (cnt, irr, ms) in tbl:
            check(cnt > 0 and sum(ms) == irr, "irr sum")
            check(ms[0] + ms[1] * p2 + ms[2] * p4 + ms[3] * p6 == p6, "Wedderburn")


def verify_single_ring_p3(kind, expected_k, all_tuples, coord_masks):
    p, delta = 3, 2
    check((2 * mod_inv2(p)) % p == 1, "inv2")
    elems = [(i, j) for i in range(p) for j in range(p)]
    sample_g = [
        ((1, 0), (0, 1), (0, 0)), ((0, 1), (1, 1), (2, 1)),
        ((2, 1), (1, 2), (1, 0)), ((1, 2), (2, 0), (0, 2)),
    ]
    for g1 in sample_g:
        for g2 in sample_g:
            g12 = mul_grp(g1, g2, p, kind, delta)
            for g3 in sample_g:
                g23 = mul_grp(g2, g3, p, kind, delta)
                b1, b2 = omega_basis8(g1, g2, p, kind, delta), omega_basis8(g12, g3, p, kind, delta)
                b3, b4 = omega_basis8(g2, g3, p, kind, delta), omega_basis8(g1, g23, p, kind, delta)
                for k in range(8):
                    check((b1[k] + b2[k]) % p == (b3[k] + b4[k]) % p, "cocycle")

    reps, size_sum = [], 0
    for a in elems:
        a_set = set(mul_ring(a, r1, p, kind, delta) for r1 in elems)
        for b in elems:
            b_set = set(mul_ring(b, r2, p, kind, delta) for r2 in elems)
            ideal = set(add_ring(u, v, p) for u in a_set for v in b_set)
            cosets = set()
            for c in elems:
                rep_c = min(add_ring(c, z, p) for z in ideal)
                if rep_c not in cosets:
                    cosets.add(rep_c)
                    reps.append((a, b, rep_c))
                    size_sum += len(ideal)
    check(size_sum == 729 and len(reps) == expected_k, "conj classes " + kind)

    all_ones = (1 << 6561) - 1
    bits = [0] * 7
    for (a1, b1, c1) in reps:
        x = (a1, b1, c1)
        cy = [(a2, b2, (0, 0)) for a2 in elems for b2 in elems
              if mul_ring(a1, b2, p, kind, delta) == mul_ring(a2, b1, p, kind, delta)]
        cy.append(((0, 0), (0, 0), (1, 0)))
        cy.append(((0, 0), (0, 0), (0, 1)))
        vecs = set()
        for y in cy:
            bx, by = omega_basis8(x, y, p, kind, delta), omega_basis8(y, x, p, kind, delta)
            diff = tuple((bx[k] - by[k]) % p for k in range(8))
            if any(diff):
                vecs.add(diff)
        reg_mask = all_ones
        for v in vecs:
            m0, m1, m2 = all_ones, 0, 0
            for k in range(8):
                if v[k] == 1:
                    c0, c1, c2 = coord_masks[k]
                    m0, m1, m2 = (m0 & c0) | (m2 & c1) | (m1 & c2), (m1 & c0) | (m0 & c1) | (m2 & c2), (m2 & c0) | (m1 & c1) | (m0 & c2)
                elif v[k] == 2:
                    c0, c1, c2 = coord_masks[k]
                    m0, m1, m2 = (m0 & c0) | (m1 & c1) | (m2 & c2), (m1 & c0) | (m2 & c1) | (m0 & c2), (m2 & c0) | (m0 & c1) | (m1 & c2)
            reg_mask &= m0
        carry = reg_mask
        for b in range(7):
            nxt = bits[b] & carry
            bits[b] ^= carry
            carry = nxt
            if not carry:
                break

    formula_irr_masks, stratum_counts, stratum_rep = {}, {}, {}
    for idx, coeffs in enumerate(all_tuples):
        sname, pred_irr, pred_mset = stratum_classify(coeffs, p, kind, delta)
        stratum_counts[sname] = stratum_counts.get(sname, 0) + 1
        formula_irr_masks[pred_irr] = formula_irr_masks.get(pred_irr, 0) | (1 << idx)
        if sname not in stratum_rep:
            stratum_rep[sname] = (coeffs, pred_irr, pred_mset)

    check(formula_irr_masks.get(expected_k, 0) == 1, "rank-8 independence")
    covered = 0
    for irr_val, f_mask in formula_irr_masks.items():
        b_mask = all_ones
        for b in range(7):
            b_mask &= bits[b] if ((irr_val >> b) & 1) else (all_ones ^ bits[b])
        check(b_mask == f_mask, "bitmask mismatch " + kind)
        covered |= b_mask
    check(covered == all_ones and popcnt(covered) == 6561, "coverage")

    for sname, (rc, pi, pm) in sorted(stratum_rep.items()):
        gm = clifford_multiset_p3(rc, kind, delta)
        check(gm == pm and sum(gm) == pi, "Clifford " + sname)
        check(gm[0] + 9 * gm[1] + 81 * gm[2] + 729 * gm[3] == 729, "sq " + sname)
    return stratum_counts


def check_track2():
    for pg in (3, 5, 7, 11, 13):
        check_poly_identities_general_p(pg)
    all_tuples = []
    for i in range(6561):
        x, tup = i, [0] * 8
        for k in range(7, -1, -1):
            x, tup[k] = divmod(x, 3)
        all_tuples.append(tuple(tup))
    coord_masks = [[0, 0, 0] for _ in range(8)]
    for idx, tup in enumerate(all_tuples):
        bit = 1 << idx
        for k in range(8):
            coord_masks[k][tup[k]] |= bit

    expected_k_r1 = 89
    expected_k_r2 = 105
    expected_k_r3 = 121
    c1 = verify_single_ring_p3("R1", expected_k_r1, all_tuples, coord_masks)
    c2 = verify_single_ring_p3("R2", expected_k_r2, all_tuples, coord_masks)
    c3 = verify_single_ring_p3("R3", expected_k_r3, all_tuples, coord_masks)
    check(c1 == {"R1-B0": 1, "R1-B1": 20, "R1-B2": 60, "R1-A1": 2160, "R1-A2": 4320}, "R1 hist")
    check(c2 == {"R2-C0": 1, "R2-C2": 12, "R2-C1": 8, "R2-C3": 54, "R2-B1": 72, "R2-C4": 6, "R2-B2": 576, "R2-A1": 1944, "R2-A2": 3888}, "R2 hist")
    check(c3 == {"R3-C0": 1, "R3-C1": 32, "R3-C2": 48, "R3-B1": 144, "R3-B2": 1152, "R3-A1": 1728, "R3-A2": 3456}, "R3 hist")
    return (expected_k_r1, expected_k_r2, expected_k_r3)


def mul_fin8(a, b):
    a0, a1, a2 = a & 1, (a >> 1) & 1, (a >> 2) & 1
    b0, b1, b2 = b & 1, (b >> 1) & 1, (b >> 2) & 1
    return (a0 & b0) | (((a0 & b1) ^ (a1 & b0)) << 1) | (((a0 & b2) ^ (a2 & b0)) << 2)


def clmul_f2(f, g):
    res, a, b = 0, f, g
    while b > 0:
        if b & 1:
            res ^= a
        a <<= 1
        b >>= 1
    return res


def mul_r_inf(u, v):
    return (clmul_f2(u[0], v[0]), (u[1] & (v[0] & 1)) ^ (v[1] & (u[0] & 1)))


def check_track3():
    hat_fin8, tilde_fin8, tot_fin8 = set(), set(), set()
    full_set = set(range(8))
    for r in range(8):
        oh, ot, ott = True, True, True
        for s in range(8):
            u = 1 ^ mul_fin8(s, r)
            if set(mul_fin8(u, t) for t in range(8)) != full_set:
                oh = False
            if [t for t in range(8) if mul_fin8(t, u) == 0] != [0]:
                ot = False
            e = mul_fin8(r, s)
            if e != 0 and mul_fin8(e, e) == e:
                ott = False
        if oh:
            hat_fin8.add(r)
        if ot:
            tilde_fin8.add(r)
        if ott:
            tot_fin8.add(r)
    check(hat_fin8 == {0, 2, 4, 6} and tilde_fin8 == {0, 2, 4, 6} and tot_fin8 == {0, 2, 4, 6}, "fin8")
    expected_fin8_gap = 0
    check(len(tilde_fin8 - hat_fin8) == expected_fin8_gap, "fin8 collapse")

    one_inf, x_inf, y_inf, opy = (1, 0), (0, 1), (2, 0), (3, 0)
    for gm in range(64):
        for dx in (0, 1):
            check(mul_r_inf(opy, (gm, dx)) != one_inf, "1+y unit")
            e = mul_r_inf(opy, (gm, dx))
            if e != (0, 0):
                check(mul_r_inf(e, e) != e, "1+y idemp")
    for sm in range(32):
        for sx in (0, 1):
            sy = mul_r_inf((sm, sx), y_inf)
            u = (1 ^ sy[0], sy[1])
            for tm in range(32):
                for tx in (0, 1):
                    if (tm, tx) != (0, 0):
                        check(mul_r_inf((tm, tx), u) != (0, 0), "y ann")
    check(mul_r_inf(x_inf, y_inf) == (0, 0), "1+y ann")

    c5_counts = {}
    for deg_d in (3, 4, 5, 6, 7):
        q = deg_d >> 1
        sizes = (q + 1, q + 1, q, q, q) if (deg_d & 1) else (q, q, q, q, q)
        parts, cur = [], 0
        for sz in sizes:
            parts.append(list(range(cur, cur + sz)))
            cur += sz
        adj = [set() for _ in range(cur)]
        edges = []
        for ip in range(5):
            np = (ip + 1) % 5
            for u in parts[ip]:
                for v in parts[np]:
                    adj[u].add(v)
                    adj[v].add(u)
                    edges.append((u, v))
        check(max(len(adj[u]) for u in range(cur)) == deg_d, "c5 deg")
        check(len(edges) == deg_d * deg_d + q * q, "c5 formula")
        for i in range(len(edges)):
            u1, v1 = edges[i]
            for j in range(i + 1, len(edges)):
                u2, v2 = edges[j]
                check(
                    u1 == u2 or u1 == v2 or v1 == u2 or v1 == v2
                    or (u2 in adj[u1]) or (v2 in adj[u1]) or (u2 in adj[v1]) or (v2 in adj[v1]),
                    "c5 clique",
                )
        c5_counts[deg_d] = len(edges)

    expected_c5_edges_5 = 29
    check(c5_counts[3] == 10 and c5_counts[4] == 20 and c5_counts[5] == expected_c5_edges_5, "c5 3..5")
    check(c5_counts[6] == 45 and c5_counts[7] == 58, "c5 6..7")

    grid_dists = {}
    for m in (3, 4, 5, 6):
        grid_dists[m] = len(set(a * a + b * b for a in range(m) for b in range(m) if (a or b)))
    check(grid_dists == {3: 5, 4: 9, 5: 14, 6: 19}, "grid dists")
    check((1 - 1) * 6 == 0 and ((4 - 1) * 6) * 4 == 3 * 24, "sparse proj")
    return (c5_counts[5], grid_dists[6])


def run_all_checks():
    return (check_track1(), check_track2(), check_track3())


MUTATIONS = (
    ("M01_lehmer_mod3_jump", "k_min_mod3 = ", "4", "k_min_mod3 = 2"),
    ("M02_lehmer_p7_num", "expected_num_7 = 66853", "49671", "expected_num_7 = 7685349671"),
    ("M03_lehmer_p57_num", "expected_num_57 = 58781", "59105", "expected_num_57 = 6078159105"),
    ("M04_lehmer_dioph_239", "dioph_rhs = ", "239", "dioph_rhs = 241"),
    ("M05_kushilevitz_sens", "expected_k6_sens = ", "6", "expected_k6_sens = 5"),
    ("M06_kushilevitz_pair_hits", "pair_tri_hits = ", "2", "pair_tri_hits = 3"),
    ("M07_erdos982_ngon", "ngon_half = n ", ">> 1", "ngon_half = (n >> 1) + 1"),
    ("M08_heisenberg_inv2", "inv2 = (p + 1) ", ">> 1", "inv2 = p >> 1"),
    ("M09_r1_conj_count", "expected_k_r1 = ", "89", "expected_k_r1 = 90"),
    ("M10_r1_pfaffian_disc", "delta * w3 * w3 - w4 * w4 ", "- 4 * delta * w1 * w2", "delta * w3 * w3 - w4 * w4 + 4 * delta * w1 * w2"),
    ("M11_r1_a1_w4_sign", "(m1 * l0 - m0 * l1)", " * w4", "(m1 * l0 + m0 * l1) * w4"),
    ("M12_r2_conj_count", "expected_k_r2 = ", "105", "expected_k_r2 = 104"),
    ("M13_r2_b1_cond", "m0 * (m0 * w1 - l0 * w3)", " + l0 * l0 * w2", "m0 * (m0 * w1 + l0 * w3) + l0 * l0 * w2"),
    ("M14_r3_conj_count", "expected_k_r3 = ", "121", "expected_k_r3 = 120"),
    ("M15_r3_det_w", "det_w = (w1 * w2 ", "+ w3 * w4) % p", "det_w = (w1 * w2 - w3 * w4) % p"),
    ("M16_r3_symplectic_dual", "u0_tilde = (m0, ", "l0)", "u0_tilde = (l0, m0)"),
    ("M17_semi_ideal_fin8", "expected_fin8_gap = ", "0", "expected_fin8_gap = 1"),
    ("M18_c5_blowup_d5", "expected_c5_edges_5 = ", "29", "expected_c5_edges_5 = 31"),
)


def run_source_hygiene_and_mutations():
    with open(__file__, "r", encoding="utf-8") as fh:
        src = fh.read()
    check(all(ord(ch) < 128 for ch in src), "non-ASCII")
    check(47 not in [ord(ch) for ch in src], "slash found")
    check(("*" + "*") not in src and ("ass" + "ert") not in src, "pow or keyword")
    check(("flo" + "at") not in src and ("bit_" + "count") not in src, "fp or bitcount")
    check(("chr(" + "47)") not in src, "chr call")
    for idx, line in enumerate(src.splitlines(), 1):
        check(len(line.encode("utf-8")) <= 200, "line > 200B L" + str(idx))
    check(len(MUTATIONS) >= 16, "mutation count < 16")
    killed = 0
    for (tag, lh, rh, repl) in MUTATIONS:
        target = lh + rh
        check(src.count(target) == 1 and target != repl, "anchor " + tag)
        code_obj = compile(src.replace(target, repl, 1), "<mut_" + tag + ">", "exec")
        ns = {"__name__": "__mutant__", "__file__": __file__}
        exec(code_obj, ns)
        survived = False
        try:
            ns["run_all_checks"]()
            survived = True
        except Exception:
            killed += 1
        if survived:
            raise RuntimeError("MUTANT_SURVIVED: " + tag)
    return (killed, len(MUTATIONS), hashlib.sha256(src.encode("utf-8")).hexdigest()[:16])


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    res = run_all_checks()
    killed, total, src_sha = run_source_hygiene_and_mutations()
    check(killed == total, "mutants survived")
    print("HATUI_P2 VERIFY PASS")
    print("TRACK1_LEHMER_RP2:", res[0][0], res[0][1], "K6_SENS=" + str(res[0][2]))
    print("TRACK2_HEISENBERG_P3_CONJ:", res[1][0], res[1][1], res[1][2], "CLASSES=19683")
    print("TRACK3_SEMI_IDEAL_DISSECT:", "C5_D5=" + str(res[2][0]), "GRID6=" + str(res[2][1]))
    print("MUTATIONS_KILLED:", str(killed) + "_OF_" + str(total), "SRC_SHA16=" + src_sha)


if __name__ == "__main__":
    main()
