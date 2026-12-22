#!/usr/bin/env python3
"""Clean-room zero-code-sharing verifier for e889_3br_aud (Erdos #889 stage e889_3br & stage e889_74sup)."""

import math
import pathlib
import sys


class AuditFailure(RuntimeError):
    """Dedicated semantic exception for independent audit verification and mutation testing."""


def check(cond, msg):
    if not cond:
        raise AuditFailure(msg)


M_MOD = 223092870
L_MOD = 7436429
A_RES = (1, 9699691, 38798761, 58198141)
D_RES = (93933841, 103633531, 152131981)
H_A111 = 30
H_A777 = 21870000000
H_D595 = 1968300000
H_D11311 = 2700000000000
P_LE23 = (2, 3, 5, 7, 11, 13, 17, 19, 23)
P_EXTRA120 = (31, 37, 41, 61, 73, 97, 181, 241)


def vp_int(val, p):
    n = abs(val)
    if n == 0:
        raise AuditFailure("vp_int called on zero")
    vp_acc = 0
    while n % p == 0:
        n //= p
        vp_acc += 1
    return vp_acc


def eval_a111_factors(x):
    f1 = (x - 1) * (x - 1) + 1
    f2 = (x + 1) * (x + 1) + 1
    x2 = x * x
    f3 = (x2 - x) * (x2 - x) + (x - 2) * (x - 2)
    f4 = (x2 + x) * (x2 + x) + (x + 2) * (x + 2)
    return (f1, f2, f3, f4)


def sieve_primes_up_to(limit):
    if limit < 2:
        return ()
    flags = bytearray([1]) * (limit + 1)
    flags[0] = 0
    flags[1] = 0
    r = math.isqrt(limit)
    for i in range(2, r + 1):
        if flags[i]:
            step = i
            start = i * i
            count = ((limit - start) // step) + 1
            flags[start : limit + 1 : step] = bytearray(count)
    return tuple(i for i in range(2, limit + 1) if flags[i])


def build_orbit_mod_l():
    g = pow(2, 1440, L_MOD)
    orbit = {}
    cur = 1
    for idx in range(11):
        if cur in orbit:
            raise AuditFailure("orbit collapsed early")
        orbit[cur] = idx
        cur = (cur * g) % L_MOD
    if cur != 1:
        raise AuditFailure("g^11 != 1 mod L")
    g3 = pow(3, 1440, L_MOD)
    g5 = pow(5, 1440, L_MOD)
    if g3 not in orbit or g5 not in orbit:
        raise AuditFailure("3^1440 or 5^1440 outside 2^1440 orbit")
    return g, orbit, orbit[g3], orbit[g5]


def compute_a111_max_supports(primes141, limit_i=120):
    g, _, b_exp, c_exp = build_orbit_mod_l()
    targs = [((r + 29) // 30) % L_MOD for r in A_RES]
    coset_map = {}
    for d0 in range(11):
        g_inv = pow(g, (11 - d0) % 11, L_MOD)
        coset_map[(targs[0] * g_inv) % L_MOD] = d0
    r_shifts = []
    for t in targs:
        found = -1
        for sh in range(11):
            if (targs[0] * pow(g, sh, L_MOD)) % L_MOD == t:
                found = sh
                break
        if found < 0:
            raise AuditFailure("A residue target outside common coset")
        r_shifts.append(found)

    p2_l = [pow(2, 12 * i, L_MOD) for i in range(limit_i)]
    p3_l = [pow(3, 12 * i, L_MOD) for i in range(limit_i)]
    p5_l = [pow(5, 12 * i, L_MOD) for i in range(limit_i)]
    triples = []
    for i in range(limit_i):
        a = p2_l[i]
        for j in range(limit_i):
            ab = (a * p3_l[j]) % L_MOD
            for k in range(limit_i):
                d0 = coset_map.get((ab * p5_l[k]) % L_MOD)
                if d0 is not None:
                    triples.append((i, j, k, d0))

    counts = [0] * (len(triples) * 4)
    for p in primes141:
        if p <= 5:
            continue
        inv2_p = (p + 1) // 2
        g1 = pow(2, 1320, p)
        g2 = pow((3 * pow(inv2_p, b_exp, p)) % p, 120, p)
        g3 = pow((5 * pow(inv2_p, c_exp, p)) % p, 120, p)
        hp_set = {1}
        for gen in (g1, g2, g3):
            cur_g = gen
            if cur_g not in hp_set:
                merged = set(hp_set)
                while cur_g not in hp_set:
                    for h_el in hp_set:
                        merged.add((h_el * cur_g) % p)
                    cur_g = (cur_g * gen) % p
                    if cur_g == 1:
                        break
                hp_set = merged

        inc_by_val = [0] * p
        for f_idx in range(4):
            hit_coset = set()
            for x in range(1, p):
                if eval_a111_factors(x)[f_idx] % p == 0:
                    for h_el in hp_set:
                        hit_coset.add((x * h_el) % p)
            f_bit = 1 << (8 * f_idx)
            for v_el in hit_coset:
                inc_by_val[v_el] += f_bit
        if not any(inc_by_val):
            continue

        p2_id = [
            [pow(2, i + 120 * ((d0 + sh) % 11), p) for sh in r_shifts]
            for i in range(limit_i)
            for d0 in range(11)
        ]
        p3_j = [pow(3, j, p) for j in range(limit_i)]
        p5_k = [pow(5, k, p) for k in range(limit_i)]
        idx4 = 0
        for i, j, k, d0 in triples:
            base35 = (p3_j[j] * p5_k[k]) % p
            t4 = p2_id[i * 11 + d0]
            counts[idx4] += inc_by_val[(t4[0] * base35) % p]
            counts[idx4 + 1] += inc_by_val[(t4[1] * base35) % p]
            counts[idx4 + 2] += inc_by_val[(t4[2] * base35) % p]
            counts[idx4 + 3] += inc_by_val[(t4[3] * base35) % p]
            idx4 += 4

    m0 = m1 = m2 = m3 = 0
    for packed in counts:
        if (packed & 255) > m0:
            m0 = packed & 255
        if ((packed >> 8) & 255) > m1:
            m1 = (packed >> 8) & 255
        if ((packed >> 16) & 255) > m2:
            m2 = (packed >> 16) & 255
        if ((packed >> 24) & 255) > m3:
            m3 = (packed >> 24) & 255
    return len(counts), (m0, m1, m2, m3)


def egcd_inv_mod(a, m):
    if m <= 1:
        return 0
    r0, r1 = a % m, m
    s0, s1 = 1, 0
    while r1 != 0:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if r0 != 1:
        raise AuditFailure("modular inverse does not exist")
    return s0 % m


def build_kernel_basis(t_vec, mod_p):
    k = len(t_vec)
    g = mod_p
    for x in t_vec:
        g = math.gcd(g, x % mod_p)
    idx_mod = mod_p // g
    reduced_t = [(x % mod_p) // g for x in t_vec]
    piv = -1
    for idx in range(k):
        if math.gcd(reduced_t[idx], idx_mod) == 1:
            piv = idx
            break
    if piv < 0:
        raise AuditFailure("kernel congruence lacks unit pivot")
    inv_piv = egcd_inv_mod(reduced_t[piv], idx_mod)
    rows = []
    first = [0] * k
    first[piv] = idx_mod
    rows.append(first)
    for j in range(k):
        if j == piv:
            continue
        row = [0] * k
        row[j] = 1
        row[piv] = (-reduced_t[j] * inv_piv) % idx_mod
        rows.append(row)
    return rows, idx_mod, g


def exact_det_bareiss(rows):
    m = len(rows)
    mat = [list(r) for r in rows]
    prev = 1
    det_sign = 1
    for p in range(m):
        if mat[p][p] == 0:
            swapped = False
            for r in range(p + 1, m):
                if mat[r][p] != 0:
                    mat[p], mat[r] = mat[r], mat[p]
                    det_sign = -det_sign
                    swapped = True
                    break
            if not swapped:
                return 0
        piv = mat[p][p]
        for r in range(p + 1, m):
            for c in range(p + 1, m):
                mat[r][c] = (mat[r][c] * piv - mat[r][p] * mat[p][c]) // prev
            mat[r][p] = 0
        prev = piv
    return det_sign * mat[m - 1][m - 1]


def exact_gram_minors(rows):
    k = len(rows)
    gram = []
    for i in range(k):
        ri = rows[i]
        grow = []
        for j in range(k):
            rj = rows[j]
            g_dot = 0
            for a_el, b_el in zip(ri, rj):
                g_dot += a_el * b_el
            grow.append(g_dot)
        gram.append(grow)
    return [exact_det_bareiss([gram[i][:m] for i in range(m)]) for m in range(1, k + 1)]


def reduce_lattice_lll(basis):
    b_mat = [list(r) for r in basis]
    n = len(b_mat)
    dim = len(b_mat[0])

    def r_norm(num, den):
        if den < 0:
            num, den = -num, -den
        g = math.gcd(abs(num), den)
        return num // g, den // g

    def r_add(a, b):
        return r_norm(a[0] * b[1] + b[0] * a[1], a[1] * b[1])

    def r_sub(a, b):
        return r_norm(a[0] * b[1] - b[0] * a[1], a[1] * b[1])

    def r_mul(a, b):
        return r_norm(a[0] * b[0], a[1] * b[1])

    def r_div(a, b):
        return r_norm(a[0] * b[1], a[1] * b[0])

    def compute_gs():
        b_star = []
        mu = [[(0, 1)] * n for _ in range(n)]
        b_norm = [(0, 1)] * n
        for i in range(n):
            vi = [(x, 1) for x in b_mat[i]]
            for j in range(i):
                s = (0, 1)
                for c in range(dim):
                    if b_mat[i][c] != 0 and b_star[j][c][0] != 0:
                        s = r_add(s, (b_mat[i][c] * b_star[j][c][0], b_star[j][c][1]))
                mij = r_div(s, b_norm[j])
                mu[i][j] = mij
                if mij[0] != 0:
                    for c in range(dim):
                        vi[c] = r_sub(vi[c], r_mul(mij, b_star[j][c]))
            b_star.append(vi)
            ns = (0, 1)
            for c in range(dim):
                if vi[c][0] != 0:
                    ns = r_add(ns, (vi[c][0] * vi[c][0], vi[c][1] * vi[c][1]))
            b_norm[i] = ns
        return mu, b_norm

    mu, b_norm = compute_gs()
    k = 1
    lll_steps = 0
    while k < n:
        lll_steps += 1
        if lll_steps > 2000:
            raise AuditFailure("LLL failed to converge")
        for j in range(k - 1, -1, -1):
            if 2 * abs(mu[k][j][0]) > mu[k][j][1]:
                q = (2 * mu[k][j][0] + mu[k][j][1]) // (2 * mu[k][j][1])
                if q != 0:
                    for c in range(dim):
                        b_mat[k][c] -= q * b_mat[j][c]
                    for l_idx in range(j):
                        mu[k][l_idx] = r_sub(mu[k][l_idx], (q * mu[j][l_idx][0], mu[j][l_idx][1]))
                    mu[k][j] = r_sub(mu[k][j], (q, 1))
        m_num, m_den = mu[k][k - 1]
        lhs_n, lhs_d = b_norm[k]
        rhs_n = (99 * m_den * m_den - 100 * m_num * m_num) * b_norm[k - 1][0]
        rhs_d = 100 * m_den * m_den * b_norm[k - 1][1]
        if lhs_n * rhs_d >= rhs_n * lhs_d:
            k += 1
        else:
            b_mat[k], b_mat[k - 1] = b_mat[k - 1], b_mat[k]
            mu, b_norm = compute_gs()
            k = max(k - 1, 1)
    return b_mat


def verify_kernel_gram_cert(t_vec, mod_p, rows, r_bound):
    g = mod_p
    for x in t_vec:
        g = math.gcd(g, x % mod_p)
    expected_det = mod_p // g
    for row in rows:
        dot = 0
        for ti, ri in zip(t_vec, row):
            dot += ti * ri
        if dot % mod_p != 0:
            raise AuditFailure("basis row violates T.z = 0 mod P")
    det_val = abs(exact_det_bareiss(rows))
    if det_val != expected_det:
        raise AuditFailure("basis determinant != P // g")
    minors = exact_gram_minors(rows)
    r_sq = r_bound * r_bound
    prev_minor = 1
    for dm in minors:
        if dm <= r_sq * prev_minor:
            return False
        prev_minor = dm
    return True


def bootstrap_a111_height(primes141, b_init, steps):
    b_cur = b_init
    history = []
    for _ in range(steps):
        r_a111 = 2 * b_cur + 1
        r2 = r_a111 * r_a111
        r6 = r2 * r2 * r2
        bitlens = []
        for p in primes141:
            bases = (2, 3, 7) if p == 5 else (2, 3, 5)
            e = 1
            lll_tries = 0
            while True:
                p_pow = p ** e
                if p_pow * p_pow <= r6:
                    e += 1
                    continue
                lll_tries += 1
                if lll_tries > 30:
                    raise AuditFailure("A111 LLL search window exceeded")
                p_sq = p_pow * p_pow
                euler_e = (p - 1) * (p_pow // p)
                t_vec = []
                for b_el in bases:
                    num = pow(b_el, euler_e, p_sq) - 1
                    if num % p_pow != 0:
                        raise AuditFailure("Euler power failed P divisibility")
                    t_vec.append((num // p_pow) % p_pow)
                rows0, _, g = build_kernel_basis(t_vec, p_pow)
                if g != 1:
                    raise AuditFailure("A111 odd prime kernel lacked unit T_i")
                red = reduce_lattice_lll(rows0)
                if verify_kernel_gram_cert(t_vec, p_pow, red, r_a111):
                    bitlens.append(p_pow.bit_length())
                    break
                e += 1
        bitlens.sort(reverse=True)
        top_sum = sum(bitlens[:45])
        b_a111_next = (top_sum + 8) // 2
        history.append((r_a111, top_sum, b_a111_next))
        b_cur = b_a111_next
    return history


def strip_prime_product(val, q_prod):
    g = math.gcd(val, q_prod)
    while g > 1:
        val //= g
        if val == 1:
            return 1
        g = math.gcd(val, g)
    return val


def scan_a111_roots(bit_limit, primes141):
    targs = tuple(((r + 29) // 30) % L_MOD for r in A_RES)
    u_map = {}
    cur = 1
    g2 = pow(2, 12, L_MOD)
    for u_idx in range(330):
        if cur in u_map:
            raise AuditFailure("ord_L(2^12) < 330")
        u_map[cur] = u_idx
        cur = (cur * g2) % L_MOD
    if cur != 1:
        raise AuditFailure("ord_L(2^12) != 330")

    g3 = pow(3, 12, L_MOD)
    g5 = pow(5, 12, L_MOD)
    g3_inv = pow(g3, 659, L_MOD)
    g5_inv = pow(g5, 659, L_MOD)
    if (g3 * g3_inv) % L_MOD != 1 or (g5 * g5_inv) % L_MOD != 1:
        raise AuditFailure("ord_L(3^12 or 5^12) != 660")

    q_all = 2
    q_34 = 2
    for p in primes141:
        q_all *= p
        can34 = False
        for x in range(p):
            f_vals = eval_a111_factors(x)
            if f_vals[2] % p == 0 or f_vals[3] % p == 0:
                can34 = True
                break
        if can34:
            q_34 *= p

    lim = 1 << bit_limit
    cnt = 0
    chksum = 0
    exceptions = []
    p3 = 1
    inv3 = 1
    while p3 < lim:
        p35 = p3
        inv35 = inv3
        while p35 < lim:
            for targ in targs:
                u0 = u_map.get((targ * inv35) % L_MOD)
                if u0 is not None:
                    w_root = p35 << u0
                    while w_root < lim:
                        cnt += 1
                        chksum += w_root % 1000003
                        f1, f2, f3, f4 = eval_a111_factors(w_root)
                        ok = (
                            strip_prime_product(f1, q_all) > 1
                            and strip_prime_product(f2, q_all) > 1
                            and strip_prime_product(f3, q_34) > 1
                            and strip_prime_product(f4, q_34) > 1
                        )
                        if not ok:
                            exceptions.append(w_root)
                        w_root <<= 330
            p35 *= 5
            inv35 = (inv35 * g5_inv) % L_MOD
        p3 *= 3
        inv3 = (inv3 * g3_inv) % L_MOD
    return cnt, chksum, tuple(exceptions)


def col_vote_mask39(p, n_mod_p):
    j0 = (-n_mod_p) % p
    mask = 0
    for j_col in range(j0, 40, p):
        if j_col != 29:
            mask |= 1 << j_col
    return mask


def scan_short_board_s120(h_val, residues, limit_i=120):
    g, _, _, _ = build_orbit_mod_l()
    targ0 = ((residues[0] + 29) // 30) % L_MOD
    coset = set((targ0 * pow(g, (11 - idx) % 11, L_MOD)) % L_MOD for idx in range(11))
    for r in residues:
        t_r = ((r + 29) // 30) % L_MOD
        if not any((t_r * pow(g, idx, L_MOD)) % L_MOD == targ0 for idx in range(11)):
            raise AuditFailure("residue outside phase G-coset")

    r_info = []
    for r in residues:
        m1 = m2 = m3 = m4 = 0
        for p in P_LE23:
            vm = col_vote_mask39(p, r % p)
            m4 |= m3 & vm
            m3 |= m2 & vm
            m2 |= m1 & vm
            m1 |= vm
        r_info.append((r, m1, m2, m3, m4))

    p2 = [pow(2, 12 * i, L_MOD) for i in range(limit_i)]
    p3 = [pow(3, 12 * i, L_MOD) for i in range(limit_i)]
    p5 = [pow(5, 12 * i, L_MOD) for i in range(limit_i)]
    h30_s120 = (h_val // 30) % L_MOD

    ep = {}
    for p in P_EXTRA120:
        if pow(2, 1440, p) != 1 or pow(3, 1440, p) != 1 or pow(5, 1440, p) != 1:
            raise AuditFailure("extra s=120 prime fails period 1440")
        ep[p] = (
            h_val % p,
            [pow(2, 12 * i, p) for i in range(limit_i)],
            [pow(3, 12 * i, p) for i in range(limit_i)],
            [pow(5, 12 * i, p) for i in range(limit_i)],
            [col_vote_mask39(p, rp) for rp in range(p)],
        )

    compat = v4 = v3 = unhit = 0
    supports = set()
    for i in range(limit_i):
        al = (h30_s120 * p2[i]) % L_MOD
        for j in range(limit_i):
            abl = (al * p3[j]) % L_MOD
            for k in range(limit_i):
                if (abl * p5[k]) % L_MOD not in coset:
                    continue
                em = []
                for p in P_EXTRA120:
                    hp, t2, t3, t5, vms = ep[p]
                    em.append((p, vms[(hp * t2[i] * t3[j] * t5[k] - 29) % p]))
                for r, m1, m2, m3, m4 in r_info:
                    compat += 1
                    b1_s, b2_s, b3_s, b4_s = m1, m2, m3, m4
                    for _, vm in em:
                        b4_s |= b3_s & vm
                        b3_s |= b2_s & vm
                        b2_s |= b1_s & vm
                        b1_s |= vm
                    if b4_s:
                        v4 += 1
                    elif b3_s:
                        v3 += 1
                        low = b3_s & -b3_s
                        col = low.bit_length() - 1
                        s_primes = []
                        for p in P_LE23:
                            if (r + col) % p == 0:
                                s_primes.append(p)
                        for p, vm in em:
                            if (vm >> col) & 1:
                                s_primes.append(p)
                        if len(s_primes) != 3:
                            raise AuditFailure("3-vote column did not have exact support size 3")
                        supports.add((col, tuple(sorted(s_primes))))
                    else:
                        unhit += 1
    dp_pairs = set((col - 29, p) for col, s_tup in supports for p in s_tup)
    return compat, v4, v3, unhit, supports, dp_pairs


def bound_vp_shifted_center(b_box, h_val, d_shift, p):
    if d_shift == 0:
        raise AuditFailure("d_shift must be nonzero")
    h_ord = vp_int(abs(d_shift), p)
    v_ord = vp_int(h_val, p)
    if h_ord < v_ord:
        return h_ord
    if p not in (2, 3, 5) and h_ord > 0:
        return h_ord
    if p in (2, 3, 5) and (h_ord - v_ord) % 12 != 0:
        return h_ord

    bases = [q for q in (2, 3, 5) if q != p]
    c_rem = abs(d_shift)
    for q in (p, 2, 3, 5):
        while c_rem % q == 0:
            c_rem //= q
    if c_rem > 1:
        bases.append(c_rem)
    dim = len(bases)
    r_shift_box = 12 * b_box + 60
    r2_dim = (r_shift_box * r_shift_box) ** dim
    e = 3
    lll_tries = 0
    while True:
        p_pow = p ** e
        if p_pow * p_pow <= r2_dim:
            e += 1
            continue
        p_sq = p_pow * p_pow
        euler_e = (p - 1) * (p_pow // p)
        if euler_e % 2 != 0:
            raise AuditFailure("Euler exponent E must be even for +-1 lifting")
        t_vec = []
        for b_el in bases:
            num = pow(b_el, euler_e, p_sq) - 1
            if num % p_pow != 0:
                raise AuditFailure("base^E - 1 not divisible by P")
            t_vec.append((num // p_pow) % p_pow)
        g = p_pow
        for x in t_vec:
            g = math.gcd(g, x)
        idx_mod = p_pow // g
        if idx_mod * idx_mod <= r2_dim:
            e += 1
            continue
        lll_tries += 1
        if lll_tries > 30:
            raise AuditFailure("shifted center LLL search window exceeded")
        rows0, _, _ = build_kernel_basis(t_vec, p_pow)
        red = reduce_lattice_lll(rows0)
        if verify_kernel_gram_cert(t_vec, p_pow, red, r_shift_box):
            return e + h_ord
        e += 1


def bootstrap_short_supports(h_val, supports, b_init, steps):
    dp_pairs = sorted(set((col - 29, p) for col, s_tup in supports for p in s_tup))
    b_cur = b_init
    history = []
    for _ in range(steps):
        cache = {}
        for d_shift, p in dp_pairs:
            cache[(d_shift, p)] = bound_vp_shifted_center(b_cur, h_val, d_shift, p)
        max_v = 0
        for col, s_tup in supports:
            d_shift = col - 29
            v_bits = 0
            for p in s_tup:
                v_bits += (p ** cache[(d_shift, p)]).bit_length()
            if v_bits > max_v:
                max_v = v_bits
        b_short_next = (max_v + 11) // 12
        history.append((max_v, b_short_next))
        b_cur = b_short_next
    return history


def scan_smooth3_low_segment(limit_val):
    smooth = []
    p2 = 1
    while p2 < limit_val:
        p23 = p2
        while p23 < limit_val:
            p235 = p23
            while p235 < limit_val:
                smooth.append(p235)
                p235 *= 5
            p23 *= 3
        p2 *= 2
    smooth.sort()
    d595_hits = 0
    d11311_hits = 0
    a777_hits = 0
    d_set = set(D_RES)
    a_set = set(A_RES)
    for w in smooth:
        w12 = pow(w, 12, M_MOD)
        if (H_D595 * w12 - 29) % M_MOD in d_set:
            d595_hits += 1
        if (H_D11311 * w12 - 29) % M_MOD in d_set:
            d11311_hits += 1
        if (H_A777 * w12 - 29) % M_MOD in a_set:
            a777_hits += 1
    return len(smooth), (d595_hits, d11311_hits, a777_hits)


def scan_a777_s840_subdivision(primes_up_to_5000, parent_limit=120):
    g, _, _, _ = build_orbit_mod_l()
    p_new840 = tuple(
        p
        for p in primes_up_to_5000
        if p >= 29
        and p not in P_EXTRA120
        and pow(2, 10080, p) == 1
        and pow(3, 10080, p) == 1
        and pow(5, 10080, p) == 1
    )
    r_masks = []
    r_col_p = []
    for r in A_RES:
        m1 = m2 = m3 = m4 = 0
        cp = [[] for _ in range(40)]
        for p in P_LE23:
            vm = col_vote_mask39(p, r % p)
            m4 |= m3 & vm
            m3 |= m2 & vm
            m2 |= m1 & vm
            m1 |= vm
            for col in range(40):
                if (vm >> col) & 1:
                    cp[col].append(p)
        r_masks.append((r, ((r + 29) // 30) % L_MOD, m1, m2, m3, m4))
        r_col_p.append(cp)

    targ0 = r_masks[0][1]
    coset_a = set((targ0 * pow(g, (11 - idx) % 11, L_MOD)) % L_MOD for idx in range(11))
    p2_l = [pow(2, 12 * i, L_MOD) for i in range(parent_limit)]
    p3_l = [pow(3, 12 * i, L_MOD) for i in range(parent_limit)]
    p5_l = [pow(5, 12 * i, L_MOD) for i in range(parent_limit)]
    h30_l = (H_A777 // 30) % L_MOD

    e120_pow = {}
    for p in P_EXTRA120:
        e120_pow[p] = (
            H_A777 % p,
            [pow(2, 12 * i, p) for i in range(parent_limit)],
            [pow(3, 12 * i, p) for i in range(parent_limit)],
            [pow(5, 12 * i, p) for i in range(parent_limit)],
            [col_vote_mask39(p, rp) for rp in range(p)],
        )

    parent_groups = []
    for i in range(parent_limit):
        al = (h30_l * p2_l[i]) % L_MOD
        for j in range(parent_limit):
            abl = (al * p3_l[j]) % L_MOD
            for k in range(parent_limit):
                if (abl * p5_l[k]) % L_MOD not in coset_a:
                    continue
                em = []
                for p in P_EXTRA120:
                    hp, t2, t3, t5, vms = e120_pow[p]
                    vm = vms[(hp * t2[i] * t3[j] * t5[k] - 29) % p]
                    if vm:
                        em.append((p, vm))
                rem_r = []
                for r_idx, (_, _, m1, m2, m3, m4) in enumerate(r_masks):
                    b1, b2, b3, b4 = m1, m2, m3, m4
                    for _, vm in em:
                        b4 |= b3 & vm
                        b3 |= b2 & vm
                        b2 |= b1 & vm
                        b1 |= vm
                    if not b4 and not b3:
                        bcp = [list(r_col_p[r_idx][col]) for col in range(40)]
                        for p120, vm120 in em:
                            cm = vm120
                            while cm:
                                low = cm & -cm
                                bcp[low.bit_length() - 1].append(p120)
                                cm ^= low
                        rem_r.append((r_idx, b1, b2, b3, bcp))
                if rem_r:
                    parent_groups.append((i, j, k, rem_r))

    new840_pow = []
    for p in p_new840:
        new840_pow.append((
            p,
            H_A777 % p,
            [pow(2, 12 * i, p) for i in range(parent_limit)],
            [pow(3, 12 * i, p) for i in range(parent_limit)],
            [pow(5, 12 * i, p) for i in range(parent_limit)],
            [pow(2, 1440 * a, p) for a in range(7)],
            [pow(3, 1440 * a, p) for a in range(7)],
            [pow(5, 1440 * a, p) for a in range(7)],
            [col_vote_mask39(p, rp) for rp in range(p)],
        ))

    sub_v4 = sub_v3 = sub_unhit = 0
    cyc5_hit = cyc7_hit = 0
    unique_js = set()
    for i, j, k, rem_r in parent_groups:
        hits_by_idx = [[] for _ in range(343)]
        for p, hp, b2, b3_, b5, s2, s3, s5, vms in new840_pow:
            base_m = (hp * b2[i] * b3_[j] * b5[k]) % p
            idx = 0
            for a in range(7):
                ma = (base_m * s2[a]) % p
                for b in range(7):
                    mab = (ma * s3[b]) % p
                    for c in range(7):
                        vm = vms[(mab * s5[c] - 29) % p]
                        if vm:
                            hits_by_idx[idx].append((p, vm))
                        idx += 1

        cyc5_idx = [False] * 343
        cyc7_idx = [False] * 343
        idx = 0
        for a in range(7):
            u840 = i + 120 * a
            u5 = (1 + 2 * u840) % 5 == 0
            u7 = (1 + 2 * u840) % 7 == 0
            for b in range(7):
                v840 = j + 120 * b
                uv5 = u5 and ((1 + 2 * v840) % 5 == 0)
                uv7 = u7 and ((1 + 2 * v840) % 7 == 0)
                for c in range(7):
                    t840 = k + 120 * c
                    if uv5 and ((1 + 2 * t840) % 5 == 0):
                        cyc5_idx[idx] = True
                    if uv7 and ((1 + 2 * t840) % 7 == 0):
                        cyc7_idx[idx] = True
                    idx += 1

        for _, m1_0, m2_0, m3_0, bcp in rem_r:
            for idx in range(343):
                b1, b2_m, b3_m, b4_m = m1_0, m2_0, m3_0, 0
                hlist = hits_by_idx[idx]
                for _, vm in hlist:
                    b4_m |= b3_m & vm
                    b3_m |= b2_m & vm
                    b2_m |= b1 & vm
                    b1 |= vm
                if b4_m:
                    sub_v4 += 1
                elif b3_m:
                    sub_v3 += 1
                    best_s840 = None
                    cm = b3_m
                    while cm:
                        low = cm & -cm
                        col = low.bit_length() - 1
                        cm ^= low
                        s_list = list(bcp[col])
                        for p840, vm840 in hlist:
                            if (vm840 >> col) & 1:
                                s_list.append(p840)
                        s_list.sort()
                        s_tup = tuple(s_list)
                        if len(s_tup) != 3:
                            raise AuditFailure("s=840 3-vote support size != 3")
                        key = (s_tup[-1], s_tup[0] + s_tup[1] + s_tup[2], col, s_tup)
                        if best_s840 is None or key < best_s840:
                            best_s840 = key
                    unique_js.add((best_s840[2], best_s840[3]))
                else:
                    sub_unhit += 1
                    if cyc5_idx[idx]:
                        cyc5_hit += 1
                    if cyc7_idx[idx]:
                        cyc7_hit += 1
    dp_set = set((col - 29, p) for col, s_tup in unique_js for p in s_tup)
    max_p = max((p for _, p in dp_set), default=0)
    return sub_v4, sub_v3, sub_unhit, unique_js, dp_set, max_p, cyc5_hit, cyc7_hit


def poly_mul_int(p_a, p_b):
    res = [0] * (len(p_a) + len(p_b) - 1)
    for i, ca in enumerate(p_a):
        if ca != 0:
            for j, cb in enumerate(p_b):
                res[i + j] += ca * cb
    return tuple(res)


def poly_div_exact_int(num, den):
    if den[-1] != 1:
        raise AuditFailure("cyclotomic divisor must be monic")
    rem = list(num)
    deg_n = len(num) - 1
    deg_d = len(den) - 1
    if deg_n < deg_d:
        raise AuditFailure("degree underflow in exact poly div")
    quot = [0] * (deg_n - deg_d + 1)
    for sh in range(deg_n - deg_d, -1, -1):
        coeff = rem[deg_d + sh]
        quot[sh] = coeff
        if coeff != 0:
            for j in range(deg_d + 1):
                rem[sh + j] -= coeff * den[j]
    if any(x != 0 for x in rem):
        raise AuditFailure("non-exact polynomial division")
    return tuple(quot)


def cyclotomic_poly_int(n):
    divs = [d for d in range(1, n + 1) if n % d == 0]
    phi_map = {}
    for d in divs:
        cur = [0] * (d + 1)
        cur[0] = -1
        cur[d] = 1
        cur_t = tuple(cur)
        for e in divs:
            if e < d and d % e == 0:
                cur_t = poly_div_exact_int(cur_t, phi_map[e])
        phi_map[d] = cur_t
    return phi_map[n]


def eval_poly_int(coeffs, x):
    acc = 0
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


def scan_cyclotomic_roots(ell, bit_limit):
    if ell not in (5, 7):
        raise AuditFailure("ell must be 5 or 7")
    phis = (
        cyclotomic_poly_int(4),
        cyclotomic_poly_int(12),
        cyclotomic_poly_int(4 * ell),
        cyclotomic_poly_int(12 * ell),
    )
    prod_poly = (1,)
    for ph in phis:
        prod_poly = poly_mul_int(prod_poly, ph)
    target_poly = [0] * (6 * ell + 1)
    target_poly[0] = 1
    target_poly[6 * ell] = 1
    if prod_poly != tuple(target_poly):
        raise AuditFailure("Phi_4*Phi_12*Phi_{4l}*Phi_{12l} != Y^{6l}+1")

    q20 = 2 * 3 * 5 * 7 * 11 * 13 * 17 * 19
    a_set = set(A_RES)
    lim = 1 << bit_limit
    u_start = (ell - 1) // 2
    cnt = 0
    failures = 0
    u = u_start
    while (1 << u) < lim:
        p2 = 1 << u
        v = u_start
        p3_step = 3 ** ell
        p3 = 3 ** u_start
        while p2 * p3 < lim:
            p23 = p2 * p3
            t = u_start
            p5_step = 5 ** ell
            p5 = 5 ** u_start
            while p23 * p5 < lim:
                w = p23 * p5
                if (H_A777 * pow(w, 12, M_MOD) - 29) % M_MOD in a_set:
                    cnt += 1
                    y_val = (2 ** ((1 + 2 * u) // ell)) * (3 ** ((1 + 2 * v) // ell)) * (
                        5 ** ((1 + 2 * t) // ell)
                    )
                    for ph in phis:
                        f_val = eval_poly_int(ph, y_val)
                        if strip_prime_product(f_val, q20) <= 1:
                            failures += 1
                t += ell
                p5 *= p5_step
            v += ell
            p3 *= p3_step
        u += ell
    return cnt, failures


def capelli_min_shift(h_val, fam_const, mod_exp):
    n = fam_const * h_val
    d_min = 1
    p = 2
    while p * p <= n:
        if n % p == 0:
            p_exp = 0
            while n % p == 0:
                n //= p
                p_exp += 1
            cap_rem = p_exp % mod_exp
            if cap_rem:
                d_min *= p ** cap_rem
        p += 1 if p == 2 else 2
    if n > 1:
        d_min *= n ** (1 % mod_exp)
    return d_min


def yu_rank3_upper_const():
    fact20 = math.factorial(20)
    e_num = 0
    cur_f = 1
    for k in range(20):
        if k > 0:
            cur_f *= k
        e_num += (fact20 // cur_f) * 19
    e_num += 20
    e_den = 19 * fact20
    if 16 * e_num * 1000000 > 43492512 * e_den:
        raise AuditFailure("16e rational upper bound failed")

    if 243 * (10 ** 12) > 15588458 * 15588458:
        raise AuditFailure("3^(5/2) rational upper bound failed")

    def verify_ln_bounds(x_val, lo_micro, hi_micro):
        zn = x_val - 1
        zd = x_val + 1
        num, den = 0, 1
        zp_n = zn
        zp_d = zd
        zn2 = zn * zn
        zd2 = zd * zd
        for k in range(80):
            odd = 2 * k + 1
            tn = 2 * zp_n
            td = odd * zp_d
            num = num * td + tn * den
            den = den * td
            g = math.gcd(num, den)
            num //= g
            den //= g
            zp_n *= zn2
            zp_d *= zd2
        if lo_micro is not None:
            if num * 1000000 <= lo_micro * den:
                raise AuditFailure("ln lower bound failed")
        tail_n = 2 * zp_n * zd2
        tail_d = 161 * zp_d * (zd2 - zn2)
        g_t = math.gcd(tail_n, tail_d)
        tail_n //= g_t
        tail_d //= g_t
        up_n = num * tail_d + tail_n * den
        up_d = den * tail_d
        if up_n * 1000000 > hi_micro * up_d:
            raise AuditFailure("ln upper bound failed")

    verify_ln_bounds(2, 693147, 693148)
    verify_ln_bounds(3, None, 1098613)
    verify_ln_bounds(5, None, 1609438)
    verify_ln_bounds(6, None, 1791760)

    yu_num = (43492512 ** 8) * 15588458 * 1791760 * (693148 ** 2) * 1098613 * 1609438
    yu_den = 10 ** (6 * 14)
    return (yu_num + yu_den - 1) // yu_den


def advance_two_state_crt(primes_after_5):
    u_cnt = 1
    v_cnt = 0
    history = []
    for idx, p in enumerate(primes_after_5, start=3):
        f_choices = p - idx - 3
        if f_choices < 0:
            raise AuditFailure("negative CRT slot count")
        u_next = f_choices * u_cnt
        v_next = u_cnt + f_choices * v_cnt
        u_cnt, v_cnt = u_next, v_next
        history.append((p, u_cnt, v_cnt, u_cnt + v_cnt))
    return history


def verify_four_and_five_point_arithmetic():
    margin_num = 550 - 400 - 11
    margin_den = 550
    if margin_num != 139 or margin_num * 6 <= margin_den:
        raise AuditFailure("four-point C=6 leading margin <= 1/6")

    for v in range(60):
        if (v % 6) > min(v, 5):
            raise AuditFailure("power remainder bound violated")

    for p in sieve_primes_up_to(97):
        for jp in range(p):
            delay = jp - 3 if jp > 3 else 0
            if not (p > delay):
                raise AuditFailure("four-point board vote ineligible")

    if 3 * (1 << 24) >= (1 << 30):
        raise AuditFailure("Target A Sec 4 Yu coefficient bound invalid")

    max_d = (2 ** 5) * (3 ** 5)
    if max_d != 7776 or 7777 * 7777 >= (1 << 26):
        raise AuditFailure("Target A Sec 5 five-point delay bound invalid")
    if 6 + (1 << 67) * 56 >= (1 << 75):
        raise AuditFailure("Target A Sec 5 v_0=2^75 inequality failed")
    return margin_num, margin_den


# END PRODUCTION FUNCTIONS — AUDIT DRIVERS BELOW


def run_core_audit(smoke_mode=False):
    check(exact_det_bareiss([[0, 1, 0], [1, 0, 0], [0, 0, 1]]) == -1, "swap det orientation failed")
    check(bound_vp_shifted_center(10, H_A111, 128, 2) == 7, "mod-12 vs mod-6 branch check failed")
    for x in range(-7, 16):
        f1, f2, f3, f4 = eval_a111_factors(x)
        check(f1 * f2 * f3 * f4 == (x ** 12) + 64, "A111 4-factor product mismatch")
        if x >= 1:
            check(((x ** 12) + 64) % 3 != 0, "3 divided X^12+64")
            check(vp_int((x ** 12) + 64, 2) <= 6, "v_2(X^12+64) > 6")
        if x >= 4:
            for fv in (f1, f2, f3, f4):
                check(2 * fv >= x * x, "F_i(X) < X^2/2 for X >= 4")

    all_p_1910 = sieve_primes_up_to(1910)
    primes141 = tuple(p for p in all_p_1910 if p % 4 == 1)
    check(len(primes141) == 141 and primes141[0] == 5 and primes141[-1] == 1901, "141 primes mismatch")

    g, orbit, b_exp, c_exp = build_orbit_mod_l()
    check(g == 7113107 and len(orbit) == 11 and b_exp == 8 and c_exp == 6, "s=120 orbit mismatch")

    if smoke_mode:
        cnt_sup, max_sup = compute_a111_max_supports(primes141[:25], limit_i=12)
        check(
            cnt_sup == 116 and max_sup == (10, 10, 4, 5),
            f"smoke A111 support mismatch: {cnt_sup}, {max_sup}",
        )
    else:
        cnt_sup, max_sup = compute_a111_max_supports(primes141, limit_i=120)
        check(cnt_sup == 115200, f"A111 compat pairs {cnt_sup} != 115200")
        check(max_sup == (44, 44, 20, 20), f"A111 max supports {max_sup} != (44,44,20,20)")

    if smoke_mode:
        hist_a = bootstrap_a111_height(primes141, 1181, 2)
        check(
            hist_a == [(2363, 1953, 980), (1961, 1944, 976)],
            f"smoke A111 bootstrap mismatch: {hist_a}",
        )
    else:
        hist_a = bootstrap_a111_height(primes141, 1 << 71, 5)
        check(
            hist_a == [
                (4722366482869645213697, 10235, 5121),
                (10243, 2355, 1181),
                (2363, 1953, 980),
                (1961, 1944, 976),
                (1953, 1944, 976),
            ],
            f"full A111 bootstrap mismatch: {hist_a}",
        )

    if smoke_mode:
        rcnt, rchk, rexc = scan_a111_roots(360, primes141)
        check(
            rcnt == 13077 and rchk == 6514818289 and rexc == (1,),
            f"smoke A111 roots mismatch: {rcnt}, {rchk}, {rexc}",
        )
    else:
        rcnt, rchk, rexc = scan_a111_roots(977, primes141)
        check(rcnt == 257896, f"A111 root count {rcnt} != 257896")
        check(rchk == 128860106652, f"A111 root checksum {rchk} != 128860106652")
        check(rexc == (1,), f"A111 root exceptions {rexc} != (1,)")
    check(42 < 2 * 3 * 5 * 7 and 43 < (3 + 1) ** 4, "n=1 exception check failed")

    if smoke_mode:
        c_d, v4_d, v3_d, u_d, sup_d, dp_d = scan_short_board_s120(H_D595, D_RES, limit_i=20)
        check(
            (c_d, v4_d, v3_d, u_d, len(sup_d), len(dp_d)) == (402, 39, 363, 0, 16, 40),
            f"smoke D595 board mismatch: {(c_d, v4_d, v3_d, u_d, len(sup_d), len(dp_d))}",
        )
        vp_2 = bound_vp_shifted_center(77, H_D595, 32, 2)
        vp_2_non12 = bound_vp_shifted_center(77, H_D595, 64, 2)
        vp_4d = bound_vp_shifted_center(77, H_D595, -7, 11)
        check(
            (vp_2, vp_2_non12, vp_4d) == (28, 6, 12),
            f"smoke valuation bound mismatch: {(vp_2, vp_2_non12, vp_4d)}",
        )
        hist_d = bootstrap_short_supports(H_D595, sup_d, 77, 2)
        check(hist_d == [(137, 12), (111, 10)], f"smoke D595 bootstrap mismatch: {hist_d}")
    else:
        c1, v4_1, v3_1, u1, sup1, dp1 = scan_short_board_s120(H_D595, D_RES, limit_i=120)
        check((c1, v4_1, v3_1, u1, len(sup1), len(dp1)) == (86400, 8064, 78336, 0, 16, 40), "D595 s120")
        c2, v4_2, v3_2, u2, sup2, dp2 = scan_short_board_s120(H_D11311, D_RES, limit_i=120)
        check((c2, v4_2, v3_2, u2, len(sup2), len(dp2)) == (86400, 15360, 71040, 0, 16, 38), "D11311 s120")
        c3, v4_3, v3_3, u3, sup3, dp3 = scan_short_board_s120(H_A777, A_RES, limit_i=120)
        check((c3, v4_3, v3_3, u3, len(sup3), len(dp3)) == (115200, 11904, 96928, 6368, 25, 61), "A777 s120")

        h_d595 = bootstrap_short_supports(H_D595, sup1, 1 << 64, 4)
        h_d11311 = bootstrap_short_supports(H_D11311, sup2, 1 << 72, 4)
        h_a777 = bootstrap_short_supports(H_A777, sup3, 1 << 100, 4)
        check(h_d595[-1] == (111, 10), f"D595 fixed point mismatch: {h_d595}")
        check(h_d11311[-1] == (115, 10), f"D11311 fixed point mismatch: {h_d11311}")
        check(h_a777[-1] == (113, 10), f"A777 orig fixed point mismatch: {h_a777}")

    sm_cnt, sm_hits = scan_smooth3_low_segment(1024)
    check(sm_cnt == 86 and sm_hits == (0, 0, 0), f"low smooth3 mismatch: {sm_cnt}, {sm_hits}")

    primes5000 = sieve_primes_up_to(5000)
    if smoke_mode:
        sv4, sv3, sun, ujs, udp, mp, c5, c7 = scan_a777_s840_subdivision(primes5000, parent_limit=22)
        check(
            (sv4, sv3, sun, len(ujs), len(udp), mp, c5, c7) == (2036, 13799, 629, 62, 121, 3361, 0, 10),
            f"smoke s840 mismatch: {(sv4, sv3, sun, len(ujs), len(udp), mp, c5, c7)}",
        )
        c5_r, c5_f = scan_cyclotomic_roots(5, 80)
        c7_r, c7_f = scan_cyclotomic_roots(7, 80)
        check(
            (c5_r, c5_f, c7_r, c7_f) == (9, 0, 1, 0),
            f"smoke cyc mismatch: {(c5_r, c5_f, c7_r, c7_f)}",
        )
    else:
        sv4, sv3, sun, ujs, udp, mp, c5, c7 = scan_a777_s840_subdivision(primes5000, parent_limit=120)
        check(
            (sv4, sv3, sun, len(ujs), len(udp), mp, c5, c7, sun - c5 - c7)
            == (258856, 1841104, 84264, 74, 130, 3361, 0, 1728, 82536),
            "full s=840 subdivision counts mismatch",
        )
        h_s840 = bootstrap_short_supports(H_A777, ujs, 1 << 100, 4)
        check(h_s840[-1][1] == 10 and h_s840[-1][0] <= 114, f"s840 74-support bootstrap: {h_s840}")

        p_le19 = (2, 3, 5, 7, 11, 13, 17, 19)
        b_cyc = 1 << 100
        for _ in range(4):
            s0 = sum((p ** bound_vp_shifted_center(b_cyc, H_A777, 30, p)).bit_length() for p in p_le19)
            b_cyc = (7 * (s0 + 2) + 3) // 4
        check(b_cyc <= 429, f"cyclotomic d=30 bootstrap {b_cyc} > 429")
        c5_r, c5_f = scan_cyclotomic_roots(5, 429)
        c7_r, c7_f = scan_cyclotomic_roots(7, 429)
        check((c5_r, c5_f, c7_r, c7_f) == (887, 0, 65, 0), f"cyc roots mismatch: {c5_r},{c7_r}")

    p_x12_64 = (64, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1)
    f_64 = poly_mul_int(
        poly_mul_int((2, -2, 1), (2, 2, 1)),
        poly_mul_int((4, -4, 2, -2, 1), (4, 4, 2, 2, 1)),
    )
    check(f_64 == p_x12_64, "Capelli x^12+64 4-factor identity failed")
    p_x12_27 = (27, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1)
    f_27 = poly_mul_int((3, 0, 0, 0, 1), poly_mul_int((3, 0, -3, 0, 1), (3, 0, 3, 0, 1)))
    check(f_27 == p_x12_27, "Capelli x^12+27 3-factor identity failed")
    p_x12_36c = (46656, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1)
    f_36c = poly_mul_int(
        (36, 0, 0, 0, 1),
        poly_mul_int((36, -36, 18, -6, 1), (36, 36, 18, 6, 1)),
    )
    check(f_36c == p_x12_36c, "Capelli x^12+36^3 3-factor identity failed")

    check(capelli_min_shift(H_A111, 64, 12) == 1920, "A111 Capelli shift != 1920")
    check(
        (
            capelli_min_shift(H_A777, 27, 6),
            capelli_min_shift(H_A777, 64, 12),
            capelli_min_shift(H_A777, 46656, 12),
        )
        == (810, 341718750, 468750),
        "A777 Capelli 3-family shifts mismatch",
    )
    check(
        (
            capelli_min_shift(H_D595, 27, 6),
            capelli_min_shift(H_D595, 64, 12),
            capelli_min_shift(H_D595, 46656, 12),
        )
        == (100000, 125971200000, 172800000),
        "D595 Capelli 3-family shifts mismatch",
    )
    check(
        (
            capelli_min_shift(H_D11311, 27, 6),
            capelli_min_shift(H_D11311, 64, 12),
            capelli_min_shift(H_D11311, 46656, 12),
        )
        == (100000, 42187500000, 30754687500000),
        "D11311 Capelli 3-family shifts mismatch",
    )
    for d_neg in range(-29, 0):
        check(abs(d_neg) % 30 != 0 and abs(d_neg) % 100 != 0, "negative shift divisibility impossible")

    c_yu = yu_rank3_upper_const()
    check(c_yu == 303787474701063, f"Yu constant {c_yu} != 303787474701063")
    a_mod4 = 80058655267055
    a_mod12 = 40026383387235
    check((1 << 101) > 7 + c_yu * a_mod4 * (100 + 3) and (1 << 100) <= 7 + c_yu * a_mod4 * (99 + 3), "J=100")
    check((1 << 100) > 7 + c_yu * a_mod12 * (99 + 5) and (1 << 99) <= 7 + c_yu * a_mod12 * (98 + 5), "J=99")

    crt_hist = advance_two_state_crt((7, 11, 13, 17, 19, 23, 29, 31))
    check(crt_hist[-3] == (23, 17280, 30576, 47856), "CRT p=23 mismatch")
    check(crt_hist[-2] == (29, 293760, 537072, 830832), "CRT p=29 mismatch")
    check(crt_hist[-1] == (31, 5287680, 9961056, 15248736), "CRT p=31 mismatch")

    m_num, m_den = verify_four_and_five_point_arithmetic()
    check((m_num, m_den) == (139, 550), "four-point margin fraction mismatch")


# Split prefix + orig_tail so full-file src.count(old) == 1 holds strictly
MUTATION_SPECS = (
    ("vp_int_step", "vp_acc ", "+= 1", "+= 2"),
    ("eval_a111_f1", "f1 = (x - 1) * ", "(x - 1) + 1", "(x - 1) + 2"),
    ("eval_a111_f4", "f4 = (x2 + x) * (x2 + x) + ", "(x + 2) * (x + 2)", "(x + 1) * (x + 1)"),
    ("sieve_start", "start = ", "i * i", "i * i + i"),
    ("orbit_pow", "g = pow(2, ", "1440, L_MOD)", "720, L_MOD)"),
    ("orbit_g5", "g5 = pow(5, ", "1440, L_MOD)", "720, L_MOD)"),
    ("sup_g2_ord", "g2 = pow((3 * pow(inv2_p, b_exp, p)) % p, ", "120, p)", "30, p)"),
    ("sup_bit", "f_bit = 1 << ", "(8 * f_idx)", "(4 * f_idx)"),
    ("egcd_step", "s0, s1 = s1, ", "s0 - q * s1", "s0 + q * s1"),
    ("egcd_check", "if r0 ", "!= 1:", "!= 2:"),
    ("kern_first", "first[piv] = ", "idx_mod", "idx_mod * 2"),
    ("kern_off", "row[piv] = ", "(-reduced_t[j] * inv_piv) % idx_mod", "(reduced_t[j] * inv_piv) % idx_mod"),
    ("det_sign", "det_sign = ", "-det_sign", "det_sign"),
    ("det_update", "mat[r][c] = (mat[r][c] * piv ", "- mat[r][p] * mat[p][c]) // prev", "+ mat[r][p] * mat[p][c]) // prev"),
    ("gram_dot", "g_dot += ", "a_el * b_el", "a_el + b_el"),
    ("lll_lovasz", "rhs_n = (", "99 * m_den * m_den - 100 * m_num * m_num) * b_norm[k - 1][0]", "1 * m_den * m_den - 100 * m_num * m_num) * b_norm[k - 1][0]"),
    ("lll_reduce", "b_mat[k][c] ", "-= q * b_mat[j][c]", "+= q * b_mat[j][c]"),
    ("cert_det", "if det_val ", "!= expected_det:", "== expected_det:"),
    ("cert_minor", "if dm <= ", "r_sq * prev_minor:", "prev_minor:"),
    ("boot_a111_r", "r_a111 = ", "2 * b_cur + 1", "b_cur + 1"),
    ("boot_a111_b", "b_a111_next = ", "(top_sum + 8) // 2", "(top_sum + 2) // 2"),
    ("strip_ret", "    return ", "val", "1"),
    ("roots_step", "w_root <<= ", "330", "110"),
    ("roots_g3inv", "g3_inv = pow(g3, ", "659, L_MOD)", "329, L_MOD)"),
    ("mask39_skip", "if j_col ", "!= 29:", "!= 19:"),
    ("short_b4", "b4_s |= ", "b3_s & vm", "b2_s & vm"),
    ("short_h30", "h30_s120 = ", "(h_val // 30) % L_MOD", "(h_val // 10) % L_MOD"),
    ("vp_shift_r", "r_shift_box = ", "12 * b_box + 60", "2 * b_box + 1"),
    ("vp_shift_mod12", "if p in (2, 3, 5) and (h_ord - v_ord) % ", "12 != 0:", "6 != 0:"),
    ("boot_short_div", "b_short_next = ", "(max_v + 11) // 12", "(max_v + 11) // 6"),
    ("smooth3_mul5", "p235 *= ", "5", "7"),
    ("s840_u7", "u7 = (1 + ", "2 * u840) % 7 == 0", "u840) % 7 == 0"),
    ("poly_mul_add", "res[i + j] ", "+= ca * cb", "-= ca * cb"),
    ("poly_div_sub", "rem[sh + j] ", "-= coeff * den[j]", "+= coeff * den[j]"),
    ("cyc_ustart", "u_start = ", "(ell - 1) // 2", "0"),
    ("capelli_rem", "cap_rem = ", "p_exp % mod_exp", "(p_exp + 1) % mod_exp"),
    ("yu_pnum", "yu_num = (43492512 ** 8) * 15588458 * 1791760 * (693148 ** 2) * 1098613 * ", "1609438", "1500000"),
    ("crt_unext", "u_next = ", "f_choices * u_cnt", "(f_choices + 1) * u_cnt"),
    ("fourpt_margin", "margin_num = ", "550 - 400 - 11", "550 - 400 - 60"),
    ("fivept_maxd", "max_d = ", "(2 ** 5) * (3 ** 5)", "(2 ** 6) * (3 ** 5)"),
)


def run_mutation_suite():
    src = pathlib.Path(__file__).read_text(encoding="utf-8")
    boundary = src.find("# END PRODUCTION FUNCTIONS")
    check(boundary > 0, "missing production boundary marker")
    prod_src = src[:boundary]
    check(len(MUTATION_SPECS) >= 30, "fewer than 30 mutations configured")
    killed = 0
    for name, prefix, orig_tail, mut_tail in MUTATION_SPECS:
        old = prefix + orig_tail
        new = prefix + mut_tail
        check(old != new, f"noop mutation {name}")
        check(src.count(old) == 1, f"mutation anchor not unique in full file: {name}")
        check(prod_src.count(old) == 1, f"mutation anchor outside production core: {name}")
        mutated = src.replace(old, new, 1)
        ns = {"__name__": "__mut__", "__file__": __file__}
        exec(compile(mutated, f"<mutation:{name}>", "exec"), ns)
        caught = False
        try:
            ns["run_core_audit"](smoke_mode=True)
        except Exception as exc:
            if type(exc).__name__ == "AuditFailure":
                caught = True
            else:
                raise AuditFailure(
                    f"mutation {name} raised non-semantic {type(exc).__name__}: {exc}"
                ) from exc
        if not caught:
            raise AuditFailure(f"mutation {name} survived")
        killed += 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    run_core_audit(smoke_mode=False)
    killed = run_mutation_suite()
    print("e889_3br_aud independent audit VERIFICATION: PASS")
    print("A111_ORBIT_SUPPORTS: compat=115200 max=(44, 44, 20, 20) bootstrap=5121->1181->980->976")
    print("A111_LOW_ROOTS_977: total=257896 checksum=128860106652 exceptions=(1,)")
    print("D_BRANCHES_CLOSED: D595=86400(8064+78336)->B=10 D11311=86400(15360+71040)->B=10 smooth3_1024=86/0")
    print("A777_S840_CYC: v4=258856 v3=1841104(74js/130dp/3361)->B=10 cyc=(887,65) rem=82536")
    print("CAPELLI_YU_4PT: C_yu=303787474701063 J=(100,99) CRT31=15248736 margin_C6=139/550")
    print(f"MUTATION_SCORE: {killed}/{len(MUTATION_SPECS)} semantic AuditFailure kills")


if __name__ == "__main__":
    main()
