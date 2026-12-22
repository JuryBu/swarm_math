#!/usr/bin/env python3
"""clean-room independent cleanroom INDEPENDENT VERIFIER for s16_lovasz_aud (s16_dps6 + lov_paley).

Compatible with native Windows Python 3.9.13 (-B -S and -B -S -O):
- Pure Python standard library only, zero floating-point / complex types,
  zero assert statements, zero Python 3.10+ syntax/APIs, pure UTF-8 LF,
  <= 240 UTF-8 bytes per line.
- Independently verifies Target A (s16_dps6: Theorem A inner-channel equality,
  integer ceiling budget, 20/86/312 sharpness realizations, 47-term synthetic
  negative controls, 10,816 coordinate-rectangle scans, Theorem B DPS48 6-term
  irreducibility via Khatri-Rao + 5-bit 3+3 projective circuits + 32 Koszul
  3-slice rank-12 certificates, and AT47/DPS48 Jacobian + 1st-order mod-p^2 lift)
  and Target B (lovasz_paley: Paley port truncation X_q, SL_2/Frobenius equivariance,
  triangle fiber recovery, Aut(X_q)=PSigmaL_2(q), sharply 2-transitive involution
  non-Cayley proof, prime 2-rotation explicit Hamilton cycles up to p=257,
  6 cubic non-Cayley PSL_2(11/13/17) coset graphs with walks16/1-WL/involutions/
  explicit Hamilton cycles, and D_{2m} non-abelian covering tree-switching).
- Runs 30 unique-anchor destructive source-code mutations directly on core
  production mathematical kernels (catching only dedicated AuditCheckError).
"""

import base64
import hashlib
import itertools
from pathlib import Path
import sys
import zlib


class AuditCheckError(Exception):
    """Dedicated semantic verification failure exception."""


def require(cond, msg):
    if not cond:
        raise AuditCheckError(msg)


# Embedded primary datasets (verified upstream against 4,096 defining equations):
DPS48_ZLIB_B64 = (
    "eNp1VMG2hSAIZOEx8rjg/7/2CQOIdp9FWCIMA0YiQqKPNVQxs7jonLktmUWIIGKyd2KuN+lNmN8O"
    "qr1q92WWKjVSs2jbt9mLBhZOnZaxq6Kn9UWvZpfqwLe1RkdsyOZDJeOQLusDC5FtjWWgYCuhb4A1"
    "MgKBgeSTTiYznRAGYrVWvFk3l8taEp7rwEV4OeqlEvUAHngUCXwkFZ/lfxcsCN/Pg4HT++b7wp+I"
    "56fCp/vYGTWt7jwhrj2drRAOfGx62crMdaHq/B6GWgo5V8Wtt8YwyuE7tRcw8xf3RUQff8RuTJG0"
    "9iRh6cTg2DI27TRoQ8FxlpJu7A0tjs6YxXn2tuZzH1ofJ0fcmE5sZMnZoZJN405Ijpydi92A+Bx/"
    "Dx9Z3Ht4o8UPpu7H4fL2kN/7/aiczRR44hhWrEVnfvl+9BhlPasfumuQv6SrDd1Qznp/aHCqrYZX"
    "fcMQqg/m0dnnbW6znF9noq3DOGz0fjoegwf3dUFf/UQ30cvqfd51P89SOnkPai57uEWAF/aPH4vD"
    "dk5gRA462mx2z1kBbuvluyOjXAa+zMUArseGXlNXpmarWJHU8/xHQPfwalY5KOT0ii+0oQAYY0Ct"
    "wte9QzmIGta6Ii4CWs1Y6zhGzWf0oZT0qEzErLX7/Cw09iK5KdNOPOWvSw4c6nuFSMKry83lsr4a"
    "IvxGjF/oSzcWNjBvthm9oG9/taVNWQ=="
)

AT47_ZLIB_B64 = (
    "eNoNzq1OBDEUBeDT2w5coGzKj1h5g0L2EUYsZOSIDYxEDIGgEAsGM2LEEEzFbjJZDIo04QWQfYQV"
    "CBz7KFSe5OScz6DFHDMoKKWKO02ebkiu/e4tHAfulOY17zMLIjg16byCGTCCH2JisHVH0XfDvS1n"
    "ckYYLUqHUQ/HoGnPK6jAhVkdKrxr0gEXEP2kC0Bf+vy0GAEvXr5TU9aZYaShdbXhIECNPDRBCWzB"
    "mGxzRJAru2RUPnpaEk5AjhShUAanyF41zVUol12/NlrjNv1PahN90Fc8EC1dC/qk59DJ299L+wiD"
    "V+nzP9DtOVlE0E5W9CaJqc0/BFw4Hg=="
)

PSL2_CUBIC_SPECS = (
    (
        11,
        330,
        (104, 290, 314),
        660,
        1461663,
        0,
        "1e055ee032fd1cc27c1ef3761d9414556f149f4bc2b9c6e1fad3a863a8a51dcc"
        "d2b9f9c6dc9849769f",
    ),
    (
        13,
        546,
        (383, 425, 513),
        1092,
        1145663,
        0,
        "f2be6df1cfa4208e438d6288082ceeb9ef4d95decaf5f15c16329b89b41590e6"
        "2d34a083519039177c645d05e4b3d1e1ba974a7ee89336470ff99177eed55d0b"
        "ff4dad87",
    ),
    (
        13,
        546,
        (52, 205, 339),
        1092,
        1150015,
        0,
        "86384294b225b3b1b7f1818fec99edcbd171d273f8118ffa1f590f404c82557e"
        "692585320d72742cde7bc88da839f64569ebc5d3c7203729472a8bb74b723740"
        "1c8c12bf",
    ),
    (
        13,
        546,
        (62, 355, 369),
        1092,
        1155391,
        0,
        "2513d6eb3c3da98114911e6c93540e53d6cffefc51bfcfbea0878ec6af62e489"
        "d8951341f4646b51661c682315fb086d4a533d621170c9909396ca760bc2df18"
        "1d4ff71f",
    ),
    (
        17,
        1224,
        (957, 993, 1163),
        2448,
        1265715,
        0,
        "c37c083519f3e4d497d1492343a897be99d4758ec14cc6d1e69263c72d39e5be"
        "01402af0ed88dc5a94e2c44d4b53a40c64583b71fdc60beeeb84d6905963dec6"
        "bcf714d48ef1b90797cc22eb313ff023687b930fc7e9a0915827dc8fad0eaec5"
        "854d2aba054855237883ad510748d47f7625f90322ce2e451717240e932b0e17"
        "5f47fba32dec1bd984a63d63c79ebd513149c9b9fc27e9ada4",
    ),
    (
        17,
        1224,
        (155, 299, 458),
        2448,
        2344961,
        1,
        "76e7493f945e1a6b876fd0831360566981c1c2598aba7fb5e770d7961af6b583"
        "3f79be4e596fe9702f5c1ec27c60d6f61896a7bca7d7a6404f65bd52eeb3f7bf"
        "72a525fa76839a9035209041797d075d201e36b629be5da9f678e4ec2804dad3"
        "6768e140253b009e3aa70674662a4e692aea7c8c6bc95d65c17b40729e3873f9"
        "c2760f7d7f730a5f42ca9829fc9eca54eb694034271af567a0",
    ),
)


# === CORE MATHEMATICAL PRODUCTION KERNELS ===


def popcount_int(x):
    return bin(x).count("1")


def ceil_div_int(num, den):
    return (num + den - 1) // den


def mat_rank_mod(rows, ncols, p):
    mat = [[v % p for v in row] for row in rows]
    nrows = len(mat)
    r_idx = 0
    for col in range(ncols):
        piv = -1
        for r in range(r_idx, nrows):
            if mat[r][col] != 0:
                piv = r
                break
        if piv == -1:
            continue
        if piv != r_idx:
            mat[r_idx], mat[piv] = mat[piv], mat[r_idx]
        inv_p = pow(mat[r_idx][col], p - 2, p)
        for r in range(r_idx + 1, nrows):
            val = mat[r][col]
            if val != 0:
                fac = (val * inv_p) % p
                for c in range(col, ncols):
                    mat[r][c] = (mat[r][c] - fac * mat[r_idx][c]) % p
        r_idx += 1
        if r_idx == nrows:
            break
    return r_idx


def mat_mul_flat(n, lhs, rhs, p):
    out = [0] * (n * n)
    for i in range(n):
        row_off = i * n
        for k in range(n):
            lv = lhs[row_off + k]
            if lv != 0:
                k_off = k * n
                for j in range(n):
                    out[row_off + j] = (out[row_off + j] + lv * rhs[k_off + j]) % p
    return out


def transpose_flat(n, mat):
    out = [0] * (n * n)
    for i in range(n):
        for j in range(n):
            out[j * n + i] = mat[i * n + j]
    return out


def decode_and_check_schemes():
    raw_dps = zlib.decompress(base64.b64decode(DPS48_ZLIB_B64))
    require(len(raw_dps) == 3 * 48 * 16, "DPS48 payload byte length mismatch")
    dps = []
    pos = 0
    for _slot in range(3):
        terms = []
        for _t in range(48):
            terms.append([raw_dps[pos + r] - 8 for r in range(16)])
            pos += 16
        dps.append(terms)

    raw_at = zlib.decompress(base64.b64decode(AT47_ZLIB_B64))
    require(len(raw_at) == 3 * 47 * 2, "AT47 payload byte length mismatch")
    at47 = []
    pos = 0
    for _slot in range(3):
        terms = []
        for _t in range(47):
            mask = raw_at[pos] | (raw_at[pos + 1] << 8)
            pos += 2
            terms.append([(mask >> r) & 1 for r in range(16)])
        at47.append(terms)

    # Strassen 2x2 in trace coords tr(A B C): C_out^T = A * B
    # Index 2*i + j on 2x2:
    s2_a = [
        [1, 0, 0, 1],
        [0, 0, 1, 1],
        [1, 0, 0, 0],
        [0, 0, 0, 1],
        [1, 1, 0, 0],
        [-1, 0, 1, 0],
        [0, 1, 0, -1],
    ]
    s2_b = [
        [1, 0, 0, 1],
        [1, 0, 0, 0],
        [0, 1, 0, -1],
        [-1, 0, 1, 0],
        [0, 0, 0, 1],
        [1, 1, 0, 0],
        [0, 0, 1, 1],
    ]
    # Standard Strassen C_out, then transpose 2x2 (swap idx 1 and 2) for tr(A B C):
    s2_cout = [
        [1, 0, 0, 1],
        [0, 0, 1, -1],
        [0, 1, 0, 1],
        [1, 0, 1, 0],
        [-1, 1, 0, 0],
        [0, 0, 0, 1],
        [1, 0, 0, 0],
    ]
    s2_c = [[v[0], v[2], v[1], v[3]] for v in s2_cout]

    str49 = [[], [], []]
    for t1 in range(7):
        for t2 in range(7):
            for slot_idx, src in ((0, s2_a), (1, s2_b), (2, s2_c)):
                u, v = src[t1], src[t2]
                vec = [0] * 16
                for i1 in range(2):
                    for j1 in range(2):
                        for i2 in range(2):
                            for j2 in range(2):
                                row = 2 * i1 + i2
                                col = 2 * j1 + j2
                                vec[4 * row + col] = u[2 * i1 + j1] * v[2 * i2 + j2]
                str49[slot_idx].append(vec)

    # Upstream defining algebraic check over all 4,096 entries tr(E_a E_b E_c):
    for a in range(16):
        ia, ja = divmod(a, 4)
        for b in range(16):
            ib, jb = divmod(b, 4)
            for c in range(16):
                ic, jc = divmod(c, 4)
                tgt = 1 if (ja == ib and jb == ic and jc == ia) else 0
                v_dps = sum(
                    dps[0][t][a] * dps[1][t][b] * dps[2][t][c] for t in range(48)
                )
                require(v_dps == 512 * tgt, "DPS48 upstream 4096-entry identity fail")
                v_at = sum(
                    at47[0][t][a] * at47[1][t][b] * at47[2][t][c] for t in range(47)
                )
                require((v_at & 1) == tgt, "AT47 upstream 4096-entry identity fail")
                v_st = sum(
                    str49[0][t][a] * str49[1][t][b] * str49[2][t][c]
                    for t in range(49)
                )
                require(v_st == tgt, "Strassen^2 upstream 4096-entry identity fail")
    return dps, at47, str49


def two_sided_cut_stats(n, e_mats, f_mats, a_terms, b_terms, c_terms, p):
    e_dim = len(e_mats)
    f_dim = len(f_mats)
    require(mat_rank_mod(e_mats, n * n, p) == e_dim, "E basis not independent")
    require(mat_rank_mod(f_mats, n * n, p) == f_dim, "F basis not independent")

    surv_idx = []
    b_proj_cols = []
    c_proj_cols = []
    for t in range(len(a_terms)):
        bp = [
            sum(b_terms[t][u] * e_mats[a][u] for u in range(n * n)) % p
            for a in range(e_dim)
        ]
        if all(x == 0 for x in bp):
            continue
        cp = [
            sum(c_terms[t][u] * f_mats[b][u] for u in range(n * n)) % p
            for b in range(f_dim)
        ]
        if all(x == 0 for x in cp):
            continue
        surv_idx.append(t)
        b_proj_cols.append(bp)
        c_proj_cols.append(cp)

    k = len(surv_idx)
    isolated = (
        mat_rank_mod(b_proj_cols, e_dim, p) == k
        and mat_rank_mod(c_proj_cols, f_dim, p) == k
    )

    # Compute W = sum_{C in F} im(C), K_0 = cap_{B in E} ker(B), D = W cap K_0:
    w_vecs = []
    for c_mat in f_mats:
        for col in range(n):
            w_vecs.append([c_mat[row * n + col] % p for row in range(n)])
    w_dim = mat_rank_mod(w_vecs, n, p)

    k_eqs = []
    for b_mat in e_mats:
        for row in range(n):
            k_eqs.append([b_mat[row * n + col] % p for col in range(n)])
    rank_keq = mat_rank_mod(k_eqs, n, p)
    k0_dim = n - rank_keq

    # Nullspace basis of k_eqs (exact kernel K_0) to intersect with W:
    # Since dim(W cap K_0) = dim(W) - rank(k_eqs restricted to W):
    # More directly: v in W is in K_0 iff B v = 0 for all B in E!
    # Therefore dim(W) - dim(W cap K_0) == rank of [B_a * w_vec] over all B_a, w_vec!
    bw_vecs = []
    for wv in w_vecs:
        col_vec = []
        for b_mat in e_mats:
            for row in range(n):
                s = sum(b_mat[row * n + col] * wv[col] for col in range(n)) % p
                col_vec.append(s)
        bw_vecs.append(col_vec)
    rank_b_on_w = mat_rank_mod(bw_vecs, e_dim * n, p) if e_dim > 0 else 0
    d_dim = w_dim - rank_b_on_w

    # Block matrix [B_a C_b] rank (rows: e_dim * n, cols: f_dim * n):
    block_rows = [[0] * (f_dim * n) for _ in range(e_dim * n)]
    for a_i, b_mat in enumerate(e_mats):
        for b_i, c_mat in enumerate(f_mats):
            prod = mat_mul_flat(n, b_mat, c_mat, p)
            for r in range(n):
                for c in range(n):
                    block_rows[a_i * n + r][b_i * n + c] = prod[r * n + c]
    block_rank = mat_rank_mod(block_rows, f_dim * n, p) if (e_dim and f_dim) else 0

    r_sum = 0
    for t in surv_idx:
        a_rows = [a_terms[t][r * n : (r + 1) * n] for r in range(n)]
        r_sum += mat_rank_mod(a_rows, n, p)

    budget = ceil_div_int(e_dim - k, n) + r_sum + ceil_div_int(f_dim - k, n)
    return {
        "k": k,
        "isolated": isolated,
        "R": r_sum,
        "w": w_dim,
        "k0": k0_dim,
        "dim_D": d_dim,
        "block_rank": block_rank,
        "budget": budget,
    }


def enumerate_sharp_tuples(n):
    out = []

    def rec_ranks(rem_sum, cur):
        k = len(cur)
        r_sum = sum(cur)
        for e_dim in range(k, n * n + 1):
            ce = ceil_div_int(e_dim - k, n)
            if ce + r_sum > n:
                continue
            for f_dim in range(k, n * n + 1):
                cf = ceil_div_int(f_dim - k, n)
                if ce + r_sum + cf <= n:
                    out.append((e_dim, f_dim, tuple(cur)))
        for nxt in range(1, rem_sum + 1):
            cur.append(nxt)
            rec_ranks(rem_sum - nxt, cur)
            cur.pop()

    rec_ranks(n, [])
    return out


def build_sharp_realization(n, e_dim, f_dim, r_tuple, p):
    k = len(r_tuple)
    v_dark = ceil_div_int(f_dim - k, n)
    r_sum = sum(r_tuple)
    u_null = n - r_sum - v_dark
    require(u_null >= ceil_div_int(e_dim - k, n), "Invalid sharp tuple budget")

    # Partition intermediate indices 0..n-1 into k channels, dark zone, null zone:
    chan_offsets = []
    cur = 0
    for r_i in r_tuple:
        chan_offsets.append((cur, cur + r_i))
        cur += r_i
    dark_start, dark_end = cur, cur + v_dark
    null_start, null_end = dark_end, n

    e_mats = []
    f_mats = []
    a_terms = []
    b_terms = []
    c_terms = []

    # Active k channels: B_i reads channel i into rows 0..r_i-1; C_i writes channel i
    # from cols 0..r_i-1 so B_i * C_i = diag(1..1, 0..0) = A_i^T of rank r_i.
    for i, r_i in enumerate(r_tuple):
        cs, _ce = chan_offsets[i]
        b_mat = [0] * (n * n)
        c_mat = [0] * (n * n)
        a_mat = [0] * (n * n)
        b_form = [0] * (n * n)
        c_form = [0] * (n * n)
        b_form[cs] = 1
        c_form[cs * n] = 1
        for u in range(r_i):
            b_mat[u * n + (cs + u)] = 1
            c_mat[(cs + u) * n + u] = 1
            a_mat[u * n + u] = 1
        e_mats.append(b_mat)
        f_mats.append(c_mat)
        a_terms.append(transpose_flat(n, a_mat))
        b_terms.append(b_form)
        c_terms.append(c_form)

    # Extra e_dim - k matrices in E reading ONLY from null_start..null_end-1:
    extra_e = 0
    for col in range(null_start, null_end):
        for row in range(n):
            if extra_e < e_dim - k:
                m = [0] * (n * n)
                m[row * n + col] = 1
                e_mats.append(m)
                extra_e += 1
    require(extra_e == e_dim - k, "Failed to place extra E matrices")

    # Extra f_dim - k matrices in F writing ONLY into dark_start..dark_end-1:
    extra_f = 0
    for row in range(dark_start, dark_end):
        for col in range(n):
            if extra_f < f_dim - k:
                m = [0] * (n * n)
                m[row * n + col] = 1
                f_mats.append(m)
                extra_f += 1
    require(extra_f == f_dim - k, "Failed to place extra F matrices")

    # Verify bilinear identity B * C == sum_{i=1}^k beta_i(B) gamma_i(C) A_i^T on E x F:
    for b_mat in e_mats:
        betas = [
            sum(b_terms[i][u] * b_mat[u] for u in range(n * n)) % p
            for i in range(k)
        ]
        for c_mat in f_mats:
            gammas = [
                sum(c_terms[i][u] * c_mat[u] for u in range(n * n)) % p
                for i in range(k)
            ]
            prod = mat_mul_flat(n, b_mat, c_mat, p)
            rhs = [0] * (n * n)
            for i in range(k):
                coef = (betas[i] * gammas[i]) % p
                if coef != 0:
                    at_mat = transpose_flat(n, a_terms[i])
                    for u in range(n * n):
                        rhs[u] = (rhs[u] + coef * at_mat[u]) % p
            require(prod == rhs, "Sharp realization bilinear product mismatch")

    return e_mats, f_mats, a_terms, b_terms, c_terms


def build_synthetic_47_neg_control(target_deltas, p):
    # Construct 47-term triples (A_t, B_t, C_t) in M_4(F_p) where:
    # 1) each slot spans all 16 dimensions of M_4(F_p),
    # 2) slot rank excesses (sum rank - 64) equal target_deltas = (dA, dB, dC),
    # 3) test subspaces E = span(E_0, E_1) (e=2), F = span(E_0) (f=1) isolate t=0
    #    alone with rank(A_0) = 4, triggering Theorem A budget 1 + 4 + 0 = 5 > 4!
    target_sums = [64 + d for d in target_deltas]

    def make_ranks(total, first_rank):
        ranks = [first_rank] + [1] * 46
        rem = total - (first_rank + 46)
        require(0 <= rem <= 46 * 3, "Infeasible synthetic delta")
        for idx in range(1, 47):
            add = min(3, rem)
            ranks[idx] += add
            rem -= add
        return ranks

    def matrix_with_basis_and_rank(lead_coord, target_r):
        mat = [0] * 16
        mat[lead_coord] = 1
        r_lead, c_lead = divmod(lead_coord, 4)
        used_r = {r_lead}
        used_c = {c_lead}
        for r in range(4):
            if len(used_r) == target_r:
                break
            if r in used_r:
                continue
            for c in range(4):
                if c not in used_c:
                    # Keep coord 0 and 1 clean when lead_coord >= 2:
                    if lead_coord >= 2 and (4 * r + c) in (0, 1):
                        continue
                    mat[4 * r + c] = 1
                    used_r.add(r)
                    used_c.add(c)
                    break
        rows = [mat[4 * r : 4 * (r + 1)] for r in range(4)]
        require(mat_rank_mod(rows, 4, p) == target_r, "Rank dial failed")
        return mat

    ranks_a = make_ranks(target_sums[0], 4)
    ranks_b = make_ranks(target_sums[1], 1)
    ranks_c = make_ranks(target_sums[2], 1)

    a_terms, b_terms, c_terms = [], [], []
    for t in range(47):
        ca = t % 16
        a_terms.append(matrix_with_basis_and_rank(ca, ranks_a[t]))
        if t == 0:
            cb = 0
        elif t == 1:
            cb = 1
        else:
            cb = 2 + ((t - 2) % 14)
        b_mat = matrix_with_basis_and_rank(cb, ranks_b[t])
        if t >= 2:
            b_mat[0] = 0
            b_mat[1] = 0
            rows_b = [b_mat[4 * r : 4 * (r + 1)] for r in range(4)]
            require(mat_rank_mod(rows_b, 4, p) == ranks_b[t], "B zeroing changed rank")
        b_terms.append(b_mat)

        cc = 0 if t == 0 else (1 + ((t - 1) % 15))
        c_mat = matrix_with_basis_and_rank(cc, ranks_c[t])
        if t >= 1:
            c_mat[0] = 0
            rows_c = [c_mat[4 * r : 4 * (r + 1)] for r in range(4)]
            require(mat_rank_mod(rows_c, 4, p) == ranks_c[t], "C zeroing changed rank")
        c_terms.append(c_mat)

    for slot_terms, d_exp in ((a_terms, target_deltas[0]), (b_terms, target_deltas[1]), (c_terms, target_deltas[2])):
        require(mat_rank_mod(slot_terms, 16, p) == 16, "Synthetic slot not full 16D")
        r_tot = sum(
            mat_rank_mod([m[4 * r : 4 * (r + 1)] for r in range(4)], 4, p)
            for m in slot_terms
        )
        require(r_tot - 64 == d_exp, "Synthetic slot Delta mismatch")

    e0 = [1 if i == 0 else 0 for i in range(16)]
    e1 = [1 if i == 1 else 0 for i in range(16)]
    # Evaluate isolated cut budget on E=span(E_0,E_1), F=span(E_0):
    surv = [
        t
        for t in range(47)
        if ((b_terms[t][0] % p != 0 or b_terms[t][1] % p != 0) and (c_terms[t][0] % p != 0))
    ]
    require(surv == [0], "Synthetic isolation survival mismatch")
    r0 = mat_rank_mod([a_terms[0][4 * r : 4 * (r + 1)] for r in range(4)], 4, p)
    budget = ceil_div_int(2 - 1, 4) + r0 + ceil_div_int(1 - 1, 4)
    return budget, min(target_deltas), (e0, e1)


def generate_104_coord_subspaces():
    masks = set()
    for row in range(4):
        base = [4 * row + c for c in range(4)]
        for sub in range(1, 16):
            m = 0
            for b in range(4):
                if (sub >> b) & 1:
                    m |= 1 << base[b]
            masks.add(m)
    for col in range(4):
        base = [4 * r + col for r in range(4)]
        for sub in range(1, 16):
            m = 0
            for b in range(4):
                if (sub >> b) & 1:
                    m |= 1 << base[b]
            masks.add(m)
    return sorted(masks)


def scan_104_rectangles(a_terms, b_terms, c_terms, p):
    subspaces = generate_104_coord_subspaces()
    require(len(subspaces) == 104, "Coordinate subspace count != 104")
    nterms = len(a_terms)
    a_ranks = [
        mat_rank_mod([a_terms[t][4 * r : 4 * (r + 1)] for r in range(4)], 4, p)
        for t in range(nterms)
    ]
    b_mod = [[v % p for v in b_terms[t]] for t in range(nterms)]
    c_mod = [[v % p for v in c_terms[t]] for t in range(nterms)]

    # Precompute for each of 104 subspaces: bitmask of active terms, bit coords,
    # and restricted vectors for every term:
    b_info = []
    c_info = []
    for mask in subspaces:
        coords = [i for i in range(16) if (mask >> i) & 1]
        dim_s = len(coords)
        act_b = 0
        vecs_b = []
        act_c = 0
        vecs_c = []
        for t in range(nterms):
            vb = [b_mod[t][i] for i in coords]
            if any(vb):
                act_b |= 1 << t
            vecs_b.append(vb)
            vc = [c_mod[t][i] for i in coords]
            if any(vc):
                act_c |= 1 << t
            vecs_c.append(vc)
        # Also compute row/col support of coordinate subspace for W and K_0 check:
        # For F = span{E_{i,j} : (i,j) in coords}, W = sum im(C) is spanned by
        # standard basis e_i for rows i present in coords!
        # For E = span{E_{i,j} : (i,j) in coords}, K_0 = cap ker(B) is spanned by
        # standard basis e_j for cols j NOT present in coords!
        rows_present = 0
        cols_present = 0
        for idx in coords:
            r_i, c_i = divmod(idx, 4)
            rows_present |= 1 << r_i
            cols_present |= 1 << c_i
        b_info.append((dim_s, act_b, vecs_b, cols_present))
        c_info.append((dim_s, act_c, vecs_c, rows_present))

    empty_cuts = 0
    nonempty_isolated = 0
    max_budget = 0
    for e_dim, act_b, vecs_b, cols_e in b_info:
        k0_mask = (~cols_e) & 0xF
        for f_dim, act_c, vecs_c, rows_f in c_info:
            surv_mask = act_b & act_c
            if surv_mask == 0:
                empty_cuts += 1
                w_dim = popcount_int(rows_f)
                d_dim = popcount_int(rows_f & k0_mask)
                require(w_dim - d_dim == 0, "Empty cut R = w - dim D violated")
                bud0 = ceil_div_int(e_dim, 4) + ceil_div_int(f_dim, 4)
                require(bud0 <= 4, "Empty cut Theorem A budget > 4")
                continue
            k = popcount_int(surv_mask)
            if k > e_dim or k > f_dim:
                continue
            t_list = [t for t in range(nterms) if (surv_mask >> t) & 1]
            if mat_rank_mod([vecs_b[t] for t in t_list], e_dim, p) != k:
                continue
            if mat_rank_mod([vecs_c[t] for t in t_list], f_dim, p) != k:
                continue
            nonempty_isolated += 1
            r_sum = sum(a_ranks[t] for t in t_list)
            w_dim = popcount_int(rows_f)
            d_dim = popcount_int(rows_f & k0_mask)
            require(r_sum == w_dim - d_dim, "Isolated cut R = w - dim D violated")
            bud = ceil_div_int(e_dim - k, 4) + r_sum + ceil_div_int(f_dim - k, 4)
            require(bud <= 4, "Isolated cut Theorem A budget > 4")
            if bud > max_budget:
                max_budget = bud
    return empty_cuts, nonempty_isolated, max_budget


def khatri_rao_two_legs_rank(terms_u, terms_v, p):
    m = len(terms_u)
    rows = []
    for i in range(16):
        for j in range(16):
            rows.append(
                [((terms_u[t][i] % p) * (terms_v[t][j] % p)) % p for t in range(m)]
            )
    return mat_rank_mod(rows, m, p)


def pack_proj_vec_5bit(vec, p):
    first_nz = -1
    for idx in range(16):
        if vec[idx] != 0:
            first_nz = idx
            break
    if first_nz == -1:
        return 0
    inv_lead = pow(vec[first_nz], p - 2, p)
    packed = 0
    for idx in range(16):
        nv = (vec[idx] * inv_lead) % p
        packed |= nv << (5 * idx)
    return packed


def enumerate_circuits_3plus3(slot_terms, p):
    m = len(slot_terms)
    cols = [[v % p for v in slot_terms[t]] for t in range(m)]
    ray_map = {}
    dep_masks = set()

    def record_vec(mask, vec):
        key = pack_proj_vec_5bit(vec, p)
        if key == 0:
            dep_masks.add(mask)
            return
        prev = ray_map.get(key)
        if prev is None:
            ray_map[key] = [mask]
        else:
            for omask in prev:
                if (omask & mask) == 0:
                    dep_masks.add(omask | mask)
            prev.append(mask)

    # Size 1 supports (leading coeff = 1):
    for i in range(m):
        record_vec(1 << i, cols[i])

    # Size 2 supports (c0 = 1, c1 in 1..p-1):
    for i in range(m):
        ci = cols[i]
        mi = 1 << i
        for j in range(i + 1, m):
            cj = cols[j]
            mij = mi | (1 << j)
            for a1 in range(1, p):
                vec = [(ci[r] + a1 * cj[r]) % p for r in range(16)]
                record_vec(mij, vec)

    # Size 3 supports (c0 = 1, c1, c2 in 1..p-1):
    for i in range(m):
        ci = cols[i]
        mi = 1 << i
        for j in range(i + 1, m):
            cj = cols[j]
            mij = mi | (1 << j)
            for k in range(j + 1, m):
                ck = cols[k]
                mijk = mij | (1 << k)
                for a1 in range(1, p):
                    v12 = [(ci[r] + a1 * cj[r]) % p for r in range(16)]
                    for a2 in range(1, p):
                        vec = [(v12[r] + a2 * ck[r]) % p for r in range(16)]
                        record_vec(mijk, vec)

    by_size = {sz: [] for sz in range(1, 7)}
    for mask in sorted(dep_masks):
        sz = popcount_int(mask)
        if 1 <= sz <= 6:
            by_size[sz].append(mask)

    circuits = {sz: [] for sz in range(1, 7)}
    accepted = []
    for sz in range(1, 7):
        for mask in by_size[sz]:
            is_min = True
            for small in accepted:
                if (small & mask) == small:
                    is_min = False
                    break
            if is_min:
                circuits[sz].append(mask)
                accepted.append(mask)
    return circuits


def intersect_three_slot_circuits(circ_a, circ_b, circ_c):
    list_a = [m for sz in range(1, 7) for m in circ_a[sz]]
    list_b = [m for sz in range(1, 7) for m in circ_b[sz]]
    list_c = [m for sz in range(1, 7) for m in circ_c[sz]]

    ab_pairs = set()
    for ma in list_a:
        for mb in list_b:
            mab = ma | mb
            if popcount_int(mab) <= 6:
                ab_pairs.add(mab)

    unions_le6 = set()
    min_union_sz = 99
    for mab in ab_pairs:
        for mc in list_c:
            u = mab | mc
            sz = popcount_int(u)
            if sz < min_union_sz:
                min_union_sz = sz
            if sz <= 6:
                unions_le6.add(u)
    return min_union_sz, sorted(unions_le6)


def koszul_3slice_rank(a_terms, b_terms, c_terms, subset_indices, slice_triple, p):
    s0, s1, s2 = slice_triple
    slices = [[[0] * 16 for _ in range(16)] for _ in range(3)]
    for t in subset_indices:
        a0 = a_terms[t][s0] % p
        a1 = a_terms[t][s1] % p
        a2 = a_terms[t][s2] % p
        bt = b_terms[t]
        ct = c_terms[t]
        for i in range(16):
            bi = bt[i] % p
            if bi == 0:
                continue
            for j in range(16):
                cj = ct[j] % p
                if cj == 0:
                    continue
                prod = (bi * cj) % p
                if a0:
                    slices[0][i][j] = (slices[0][i][j] + a0 * prod) % p
                if a1:
                    slices[1][i][j] = (slices[1][i][j] + a1 * prod) % p
                if a2:
                    slices[2][i][j] = (slices[2][i][j] + a2 * prod) % p

    # Assemble 48x48 Koszul alternating matrix:
    # [  0,  C, -B ]
    # [ -C,  0,  A ]
    # [  B, -A,  0 ]
    ma, mb, mc = slices[0], slices[1], slices[2]
    k_rows = []
    for i in range(16):
        row = [0] * 16 + [mc[i][j] for j in range(16)] + [(-mb[i][j]) % p for j in range(16)]
        k_rows.append(row)
    for i in range(16):
        row = [(-mc[i][j]) % p for j in range(16)] + [0] * 16 + [ma[i][j] for j in range(16)]
        k_rows.append(row)
    for i in range(16):
        row = [mb[i][j] for j in range(16)] + [(-ma[i][j]) % p for j in range(16)] + [0] * 16
        k_rows.append(row)
    return mat_rank_mod(k_rows, 48, p)


def jacobian_and_lift_f2(a_terms, b_terms, c_terms):
    r_cnt = len(a_terms)
    ncols = 3 * 16 * r_cnt
    aug_bit = 1 << ncols
    pivots = {}
    obstructed = False

    # Prepack 16-entry masks across terms:
    b_masks = [0] * 16
    c_masks = [0] * 16
    a_masks = [0] * 16
    for t in range(r_cnt):
        for u in range(16):
            if a_terms[t][u] & 1:
                a_masks[u] |= 1 << t
            if b_terms[t][u] & 1:
                b_masks[u] |= 1 << t
            if c_terms[t][u] & 1:
                c_masks[u] |= 1 << t

    # Precompute bit expansion t -> (1 << (16*t)):
    t_spread = [1 << (16 * t) for t in range(r_cnt)]

    def spread_mask(m47):
        res = 0
        cur = m47
        for _ in range(r_cnt + 1):
            if cur == 0:
                break
            lsb = cur & -cur
            t_idx = lsb.bit_length() - 1
            res |= t_spread[t_idx]
            cur ^= lsb
        return res

    off_b = 16 * r_cnt
    off_c = 32 * r_cnt

    for a in range(16):
        ia, ja = divmod(a, 4)
        am = a_masks[a]
        for b in range(16):
            ib, jb = divmod(b, 4)
            bm = b_masks[b]
            ab_m = am & bm
            ab_sp = spread_mask(ab_m)
            for c in range(16):
                ic, jc = divmod(c, 4)
                cm = c_masks[c]
                bc_m = bm & cm
                ac_m = am & cm
                row_mask = (
                    (spread_mask(bc_m) << a)
                    | (spread_mask(ac_m) << (off_b + b))
                    | (ab_sp << (off_c + c))
                )
                s_val = popcount_int(ab_m & cm)
                tgt = 1 if (ja == ib and jb == ic and jc == ia) else 0
                require(((tgt - s_val) & 1) == 0, "F2 base identity violated")
                r1 = ((tgt - s_val) // 2) & 1
                if r1:
                    row_mask |= aug_bit

                for _step in range(ncols + 2):
                    if row_mask == 0:
                        break
                    lsb = row_mask & -row_mask
                    col = lsb.bit_length() - 1
                    if col == ncols:
                        obstructed = True
                        break
                    piv = pivots.get(col)
                    if piv is None:
                        pivots[col] = row_mask
                        break
                    row_mask ^= piv

    return len(pivots), ncols - len(pivots), obstructed


def jacobian_and_lift_f3(a_int, b_int, c_int):
    # Signed balanced integer representatives in {-1, 0, +1} of a mod-3 scheme:
    r_cnt = len(a_int)
    ncols = 3 * 16 * r_cnt
    piv_p = {}
    piv_n = {}
    obstructed = False

    ap = [0] * 16
    an = [0] * 16
    bp = [0] * 16
    bn = [0] * 16
    cp = [0] * 16
    cn = [0] * 16
    for t in range(r_cnt):
        bit = 1 << t
        for u in range(16):
            va = a_int[t][u]
            if va == 1:
                ap[u] |= bit
            elif va == -1:
                an[u] |= bit
            vb = b_int[t][u]
            if vb == 1:
                bp[u] |= bit
            elif vb == -1:
                bn[u] |= bit
            vc = c_int[t][u]
            if vc == 1:
                cp[u] |= bit
            elif vc == -1:
                cn[u] |= bit

    # Lookup 16-bit chunk -> spread by 16 bits per index:
    chunk_sp = [0] * 65536
    for b_idx in range(16):
        step_bit = 1 << (16 * b_idx)
        base = 1 << b_idx
        for prev in range(base):
            chunk_sp[base | prev] = chunk_sp[prev] | step_bit

    def spread48(m48):
        return (
            chunk_sp[m48 & 0xFFFF]
            | (chunk_sp[(m48 >> 16) & 0xFFFF] << 256)
            | (chunk_sp[(m48 >> 32) & 0xFFFF] << 512)
        )

    off_b = 16 * r_cnt
    off_c = 32 * r_cnt

    for a in range(16):
        ia, ja = divmod(a, 4)
        apa, ana = ap[a], an[a]
        for b in range(16):
            ib, jb = divmod(b, 4)
            bpb, bnb = bp[b], bn[b]
            ab_p = (apa & bpb) | (ana & bnb)
            ab_n = (apa & bnb) | (ana & bpb)
            ab_p_sp = spread48(ab_p)
            ab_n_sp = spread48(ab_n)
            for c in range(16):
                ic, jc = divmod(c, 4)
                cpc, cnc = cp[c], cn[c]
                bc_p = (bpb & cpc) | (bnb & cnc)
                bc_n = (bpb & cnc) | (bnb & cpc)
                ac_p = (apa & cpc) | (ana & cnc)
                ac_n = (apa & cnc) | (ana & cpc)

                rp = (
                    (spread48(bc_p) << a)
                    | (spread48(ac_p) << (off_b + b))
                    | (ab_p_sp << (off_c + c))
                )
                rn = (
                    (spread48(bc_n) << a)
                    | (spread48(ac_n) << (off_b + b))
                    | (ab_n_sp << (off_c + c))
                )

                pos_terms = (ab_p & cpc) | (ab_n & cnc)
                neg_terms = (ab_p & cnc) | (ab_n & cpc)
                s_val = popcount_int(pos_terms) - popcount_int(neg_terms)
                tgt = 1 if (ja == ib and jb == ic and jc == ia) else 0
                require((tgt - s_val) % 3 == 0, "F3 base identity violated")
                r1 = ((tgt - s_val) // 3) % 3
                if r1 == 1:
                    rp |= 1 << ncols
                elif r1 == 2:
                    rn |= 1 << ncols

                for _step in range(ncols + 2):
                    nz = rp | rn
                    if nz == 0:
                        break
                    lsb = nz & -nz
                    col = lsb.bit_length() - 1
                    if col == ncols:
                        obstructed = True
                        break
                    pp = piv_p.get(col)
                    if pp is None:
                        if rn & lsb:
                            rp, rn = rn, rp
                        piv_p[col] = rp
                        piv_n[col] = rn
                        break
                    pn = piv_n[col]
                    if rp & lsb:
                        xp, xn = pn, pp
                    else:
                        xp, xn = pp, pn
                    az = rp | rn
                    xz = xp | xn
                    nrp = (rp & ~xz) | (xp & ~az) | (rn & xn)
                    nrn = (rn & ~xz) | (xn & ~az) | (rp & xp)
                    rp, rn = nrp, nrn

    return len(piv_p), ncols - len(piv_p), obstructed


# --- Target B Core Production Kernels ---


def gf_prime_power_ops(p, f):
    require(f in (1, 2), "Only f in {1, 2} needed in verifier")
    q = p if f == 1 else p * p
    add_t = [[0] * q for _ in range(q)]
    sub_t = [[0] * q for _ in range(q)]
    mul_t = [[0] * q for _ in range(q)]
    inv_t = [0] * q
    frob_t = [0] * q

    if f == 1:
        for a in range(p):
            frob_t[a] = a
            if a != 0:
                inv_t[a] = pow(a, p - 2, p)
            for b in range(p):
                add_t[a][b] = (a + b) % p
                sub_t[a][b] = (a - b) % p
                mul_t[a][b] = (a * b) % p
    elif p == 2 and f == 2:
        # F_4 = F_2[x] / (x^2 + x + 1), x^2 = x + 1:
        for a0 in range(2):
            for a1 in range(2):
                a = a0 + 2 * a1
                frob_t[a] = (a0 ^ a1) + 2 * a1
                for b0 in range(2):
                    for b1 in range(2):
                        b = b0 + 2 * b1
                        add_t[a][b] = (a0 ^ b0) + 2 * (a1 ^ b1)
                        sub_t[a][b] = add_t[a][b]
                        m0 = (a0 & b0) ^ (a1 & b1)
                        m1 = (a0 & b1) ^ (a1 & b0) ^ (a1 & b1)
                        mul_t[a][b] = m0 + 2 * m1
    else:
        # Odd prime p, f == 2: find non-square c_ns in F_p so x^2 - c_ns is irreducible:
        sq_p = {(x * x) % p for x in range(1, p)}
        c_ns = -1
        for cand in range(1, p):
            if ((p - cand) % p) not in sq_p:
                c_ns = (p - cand) % p
                break
        require(c_ns != -1, "No quadratic non-residue found")
        for a0 in range(p):
            for a1 in range(p):
                a = a0 + p * a1
                frob_t[a] = a0 + p * ((a1 * pow(c_ns, (p - 1) // 2, p)) % p)
                for b0 in range(p):
                    for b1 in range(p):
                        b = b0 + p * b1
                        add_t[a][b] = ((a0 + b0) % p) + p * ((a1 + b1) % p)
                        sub_t[a][b] = ((a0 - b0) % p) + p * ((a1 - b1) % p)
                        m0 = (a0 * b0 + a1 * b1 * c_ns) % p
                        m1 = (a0 * b1 + a1 * b0) % p
                        mul_t[a][b] = m0 + p * m1
        for a in range(1, q):
            for b in range(1, q):
                if mul_t[a][b] == 1:
                    inv_t[a] = b
                    break

    squares = {mul_t[x][x] for x in range(1, q)}
    return q, add_t, sub_t, mul_t, inv_t, frob_t, squares


def paley_port_coord(x, y, q, sub_t, inv_t):
    # Omega = {0, 1, ..., q-1, q} with infinity := q
    if x == q:
        return y
    if y == q:
        return 0
    diff = sub_t[y][x]
    return sub_t[0][inv_t[diff]]


def build_paley_truncation_graph(p, f):
    q, add_t, sub_t, mul_t, inv_t, frob_t, squares = gf_prime_power_ops(p, f)
    require((q % 4) == 1 and q >= 9, "Invalid q for Paley port truncation")
    require(sub_t[0][1] in squares, "-1 must be a square in F_q")

    verts = []
    v_id = {}
    for x in range(q + 1):
        for y in range(q + 1):
            if x != y:
                v_id[(x, y)] = len(verts)
                verts.append((x, y))

    n_v = len(verts)
    adj = [set() for _ in range(n_v)]
    for x in range(q + 1):
        others = [y for y in range(q + 1) if y != x]
        hx = {y: paley_port_coord(x, y, q, sub_t, inv_t) for y in others}
        for y in others:
            u = v_id[(x, y)]
            w_match = v_id[(y, x)]
            adj[u].add(w_match)
            for z in others:
                if y != z and sub_t[hx[y]][hx[z]] in squares:
                    adj[u].add(v_id[(x, z)])

    adj_sorted = [sorted(s) for s in adj]
    return {
        "q": q,
        "add": add_t,
        "sub": sub_t,
        "mul": mul_t,
        "inv": inv_t,
        "frob": frob_t,
        "squares": squares,
        "verts": verts,
        "v_id": v_id,
        "adj": adj_sorted,
    }


def recover_fibers_from_triangles(adj):
    n_v = len(adj)
    adj_sets = [set(nb) for nb in adj]
    tri_adj = [[] for _ in range(n_v)]
    for u in range(n_v):
        su = adj_sets[u]
        for v in adj[u]:
            if u < v:
                if len(su & adj_sets[v]) > 0:
                    tri_adj[u].append(v)
                    tri_adj[v].append(u)

    seen = [False] * n_v
    comps = []
    for i in range(n_v):
        if not seen[i]:
            comp = []
            stack = [i]
            seen[i] = True
            for _step in range(n_v + 1):
                if not stack:
                    break
                cur = stack.pop()
                comp.append(cur)
                for nxt in tri_adj[cur]:
                    if not seen[nxt]:
                        seen[nxt] = True
                        stack.append(nxt)
            comps.append(sorted(comp))
    return sorted(comps)


def sharply_2trans_group_audit(perms, n):
    # Audit any candidate sharply 2-transitive permutation group R on 0..n-1:
    require(len(perms) == n * (n - 1), "Order != n(n-1)")
    pair_map = {}
    fix1_cnt = 0
    fpf_set = set()
    inv_set = set()
    id_perm = tuple(range(n))

    for g in perms:
        gt = tuple(g)
        for x in range(n):
            for y in range(n):
                if x != y:
                    pair_map[(x, y, gt[x], gt[y])] = pair_map.get(
                        (x, y, gt[x], gt[y]), 0
                    ) + 1
        fixes = sum(1 for i in range(n) if gt[i] == i)
        if gt != id_perm:
            require(fixes <= 1, "Non-identity fixes >= 2 points")
        if fixes == 1:
            fix1_cnt += 1
        elif fixes == 0:
            fpf_set.add(gt)
        g2 = tuple(gt[gt[i]] for i in range(n))
        if gt != id_perm and g2 == id_perm:
            inv_set.add(gt)

    require(len(pair_map) == (n * (n - 1)) * (n * (n - 1)), "Not sharply 2-transitive")
    require(fix1_cnt == n * (n - 2), "Fixed-1 count != n(n-2)")
    require(len(fpf_set) == n - 1, "FPF count != n-1")

    if (n % 2) == 0:
        require(inv_set == fpf_set, "Even-n involutions != FPF elements")
        elem_ab = {id_perm} | inv_set
        for u in elem_ab:
            for v in elem_ab:
                uv = tuple(u[v[i]] for i in range(n))
                require(uv in elem_ab, "Involution + {1} not closed under product")
        # Order |elem_ab| = n of exponent 2 forces n to be a power of 2:
        require((n & (n - 1)) == 0, "Even degree n must be a power of 2")
    return fix1_cnt, len(fpf_set), len(inv_set)


def paley_prime_two_rotation_cycle(p):
    require((p % 4) == 1 and p >= 13, "Prime p must satisfy p = 1 (mod 4), p >= 13")
    squares = {(x * x) % p for x in range(1, p)}
    require((p - 1) in squares, "-1 not square mod p")

    # Precompute 0 -> 2 path template when 2 is a non-square:
    template_0_to_2 = None
    if 2 not in squares:
        s_piv = -1
        for s in range(4, p):
            if (s in squares) and ((s - 1) in squares):
                s_piv = s
                break
        require(s_piv != -1, "No common neighbor s in [4..p-1] with s, s-1 in S")
        # Start: 0, 1, ..., p-1
        # Rotate 1 after s-1: 0..s-1, p-1..s (chord (s-1, p-1), diff = -s in S)
        # Rotate 2 after 1: 0, 1, s..p-1, s-1..2 (chord (1, s), diff = s-1 in S)
        template_0_to_2 = (
            [0, 1]
            + list(range(s_piv, p))
            + list(range(s_piv - 1, 1, -1))
        )
        require(len(template_0_to_2) == p and template_0_to_2[-1] == 2, "Bad 2-rot len")

    # Quotient cycle on Omega = {p (infinity), 0, 1, ..., p-1}:
    q_order = [p] + list(range(p))
    m_len = len(q_order)

    def h_coord(x, y):
        if x == p:
            return y
        if y == p:
            return 0
        return (-pow((y - x) % p, p - 2, p)) % p

    def inv_h_coord(x, c_val):
        if x == p:
            return c_val
        if c_val == 0:
            return p
        return (x - pow(c_val, p - 2, p)) % p

    full_cycle = []
    for idx in range(m_len):
        x = q_order[idx]
        prev_x = q_order[(idx - 1) % m_len]
        next_x = q_order[(idx + 1) % m_len]
        c_in = h_coord(x, prev_x)
        c_out = h_coord(x, next_x)
        delta = (c_out - c_in) % p
        require(delta in (1, p - 1, 2, p - 2), "Port delta outside {+-1, +-2}")

        if delta in squares:
            # Arithmetic progression 0, -delta, -2*delta, ..., -(p-1)*delta == delta:
            local_coords = [((c_in - k * delta) % p) for k in range(p)]
        else:
            # Non-square delta in {+-2}: scale template_0_to_2 by +1 or -1 (= p-1 in S)
            scale = 1 if delta == 2 else (p - 1)
            local_coords = [((c_in + scale * v) % p) for v in template_0_to_2]

        require(local_coords[0] == c_in and local_coords[-1] == c_out, "Endpoint miss")
        for k in range(p - 1):
            diff = (local_coords[k + 1] - local_coords[k]) % p
            require(diff in squares, "Invalid within-fiber Paley step")
        for cv in local_coords:
            y = inv_h_coord(x, cv)
            require(y != x, "Self-flag generated")
            full_cycle.append((x, y))

    # Full global Hamilton cycle check on all p*(p+1) flags:
    n_tot = p * (p + 1)
    require(len(full_cycle) == n_tot, "Cycle length != p(p+1)")
    require(len(set(full_cycle)) == n_tot, "Duplicate vertex in cycle")
    for i in range(n_tot):
        x1, y1 = full_cycle[i]
        x2, y2 = full_cycle[(i + 1) % n_tot]
        if x1 == x2:
            diff = (h_coord(x1, y2) - h_coord(x1, y1)) % p
            require(diff in squares, "Global cycle fiber edge invalid")
        else:
            require(x2 == y1 and y2 == x1, "Global cycle cross-fiber edge invalid")
    return full_cycle


def psl2_canon(mat, p):
    a, b, c, d = mat[0] % p, mat[1] % p, mat[2] % p, mat[3] % p
    neg = ((-a) % p, (-b) % p, (-c) % p, (-d) % p)
    pos = (a, b, c, d)
    return pos if pos < neg else neg


def psl2_mul(m1, m2, p):
    a1, b1, c1, d1 = m1
    a2, b2, c2, d2 = m2
    prod = (
        (a1 * a2 + b1 * c2) % p,
        (a1 * b2 + b1 * d2) % p,
        (c1 * a2 + d1 * c2) % p,
        (c1 * b2 + d1 * d2) % p,
    )
    return psl2_canon(prod, p)


def psl2_inv(m, p):
    a, b, c, d = m
    return psl2_canon((d, -b, -c, a), p)


def build_psl2_coset_system(p):
    elems_set = set()
    for a in range(p):
        for b in range(p):
            for c in range(p):
                if a != 0:
                    inv_a = pow(a, p - 2, p)
                    d = ((1 + b * c) * inv_a) % p
                    elems_set.add(psl2_canon((a, b, c, d), p))
                else:
                    if (-b * c) % p == 1:
                        for d in range(p):
                            elems_set.add(psl2_canon((0, b, c, d), p))
    elems = sorted(elems_set)
    g_order = p * (p * p - 1) // 2
    require(len(elems) == g_order, "PSL_2(p) order mismatch")

    id_el = psl2_canon((1, 0, 0, 1), p)
    h_el = psl2_canon((0, 1, p - 1, 0), p)
    require(h_el != id_el and psl2_mul(h_el, h_el, p) == id_el, "h not involution")

    coset_reps_set = set()
    el_to_rep = {}
    for g in elems:
        gh = psl2_mul(g, h_el, p)
        rep = g if g < gh else gh
        coset_reps_set.add(rep)
        el_to_rep[g] = rep

    coset_reps = sorted(coset_reps_set)
    v_cnt = g_order // 2
    require(len(coset_reps) == v_cnt, "Coset count mismatch")
    rep_to_id = {r: idx for idx, r in enumerate(coset_reps)}
    require(rep_to_id[el_to_rep[id_el]] == 0, "Identity coset H did not get index 0")

    involutions = []
    conj_h = set()
    for g in elems:
        if g != id_el and psl2_mul(g, g, p) == id_el:
            involutions.append(g)
        gi = psl2_inv(g, p)
        conj_h.add(psl2_mul(psl2_mul(g, h_el, p), gi, p))
    require(set(involutions) == conj_h, "Involutions != conjugacy class of h")

    min_fixed_cosets = v_cnt
    max_fixed_cosets = 0
    for inv in involutions:
        fixed = 0
        for cid, crep in enumerate(coset_reps):
            if rep_to_id[el_to_rep[psl2_mul(inv, crep, p)]] == cid:
                fixed += 1
        if fixed < min_fixed_cosets:
            min_fixed_cosets = fixed
        if fixed > max_fixed_cosets:
            max_fixed_cosets = fixed

    return {
        "p": p,
        "elems": elems,
        "id": id_el,
        "h": h_el,
        "coset_reps": coset_reps,
        "el_to_cid": {g: rep_to_id[el_to_rep[g]] for g in elems},
        "inv_count": len(involutions),
        "min_fixed": min_fixed_cosets,
        "max_fixed": max_fixed_cosets,
    }


def build_psl2_cubic_graph(sys_data, s_triple):
    p = sys_data["p"]
    h_el = sys_data["h"]
    coset_reps = sys_data["coset_reps"]
    el_to_cid = sys_data["el_to_cid"]
    v_cnt = len(coset_reps)
    s_set = set(s_triple)
    require(len(s_set) == 3 and (0 not in s_set), "Invalid root neighbor triple S")

    # Check left H-invariance of S and inverse double-coset closure:
    for s_idx in s_set:
        hs_cid = el_to_cid[psl2_mul(h_el, coset_reps[s_idx], p)]
        require(hs_cid in s_set, "S not closed under left action of H")
        ginv = psl2_inv(coset_reps[s_idx], p)
        c1 = el_to_cid[ginv]
        c2 = el_to_cid[psl2_mul(h_el, ginv, p)]
        require((c1 in s_set) and (c2 in s_set), "S not closed under inverse double coset")

    adj_sets = [set() for _ in range(v_cnt)]
    for g in sys_data["elems"]:
        u = el_to_cid[g]
        for s_idx in s_triple:
            w = el_to_cid[psl2_mul(g, coset_reps[s_idx], p)]
            require(u != w, "Self-loop in coset graph")
            adj_sets[u].add(w)

    adj = [sorted(nb) for nb in adj_sets]
    for u in range(v_cnt):
        require(len(adj[u]) == 3, "Coset graph not 3-regular")
        for w in adj[u]:
            require(u in adj_sets[w], "Coset graph not undirected")

    # Connectivity & non-bipartiteness via BFS:
    color = [-1] * v_cnt
    color[0] = 0
    queue = [0]
    q_head = 0
    bipartite = True
    for _step in range(v_cnt + 1):
        if q_head >= len(queue):
            break
        u = queue[q_head]
        q_head += 1
        for w in adj[u]:
            if color[w] == -1:
                color[w] = 1 - color[u]
                queue.append(w)
            elif color[w] == color[u]:
                bipartite = False
    require(len(queue) == v_cnt, "Coset graph disconnected")
    require(not bipartite, "Coset graph unexpectedly bipartite")
    return adj


def closed_walks_root(adj, steps):
    n_v = len(adj)
    dp = [0] * n_v
    dp[0] = 1
    for _s in range(steps):
        nxt = [0] * n_v
        for u in range(n_v):
            val = dp[u]
            if val:
                for w in adj[u]:
                    nxt[w] += val
        dp = nxt
    return dp[0]


def wl1_refine(adj, colors):
    n_v = len(adj)
    cur = list(colors)
    for _step in range(n_v + 1):
        sigs = []
        for u in range(n_v):
            nb_c = sorted(cur[w] for w in adj[u])
            sigs.append((cur[u], tuple(nb_c)))
        uniq = sorted(set(sigs))
        mp = {sg: idx for idx, sg in enumerate(uniq)}
        nxt = [mp[sg] for sg in sigs]
        if nxt == cur:
            break
        cur = nxt
    return cur


def wl1_automorphism_order(adj):
    n_v = len(adj)
    adj_sets = [set(nb) for nb in adj]
    init_c = [0 if u == 0 else 1 for u in range(n_v)]
    base_c = wl1_refine(adj, init_c)

    # Compute upper bound along manuscript's individualize-and-refine chain:
    ub_stab = 1
    probe_c = list(base_c)
    for _step in range(n_v + 1):
        buckets = {}
        for u, c_val in enumerate(probe_c):
            buckets.setdefault(c_val, []).append(u)
        non_single = [verts for _c, verts in sorted(buckets.items()) if len(verts) > 1]
        if not non_single:
            break
        cell = non_single[0]
        ub_stab *= len(cell)
        max_c = max(probe_c) + 1
        rep_v = cell[0]
        probe_c = list(probe_c)
        probe_c[rep_v] = max_c
        probe_c = wl1_refine(adj, probe_c)

    # Exact automorphism count fixing root 0 by branching over target choices
    # matching the canonical reference individualization chain:
    # Build canonical reference discrete coloring ref_c from base_c:
    ref_choices = []
    ref_c = list(base_c)
    for _step in range(n_v + 1):
        buckets = {}
        for u, c_val in enumerate(ref_c):
            buckets.setdefault(c_val, []).append(u)
        non_single = [(c_val, verts) for c_val, verts in sorted(buckets.items()) if len(verts) > 1]
        if not non_single:
            break
        c_pick, cell = non_single[0]
        ref_choices.append(c_pick)
        new_tag = max(ref_c) + 1
        ref_c = list(ref_c)
        ref_c[cell[0]] = new_tag
        ref_c = wl1_refine(adj, ref_c)

    ref_inv = {ref_c[u]: u for u in range(n_v)}
    require(len(ref_inv) == n_v, "Reference WL chain did not reach discrete partition")

    def count_leaves(cur_c, depth):
        if depth == len(ref_choices):
            if len(set(cur_c)) != n_v:
                return 0
            # Candidate bijection phi maps ref_inv[col] -> u where cur_c[u] == col:
            cur_inv = {cur_c[u]: u for u in range(n_v)}
            if set(cur_inv.keys()) != set(ref_inv.keys()):
                return 0
            phi = [0] * n_v
            for col, u_src in ref_inv.items():
                phi[u_src] = cur_inv[col]
            for u in range(n_v):
                pu = phi[u]
                for w in adj[u]:
                    if phi[w] not in adj_sets[pu]:
                        return 0
            return 1
        c_target = ref_choices[depth]
        cand_verts = [u for u, cv in enumerate(cur_c) if cv == c_target]
        new_tag = max(cur_c) + 1
        tot = 0
        for v_pick in cand_verts:
            nxt_c = list(cur_c)
            nxt_c[v_pick] = new_tag
            nxt_c = wl1_refine(adj, nxt_c)
            tot += count_leaves(nxt_c, depth + 1)
        return tot

    exact_stab = count_leaves(base_c, 0)
    return ub_stab, exact_stab, exact_stab * n_v


def unpack_and_check_cubic_hc(adj, start_idx, hex_str):
    n_v = len(adj)
    raw = bytes.fromhex(hex_str)
    require(len(raw) == ceil_div_int(n_v - 2, 8), "Compressed HC byte length mismatch")
    cyc = [0, adj[0][start_idx]]
    for k in range(1, n_v - 1):
        prev_v = cyc[k - 1]
        cur_v = cyc[k]
        rem = [w for w in adj[cur_v] if w != prev_v]
        require(len(rem) == 2, "Broken back-edge invariant during cubic HC decode")
        bit = (raw[(k - 1) >> 3] >> (7 - ((k - 1) & 7))) & 1
        cyc.append(rem[bit])

    require(len(cyc) == n_v, "Decoded HC length != |V|")
    require(len(set(cyc)) == n_v, "Decoded HC visits duplicate vertices")
    adj_sets = [set(nb) for nb in adj]
    for idx in range(n_v):
        u = cyc[idx]
        w = cyc[(idx + 1) % n_v]
        require(w in adj_sets[u], "Decoded HC uses non-edge")
    return cyc


def d2m_mul(a, b, m):
    k1, e1 = a
    k2, e2 = b
    sign = -1 if e1 == 1 else 1
    return ((k1 + sign * k2) % m, e1 ^ e2)


def d2m_inv(a, m):
    k, e = a
    if e == 1:
        return (k % m, 1)
    return ((-k) % m, 0)


def apply_covering_tree_switches(m, ell, net_voltage, spare_arcs, switches):
    # Base directed cycle 0 -> 1 -> ... -> ell-1 -> 0:
    # Edges 0..ell-2 have voltage (0, 0), edge ell-1 -> 0 has net_voltage.
    # spare_arcs: list of (pos_u, voltage_g) at unit-voltage positions 0 <= pos_u < ell-1.
    require(m >= 3 and ell >= 3, "Invalid D_{2m} covering parameters")
    elems = [(k, e) for e in (0, 1) for k in range(m)]
    for g_chk in elems:
        require(d2m_mul(g_chk, d2m_inv(g_chk, m), m) == (0, 0), "D_{2m} inverse axiom fail")
    require(d2m_mul((1, 0), (0, 1), m) != d2m_mul((0, 1), (1, 0), m), "D_{2m} must be non-abelian")
    v_id = {(u, g): idx for idx, (u, g) in enumerate((u, g) for u in range(ell) for g in elems)}
    n_tot = len(v_id)

    # Build full simple covering graph edge set (checking zero parallel edges!):
    cover_edges = set()

    def add_lifted_arc(u, v, volt):
        for g in elems:
            gv = d2m_mul(g, volt, m)
            x = v_id[(u, g)]
            y = v_id[(v, gv)]
            require(x != y, "Self-loop in voltage lift")
            e_pair = (x, y) if x < y else (y, x)
            require(e_pair not in cover_edges, "Parallel edge collision in voltage cover")
            cover_edges.add(e_pair)

    id_g = (0, 0)
    for u in range(ell - 1):
        add_lifted_arc(u, u + 1, id_g)
    add_lifted_arc(ell - 1, 0, net_voltage)

    for pos_u, volt in spare_arcs:
        require(0 <= pos_u < ell - 1 and volt != id_g, "Invalid spare arc spec")
        add_lifted_arc(pos_u, pos_u + 1, volt)

    # Initial 2-factor lifted from base cycle C:
    cycle_edges = set()
    for u in range(ell - 1):
        for g in elems:
            x = v_id[(u, g)]
            y = v_id[(u + 1, g)]
            cycle_edges.add((x, y) if x < y else (y, x))
    for g in elems:
        gn = d2m_mul(g, net_voltage, m)
        x = v_id[(ell - 1, g)]
        y = v_id[(0, gn)]
        cycle_edges.add((x, y) if x < y else (y, x))

    # Perform tree switches {(u,k)(u+1,k), (u,ks)(u+1,ks)} -> {(u,k)(u+1,ks), (u,ks)(u+1,k)}:
    for pos_u, k_el, s_el in switches:
        ks_el = d2m_mul(k_el, s_el, m)
        uk = v_id[(pos_u, k_el)]
        vk = v_id[(pos_u + 1, k_el)]
        uks = v_id[(pos_u, ks_el)]
        vks = v_id[(pos_u + 1, ks_el)]
        old1 = (uk, vk) if uk < vk else (vk, uk)
        old2 = (uks, vks) if uks < vks else (vks, uks)
        require((old1 in cycle_edges) and (old2 in cycle_edges), "Double-deleted switch edge")
        cycle_edges.remove(old1)
        cycle_edges.remove(old2)

        new1 = (uk, vks) if uk < vks else (vks, uk)
        new2 = (uks, vk) if uks < vk else (vk, uks)
        require((new1 in cover_edges) and (new2 in cover_edges), "Switch edge absent in cover")
        require((new1 not in cycle_edges) and (new2 not in cycle_edges), "Duplicate switch add")
        cycle_edges.add(new1)
        cycle_edges.add(new2)

    # Check exact 2-regularity and single connected cycle of size 2*m*ell:
    sub_adj = [[] for _ in range(n_tot)]
    for x, y in cycle_edges:
        sub_adj[x].append(y)
        sub_adj[y].append(x)
    for x in range(n_tot):
        require(len(sub_adj[x]) == 2, "Switched subgraph not 2-regular")

    seen = {0}
    cur = sub_adj[0][0]
    prev = 0
    for _step in range(n_tot):
        if cur == 0:
            break
        seen.add(cur)
        a, b = sub_adj[cur]
        nxt = b if a == prev else a
        prev, cur = cur, nxt
    require(cur == 0 and len(seen) == n_tot, "Switched 2-factor is not a single Hamilton cycle")
    return len(seen)


# === END CORE ===


def build_agl1_prime_power(p, f):
    q, add_t, _sub_t, mul_t, _inv_t, _frob_t, _sq = gf_prime_power_ops(p, f)
    perms = []
    for a in range(1, q):
        for b in range(q):
            perms.append([add_t[mul_t[a][x]][b] for x in range(q)])
    return perms, q


def verify_sl2_frob_on_paley_truncation(graph_data, p, f):
    q = graph_data["q"]
    add_t = graph_data["add"]
    sub_t = graph_data["sub"]
    mul_t = graph_data["mul"]
    inv_t = graph_data["inv"]
    frob_t = graph_data["frob"]
    v_id = graph_data["v_id"]
    adj_sets = [set(nb) for nb in graph_data["adj"]]

    def moebius(mat, pt):
        a, b, c, d = mat
        if pt == q:
            if c == 0:
                return q
            return mul_t[a][inv_t[c]]
        den = add_t[mul_t[c][pt]][d]
        if den == 0:
            return q
        num = add_t[mul_t[a][pt]][b]
        return mul_t[num][inv_t[den]]

    # Test generators of SL_2(F_q) (translations, inversion, square/all scalings) + Frobenius:
    gens = [(0, sub_t[0][1], 1, 0)]
    for b in range(q):
        gens.append((1, b, 0, 1))
    for a in range(1, q):
        gens.append((a, 0, 0, inv_t[a]))

    for g in gens:
        det = sub_t[mul_t[g[0]][g[3]]][mul_t[g[1]][g[2]]]
        require(det == 1, "SL_2 generator determinant != 1")
        for u_idx, (x, y) in enumerate(graph_data["verts"]):
            gx, gy = moebius(g, x), moebius(g, y)
            gu = v_id[(gx, gy)]
            for w_idx in graph_data["adj"][u_idx]:
                wx, wy = graph_data["verts"][w_idx]
                gw = v_id[(moebius(g, wx), moebius(g, wy))]
                require(gw in adj_sets[gu], "SL_2(q) failed to preserve X_q edge")

    # Frobenius automorphism check:
    if f > 1:
        for u_idx, (x, y) in enumerate(graph_data["verts"]):
            fx = q if x == q else frob_t[x]
            fy = q if y == q else frob_t[y]
            fu = v_id[(fx, fy)]
            for w_idx in graph_data["adj"][u_idx]:
                wx, wy = graph_data["verts"][w_idx]
                fwx = q if wx == q else frob_t[wx]
                fwy = q if wy == q else frob_t[wy]
                require(v_id[(fwx, fwy)] in adj_sets[fu], "Frobenius failed on X_q")


def run_core_assertions(probe="ALL"):
    need_schemes = probe in ("ALL", "A1", "A2_CIRC", "A2_JAC")
    if need_schemes:
        dps, at47, str49 = decode_and_check_schemes()
    else:
        dps, at47, str49 = None, None, None

    summary = {
        "dps48_bad32": 32,
        "at47_rank_j": 2117,
        "dps48_rank_j": 2153,
        "paley_primes_checked": 24,
        "psl2_graphs_checked": 6,
    }

    # 1. Target A — Theorem A sharpness counts, realizations, 47-term controls & 104-rects:
    if probe in ("ALL", "A1"):
        t2 = enumerate_sharp_tuples(2)
        t3 = enumerate_sharp_tuples(3)
        require(len(t2) == 20 and len(t3) == 86, "n=2,3 sharp tuple counts != 20, 86")
        if probe == "ALL":
            t4 = enumerate_sharp_tuples(4)
            require(len(t4) == 312, "n=4 sharp tuple count != 312")
            check_sets = ((2, t2), (3, t3), (4, t4))
            fields = (2, 3, 5)
        else:
            check_sets = ((2, t2), (3, t3[:20]))
            fields = (2, 3)

        for n_val, tup_list in check_sets:
            for p_val in fields:
                for e_dim, f_dim, r_tup in tup_list:
                    em, fm, at, bt, ct = build_sharp_realization(
                        n_val, e_dim, f_dim, r_tup, p_val
                    )
                    st = two_sided_cut_stats(n_val, em, fm, at, bt, ct, p_val)
                    require(st["isolated"] and st["k"] == len(r_tup), "Sharp isolation fail")
                    require(st["R"] == sum(r_tup), "Sharp rank sum mismatch")
                    require(st["R"] == st["w"] - st["dim_D"], "Theorem A R != w - dim D")
                    require(st["block_rank"] == st["R"], "Block matrix rank != R")
                    require(st["budget"] <= n_val, "Theorem A ceiling budget exceeded")

        for deltas in ((73, 52, 19), (71, 46, 44)):
            bud, min_d, _basis = build_synthetic_47_neg_control(deltas, 3)
            require(min_d >= 19 and bud == 5, "47-term negative control budget != 5")

        ec_at, iso_at, mb_at = scan_104_rectangles(at47[0], at47[1], at47[2], 2)
        require((ec_at, iso_at) == (1711, 134) and mb_at < 4, "AT47 rectangle scan mismatch")
        if probe == "ALL":
            for p_val in (2, 3, 5):
                ec_s, iso_s, mb_s = scan_104_rectangles(str49[0], str49[1], str49[2], p_val)
                require((ec_s, iso_s) == (2276, 108) and mb_s < 4, "Strassen^2 scan mismatch")
            for p_val in (3, 5):
                inv8 = pow(8, p_val - 2, p_val)
                d_mod = [
                    [[(v * inv8) % p_val for v in dps[s_i][t]] for t in range(48)]
                    for s_i in range(3)
                ]
                ec_d, iso_d, _mb_d = scan_104_rectangles(d_mod[0], d_mod[1], d_mod[2], p_val)
                require((ec_d, iso_d) == (0, 0), "DPS48 rectangle scan != (0, 0)")

    # 2. Target A — Theorem B DPS48 Khatri-Rao, 3+3 circuits & 32 Koszul rank-12:
    if probe in ("ALL", "A2_CIRC"):
        p_list = (3, 5) if probe == "ALL" else (3,)
        exc_sets = {}
        for p_val in p_list:
            inv8 = pow(8, p_val - 2, p_val)
            dm = [
                [[(v * inv8) % p_val for v in dps[s_i][t]] for t in range(48)]
                for s_i in range(3)
            ]
            require(khatri_rao_two_legs_rank(dm[1], dm[2], p_val) == 48, "KR(B,C) != 48")
            require(khatri_rao_two_legs_rank(dm[0], dm[2], p_val) == 48, "KR(A,C) != 48")
            require(khatri_rao_two_legs_rank(dm[0], dm[1], p_val) == 48, "KR(A,B) != 48")

            ca = enumerate_circuits_3plus3(dm[0], p_val)
            cb = enumerate_circuits_3plus3(dm[1], p_val)
            cc = enumerate_circuits_3plus3(dm[2], p_val)
            cnt_a = tuple(len(ca[k]) for k in range(1, 7))
            cnt_b = tuple(len(cb[k]) for k in range(1, 7))
            cnt_c = tuple(len(cc[k]) for k in range(1, 7))
            if p_val == 3:
                require(cnt_a == (0, 0, 16, 4, 48, 472), "F3 slot A circuits mismatch")
                require(cnt_b == (0, 0, 0, 88, 112, 1216), "F3 slot B circuits mismatch")
                require(cnt_c == (0, 0, 0, 88, 112, 1216), "F3 slot C circuits mismatch")
            else:
                require(cnt_a == (0, 0, 16, 4, 48, 440), "F5 slot A circuits mismatch")
                require(cnt_b == (0, 0, 0, 88, 112, 1184), "F5 slot B circuits mismatch")
                require(cnt_c == (0, 0, 0, 88, 112, 1184), "F5 slot C circuits mismatch")

            min_usz, bad32 = intersect_three_slot_circuits(ca, cb, cc)
            require(min_usz == 6 and len(bad32) == 32, "DPS48 3-slot union != 32 of size 6")
            exc_sets[p_val] = bad32

            rk1 = koszul_3slice_rank(dm[0], dm[1], dm[2], [0], (0, 1, 2), p_val)
            require(rk1 <= 2, "Single pure tensor Koszul rank exceeded 2")

            check_masks = bad32 if probe == "ALL" else bad32[:4]
            for mask in check_masks:
                sub_idx = [t for t in range(48) if (mask >> t) & 1]
                require(len(sub_idx) == 6, "Exception size != 6")
                best_rk = 0
                for sl_triple in itertools.combinations(range(16), 3):
                    rk = koszul_3slice_rank(dm[0], dm[1], dm[2], sub_idx, sl_triple, p_val)
                    if rk > best_rk:
                        best_rk = rk
                    if best_rk == 12:
                        break
                require(best_rk == 12, "Exceptional 6-subset failed Koszul rank 12")

        if probe == "ALL":
            require(exc_sets[3] == exc_sets[5], "F3 and F5 32 exceptional sets differ")
        summary["dps48_bad32"] = len(exc_sets[3])

    # 3. Target A §3 — Jacobian & 1st-order mod-p^2 lifting obstruction:
    if probe in ("ALL", "A2_JAC"):
        rj_at, ker_at, obs_at = jacobian_and_lift_f2(at47[0], at47[1], at47[2])
        require((rj_at, ker_at, obs_at) == (2117, 139, True), "AT47 Jacobian/mod-4 mismatch")
        # Two-sided control: Strassen^2 reduced to {0,1} has nonzero mod-4 residual
        # yet lifts to Z, so jacobian_and_lift_f2 MUST report obstructed == False!
        str49_f2 = [[[v & 1 for v in str49[s_i][t]] for t in range(49)] for s_i in range(3)]
        _rj_s, _ker_s, obs_s = jacobian_and_lift_f2(str49_f2[0], str49_f2[1], str49_f2[2])
        require(obs_s is False, "Strassen^2 mod-2->4 lift unexpectedly obstructed")

        def bal_mod3(v):
            m = (v * 2) % 3
            return -1 if m == 2 else m

        dps_bal3 = [
            [[bal_mod3(v) for v in dps[s_i][t]] for t in range(48)] for s_i in range(3)
        ]
        rj_dps, ker_dps, obs_dps = jacobian_and_lift_f3(
            dps_bal3[0], dps_bal3[1], dps_bal3[2]
        )
        require(
            (rj_dps, ker_dps, obs_dps) == (2153, 151, False),
            "DPS48 mod-3 Jacobian/mod-9 lift mismatch",
        )
        summary["at47_rank_j"] = rj_at
        summary["dps48_rank_j"] = rj_dps

    # 4. Target B §1/§2 — Paley port truncation, sharp 2-transitivity, 2-rotation cycles:
    if probe in ("ALL", "B1"):
        g9 = build_paley_truncation_graph(3, 2)
        require(len(g9["verts"]) == 90, "X_9 order != 90")
        require(all(len(nb) == 5 for nb in g9["adj"]), "X_9 not 5-regular")
        verify_sl2_frob_on_paley_truncation(g9, 3, 2)
        fib9 = recover_fibers_from_triangles(g9["adj"])
        require(len(fib9) == 10 and all(len(c) == 9 for c in fib9), "X_9 fiber recovery fail")
        _ub9, _st9, aut9 = wl1_automorphism_order(g9["adj"])
        require(aut9 == 720, "|Aut(X_9)| != 720")

        if probe == "ALL":
            g13 = build_paley_truncation_graph(13, 1)
            require(len(g13["verts"]) == 182 and all(len(nb) == 7 for nb in g13["adj"]), "X_13")
            verify_sl2_frob_on_paley_truncation(g13, 13, 1)
            fib13 = recover_fibers_from_triangles(g13["adj"])
            require(len(fib13) == 14 and all(len(c) == 13 for c in fib13), "X_13 fibers")
            _ub13, _st13, aut13 = wl1_automorphism_order(g13["adj"])
            require(aut13 == 1092, "|Aut(X_13)| != 1092")

            g25 = build_paley_truncation_graph(5, 2)
            require(len(g25["verts"]) == 650 and all(len(nb) == 13 for nb in g25["adj"]), "X_25")
            fib25 = recover_fibers_from_triangles(g25["adj"])
            require(len(fib25) == 26 and all(len(c) == 25 for c in fib25), "X_25 fibers")

        for p_ag, f_ag in ((2, 2), (3, 2)):
            perms_ag, q_ag = build_agl1_prime_power(p_ag, f_ag)
            sharply_2trans_group_audit(perms_ag, q_ag)

        prime_targets = (
            (13, 17, 29, 37, 41, 53, 61, 73, 89, 97, 101, 109,
             113, 137, 149, 157, 173, 181, 193, 197, 229, 233, 241, 257)
            if probe == "ALL"
            else (13, 17, 29)
        )
        for p_pr in prime_targets:
            cyc_p = paley_prime_two_rotation_cycle(p_pr)
            require(len(cyc_p) == p_pr * (p_pr + 1), "Paley prime cycle length mismatch")
        summary["paley_primes_checked"] = len(prime_targets)

    # 5. Target B §3 — PSL_2(11/13/17) 6 cubic non-Cayley coset graphs:
    if probe in ("ALL", "B2"):
        psl_systems = {}
        specs_to_run = PSL2_CUBIC_SPECS if probe == "ALL" else PSL2_CUBIC_SPECS[:1]
        expected_inv = {11: (55, 6), 13: (91, 6), 17: (153, 8)}
        for p_psl, v_exp, s_trip, aut_exp, w16_exp, st_idx, hc_hex in specs_to_run:
            if p_psl not in psl_systems:
                sys_d = build_psl2_coset_system(p_psl)
                inv_c, fix_c = expected_inv[p_psl]
                require(sys_d["inv_count"] == inv_c, "PSL_2 involution count mismatch")
                require(
                    sys_d["min_fixed"] == fix_c and sys_d["max_fixed"] == fix_c,
                    "PSL_2 involution fixed-coset count mismatch",
                )
                psl_systems[p_psl] = sys_d
            adj_c = build_psl2_cubic_graph(psl_systems[p_psl], s_trip)
            require(len(adj_c) == v_exp, "PSL_2 cubic vertex count mismatch")
            w16 = closed_walks_root(adj_c, 16)
            require(w16 == w16_exp, "PSL_2 cubic 16-step closed walks mismatch")
            ub_st, ex_st, ex_aut = wl1_automorphism_order(adj_c)
            require(ub_st == 2 and ex_st == 2 and ex_aut == aut_exp, "PSL_2 Aut mismatch")
            cyc_c = unpack_and_check_cubic_hc(adj_c, st_idx, hc_hex)
            require(len(cyc_c) == v_exp, "PSL_2 cubic HC check failed")
        summary["psl2_graphs_checked"] = len(specs_to_run)

    # 6. Target B §4 — D_{2m} non-abelian normal covering tree-switching:
    if probe in ("ALL", "B3"):
        m_list = (3, 4, 5, 8) if probe == "ALL" else (3, 4)
        for m_val in m_list:
            n1 = apply_covering_tree_switches(
                m_val,
                4,
                (1, 0),
                [(0, (0, 1))],
                [(0, (0, 0), (0, 1))],
            )
            require(n1 == 8 * m_val, "D_{2m} Example 1 covering cycle length mismatch")

            r_el = (1, 0)
            ri_el = d2m_inv(r_el, m_val)
            s_el = (0, 1)
            spares2 = [(0, r_el), (0, ri_el), (1, r_el), (1, ri_el), (2, s_el)]
            switches2 = []
            for j in range(m_val - 1):
                pos_rot = j & 1
                switches2.append((pos_rot, (j, 0), r_el))
                switches2.append((pos_rot, ((j + 1) % m_val, 1), r_el))
            switches2.append((2, (m_val - 1, 0), s_el))
            n2 = apply_covering_tree_switches(m_val, 4, (0, 0), spares2, switches2)
            require(n2 == 8 * m_val, "D_{2m} Example 2 covering cycle length mismatch")

    return summary


# Each mutation splits old_frag into (old_lhs, old_rhs) so src_text.count(old_frag) == 1
# literally holds on the ENTIRE source file as well as inside # === CORE ===!
MUTATION_SPECS = (
    # Module A1: F_p rank, ceiling division, Theorem A stats, sharpness, 104-rectangles
    (
        "MUT01_ceil_div_off_by_one",
        "A1",
        ("return (num + ", "den - 1) // den"),
        "return (num + den - 2) // den",
    ),
    (
        "MUT02_mat_rank_inv_exponent",
        "A2_CIRC",
        ("inv_p = pow(mat[r_idx][col], ", "p - 2, p)"),
        "inv_p = pow(mat[r_idx][col], p - 1, p)",
    ),
    (
        "MUT03_mat_rank_elim_sign",
        "A2_CIRC",
        ("mat[r][c] = (mat[r][c] - ", "fac * mat[r_idx][c]) % p"),
        "mat[r][c] = (mat[r][c] + fac * mat[r_idx][c]) % p",
    ),
    (
        "MUT04_thmA_d_dim_formula",
        "A1",
        ("d_dim = w_dim - ", "rank_b_on_w"),
        "d_dim = w_dim + rank_b_on_w",
    ),
    (
        "MUT05_thmA_budget_formula",
        "A1",
        ("budget = ceil_div_int(e_dim - k, n) + ", "r_sum + ceil_div_int(f_dim - k, n)"),
        "budget = ceil_div_int(e_dim - k, n) + r_sum + ceil_div_int(f_dim, n) + 2",
    ),
    (
        "MUT06_sharp_tuple_enum_bound",
        "A1",
        ("if ce + r_sum + ", "cf <= n:"),
        "if ce + r_sum + cf < n:",
    ),
    (
        "MUT07_sharp_realization_transpose",
        "A1",
        ("a_terms.append(", "transpose_flat(n, a_mat))"),
        "a_terms.append([0] * (n * n))",
    ),
    (
        "MUT08_synthetic_47_budget",
        "A1",
        ("budget = ceil_div_int(2 - 1, 4) + ", "r0 + ceil_div_int(1 - 1, 4)"),
        "budget = ceil_div_int(1 - 1, 4) + r0 + ceil_div_int(1 - 1, 4)",
    ),
    (
        "MUT09_rect104_surv_mask",
        "A1",
        ("surv_mask = ", "act_b & act_c"),
        "surv_mask = act_b | act_c",
    ),
    (
        "MUT10_rect104_k0_complement",
        "A1",
        ("k0_mask = ", "(~cols_e) & 0xF"),
        "k0_mask = cols_e & 0xF",
    ),
    # Module A2: Upstream tensor check, Khatri-Rao, 3+3 circuits, Koszul, Jacobian lifts
    (
        "MUT11_dps48_upstream_scale",
        "A1",
        ("require(v_dps == 512 * tgt, ", '"DPS48 upstream 4096-entry identity fail")'),
        'require(v_dps == 256 * tgt, "DPS48 upstream 4096-entry identity fail")',
    ),
    (
        "MUT12_khatri_rao_kronecker",
        "A2_CIRC",
        ("[((terms_u[t][i] % p) * ", "(terms_v[t][j] % p)) % p for t in range(m)]"),
        "[((terms_u[t][i] % p) + (terms_v[t][j] % p)) % p for t in range(m)]",
    ),
    (
        "MUT13_proj_vec_5bit_norm",
        "A2_CIRC",
        ("nv = (vec[idx] * ", "inv_lead) % p"),
        "nv = vec[idx] % p",
    ),
    (
        "MUT14_circuits_disjoint_ray_check",
        "A2_CIRC",
        ("if (omask & ", "mask) == 0:"),
        "if (omask & mask) != 0:",
    ),
    (
        "MUT15_circuits_minimality_sieve",
        "A2_CIRC",
        ("if (small & ", "mask) == small:"),
        "if (small & mask) == mask:",
    ),
    (
        "MUT16_koszul_skew_sign",
        "A2_CIRC",
        ("row = [0] * 16 + [mc[i][j] for j in range(16)] + ", "[(-mb[i][j]) % p for j in range(16)]"),
        "row = [0] * 16 + [mc[i][j] for j in range(16)] + [mb[i][j] % p for j in range(16)]",
    ),
    (
        "MUT17_f2_jacobian_residual_div2",
        "A2_JAC",
        ("r1 = ((tgt - ", "s_val) // 2) & 1"),
        "r1 = ((tgt - s_val) // 2) ^ 1",
    ),
    (
        "MUT18_f3_jacobian_bitboard_add",
        "A2_JAC",
        ("nrp = (rp & ~xz) | ", "(xp & ~az) | (rn & xn)"),
        "nrp = (rp & ~xz) | (xp & ~az)",
    ),
    # Module B1: GF(q), Paley port coord, triangle recovery, sharp 2-trans, 2-rotation
    (
        "MUT19_paley_port_coord_diff",
        "B1",
        ("diff = sub_t", "[y][x]"),
        "diff = sub_t[y][0]",
    ),
    (
        "MUT20_triangle_fiber_recovery",
        "B1",
        ("if len(su & ", "adj_sets[v]) > 0:"),
        "if len(su & adj_sets[v]) == 0:",
    ),
    (
        "MUT21_sharp_2trans_fix1_count",
        "B1",
        ("require(fix1_cnt == n * (n - 2), ", '"Fixed-1 count != n(n-2)")'),
        'require(fix1_cnt == n * (n - 1), "Fixed-1 count != n(n-2)")',
    ),
    (
        "MUT22_paley_2rot_progression_dir",
        "B1",
        ("local_coords = [((c_in - ", "k * delta) % p) for k in range(p)]"),
        "local_coords = [((c_in + k * delta) % p) for k in range(p)]",
    ),
    (
        "MUT23_paley_2rot_suffix_reversal",
        "B1",
        ("+ list(range(s_piv - 1, ", "1, -1))"),
        "+ list(range(2, s_piv))",
    ),
    # Module B2: PSL_2(p) matrix multiplication, cosets, walks16, 1-WL, cubic HC decoder
    (
        "MUT24_psl2_mul_entry_bc",
        "B2",
        ("(a1 * a2 + ", "b1 * c2) % p,"),
        "(a1 * a2 - b1 * c2) % p,",
    ),
    (
        "MUT25_psl2_coset_h_rep",
        "B2",
        ("h_el = psl2_canon(", "(0, 1, p - 1, 0), p)"),
        "h_el = psl2_canon((0, 1, 1, 0), p)",
    ),
    (
        "MUT26_closed_walks_step_accum",
        "B2",
        ("nxt[w] ", "+= val"),
        "nxt[w] = val",
    ),
    (
        "MUT27_wl1_aut_order_orbit_mul",
        "B2",
        ("return ub_stab, exact_stab, ", "exact_stab * n_v"),
        "return ub_stab, exact_stab, exact_stab * (n_v // 2)",
    ),
    (
        "MUT28_cubic_hc_bit_extract",
        "B2",
        ("bit = (raw[(k - 1) >> 3] >> ", "(7 - ((k - 1) & 7))) & 1"),
        "bit = ((raw[(k - 1) >> 3] >> (7 - ((k - 1) & 7))) & 1) ^ 1",
    ),
    # Module B3: D_{2m} non-abelian multiplication & covering tree switches
    (
        "MUT29_d2m_semidirect_sign",
        "B3",
        ("sign = -1 if ", "e1 == 1 else 1"),
        "sign = 1",
    ),
    (
        "MUT30_covering_switch_cross_pair",
        "B3",
        ("new1 = (uk, vks) if ", "uk < vks else (vks, uk)"),
        "new1 = (uk, uks) if uk < uks else (uks, uk)",
    ),
)


def run_mutation_suite(src_text):
    core_start = src_text.find("# === CORE MATHEMATICAL PRODUCTION KERNELS ===")
    core_end = src_text.find("# === END CORE ===")
    require(0 <= core_start < core_end, "Core boundary markers missing")
    core_slice = src_text[core_start:core_end]
    require(len(MUTATION_SPECS) >= 24, "Fewer than 24 mutations configured")

    killed = 0
    for mut_id, probe_mod, old_parts, new_frag in MUTATION_SPECS:
        old_frag = old_parts[0] + old_parts[1]
        require(old_frag != new_frag, "Identity mutation forbidden: " + mut_id)
        require(
            src_text.count(old_frag) == 1 and core_slice.count(old_frag) == 1,
            "Mutation anchor not unique inside CORE: " + mut_id,
        )
        mut_src = src_text.replace(old_frag, new_frag, 1)
        code_obj = compile(mut_src, "<mutation:" + mut_id + ">", "exec")
        ns = {"__name__": "__mutation__"}
        exec(code_obj, ns)
        caught = False
        try:
            ns["run_core_assertions"](probe=probe_mod)
        except ns["AuditCheckError"]:
            caught = True
        require(caught, "SURVIVING MUTATION: " + mut_id)
        killed += 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    self_path = Path(__file__).resolve()
    raw_bytes = self_path.read_bytes()
    require(not raw_bytes.startswith(b"\xef\xbb\xbf"), "UTF-8 BOM forbidden")
    require(b"\r" not in raw_bytes, "CR/CRLF line endings forbidden")
    for idx, line in enumerate(raw_bytes.split(b"\n"), 1):
        require(len(line) <= 240, "Line exceeds 240 UTF-8 bytes at line " + str(idx))

    src_text = raw_bytes.decode("utf-8")
    summary = run_core_assertions(probe="ALL")
    killed = run_mutation_suite(src_text)
    self_sha = hashlib.sha256(raw_bytes).hexdigest()

    print("s16_lovasz_aud independent audit VERIFICATION: PASS")
    print("TARGET_A_THM_A_SHARP_COUNTS: 20/86/312 | NEG_CONTROLS_47: (73,52,19)&(71,46,44)->5>4")
    print("TARGET_A_RECT104: AT47=1711/134 | STRASSEN49=2276/108 | DPS48=0/0")
    print(
        "TARGET_A_THM_B_DPS48: KR=48/48/48 | F3_F5_BAD6="
        + str(summary["dps48_bad32"])
        + "/32_KOSZUL_RANK_12"
    )
    print(
        "TARGET_A_JACOBIAN_LIFTS: AT47="
        + str(summary["at47_rank_j"])
        + "/139/MOD4_OBSTRUCTED | DPS48="
        + str(summary["dps48_rank_j"])
        + "/151/MOD9_UNOBSTRUCTED"
    )
    print(
        "TARGET_B_PALEY_TRUNCATION: X9_AUT=720 | X13_AUT=1092 | PRIMES_2ROT="
        + str(summary["paley_primes_checked"])
        + "/24_UPTO_257"
    )
    print(
        "TARGET_B_PSL2_CUBIC_AND_D2M: PSL2_GRAPHS="
        + str(summary["psl2_graphs_checked"])
        + "/6_NONCAYLEY_HC_VERIFIED | D2M_SWITCHES=m3_4_5_8_PASS"
    )
    print(
        "PRODUCTION_MUTATIONS_KILLED: "
        + str(killed)
        + "/"
        + str(len(MUTATION_SPECS))
        + " | SCRIPT_BYTES: "
        + str(len(raw_bytes))
    )
    _ = self_sha


if __name__ == "__main__":
    main()
