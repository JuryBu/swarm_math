"""Independent exact verifier for ICM 2026 Avni-Meiri Q4.7 (p. 183) linear-rank counterexample."""
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def ipow(base, exp):
    out = 1
    for _ in range(exp):
        out *= base
    return out


def bareiss_det(mat):
    n = len(mat)
    a = [list(row) for row in mat]
    sign = 1
    prev = 1
    for k in range(n):
        piv = None
        for i in range(k, n):
            if a[i][k] != 0:
                piv = i
                break
        if piv is None:
            return 0
        if piv != k:
            a[k], a[piv] = a[piv], a[k]
            sign = -sign
        pk = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = a[i][j] * pk - a[i][k] * a[k][j]
                q, rem = divmod(num, prev)
                require(rem == 0, "bareiss_exact")
                a[i][j] = q
            a[i][k] = 0
        prev = pk
    return sign * a[n - 1][n - 1]


def mat_rank_int(mat):
    # Exact rank over Q via fraction-free row reduction
    n = len(mat)
    m = len(mat[0])
    a = [list(row) for row in mat]
    r = 0
    for col in range(m):
        piv = None
        for i in range(r, n):
            if a[i][col] != 0:
                piv = i
                break
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        pk = a[r][col]
        for i in range(r + 1, n):
            if a[i][col] != 0:
                f = a[i][col]
                a[i] = [a[i][j] * pk - f * a[r][j] for j in range(m)]
        r += 1
    return r


def sub_id(mat, scale=1):
    n = len(mat)
    return [[mat[i][j] - (scale if i == j else 0) for j in range(n)] for i in range(n)]


def block_diag(blocks):
    total = sum(len(b) for b in blocks)
    out = [[0] * total for _ in range(total)]
    off = 0
    for b in blocks:
        k = len(b)
        for i in range(k):
            for j in range(k):
                out[off + i][off + j] = b[i][j]
        off += k
    return out


def b_block(m):
    return [[1 + m * m, m], [m, 1]]


def t_block(m):
    return [[1, m, 0], [0, 1, m], [-m, 0, 1 + m * m * m]]


def check_sl_sp():
    sl_cnt = 0
    sp_cnt = 0
    ms = (1, 2, 3, 4, 7, 12)
    for n in range(3, 13):
        g = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
        g[0][1] = 1
        require(bareiss_det(g) == 1 and mat_rank_int(sub_id(g)) == 1, "sl_gen")
        for m in ms:
            q, rem = divmod(n, 2)
            blocks = [b_block(m) for _ in range(q)] if rem == 0 else (
                [b_block(m) for _ in range(q - 1)] + [t_block(m)]
            )
            a = block_diag(blocks)
            require(bareiss_det(a) == 1, "sl_det")
            for i in range(n):
                for j in range(n):
                    require((a[i][j] - (1 if i == j else 0)) % m == 0, "sl_cong")
            d_sub = bareiss_det(sub_id(a))
            want_sign = (-1) if ((q if rem == 0 else q) % 2 == 1) else 1
            require(d_sub == want_sign * ipow(m, n), "sl_sub_det")
            require(mat_rank_int(sub_id(a)) == n, "sl_rank")
            sl_cnt += 1
    j2 = [[0, 1], [-1, 0]]
    for n in range(2, 9):
        g = block_diag([[[1, 1], [0, 1]]] + [[[1, 0], [0, 1]] for _ in range(n - 1)])
        require(mat_rank_int(sub_id(g)) == 1, "sp_gen")
        for m in ms:
            b = b_block(m)
            # Check b^T J2 b == J2
            for r_i in range(2):
                for c_j in range(2):
                    val = sum(b[p][r_i] * j2[p][q] * b[q][c_j] for p in range(2) for q in range(2))
                    require(val == j2[r_i][c_j], "sp_form")
            a = block_diag([b for _ in range(n)])
            for i in range(2 * n):
                for j in range(2 * n):
                    require((a[i][j] - (1 if i == j else 0)) % m == 0, "sp_cong")
            want = ipow(-m * m, n)
            require(bareiss_det(sub_id(a)) == want and mat_rank_int(sub_id(a)) == 2 * n, "sp_rank")
            sp_cnt += 1
    return sl_cnt, sp_cnt


def cliff_mul_mon(m1, m2):
    # Ordered bitmask Clifford multiplication with e_i^2 = -1 and e_i e_j = -e_j e_i
    sign = 1
    # Count inversions where bit i in m1 > bit j in m2
    tmp = m2
    while tmp:
        lsb = tmp & -tmp
        # Bits in m1 strictly greater than lsb
        higher = m1 & (~((lsb << 1) - 1))
        x = higher
        while x:
            x &= x - 1
            sign = -sign
        tmp ^= lsb
    # Shared bits contribute e_i^2 = -1 each
    shared = m1 & m2
    while shared:
        shared &= shared - 1
        sign = -sign
    return m1 ^ m2, sign


def cliff_mul(a, b):
    out = {}
    for m1, c1 in a.items():
        if c1 == 0:
            continue
        for m2, c2 in b.items():
            if c2 == 0:
                continue
            m3, s = cliff_mul_mon(m1, m2)
            nv = out.get(m3, 0) + s * c1 * c2
            if nv == 0:
                out.pop(m3, None)
            else:
                out[m3] = nv
    return out


def cliff_rev(a):
    out = {}
    for m, c in a.items():
        # Count bits k; reversal sign is (-1)^(k*(k-1) over 2)
        k = 0
        x = m
        while x:
            x &= x - 1
            k += 1
        sgn = -1 if (((k * (k - 1)) >> 1) & 1) else 1
        out[m] = sgn * c
    return out


def gauss_pow(a, b, e):
    ra, rb = 1, 0
    for _ in range(e):
        ra, rb = ra * a - rb * b, ra * b + rb * a
    return ra, rb


def check_spin():
    spin_cnt = 0
    # Verify generator g = (4 + 3 e1 e2) over 5 has vector displacement rank 2
    # Scaled by 25: R = [[7, -24], [24, 7]], R - 25 I = [[-18, -24], [24, -18]]
    r_g_sub = [[-18, -24], [24, -18]]
    require(bareiss_det(r_g_sub) == 900 and mat_rank_int(r_g_sub) == 2, "spin_gen")

    # Minimal multiplicative orders L of (4 + 3i) over 5 in (Z mod M)[i] and chosen positive t for 2|b| < a
    mod_cases = (1, 2, 3, 4, 8, 9)
    for m_val in mod_cases:
        l_ord = 1
        while True:
            pa, pb = gauss_pow(4, 3, l_ord)
            d_l = ipow(5, l_ord)
            if (pa - d_l) % m_val == 0 and pb % m_val == 0:
                break
            l_ord += 1
            require(l_ord <= 50, "order_bound")
        # Find positive t with a > 0, b != 0, 2|b| < a (rational certificate for |theta| < 1 over 2)
        ba, bb = gauss_pow(4, 3, l_ord)
        t_sel = None
        ca, cb = 1, 0
        for t in range(1, 25):
            ca, cb = ca * ba - cb * bb, ca * bb + cb * ba
            if ca > 0 and cb != 0 and 2 * abs(cb) < ca:
                t_sel = t
                break
        require(t_sel is not None, "angle_bound")
        a_int, b_int = ca, cb
        d_int = ipow(5, l_ord * t_sel)
        require(a_int * a_int + b_int * b_int == d_int * d_int, "pythag_norm")
        require((a_int - d_int) % m_val == 0 and b_int % m_val == 0, "gauss_cong")

        # Exact 2x2 scaled rotation block D2 * R = [[a^2 - b^2, -2ab], [2ab, a^2 - b^2]]
        d2 = d_int * d_int
        c_rot = a_int * a_int - b_int * b_int
        s_rot = 2 * a_int * b_int
        rot2 = [[c_rot, -s_rot], [s_rot, c_rot]]
        require(bareiss_det(sub_id(rot2, d2)) == 4 * b_int * b_int * d2, "rot2_det")

        for n in range(3, 9):
            # Build exact scaled Clifford product A_scaled = prod_{j=0}^{n-1} (a + b e_{2j} e_{2j+1})
            # Scaling factor is d_int^n
            a_cliff = {0: 1}
            for j in range(n):
                e_pair = (1 << (2 * j)) | (1 << (2 * j + 1))
                a_cliff = cliff_mul(a_cliff, {0: a_int, e_pair: b_int})
            dn = ipow(d_int, n)
            # 1) Full Clifford norm identity: A_scaled * rev(A_scaled) == d^(2n)
            prod_norm = cliff_mul(a_cliff, cliff_rev(a_cliff))
            require(prod_norm == {0: dn * dn}, "spin_norm")
            # 2) Full Clifford congruence mod M (including even M without dividing by 2)
            for mask, coeff in a_cliff.items():
                want_c = dn if mask == 0 else 0
                require((coeff - want_c) % m_val == 0, "spin_cliff_cong")
            # 3) Exact conjugation on all 2n basis vectors: d^2 * A_scaled * e_j == (d^2 pi(A) e_j) * A_scaled
            for j in range(n):
                e_even = 1 << (2 * j)
                e_odd = 1 << (2 * j + 1)
                lhs0 = {k: d2 * v for k, v in cliff_mul(a_cliff, {e_even: 1}).items()}
                rhs0 = cliff_mul({e_even: c_rot, e_odd: s_rot}, a_cliff)
                require(lhs0 == rhs0, "spin_action_even")
                lhs1 = {k: d2 * v for k, v in cliff_mul(a_cliff, {e_odd: 1}).items()}
                rhs1 = cliff_mul({e_even: -s_rot, e_odd: c_rot}, a_cliff)
                require(lhs1 == rhs1, "spin_action_odd")
            spin_cnt += 1
    return spin_cnt


def check_core():
    sl_cnt, sp_cnt = check_sl_sp()
    spin_cnt = check_spin()
    require((sl_cnt, sp_cnt, spin_cnt) == (60, 42, 36), "case_counts")
    return sl_cnt, sp_cnt, spin_cnt


MUTANTS = [
    ("return [[1 + m * m, m], [m, 1]]", "return [[1 - m * m, m], [m, 1]]"),
    ("return [[1, m, 0], [0, 1, m], [-m, 0, 1 + m * m * m]]",
     "return [[1, m, 0], [0, 1, m], [m, 0, 1 + m * m * m]]"),
    ("g[0][1] = 1", "g[0][1] = 0"),
    ("if ca > 0 and cb != 0 and 2 * abs(cb) < ca:", "if ca > 0 and cb != 0 and 2 * abs(cb) < 0:"),
    ("e_pair = (1 << (2 * j)) | (1 << (2 * j + 1))", "e_pair = (1 << j) | (1 << (j + 1))"),
    ("c_rot = a_int * a_int - b_int * b_int", "c_rot = a_int * a_int + b_int * b_int"),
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
                                   capture_output=True, timeout=60)
                require((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""),
                        "survivor_" + str(idx))
            killed += 1
    print("ICM 2026 Avni-Meiri Q4.7 counterexample OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
