"""Independent exact integer verifier for Question 23 on the ternary RFRS tree group G_3 (arXiv 2612.40770v1)."""
from functools import lru_cache
from itertools import combinations, product
from math import gcd
import os
import pathlib
import subprocess
import sys
import tempfile


def require(cond, tag):
    if not cond:
        raise ValueError("FAIL:" + tag)


def red(seq):
    buf = []
    for x in seq:
        if buf and buf[-1] == -x:
            buf.pop()
        else:
            buf.append(x)
    return tuple(buf)


def inv(w):
    return tuple(-x for x in reversed(w))


def power(w, e):
    base = w if e >= 0 else inv(w)
    return red(base * abs(e))


BASE = {
    1: (0, ((1,), (2,), ())),
    2: (1, ((), (2,), (3,))),
    3: (0, ((1,), (), (3,))),
}


def split_word(w):
    s = 0
    q = [(), (), ()]
    for x in w:
        r, c = BASE[abs(x)]
        if x < 0:
            c = tuple(inv(c[(j - r) % 3]) for j in range(3))
            r = -r
        q = [red(q[i] + c[(i + s) % 3]) for i in range(3)]
        s = (s + r) % 3
    return s, tuple(q)


def ab(w):
    return tuple(w.count(i) - w.count(-i) for i in (1, 2, 3))


def phi(w):
    r, s = split_word(w)
    require(r == 0, "domain_phi")
    return tuple(k for u in s for k in ab(u))


@lru_cache(None)
def letter_perm(x, d):
    if d == 0:
        return (0,)
    if x < 0:
        p = letter_perm(-x, d)
        invp = [0] * len(p)
        for i, j in enumerate(p):
            invp[j] = i
        return tuple(invp)
    if x == 0:
        return tuple(range(pow(3, d)))
    sec = ((1, 2, 0), (0, 2, 3), (1, 0, 3))[x - 1]
    n_sub = pow(3, d - 1)
    shift = 1 if x == 2 else 0
    return tuple(((i + shift) % 3) * n_sub + k for i in range(3) for k in letter_perm(sec[i], d - 1))


def finite_action(w, d):
    p = list(range(pow(3, d)))
    for x in w:
        q = letter_perm(x, d)
        p = [q[j] for j in p]
    return p


def eye(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def tr(mat):
    return [list(t) for t in zip(*mat)]


def mat_mul(a_mat, b_mat):
    return [[sum(a * b for a, b in zip(u, v)) for v in zip(*b_mat)] for u in a_mat]


def det(mat):
    if not mat:
        return 1
    b_mat = [list(r) for r in mat]
    n = len(b_mat)
    sgn = 1
    piv = 1
    for k in range(n - 1):
        h = next((i for i in range(k, n) if b_mat[i][k]), None)
        if h is None:
            return 0
        if h != k:
            b_mat[k], b_mat[h] = b_mat[h], b_mat[k]
            sgn = -sgn
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = b_mat[k][k] * b_mat[i][j] - b_mat[i][k] * b_mat[k][j]
                q_val, rem = divmod(num, piv)
                require(rem == 0, "bareiss_exact")
                b_mat[i][j] = q_val
            b_mat[i][k] = 0
        piv = b_mat[k][k]
    return sgn * b_mat[-1][-1]


def smith(mat):
    d_mat = [list(r) for r in mat]
    m_rows = len(d_mat)
    n_cols = len(d_mat[0])
    u_mat = eye(m_rows)
    v_mat = eye(n_cols)

    def row_swap(i, j):
        for x in (d_mat, u_mat):
            x[i], x[j] = x[j], x[i]

    def col_swap(i, j):
        for x in (d_mat, v_mat):
            for z in x:
                z[i], z[j] = z[j], z[i]

    def row_add(i, j, q):
        for x in (d_mat, u_mat):
            x[i] = [a + q * b for a, b in zip(x[i], x[j])]

    def col_add(i, j, q):
        for x in (d_mat, v_mat):
            for z in x:
                z[i] += q * z[j]

    diag = []
    for k in range(min(m_rows, n_cols)):
        nz = [(abs(d_mat[i][j]), i, j) for i in range(k, m_rows) for j in range(k, n_cols) if d_mat[i][j]]
        if not nz:
            break
        _, i_p, j_p = min(nz)
        row_swap(k, i_p)
        col_swap(k, j_p)
        while True:
            if d_mat[k][k] < 0:
                row_add(k, k, -2)
            t = next((i for i in range(k + 1, m_rows) if d_mat[i][k]), None)
            if t is not None:
                q_val = divmod(d_mat[t][k], d_mat[k][k])[0]
                row_add(t, k, -q_val)
                if d_mat[t][k]:
                    row_swap(k, t)
                continue
            s = next((j for j in range(k + 1, n_cols) if d_mat[k][j]), None)
            if s is not None:
                q_val = divmod(d_mat[k][s], d_mat[k][k])[0]
                col_add(s, k, -q_val)
                if d_mat[k][s]:
                    col_swap(k, s)
                continue
            off = next(
                (i for i in range(k + 1, m_rows) for j in range(k + 1, n_cols) if d_mat[i][j] % d_mat[k][k]),
                None,
            )
            if off is None:
                break
            row_add(k, off, 1)
        diag.append(d_mat[k][k])

    require(abs(det(u_mat)) == 1 and abs(det(v_mat)) == 1, "smith_unimodular")
    require(mat_mul(mat_mul(u_mat, mat), v_mat) == d_mat, "smith_uav")
    require(
        all(
            d_mat[i][j] == (diag[i] if i == j and i < len(diag) else 0)
            for i in range(m_rows)
            for j in range(n_cols)
        ),
        "smith_diag",
    )
    require(
        all(x > 0 for x in diag) and all(y % x == 0 for x, y in zip(diag, diag[1:])),
        "smith_divisibility",
    )
    return diag, [list(col) for col in zip(*v_mat)][len(diag):]


def minor(mat, rows, cols):
    return det([[mat[i][j] for j in cols] for i in rows])


def check_core():
    a, b, c = (1,), (2,), (3,)

    def conj_b(k, w):
        return red(power(b, k) + w + power(b, -k))

    gens = [conj_b(k, w) for w in (a, c) for k in range(3)] + [power(b, 3)]
    expected = [
        (1, 0, 0, 0, 1, 0, 0, 0, 0),
        (0, 1, 0, 0, 0, 0, 1, 0, 0),
        (0, 0, 0, 1, 0, 0, 0, 1, 0),
        (1, 0, 0, 0, 0, 0, 0, 0, 1),
        (0, 0, 0, 0, 0, 1, 1, 0, 0),
        (0, 0, 1, 1, 0, 0, 0, 0, 0),
        (0, 1, 1, 0, 1, 1, 0, 1, 1),
    ]
    require(split_word(inv(b)) == (2, ((-3,), (), (-2,))), "b_inverse")
    require(split_word(b * 2) == (2, ((2,), (2, 3), (3,))), "b_square")
    require(split_word(b * 3) == (0, ((2, 3), (2, 3), (3, 2))), "b_cube")
    p_mat = [phi(w) for w in gens]
    require(p_mat == expected, "schreier_images")

    m_mat = [[1, 0, 1], [1, 1, 0], [0, 1, 1]]
    t_mat = [[1, 1, -1], [-1, 1, 1], [1, -1, 1]]
    require(mat_mul(m_mat, t_mat) == [[2, 0, 0], [0, 2, 0], [0, 0, 2]], "m_inverse")
    for n_len in range(4):
        for w in product((1, -1, 2, -2, 3, -3), repeat=n_len):
            s_val, q_sec = split_word(w)
            s_vec = [sum(z) for z in zip(*(ab(v) for v in q_sec))]
            require(mat_mul(m_mat, [[z] for z in ab(w)]) == [[z] for z in s_vec], "exp_transport")
            require(s_val == ab(w)[1] % 3, "root_shift")

    snf_p, _ = smith(p_mat)
    require(snf_p == [1, 1, 1, 1, 1, 1, 2], "p_snf")
    lead = minor(p_mat, range(7), range(7))
    require(abs(lead) == 2, "leading_minor")
    d7 = 0
    for cols in combinations(range(9), 7):
        d7 = gcd(d7, minor(p_mat, range(7), cols))
    require(d7 == 2, "gcd_max_minors")

    ann = ((1, 1, 0, 0, -1, 1, -1, 0, -1), (-1, 0, -1, 1, 1, 0, 0, -1, 1))
    require(smith(ann)[0] == [1, 1] and mat_mul(p_mat, tr(ann)) == [[0, 0]] * 7, "annihilator")
    sat_wit = [[-1, 1, 1, 0, 0, 0, 0, 0, 0]]
    require(
        mat_mul(sat_wit, tr(ann)) == [[0, 0]]
        and sum(sat_wit[0]) % 2 == 1
        and all(sum(r) % 2 == 0 for r in p_mat),
        "parity_witness",
    )

    d_vec = (-2, 2, 2)
    c_rows = []
    coords = []
    for slot in range(3):
        z_mat = [[r[j] for j in range(9) if divmod(j, 3)[0] != slot] for r in p_mat]
        _, ker = smith(tr(z_mat))
        require(len(ker) == 1, "slot_kernel_rank")
        z_vec = ker[0]
        sign = 1 if z_vec[-1] > 0 else -1
        z_vec = [val * sign for val in z_vec]
        img = mat_mul([z_vec], p_mat)[0]
        require(img == [d_vec[j % 3] if divmod(j, 3)[0] == slot else 0 for j in range(9)], "slot_img")
        c_rows.append(z_vec)
        coords.append(img)

    c1, c2, c3 = c_rows
    require(c1 == [-1, 1, -1, -1, -1, 1, 1], "c1_coeffs")
    require(c2 == [1, -1, -1, -1, 1, -1, 1] and c3 == [-1, -1, 1, 1, -1, -1, 1], "c2_c3_coeffs")
    snf_c, _ = smith(c_rows)
    require(snf_c == [1, 2, 2], "rigid_quotient_snf")
    h_sat = [c1, [divmod(y - x, 2)[0] for x, y in zip(c1, c3)], [divmod(y - x, 2)[0] for x, y in zip(c1, c2)]]
    require(minor(h_sat, range(3), (6, 3, 0)) == 1, "saturation_minor")

    g0 = red(x for w, e in zip(gens, c1) for x in power(w, e))
    require(g0 == (-1, 2, 1, 2, -1, -2, -2, -3, 2, -3, 2, 3, 2), "g0_word")
    r0, q0 = split_word(g0)
    wanted = ((-1, 2, -1, 2, 3, 3), (3, -1, -3, 1), (3, 1, -2, -3, -1, 2))
    require((r0, q0) == (0, wanted), "g0_sections")
    require(ab(g0) == (-1, 3, -1) and [ab(u) for u in q0] == [d_vec, (0, 0, 0), (0, 0, 0)], "g0_ab")

    moved = []
    for depth in range(1, 7):
        n_sub = pow(3, depth - 1)
        perm = finite_action(g0, depth)
        sub_perms = [finite_action(u, depth - 1) for u in wanted]
        require(perm == [i * n_sub + y for i in range(3) for y in sub_perms[i]], "leaf_crosscheck")
        require(sorted(perm) == list(range(3 * n_sub)), "leaf_bijection")
        moved.append(sum(1 for idx, val in enumerate(perm) if val != idx))
    require(moved == [0, 3, 15, 48, 147, 447], "moved_fingerprint")

    for w in gens + [inv(g0), (-2, 1, 3, -2, 1)]:
        top, sec = split_word(w)
        for depth in range(1, 5):
            n_sub = pow(3, depth - 1)
            require(
                finite_action(w, depth)
                == [((i + top) % 3) * n_sub + y for i in range(3) for y in finite_action(sec[i], depth - 1)],
                "wreath_composite",
            )

    comm_ab = (-1, -2, 1, 2)
    require(finite_action(comm_ab, 1) == [0, 1, 2] and finite_action(comm_ab, 2) != list(range(9)), "domain_wit")

    def comm(x, y):
        return red(inv(x) + inv(y) + x + y)

    lift_cases = [
        (c, conj_b(-1, c), comm(a, c)),
        (a, conj_b(1, a), comm(a, b)),
        (conj_b(1, a), conj_b(-1, c), comm(b, c)),
    ]
    for x_w, y_w, z_w in lift_cases:
        require(split_word(comm(x_w, y_w)) == (0, (z_w, (), ())), "lem22_lifts")

    e_vec = [-1, 3, -1]
    require(mat_mul(m_mat, [[k] for k in e_vec]) == [[j] for j in d_vec], "collapse_transform")
    for j_slot, k_slot in product(range(3), repeat=2):
        s_sum = [sum(coords[k_slot][i::3]) for i in range(3)]
        require(s_sum == list(d_vec) and abs(det([[d_vec[0], e_vec[0]], [d_vec[1], e_vec[1]]])) == 4, "collapse")
        require(coords[j_slot][3 * j_slot:3 * j_slot + 3] == list(d_vec), "parent_uniform")

    ab_rows = [list(ab(w)) for w in gens]
    da, ka = smith(tr(ab_rows))
    require(da == [1, 1, 3] and len(ka) == 4, "gprime_l2_rank")

    h_val = 3
    for k_lvl in range(1, 25):
        h_val += 4 * pow(3, k_lvl - 1)
        require(h_val == 2 * pow(3, k_lvl) + 1, "hirsch_recurrence")

    require(smith([[6, 0], [0, 10]])[0] == [2, 30] and smith([[0, 0, 0], [0, 0, 0]])[1] == eye(3), "snf_edge")
    return (snf_p[-1], snf_c, len(ka), moved[-1], 2 * pow(3, 2) + 1, 2 * pow(3, 3) + 1)


MUTANTS = [
    ("1: (0, ((1,), (2,), ())),", "1: (0, ((2,), (1,), ())),"),
    ("2: (1, ((), (2,), (3,))),", "2: (2, ((), (2,), (3,))),"),
    ("c = tuple(inv(c[(j - r) % 3]) for j in range(3))", "c = tuple(inv(c[(j + r) % 3]) for j in range(3))"),
    ("q = [red(q[i] + c[(i + s) % 3]) for i in range(3)]", "q = [red(q[i] + c[(i - s) % 3]) for i in range(3)]"),
    ("return tuple(((i + shift) % 3) * n_sub + k", "return tuple(((i - shift) % 3) * n_sub + k"),
    ("m_mat = [[1, 0, 1], [1, 1, 0], [0, 1, 1]]", "m_mat = [[1, 1, 0], [0, 1, 1], [1, 0, 1]]"),
    ("d_vec = (-2, 2, 2)", "d_vec = (2, 2, 2)"),
    ("z_mat = [[r[j] for j in range(9) if divmod(j, 3)[0] != slot] for r in p_mat]",
     "z_mat = [[r[j] for j in range(9) if divmod(j, 3)[0] == (slot + 1) % 3] for r in p_mat]"),
    ("e_vec = [-1, 3, -1]", "e_vec = [-1, -1, 3]"),
    ("h_val += 4 * pow(3, k_lvl - 1)", "h_val += 4 * pow(3, k_lvl)"),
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
    print("Farina-Asategui 2612.40770 Q23 G3 not-branch OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
