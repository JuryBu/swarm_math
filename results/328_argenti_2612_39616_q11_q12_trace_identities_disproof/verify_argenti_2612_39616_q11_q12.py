"""Independent exact verifier for Argenti-Ioppolo-Marchesi-Pascucci
2612.39616v1 Q11-Q12 trace identity disproof (k >= 14)."""
from fractions import Fraction
from itertools import combinations_with_replacement, product
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def cubic_f3(i, j, k):
    i, j, k = sorted((i, j, k))
    return (7 * i + 13 * j + 19 * k + 3 * i * j + 5 * j * k + 11 * i * k + i * j * k) % 23 - 11


def sparse_rank(vectors, mod_p):
    # Sparse column elimination; mod_p == 0 performs exact elimination over Q
    basis = {}
    for raw_w in vectors:
        if mod_p:
            w = {i: v % mod_p for i, v in raw_w.items() if v % mod_p}
        else:
            w = {i: Fraction(v, 1) for i, v in raw_w.items() if v}
        while w:
            k = min(w)
            if k not in basis:
                piv = w[k]
                if mod_p:
                    inv = pow(piv, -1, mod_p)
                    basis[k] = {i: (v * inv) % mod_p for i, v in w.items()}
                else:
                    inv = Fraction(piv.denominator, piv.numerator)
                    basis[k] = {i: v * inv for i, v in w.items()}
                break
            coeff = w[k]
            for i, u in basis[k].items():
                nv = w.get(i, 0) - coeff * u
                if mod_p:
                    nv %= mod_p
                if nv:
                    w[i] = nv
                else:
                    w.pop(i, None)
    return len(basis)


def sym_tensor(i, j, k, n):
    i, j, k = sorted((i, j, k))
    if i == 0 and j == 0 and k == 2 * n + 1:
        return 1
    if i == 0 and 1 <= j <= n and k == n + j:
        return 1
    if 1 <= i <= j <= k <= n:
        return cubic_f3(i, j, k)
    return 0


def build_jacobian(n):
    dim = 2 * n + 2
    coords = list(combinations_with_replacement(range(dim), 3))
    idx_map = {t: idx for idx, t in enumerate(coords)}
    gl_cols = [{} for _ in range(dim * dim)]
    for row_i, triple in enumerate(coords):
        for pos, v in enumerate(triple):
            for u in range(dim):
                arg = list(triple)
                arg[pos] = u
                val = sym_tensor(arg[0], arg[1], arg[2], n)
                if val:
                    col = gl_cols[u * dim + v]
                    col[row_i] = col.get(row_i, 0) + val
    df_cols = [{idx_map[t]: 1} for t in combinations_with_replacement(range(1, n + 1), 3)]
    return coords, gl_cols, df_cols


def check_jacobian_and_cat():
    n = 8
    dim = 2 * n + 2
    coords, gl_cols, df_cols = build_jacobian(n)
    # Euler identity weight check: trace of GL action equals 3 * T on every symmetric coordinate
    for row_i, triple in enumerate(coords):
        diag_sum = sum(gl_cols[i * (dim + 1)].get(row_i, 0) for i in range(dim))
        require(diag_sum == 3 * sym_tensor(triple[0], triple[1], triple[2], n), "euler_wt3")
    for p in (1000000007, 1000000009, 0):
        rk_gl = sparse_rank(gl_cols, p)
        rk_all = sparse_rank(gl_cols + df_cols, p)
        require((rk_gl, rk_all) == (279, 335) and rk_all > dim * dim, "jac_rank_" + str(p))

    # Full catalecticant rank 6 for n = 6 over Q and both primes
    pairs = list(combinations_with_replacement(range(1, 7), 2))
    cat_cols = [{m: cubic_f3(i, j, k) for m, (j, k) in enumerate(pairs)} for i in range(1, 7)]
    for p in (1000000007, 1000000009, 0):
        require(sparse_rank(cat_cols, p) == 6, "cat_rank_" + str(p))
    return (279, 335, dim * dim)


def alg_mul(x, y, n):
    if x > y:
        x, y = y, x
    if x == 0:
        return {y: 1}
    if y <= n:
        return {n + l: cubic_f3(x, y, l) for l in range(1, n + 1) if cubic_f3(x, y, l)}
    if x <= n and y == n + x:
        return {2 * n + 1: 1}
    return {}


def alg_mul_vec(vec, j, n):
    out = {}
    for i, a in vec.items():
        for l, b in alg_mul(i, j, n).items():
            out[l] = out.get(l, 0) + a * b
    return {i: a for i, a in out.items() if a}


def check_frobenius_algebras():
    for n in (6, 8):
        dim = 2 * n + 2
        perm = []
        for i in range(dim):
            col = [alg_mul(i, j, n).get(dim - 1, 0) for j in range(dim)]
            require(col.count(1) == 1 and sum(abs(v) for v in col) == 1, "gram_unit")
            perm.append(col.index(1))
        inv_cnt = sum(1 for i in range(dim) for j in range(i + 1, dim) if perm[i] > perm[j])
        sign_ok = (inv_cnt % 2) == ((n + 1) % 2)
        require(len(set(perm)) == dim and sign_ok, "frob_det_sign")
        for i, j, k in product(range(dim), repeat=3):
            lhs = alg_mul_vec(alg_mul(i, j, n), k, n)
            rhs = alg_mul_vec(alg_mul(j, k, n), i, n)
            require(lhs == rhs, "assoc_" + str(n))
            require(lhs.get(dim - 1, 0) == sym_tensor(i, j, k, n), "trace_tensor")
    return True


def mat_tr(m):
    return tuple(zip(*m))


def mat_mul(a, b):
    bt = mat_tr(b)
    return tuple(tuple(sum(x * y for x, y in zip(r, c)) for c in bt) for r in a)


def mat_inv2(m):
    (a, b), (c, d) = m
    det = a * d - b * c
    inv_d = Fraction(det.denominator, det.numerator)
    return ((d * inv_d, -b * inv_d), (-c * inv_d, a * inv_d))


def check_contraction_rescaling():
    one = ((Fraction(1, 1),), (Fraction(0, 1),))
    for num, den in ((1, 3), (-1, 5), (1, 17)):
        e = Fraction(num, den)
        e_inv = Fraction(den, num)
        l1 = ((Fraction(1, 1), Fraction(0, 1)), (Fraction(1, 1), e))
        l2 = ((Fraction(1, 1), e * e), (Fraction(1, 1), e + e * e))
        l3 = ((Fraction(1, 1), -(e * e)), (Fraction(1, 1), e - e * e))
        dmat = ((-e_inv, Fraction(0, 1)), (Fraction(0, 1), e_inv))
        m1 = mat_mul(mat_mul(mat_tr(l2), dmat), l3)
        m2 = mat_mul(mat_mul(mat_tr(l1), dmat), l3)
        m3 = mat_mul(mat_mul(mat_tr(l1), dmat), l2)
        g1 = mat_tr(mat_mul(m1, mat_inv2(m2)))
        g3 = mat_mul(mat_inv2(m2), m3)
        require(mat_mul(l1, g1) == l2 and mat_mul(l3, g3) == l2, "transport")
        require(mat_mul(g1, one) == one and mat_mul(g3, one) == one, "unit_fix")
        m_eps = mat_mul(mat_mul(mat_tr(l2), dmat), l2)
        m_inv = mat_inv2(m_eps)
        for i, j in product(range(2), repeat=2):
            rhs_v = tuple((l2[r][i] * l2[r][j],) for r in range(2))
            prod_v = mat_mul(m_inv, mat_mul(mat_mul(mat_tr(l2), dmat), rhs_v))
            require(mat_mul(l2, prod_v) == rhs_v, "generic_mul")
            if i == 0:
                want = tuple((Fraction(1 if j == r else 0, 1),) for r in range(2))
                require(prod_v == want, "exact_unit_law")
    return True


def check_core():
    r1 = check_jacobian_and_cat()
    check_frobenius_algebras()
    check_contraction_rescaling()
    return r1


MUTANTS = [
    ("col[row_i] = col.get(row_i, 0) + val",
     "col[row_i] = col.get(row_i, 0) - val if pos == 1 else col.get(row_i, 0) + val"),
    ("cat_cols = [{m: cubic_f3(i, j, k) for m, (j, k) in enumerate(pairs)} for i in range(1, 7)]",
     "cat_cols = [{m: cubic_f3(1, j, k) for m, (j, k) in enumerate(pairs)} for i in range(1, 7)]"),
    ("if x <= n and y == n + x:", "if x <= n and y == n + x + 1:"),
    ("return {n + l: cubic_f3(x, y, l) for l in range(1, n + 1) if cubic_f3(x, y, l)}",
     "return {n + l: cubic_f3(x, x, l) for l in range(1, n + 1) if cubic_f3(x, x, l)}"),
    ("g1 = mat_tr(mat_mul(m1, mat_inv2(m2)))", "g1 = mat_mul(m1, mat_inv2(m2))"),
    ("g3 = mat_mul(mat_inv2(m2), m3)", "g3 = mat_mul(m3, mat_inv2(m2))"),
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
    print("Argenti 2612.39616v1 Q11-Q12 disproof (k >= 14) OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
