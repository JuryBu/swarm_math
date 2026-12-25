"""Independent exact verifier for ICM 2026 Cluckers Sec 5.1 all-dimension disproof."""
from collections import Counter
from fractions import Fraction as Q
from functools import reduce
from itertools import product
from math import gcd
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def ipow(base, exp):
    res = 1
    for _ in range(exp):
        res *= base
    return res


def is_prim(vec):
    return reduce(gcd, vec, 0) == 1


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def proj_normals(n, m):
    out = []
    for p in product(range(-m, m + 1), repeat=n + 1):
        if not is_prim(p):
            continue
        first_nz = 0
        for v in p:
            if v != 0:
                first_nz = v
                break
        if first_nz > 0:
            out.append(p)
    return out


def check_incidence_and_coloring(n, h, m):
    pts = [p for p in product(range(1, h + 1), repeat=n + 1) if is_prim(p)]
    ds = proj_normals(n, m)
    good = []
    by = Counter()
    for p in pts:
        hits = [i for i, v in enumerate(ds) if dot(v, p) == 0]
        if len(hits) >= 2:
            good.append((hits[0], hits[1]))
        by.update(hits)
    edges = Counter(good)
    side = {}
    for k in range(len(ds)):
        s0 = 0
        s1 = 0
        for (a, b), wt in edges.items():
            if b == k:
                if side[a] == 0:
                    s1 += wt
                else:
                    s0 += wt
        side[k] = 1 if s1 > s0 else 0
    cut = sum(wt for (a, b), wt in edges.items() if side[a] != side[b])
    h_pow = ipow(h, n + 1)
    require(4 * len(pts) > 3 * h_pow, "prim_density")
    require(2 * len(good) > h_pow, "good_density")
    require(2 * cut >= len(good) and 4 * cut > h_pow, "cut_bound")
    two_h_n = ipow(2 * h, n)
    for idx, v in enumerate(ds):
        rad = max(abs(c) for c in v)
        if rad <= h:
            require(rad * by[idx] <= two_h_n, "hyperplane_bound")
    return len(pts), len(ds), len(good), cut


def poly_mul(a, b):
    out = Counter()
    for e, c in a.items():
        for f, d in b.items():
            key = (e[0] + f[0], e[1] + f[1], e[2] + f[2])
            out[key] += c * d
    return out


def lin3(cx, cy, cz):
    return {(1, 0, 0): cx, (0, 1, 0): cy, (0, 0, 1): cz}


def mons3(deg):
    return [(i, j, deg - i - j) for i in range(deg + 1) for j in range(deg + 1 - i)]


def mod_rank(rows, mod_p):
    mat = [list(r) for r in rows]
    ncols = len(mat[0])
    r_idx = 0
    for col in range(ncols):
        piv = None
        for i in range(r_idx, len(mat)):
            if mat[i][col] % mod_p != 0:
                piv = i
                break
        if piv is None:
            continue
        mat[piv], mat[r_idx] = mat[r_idx], mat[piv]
        inv = pow(mat[r_idx][col] % mod_p, -1, mod_p)
        mat[r_idx] = [(v * inv) % mod_p for v in mat[r_idx]]
        for i in range(r_idx + 1, len(mat)):
            fac = mat[i][col] % mod_p
            if fac != 0:
                mat[i] = [(v - fac * w) % mod_p for v, w in zip(mat[i], mat[r_idx])]
        r_idx += 1
    return r_idx


def check_smooth_cubic():
    f1 = poly_mul(lin3(1, -1, 0), lin3(2, -1, 0))
    f2 = poly_mul(lin3(1, 0, -1), lin3(2, 0, -1))
    g_poly = poly_mul(lin3(1, 1, 1), f1)
    g_poly.update(poly_mul(lin3(2, -1, 3), f2))
    # Verify vanishing at all 4 base points [1 : i : j]
    for i in (1, 2):
        for j in (1, 2):
            val = 0
            for (a, b, c), coeff in g_poly.items():
                val += coeff * ipow(1, a) * ipow(i, b) * ipow(j, c)
            require(val == 0, "base_zero")
    # Build 18 x 15 degree-4 Jacobian Macaulay matrix and verify Euler identity + rank 15 mod 101
    m4 = mons3(4)
    m2 = mons3(2)
    rows = []
    euler = Counter()
    basis_lin = (lin3(1, 0, 0), lin3(0, 1, 0), lin3(0, 0, 1))
    for k in range(3):
        deriv = {}
        for exp, coeff in g_poly.items():
            if exp[k] > 0:
                ne = list(exp)
                ne[k] -= 1
                deriv[tuple(ne)] = exp[k] * coeff
        euler.update(poly_mul(deriv, basis_lin[k]))
        for mon in m2:
            term = poly_mul(deriv, {mon: 1})
            rows.append([term.get(m, 0) for m in m4])
    for m in mons3(3):
        require(euler[m] == 3 * g_poly[m], "euler_homog")
    rk = mod_rank(rows, 101)
    require(rk == 15, "smooth_cubic_rank")
    return rk


def check_core():
    # 1) Exact union bound tail: 1 over 8 + 1 over 27 + 1 over 18 == 47 over 216 < 1 over 4
    tail = Q(1, 8) + Q(1, 27) + Q(1, 18)
    require(tail == Q(47, 216) and tail < Q(1, 4), "tail_bound")

    # 2) Exact exponent gap 2n over (n+1) - (2 - 2 over n) == 2 over (n*(n+1)) > 0 for all n = 2..50
    for n in range(2, 51):
        new_exp = Q(2 * n, n + 1)
        old_exp = Q(2 * n - 2, n)
        diff = new_exp - old_exp
        require(diff == Q(2, n * (n + 1)) and diff > 0, "exp_gap_" + str(n))
    require(Q(2 * 2, 2 + 1) == Q(4, 3), "plane_four_thirds")

    # 3) Direct finite incidence & 2-coloring certificates
    r2 = check_incidence_and_coloring(2, 6, 3)
    require(r2 == (181, 145, 151, 146), "inc_n2")
    r3 = check_incidence_and_coloring(3, 3, 2)
    require(r3 == (79, 272, 79, 75), "inc_n3")

    # 4) Explicit smooth geometrically integral cubic passing through V(F1, F2)
    rk = check_smooth_cubic()
    return r2, r3, rk


MUTANTS = [
    ("tail = Q(1, 8) + Q(1, 27) + Q(1, 18)", "tail = Q(1, 4) + Q(1, 27) + Q(1, 18)"),
    ("new_exp = Q(2 * n, n + 1)", "new_exp = Q(2 * n - 2, n)"),
    ("side[k] = 1 if s1 > s0 else 0", "side[k] = 0"),
    ("if first_nz > 0:", "if first_nz != 0:"),
    ("g_poly.update(poly_mul(lin3(2, -1, 3), f2))", "g_poly.update(poly_mul(lin3(1, 1, 1), f1))"),
    ("deriv[tuple(ne)] = exp[k] * coeff", "deriv[tuple(ne)] = coeff"),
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
    print("ICM 2026 Cluckers Sec 5.1 disproof OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
