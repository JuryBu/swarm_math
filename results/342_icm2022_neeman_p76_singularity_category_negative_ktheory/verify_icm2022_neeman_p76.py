"""Independent exact consistency verifier for Neeman ICM 2022 Problem 7.6 simplex-boundary counterexamples."""
from collections import Counter
from itertools import combinations, product
import math
import os
import pathlib
import subprocess
import sys
import tempfile


def require(cond, tag):
    if not cond:
        raise ValueError("FAIL:" + tag)


def iprod(vals):
    out = 1
    for v in vals:
        out *= v
    return out


def tidy(vec):
    return {x: y for x, y in vec.items() if y != 0}


def lin(*pairs):
    acc = Counter()
    for vec, scale in pairs:
        for x, y in vec.items():
            acc[x] += scale * y
    return tidy(acc)


def apply_op(op, vec):
    return lin(*[(op(x), y) for x, y in vec.items()])


def boundary(face):
    return {face[:i] + face[i + 1:]: pow(-1, i) for i in range(len(face))}


def check_simplicial(count, shell):
    full = tuple(range(count))
    top = full[1:]
    sphere = boundary(full)

    def cone(face):
        ext = (0,) + face
        if 0 in face or (shell and ext == full):
            return {}
        return {ext: 1}

    def proj(face):
        return sphere if (shell and face == top) else {}

    checked = 0
    limit = count if shell else count + 1
    for k in range(limit):
        for face in combinations(full, k):
            checked += 1
            require(not apply_op(boundary, boundary(face)), "bd_sq")
            lhs = lin((apply_op(boundary, cone(face)), 1), (apply_op(cone, boundary(face)), 1))
            rhs = lin(({face: 1}, 1), (proj(face), -1))
            require(lhs == rhs, "chain_homotopy")
    if shell:
        require(not apply_op(boundary, sphere) and apply_op(proj, sphere) == sphere, "top_cycle")
    return checked


def modrank(rows, p):
    mat = [list(row) for row in rows]
    if not mat:
        return 0
    rank = 0
    ncols = len(mat[0])
    for col in range(ncols):
        piv = None
        for i in range(rank, len(mat)):
            if mat[i][col] % p != 0:
                piv = i
                break
        if piv is None:
            continue
        mat[piv], mat[rank] = mat[rank], mat[piv]
        inv = pow(mat[rank][col] % p, -1, p)
        mat[rank] = [(inv * x) % p for x in mat[rank]]
        for t in range(rank + 1, len(mat)):
            c = mat[t][col]
            mat[t] = [(x - c * y) % p for x, y in zip(mat[t], mat[rank])]
        rank += 1
    return rank


def check_incid(d, p):
    ndim = d + 1
    rows = [tuple(1 if i == j else 0 for j in range(ndim)) + (0,) for i in range(ndim)]
    rows.append((1,) * ndim + (1,))
    cnt = 0
    for z in range(ndim + 2):
        for subset in combinations(rows, z):
            ra = modrank([r[:-1] for r in subset], p)
            rb = modrank(subset, p)
            require((ra, rb) == (min(z, ndim), z), "affine_incid")
            cnt += 1
    return cnt


def polyvar(i):
    return {tuple(1 if i == j else 0 for j in range(3)): 1}


def pmul(u, v):
    acc = Counter()
    for x, a in u.items():
        for y, b in v.items():
            acc[tuple(i + j for i, j in zip(x, y))] += a * b
    return tidy(acc)


def matmul2(u, v):
    return [
        [lin(*[(pmul(u[i][k], v[k][j]), 1) for k in range(2)]) for j in range(2)]
        for i in range(2)
    ]


def check_koszul():
    x, y, z = polyvar(0), polyvar(1), polyvar(2)
    one = {(0, 0, 0): 1}
    a = pmul(pmul(x, y), z)
    b = lin((y, 1), (z, 1), (one, -1))
    f2 = pmul(a, lin((x, 1), (b, 1)))
    m_a = [[a, lin((b, -1))], [a, x]]
    m_b = [[x, b], [lin((a, -1)), a]]
    fi = [[f2, {}], [{}, f2]]
    require(matmul2(m_a, m_b) == fi and matmul2(m_b, m_a) == fi, "koszul_mf")
    m_bad = [[a, b], [a, x]]
    require(matmul2(m_bad, m_b) != fi, "koszul_sign_ctrl")
    for row in m_a + m_b:
        for entry in row:
            fiber_val = sum(val for (i, j, _), val in entry.items() if i == 0 and j == 0)
            require(fiber_val == 0, "fiber_vanish")
    return 1


def check_singular(d, p):
    ndim = d + 1
    cnt = 0
    for pt in product(range(p), repeat=ndim):
        lvals = pt + ((sum(pt) - 1) % p,)
        mult = lvals.count(0)
        omit = [iprod(lvals[:i] + lvals[i + 1:]) for i in range(ndim + 1)]
        grad = [(omit[i] + omit[ndim]) % p for i in range(ndim)]
        on_hyp = (iprod(lvals) % p) == 0
        is_sing = on_hyp and (not any(grad))
        require(is_sing == (mult >= 2), "jacobian_sing")
        if is_sing:
            cnt += 1
    pred = sum(pow(-1, j) * (j - 1) * math.comb(ndim + 1, j) * pow(p, ndim - j) for j in range(2, ndim + 1))
    require(cnt == pred, "incl_excl_sing")
    return cnt


def check_mv():
    mmat = ((1, -1), (1, -1))
    umat = ((1, 0), (-1, 1))
    vmat = ((1, 1), (0, 1))

    def mm2(a, b):
        return tuple(tuple(sum(a[i][k] * b[k][j] for k in range(2)) for j in range(2)) for i in range(2))

    def det2(a):
        return a[0][0] * a[1][1] - a[0][1] * a[1][0]

    require(det2(umat) == 1 and det2(vmat) == 1, "unimodular_det")
    require(mm2(mm2(umat, mmat), vmat) == ((1, 0), (0, 0)), "base_cokernel")

    def rank_mv(d, m):
        while d > 1:
            require(m <= -2, "mv_range")
            d -= 1
            m += 1
        require(m <= -1, "base_domain")
        return 1 if m == -1 else 0

    checked = 0
    for n in range(1, 31):
        d = n + 1
        for m in range(-n - 8, -n + 1):
            require(rank_mv(d, m - 1) == (1 if m == -n else 0), "sing_shift")
            checked += 1
    require(rank_mv(2, -2) == 1 and rank_mv(2, -3) == 0, "deg_ctrl")
    return checked


def check_core():
    boundary_cnt = sum(check_simplicial(d + 2, True) for d in range(1, 8))
    central_cnt = sum(check_simplicial(d + 1, False) for d in range(1, 8))
    require(boundary_cnt == 1009 and central_cnt == 508, "face_counts")
    strata_cnt = sum(check_incid(d, p) for d in range(1, 7) for p in (2, 3, 5, 7))
    require(strata_cnt == 2016, "strata_count")
    sing_tot = sum(check_singular(d, p) for d, p in product(range(1, 5), (2, 3, 5)))
    kz = check_koszul()
    mv_cnt = check_mv()
    require(mv_cnt == 270, "mv_count")
    return (boundary_cnt, central_cnt, strata_cnt, sing_tot, kz, mv_cnt)


MUTANTS = [
    ("return {face[:i] + face[i + 1:]: pow(-1, i) for i in range(len(face))}",
     "return {face[:i] + face[i + 1:]: 1 for i in range(len(face))}"),
    ("if 0 in face or (shell and ext == full):", "if 0 in face:"),
    ("return sphere if (shell and face == top) else {}", "return {}"),
    ("for col in range(ncols):",
     "for col in range(ncols - 1):"),
    ("rows.append((1,) * ndim + (1,))", "rows.append((1,) * ndim + (0,))"),
    ("grad = [(omit[i] + omit[ndim]) % p for i in range(ndim)]",
     "grad = [omit[i] % p for i in range(ndim)]"),
    ("pred = sum(pow(-1, j) * (j - 1) * math.comb(ndim + 1, j) * pow(p, ndim - j) for j in range(2, ndim + 1))",
     "pred = sum(pow(-1, j) * j * math.comb(ndim + 1, j) * pow(p, ndim - j) for j in range(2, ndim + 1))"),
    ("m_a = [[a, lin((b, -1))], [a, x]]", "m_a = [[a, b], [a, x]]"),
    ("fiber_val = sum(val for (i, j, _), val in entry.items() if i == 0 and j == 0)",
     "fiber_val = sum(val for (i, j, _), val in entry.items() if i == 0 and j == 1)"),
    ("umat = ((1, 0), (-1, 1))", "umat = ((1, 0), (1, 1))"),
    ('require(rank_mv(d, m - 1) == (1 if m == -n else 0), "sing_shift")',
     'require(rank_mv(d, m) == (1 if m == -n else 0), "sing_shift")'),
    ("return 1 if m == -1 else 0", "return 1 if m == -2 else 0"),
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
            fp = pathlib.Path(tmp).joinpath("m" + str(idx) + ".py")
            fp.write_bytes(mut.encode("ascii"))
            for fl in ([], ["-O"]):
                r = subprocess.run(
                    [sys.executable, "-B", "-S"] + fl + [os.fspath(fp), "--probe"],
                    capture_output=True,
                    timeout=90,
                )
                require(
                    (r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""),
                    "survivor_" + str(idx),
                )
            killed += 1
    print("Neeman ICM 2022 Problem 7.6 consistency OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
