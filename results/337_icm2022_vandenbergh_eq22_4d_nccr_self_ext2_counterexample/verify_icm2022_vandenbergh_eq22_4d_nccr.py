"""Independent exact integer verifier for Van den Bergh ICM 2022 Sec 2.2 Eq (2.2) 4D NCCR counterexample."""
from functools import lru_cache
from math import comb, gcd
import hashlib
import json
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, tag):
    if not ok:
        raise ValueError("FAIL:" + str(tag))


E_BUNDLE = ((0, -2), (1, -2), (0, -1))


def dual_b(e):
    s, t = e
    return (s, -s - t)


def tensor_b(e, f):
    a, t = e
    b, u = f
    return [(a + b - 2 * r, t + u + r) for r in range(min(a, b) + 1)]


def bott(s, t):
    w = (t + s + 2, s + 1, 0)
    if len(set(w)) != 3:
        return (0, 0, 0)
    deg = sum(1 for a in range(3) for b in range(a + 1, 3) if w[a] < w[b])
    require(0 <= deg <= 2, "p2_deg")
    u, v, z = sorted(w, reverse=True)
    dim_val, rem = divmod((u - v) * (v - z) * (u - z), 2)
    require(rem == 0, "weyl_even")
    ans = [0, 0, 0]
    ans[deg] = dim_val
    return tuple(ans)


def coho(e, m, start=None):
    if m < 0:
        return (0, 0, 0)
    fs = [e] if start is None else tensor_b(dual_b(start), e)
    bs = [bott(*h) for g in fs for h in tensor_b(g, (m, m))]
    return tuple(sum(col) for col in zip(*bs))


def line_k(e):
    return [(e[1], 1)] if not e[0] else [(e[1], 3), (e[1] - 1, -1)]


def chi_p2(n):
    return divmod((n + 1) * (n + 2), 2)[0]


def rr_euler(i, j, m):
    return sum(
        a * b * (comb(m + 2, 2) * chi_p2(m + t - s) - comb(m + 1, 2) * chi_p2(m + t - s - 1))
        for s, a in line_k(E_BUNDLE[i])
        for t, b in line_k(E_BUNDLE[j])
    )


def all_bott():
    rows = []
    for m in range(21):
        for i in range(3):
            for j in range(3):
                h = coho(E_BUNDLE[j], m, E_BUNDLE[i])
                require(h == (rr_euler(i, j, m), 0, 0), ("rr", i, j, m))
                rows.append((i, j, m, h[0], h[1], h[2]))
        require(coho(E_BUNDLE[1], m)[1:] == (1 if m == 0 else 0, 0), "left_trunc")
        for e in E_BUNDLE:
            require(coho(dual_b(e), m)[1:] == (0, 0), "right_trunc")
        require(coho((0, 0), m) == (pow(m + 1, 3), 0, 0), "ring_grade")
    require([bott(0, -3), bott(1, -2), bott(0, -2)] == [(0, 0, 1), (0, 1, 0), (0, 0, 0)], "bott_edge")
    return rows


U_VAR, V_VAR, A_VAR, B_VAR = tuple(tuple(1 if i == j else 0 for j in range(4)) for i in range(4))
ONE = {(0, 0, 0, 0): 1}


def expo(x, y):
    return tuple(a + b for a, b in zip(x, y))


def p_add(*ps):
    d = {}
    for p in ps:
        for k, v in p.items():
            d[k] = d.get(k, 0) + v
    return {k: v for k, v in d.items() if v}


def p_neg(p):
    return {k: -v for k, v in p.items()}


def p_mul(p, q):
    d = {}
    for a, x in p.items():
        for b, y in q.items():
            z = expo(a, b)
            d[z] = d.get(z, 0) + x * y
    return {k: v for k, v in d.items() if v}


def mat(r, c, *entries):
    require(len(entries) == r * c, "mat_shape")
    return (r, c, entries)


def ident(r):
    return mat(r, r, *(ONE if a == b else {} for a in range(r) for b in range(r)))


def mm(x_m, y_m):
    r, c, p_e = x_m
    s, k, q_e = y_m
    require(c == s, "mm_shape")
    return mat(
        r,
        k,
        *(
            p_add(*(p_mul(p_e[i * c + j], q_e[j * k + h]) for j in range(c)))
            for i in range(r)
            for h in range(k)
        ),
    )


def m_plus(x_m, y_m, sub=False):
    require(x_m[:2] == y_m[:2], "plus_shape")
    return mat(x_m[0], x_m[1], *(p_add(a, p_neg(b) if sub else b) for a, b in zip(x_m[2], y_m[2])))


def packed(*xs):
    return {(c, k): v for c, p in enumerate(p for x in xs for p in x[2]) for k, v in p.items()}


class Basis:
    def __init__(self):
        self.piv = {}
        self.original = []

    def insert(self, col, orig=None):
        w = col.copy()
        while w:
            i = max(w)
            if i not in self.piv:
                self.piv[i] = w
                self.original.append(orig)
                return True
            a_v, b_v = self.piv[i][i], w[i]
            g = gcd(a_v, b_v)
            a_v = divmod(a_v, g)[0]
            b_v = divmod(b_v, g)[0]
            w = {k: a_v * v for k, v in w.items()}
            for k, v in self.piv[i].items():
                w[k] = w.get(k, 0) - b_v * v
            w = {k: v for k, v in w.items() if v}
            g2 = 0
            for v in w.values():
                g2 = gcd(g2, v)
            if g2 > 1:
                w = {k: divmod(v, g2)[0] for k, v in w.items()}
        return False

    def __len__(self):
        return len(self.piv)


def mat_basis(xs):
    b = Basis()
    for x in xs:
        b.insert(packed(x), x)
    return b.original


def col_rank(cols):
    b = Basis()
    for x in cols:
        b.insert(x)
    return len(b)


Q_ARROWS = [mat(2, 1, {U_VAR: -1}, {V_VAR: -1}), mat(2, 1, ONE, {}), mat(2, 1, {}, ONE)]
W_ARROWS = [mat(1, 2, p_neg(v[2][1]), v[2][0]) for v in Q_ARROWS]
Y_ARROWS = [
    mat(1, 1, {expo(U_VAR, A_VAR): -1, expo(V_VAR, B_VAR): -1}),
    mat(1, 1, {A_VAR: 1}),
    mat(1, 1, {B_VAR: 1}),
]
X_COORDS = [ONE, {U_VAR: 1}, {V_VAR: 1}]
SIZES = (1, 2, 1)
THETA = mat(2, 1, {B_VAR: -1}, {A_VAR: 1})
H_MAPS = [m_plus(mm(Y_ARROWS[(i + 2) % 3], W_ARROWS[(i + 1) % 3]),
                 mm(Y_ARROWS[(i + 1) % 3], W_ARROWS[(i + 2) % 3]), True) for i in range(3)]


def check_identities():
    z = mat(2, 2, {}, {}, {}, {})
    for i in range(3):
        require(
            H_MAPS[i] == mat(1, 2, p_mul(X_COORDS[i], {A_VAR: 1}), p_mul(X_COORDS[i], {B_VAR: 1})),
            "h_cov",
        )
        z = m_plus(z, mm(Q_ARROWS[i], H_MAPS[i]))
        require(not packed(mm(H_MAPS[i], THETA)), "eps_d1")
    require(not packed(z), "d1_d2")


@lru_cache(None)
def corner(i, j, n):
    if n < 0:
        return ()
    vecs = [ident(SIZES[i])] if i == j and n == 0 else []
    prv = (j + 2) % 3
    if j == 0 and n == 0:
        prev = ()
    else:
        prev = corner(i, prv, n - (1 if j == 0 else 0))
    for arrow in (Y_ARROWS, Q_ARROWS, W_ARROWS)[j]:
        vecs.extend(mm(arrow, t) for t in prev)
    out = mat_basis(vecs)
    require(len(out) == coho(E_BUNDLE[j], n, E_BUNDLE[i])[0], ("corner", i, j, n))
    return tuple(out)


def cyclic_m(j, n):
    return mat_basis(mm(t, THETA) for t in corner(1, j, n - 1))


def check_resolution(bound=4):
    check_identities()
    res = []
    for n in range(bound + 1):
        for j in range(3):
            a_sp = corner(1, j, n - 2)
            b_sp = corner(0, j, n - 2)
            c_sp = corner(1, j, n - 1)
            d2 = col_rank(packed(*(mm(t, v) for v in Q_ARROWS)) for t in a_sp)
            d1 = col_rank(packed(mm(t, v)) for t in b_sp for v in H_MAPS)
            d0 = len(cyclic_m(j, n))
            mdim = coho(E_BUNDLE[j], n)[0]
            require((d2, d2 + d1, d1 + d0, d0) == (len(a_sp), 3 * len(b_sp), len(c_sp), mdim), ("res", j, n))
            res.append((j, n, d2, d1, d0))
    return res


def check_ext(bound=4):
    records = []
    for s in range(-1, bound):
        mb0 = cyclic_m(1, s)
        ma = cyclic_m(0, s + 1)
        mb2 = cyclic_m(1, s + 1)
        for j, n, sp in ((1, s, mb0), (0, s + 1, ma), (1, s + 1, mb2)):
            require(len(sp) == coho(E_BUNDLE[j], n)[0], ("sec", j, n))
        r0 = col_rank(packed(*(mm(v, t) for v in H_MAPS)) for t in mb0)
        r1 = col_rank(packed(mm(v, t)) for v in Q_ARROWS for t in ma)
        actual = (len(mb0) - r0, 3 * len(ma) - r0 - r1, len(mb2) - r1)
        expected = (pow(s, 3) if s > 0 else 0, 0, 1 if s == 0 else 0)
        require(actual == expected, ("ext", s, actual))
        records.append((s, r0, r1, actual[0], actual[1], actual[2]))
    return records


def digest(obj):
    return hashlib.sha256(json.dumps(obj, separators=(",", ":")).encode("ascii")).hexdigest()[:16]


def check_core(bound=4):
    rows = all_bott()
    for n in range(bound + 1):
        for i in range(3):
            for j in range(3):
                corner(i, j, n)
    rranks = check_resolution(bound)
    extdata = check_ext(bound)
    return (len(rows), len(rranks), digest(rranks), [r[3:] for r in extdata])


MUTANTS = [
    ("E_BUNDLE = ((0, -2), (1, -2), (0, -1))", "E_BUNDLE = ((0, -2), (1, -1), (0, -1))"),
    ("return (s, -s - t)", "return (s, -t)"),
    ("return [(a + b - 2 * r, t + u + r) for r in range(min(a, b) + 1)]",
     "return [(a + b - 2 * r, t + u - r) for r in range(min(a, b) + 1)]"),
    ("w = (t + s + 2, s + 1, 0)", "w = (t + s + 1, s + 1, 0)"),
    ("deg = sum(1 for a in range(3) for b in range(a + 1, 3) if w[a] < w[b])",
     "deg = sum(1 for a in range(3) for b in range(a + 1, 3) if w[a] > w[b])"),
    ("expo(V_VAR, B_VAR): -1", "expo(V_VAR, B_VAR): 1"),
    ("THETA = mat(2, 1, {B_VAR: -1}, {A_VAR: 1})", "THETA = mat(2, 1, {B_VAR: 1}, {A_VAR: 1})"),
    ("for arrow in (Y_ARROWS, Q_ARROWS, W_ARROWS)[j]:", "for arrow in (Y_ARROWS, Q_ARROWS, W_ARROWS)[j][:-1]:"),
    ("a_sp = corner(1, j, n - 2)", "a_sp = corner(1, j, n - 1)"),
    ("mb2 = cyclic_m(1, s + 1)", "mb2 = cyclic_m(1, s)"),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == "--probe":
        try:
            check_core(3)
        except ValueError:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    res = check_core(4)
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
    print("Van den Bergh ICM 2022 Eq 2.2 4D NCCR Ext2 OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
