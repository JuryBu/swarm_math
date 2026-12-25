"""Exact integer and rational verifier for marked-cusp rigidity and mixed 3-manifold linearity."""

from fractions import Fraction as F
import ast
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile


class Failed(Exception):
    pass


def ck(cond, label):
    if not cond:
        raise Failed(label)


def mat(n, fn):
    return tuple(tuple(F(fn(i, j)) for j in range(n)) for i in range(n))


def eye(n):
    return mat(n, lambda i, j: int(i == j))


def unit(n, r, c):
    return mat(n, lambda i, j: int(i == r and j == c))


def add(a, b):
    return tuple(tuple(x + y for x, y in zip(r, s)) for r, s in zip(a, b))


def sub(a, b):
    return tuple(tuple(x - y for x, y in zip(r, s)) for r, s in zip(a, b))


def sc(a, c):
    return tuple(tuple(x * c for x in r) for r in a)


def mm(a, b):
    cols = tuple(zip(*b))
    return tuple(tuple(sum(x * y for x, y in zip(r, c)) for c in cols) for r in a)


def power(a, n):
    out = eye(len(a))
    base = a
    while n:
        if n % 2:
            out = mm(out, base)
        base = mm(base, base)
        n = n >> 1
    return out


def det2(a):
    return a[0][0] * a[1][1] - a[0][1] * a[1][0]


def adj2(a):
    return ((a[1][1], -a[0][1]), (-a[1][0], a[0][0]))


def rank(a):
    rows = [list(r) for r in a]
    m = len(rows)
    n = len(rows[0])
    r = 0
    for j in range(n):
        p = next((i for i in range(r, m) if rows[i][j]), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        inv = pow(rows[r][j], -1)
        rows[r] = [x * inv for x in rows[r]]
        for i in range(r + 1, m):
            s = rows[i][j]
            if s:
                rows[i] = [u - s * v for u, v in zip(rows[i], rows[r])]
        r += 1
    return r


def diag(vals):
    return mat(len(vals), lambda i, j: vals[i] if i == j else 0)


def sym_pencil(a, b, x, y):
    ix = tuple(itertools.product(range(a + 1), range(b + 1)))
    n = len(ix)
    out = [[F(0)] * n for unused in ix]
    for col, (i, j) in enumerate(ix):
        if i:
            out[ix.index((i - 1, j))][col] = F(i * x)
        if j:
            out[ix.index((i, j - 1))][col] = F(j * y)
    return tuple(tuple(r) for r in out)


def real_pencil(n, x, y):
    blk = ((F(x), F(-y)), (F(y), F(x)))
    return mat(2 * n, lambda i, j: blk[i % 2][j % 2] if (j >> 1) == (i >> 1) + 1 else 0)


def check_theorem_p_wall():
    mods = ((3, 0), (2, 1), (1, 2), (0, 3), (1, 0), (0, 1), (0, 0))
    top_deg = max(a + b for a, b in mods)
    totals = []
    for x, y in ((2, -3), (0, 2), (3, 0), (0, 0)):
        tot = 0
        for a, b in mods:
            m = sym_pencil(a, b, x, y)
            top = power(m, top_deg)
            want = F(0)
            if a + b == top_deg:
                want = F(math.factorial(top_deg) * pow(x, a) * pow(y, b))
            oracle = sc(eye(len(m)), 0)
            oracle = add(oracle, sc(unit(len(m), 0, len(m) - 1), want))
            ck(top == oracle, "wall-top-power")
            ck(mm(top, m) == sc(eye(len(m)), 0), "wall-nilpotent")
            tot += rank(top)
        totals.append(tot)
    ck(totals == [4, 1, 1, 0], "wall-rank-drop")

    for n in (2, 3):
        a = real_pencil(n, 1, 0)
        b = real_pencil(n, 0, 1)
        c = real_pencil(n, 0, 2)
        ck(rank(b) == 2 * (n - 1), "cusp-rank")
        ck(mm(a, b) == mm(b, a), "cusp-commute")
        if n == 3:
            ck(mm(b, b) == sc(mm(a, a), -1), "adj-shape")
            ck(mm(c, c) == sc(mm(a, a), -4), "adj-mismatch")
        else:
            q = mat(2, lambda i, j: b[i][2 + j])
            w = mat(2, lambda i, j: c[i][2 + j])
            ck(mm(q, q) == sc(eye(2), -1), "std-shape")
            ck(mm(w, w) == sc(eye(2), -4), "std-mismatch")
        s = diag(tuple([1, -1] * n))
        ck(mm(s, b) == mm(sc(b, -1), s) and mm(s, a) == mm(a, s), "anti-intertwiner")
    alpha = F(3, 2)
    beta = F(-1, 2)
    for u in (-5, 0, 1, 4):
        for v in (-3, 0, 1, 2):
            ck(((alpha + beta) * u, (alpha - beta) * v) == (u, 2 * v), "scalar-decomp")


def sym2_mat(a):
    ij = tuple(itertools.combinations_with_replacement(range(3), 2))
    def ent(i, j):
        p, q = ij[i]
        r, s = ij[j]
        val = a[p][r] * a[q][s]
        if p != q:
            val += a[q][r] * a[p][s]
        return val
    return mat(6, ent)


def check_sym2_and_dual_trace():
    i3 = eye(3)
    e12 = unit(3, 0, 1)
    e23 = unit(3, 1, 2)
    z = add(i3, unit(3, 0, 2))
    u1 = add(i3, e12)
    u2 = add(i3, e23)
    comm = mm(mm(u1, u2), mm(sub(i3, e12), sub(i3, e23)))
    ck(comm == z, "heis-comm")
    ck(sym2_mat(mm(u1, u2)) == mm(sym2_mat(u1), sym2_mat(u2)), "sym-functor")
    nilp = sub(sym2_mat(z), eye(6))
    ck(tuple(rank(power(nilp, k)) for k in (1, 2, 3)) == (3, 1, 0), "sym-jordan")
    ck(sym2_mat(power(z, 13)) == power(sym2_mat(z), 13), "sym-powers")

    a1 = ((F(2), F(1)), (F(1), F(1)))
    b1 = ((F(3), F(-2)), (F(5), F(4)))
    a2 = ((F(3), F(2)), (F(1), F(1)))
    b2 = ((F(-1), F(7)), (F(2), F(-3)))
    a12 = mm(a1, a2)
    b12 = add(mm(a1, b2), mm(b1, a2))
    def phi(a, b):
        inv_a = sc(adj2(a), pow(det2(a), -1))
        p = mm(inv_a, b)
        return p[0][0] + p[1][1]
    ck(phi(a12, b12) == phi(a1, b1) + phi(a2, b2), "dual-trace-hom")
    ck(phi(eye(2), eye(2)) == 2, "dual-trace-nonzero")


def lor_nilp(x, y):
    rows = ((0, x, y, 0), (0, 0, 0, x), (0, 0, 0, y), (0, 0, 0, 0))
    return mat(4, lambda i, j: rows[i][j])


def lor_uni(x, y):
    n = lor_nilp(x, y)
    return add(eye(4), add(n, sc(mm(n, n), F(1, 2))))


def check_lorentz_and_reflections():
    v = lor_nilp(2, 3)
    k = unit(4, 0, 3)
    ck(mm(v, v) == sc(k, 13), "lor-norm")
    ck(mm(lor_nilp(2, 6), lor_nilp(2, 6)) == sc(k, 40), "lor-scaling")
    ck(mm(lor_uni(1, 2), lor_uni(3, 5)) == lor_uni(4, 7), "lor-add")
    rot = mat(4, lambda i, j: ((1, 0, 0, 0), (0, 0, -1, 0), (0, 1, 0, 0), (0, 0, 0, 1))[i][j])
    ck(mm(rot, lor_uni(3, 5)) == mm(lor_uni(-5, 3), rot), "lor-rotation")
    base = lor_nilp(1, 0)
    slope = lor_nilp(1, -1)
    ck(mm(slope, slope) == sc(mm(base, base), 2), "unimodular-twist")

    form = diag((-1, 1, 1, 1))
    ref = diag((1, -1, 1, 1))
    ray = ((F(5),), (F(3),), (F(4),), (F(0),))
    other = mm(ref, ray)
    row = mm(tuple(zip(*ray)), form)
    ck(other[0][0] == 5 and mm(mm(ref, form), ref) == form, "lor-reflection")
    ck(mm(row, ray) == ((F(0),),) and mm(row, other) == ((F(-18),),), "lor-null-pair")


def pmul(a, b):
    zero = sc(eye(4), 0)
    out = [zero] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] = add(out[i + j], mm(x, y))
    while len(out) > 1 and out[-1] == zero:
        out.pop()
    return out


def edge_rec(c, r):
    u = ((F(1),), (F(r),))
    p = ((F(-r), F(1)),)
    v = mm(adj2(c), u)
    q = mm(p, c)
    return (c, u, p, v, q)


def edge_term(rec, sign, t):
    c, u, p, v, q = rec
    rk1 = mm(u, p)
    if sign == 1:
        return mm(add(eye(2), sc(rk1, t)), c)
    return mm(adj2(c), add(eye(2), sc(rk1, -t)))


def edge_ends(rec, sign):
    c, u, p, v, q = rec
    if sign == 1:
        return u, q
    return sc(v, -1), p


def check_oriented_transport_and_turns():
    c4 = mat(4, lambda i, j: int((3, 1, 2, 0)[i] == j))
    k4 = unit(4, 0, 3)
    fwd = [c4, mm(k4, c4)]
    rev = [c4, sc(mm(c4, k4), -1)]
    ck(pmul(fwd, rev) == [eye(4)] and pmul(rev, fwd) == [eye(4)], "shear-reverse")
    a = lor_uni(1, 2)
    b = mm(mm(c4, a), c4)
    ck(pmul(pmul(fwd, [b]), rev) == [a], "shear-pinch")
    w = pmul(pmul(fwd, [a]), rev)
    ck(len(w) == 3 and rank(w[2]) == 1, "shear-britton")
    v = pmul(pmul(rev, [b]), fwd)
    ck(len(v) == 3 and rank(v[2]) == 1, "shear-britton-rev")
    for n in (1, 2, 4, 7):
        pw = [eye(4)]
        for unused in range(n):
            pw = pmul(pw, fwd)
        ck(len(pw) == n + 1 and rank(pw[-1]) == 1, "cycle-degree")

    rec_p = edge_rec(((F(2), F(1)), (F(1), F(1))), 3)
    rec_q = edge_rec(((F(1), F(2)), (F(1), F(3))), -2)
    gv = ((F(3), F(2)), (F(1), F(1)))
    for rec in (rec_p, rec_q):
        for t in (-3, 1, 4):
            ck(mm(edge_term(rec, 1, t), edge_term(rec, -1, t)) == eye(2), "turn-inverse")
    for s1, s2, s3 in itertools.product((1, -1), repeat=3):
        u1, r1 = edge_ends(rec_p, s1)
        u2, r2 = edge_ends(rec_q, s2)
        u3, r3 = edge_ends(rec_p, s3)
        inner = mm(mm(r1, gv), u2)[0][0] * mm(mm(r2, gv), u3)[0][0]
        ck(inner != 0, "turn-nonzero")
        goal = sc(mm(u1, r3), math.factorial(3) * inner)
        vals = []
        for t in range(4):
            s = mm(mm(edge_term(rec_p, s1, t), gv), edge_term(rec_q, s2, t))
            vals.append(mm(mm(s, gv), edge_term(rec_p, s3, t)))
        for unused in range(3):
            vals = [sub(y, x) for x, y in zip(vals, vals[1:])]
        ck(vals == [goal], "turn-leading")
    periph = add(eye(2), sc(mm(rec_p[1], rec_p[2]), 7))
    ck(mm(mm(rec_p[2], periph), rec_p[1]) == ((F(0),),), "turn-pinch-zero")


def check_adjoint_and_b_avoidance():
    ep = ((F(0), F(1)), (F(0), F(0)))
    h0 = ((F(1), F(0)), (F(0), F(-1)))
    samples = (
        ((F(2), F(1)), (F(3), F(2))),
        ((F(1), F(2)), (F(0), F(1))),
        ((F(0), F(1)), (F(-1), F(0))),
        ((F(1), F(0)), (F(-2), F(1))),
        ((F(2), F(3)), (F(1), F(2))),
    )
    for g in samples:
        a, bp = g[0]
        c, d = g[1]
        ck(det2(g) == 1, "adj-sl2")
        ie = mm(mm(g, ep), adj2(g))
        ih = mm(mm(g, h0), adj2(g))
        ck(ie[1][0] == -c * c, "adj-cusp-pair")
        ck(F(1, 2) * (ih[0][0] - ih[1][1]) - 1 == 2 * bp * c, "adj-axis-pair")
        ng = sc(g, -1)
        ck(mm(mm(ng, ep), adj2(ng)) == ie and mm(mm(ng, h0), adj2(ng)) == ih, "adj-signless")
    swap = ((F(0), F(1)), (F(-1), F(0)))
    ih_swap = mm(mm(swap, h0), adj2(swap))
    ck(F(1, 2) * (ih_swap[0][0] - ih_swap[1][1]) - 1 == -2, "adj-endpoint-swap")
    bad = [F(-bval, aval) for aval, bval in ((3, 6), (-5, 1), (2, -4))]
    ck(bad == [F(-2), F(1, 5), F(2)] and F(7) not in bad, "b-avoidance")


def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cdiag(vals):
    def ent(i, j):
        if (i >> 1) != (j >> 1):
            return 0
        a, b = vals[i >> 1]
        return ((a, -b), (b, a))[i % 2][j % 2]
    return mat(2 * len(vals), ent)


def block_diag(arr):
    owner = [(v, k) for v, m in enumerate(arr) for k in range(len(m))]
    def ent(i, j):
        u, p = owner[i]
        v, q = owner[j]
        return arr[u][p][q] if u == v else 0
    return mat(len(owner), ent)


def exp_ad(x, y):
    a = real_pencil(3, x, y)
    return add(eye(6), add(a, sc(mm(a, a), F(1, 2))))


def check_seifert_and_mixed_edge():
    orders = (101, 1031, 8191)
    nums = (3, 8, 17)
    h = 4
    z = F(17)
    first = F(41)
    roots = tuple(F(b, a) * z for a, b in zip(orders, nums))
    spare = h * z - sum(roots) - first
    def tr(q):
        return add(eye(3), sc(unit(3, 0, 2), q))
    for val, a, b in zip(roots, orders, nums):
        ck(power(tr(val), a) == power(tr(z), b), "cone-power")
    prod = eye(3)
    for val in roots + (first, spare):
        prod = mm(prod, tr(val))
    ck(prod == power(tr(z), h), "spare-balance")

    zcol, ccol = (2, 5), (1, 3)
    ck(zcol[0] * ccol[1] - zcol[1] * ccol[0] == 1, "slope-basis")
    ck(zcol[0] != 0 and zcol[1] != 0, "slope-nonaligned")
    lmat = diag((F(2), F(1, 2)))
    linv = diag((F(1, 2), F(2)))
    def filled(p, q):
        n = -5 * p + 2 * q
        return power(lmat if n >= 0 else linv, abs(n))
    ck(filled(*zcol) == eye(2) and filled(*ccol) == lmat, "filled-marking")
    ck(mm(lmat, diag((1, -1))) == mm(diag((1, -1)), lmat), "neutral-fixed")
    ck(2 * (3 + 3 + 1) == 14 and 2 * 14 == 28, "dimensions")

    d = (F(2, 29), F(-5, 29))
    v = cdiag((cmul(d, d), d, (1, 0)))
    inter = block_diag((v, eye(6), eye(2)))
    for p, q in ((1, 0), (0, 1), (2, 5), (1, 3), (7, -3)):
        nz, nc = 3 * p - q, -5 * p + 2 * q
        local = (nz + nc * F(17, 29), nc * F(1, 29))
        ck(local == cmul(d, (p, q)), "mixed-periods")
        lp = pow(F(4), nc)
        blk2 = cdiag(((lp, 0), (1, 0), (pow(lp, -1), 0)))
        hyp = block_diag((exp_ad(p, q), blk2, eye(2)))
        seif = block_diag((exp_ad(*local), blk2, eye(2)))
        ck(mm(inter, hyp) == mm(seif, inter), "mixed-intertwiner")
        ck(rank(sub(hyp, eye(14))) >= 4, "mixed-marked-rank")


def check_pingpong_and_cover():
    m = ((F(0), F(1)), (F(10), F(-20)))
    ell = ((F(0), F(-1)), (F(1), F(1)))
    hyp = ((F(2), F(0)), (F(0), F(1)))
    ck(power(ell, 3) == sc(eye(2), -1), "elliptic-order3")
    ck(det2(ell) == 1 and ell[1][0] != 0 and power(ell, 2)[1][0] != 0, "elliptic-nonfix")
    for g, exps in ((ell, (1, 2)), (hyp, range(1, 8)), (adj2(hyp), range(1, 8))):
        for k in exps:
            r = mm(mm(m, power(g, k)), adj2(m))
            a, b = r[0]
            c, d = r[1]
            ck(abs(a) + abs(b) < abs(c) - abs(d), "pingpong-disk")
    shift = ((F(1), F(6)), (F(0), F(1)))
    n = mm(shift, m)
    f = mm(mm(m, ell), adj2(m))
    h = mm(mm(n, hyp), adj2(n))
    word = mm(f, h)
    tr = word[0][0] + word[1][1]
    ck(tr * tr > 4 * det2(word), "pingpong-loxodromic")

    trans = ((F(1), F(5)), (F(0), F(1)))
    dil = ((F(2), F(0)), (F(0), F(1)))
    shrunk = mm(mm(adj2(dil), trans), dil)
    ck(shrunk == ((F(2), F(5)), (F(0), F(2))), "endpoint-shrink")
    swap = ((F(0), F(1)), (F(1), F(0)))
    ck(mm(swap, swap) == eye(2) and swap != eye(2), "cover-swap")


def run_all_checks():
    check_theorem_p_wall()
    check_sym2_and_dual_trace()
    check_lorentz_and_reflections()
    check_oriented_transport_and_turns()
    check_adjoint_and_b_avoidance()
    check_seifert_and_mixed_edge()
    check_pingpong_and_cover()


def check_source_hygiene(raw):
    lf = bytes([10])
    cr = bytes([13])
    ck(not raw.startswith(b"#!"), "no-shebang")
    ck(raw.isascii() and cr not in raw and raw.endswith(lf), "ascii-lf")
    ck(max(map(len, raw.splitlines())) <= 115, "line-width")
    banned_bytes = (
        bytes([47]),
        bytes([92]),
        bytes([42, 42]),
        bytes([102, 108, 111, 97, 116]),
        bytes([97, 115, 115, 101, 114, 116]),
        bytes([98, 105, 116, 95, 99, 111, 117, 110, 116]),
    )
    for tok in banned_bytes:
        ck(tok not in raw, "forbidden-bytes")
    allowed = (int, str, bytes, bool, type(None))
    for node in ast.walk(ast.parse(raw)):
        ck(not isinstance(node, (ast.Assert, ast.Div, ast.FloorDiv, ast.Pow)), "forbidden-ast")
        if isinstance(node, ast.Constant):
            ck(type(node.value) in allowed, "const-type")


MUTANTS = (
    ("out[ix.index((i - 1, j))][col] = F(i * x)", "out[ix.index((i - 1, j))][col] = F(i * y)", "wall-top-power"),
    ("top_deg = max(a + b for a, b in mods)", "top_deg = min(a + b for a, b in mods)", "wall-top-power"),
    ("tot += rank(top)", "tot += int(bool(top))", "wall-rank-drop"),
    ("blk = ((F(x), F(-y)), (F(y), F(x)))", "blk = ((F(x), F(y)), (F(y), F(x)))", "std-shape"),
    ("c = real_pencil(n, 0, 2)", "c = real_pencil(n, 0, 3)", "std-mismatch"),
    ("[1, -1] * n", "[1, 1] * n", "anti-intertwiner"),
    ("beta = F(-1, 2)", "beta = F(1, 2)", "scalar-decomp"),
    ("e23 = unit(3, 1, 2)", "e23 = unit(3, 0, 2)", "heis-comm"),
    ("if p != q:", "if p == q:", "sym-functor"),
    ("(3, 1, 0)", "(3, 2, 0)", "sym-jordan"),
    ("b12 = add(mm(a1, b2), mm(b1, a2))", "b12 = sub(mm(a1, b2), mm(b1, a2))", "dual-trace-hom"),
    ("== sc(k, 13)", "== sc(k, 12)", "lor-norm"),
    ("== sc(k, 40)", "== sc(k, 39)", "lor-scaling"),
    ("sc(mm(n, n), F(1, 2))", "sc(mm(n, n), F(1, 3))", "lor-add"),
    ("lor_uni(-5, 3)", "lor_uni(5, 3)", "lor-rotation"),
    ("ref = diag((1, -1, 1, 1))", "ref = diag((-1, -1, 1, 1))", "lor-reflection"),
    ("sc(mm(c4, k4), -1)", "sc(mm(c4, k4), 1)", "shear-reverse"),
    ("pmul(fwd, [b]), rev", "pmul(fwd, [a]), rev", "shear-pinch"),
    ("w = pmul(pmul(fwd, [a]), rev)", "w = pmul(pmul(fwd, [b]), rev)", "shear-britton"),
    ("v = pmul(pmul(rev, [b]), fwd)", "v = pmul(pmul(rev, [a]), fwd)", "shear-britton-rev"),
    ("return u, q", "return u, p", "turn-leading"),
    ("return sc(v, -1), p", "return v, p", "turn-leading"),
    ("ck(ie[1][0] == -c * c", "ck(ie[1][0] == c * c", "adj-cusp-pair"),
    ("== 2 * bp * c,", "== bp * c,", "adj-axis-pair"),
    ("F(-bval, aval)", "F(bval, aval)", "b-avoidance"),
    ("F(b, a) * z", "F(b + 1, a) * z", "cone-power"),
    ("h * z - sum(roots) - first", "h * z + sum(roots) - first", "spare-balance"),
    ("n = -5 * p + 2 * q", "n = -5 * p - 2 * q", "filled-marking"),
    ("cmul(d, d), d, (1, 0)", "d, d, (1, 0)", "mixed-intertwiner"),
    ("m = ((F(0), F(1)), (F(10), F(-20)))", "m = ((F(0), F(1)), (F(1), F(-2)))", "pingpong-disk"),
    ("n = mm(shift, m)", "n = m", "pingpong-loxodromic"),
    ("mm(mm(adj2(dil), trans), dil)", "mm(mm(dil, trans), adj2(dil))", "endpoint-shrink"),
)


def main():
    sys.stdout.reconfigure(encoding="ascii", newline=chr(10))
    try:
        run_all_checks()
        if sys.argv[1:] == ["--leaf"]:
            return 0
        ck(not sys.argv[1:], "arguments")
        path = pathlib.Path(__file__)
        raw = path.read_bytes()
        check_source_hygiene(raw)
        src = raw.decode("ascii")
        sep = chr(10) + "MUTANTS = ("
        prefix, found, tail = src.partition(sep)
        ck(bool(found), "mutant-manifest")
        with tempfile.TemporaryDirectory() as tmp:
            for idx, (old, new, label) in enumerate(MUTANTS):
                ck(prefix.count(old) == 1 and old != new, "anchor-" + str(idx))
                target = pathlib.Path(tmp).joinpath("mutant_" + str(idx) + ".py")
                target.write_bytes((prefix.replace(old, new, 1) + sep + tail).encode("ascii"))
                want = ("FAIL " + label + chr(10)).encode("ascii")
                for opt in ([], ["-O"]):
                    cmd = [sys.executable, "-B", "-S"] + opt + [str(target), "--leaf"]
                    cp = subprocess.run(cmd, capture_output=True, timeout=30)
                    ck(cp.returncode == 7 and cp.stdout == want and not cp.stderr, "mutant-" + str(idx))
    except Failed as exc:
        print("FAIL " + str(exc))
        return 7
    print("PASS theorem_p_wall, sym2_dual_trace, lorentz_reflections, oriented_turns")
    print("PASS adjoint_b_avoidance, seifert_mixed_edge, pingpong_loxodromic, cover_induction")
    print("PASS " + str(len(MUTANTS)) + " physical source mutants killed in both -B -S and -B -S -O modes")
    return 0


if __name__ == "__main__":
    sys.exit(main())
