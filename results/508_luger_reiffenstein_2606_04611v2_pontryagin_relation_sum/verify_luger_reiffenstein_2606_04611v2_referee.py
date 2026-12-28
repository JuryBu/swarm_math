"""Independent exact relation and higher-jet checks. Run with --mutations for disk mutations."""
import itertools
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def check(ok, label):
    if not ok:
        raise Mismatch(label)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def mv(a, x):
    return [dot(r, x) for r in a]


def unit(n, i):
    return [int(j == i) for j in range(n)]


def tr(a):
    return list(map(list, zip(*a)))


def comb(vs, c, n):
    return [sum(z * v[j] for v, z in zip(vs, c)) for j in range(n)]


def rref(rows, n):
    a = [list(map(F, x)) for x in rows]
    k = 0
    piv = []
    for j in range(n):
        at = next((i for i in range(k, len(a)) if a[i][j]), None)
        if at is None:
            continue
        a[k], a[at] = a[at], a[k]
        inv = F(1, a[k][j])
        a[k] = [x * inv for x in a[k]]
        for i, row in enumerate(a):
            if i != k and row[j]:
                a[i] = [x - row[j] * y for x, y in zip(row, a[k])]
        piv.append(j)
        k += 1
    return a[:k], piv


def span(vs, n):
    return rref(vs, n)[0]


def null(rows, n):
    a, piv = rref(rows, n)
    ans = []
    for j in range(n):
        if j not in piv:
            x = unit(n, j)
            for p, row in zip(piv, a):
                x[p] = -row[j]
            ans.append(x)
    return ans


def orth(vs, signs):
    constraints = [[j * x for j, x in zip(signs, v)] for v in vs]  # alt: constraints = vs
    return null(constraints, len(signs))


def intersection(xs, ys, n):
    return null(null(xs, n) + null(ys, n), n)


def same(xs, ys, n):
    return span(xs, n) == span(ys, n)


def direct_complex(vs, n):
    return [v + [0] * n for v in vs] + [[0] * n + v for v in vs]


def pairmap(r, im, v):
    n = len(r)
    xr, xi = v[:n], v[n:]
    first = [u * x - w * y for u, w, x, y in zip(r, im, xr, xi)]  # alt: first = [0] * n
    last = [w * x + u * y for u, w, x, y in zip(r, im, xr, xi)]  # alt: last = [0] * n
    return first + last


def diagvals(t, a):
    r = [F((z - a) * z, 1 + z * z) for z in t]  # alt: r = [F(0)] * len(t)
    im = [F(z - a, 1 + z * z) for z in t]  # alt: im = [F(0)] * len(t)
    return r, im


def cyclic(t, c):
    n = len(t)
    return span([[z ** k * row[j] for z, row in zip(t, c)]
                 for j in range(3) for k in range(n)], n)


def eval_relation(t, signs, c, h, a, allowed, radical):
    # Use real form after clearing (A-i). Inputs x and state v=Uu.
    n = len(t)
    na = len(allowed)
    annih = null(radical, n)
    rows = []
    for p in annih:
        inp = [-dot(p, col) for col in tr(c)]  # alt: inp = [dot(p, col) for col in tr(c)]
        diag = [w * (z - a) for w, z in zip(p, t)]  # alt: diag = list(p)
        rows.append(inp + [dot(diag, v) for v in allowed])
    yvec = []
    for sol in null(rows, 3 + na):
        x = sol[:3]
        v = comb(allowed, sol[3:], n)
        jv = [w * b for w, b in zip(signs, v)]  # alt: jv = list(v)
        pole = mv(tr(c), jv)
        base = mv(h, x)
        out = [w + b for w, b in zip(base, pole)]  # alt: out = list(base)
        yvec.append(x + out)
    return span(yvec, 6)


def add_rel(e, f):
    rows = [[u[j] for u in e] + [-v[j] for v in f] for j in range(3)]
    ans = []
    for w in null(rows, len(e) + len(f)):
        a = comb(e, w[:len(e)], 6)
        b = comb(f, w[len(e):], 6)
        out = [x + y for x, y in zip(a[3:], b[3:])]  # alt: out = a[3:]
        ans.append(a[:3] + out)
    return span(ans, 6)


def fixed_model(t, j, c, h, a):
    return eval_relation(t, j, c, h, a, [unit(len(t), k) for k in range(len(t))], [])


def mulpart(e):
    vs = intersection(e, [[0] * 3 + u for u in [unit(3, i) for i in range(3)]], 6)
    return [u[3:] for u in vs]


def expected(vertical, finite):
    dx = null(vertical, 3)
    return span([x + mv(finite, x) for x in dx] + [[0] * 3 + p for p in vertical], 6)


def state(collision, a):
    g, h, p, q = [1, -1, 2], [2, 1, 1], [1, 1, 0], [0, 1, 1]
    q = p[:] if collision else q
    t = [2, 3, 0] * 2
    c = [g, h, p, g, h, q]
    signs = [1, 1, 1, -1, 1, -1]
    h1 = [[2, -1, 3], [-1, 0, 1], [3, 1, -2]]
    h2 = [[0, 1, 1], [1, 4, -1], [1, -1, 2]]
    base = [[i + j for i, j in zip(x, y)] for x, y in zip(h1, h2)]
    l = cyclic(t, c)
    m = orth(l, signs)
    d = intersection(l, m, 6)
    check(len(cyclic(t[:3], c[:3])) == len(cyclic(t[3:], c[3:])) == 3, "nonminimal summand")
    check((len(l), len(m), len(d)) == ((3, 3, 2) if collision else (4, 2, 1)), "radical")
    check(all(dot(x, [i * j for i, j in zip(y, signs)]) == 0 for x in d for y in d), "neutral")
    r, im = diagvals(t, a)
    for i, z in enumerate(t):
        check((r[i] * z + im[i], im[i] * z - r[i]) == (z - a, 0), "B formula at i")
    lc, mc, dc = [direct_complex(vs, 6) for vs in (l, m, d)]
    common = bool((collision and a == 0) or a in (2, 3))
    # a=3 is observable but has an invisible, positive-norm eigenvector.
    eb = [pairmap(r, im, unit(12, i)) for i in range(12)]
    bm = tr(eb)
    check(all(v == tr(bm)[i] for i, v in enumerate(eb)), "realification shape")
    db = [pairmap(r, im, v) for v in dc]
    dbplus = [pairmap(r, [-x for x in im], v) for v in dc]
    check(same(db, dc, 12) == (a not in ([0, 2] if collision else [2])), "radical invertibility")
    check(same(dbplus, db, 12), "adjoint radical range")
    ker_in_m = intersection(null(bm, 12), mc, 12)
    check(bool(ker_in_m) == common, "invisible pole sign")
    pre = null([[dot(k, b) for b in eb] for k in null(lc, 12)], 12)
    check(same(pre, lc, 12) == (not common), "preimage")
    mrange = [pairmap(r, [-x for x in im], v) for v in mc]
    check(same(mrange, mc, 12) == (not common), "adjoint image")
    left = eval_relation(t, signs, c, base, a, l, d)
    direct = fixed_model(t, signs, c, base, a)
    ei = fixed_model(t[:3], signs[:3], c[:3], h1, a)
    ej = fixed_model(t[3:], signs[3:], c[3:], h2, a)
    right = add_rel(ei, ej)
    check(same(direct, right, 6), "independent witnesses")
    check(bool(intersection(mulpart(ei), mulpart(ej), 3)) == common, "individual multivalues")
    # Independent residues grouped by eigenvalue, not by a reachable space.
    residues = {}
    for z, s, u in zip(t, signs, c):
        val = residues.setdefault(z, [[0] * 3 for _ in range(3)])
        for i, j in itertools.product(range(3), repeat=2):
            val[i][j] += s * u[i] * u[j]  # alt: val[i][j] += u[i] * u[j]
    finite = [x[:] for x in base]
    for z, val in residues.items():
        if z != a:
            for i, j in itertools.product(range(3), repeat=2):
                finite[i][j] += F(val[i][j], z - a)  # alt: finite[i][j] -= F(val[i][j], z - a)
    vertical = span(residues.get(a, []), 3)
    check(same(left, expected(vertical, finite), 6), "minimal quotient vs spectral residue")
    cancels = a == 2 or (collision and a == 0)
    check((left != right) == cancels, "failure versus equality (includes non-necessity)")

def clean(p):
    return {k: v for k, v in p.items() if v}


def add(p, q):
    a = p.copy()
    for k, x in q.items():
        a[k] = a.get(k, 0) + x  # alt: a[k] = a.get(k, 0) - x
    return clean(a)


def times(p, q):
    a = {}
    for i, x in p.items():
        for j, y in q.items():
            k = i + j  # alt: k = i - j
            a[k] = a.get(k, 0) + x * y  # alt: a[k] = a.get(k, 0) + x + y
    return clean(a)


def neg(p):
    return {k: -x for k, x in p.items()}  # alt: return dict(p)


def evaluate(p, z):
    return sum(x * z ** k for k, x in p.items())


def matrix_sum(a, b):
    return [[add(x, y) for x, y in zip(r, s)] for r, s in zip(a, b)]


def jet(u, order, sign, h):
    rows = []
    for i, row in enumerate(h):
        rr = []
        for j, val in enumerate(row):
            principal = times({-order: sign}, times(u[i], u[j]))  # alt: principal = times(u[i], u[j])
            rr.append(add({0: val}, principal))  # alt: rr.append(principal)
        rows.append(rr)
    return rows


def detpoly(rr):
    out = {}
    for p in itertools.permutations(range(3)):
        parity = sum(p[i] > p[j] for i, j in ((0, 1), (0, 2), (1, 2)))
        term = times(times(rr[0][p[0]], rr[1][p[1]]), rr[2][p[2]])
        term = neg(term) if parity % 2 else term  # alt: term = term
        out = add(out, term)
    return out


def minors(q):
    frame = [[{0: int(i == j)} for j in range(3)] for i in range(3)] + q
    return [detpoly([frame[i] for i in ids]) for ids in itertools.combinations(range(6), 3)]


def leading(ps):
    k = min(e for p in ps for e in p)  # alt: k = max(e for p in ps for e in p)
    return [p.get(k, 0) for p in ps]


def det3(m):
    x, y, z = m
    v = y[1] * z[2] - y[2] * z[1]  # alt: v = y[1] * z[2] + y[2] * z[1]
    w = y[0] * z[2] - y[2] * z[0]  # alt: w = y[0] * z[2] + y[2] * z[0]
    t = y[0] * z[1] - y[1] * z[0]  # alt: t = y[0] * z[1] + y[1] * z[0]
    return x[0] * v - x[1] * w + x[2] * t  # alt: return x[0] * v + x[1] * w + x[2] * t


def coords(cols):
    rows = tr(cols)
    return [det3([rows[i] for i in ids]) for ids in itertools.combinations(range(6), 3)]


def proportional(a, b):
    k = next((i for i, z in enumerate(a) if z), None)
    if k is None or not b[k]:
        return False
    return all(x * b[k] == y * a[k] for x, y in zip(a, b))


def value_matrix(q, z):
    return [[evaluate(p, z) for p in row] for row in q]


def finitejet(a, m):
    # Laurent coefficients of A(t)x(t), x of degree m. Cancel all powers -m,...,-1.
    def coeff(k):
        return [[p.get(k, 0) for p in row] for row in a]
    eq = []
    for k in range(-m, 0):
        for i in range(3):
            row = []
            for j in range(m + 1):
                row += coeff(k - j)[i]  # alt: row += coeff(k + j)[i]
            eq.append(row)
    out = []
    for vec in null(eq, 3 * (m + 1)):
        x = vec[:3]
        y = [0] * 3
        for j in range(m + 1):
            term = mv(coeff(-j), vec[3*j:3*j+3])  # alt: term = mv(coeff(j), vec[3*j:3*j+3])
            y = [a + b for a, b in zip(y, term)]
        out.append(x + y)
    return span(out, 6)


def jetcase(order, mode):
    h = [[1, 2, 0], [2, -1, 3], [0, 3, 2]]
    k = [[-1, 3, 2], [3, 4, 1], [2, 1, 0]]
    u = [{0: 1, 2: 2}, {0: 1, 1: -2}, {1: 1}]
    if mode == "transverse":
        v = [{1: 2}, {0: 1, 1: 3}, {0: 1, 2: -1}]
    else:
        v = [x.copy() for x in u]
        if mode == "tangent":
            v[2] = {1: 4}
    second = order - 1 if mode == "transverse" else order
    a = jet(u, order, 1, h)
    b = jet(v, second, -1, k)
    ab = matrix_sum(a, b)
    s = [p.get(0, 0) for p in u]
    t = [p.get(0, 0) for p in v]
    # Projection and addition at the special fiber; independently check ranks of T and H.
    ea, eb = [expected([z], f) for z, f in ((s, h), (t, k))]
    diff = [x[:3] for x in ea] + [[-u for u in x[:3]] for x in eb]
    rank = len(span(diff, 3))
    obs = add_rel(ea, eb)
    ker = null(tr(diff), 6)
    preimage_dim = len(ker)
    annih = preimage_dim - len(obs)  # alt: annih = 0
    check((rank, annih) == ((3, 0) if mode == "transverse" else (2, 1)), "fiber ranks")
    check(len(obs) == 3, "index of relation sum")
    for q, n, rel in ((a, order, ea), (b, second, eb), (ab, order, obs)):
        pm = minors(q)
        z = F(2)
        realq = value_matrix(q, z)
        cols = [unit(3, i) + tr(realq)[i] for i in range(3)]
        check([evaluate(p, z) for p in pm] == coords(cols), "minors at ordinary point")
        limit = leading(pm)
        jrel = finitejet(q, n)
        check(len(jrel) == 3 and proportional(limit, coords(jrel)), "Laurent graph vs jets")
        agrees = proportional(limit, coords(rel))
        check(agrees == (q is not ab or mode == "transverse"), "center plane vs algebraic sum")
    # Individual evaluation oracle and cancellation check independent of minors.
    for polys, z, exp, sgn, h0 in ((a, u, order, 1, h), (b, v, second, -1, k)):
        at = F(-2)
        vv = [evaluate(p, at) for p in z]
        mat = value_matrix(polys, at)
        for i, j in itertools.product(range(3), repeat=2):
            check(mat[i][j] == h0[i][j] + sgn * at ** (-exp) * vv[i] * vv[j], "factor evaluation")


def suite():
    check(add({1: 3}, {1: -3}) == {}, "polynomial cancellation")
    check(times({-3: 2, 1: -1}, {2: 3}) == {-1: 6, 3: -3}, "Laurent convolution")
    check(neg({-2: 4}) == {-2: -4}, "additive inverse")
    for collision in (False, True):
        for a in (0, -1, 2, 3):
            state(collision, a)
    for order in (2, 3, 4, 5):
        for mode in ("transverse", "cancel", "tangent"):
            jetcase(order, mode)
    print("OK: 8 state systems/points; 12 coupled jets; 36 graph limits")


def invoke(path, optimized):
    argv = [sys.executable, "-B", "-S"] + (["-O"] if optimized else []) + [str(path)]
    return subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)


def mutations():
    path = Path(__file__)
    src = path.read_bytes()
    lines = src.decode("ascii").splitlines()
    check(b"\r" not in src and src.endswith(b"\n") and max(map(len, lines)) <= 115, "format")
    plain, opt = [invoke(path, x) for x in (False, True)]
    check(plain.returncode == opt.returncode == 0 and plain.stdout == opt.stdout, "baseline")
    check(not plain.stderr and not opt.stderr, "baseline stderr")
    sep = "  #" + " alt: "
    count = 0
    with tempfile.TemporaryDirectory() as home:
        for i, line in enumerate(lines):
            if sep not in line:
                continue
            fixed, change = line.split(sep)
            indent = fixed[:len(fixed) - len(fixed.lstrip())]
            alt = indent + change
            check(alt != fixed, "identical mutation")
            script = Path(home, "change_" + str(i) + ".py")
            script.write_bytes(("\n".join(lines[:i] + [alt] + lines[i+1:]) + "\n").encode("ascii"))
            for optmode in (False, True):
                r = invoke(script, optmode)
                check(r.returncode == 1 and not r.stderr and r.stdout.startswith(b"FAIL:"),
                      "surviving or uncontrolled mutation at line " + str(i + 1) + ": " + repr(r.stderr[:120]))
            count += 1
    check(count >= 25, "too few mutations")
    print("OK:", count, "distinct on-disk one-line mutants killed in both modes")


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutations"]:
            mutations()
        elif not sys.argv[1:]:
            suite()
        else:
            raise Mismatch("unknown option")
    except Mismatch as exc:
        print("FAIL:", exc)
        sys.exit(1)
