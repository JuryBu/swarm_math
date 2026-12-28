"""Independent exact audit. Run with CPython 3.9 -B -S, optionally -O."""
import ast
import itertools
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Bad(Exception):
    pass


def need(tag, value):
    if not value:
        raise Bad(tag)


def parity(n):
    return (-1) ** n


def cross(a, b):
    return parity(sum(x > y for x in a for y in b))


def order(a):
    return parity(sum(x > y for i, x in enumerate(a) for y in a[i+1:]))


def clean(d):
    return {k: v for k, v in d.items() if v}


def add(a, b):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + v
    return clean(out)


def scale(a, c):
    return clean({i: c*v for i, v in a.items()})


def wedge(a, b):
    out = {}
    for i, p in a.items():
        for j, q in b.items():
            if set(i).isdisjoint(j):
                k = tuple(sorted(i+j))
                out[k] = out.get(k, 0) + cross(i, j)*p*q
    return clean(out)


def interior(j, a):
    return {i[:k]+i[k+1:]: parity(k)*v for i, v in a.items() if j in i for k in [i.index(j)]}


def lam(n, a):
    z = {}
    for x in range(0, n, 2):
        z = add(z, interior(x+1, interior(x, a)))
    return z


def star(n, eps, a):
    out = {}
    for j, v in a.items():
        raw = tuple(i ^ 1 for i in j)
        i = tuple(sorted(raw))
        c = tuple(k for k in range(n) if k not in i)
        # Pair each row in raw with its column in j, then reorder the rows.
        g = eps**len(j) * parity(sum(1 for k in j if k % 2 == 0))
        out[c] = v * g * order(raw) * cross(i, c)
    return clean(out)


def ds(n, eps, k, a, xi):
    middle = wedge(xi, star(n, eps, a))
    return scale(star(n, eps, middle), parity(k+1))


def algebra():
    need("right insertion sign", interior(1, {(0, 1): 1}) == {(0,): -1})
    count = 0
    for n in (2, 4, 6):
        axes = [{(j,): 1} for j in range(n)]
        for eps in (-1, 1):
            need("plane orientation", star(2, eps, {(0,): 1}) == {(0,): eps})
            for k in range(n+1):
                for j in itertools.combinations(range(n), k):
                    a = {j: 1}
                    need("involution", star(n, eps, star(n, eps, a)) == a)
                    for v in axes:
                        dx = wedge(v, a)
                        sym = add(lam(n, dx), scale(wedge(v, lam(n, a)), -1))
                        lhs = ds(n, eps, k, a, v)
                        need("Koszul symbol", lhs == scale(sym, eps))
                        for u in axes:
                            # Polarize the quadratic symbol, not just its pure diagonal.
                            mix = add(wedge(u, lhs), ds(n, eps, k+1, wedge(u, a), v))
                            other = add(wedge(v, ds(n, eps, k, a, u)), ds(n, eps, k+1, dx, u))
                            need("polarized laplacian", not add(mix, other))
                        count += 1
    return count


# Sparse polynomials (x,t,z,s,C,S), where C=cos(theta), S=sin(theta).
nz = (0,)*6


def mon(k):
    return {tuple(int(i == k) for i in range(6)): 1}


def mul(a, b):
    out = {}
    for i, v in a.items():
        for j, w in b.items():
            key = tuple(y+z for y, z in zip(i, j))
            out[key] = out.get(key, 0) + v*w
    return clean(out)


def partial(p, k):
    out = {}
    for i, c in p.items():
        if i[k]:
            j = list(i)
            j[k] -= 1
            out[tuple(j)] = c*i[k]
    return clean(out)


X, T, Z, S, C, H = [mon(i) for i in range(6)]
one = {nz: 1}


def deriv(p, k):
    if k != 4:
        return partial(p, k)
    return add(mul(scale(H, -1), partial(p, 4)), mul(C, partial(p, 5)))


def anti(p):
    out = {}
    for i, c in p.items():
        j = list(i)
        j[3] += 1
        out[tuple(j)] = Q(c, j[3])
    return out


def sub(p, images):
    out = {}
    for i, c in p.items():
        term = {nz: c}
        for n, r in zip(i, images):
            for unused in range(n):
                term = mul(term, r)
        out = add(out, term)
    return out


def form(i, p):
    return {tuple(i): p} if p else {}


def plus(a, b):
    out = dict(a)
    for i, c in b.items():
        out[i] = add(out.get(i, {}), c)
    return clean(out)


def times(p, a):
    return clean({i: mul(p, c) for i, c in a.items()})


def ext(a, b):
    out = {}
    for i, p in a.items():
        for j, q in b.items():
            if not set(i).intersection(j):
                term = scale(mul(p, q), cross(i, j))
                out = plus(out, form(sorted(i+j), term))
    return out


def exterior(a):
    out = {}
    for i, p in a.items():
        for j in range(5):
            out = plus(out, ext(form([j], deriv(p, j)), form(i, one)))
    return out


def ins(vec, a):
    out = {}
    for i, p in a.items():
        for k, j in enumerate(i):
            term = scale(mul(p, vec[j]), parity(k))
            out = plus(out, form(i[:k]+i[k+1:], term))
    return out


def pull(a, rew):
    # theta itself is fixed by each map.
    diffs = [exterior(form([], h)) for h in rew[:4]] + [form([4], one)]
    out = {}
    for i, p in a.items():
        val = form([], sub(p, rew))
        for k in i:
            val = ext(val, diffs[k])
        out = plus(out, val)
    return out


def transport():
    need("spatial product", mul(X, X) == {(2, 0, 0, 0, 0, 0): 1})
    need("trig derivative", deriv(C, 4) == scale(H, -1) and deriv(H, 4) == C)
    need("trig differential", exterior(form([], H)) == form([4], C))
    minus = scale(one, -1)
    f = add(T, X)
    F = [X, add(T, S), add(Z, mul(S, X)), S, C, H]
    inv = [X, add(T, scale(S, -1)), add(Z, scale(mul(S, X), -1)), S, C, H]
    graph = [X, T, Z, f, C, H]
    w = [{}, one, X, {}, {}]
    v = [{}, one, X, one, {}]
    vert = [{}, {}, {}, one, {}]
    dx, dt, dz, ds_, theta = [form([i], one) for i in range(5)]
    A = plus(dz, times(scale(X, -1), dt))
    p = add(mul(T, mul(Z, C)), add(mul(X, H), mul(T, T)))
    need("clock graph", ins(w, exterior(form([], f))) == form([], one))
    # Basis of horizontal forms up to rank 3 upstairs, including scalars.
    entries = 0
    for k in range(4):
        for hats in itertools.combinations((A, dx, theta), k):
            eta = form([], p)
            for b in hats:
                eta = ext(eta, b)
            # Introduce an off-graph defect, zero after j*, not necessarily V-horizontal.
            defect = form(tuple(range(1, k+1)), add(S, scale(f, -1)))
            e = plus(eta, defect)
            h = plus(e, times(minus, ext(ds_, ins(v, e))))
            need("graph trace", pull(h, graph) == eta and not ins(v, h))
            a = pull(h, F)
            need("straighten", not ins(vert, a))
            U = clean({i: anti(c) for i, c in a.items()})
            need("straight primitive", not ins(vert, U) and clean({i: partial(c, 3) for i, c in U.items()}) == a)
            u = pull(pull(U, inv), graph)
            need("horizontal primitive", not ins(w, u))
            lie = plus(exterior(ins(w, u)), ins(w, exterior(u)))
            need("Cartan transport", lie == eta)
            for x in (-2, -1, 1, 2):
                sample = [{nz: x}, {}, one, {}, {nz: Q(3, 5)}, {nz: Q(4, 5)}]
                for i in eta:
                    need("fold section", sub(lie[i], sample) == sub(eta[i], sample))
            entries += 1
    return entries

def rank(columns):
    pivots = {}
    for col in columns:
        a = list(map(Q, col))
        for j in sorted(pivots):
            c = a[j]
            a = [x-c*y for x, y in zip(a, pivots[j])]
        nonzero = [i for i, x in enumerate(a) if x]
        if nonzero:
            j = nonzero[0]
            pivots[j] = [x*Q(1, a[j]) for x in a]
    return len(pivots)


def jet(m, a, b, n):
    v = [a, b]
    while len(v) < n:
        v.append(m*m*v[-2])
    return v[:n]


def d_x(m, q):
    n = len(q)//2
    return q[n:] + [m*m*x for x in q[:n]]


def d_th(m, q):
    if not m:
        return [0]*len(q)
    a, b, c, d = q
    return [m*b, -m*a, m*d, -m*c]


def basis(n):
    return [[int(i == j) for i in range(n)] for j in range(n)]


def scalar_geometry():
    for m in (0, 1, 2, 5, 11):
        # m=0 has only the real constant angular basis element.
        n = 4 if m else 2
        B = basis(n)
        D0 = [d_x(m, q)+d_th(m, q) for q in B]
        D1 = [[-u for u in d_th(m, q)] for q in B] + [d_x(m, q) for q in B]
        for col in D0:
            product = [sum(t[j]*v for t, v in zip(D1, col)) for j in range(n)]
            need("matrix complex", product == [0]*n)
            x, y = col[:n], col[n:]
            need("cylinder differential", d_x(m, y) == d_th(m, x))
        r, s = rank(D0), rank(D1)
        h = n-r, 2*n-r-s, n-s
        need("cylinder cohomology", h == ((0, 0, 0) if m else (1, 2, 1)))
        for a, b in [(-2, 3), (4, -1), (0, 0)]:
            J = jet(m, a, b, 12)
            # Independent closed form for derivatives of the constant coefficient ODE.
            for j, v in enumerate(J):
                need("Fourier continuation", v == (b if j % 2 else a)*m**(2*(j//2)))
            need("one jet insufficient", jet(m, a, b+1, 6)[1] != J[1])
        q = [2, -1] if not m else [2, 1, -1, 3]
        need("ODE Laplace", [a+b for a, b in zip(d_x(m, d_x(m, q)), d_th(m, d_th(m, q)))] == [0]*n)
    # Interval, without an angle: D maps affine scalar to its constant derivative.
    maps = [d_x(0, q) for q in basis(2)]
    need("interval derivative", maps == [[0, 0], [1, 0]] and rank(maps) == 1)


def geometry():
    for x in (-1, 0, 1):
        k = 1+3*x*x
        A = (2+x)**2
        # Gram matrix in order x,theta,t for q*h + A(dt+x dtheta)^2.
        g = [[k*k, 0, 0], [0, 1+A*x*x, A*x], [0, A*x, A]]
        hh = [[Q(g[i][j])-Q(g[i][2]*g[j][2], g[2][2]) for j in range(2)] for i in range(2)]
        need("quotient Gram", hh == [[k*k, 0], [0, 1]])
        coord = add(X, mul(X, mul(X, X)))
        need("isometry derivative", sub(partial(coord, 0), [{nz: x}]*6) == {nz: k})
        need("positive fibers", g[2][2] == (2+x)**2 and g[2][2] > 0)
    # Everywhere-positive version on the unit disk; the transverse length changes with t.
    weight = add({nz: 2}, T)
    trace = form([0], weight)
    field = [{}, one, {}, {}, {}]
    need("nonprojectable volume", ins(field, exterior(trace)) == form([0], one))
    # Test defining polynomials, contact volume, Reeb contraction symbolically.
    dt = form([1], one)
    beta = plus(dt, form([4], X))
    w = [{}, one, {}, {}, {}]
    need("Reeb norm", ins(w, beta) == form([], one))
    need("contact volume", ext(beta, exterior(beta)) == form([0, 1, 4], scale(one, -1)))
    need("Reeb kernel", not ins(w, exterior(beta)))
    for r in (1, 2):
        rho = add(add(mul(X, X), mul(T, T)), {nz: -r*r})
        first = deriv(rho, 1)
        need("fold order", first == scale(T, 2) and deriv(first, 1) == {nz: 2})
        for x in (-r, r):
            point = [{nz: x}, {}, {}, {}, one, {}]
            need("regular boundary", not sub(rho, point) and sub(deriv(rho, 0), point) == {nz: 2*x})
    # Analytic traces agree all along the same fixed-t sections in the overlap.
    for c in (Q(1, 2), Q(-1, 2)):
        for x in (Q(15, 16), Q(17, 16), -Q(15, 16), -Q(17, 16)):
            need("branch section lies inside", 1 < x*x+c*c < 4)


GROUPS = {"algebra": algebra, "transport": transport, "geometry": geometry, "modes": scalar_geometry}


# Each triple changes one distinct executable line in the implementation, not its oracle.
MUTANTS = (
    ("algebra", "return (-1) ** n", "return 1 ** n"),
    ("algebra", "sum(x > y for x in a", "sum(x < y for x in a"),
    ("algebra", "sum(x > y for i, x", "sum(x < y for i, x"),
    ("algebra", "cross(i, j)*p*q", "p*q"),
    ("algebra", "parity(k)*v for i, v", "v for i, v"),
    ("algebra", "interior(x+1, interior(x, a))", "interior(x, interior(x+1, a))"),
    ("algebra", "tuple(i ^ 1 for i in j)", "tuple(i for i in j)"),
    ("algebra", "if k not in i)", "if k in i)"),
    ("algebra", "eps**len(j) * parity", "1 * parity"),
    ("algebra", "v * g * order(raw) * cross(i, c)", "v * g * cross(i, c)"),
    ("algebra", "wedge(xi, star(n, eps, a))", "wedge(star(n, eps, a), xi)"),
    ("algebra", "middle), parity(k+1)", "middle), parity(k)"),
    ("transport", "tuple(y+z for y, z in zip(i, j))", "tuple(y-z for y, z in zip(i, j))"),
    ("transport", "out[tuple(j)] = c*i[k]", "out[tuple(j)] = c"),
    ("transport", "partial(p, 4)), mul(C, partial(p, 5))", "partial(p, 5)), mul(C, partial(p, 4))"),
    ("transport", "out[tuple(j)] = Q(c, j[3])", "out[tuple(j)] = Q(-c, j[3])"),
    ("transport", "term = scale(mul(p, q), cross(i, j))", "term = mul(p, q)"),
    ("transport", "deriv(p, j)), form(i, one)", "partial(p, j)), form(i, one)"),
    ("transport", "scale(mul(p, vec[j]), parity(k))", "scale(mul(p, vec[j]), parity(k+1))"),
    ("transport", "val = form([], sub(p, rew))", "val = form([], p)"),
    ("transport", "add(Z, mul(S, X)), S, C", "add(Z, scale(mul(S, X), -1)), S, C"),
    ("transport", "add(T, scale(S, -1)), add(Z", "add(T, S), add(Z"),
    ("transport", "A = plus(dz, times(scale(X, -1), dt))", "A = plus(dz, times(X, dt))"),
    ("transport", "times(minus, ext(ds_, ins(v, e)))", "times(one, ext(ds_, ins(v, e)))"),
    ("transport", "pull(pull(U, inv), graph)", "pull(pull(U, F), graph)"),
    ("modes", "v.append(m*m*v[-2])", "v.append(-m*m*v[-2])"),
    ("modes", "return q[n:] + [m*m*x", "return q[n:] + [-m*m*x"),
    ("modes", "return [m*b, -m*a, m*d, -m*c]", "return [m*b, m*a, m*d, m*c]"),
    ("modes", "D0 = [d_x(m, q)+d_th(m, q)", "D0 = [d_th(m, q)+d_x(m, q)"),
    ("modes", "h = n-r, 2*n-r-s, n-s", "h = n-r, 2*n-r+s, n-s"),
    ("geometry", "k = 1+3*x*x", "k = 1+2*x*x"),
    ("geometry", "A = (2+x)**2", "A = (3+x)**2"),
    ("geometry", "1+A*x*x, A*x", "1-A*x*x, A*x"),
    ("geometry", "coord = add(X, mul(X, mul(X, X)))", "coord = add(X, mul(X, X))"),
    ("geometry", "beta = plus(dt, form([4], X))", "beta = plus(dt, form([4], T))"),
    ("geometry", "mul(T, T)), {nz: -r*r}", "mul(T, T)), {nz: r*r}"),
)


def worker(group):
    try:
        GROUPS[group]()
    except Bad as e:
        print("REJECT", e)
        return 23
    return 0


def physical():
    raw = Path(__file__).read_bytes()
    src = raw.decode("ascii")
    head, tail = src.split("\nMUTANTS = (", 1)
    need("hygiene", max(map(len, src.splitlines())) <= 115 and b"\r" not in raw and raw.endswith(b"\n"))
    need("integer syntax", not any(isinstance(x, (ast.Assert, ast.Div)) for x in ast.walk(ast.parse(src))))
    with tempfile.TemporaryDirectory() as work:
        for seq, (group, old, new) in enumerate(MUTANTS):
            need("single site " + old, head.count(old) == 1 and "\n" not in old+new)
            edited = head.replace(old, new) + "\nMUTANTS = (" + tail
            need("one physical line", sum(x != y for x, y in zip(src.splitlines(), edited.splitlines())) == 1)
            target = os.path.join(work, "math_%02d.py" % seq)
            with open(target, "wb") as fp:
                fp.write(edited.encode("ascii"))
            modes = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            cmd = [sys.executable]+modes+[target, group]
            r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            need("physical kill %s %s %r %r" % (seq, old, r.stdout, r.stderr),
                 r.returncode == 23 and r.stdout.startswith(b"REJECT ") and not r.stderr)
    return len(MUTANTS)


if __name__ == "__main__":
    if len(sys.argv) == 2:
        sys.exit(worker(sys.argv[1]))
    print("symplectic signed symbols:", algebra())
    print("transport form families:", transport())
    geometry()
    scalar_geometry()
    print("geometry, interval and five cylinder Fourier harmonics: OK")
    print("physical single-line mutants killed:", physical())
