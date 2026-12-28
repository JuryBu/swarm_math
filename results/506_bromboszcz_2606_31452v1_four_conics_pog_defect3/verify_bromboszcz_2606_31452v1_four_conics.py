import ast
import itertools as it
import math
import pathlib
import subprocess
import sys
import tempfile


def ok(b, msg):
    if not b:
        raise ValueError(msg)


class E(tuple):
    def __new__(cls, a):
        w = (a, 0, 0, 0) if isinstance(a, int) else tuple(a)
        return tuple.__new__(cls, w)

    def __add__(self, y):
        return E(a + b for a, b in zip(self, E(y)))

    __radd__ = __add__

    def __neg__(self):
        return E(-a for a in self)

    def __sub__(self, y):
        return self + (-E(y))

    def __rsub__(self, y):
        return E(y) + (-self)

    def __mul__(self, y):
        b = E(y)
        p = [0] * 7
        for i, a in enumerate(self):
            for j, c in enumerate(b):
                p[i + j] += a * c
        for k in (6, 5, 4):
            for j, c in enumerate((-1, 4, -10, 4)):
                p[k-4+j] += c * p[k]
        return E(p[:4])

    __rmul__ = __mul__

    def __bool__(self):
        return any(self)


def dot(x, y):
    return sum((a*b for a, b in zip(x, y)), E(0))


def cross(x, y):
    return tuple(x[(i+1)%3]*y[(i+2)%3] - x[(i+2)%3]*y[(i+1)%3] for i in range(3))


def mv(m, v):
    return tuple(dot(r, v) for r in m)


def transpose(m):
    return tuple(zip(*m))


def adj(m):
    return tuple(cross(m[(i+1)%3], m[(i+2)%3]) for i in range(3))


def zzrank(rows):
    b = {}
    for row in rows:
        row = {i: a for i, a in enumerate(row) if a}
        while row:
            j = min(row)
            if j not in b:
                b[j] = row
                break
            u, v = b[j][j], row[j]
            g = math.gcd(u, v)
            u, v = u//g, v//g
            r = {t: u*row.get(t, 0)-v*b[j].get(t, 0) for t in set(row)|set(b[j])}
            g = math.gcd(*r.values())
            row = {t: a//g for t, a in r.items() if a}
    return len(b)


def fieldrank(mat):
    basis = [E(int(i == j) for j in range(4)) for i in range(4)]
    r = zzrank([[n for a in row for n in u*a] for row in mat for u in basis])
    ok(r % 4 == 0, "restriction of scalars")
    return r//4


def inventory():
    counts = []
    edges = list(it.combinations(range(4), 2))
    for s in range(5):
        orbits = set()
        for a in it.combinations_with_replacement(range(4), s):
            bounds = [(4-sum(j not in e for j in a))//2 for e in edges]
            for t in it.product(*(range(b+1) for b in bounds)):
                if sum(t) != 10-s:
                    continue
                codes = []
                for p in it.permutations(range(4)):
                    w = tuple(a.count(i) for i in p)
                    codes.append(w+tuple(t[edges.index(tuple(sorted((p[i], p[j]))))] for i, j in edges))
                orbits.add(min(codes))
        counts.append(len(orbits))
    ok(counts == [3, 1, 2, 0, 3], "inventory")


def setup():
    h = E((0, 1, 0, 0))
    inv = E((4, -10, 4, -1))
    bb = 2-h-inv
    ok(h*inv == E(1) and bb*bb == E(-4), "quartic roots")
    row = [E(0), h, bb, inv]
    a = [[row[(j-i)%4] for j in range(4)] for i in range(4)]
    qs = []
    for i, v in enumerate(a):
        m = []
        for r in range(4):
            z = []
            for t in range(4):
                if r == t:
                    n = E(4 if i == r else 0)
                elif r == i:
                    n = v[t]-2
                elif t == i:
                    n = v[r]-2
                else:
                    n = v[6-i-r-t]
                z.append(n)
            ok(sum(z, E(0)) == E(0), "frame relation")
            m.append(z[:3])
        qs.append(m[:3])
    return a, qs


def test():
    a, qs = setup()
    pts = [(1,0,0), (0,1,0), (0,0,1), (-1,-1,-1)]
    ns = []
    for i, m in enumerate(qs):
        ok(dot(m[0], adj(m)[0]), "degenerate conic")
        ns.append([mv(m, p) for p in pts])
        for j, p in enumerate(pts):
            ok(dot(ns[i][j], p) == E(4 if i == j else 0), "frame evaluation")
    rows = []
    for j in range(4):
        ix = [i for i in range(4) if j != i]
        v = [ns[i][j] for i in ix]
        k = next(k for k in range(3) if pts[j][k])
        w = [cross(v[(i+1)%3], v[(i+2)%3])[k] for i in range(3)]
        ok(all(w), "frame transversality")
        ok(not any(sum((w[i]*v[i][r] for i in range(3)), E(0)) for r in range(3)), "dependency")
        rows.append([w[ix.index(i)]*ns[i][j][r] if i != j else E(0) for i in (1,2,3) for r in range(3)])
    contacts = []
    for i, j in it.combinations(range(4), 2):
        k, l = (m for m in range(4) if m not in (i,j))
        f = [E(0)]*4
        f[i] = -2*a[j][i]
        f[j] = -2*a[i][j]
        f[k] = a[i][j]*a[j][i]+a[i][l]*a[j][i]+a[j][l]*a[i][j]
        f[l] = -sum(f, E(0))
        ell = f[:3]
        t = mv(transpose(adj(qs[i])), ell)
        ok(any(t) and not dot(t, ell), "contact via pole")
        for r in range(4):
            grad = mv(qs[r], t)
            ok(bool(dot(t, grad)) == (r not in (i,j)), "exact two branches")
            if r in (i,j):
                ok(not any(cross(grad, ell)), "common tangent")
        ok(all(any(cross(t, p)) for p in pts+contacts), "collision")
        contacts.append(t)
        rows.append([(int(r==i)-int(r==j))*ell[m] for r in (1,2,3) for m in range(3)])
    ok(len(contacts) == 6, "Bezout inventory")
    ok(fieldrank(rows) == 8, "characteristic zero polar rank")
    return qs


def ar4(qs):
    def mon(n):
        return [(i,j,n-i-j) for i in range(n+1) for j in range(n+1-i)]
    f = {(0,0,0): E(1)}
    for m in qs:
        g = {}
        for i, j in it.product(range(3), repeat=2):
            for x, a in f.items():
                y = tuple(n+int(i==k)+int(j==k) for k, n in enumerate(x))
                g[y] = g.get(y, E(0))+a*m[i][j]
        f = g
    targets = {x: j for j, x in enumerate(mon(11))}
    rows = []
    for i in range(3):
        for t in mon(4):
            row = [E(0)]*len(targets)
            for x, a in f.items():
                if x[i]:
                    y = tuple(e+b-int(k==i) for k, (e,b) in enumerate(zip(x,t)))
                    row[targets[y]] = a*x[i]
            rows.append(row)
    ok(fieldrank(rows) == 43, "exact degree-four Jacobian rank")


def resultant2(f, g):
    a, b, c = f
    d, e, z = g
    return (a*z-c*d)**2-(a*e-b*d)*(b*z-c*e)


def check_elimination():
    # Both sides are integral polynomials of degree at most 20 in k.
    for k in range(-10, 12):
        f = (11*k**3+22*k**2+20*k+8, -22*k**4-69*k**3-68*k**2-28*k, 11*k**5+47*k**4+62*k**3+24*k*k)
        g = (2*k*k, -4*k**3-9*k*k-6*k-4, 2*k**4+9*k**3+13*k*k+6*k)
        h = (4*(k+1)**2, -2*k**3-7*k*k-6*k, -2*k**4-7*k**3-6*k*k)
        s = 99*k**6+623*k**5+1694*k**4+2524*k**3+2152*k*k+992*k+192
        ok(resultant2(f, g) == 2*k**3*(k+2)**4*(7*k+2)**2, "first resultant")
        ok(resultant2(f, h) == 2*k**4*(k+2)*s, "second resultant")
    n, d = -2, 7
    coeffs = (99,623,1694,2524,2152,992,192)
    value = sum(a*n**(6-i)*d**i for i, a in enumerate(coeffs))
    ok(value != 0, "incompatible exceptional root")


def core():
    check_elimination()
    inventory()
    q = test()
    ar4(q)


def mutations():
    edits = [
        ('(-1, 4, -10, 4)', '(-1, 4, -9, 4)'),
        ('(4, -10, 4, -1)', '(4, -10, 5, -1)'),
        ('bb = 2-h-inv', 'bb = 2+h-inv'),
        ('row[(j-i)%4]', 'row[(j+i)%4]'),
        ('E(4 if i == r else 0)', 'E(3 if i == r else 0)'),
        ('n = v[t]-2', 'n = v[t]+2'),
        ('n = v[r]-2', 'n = v[r]+2'),
        ('n = v[6-i-r-t]', 'n = -v[6-i-r-t]'),
        ('(-1,-1,-1)', '(-1,1,-1)'),
        ('if pts[j][k]', 'if not pts[j][k] or k==2'),
        ('for i in (1,2,3) for r', 'for i in (1,2,2) for r'),
        ('f[i] = -2*a[j][i]', 'f[i] = -a[j][i]'),
        ('f[j] = -2*a[i][j]', 'f[j] = 2*a[i][j]'),
        ('+a[i][l]*a[j][i]', '-a[i][l]*a[j][i]'),
        ('+a[j][l]*a[i][j]', '-a[j][l]*a[i][j]'),
        ('f[l] = -sum(f, E(0))', 'f[l] = sum(f, E(0))'),
        ('(int(r==i)-int(r==j))', '(int(r==i)+int(r==j))'),
        ('a*m[i][j]', 'a*m[i][(j+1)%3]'),
        ('= a*x[i]', '= a*(x[i]+1)'),
        ('4-sum(j not in e for j in a)', '3-sum(j not in e for j in a)'),
        ('10-s:', '9-s:'),
        ('range(b+1) for b', 'range(b) for b'),
        ('p[k-4+j] += c * p[k]', 'p[k-4+j] -= c * p[k]'),
        ('x[(i+2)%3]*y[(i+1)%3]', 'x[(i+2)%3]*y[(i+2)%3]'),
        ('return len(b)', 'return len(b)-1'),
        ('(a*z-c*d)**2', '(a*z+c*d)**2'),
        ('99*k**6+623', '98*k**6+623'),
        ('7*k+2)**2', '7*k-2)**2'),
    ]
    data = pathlib.Path(__file__).read_bytes()
    pre, tail = data.split(b'def mutations():', 1)
    with tempfile.TemporaryDirectory() as td:
        for k, (f, g) in enumerate(edits):
            a, b = f.encode(), g.encode()
            ok(pre.count(a) == 1, 'mutation anchor '+str(k))
            path = pathlib.Path(td, 'mut%d.py' % k)
            path.write_bytes(pre.replace(a,b)+b'def mutations():'+tail)
            flags = ['-O'] if sys.flags.optimize else []
            cmd = [sys.executable,'-B','-S']+flags+[str(path),'core']
            run = subprocess.run(cmd, capture_output=True, timeout=60)
            ok(run.returncode != 0 and b'ValueError' in run.stderr, 'undetected '+str(k))
    print('physical mutations: %d rejected' % len(edits))


if __name__ == '__main__':
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding='utf-8', newline='\n')
    data = pathlib.Path(__file__).read_bytes()
    ok(not any(c>127 for c in data) and b'\r' not in data and data.endswith(b'\n'), 'encoding')
    ok(max(map(len, data.splitlines())) <= 115, 'line length')
    ok(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(ast.parse(data))), 'syntax')
    core()
    print('quartic field: six tacnodes, four triples, polar rank 8, exact AR4 dimension 2')
    if len(sys.argv) == 1:
        mutations()
