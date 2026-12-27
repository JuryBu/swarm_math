from __future__ import annotations

import ast
from math import comb
from pathlib import Path
import subprocess
import sys
import tempfile


sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(ok, tag):
    if not ok:
        raise ValueError("CHECK: " + tag)


def mons(d):
    return [(i, j, d-i-j) for i in range(d+1) for j in range(d-i+1)]


class P(dict):
    def __add__(self, other):
        if isinstance(other, int):
            other = const(other)
        ans = P(self)
        for m, a in other.items():
            ans[m] = ans.get(m, 0) + a
            if ans[m] == 0:
                del ans[m]
        return ans

    __radd__ = __add__

    def __neg__(self):
        return P({m: -a for m, a in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if isinstance(other, int):
            other = const(other)
        ans = {}
        for m, a in self.items():
            for n, b in other.items():
                v = tuple(i+j for i, j in zip(m, n))
                ans[v] = ans.get(v, 0) + a*b
        return P({m: a for m, a in ans.items() if a})

    __rmul__ = __mul__

    def __pow__(self, n):
        ans = const(1)
        for _ in range(n):
            ans = ans*self
        return ans

    def diff(self, j):
        ans = P()
        for m, a in self.items():
            if m[j]:
                n = list(m)
                n[j] -= 1
                ans[tuple(n)] = a*m[j]
        return ans

    def at(self, pt):
        return sum((a*pt[0]**i*pt[1]**j*pt[2]**k for (i, j, k), a in self.items()), 0)


def const(a):
    return P({(0, 0, 0): a} if a else {})


x, y, z = [P({m: 1}) for m in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]]


def bareiss(rows):
    a = [list(r) for r in rows]
    h, w = len(a), len(a[0])
    pivot_row, prev = 0, 1
    for j in range(w):
        k = next((k for k in range(pivot_row, h) if a[k][j]), None)
        if k is None:
            continue
        a[k], a[pivot_row] = a[pivot_row], a[k]
        pivot = a[pivot_row][j]
        for i in range(pivot_row+1, h):
            coeff = a[i][j]
            for c in range(j+1, w):
                v = a[i][c]*pivot - coeff*a[pivot_row][c]
                b, r = divmod(v, prev)
                check(r == 0, "Bareiss exact division")
                a[i][c] = b
            a[i][j] = 0
        pivot_row += 1
        prev = pivot
        if pivot_row == h:
            break
    return pivot_row


def dims(f):
    ds = [f.diff(j) for j in range(3)]
    ans = []
    for r in range(2, 5):
        cols = [g*P({m: 1}) for g in ds for m in mons(r)]
        mat = [[a.get(n, 0) for a in cols] for n in mons(5+r)]
        ans.append(len(cols)-bareiss(mat))
    return tuple(ans)


class K:
    """An integral power basis, with modulus T**n + sum(q[i]*T**i)."""

    def __init__(self, q, c):
        self.q = q
        a = list(c) + [0]*max(0, len(q)-len(c))
        while len(a) > len(q):
            lead = a.pop()
            off = len(a)-len(q)
            for i, v in enumerate(q):
                a[off+i] -= lead*v
        self.c = tuple(a)

    def wrap(self, other):
        if isinstance(other, int):
            return K(self.q, (other,))
        check(self.q == other.q, "common power basis")
        return other

    def __add__(self, other):
        other = self.wrap(other)
        return K(self.q, [a+b for a, b in zip(self.c, other.c)])

    __radd__ = __add__

    def __neg__(self):
        return K(self.q, [-a for a in self.c])

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        other = self.wrap(other)
        a = [0]*(2*len(self.q)-1)
        for i, b in enumerate(self.c):
            for j, c in enumerate(other.c):
                a[i+j] += b*c
        return K(self.q, a)

    __rmul__ = __mul__

    def __pow__(self, n):
        ans = self.wrap(1)
        for _ in range(n):
            ans = ans*self
        return ans

    def __bool__(self):
        return any(self.c)


def field_rank(values, t):
    d = len(t.q)
    rows = []
    for vals in values:
        cols = [(t.wrap(a)*t**i).c for a in vals for i in range(d)]
        rows.extend(zip(*cols))
    rk = bareiss(rows)
    check(rk % d == 0, "restriction of scalars")
    return rk//d


def conic_rank(pts, t):
    vals = [[P({m: 1}).at(pt) for m in mons(2)] for pt in pts]
    return field_rank(vals, t)


def jet_rank(f, pts, axes, t):
    rows = []
    forms = [P({m: 1}) for m in mons(4)]
    for pt, ax in zip(pts, axes):
        u, v = cusp(f, pt, ax)
        i, j = ax
        rows.append([g.at(pt) for g in forms])
        rows.append([u*g.diff(i).at(pt)+v*g.diff(j).at(pt) for g in forms])
    return field_rank(rows, t)


def changed_field_syzygies(f, t):
    # A shear over Q(sqrt(6)), not a rational Jacobian matrix over a different field.
    h = f.at((P({(1, 0, 0): t})+y, y, z))
    cols = [h.diff(i)*P({m: 1}) for i in range(3) for m in mons(3)]
    rows = [[g.get(n, 0) for g in cols] for n in mons(8)]
    return len(cols)-field_rank(rows, t)


def cusp(f, p, axes):
    i, j = axes
    check(not f.at(p) and all(not f.diff(s).at(p) for s in range(3)), "singular point")
    a, b, c = [f.diff(s).diff(v).at(p) for s, v in [(i, i), (i, j), (j, j)]]
    check(not (a*c-b*b) and (a or c), "rank-one quadratic jet")
    u, v = (-b, a) if a else (c, -b)
    check(not (a*u+b*v) and not (b*u+c*v), "Hessian kernel direction")
    cubic = 0
    for h in range(4):
        g = f
        for l in [i]*(3-h) + [j]*h:
            g = g.diff(l)
        cubic += (1, 3, 3, 1)[h]*u**(3-h)*v**h*g.at(p)
    # Independent coefficient of T^3 in f(p+T*(u,v)).
    direct = 0
    for m, coeff in f.items():
        for count in range(4):
            ex = list(m)
            if ex[i] < count or ex[j] < 3-count:
                continue
            factor = coeff*comb(ex[i], count)*comb(ex[j], 3-count)
            ex[i] -= count
            ex[j] -= 3-count
            direct += factor*u**count*v**(3-count)*p[0]**ex[0]*p[1]**ex[1]*p[2]**ex[2]
    check(not (cubic-6*direct), "polarization agrees with direct translation")
    check(cubic, "nonzero cubic on tangent")
    return u, v


def curves():
    g = y**3 + z**3
    h = x**2 + y**2
    tor = g**2 + h**3
    d = [g.diff(i) for i in range(3)]
    e = [h.diff(i) for i in range(3)]
    rho = [d[(i+1)%3]*e[(i+2)%3]-d[(i+2)%3]*e[(i+1)%3] for i in range(3)]
    check(any(rho) and not sum(rho[i]*tor.diff(i) for i in range(3)), "cross gradient")
    w = y**2 - z**2
    oka = 27*x**2*(x-z)**2*(x*x+2*x*z-w) + 9*(x*x-z*z)*w**2 - w**3
    v = (x-y)*(y-z)*(z-x)
    p = x*y*z
    line = x+y+z
    fam = [(b*v+a*p)**2+4*b*b*line**3*p for a, b in [(1, 1), (-10, 3), (2, 1)]]
    return [tor, oka] + fam


def jacobian_codimension(f, degree=12):
    ds = [f.diff(i) for i in range(3)]
    cols = [d*P({m: 1}) for d in ds for m in mons(degree-5)]
    rows = [[a.get(n, 0) for a in cols] for n in mons(degree)]
    return len(rows)-bareiss(rows)


def geom():
    f, o, f1, fr, f2 = curves()
    w = K((1, 0, -1, 0), (0, 1))
    torpts = [(sgn*w**3, 1, w**j) for sgn in (-1, 1) for j in (2, 6, 10)]
    check(jet_rank(f, torpts, [(0, 2)]*6, w) == 11, "torus quartic defect")
    check(conic_rank(torpts, w) == 5, "split conic rank")
    q = K((-6, 0), (0, 1))
    okapts = [(i, j, 1) for i in (0, 1) for j in (-1, 1)] + [(i*q, 0, 3) for i in (-1, 1)]
    check(jet_rank(o, okapts, [(0, 1)]*6, q) == 12, "Oka quartic defect")
    check(conic_rank(okapts, q) == 6, "Oka conic rank")
    check(o.at((x, -y, z)) == o, "Oka involution")
    check([changed_field_syzygies(g, q) for g in (f, o)] == [1, 0], "quadratic-field Jacobian ranks")
    for fx, t, initial in [
        (fr, K((0,), (0,)), (2, 1, -3)),
        (f1, K((-1, -1, 2), (0, 1)), None),
        (f2, K((-8, -2, 5), (0, 1)), None),
    ]:
        if fx == f2:
            # t is twice an affine root: t**3+5*t**2-2*t-8=0.
            initial = (t, 2, -t-2)
        elif initial is None:
            initial = (t, 1, -t-1)
        vertices = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
        inf = [initial[i:]+initial[:i] for i in range(3)]
        axes = [((i+1)%3, (i+2)%3) for i in range(3)] + [(0, 2)]*3
        check(jet_rank(fx, vertices+inf, axes, t) == 12, "collinear-family quartic defect")
        check(conic_rank(vertices+inf, t) == 6, "collinear non-torus conic rank")
        check(fx.at((y, z, x)) == fx, "cyclic symmetry")
    batch = (f, o, f1, fr, f2)
    check([jacobian_codimension(g) for g in batch] == [12]*5, "no seventh singularity")
    return [dims(g) for g in batch]


def identities():
    v = (x-y)*(y-z)*(z-x)
    p, s, l = x*y*z, x*y+y*z+z*x, x+y+z
    disc = l*l*s*s - 4*s**3 - 4*l**3*p - 27*p*p + 18*l*s*p
    check(v*v == disc, "cubic discriminant")
    # The three indeterminates below are independent; z stands for k.
    a, b, c, d = 2, 3+z, z-3, -2
    bd = b*b*c*c-4*a*c**3-4*b**3*d-27*a*a*d*d+18*a*b*c*d
    check(bd == (z*z+27)**2, "binary cubic discriminant")
    check(v.at((x, 1, -x-1))-z*x*(x+1) == -(2*x**3+(3+z)*x*x+(z-3)*x-2), "infinity chart")
    check(v.at((x, 1, 0)) == x-x*x, "Vandermonde on coordinate axis")
    # x=r, u=6r^2+9 and k=-2r^3 give the obstruction on the distinct-root chart.
    u, k = 6*x*x+9, -2*x**3
    check(u*u+27+k*k == 4*(x*x+3)**3, "critical-value obstruction")
    check(-u*u + 18*u + 27 + k*k + 12*x*x*u == u*u + 27 + k*k, "derivative elimination")
    # Clearing t denominators of V^2 - disc(1,s,p), with s=u/t^2, p=-1/t^2.
    target = 4*x**3+y*y*(-x*x+18*x+27+z*z)-4*z*y**3
    cleared = (z-2*y)**2*y*y-(x*x*y*y-4*x**3+4*y**4-27*y*y-18*x*y*y)
    check(cleared == target, "conic quotient elimination")
    # The vertex chart x=1, z=-y with k independent (represented here by z).
    vv = v.at((1, y, -y))
    fp = (vv-z*y*y)**2-4*y*y
    check(fp == 4*z*y**3+(z*z-8)*y**4-4*z*y**5+4*y**6, "vertex tangent jet")
    # Orders of t^n*d/dt preserving C[[t^2,t^3]] and the residue and descent checks.
    ingerm = lambda n: n == 0 or n >= 2
    good = [n for n in range(-8, 16) if ingerm(n+1) and ingerm(n+2)]
    check(good == list(range(1, 16)), "derivation semigroup")
    check(1-3 == -2 and 3*6-2*6 == 6 and 2*6-6-6 == 0, "residue and degree")
    check(all(ingerm(n) for n in range(2, 40)) and not ingerm(1), "square and cube descent")
    check(len(mons(9))-12 == 43 and 3*len(mons(4)) == 45, "degree-four lower bound")
    # Actual nontrivial polynomial sections in a conductor model.
    section = x*(1+3*x+x**3)
    check(all(i >= 2 for i, j, k in section**2), "square in conductor")
    check(all(i >= 3 for i, j, k in section**3), "cube in conductor")
    check((section**2)**3 == (section**3)**2, "sixth-power matching")
    check(bareiss([[0, 2, 4], [0, -2, -4], [0, 1, 3]]) == 2, "skipped column and pivot")


def run():
    identities()
    values = geom()
    expected = [(0, 1, 3), (0, 0, 2), (0, 0, 2), (0, 0, 2), (0, 0, 2)]
    check(values == expected, "dimensions: "+str(values))
    return "AR2/3/4: " + "; ".join(str(t) for t in values)


def source_checks(src):
    check(src.isascii() and "\r" not in src and not src.startswith("#!"), "ASCII LF no shebang")
    check(max(map(len, src.splitlines())) <= 115, "line length")
    tree = ast.parse(src)
    check(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tree)), "no true division/assert")
    check(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tree)), "floats")


MUTATIONS = [
    ("a*b\n        return P", "a+b\n        return P"),
    ("ans[tuple(n)] = a*m[j]", "ans[tuple(n)] = a*(m[j]+1)"),
    ("a[i][c]*pivot - coeff", "a[i][c]*pivot + coeff"),
    ("pivot_row += 1", "pivot_row += 2"),
    ("mons(5+r)", "mons(4+r)"),
    ("a[off+i] -= lead*v", "a[off+i] += lead*v"),
    ("a[i+j] += b*c", "a[i+j] -= b*c"),
    ("t**i).c for a in vals", "t**0).c for a in vals"),
    ("f.diff(s).diff(v).at(p)", "f.diff(s).diff(s).at(p)"),
    ("(-b, a) if a", "(b, a) if a"),
    ("(1, 3, 3, 1)[h]", "(1, 0, 0, 1)[h]"),
    ("h = x**2 + y**2", "h = x**2 + z**2"),
    ("tor = g**2 + h**3", "tor = g**2 + h**3+x**6"),
    ("-d[(i+2)%3]*e", "+d[(i+2)%3]*e"),
    ("w = y**2 - z**2", "w = y**2 + z**2"),
    ("+ 9*(x*x-z*z)", "+ 8*(x*x-z*z)"),
    ("*w**2 - w**3", "*w**2 + w**3"),
    ("+4*b*b*line**3*p", "+5*b*b*line**3*p"),
    ("(2, 6, 10)", "(2, 4, 10)"),
    ("(i*q, 0, 3)", "(i*q, 0, 2)"),
    ("(2, 1, -3)", "(2, 1, -2)"),
    ("K((-1, -1, 2)", "K((-1, 1, 2)"),
    ("- 27*p*p", "- 26*p*p"),
    ("(z*z+27)**2", "(z*z+26)**2"),
    ("6*x*x+9", "6*x*x+8"),
    ("18*x+27+z*z", "18*x+27-z*z"),
    ("(z*z-8)*y**4", "(z*z-7)*y**4"),
    ("n == 0 or n >= 2", "n == 0 or n >= 1"),
    ("if ingerm(n+1) and ingerm(n+2)", "if ingerm(n+1) or ingerm(n+2)"),
    ("u*g.diff(i).at(pt)+v", "u*g.diff(j).at(pt)+v"),
    ("P({(1, 0, 0): t})+y", "P({(1, 0, 0): 0})+y"),
    ("return len(rows)-bareiss(rows)", "return len(rows)+bareiss(rows)"),
    ("len(mons(9))-12", "len(mons(9))-11"),
]


def mutations(src):
    prefix, suffix = src.split("\nMUTATIONS = [", 1)
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder, "specimen.py")
        for i, (old, new) in enumerate(MUTATIONS):
            check(prefix.count(old) == 1, "unique source mutation "+str(i))
            mutant = prefix.replace(old, new)+"\nMUTATIONS = ["+suffix
            check(mutant != src, "physical difference")
            path.write_bytes(mutant.encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            out = subprocess.run([sys.executable]+flags+[str(path), "--child"], capture_output=True, timeout=30)
            check(out.returncode != 0 and b"CHECK:" in out.stderr, "survived or nonsemantic kill "+str(i))
    print("Physical semantic mutations killed:", len(MUTATIONS))


if __name__ == "__main__":
    source = Path(__file__).read_bytes().decode("ascii")
    if sys.argv[1:] != ["--child"]:
        source_checks(source)
    print(run())
    if sys.argv[1:] == ["--mutate"]:
        mutations(source)
