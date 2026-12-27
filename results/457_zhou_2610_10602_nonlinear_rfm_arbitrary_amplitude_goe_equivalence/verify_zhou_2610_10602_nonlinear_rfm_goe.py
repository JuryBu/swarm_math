"""Exact algebraic certificates and physical negative controls for the path criterion."""
import ast
import itertools
import os
from fractions import Fraction as Q
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))


class Rejected(Exception):
    pass


def need(test, why):
    if not test:
        raise Rejected(why)


def quot(a, b):
    return Q(a, b)


class P:
    """Sparse Q[c,x]; formal identities are checked by collecting coefficients."""

    def __init__(self, v):
        if isinstance(v, P):
            self.d = v.d
        elif isinstance(v, dict):
            self.d = {k: Q(w) for k, w in v.items() if w}
        else:
            self.d = {(0, 0): Q(v)} if v else {}

    def __add__(self, other):
        vals = dict(self.d)
        for k, u in P(other).d.items():
            vals[k] = vals.get(k, 0) + u
        return P(vals)

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.d.items()})

    def __sub__(self, other):
        return self + (-P(other))

    def __rsub__(self, other):
        return P(other) + (-self)

    def __mul__(self, other):
        vals = {}
        for (i, j), a in self.d.items():
            for (k, l), b in P(other).d.items():
                key = (i + k, j + l)
                vals[key] = vals.get(key, 0) + a * b
        return P(vals)

    __rmul__ = __mul__

    def dx(self):
        return P({(i, j - 1): j * a for (i, j), a in self.d.items() if j})


def peq(a, b, name):
    need(P(a).d == P(b).d, name)


def family():
    c, x = P({(1, 0): 1}), P({(0, 1): 1})
    d = 1 + c * x  # M01
    h = 1 - x  # M02
    a = 1 + c  # M03
    gn = a * x
    peq(d - gn, h, "vacancy")
    gp = gn.dx() * d - gn * d.dx()  # M04
    peq(gp, a, "first derivative")
    gpp = gp.dx() * d - 2 * gp * d.dx()  # M05
    peq(gpp, -2 * c * a, "second derivative")
    nw = 3 * gp * gp + 2 * h * gpp  # M06
    peq(nw, a * (3 - c + 4 * c * x), "W curvature")
    theta_n = x * a  # M07
    chi_n = d * h + theta_n - c * x * h  # M08
    peq(chi_n, d, "chi numerator")
    slack = 2 * chi_n - d * h - theta_n  # M09
    peq(slack, 1 + c * x * x, "all-pivot positive certificate")
    ph = x * d
    ph1 = ph.dx() * h - ph * h.dx()  # M10
    ph2 = ph1.dx() * h - 2 * ph1 * h.dx()  # M11
    peq(ph2, 2 * a, "Phi curvature numerator")
    for m in range(1, 21):
        v = Q(m, 100)
        sig = sum(u * 5**i * v**j for (i, j), u in nw.d.items())
        need((sig > 0) - (sig < 0) == (m > 10) - (m < 10), "W threshold")


def det(rows):
    if not rows:
        return 1
    return sum((-1)**j * entry * det([r[:j] + r[j+1:] for r in rows[1:]])
               for j, entry in enumerate(rows[0]) if entry)


def geometry():
    # Independent direct coordinate differentiation versus congruent Hessian.
    count = 0
    for x, y, f, gp, gpp, a, b in itertools.product(
        (Q(2, 5), Q(3, 4)), (Q(1, 4), Q(2, 3)), (Q(2, 5), Q(1, 3)),
        (Q(4, 7), Q(9, 5)), (Q(-2), Q(5, 3)), (Q(1), Q(3, 2)), (Q(0), Q(1))
    ):
        l = quot(gp, f)
        theta = y * l
        chi = 1 + theta + quot(y * gpp, 2 * gp)  # M12
        ax = -quot(1, x)
        ayy = quot(gpp, f) + 2 * l * l  # M13
        left = x * x * (quot(2, x*x) - quot(a-2, x)*ax)  # M14
        right = quot(ayy - quot(b-2, y)*l, l*l)  # M15
        mixed = quot(x * ax * l, l)  # M16
        need(left == a and mixed == -1 and right == quot(2*chi-b, theta), "Hessian entries")
        need(left*right - mixed*mixed == quot(a*(2*chi-b)-theta, theta), "Hessian minor")
        count += 1
    return count


def det_tests():
    count = 0
    # Square-root-free version of 2K, diagonally similar to the symmetric matrix.
    for seq in itertools.product((Q(1, 5), Q(1, 2), Q(7, 8)), repeat=4):
        mat = [[Q(0) for x in seq] for y in seq]
        d, prev = Q(1), Q(0)
        for k, x in enumerate(seq):
            theta = quot(6*x, (1+5*x)*(1-x))
            chi = quot(1, 1-x)
            mat[k][k] = 2 * chi
            if k:
                mat[k-1][k], mat[k][k-1] = -1, -theta
            pivot = 2*chi - (quot(theta, prev) if k else 0)  # M17
            d = d * pivot  # M18
            need(pivot > 1, "strict global pivot")
            need(d == det([row[:k+1] for row in mat[:k+1]]), "determinant")
            prev = pivot
            count += 1
    # Semidefinite endpoint, forbidden singular proper block, nonattained limit algebra.
    need(det([[2,-1],[-6,3]]) == 0 and det([[0,-1],[-1,2]]) < 0, "critical endpoint")
    return count


def jetmul(a, b):
    return tuple(sum(a[i] * b[k-i] for i in range(k+1)) for k in range(3))


def jetinv(a):
    b = [quot(1, a[0])]
    for k in (1, 2):
        b.append(-quot(sum(a[i]*b[k-i] for i in range(1,k+1)), a[0]))
    return tuple(b)


def jetg(x):
    x2 = jetmul(x, x)
    x3 = jetmul(x2, x)
    return tuple(3*t - Q(9,2)*s + Q(5,2)*r for r, s, t in zip(x, x2, x3))


def cubic(x):
    return x*(3*x*x - Q(9,2)*x + Q(5,2))  # M19


def calcF(state):
    xs = (Q(1),) + tuple(state) + (Q(0),)
    return tuple(quot(1, a*(1-cubic(b))) for a, b in zip(xs, xs[1:]))  # M20


def series_tests():
    count = 0
    for e in itertools.product((Q(1,4), Q(1,3), Q(3,4)), repeat=3):
        for w in ((1,2,4), (2,-1,3), (0,1,0)):
            gp = tuple(9*s*s - 9*s + Q(5,2) for s in e)
            gpp = tuple(18*s - 9 for s in e)
            th = tuple(quot(s*t, 1-cubic(s)) for s,t in zip(e,gp))
            chi = tuple(1+t+quot(s*d,2*a) for s,t,d,a in zip(e,th,gpp,gp))
            p = [Q(1)]
            for t in th:
                p.append(p[-1] * t)  # M21
            xj = [(Q(1),0,0)]+[(s,s*z,0) for s,z in zip(e,w)]+[(Q(0),0,0)]
            total = Q(0)
            for i in range(4):
                gj = jetg(xj[i+1])
                fj = jetinv(jetmul(xj[i], (1-gj[0], -gj[1], -gj[2])))
                total += p[i] * quot(fj[2], fj[0])  # M22
            local = sum(v*t*t*k for v,t,k in zip(p[1:],w,chi))
            local -= sum(p[i+1]*w[i-1]*w[i] for i in (1,2))  # M23
            need(local == total, "static chord second variation")
            count += 1
    return count


def back(r, lam):
    y = Q(0)
    for z in reversed(lam):
        need(0 <= y < 1, "shooting domain")
        y = quot(r, z*(1-cubic(y)))  # M24
    return y


def chord():
    w = (1, 2, 4)
    d = Q(1, 16)  # M25
    a,b = (tuple(Q(1,3)*(1+s*d*z) for z in w) for s in (-1,1))
    lam = tuple(quot(u+v, 2) for u,v in zip(calcF(a),calcF(b)))  # M26
    expected = (Q(7634944,4245109), Q(3956736,733975), Q(20992,3913), Q(16,5))
    need(lam == expected and min(lam)>1, "rational midpoint")
    lo, hi = Q(9999,10000), Q(19999,20000)
    need(back(lo, lam) < 1 < back(hi, lam), "strict static threshold")
    need(cubic(Q(1,2)) == Q(1,2) and min(a) == Q(1,4) and max(b) == Q(5,12), "edge budget")
    length = sum(v-u for u,v in zip(a,b))  # M27
    need(length == Q(7,24), "coordinate length")
    mind = 1 - length * Q(3,10)  # M28
    need(mind == Q(73,80), "positive transitions")
    eta = Q(10, 10**7)  # M29
    guaranteed = 1 - hi*(1 + 8*eta)  # M30
    need(guaranteed == Q(105001,2500000000) and guaranteed > Q(1,25000), "finite margin")
    # The marginal identity on an elementary transfer, using a polynomial primitive.
    for u,v in zip(a,b):
        avg = (u*u + u*v + v*v) * Q(1,3)  # M31
        need((v-u)*avg == (v**3-u**3)*Q(1,3), "shared marginal balance")
    return len(w)


def core():
    family()
    print("PASS Hessians=%d leading_minors=%d jet_cases=%d chord_sites=%d" %
          (geometry(), det_tests(), series_tests(), chord()))


# Each replacement changes a production expression. No source digest is tested by core().
CHANGES = (
    ("+ c * x", "- c * x"), ("1 - x", "1 + x"), ("1 + c", "1 - c"),
    ("d - gn", "d + gn"), ("- 2 *", "- 3 *"), ("3 * gp", "4 * gp"),
    ("x * a", "x + a"), ("- c * x", "+ c * x"), ("2 * chi_n", "3 * chi_n"),
    ("h - ph", "h + ph"), ("2 * ph1", "3 * ph1"), ("2 * gp", "3 * gp"),
    ("2 * l", "3 * l"), ("a-2", "a-1"), ("b-2", "b-1"), ("x * ax", "-x * ax"),
    ("(theta, prev)", "(2*theta, prev)"), ("d * pivot", "d + pivot"),
    ("Q(9,2)", "Q(7,2)"), ("1-cubic(b)", "1+cubic(b)"), ("p[-1] * t", "p[-1] + t"),
    ("fj[2]", "fj[1]"), ("local -=", "local +="), ("1-cubic(y)", "1+cubic(y)"),
    ("Q(1, 16)", "Q(1, 8)"), ("u+v", "u-v"), ("v-u", "v+u"),
    ("Q(3,10)", "Q(3,20)"), ("10**7", "10**6"), ("8*eta", "7*eta"), ("u*v", "-u*v")
)


def audit_source(raw):
    need(raw.isascii() and b'\r' not in raw and raw.endswith(b'\n'), "ASCII/LF")
    need(not raw.startswith(b'#!') and max(map(len,raw.splitlines())) <= 115, "headers/width")
    tree = ast.parse(raw)
    for node in ast.walk(tree):
        need(not isinstance(node,(ast.Div,ast.Assert)), "forbidden AST")
        need(not (isinstance(node,ast.Constant) and isinstance(node.value,float)), "float literal")


def mutations():
    src = Path(__file__).read_bytes()
    audit_source(src)
    lines = src.decode("ascii").splitlines(True)
    with tempfile.TemporaryDirectory() as root:
        for k,(old,new) in enumerate(CHANGES,1):
            tag = "# M%02d" % k
            ids = [j for j,line in enumerate(lines) if line.rstrip().endswith(tag)]
            need(len(ids)==1 and lines[ids[0]].count(old)==1, "mutation locator "+tag)
            child = list(lines)
            child[ids[0]] = child[ids[0]].replace(old,new)
            raw = "".join(child).encode("ascii")
            audit_source(raw)
            path = os.path.join(root, "mutant%02d.py" % k)
            Path(path).write_bytes(raw)
            for flags in ([], ["-O"]):
                proc = subprocess.run([sys.executable,"-B","-S"]+flags+[path,"--core"], capture_output=True)
                need(proc.returncode==1 and proc.stdout.startswith(b"REJECT ") and not proc.stderr,
                     "survivor or infrastructure error "+tag+" "+" ".join(flags))
    print("PASS physical_mutants=%d normal=%d optimized=%d" % ((len(CHANGES),)*3))


if __name__ == "__main__":
    try:
        if sys.argv[1:] not in ([], ["--core"], ["--mutate"]):
            raise Rejected("usage")
        core()
        if sys.argv[1:] != ["--core"]:
            mutations()
    except Rejected as error:
        print("REJECT "+str(error))
        sys.exit(1)
