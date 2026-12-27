from __future__ import annotations
import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(ok, name):
    if not ok:
        raise ValueError(name)


def inv(x):
    if isinstance(x, Node):
        return x ** -1
    return F(1, 1) * F(x.denominator, x.numerator)


class Node:
    pool = []
    ids = {}

    def __new__(cls, op, *parts):
        key = (op,) + parts
        i = cls.ids.get(key)
        if i is None:
            i = len(cls.pool)
            cls.ids[key] = i
            cls.pool.append(key)
        self = object.__new__(cls)
        self.i = i
        return self

    @staticmethod
    def node(x):
        return x if isinstance(x, Node) else Node("q", x.numerator, x.denominator)

    def __add__(self, other):
        if isinstance(other, int) and other == 0:
            return self
        return Node("+", self.i, Node.node(other).i)

    __radd__ = __add__

    def __mul__(self, other):
        if isinstance(other, int) and other in (0, 1):
            return self if other else 0
        return Node("*", self.i, Node.node(other).i)

    __rmul__ = __mul__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __pow__(self, n):
        return Node("^", self.i, n)


def evaluate(params):
    values = []
    for op, *t in Node.pool:
        if op == "q":
            x = F(*t)
        elif op == "var":
            x = params[t[0]]
        elif op == "+":
            x = values[t[0]] + values[t[1]]
        elif op == "*":
            x = values[t[0]] * values[t[1]]
        else:
            x = values[t[0]] ** t[1]
        values.append(x)
    return values


def mul(x, y):
    ans = {}
    for i, v in x.items():
        for k, w in y.items():
            ans[i+k] = ans.get(i+k, 0) + v*w
    return ans


def addto(x, y, s=1):
    for i, v in y.items():
        x[i] = x.get(i, 0) + s*v


def diff(x, n, m):
    return sum((-1)**(n-i)*math.comb(n, i)*x[m+i] for i in range(n+1))


def run(p, a, d, k, symbolic=False, wide=False):
    t = d**5*(d+1)*inv(a**3)
    beta = (d+1)*inv(d)
    ds = {0: 0, 1: d}
    ps = [p, inv(p)]
    rr = [-p*k*d*inv(a), -d**4*(d+1)*inv(p*a*a*k)]
    gs = [-a*inv(x*d) for x in ps]
    H = [{(m, 0): g for m in range(1, 43)} for g in gs]
    Dset = [[], []]
    Gset = [[], []]
    tests = []
    for j in range(6):
        cutoff = 40-4*j
        def make(s, du, u, v):
            x = ps[s]
            g = gs[s]
            b = x*d*d*inv(a)
            V = t*x*x*inv(b*b)
            def h(side, m, l):
                if m == 1 and l == j and j:
                    return gs[side]*(u if side == s else v)
                return H[side][m, l]
            A = {0: -du}
            B = {0: -x**j*du}
            for m in range(1, j+2):
                l = j+1-m
                A[m] = -h(s, m, l)*b**m
                B[-m] = -x**(l-1)*h(1-s, m, l)*V**m
                l = j+1-2*m
                if l >= 0:
                    A[-m] = -h(1-s, m, l)*(t*inv(b))**m
                    B[m] = -x**(l-1)*h(s, m, l)*(x*b*b)**m
            old = Dset[s]
            hist = old + [(A, B, None, None)]
            AB = {}
            for i in range(j+1):
                addto(AB, mul(hist[i][0], hist[j-i][1]))
            D = AB.copy()
            for i in range(j):
                addto(D, mul(hist[i][2], hist[j-1-i][0]), -1)
            return A, B, AB, D

        def solve(s, data):
            A, _, _, D = data
            x = ps[s]
            R = {}
            addto(R, A, -a*inv(x))
            if j == 0:
                R[0] += a*inv(x)
            Ds = Dset[s] + [data]
            for i in range(1, j+1):
                addto(R, mul(Ds[i][3], Gset[s][j-i]), -1)
            lead = Ds[0][3]
            out = {0: ds[j]*x**(-j)}
            for m in range(1, j//3+1):
                out[-m] = t**m*x**(-j)*H[1-s][m, j-3*m]
            for m in range(1, cutoff+1):
                rhs = R.get(m-1, 0) - lead[0]*out[m-1] - lead[1]*out.get(m-2, 0)
                out[m] = rhs*inv(lead[-1])
            if not symbolic:
                for n in range(-2*j-2, cutoff):
                    residual = sum(v*out.get(n-i, 0) for i, v in lead.items()) - R.get(n, 0)
                    check(residual == 0, "original shifted coefficient")
            return out

        P = p**j
        if j:
            L = []
            for s in (0, 1):
                base = solve(s, make(s, 0, 0, 0))
                if s == 0:
                    E = -p*d**3*beta*inv(a)*base[1]
                m = j+1
                res = -beta**(m+1)*diff(base, j+1, m)*inv((inv(beta)-1)**(j+1))
                L.append(-res*ps[s]*d*inv(a*beta))
            D = (L[0]-P*L[1])*inv((P-1)*(1-beta))
            U = (L[0]+(1+beta*P)*D)*inv(d+1)
            v = ((E-D)*inv(d*(d+1))-U*inv(P))*inv(P-1)
            u = U-P*v
            ds[j+1] = D
        else:
            D, u, v = d, 1, 1
        for s in (0, 1):
            x = ps[s]
            data = make(s, D, u if s == 0 else v, v if s == 0 else u)
            gj = solve(s, data)
            Dset[s].append(data)
            Gset[s].append(gj)
            for m in range(1, cutoff+1):
                H[s][m, j] = gj[m]*x**j
            if not symbolic:
                hline = {m: H[s][m, j] for m in range(1, cutoff+1)}
                hline[0] = ds[j]
                check(hline[1] == gs[s]*(u if s == 0 else v), "fundamental mode")
                for m in range(j+1, cutoff-j):
                    check(diff(hline, j+1, m) == 0, "annihilator")
                g1 = (a*x+1+2*d*(x*x+1))*inv(1-x)
                check(diff(hline, j, j+1) == gs[s]*(g1*inv(gs[s]))**j, "top coefficient")
                jump = a*inv(x*d)*(x*(x*d*d*inv(a)+d))**j
                check((-1)**(j+1)*diff(hline, j+1, j) == jump, "first jump")
                tests.append((s, j, cutoff))
    if not symbolic:
        check(ds[2] == d*d*(2+3*d)*inv(a), "zero grade two")
        z3 = d**3*inv(a*a)*(3*a+4*d*(a+1+p+inv(p))+5*d*d*(1+p+inv(p)))
        check(ds[3] == z3, "zero grade three")
        g01 = (p+1)*d
        g11 = (a*p+1+2*d*(p*p+1))*inv(1-p)
        check(H[0][3, 1] == g01+3*g11, "first correction")
        g02 = d*inv(a)*(p*a+2*d*(p**3*a+p*p+p*a+1)+3*d*d*(p**4+p*p+1))
        L = -6*p**5*a+2*p**4*a-6*p**4-2*p**3*a+2*p**3+2*p*p*a-2*p*p-6*p*a+2*p-6
        M = -8*p**6+2*p**5+8*p**3+2*p-8
        g12 = d*inv(2*a*(p*p-1))*(p**3*a*a-4*p**3*a-4*p*a+p+d*L+d*d*M)
        g22 = -p*d*g11*g11*inv(2*a)
        for m in range(3, 16):
            check(H[0][m, 2] == g02+g12*m+g22*m*m, "second correction")
        c11 = k*p*d*inv(a*(p-1))*(a+1+d*(p+3))
        check(rr[0]*H[0][1, 1] == c11, "boundary first")
        v12 = 5*p*p*a+p*a*a-3*p*a+p+d*(p**4*a+5*p**3+12*p*p*a-5*p*a+8*p-5)
        v12 += d*d*(p**5+11*p**3+p*p+10*p-7)
        c12 = k*p*d*d*inv(a*a*(p-1)**2*(p+1))*v12
        check(rr[0]*H[0][1, 2] == c12, "boundary second")
        tests.append(("rows", 96, 12))
    widths = [40-4*j if wide else 15 for j in range(6)]
    rows = [[ds[j]]+[rr[0]**m*H[0][m, j] for m in range(1, widths[j]+1)] for j in range(6)]
    return rows+[[ds[6]]] if wide else rows


def rawcheck(q, a, d, k, pos, neg):
    p = q*q
    sigma = inv(d*d)
    k2 = d**3*(d+1)*inv(a*k)
    check(neg[0][1] == k2, "opposite amplitude")
    series = []
    high = 28
    for shift in (1, 0, -1):
        data = {}
        for j in range(7):
            width = len(pos[j])-1
            for m in range(-width, width+1):
                co = (neg if m < 0 else pos)[j][abs(m)]
                if co == 0:
                    continue
                e = 3*abs(m)-2*shift*m+2*j-2
                if e > high:
                    continue
                power = m-shift*(3*abs(m)+2*j-2) if shift else 0
                co = -co*q**power*(a*sigma)**(shift*m)
                data[e, m] = co
        series.append(data)

    def product(X, Y):
        D = {}
        for (i, m), c in X.items():
            for (h, n), b in Y.items():
                if i+h <= high:
                    D[i+h, m+n] = D.get((i+h, m+n), 0)+c*b
        return D

    A, B, C = series
    trip = product(product(A, B), C)
    quad = product(trip, B)
    count = 0
    for j in range(6):
        for m in range(-15, 16):
            e = abs(m)+2*j
            residue = trip.get((e-2, m), 0)-quad.get((e-4, m), 0)-a*B.get((e, m), 0)
            if (e, m) == (0, 0):
                residue += a
            check(residue == 0, "unshifted independent Laurent residual")
            count += 1
    return count


def symbolic_graph():
    labels = ("p", "a", "d", "k")
    syms = [Node("var", x) for x in labels]
    c = run(*syms, symbolic=True)
    roots = [[Node.node(x).i for x in row] for row in c]
    needed = set(i for row in roots for i in row)
    for i in reversed(range(len(Node.pool))):
        if i in needed:
            op, *v = Node.pool[i]
            if op in ("+", "*"):
                needed.update(v)
            elif op == "^":
                needed.add(v[0])
    ren = {v: i for i, v in enumerate(sorted(needed))}
    nodes = []
    for i in sorted(needed):
        op, *v = Node.pool[i]
        if op in ("+", "*"):
            v = [ren[j] for j in v]
        elif op == "^":
            v[0] = ren[v[0]]
        nodes.append([op]+v)
    obj = {"field": "Q(p,a,d,k), k=k1, d=d1; kappa=d^3*(d+1)",
           "format": "SLP1: 0-based DAG, q(n,d), var(s), +(i,j), *(i,j), ^(i,integer)",
           "layout": "roots[j][m]=c_(m,j), 0<=j<=5, 0<=m<=15",
           "nodes": nodes, "roots": [[ren[i] for i in row] for row in roots]}
    return labels, roots, obj


def verify(quick=False):
    out = []
    for q, a, d, k in ((2, 3, -2, 5), (3, -2, F(-4, 3), -1), (2, 5, F(-7, 6), 3)):
        q, a, d, k = map(F, (q, a, d, k))
        p = q*q
        k2 = d**3*(d+1)*inv(a*k)
        positive = run(p, a, d, k, wide=True)
        negative = run(inv(p), a, d, k2, wide=True)
        count = rawcheck(q, a, d, k, positive, negative)
        c = [row[:16] for row in positive[:6]]
        out.append((p, a, d, k, c, count))
        if quick:
            break
    return out


# END_SCIENCE
MUT = [
    ("d**5*(d+1)*inv(a**3)", "d**4*(d+1)*inv(a**3)"),
    ("beta = (d+1)*inv(d)", "beta = (d-1)*inv(d)"),
    ("-p*k*d*inv(a)", "p*k*d*inv(a)"),
    ("gs = [-a*inv(x*d)", "gs = [a*inv(x*d)"),
    ("b = x*d*d*inv(a)", "b = x*d*inv(a)"),
    ("V = t*x*x*inv(b*b)", "V = t*x*inv(b*b)"),
    ("A = {0: -du}", "A = {0: du}"),
    ("B = {0: -x**j*du}", "B = {0: -x**(j+1)*du}"),
    ("co = -co*q**power", "co = co*q**power"),
    ("A[m] = -h(s, m, l)*b**m", "A[m] = h(s, m, l)*b**m"),
    ("B[-m] = -x**(l-1)", "B[-m] = -x**(l+1)"),
    ("l = j+1-2*m", "l = j-2*m"),
    ("A[-m] = -h(1-s, m, l)", "A[-m] = h(1-s, m, l)"),
    ("(x*b*b)**m", "(x*x*b*b)**m"),
    ("hist[j-1-i][0]), -1", "hist[j-1-i][0]), 1"),
    ("addto(R, A, -a*inv(x))", "addto(R, A, a*inv(x))"),
    ("R[0] += a*inv(x)", "R[0] -= a*inv(x)"),
    ("Gset[s][j-i]), -1", "Gset[s][j-i]), 1"),
    ("ds[j]*x**(-j)", "ds[j]*x**j"),
    ("j-3*m]", "j-2*m]"),
    ("- lead[0]*out[m-1]", "+ lead[0]*out[m-1]"),
    ("- lead[1]*out.get(m-2, 0)", "+ lead[1]*out.get(m-2, 0)"),
    ("E = -p*d**3*beta", "E = p*d**3*beta"),
    ("res = -beta**(m+1)", "res = -beta**m"),
    ("(inv(beta)-1)**(j+1)", "(inv(beta)+1)**(j+1)"),
    ("L.append(-res*ps[s]*d", "L.append(res*ps[s]*d"),
    ("(L[0]-P*L[1])", "(L[0]+P*L[1])"),
    ("((P-1)*(1-beta))", "((P+1)*(1-beta))"),
    ("(1+beta*P)*D", "(1-beta*P)*D"),
    ("(E-D)*inv(d*(d+1))", "(E+D)*inv(d*(d+1))"),
    ("u = U-P*v", "u = U+P*v"),
    ("H[s][m, j] = gj[m]*x**j", "H[s][m, j] = gj[m]*x**(j+1)"),
    ("-2*shift*m+2*j-2", "+2*shift*m+2*j-2"),
    ("trip.get((e-2, m), 0)-quad", "trip.get((e-2, m), 0)+quad"),
]


def mutate():
    src = Path(__file__).read_text(encoding="ascii")
    head, tail = src.split("# END_SCIENCE\n", 1)
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp).joinpath("changed.py")
        for i, (old, new) in enumerate(MUT, 1):
            check(head.count(old) == 1 and old != new, "mutation site %d" % i)
            target.write_bytes((head.replace(old, new, 1)+"# END_SCIENCE\n"+tail).encode("ascii"))
            cmd = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                cmd.append("-O")
            cmd += [str(target), "--child"]
            proc = subprocess.run(cmd, capture_output=True)
            check(proc.returncode == 7 and b"REJECT " in proc.stdout, "survivor or broken harness %d" % i)
            print("KILLED %02d %s" % (i, proc.stdout.decode("ascii").strip()))
    print("mutations=%d survivors=0" % len(MUT))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutate", action="store_true")
    parser.add_argument("--child", action="store_true")
    parser.add_argument("--symbolic", metavar="FILE")
    args = parser.parse_args()
    if args.child:
        try:
            verify(quick=True)
        except (ValueError, KeyError, ZeroDivisionError) as exc:
            print("REJECT "+str(exc))
            return 7
        return 0
    labels, roots, obj = symbolic_graph()
    objbytes = (json.dumps(obj, sort_keys=True, ensure_ascii=True, separators=(",", ":"))+"\n").encode("ascii")
    if args.symbolic:
        Path(args.symbolic).write_bytes(objbytes)
    rows = verify()
    for p, a, d, k, c, _ in rows:
        vals = evaluate(dict(zip(labels, (p, a, d, k))))
        for j, row in enumerate(c):
            for m, value in enumerate(row):
                check(vals[roots[j][m]] == value, "expression evaluation")
    print("coefficients=96 grades=0..5 harmonics=0..15 field=Q(p,a,d,k)")
    print("DAG nodes=%d bytes=%d sha256=%s" % (len(obj["nodes"]), len(objbytes),
        hashlib.sha256(objbytes).hexdigest()))
    print("exact points=3 plus reflected cases; unshifted residuals=%d" % sum(r[-1] for r in rows))
    print("both signs: finite differences, leading symbols, boundary jumps; source grades 0,1,2 and zero modes OK")
    if args.mutate:
        mutate()
    return 0


if __name__ == "__main__":
    sys.exit(main())
