from __future__ import annotations

import ast
import math
import pathlib
import subprocess
import sys
import tempfile
from functools import lru_cache

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


def check(condition, label):
    if not condition:
        raise ValueError(label)


def trim(a):
    a = list(a)
    while a and not a[-1]:
        a.pop()
    return tuple(a)


def divmonic(a, b):
    a = list(a)
    q = [0] * (len(a) - len(b) + 1)
    for j in reversed(range(len(q))):
        q[j] = a[j + len(b) - 1]
        for k, c in enumerate(b):
            a[j + k] -= q[j] * c
    check(not any(a), "inexact cyclotomic division")
    return trim(q)


@lru_cache(None)
def phi(n):
    a = (-1,) + (0,) * (n - 1) + (1,)
    for d in range(1, n):
        if n % d == 0:
            a = divmonic(a, phi(d))
    return a


class Ring:
    # Laurent polynomials in T with coefficients in Z[w]/Phi_N(w).
    # Encode a term by (T-degree, w-degree), reduced in the w-coordinate.
    def __init__(self, n):
        self.n = n
        self.mod = phi(n)

    @lru_cache(None)
    def red(self, k):
        d = len(self.mod) - 1
        if k < d:
            return ((k, 1),)
        acc = {}
        for j in range(d):
            if self.mod[j]:
                for h, v in self.red(k - d + j):
                    acc[h] = acc.get(h, 0) - self.mod[j] * v
        return tuple((i, v) for i, v in acc.items() if v)

    def mono(self, k=0, deg=0, val=1):
        return {(deg, h): val * v for h, v in self.red(k % self.n) if val * v}

    def add(self, *args):
        z = {}
        for part in args:
            for k, v in part.items():
                z[k] = z.get(k, 0) + v
        return {k: v for k, v in z.items() if v}

    def neg(self, a):
        return {k: -v for k, v in a.items()}

    def mul(self, a, b):
        z = {}
        for (i, h), v in a.items():
            for (j, k), w in b.items():
                for l, s in self.red((h + k) % self.n):
                    key = (i + j, l)
                    z[key] = z.get(key, 0) + v * w * s
        return {k: v for k, v in z.items() if v}

    def mm(self, a, b):
        return tuple(self.add(self.mul(a[2*i], b[j]), self.mul(a[2*i+1], b[2+j]))
                     for i in range(2) for j in range(2))

    def eye(self):
        return (self.mono(), {}, {}, self.mono())

    def scale(self, s, a):
        return tuple(self.mul(s, b) for b in a)

    def det(self, a):
        return self.add(self.mul(a[0], a[3]), self.neg(self.mul(a[1], a[2])))

    def adj(self, a):
        return a[3], self.neg(a[1]), self.neg(a[2]), a[0]

    def power(self, a, exp):
        ans = self.eye()
        if exp < 0:
            check(self.det(a) == self.mono(), "negative power needs determinant one")
            a, exp = self.adj(a), -exp
        for _ in range(exp):
            ans = self.mm(ans, a)
        return ans


def trace(r, a):
    return r.add(a[0], a[3])


def degree(a):
    return max((i for i, j in a), default=-1000)


def coeff(a, d):
    return {(0, j): s for (i, j), s in a.items() if i == d}


def seq(r, a, j):
    if j < 0:
        return r.neg(seq(r, a, -j))
    c, d = {}, r.mono()
    for _ in range(j):
        c, d = d, r.add(r.mul(a, d), r.neg(c))
    return c


def run_case(m, p):
    # m=0 denotes the unbraided edge. Constants use the common root of unity w.
    n = math.lcm(4, 2*p, 2*(m or 1))
    r = Ring(n)
    o, neg, add, mul, mm = r.mono(), r.neg, r.add, r.mul, r.mm
    q = r.mono(n // p)  # M01
    h = r.mono(n // (2*p))  # M02
    t2 = r.mono(deg=2)  # M03
    s = r.mono(n//4+n//(2*p), 1, -1)  # M04
    a = add(r.mono(n//(2*m)), r.mono(-n//(2*m))) if m else r.mono(val=2)
    b = add(h, r.mono(-n//(2*p)))  # M05
    u = r.mono(n//4, 1)  # M06
    ui = r.mono(-n//4, -1)  # M07
    d = add(t2, neg(q), mul(s, a))  # M08
    # Original pairing product, independently without denominators:
    # (1+t^2)(1-q)H^2 = -i*h*t * (i*t/h + h/(i*t) + a).
    rhs = mul(s, add(r.mono(n//4-n//(2*p), 1), r.mono(-n//4+n//(2*p), -1), a))
    check(d == rhs, "source numerator and denominator cancellation")
    A = (neg(t2), o, {}, o)  # M09
    Y = (o, {}, d, q)  # M10
    X = mm(A, Y)  # M11
    check(r.det(X) == neg(mul(t2, q)), "mixed determinant")
    check(trace(r, X) == mul(s, a), "mixed trace")
    check(r.power(Y, p) == r.eye(), "finite generator order")
    if m:
        cm = r.power(X, m)
        check(cm == r.power(mm(Y, A), m), "braid")
        sm = r.mono((n//4+n//(2*p))*m, m, (-1)**(m+1))
        check(cm == r.scale(sm, r.eye()), "central scalar with sign")
    invs = r.mono(-n//4-n//(2*p), -1, -1)  # M12
    U1 = r.scale(invs, X)
    V1 = r.scale(r.mono(-n//(2*p)), r.adj(Y))  # M13
    U = (a, neg(o), o, {})  # M14
    V = ({}, neg(u), ui, b)  # M15
    check(all(r.det(g) == o for g in (U, V, U1, V1)), "SL lifts")
    z = neg(add(u, ui))  # M16
    check(trace(r, U) == trace(r, U1) == a, "first trace")
    check(trace(r, V) == trace(r, V1) == b, "second trace")
    check(trace(r, mm(U, V)) == trace(r, mm(U1, V1)) == z, "mixed character")
    if m == 2:
        Da, Dy = (neg(t2), {}, {}, o), (o, {}, {}, q)
        check(mm(Da, Dy) == mm(Dy, Da) and r.power(Dy, p) == r.eye(), "absent edge")
        check(degree(r.power(Da, 7)[0]) == 14, "absent edge infinite generator")
    if (m, p) != (2, 2):
        # Every root of the resulting quadratic z^2-ab*z+a^2+b^2-2-kappa
        # has commutator trace kappa. No numerical root approximation is used.
        J = mm(mm(U1, V1), mm(r.adj(U1), r.adj(V1)))
        fricke = add(mul(a, a), mul(b, b), mul(z, z), neg(mul(mul(a, b), z)), r.mono(val=-2))
        check(trace(r, J) == fricke and r.det(J) == o, "full special-family trace transfer")
    js = list(range(1, m)) if m else [-3, -1, 1, 2, 4]
    blocks = []
    for j in js:
        H = r.power(U, j)
        f = seq(r, a, j)
        expected_h = (seq(r, a, j+1), neg(f), f, neg(seq(r, a, j-1)))  # M17
        check(H == expected_h and bool(f), "U powers and nonzero separator")
        for k in range(1, p):
            g = seq(r, b, k)
            K = r.power(V, k)
            expected_k = (neg(seq(r, b, k-1)), neg(mul(u, g)), mul(ui, g), seq(r, b, k+1))  # M18
            check(K == expected_k and bool(g), "V powers and nonzero separator")
            lead = neg(mul(r.mono(n//4), mul(f, g)))  # M19
            block = mm(H, K)  # M20
            check(degree(trace(r, block)) == 1 and coeff(trace(r, block), 1) == lead, "one block valuation")
            check(trace(r, block) == trace(r, mm(r.power(U1, j), r.power(V1, k))), "PST block transfer")
            blocks.append((block, lead))
    w, l = r.eye(), o
    for ix in range(1, 8):
        B, lc = blocks[(ix*7+3) % len(blocks)]
        w = mm(w, B)
        l = mul(l, lc)  # M21
        check(degree(trace(r, w)) == ix and coeff(trace(r, w), ix) == l, "multi block valuation")
    if m == 2 and p == 4:
        # Compute the full commutator in the SOURCE matrices, not only in the character model.
        c = mm(mm(U1, V1), mm(r.adj(U1), r.adj(V1)))  # M22
        trg = add(r.mono(val=2), neg(t2), r.mono(deg=-2, val=-1))  # M23
        check(trace(r, c) == trg and r.det(c) == o, "golden commutator trace")
        cube = r.power(c, 3)  # M24
        check(all(not golden(r, add(x, neg(y))) for x, y in zip(cube, r.eye())), "golden cubed matrix")
    return len(blocks)


def golden(r, poly):
    # Integer pair for each w-coefficient modulo T^2-T-1. T^-1=T-1.
    z = {}
    for (d, j), val in poly.items():
        a, b = 1, 0
        for k in range(abs(d)):
            if d > 0:
                a, b = b, a+b
            else:
                a, b = b-a, a
        for k, s in enumerate((a, b)):
            z[j, k] = z.get((j, k), 0) + val*s
    return {k: v for k, v in z.items() if v}


def verify():
    cases = [(2, 4)] + [(m, p) for m in (2, 3, 4, 5, 6, 0) for p in range(2, 7) if (m, p) != (2, 4)]
    # Independent Cayley-Hamilton reduction: for n=3,...,30, J^(2n)=I
    # given tr(J)=-2*cos(pi/n), over each exact cyclotomic coefficient ring.
    for n in range(3, 31):
        r = Ring(2*n)
        kappa = r.neg(r.add(r.mono(1), r.mono(-1)))
        companion = (kappa, r.mono(val=-1), r.mono(), {})
        check(r.power(companion, 2*n) == r.eye(), "commutator torsion family")
    count = sum(run_case(m, p) for m, p in cases)
    check(count == 300, "coverage count")
    return count


# Each pair replaces executable source only on its matching marked line.
MUT = (
    ("n // p", "0"), ("n // (2*p)", "0"), ("deg=2", "deg=1"), ("1, -1", "1, 1"),
    ("add(h,", "add(neg(h),"), ("n//4, 1", "n//4, 2"), ("-n//4, -1", "n//4, -1"),
    ("neg(q)", "q"), ("neg(t2)", "t2"), ("d, q", "d, o"), ("mm(A, Y)", "mm(A, A)"),
    ("-1, -1", "-1, 1"), ("-n//(2*p)", "n//(2*p)"), ("neg(o)", "o"),
    ("neg(u)", "u"), ("neg(add(u, ui))", "add(u, ui)"), ("neg(f)", "f"), ("mul(ui, g)", "mul(u, g)"),
    ("neg(mul(r.mono", "mul(o, mul(r.mono"), ("mm(H, K)", "mm(H, H)"), ("mul(l, lc)", "lc"),
    ("r.adj(U1), r.adj(V1)", "r.adj(V1), r.adj(U1)"), ("val=2", "val=3"), ("power(c, 3)", "power(c, 2)"),
)


def main():
    me = pathlib.Path(__file__)
    data = me.read_bytes()
    source = data.decode("ascii")
    check(b"\r" not in data and data.endswith(b"\n"), "source newlines")
    check(source.splitlines()[0] == "from __future__ import annotations", "future first")
    check(max(map(len, source.splitlines())) <= 115, "line width")
    for node in ast.walk(ast.parse(source)):
        check(not isinstance(node, (ast.Div, ast.Assert)), "forbidden AST")
        check(not isinstance(node, ast.Constant) or not isinstance(node.value, float), "float")
    count = verify()
    if len(sys.argv) > 1:
        return
    killed = 0
    with tempfile.TemporaryDirectory() as folder:
        for i, (old, new) in enumerate(MUT, start=1):
            lines = source.splitlines(True)
            key = "# M" + str(i).zfill(2)
            ids = [j for j, v in enumerate(lines) if v.rstrip().endswith(key)]
            check(len(ids) == 1 and lines[ids[0]].count(old) == 1, "mutation token")
            lines[ids[0]] = lines[ids[0]].replace(old, new)
            child = pathlib.Path(folder).joinpath("mutant_" + str(i) + ".py")
            child.write_bytes("".join(lines).encode("ascii"))
            for opt in ([], ["-O"]):
                proc = subprocess.run([sys.executable, "-B", "-S"] + opt + [str(child), "child"],
                                      stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
                check(proc.returncode != 0 and b"ValueError:" in proc.stderr and
                      b"line width" not in proc.stderr, "surviving or invalid mutant: " + str(i))
            killed += 1
    print("Exact integral cyclotomic Laurent verification: 25 finite pairs and 5 infinite edges")
    print("Absent edges: 5; torsion commutator companion exponents: 28")
    print("Block separators:", count, "; golden commutator cube: identity")
    print("Physical arithmetic mutants killed in BOTH independent process modes:", killed)


if __name__ == "__main__":
    main()
